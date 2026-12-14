import argparse
import gzip
import os
from collections import Counter

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

from .background import call_presence
from .call import call_cells
from .cache import load_molecules, save_molecules
from .evaluate import em_call, em_report
from .fastparse import collapse_packed, parse_bam_packed
from .obs import make_obs
from .pairs import make_pairs
from .parse import load_hashes, parse_bam
from .provenance import check_cache_params, check_whitelist, file_md5, parse_params, write_run_info
from .umi import collapse_umis


def read_whitelist(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as f:
        return {l.strip().split(",")[0].split("\t")[0] for l in f if l.strip()}


def write_mtx(outdir, mat, rows, cols):
    os.makedirs(outdir, exist_ok=True)
    with gzip.open(f"{outdir}/matrix.mtx.gz", "wb") as f:
        scipy.io.mmwrite(f, sp.csr_matrix(mat))
    for name, v in (("barcodes", rows), ("features", cols)):
        with gzip.open(f"{outdir}/{name}.tsv.gz", "wt") as f:
            f.write("\n".join(v) + "\n")


def build(mol_counts, hashes, whitelist, min_frac, alpha, min_umi, universe="all", exposure="total", em_tiers=False):
    molecules, ustats = collapse_umis(mol_counts, min_frac)
    return build_from_molecules(molecules, ustats, hashes, whitelist, alpha, min_umi, universe, exposure, em_tiers)


def build_from_molecules(molecules, ustats, hashes, whitelist, alpha, min_umi, universe="all", exposure="total", em_tiers=False):
    df, cmap, sstats = make_pairs(molecules, hashes)
    ustats.update(sstats)
    d, mu = call_presence(df, whitelist, alpha, min_umi or None, universe, exposure)
    if em_tiers:
        # EXPLORATORY: extra calls from a two-component mixture (5% Bayesian FDR), medium when P(real) >= 0.8, else low.
        # Dropped from the defaults in 0.4.0: its extras are not confined to one mouse (18% vs 15% by chance) and show no
        # detectable knockdown (docs/validation_report.md sections 7 and 10).
        ep, post, em_par = em_call(d, init_present=d.present.values)
        d.attrs["em_mixture"] = em_report(em_par)
        d["p_signal"] = post
        d["tier"] = np.select([d.present, ep & (post >= 0.8), ep], ["high", "medium", "low"], default="")
    else:
        d["tier"] = np.where(d.present, "high", "")
    cells = sorted(whitelist)  # all called cells, including those with no lentiviral molecules
    return df, d, cells, mu, ustats, cmap


def main(argv=None):
    ap = argparse.ArgumentParser(prog="lentibc")
    ap.add_argument("--bam", default=None, help="required unless --molecules is given")
    ap.add_argument("--hashes", default="barcodes.csv")
    ap.add_argument("--whitelist", required=True, help="barcodes.tsv(.gz) of called cells")
    ap.add_argument("--out", default="out")
    ap.add_argument("--minq", type=int, default=20)
    ap.add_argument("--min-frac", type=float, default=0.5)
    ap.add_argument("--alpha", type=float, default=1e-3)
    ap.add_argument("--min-umi", type=int, default=2, help="min molecules for a clone to be present; 0 = auto valley (unreliable at low depth)")
    ap.add_argument("--engine", choices=["packed", "simple"], default="packed",
                    help="packed = parallel, integer-packed keys (use for large BAMs); simple = single process")
    ap.add_argument("--nproc", type=int, default=6, help="parse workers for the packed engine")
    ap.add_argument("--save-molecules", default=None, metavar="PATH",
                    help="write the collapsed molecules (.pkl.gz) so later runs can skip the BAM")
    ap.add_argument("--molecules", default=None, metavar="PATH",
                    help="load molecules saved by --save-molecules instead of reading --bam (cell list / calling can change)")
    ap.add_argument("--universe", choices=["all", "observed"], default="all",
                    help="BH over every cell x clone pair (default, correct) or only observed pairs (pre-0.3.0 behaviour)")
    ap.add_argument("--exposure", choices=["total", "excl_called"], default="total",
                    help="ambient exposure: cell total UMIs, or excluding UMIs of called clones (iterated)")
    ap.add_argument("--em-tiers", action="store_true",
                    help="EXPLORATORY: also run the EM mixture and add medium/low tiers (off by default; not supported by "
                         "mouse-confinement or knockdown checks, see docs/validation_report.md)")
    ap.add_argument("--force", action="store_true", help="proceed even if the cell list looks like the raw barcode list")
    ap.add_argument("--limit", type=int, default=None, help="only first N reads (testing)")
    a = ap.parse_args(argv)

    hashes = load_hashes(a.hashes)
    wl = read_whitelist(a.whitelist)
    params = parse_params(a.minq, a.min_frac, file_md5(a.hashes), a.limit)
    if a.molecules:
        molecules, fate, ustats, cached = load_molecules(a.molecules)
        try:
            check_cache_params(cached, params)
        except ValueError as e:
            ap.error(str(e))
        cache_info = {"path": os.path.abspath(a.molecules), "reused": True, "built_with": cached}
    else:
        if not a.bam:
            ap.error("--bam is required unless --molecules is given")
        if a.engine == "packed":  # memory-safe and parallel, for full-size BAMs
            packed, fate = parse_bam_packed(a.bam, hashes, a.minq, a.limit, a.nproc)
            molecules, ustats = collapse_packed(packed, hashes, a.min_frac)
            del packed
        else:
            mol, fate = parse_bam(a.bam, hashes, a.minq, a.limit)
            molecules, ustats = collapse_umis(mol, a.min_frac)
            del mol
        cache_info = {"path": os.path.abspath(a.save_molecules) if a.save_molecules else None, "reused": False,
                      "built_with": params}
        if a.save_molecules:
            save_molecules(a.save_molecules, molecules, fate, ustats, params)
    try:
        wl_stats, _ = check_whitelist(wl, {cb for cb, _ in molecules}, force=a.force)
    except ValueError as e:
        ap.error(str(e))
    df, d, cells, mu, ustats, cmap = build_from_molecules(molecules, ustats, hashes, wl, a.alpha, a.min_umi, a.universe, a.exposure, a.em_tiers)
    calls = call_cells(d, cells)
    if a.em_tiers:
        for name, keep in (("incl_medium", ["high", "medium"]), ("incl_all", ["high", "medium", "low"])):
            c2 = call_cells(d.assign(present=d.tier.isin(keep)), cells).set_index("cell")
            calls[f"n_clones_{name}"] = calls.cell.map(c2.n_clones_present)
            calls[f"call_{name}"] = calls.cell.map(c2.call)

    os.makedirs(a.out, exist_ok=True)
    fate.update({f"umi_{k}": v for k, v in ustats.items()})
    fate["min_umi_used"] = mu
    pd.Series(fate).to_csv(f"{a.out}/qc_readloss.csv", header=["value"])
    calls.to_csv(f"{a.out}/cell_calls.csv", index=False)

    ci = {c: i for i, c in enumerate(cells)}
    dc = d[d.cb.isin(ci)]
    clones = sorted(dc.clone.unique())
    cj = {c: j for j, c in enumerate(clones)}
    tiers = [("raw", dc), ("clean", dc[dc.tier == "high"])]
    if a.em_tiers:
        tiers += [("clean_plus_medium", dc[dc.tier.isin(["high", "medium"])]), ("clean_plus_all", dc[dc.tier != ""])]
    for tag, sub in tiers:
        m = sp.coo_matrix((sub.umis, (sub.cb.map(ci), sub.clone.map(cj))), shape=(len(cells), len(clones)))
        write_mtx(f"{a.out}/clone_counts_{tag}", m, cells, clones)
        sh = sorted({c.split("|")[0] for c in clones})
        sj = {x: j for j, x in enumerate(sh)}
        g = sub.assign(sh=sub.clone.str.split("|").str[0]).groupby(["cb", "sh"]).umis.sum().reset_index()
        m = sp.coo_matrix((g.umis, (g.cb.map(ci), g.sh.map(sj))), shape=(len(cells), len(sh)))
        write_mtx(f"{a.out}/shRNA_counts_{tag}", m, cells, sh)
    keep_cols = ["cb", "clone", "umis", "expected", "tier"] + (["p_signal"] if a.em_tiers else [])
    dc[dc.tier != ""][keep_cols].to_csv(f"{a.out}/clone_calls.csv", index=False)
    agg = dict(n_cells=("cb", "nunique"), total_umi=("umis", "sum"), ambient_frac=("amb_frac", "first"), n_cells_present=("present", "sum"))
    if a.em_tiers:
        agg.update(n_cells_medium=("tier", lambda t: (t == "medium").sum()), n_cells_low=("tier", lambda t: (t == "low").sum()))
    ct = dc.groupby("clone").agg(**agg)
    ct.to_csv(f"{a.out}/clone_table.csv")
    make_obs(a.out).to_csv(f"{a.out}/cell_annotations.csv")  # adata.obs-ready, see lentibc/obs.py
    write_run_info(f"{a.out}/run_info.json", vars(a), a.hashes, a.whitelist, wl_stats, cache_info, fate, ustats,
                   {k: int(v) for k, v in calls.call.value_counts().items()}, extra=({"em_mixture": d.attrs.get("em_mixture")} if a.em_tiers else {"em_mixture": None}))
    print(calls.call.value_counts().to_string())
    print(pd.Series(fate).to_string())


if __name__ == "__main__":
    main()
