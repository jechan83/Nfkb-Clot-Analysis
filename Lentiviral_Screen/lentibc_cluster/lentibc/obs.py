"""Per-cell lentiviral annotations shaped for adata.obs, plus a helper that attaches them to an AnnData.

    import anndata as ad
    from lentibc.obs import add_to_adata
    adata = add_to_adata(adata, "out/")                 # adata.obs["lenti_shRNA"], ["lenti_call"], ...
    adata.obs.groupby("lenti_shRNA", observed=True).size()

Columns come from the high-confidence (Poisson) calls (no suffix); runs made with the exploratory --em-tiers also get the
"_incl_medium"/"_incl_all" sets:
lenti_shRNA, lenti_clone (15-base barcode of the top clone), lenti_call, lenti_n_clones, lenti_top_umi,
lenti_top_frac. lenti_umi_total (all lentiviral UMIs, ambient included) has no suffix. Cells with no clone get
lenti_shRNA = NaN and lenti_call = "none".

Confidence columns (high-confidence calls only; see lentibc.tiers): lenti_tier = none / weak (2-30 UMIs) / moderate (31-133) /
strong (> 133) by the top clone's UMIs; lenti_conservative_singlet = singlet with a strong or moderate clone (about 0.6% false
calls vs about 2% for all singlets in the 9,206-cell run); lenti_strong_singlet = singlet with a strong clone. The two flags
are plain booleans; cells of an AnnData that are not in the lentibc run get False (and lenti_tier = NaN).
"""
import argparse
import gzip

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

from .tiers import TIER_ORDER, assign_tiers

CORE = ["lenti_shRNA", "lenti_clone", "lenti_call", "lenti_top_umi", "lenti_tier", "lenti_conservative_singlet"]  # default obs columns (high-confidence set)
FLAGS = ["lenti_conservative_singlet", "lenti_strong_singlet"]   # boolean columns: cells outside the run get False, not NaN
SETS = {"": ["high"], "_incl_medium": ["high", "medium"], "_incl_all": ["high", "medium", "low"]}
CALLS = ["none", "singlet", "multi_same_shRNA", "multi_shRNA"]


def _read_list(path):
    with gzip.open(path, "rt") as f:
        return [l.strip() for l in f]


def read_matrix(outdir, folder):
    """Returns (csr cells x features, cell names, feature names) for a lentibc matrix folder."""
    with gzip.open(f"{outdir}/{folder}/matrix.mtx.gz", "rb") as f:
        m = scipy.io.mmread(f).tocsr()
    return m, _read_list(f"{outdir}/{folder}/barcodes.tsv.gz"), _read_list(f"{outdir}/{folder}/features.tsv.gz")


def make_obs(outdir):
    raw, cells, _ = read_matrix(outdir, "clone_counts_raw")
    obs = pd.DataFrame(index=pd.Index(cells, name="barcode"))
    obs["lenti_umi_total"] = np.asarray(raw.sum(axis=1)).ravel().astype(int)
    pairs = pd.read_csv(f"{outdir}/clone_calls.csv")
    pairs[["shRNA", "bc"]] = pairs.clone.str.split("|", n=1, expand=True)
    present = set(pairs.tier.dropna().unique())
    for suf, tiers in SETS.items():
        if suf == "_incl_medium" and "medium" not in present:   # runs made without --em-tiers have only the high tier
            continue
        if suf == "_incl_all" and not ({"medium", "low"} & present):
            continue
        sub = pairs[pairs.tier.isin(tiers)].sort_values(["cb", "umis", "clone"], ascending=[True, False, True])
        g = sub.groupby("cb")
        top, n, n_sh, tot = g.first(), g.size(), g.shRNA.nunique(), g.umis.sum()
        n = n.reindex(obs.index).fillna(0).astype(int)
        n_sh = n_sh.reindex(obs.index).fillna(0).astype(int)
        call = np.select([n == 0, n == 1, n_sh == 1], CALLS[:3], CALLS[3])
        obs[f"lenti_shRNA{suf}"] = pd.Categorical(top.shRNA.reindex(obs.index))
        obs[f"lenti_clone{suf}"] = top.bc.reindex(obs.index)
        obs[f"lenti_call{suf}"] = pd.Categorical(call, categories=CALLS)
        obs[f"lenti_n_clones{suf}"] = n
        obs[f"lenti_top_umi{suf}"] = top.umis.reindex(obs.index).fillna(0).astype(int)
        obs[f"lenti_top_frac{suf}"] = (top.umis / tot).reindex(obs.index).fillna(0.0)
    t = assign_tiers(pd.DataFrame({"cell": obs.index, "call": obs["lenti_call"].astype(str).values, "top_umi": obs["lenti_top_umi"].values}))
    obs["lenti_tier"] = pd.Categorical(t.tier.astype(str).values, categories=TIER_ORDER, ordered=True)
    obs["lenti_strong_singlet"] = t.strong_singlet.values
    obs["lenti_conservative_singlet"] = t.conservative_singlet.values
    return obs


def _match_keys(adata_names, run_names, barcode=None):
    """Map adata obs_names onto lentibc barcodes; tries the names as given, then without a '-1' suffix."""
    names = pd.Index([barcode(x) for x in adata_names] if barcode else adata_names)
    run = pd.Index(run_names)
    stripped = names.str.replace(r"-1$", "", regex=True)
    options = [(names, run), (stripped, run.str.replace(r"-1$", "", regex=True)), (names, run.str.replace(r"-1$", "", regex=True))]
    best = max(options, key=lambda o: o[0].isin(o[1]).sum())
    if best[0].isin(best[1]).sum() == 0:
        raise ValueError(f"no adata barcodes match the lentibc run (adata e.g. {list(adata_names[:2])}, "
                         f"run e.g. {list(run_names[:2])}); pass barcode=<function obs_name -> barcode>")
    return best


def add_to_adata(adata, outdir, counts=True, tier="clean", barcode=None, columns="core"):
    """Add lenti_* columns to adata.obs (in place) and, if counts, UMI matrices to adata.obsm.

    obsm["lenti_shRNA_umi"]   DataFrame cells x shRNAs for the chosen tier ("clean", "clean_plus_medium",
                              "clean_plus_all", or "raw" = unfiltered incl. ambient)
    obsm["lenti_clone_umi"]   sparse cells x clones; clone names in uns["lenti_clone_names"]
    Cells of adata that are not in the lentibc whitelist get lenti_call = NaN and zero counts.

    columns: "core" (default) = lenti_shRNA, lenti_clone, lenti_call, lenti_top_umi, lenti_tier and
    lenti_conservative_singlet from the high-confidence calls; "all" = every column in cell_annotations.csv (adds
    lenti_strong_singlet, the _incl_medium/_incl_all sets and more); or a list of column names.
    """
    obs = make_obs(outdir)
    cols = CORE if columns == "core" else list(obs.columns) if columns == "all" else list(columns)
    obs = obs[cols]
    keys, run_keys = _match_keys(adata.obs_names, obs.index, barcode)
    pos = pd.Index(run_keys).get_indexer(keys)
    found = pos >= 0
    take = obs.iloc[np.where(found, pos, 0)].copy()
    take.index = adata.obs_names
    flags = take[[c for c in take.columns if c in FLAGS]].copy()
    flags.loc[~found] = False                      # booleans stay booleans: cells outside the run are False, not NaN
    take = take.drop(columns=flags.columns)
    take.loc[~found] = np.nan  # cells outside the lentibc whitelist
    for c in take.columns:
        adata.obs[c] = take[c].astype(obs[c].dtype) if found.all() else take[c]
    for c in flags.columns:
        adata.obs[c] = flags[c].astype(bool)
    adata.uns["lenti_n_matched"] = int(found.sum())
    if counts:
        def aligned(folder):
            m, rows, cols = read_matrix(outdir, folder)
            assert rows == list(obs.index), f"{folder} rows differ from the obs table"
            M = sp.diags(found.astype(float)) @ m[np.where(found, pos, 0)]
            return M.tocsr(), cols
        sh, shn = aligned(f"shRNA_counts_{tier}")
        adata.obsm["lenti_shRNA_umi"] = pd.DataFrame(sh.toarray(), index=adata.obs_names, columns=shn)
        cl, cln = aligned(f"clone_counts_{tier}")
        adata.obsm["lenti_clone_umi"] = cl
        adata.uns["lenti_clone_names"] = np.array(cln)
    return adata


def main(argv=None):
    ap = argparse.ArgumentParser(prog="lentibc.obs", description="Write cell_annotations.csv (adata.obs-ready)")
    ap.add_argument("--run", required=True)
    a = ap.parse_args(argv)
    obs = make_obs(a.run)
    obs.to_csv(f"{a.run}/cell_annotations.csv")
    print(f"{a.run}/cell_annotations.csv", obs.shape)
    print(obs.lenti_call.value_counts().to_string())


if __name__ == "__main__":
    main()
