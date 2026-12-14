"""Burst contamination: how badly does a Poisson null miss concentrated, single-clone background, and could such bursts be
called in cells?

    python -m lentibc.burst --run OUT --molecules OUT/molecules.pkl.gz --hashes data/barcodes.csv \\
        --whitelist data/barcodes-filt.tsv.gz --calls OUT/audit/empty_droplet_calls.csv --out OUT/audit/burst

Non-cell droplets with almost no cellular RNA sometimes hold tens of UMIs of ONE clone ("bursts", 1.5% of empties). Two analyses:
1. tail_table: observed vs expected tail exceedances in non-cell droplets (cross-fitted ambient profile), by lentiviral depth and
   at alpha from 1e-3 to 1e-8. Under a correct Poisson null observed ~ expected; bursts inflate the deep tail.
2. spikein: add bursts drawn from those empties to real cells (clone absent from the cell) at prevalence eps, rerun the pipeline's
   Poisson test and count how many are called. This measures susceptibility; it does NOT measure how common bursts are in cells
   (unknown, hence an eps grid) and assumes a burst adds to the cell's counts the way it does in an empty droplet.
"""
import argparse
import os

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import poisson

from .background import poisson_test

TAIL_ALPHAS = (1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8)
DEPTH_BINS = [("1", 1, 1), ("2-3", 2, 3), ("4-9", 4, 9), ("10-49", 10, 49), ("50+", 50, 10 ** 9)]
BURST_BINS = [("<=5", 0, 5), ("6-10", 6, 10), ("11-20", 11, 20), ("21-30", 21, 30), ("31-69", 31, 69), ("70-133", 70, 10 ** 9)]


def tail_table(df, cells, seed=0):
    """Observed vs expected exceedances in non-cell droplets by depth stratum and alpha. df: cb, clone, umis for all barcodes.
    Each half of the empties is scored with the ambient profile of the other half (no in-sample bias). The universe counts every
    (droplet, clone) pair, zeros included, so expected = alpha x pairs."""
    clones = np.array(sorted(df.clone.unique()))
    cj = {c: j for j, c in enumerate(clones)}
    K = len(clones)
    emp = df[~df.cb.isin(cells)]
    ids = np.array(sorted(emp.cb.unique()))
    np.random.default_rng(seed).shuffle(ids)
    halves = [ids[::2], ids[1::2]]
    rows = []
    for tr, te in ((halves[0], halves[1]), (halves[1], halves[0])):
        amb = emp[emp.cb.isin(set(tr))].groupby("clone").umis.sum().reindex(clones).fillna(0).values
        f = (amb + 0.5) / (amb.sum() + 0.5 * K)
        t = emp[emp.cb.isin(set(te))]
        tix = {c: r for r, c in enumerate(te)}
        X = sp.csr_matrix((t.umis.values, (t.cb.map(tix).values, t.clone.map(cj).values)), shape=(len(te), K)).tocoo()
        depth = np.asarray(sp.csr_matrix(X).sum(axis=1)).ravel()
        p = poisson.sf(X.data - 1, depth[X.row] * f[X.col])
        for name, lo, hi in DEPTH_BINS:
            drop = (depth >= lo) & (depth <= hi)
            sel = drop[X.row]
            row = {"depth": name, "droplets": int(drop.sum()), "pairs": int(drop.sum()) * K}
            for a in TAIL_ALPHAS:
                row[f"obs_{a:g}"] = int((p[sel] < a).sum())
            rows.append(row)
    t = pd.DataFrame(rows).groupby("depth", sort=False).sum()
    for a in TAIL_ALPHAS:
        t[f"exp_{a:g}"] = (t.pairs * a).round(2)
        t[f"ratio_{a:g}"] = (t[f"obs_{a:g}"] / t[f"exp_{a:g}"]).round(1)
    return t


def tail_plot(t, out):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    colors = ["#2a78d6", "#eb6834", "#1baf7a", "#6250d6", "#8d8c86"]
    fig, ax = plt.subplots(figsize=(7.5, 4.8))
    for c, (name, r) in zip(colors, t.iterrows()):
        ax.plot(TAIL_ALPHAS, [max(r[f"ratio_{a:g}"], 1e-2) for a in TAIL_ALPHAS], "o-", color=c, lw=1.8, label=f"depth {name} ({int(r.droplets):,} droplets)")
    ax.axhline(1, color="#52514e", ls="--", lw=1)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.invert_xaxis()
    ax.set_xlabel("nominal per-pair tail probability alpha")
    ax.set_ylabel("observed / expected exceedances (1 = calibrated)")
    ax.legend(frameon=False, fontsize=8)
    ax.grid(color="#e4e3df", lw=0.7)
    for sp_ in ("top", "right"):
        ax.spines[sp_].set_visible(False)
    ax.set_title("Poisson tail in non-cell droplets, by lentiviral depth", loc="left", fontsize=10.5, fontweight="bold")
    fig.tight_layout()
    fig.savefig(out, dpi=140, bbox_inches="tight")
    plt.close(fig)


def spikein(d, bursts, universe, eps_grid=(0.005, 0.01, 0.0152, 0.03), n_rep=20, seed=0, alpha=1e-3, min_umi=2):
    """d: pair table of cells (cb, clone, umis, cell_total, amb_frac). bursts: DataFrame clone, umis (empirical bursts).
    Returns (summary per eps, detectability by burst size x recipient depth)."""
    rng = np.random.default_rng(seed)
    base = poisson_test(d, alpha, min_umi, universe, "total")
    base_keys = set(zip(base.cb[base.present], base.clone[base.present]))
    frac = d.groupby("clone").amb_frac.first()
    cell_total = d.groupby("cb").cell_total.first()
    cells = cell_total.index.values
    have = d.groupby("cb").clone.agg(set)
    b = bursts[bursts.clone.isin(frac.index)].reset_index(drop=True)
    depth_tercile = pd.qcut(cell_total.rank(method="first"), 3, labels=["shallow third", "middle third", "deep third"])
    summ, rec = [], []
    for eps in eps_grid:
        nb = int(round(eps * len(cells)))
        for rep in range(n_rep):
            pick = rng.choice(len(cells), nb, replace=False)
            rows = []
            for ci in pick:
                cb = cells[ci]
                for _ in range(20):                       # a burst of a clone the cell does not already contain
                    j = int(rng.integers(len(b)))
                    if b.clone[j] not in have[cb]:
                        rows.append((cb, b.clone[j], int(b.umis[j]), 0, float(frac[b.clone[j]])))
                        break
            add = pd.DataFrame(rows, columns=["cb", "clone", "umis", "cell_total", "amb_frac"])
            aug = pd.concat([d[["cb", "clone", "umis", "cell_total", "amb_frac"]], add], ignore_index=True)
            aug["cell_total"] = aug.cb.map(cell_total).fillna(0) + aug.cb.map(add.groupby("cb").umis.sum()).fillna(0)
            res = poisson_test(aug, alpha, min_umi, universe, "total")
            called_add = res.present.values[len(d):]
            lost = len(base_keys - set(zip(res.cb[res.present], res.clone[res.present])))
            summ.append({"eps": eps, "rep": rep, "bursts_added": len(add), "bursts_called": int(called_add.sum()), "baseline_calls_lost": lost,
                         "false_share_of_calls_%": round(100 * called_add.sum() / max(res.present.sum(), 1), 2)})
            r = add.assign(called=called_add, depth=add.cb.map(depth_tercile).astype(str), size=pd.cut(add.umis, [-1] + [h for _, _, h in BURST_BINS[:-1]] + [10 ** 9],
                                                                                                      labels=[n for n, _, _ in BURST_BINS]).astype(str))
            rec.append(r.assign(eps=eps))
    summ = pd.DataFrame(summ)
    s = summ.groupby("eps").agg(bursts_added=("bursts_added", "mean"), bursts_called_mean=("bursts_called", "mean"), bursts_called_sd=("bursts_called", "std"),
                                baseline_calls_lost_mean=("baseline_calls_lost", "mean"), false_share_of_calls_pct_mean=("false_share_of_calls_%", "mean"),
                                false_share_of_calls_pct_sd=("false_share_of_calls_%", "std")).round(2)
    s["baseline_calls"] = len(base_keys)
    rec = pd.concat(rec)
    det = rec.groupby(["size", "depth"]).called.agg(["mean", "size"]).rename(columns={"mean": "P(called)", "size": "bursts"}).round(3)
    det = det.reindex([(n, dd) for n, _, _ in BURST_BINS for dd in ("shallow third", "middle third", "deep third")]).dropna(how="all")
    return s, det


def main(argv=None):
    ap = argparse.ArgumentParser(prog="lentibc.burst")
    ap.add_argument("--run", required=True)
    ap.add_argument("--molecules", required=True)
    ap.add_argument("--hashes", default="data/barcodes.csv")
    ap.add_argument("--whitelist", required=True)
    ap.add_argument("--calls", required=True, help="audit/empty_droplet_calls.csv (the bursts)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--n-rep", type=int, default=20)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args(argv)
    from .audit import _load_cells, universe_size
    from .cache import load_molecules
    from .evaluate import load_pairs
    from .pairs import make_pairs
    from .parse import load_hashes

    os.makedirs(a.out, exist_ok=True)
    pd.set_option("display.width", 250, "display.max_columns", 40)
    molecules, _, _, _ = load_molecules(a.molecules)
    df, _, _ = make_pairs(molecules, load_hashes(a.hashes))
    cells = _load_cells(a.whitelist)
    t = tail_table(df, cells, a.seed)
    cols = ["droplets"] + [f"ratio_{x:g}" for x in TAIL_ALPHAS] + ["obs_1e-05", "exp_1e-05"]
    print("== observed / expected tail exceedances in non-cell droplets (1 = calibrated)\n", t[[c for c in cols if c in t.columns]].to_string())
    t.to_csv(f"{a.out}/tail_observed_vs_expected.csv")
    tail_plot(t, f"{a.out}/tail_observed_vs_expected.png")
    bursts = pd.read_csv(a.calls)[["clone", "umis"]]
    d = load_pairs(a.run)
    s, det = spikein(d, bursts, universe_size(a.run), n_rep=a.n_rep, seed=a.seed)
    print(f"\n== spike-in: real empty-droplet bursts ({len(bursts):,} observed, median {bursts.umis.median():.0f} UMIs) added to cells\n", s.to_string())
    print("\nP(a burst is called) by burst size and recipient depth\n", det.to_string())
    s.to_csv(f"{a.out}/spikein_summary.csv")
    det.to_csv(f"{a.out}/spikein_detectability.csv")


if __name__ == "__main__":
    main()
