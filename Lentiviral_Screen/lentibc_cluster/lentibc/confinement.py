"""One-mouse-per-clone test: a real clone (a lentiviral integration lineage with a random 15-base barcode) lives in ONE mouse,
whereas ambient RNA is shared by every mouse in the lane, so clones "called" from ambient scatter across mice.

    python -m lentibc.confinement --h5ad expression.h5ad --run OUT --out OUT/audit/confinement

For clones called in >= 2 mouse-labelled cells, count those confined to a single mouse and compare with a permutation
null that shuffles the mouse labels across all labelled cells (so clone sizes and mouse sizes are preserved). Real,
expanded clones should be confined far above the null; ambient-driven calls should sit near it. It needs per-cell mouse
labels (hashtag classification) and says nothing about clones seen in only one cell. Barcodes with low complexity can
legitimately recur across mice, which would lower observed confinement a little.
"""
import argparse
import os

import numpy as np
import pandas as pd

STRENGTH_BINS = [("<=30 UMIs", 0, 30), ("31-69", 31, 69), ("70-133", 70, 133), (">133", 134, 10 ** 9)]
SIZE_BINS = ((2, 2), (3, 3), (4, 5), (6, 10 ** 9))   # labelled cells per clone; singletons (1 cell) cannot be tested


def confinement(pairs, mouse, n_perm=1000, seed=0, min_cells=2):
    """pairs: DataFrame with cb, clone (one row per called cell-clone pair). mouse: Series barcode -> mouse label.
    Returns a one-row dict of observed vs permutation-null confinement."""
    p = pairs[pairs.cb.isin(mouse.index)].drop_duplicates(["cb", "clone"])
    codes_all, mice = pd.factorize(mouse.astype(str))
    cell_code = pd.Series(codes_all, index=mouse.index)
    cells = pd.Index(p.cb.unique())
    cidx = {c: i for i, c in enumerate(mouse.index)}
    sizes = p.groupby("clone").cb.nunique()
    keep = sizes[sizes >= min_cells].index
    out = {"pairs": len(p), "cells": int(len(cells)), "clones": int(p.clone.nunique()), "clones_tested(>=2 cells)": int(len(keep))}
    if len(keep) == 0:
        return {**out, "confined": 0, "confined_%": np.nan, "null_mean_%": np.nan, "enrichment": np.nan, "perm_p": np.nan}
    sub = p[p.clone.isin(keep)].sort_values("clone")
    idx = np.array([cidx[c] for c in sub.cb])
    sizes_sorted = sub.groupby("clone", sort=True).size()
    offsets = np.r_[0, np.cumsum(sizes_sorted.values)[:-1]]
    mc = cell_code.values
    mins, maxs = np.minimum.reduceat(mc[idx], offsets), np.maximum.reduceat(mc[idx], offsets)
    obs = int((mins == maxs).sum())
    rng = np.random.default_rng(seed)
    null = np.empty(n_perm)
    for i in range(n_perm):
        s = rng.permutation(mc)[idx]
        null[i] = (np.minimum.reduceat(s, offsets) == np.maximum.reduceat(s, offsets)).sum()
    n = len(keep)
    confined_pairs = int(sizes_sorted.values[mins == maxs].sum())
    return {**out, "confined": obs, "confined_%": round(100 * obs / n, 1), "null_mean_%": round(100 * float(null.mean()) / n, 1),
            "enrichment": round(obs / max(float(null.mean()), 1e-9), 2),
            "perm_p": float((np.sum(null >= obs) + 1) / (n_perm + 1)),
            "pairs_in_multi_mouse_clones_%": round(100 * (1 - confined_pairs / len(sub)), 1)}


def _size_label(lo, hi):
    return f"{lo}" if lo == hi else (f">={lo}" if hi >= 10 ** 9 else f"{lo}-{hi}")


def confinement_by_size(pairs, mouse, bins=SIZE_BINS, n_perm=1000, seed=0):
    """Confinement stratified by clone size (labelled cells per clone), each against its own permutation null.

    The null shuffles the mouse labels across all labelled cells, so every clone keeps its size and the six mice keep their real,
    unequal sizes (the chance that two cells share a mouse is sum(p_m^2), 0.24 here, not 1/n_mice). Also reports the share of
    clone-cell pairs that fall in each clone's dominant mouse (observed vs null), which singletons cannot inflate."""
    p = pairs[pairs.cb.isin(mouse.index)].drop_duplicates(["cb", "clone"])
    codes, mice = pd.factorize(mouse.astype(str))
    mc = codes
    cidx = {c: i for i, c in enumerate(mouse.index)}
    size = p.groupby("clone").cb.nunique()
    rng = np.random.default_rng(seed)
    rows = []
    for lo, hi in bins:
        clones = size[(size >= lo) & (size <= hi)].index
        row = {"cells_per_clone": _size_label(lo, hi), "clones": int(len(clones))}
        if len(clones) == 0:
            rows.append(row)
            continue
        sub = p[p.clone.isin(clones)].sort_values("clone")
        idx = np.array([cidx[c] for c in sub.cb])
        sz = sub.groupby("clone", sort=True).size().values
        offsets = np.r_[0, np.cumsum(sz)[:-1]]
        which = np.repeat(np.arange(len(sz)), sz)
        nm = len(mice)

        def stats_for(labels):
            v = labels[idx]
            conf = int((np.minimum.reduceat(v, offsets) == np.maximum.reduceat(v, offsets)).sum())
            dom = np.bincount(which * nm + v, minlength=len(sz) * nm).reshape(len(sz), nm).max(axis=1).sum() / len(sub)
            return conf, dom

        obs_conf, obs_dom = stats_for(mc)
        null = np.array([stats_for(rng.permutation(mc)) for _ in range(n_perm)])
        nc, nd = null[:, 0], null[:, 1]
        n = len(sz)
        sd = float(nc.std()) if nc.std() > 0 else np.nan
        row.update({"confined": obs_conf, "confined_%": round(100 * obs_conf / n, 1), "null_mean_%": round(100 * float(nc.mean()) / n, 2),
                    "enrichment": round(obs_conf / max(float(nc.mean()), 1e-9), 1), "z": round((obs_conf - float(nc.mean())) / sd, 1) if sd == sd else np.nan,
                    "perm_p": float((np.sum(nc >= obs_conf) + 1) / (n_perm + 1)),
                    "pairs_in_dominant_mouse_%": round(100 * obs_dom, 1), "null_pairs_in_dominant_mouse_%": round(100 * float(nd.mean()), 1)})
        rows.append(row)
    return pd.DataFrame(rows).set_index("cells_per_clone")


def nonconfined_clones(pairs, mouse, min_cells=2, low_complexity=0.6):
    """Clones with >= min_cells labelled cells that are NOT confined to one mouse, with barcode complexity (the 15-base barcode
    of a low-complexity clone, e.g. GGGGGGGGGAGGGGG, can legitimately recur across mice)."""
    p = pairs[pairs.cb.isin(mouse.index)].drop_duplicates(["cb", "clone"]).copy()
    p["mouse"] = p.cb.map(mouse.astype(str))
    g = p.groupby("clone")
    out = pd.DataFrame({"cells": g.cb.nunique(), "mice": g.mouse.nunique(), "dominant_mouse_share": g.mouse.agg(lambda s: s.value_counts().iloc[0] / len(s))})
    if "umis" in p:
        out["total_umis"] = g.umis.sum()
    out = out[(out.cells >= min_cells) & (out.mice > 1)].copy()
    bc = pd.Series(out.index.str.split("|", n=1).str[1], index=out.index)
    out["barcode"] = bc
    out["max_base_fraction"] = bc.map(lambda b: max(pd.Series(list(b)).value_counts()) / len(b) if isinstance(b, str) and b else np.nan).round(2)
    out["low_complexity"] = out.max_base_fraction >= low_complexity
    return out.sort_values("cells", ascending=False)


def run_groups_by_size(groups, mouse, n_perm=500, seed=0):
    """Size-stratified confinement for several call sets, so methods are compared at the same clone size."""
    parts = []
    for name, pairs in groups.items():
        t = confinement_by_size(pairs, mouse, n_perm=n_perm, seed=seed).reset_index()
        t.insert(0, "set", name)
        parts.append(t)
    return pd.concat(parts, ignore_index=True)


def run_groups(groups, mouse, n_perm=1000, seed=0):
    rows = []
    for name, pairs in groups.items():
        rows.append({"set": name, **confinement(pairs, mouse, n_perm, seed)})
    return pd.DataFrame(rows).set_index("set")


def main(argv=None):
    import anndata as ad

    ap = argparse.ArgumentParser(prog="lentibc.confinement")
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--run", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--mouse-col", default="Classification")
    ap.add_argument("--n-perm", type=int, default=1000)
    a = ap.parse_args(argv)
    os.makedirs(a.out, exist_ok=True)
    pd.set_option("display.width", 250, "display.max_columns", 30)
    obs = ad.read_h5ad(a.h5ad).obs
    mouse = obs[a.mouse_col].astype(str)
    mouse = mouse[~mouse.isin(["doublet", "negative", "nan"])]
    calls = pd.read_csv(f"{a.run}/clone_calls.csv")
    groups = {"Poisson calls (high tier), all": calls[calls.tier == "high"]}
    for name, lo, hi in STRENGTH_BINS:
        groups[f"Poisson calls, clone UMIs {name}"] = calls[(calls.tier == "high") & calls.umis.between(lo, hi)]
    if calls.tier.isin(["medium", "low"]).any():   # only runs made with --em-tiers
        groups["EM-only extras (medium/low tier)"] = calls[calls.tier.isin(["medium", "low"])]
    pc = f"{a.run}/eval/pair_calls.csv.gz"
    if os.path.exists(pc):
        d = pd.read_csv(pc)
        groups["GMM-only calls (GMM yes, Poisson no)"] = d[d.call_gmm & ~d.call_poisson][["cb", "clone"]]
        groups["NULL-LIKE: called by nobody, 2-5 UMIs"] = d[~d.call_gmm & ~d.call_poisson & ~d.call_em & d.umis.between(2, 5)][["cb", "clone"]]
    res = run_groups(groups, mouse, a.n_perm)
    print(f"mouse-labelled cells: {len(mouse):,} in {mouse.nunique()} mice: {mouse.value_counts().to_dict()}")
    pm = mouse.value_counts(normalize=True)
    print(f"chance that two cells share a mouse = sum(p^2) = {float((pm ** 2).sum()):.3f}\n")
    print(res.to_string())
    res.to_csv(f"{a.out}/confinement.csv")
    by_size = run_groups_by_size(groups, mouse, min(a.n_perm, 500))
    by_size.to_csv(f"{a.out}/confinement_by_size.csv", index=False)
    cols = ["set", "cells_per_clone", "clones", "confined_%", "null_mean_%", "enrichment", "z", "perm_p", "pairs_in_dominant_mouse_%", "null_pairs_in_dominant_mouse_%"]
    print("\n=== stratified by clone size (each stratum against its own permutation null) ===")
    print(by_size[[c for c in cols if c in by_size.columns]].to_string(index=False))
    nc = nonconfined_clones(groups["Poisson calls (high tier), all"], mouse)
    nc.to_csv(f"{a.out}/confinement_nonconfined_poisson_clones.csv")
    print(f"\nPoisson clones with >=2 labelled cells NOT confined to one mouse: {len(nc)} ({int(nc.low_complexity.sum())} with a low-complexity barcode); see confinement_nonconfined_poisson_clones.csv")
    print(f"\nwrote {a.out}/confinement.csv")


if __name__ == "__main__":
    main()
