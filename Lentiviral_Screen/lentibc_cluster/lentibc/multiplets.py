"""Is the low multiplet rate real, or a limit of the Poisson caller?

    python -m lentibc.multiplets --run OUT [--h5ad expression.h5ad] [--out OUT/audit/multiplets]

Three model-light checks (nothing in the run is modified):
 1. sensitivity: plant a second clone of realistic size into real singlet cells and ask how often the caller would have called it
    (analytic: observed count = planted UMIs + ambient draw, tested against the run's own p cutoff). The observed multiplet share
    divided by this recall is the share implied if second clones look like first clones.
 2. lineage scan: cells that share a called clone X form a lineage. A real second integration Y is inherited, so it should show up in
    more sister cells than ambient predicts even when it is weak in each. Every clone Y is tested per lineage (Poisson-binomial tail
    over the sisters, BH over all lineage x clone tests). A planted-clone power table says what the scan could have found.
 3. validation of the multiplets already called: barcode Hamming distance for same-shRNA pairs (<= 4 looks like a barcode error),
    whether the pair recurs together in other cells (inherited double integration) or each clone recurs alone, and, with --h5ad,
    whether the two clones' home mouse (from other cells) matches this cell's mouse.
"""
import argparse
import os

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import poisson

from .background import bh


# ------------------------------------------------------------------ helpers
def poisson_binomial_sf(ps, k):
    """P(S >= k) for S = sum of independent Bernoulli(ps)."""
    ps = np.asarray(ps, float)
    if k <= 0:
        return 1.0
    if k > len(ps):
        return 0.0
    dp = np.zeros(len(ps) + 1)
    dp[0] = 1.0
    for p in ps:
        dp[1:] = dp[1:] * (1 - p) + dp[:-1] * p
        dp[0] *= 1 - p
    return float(dp[k:].sum())


def hamming(a, b):
    return sum(x != y for x, y in zip(a, b)) + abs(len(a) - len(b))


# ------------------------------------------------------------------ 1. sensitivity
def detect_cutoff(t):
    """Effective p-value cutoff of the run's BH procedure: the largest p among called pairs."""
    return float(t.loc[t.present, "p"].max())


def sensitivity(cell_total, f_clone, clone_weight, sizes, p_cut, n_rep=20, scale=1.0, seed=0, min_umi=2):
    """P(a planted second clone is called). cell_total: array of singlet cells' lentiviral UMIs; f_clone: ambient fraction per clone;
    clone_weight: how often each clone is a real clone (sampling weights); sizes: empirical clone sizes (UMIs of called clones).
    Returns a DataFrame with one row per planted draw: depth tercile, planted size, detected."""
    rng = np.random.default_rng(seed)
    T = np.repeat(np.asarray(cell_total, float), n_rep)
    terc = pd.qcut(pd.Series(cell_total).rank(method="first"), 3, labels=["shallow", "middle", "deep"])
    terc = np.repeat(terc.astype(str).values, n_rep)
    k = np.maximum(np.round(rng.choice(np.asarray(sizes, float), size=len(T)) * scale), 1)
    j = rng.choice(len(f_clone), size=len(T), p=np.asarray(clone_weight) / np.sum(clone_weight))
    f = np.asarray(f_clone)[j]
    obs = k + rng.poisson(T * f)
    p = poisson.sf(obs - 1, (T + k) * f)
    return pd.DataFrame({"depth": terc, "size": k, "detected": (obs >= min_umi) & (p <= p_cut)})


def size_bin(k):
    return pd.cut(k, [0, 5, 10, 20, 30, 133, 10 ** 9], labels=["<=5", "6-10", "11-20", "21-30", "31-133", ">133"])


# ------------------------------------------------------------------ 2. lineage scan
def lineage_scan(raw, amb_frac, lineages, min_cells=3, screen_z=2.5):
    """raw: DataFrame cb, clone, umis (all observed pairs). amb_frac: Series clone -> ambient fraction. lineages: {clone X: [cells]}.
    Returns (candidates, n_tests). Candidates are (lineage, Y) pairs whose sister hits exceed the ambient expectation by z > screen_z;
    p is the exact Poisson-binomial tail; q is BH over all lineage x clone tests (the unscreened tests have p well above any
    candidate's, so ranking among candidates is exact for the small p that matter)."""
    cells = pd.Index(raw.cb.unique())
    clones = amb_frac.index
    cpos = {c: i for i, c in enumerate(cells)}
    ypos = {c: i for i, c in enumerate(clones)}
    r = raw[raw.umis >= 1]
    P = sp.csr_matrix((np.ones(len(r)), (r.cb.map(cpos).values, r.clone.map(ypos).values)), shape=(len(cells), len(clones)))
    T = raw.groupby("cb").umis.sum().reindex(cells).values.astype(float)
    f = amb_frac.values.astype(float)
    rows, n_tests = [], 0
    for X, members in lineages.items():
        idx = np.array([cpos[c] for c in members if c in cpos])
        if len(idx) < min_cells:
            continue
        n_tests += len(clones) - 1
        ps = 1 - np.exp(-np.outer(T[idx], f))
        k = np.asarray(P[idx].sum(axis=0)).ravel()
        mu, var = ps.sum(axis=0), (ps * (1 - ps)).sum(axis=0)
        z = (k - mu) / np.sqrt(var + 1e-9)
        for j in np.where((z > screen_z) & (k >= 2))[0]:
            if clones[j] == X:
                continue
            rows.append({"lineage": X, "clone": clones[j], "n_cells": len(idx), "k": int(k[j]), "expected": float(mu[j]),
                         "p": poisson_binomial_sf(ps[:, j], int(k[j]))})
    out = pd.DataFrame(rows, columns=["lineage", "clone", "n_cells", "k", "expected", "p"])
    if len(out):
        out["q"] = bh(out.p.values, max(n_tests, len(out)))
    return out, n_tests


def planted_power(sizes_n, depth_T, f_clone, clone_weight, n_tests, r_list=(0.2, 0.4, 0.6, 0.8), alpha=0.05, n_rep=5, seed=0):
    """Power of the lineage scan to find a planted inherited clone. sizes_n: lineage sizes (one entry per lineage tested);
    depth_T: typical cell_total of sisters (one per lineage). A planted clone is present in each sister with prob r (dropout), plus
    ambient; found when the exact tail p < alpha / n_tests (Bonferroni, slightly conservative vs BH)."""
    rng = np.random.default_rng(seed)
    rows = []
    thr = alpha / max(n_tests, 1)
    w = np.asarray(clone_weight) / np.sum(clone_weight)
    for n, T in zip(sizes_n, depth_T):
        for _ in range(n_rep):
            j = rng.choice(len(f_clone), p=w)
            ps = np.full(n, 1 - np.exp(-T * f_clone[j]))
            for r in r_list:
                present = rng.random(n) < 1 - (1 - ps) * (1 - r)
                k = int(present.sum())
                rows.append({"size": n, "r": r, "found": k >= 2 and poisson_binomial_sf(ps, k) < thr})
    return pd.DataFrame(rows)


def min_detectable_umi(T, f, p_cut, min_umi=2, k_max=400):
    """Smallest planted count k (>= min_umi) the per-cell caller would call in a cell with T lentiviral UMIs for a clone with ambient
    fraction f: smallest k with P(Poisson((T + k) f) >= k) <= p_cut. Vectorised over T and f; k_max where none qualifies."""
    T, f = np.broadcast_arrays(np.asarray(T, float), np.asarray(f, float))
    out = np.full(T.shape, k_max, dtype=int)
    done = np.zeros(T.shape, bool)
    for k in range(min_umi, k_max):
        ok = (~done) & (poisson.sf(k - 1, (T + k) * f) <= p_cut)
        out[ok] = k
        done |= ok
        if done.all():
            break
    return out


def _umi_stat(C, mu):
    """Trimmed pooled-UMI test per clone (columns). C, mu: sisters x clones observed counts and ambient expectations. The sister with
    the highest count for each clone is dropped from both (one ambient burst cannot make a lineage hit); returns (S, E, p)."""
    top = C.argmax(axis=0)
    cols = np.arange(C.shape[1])
    S = C.sum(axis=0) - C[top, cols]
    E = mu.sum(axis=0) - mu[top, cols]
    p = np.where(E > 0, poisson.sf(S - 1, np.maximum(E, 1e-12)), 1.0)
    return S, E, p


def lineage_scan_umi(raw, amb_frac, lineages, min_cells=3, min_total=3):
    """Pooled-UMI version of the lineage scan: more power than sister presence when the clone is common in ambient or has few UMIs per
    sister. Expected UMIs per sister = (cell_total - UMIs of the lineage clone) x ambient fraction. Returns (hits table, n_tests); q is
    BH over every lineage x clone test."""
    cells = pd.Index(raw.cb.unique())
    clones = amb_frac.index
    cpos = {c: i for i, c in enumerate(cells)}
    ypos = {c: i for i, c in enumerate(clones)}
    C = sp.csr_matrix((raw.umis.values.astype(float), (raw.cb.map(cpos).values, raw.clone.map(ypos).values)), shape=(len(cells), len(clones)))
    T = np.asarray(C.sum(axis=1)).ravel()
    f = amb_frac.values.astype(float)
    recs, allp, n_tests = [], [], 0
    for X, members in lineages.items():
        idx = np.array([cpos[c] for c in members if c in cpos])
        if len(idx) < min_cells:
            continue
        block = C[idx].toarray()
        jx = ypos.get(X)
        Tex = T[idx] - (block[:, jx] if jx is not None else 0)
        mu = np.outer(np.maximum(Tex, 1), f)
        S, E, p = _umi_stat(block, mu)
        if jx is not None:
            p[jx] = 1.0
        n_tests += len(clones) - 1
        allp.append(p)
        for j in np.where((S >= min_total) & (p < 1e-3))[0]:
            if clones[j] != X:
                recs.append({"lineage": X, "clone": clones[j], "n_cells": len(idx), "umis_pooled": int(S[j]), "expected": float(E[j]),
                             "cells_with_clone": int((block[:, j] > 0).sum()), "p": float(p[j])})
    out = pd.DataFrame(recs, columns=["lineage", "clone", "n_cells", "umis_pooled", "expected", "cells_with_clone", "p"])
    if len(out):
        pall = np.sort(np.concatenate(allp))
        ranks = np.searchsorted(pall, out.p.values, side="right")          # tests with p <= this p, over every lineage x clone test
        out["q"] = np.minimum(out.p.values * n_tests / np.maximum(ranks, 1), 1.0)   # BH step-up value without the running minimum (slightly conservative)
    return out, n_tests


def planted_power_umi(lineage_T, f_clone, clone_weight, n_tests, p_cut, rates=(0.5, 1, 2, 5), alpha=0.05, n_rep=5, seed=0, min_total=3):
    """Power of the pooled-UMI scan to find a planted inherited clone giving Poisson(m) UMIs per sister (on top of ambient), and, for
    comparison, the share of those sisters in which the per-cell caller would have called it. lineage_T: list of arrays (one per lineage)
    of sisters' ambient exposure."""
    rng = np.random.default_rng(seed)
    thr = alpha / max(n_tests, 1)
    w = np.asarray(clone_weight) / np.sum(clone_weight)
    rows = []
    for T in lineage_T:
        n = len(T)
        for _ in range(n_rep):
            j = rng.choice(len(f_clone), p=w)
            mu = np.asarray(T, float) * f_clone[j]
            for m in rates:
                add = rng.poisson(m, n)
                C = (rng.poisson(mu) + add)[:, None].astype(float)
                S, E, p = _umi_stat(C, mu[:, None])
                cell_called = ((C[:, 0] >= 2) & (poisson.sf(C[:, 0] - 1, (np.asarray(T, float) + add) * f_clone[j]) <= p_cut)).mean()
                rows.append({"size": n, "umis_per_sister": m, "found": bool(S[0] >= min_total and p[0] < thr), "per_cell_called": cell_called})
    return pd.DataFrame(rows)


# ------------------------------------------------------------------ 3. validation of called multiplets
def multiplet_validation(calls, pairs, mouse=None):
    """calls: cell_calls.csv (cell, call); pairs: high-tier clone calls (cb, clone, umis). One row per multiplet cell."""
    multi = calls[calls.call.isin(["multi_same_shRNA", "multi_shRNA"])]
    by_cell = pairs.groupby("cb").clone.apply(list)
    by_clone = pairs.groupby("clone").cb.apply(set)
    home = None
    if mouse is not None:
        s = pairs[pairs.cb.isin(mouse.index)].assign(m=lambda x: x.cb.map(mouse))
        g = s.groupby("clone").m.agg(["nunique", lambda x: x.mode().iat[0]])
        g.columns = ["n", "home"]
        home = g[g.n == 1].home
    rows = []
    for cb, call in zip(multi.cell, multi.call):
        a, b = by_cell[cb][:2]
        sa, sb = by_clone[a] - {cb}, by_clone[b] - {cb}
        ba, bb = a.split("|")[1], b.split("|")[1]
        row = {"cell": cb, "call": call, "clone_a": a, "clone_b": b,
               "umis_a": int(pairs[(pairs.cb == cb) & (pairs.clone == a)].umis.iloc[0]),
               "umis_b": int(pairs[(pairs.cb == cb) & (pairs.clone == b)].umis.iloc[0]),
               "hamming": hamming(ba, bb) if call == "multi_same_shRNA" else np.nan,
               "other_cells_a": len(sa), "other_cells_b": len(sb), "other_cells_both": len(sa & sb)}
        if home is not None and cb in mouse.index:
            row["mouse"] = mouse[cb]
            row["home_a"] = home.get(a, np.nan)
            row["home_b"] = home.get(b, np.nan)
        rows.append(row)
    return pd.DataFrame(rows)


def lambda_table(lams=(0.036, 0.05, 0.1, 0.3, 0.5, 1.0)):
    """Expected share of multiplets among infected cells if integrations are independent Poisson(lambda)."""
    e = np.exp(-np.array(lams))
    return pd.DataFrame({"lambda": lams, "expected_multi_pct": np.round(100 * (1 - e - np.array(lams) * e) / (1 - e), 2)})


def main(argv=None):
    ap = argparse.ArgumentParser(prog="lentibc.multiplets")
    ap.add_argument("--run", required=True)
    ap.add_argument("--out", default=None)
    ap.add_argument("--h5ad", default=None, help="optional expression h5ad with mouse labels (home-mouse column of the validation)")
    ap.add_argument("--mouse-col", default="Classification")
    ap.add_argument("--min-lineage", type=int, default=3)
    ap.add_argument("--q", type=float, default=0.05)
    a = ap.parse_args(argv)
    from .audit import universe_size
    from .background import poisson_test
    from .evaluate import load_pairs

    out = a.out or f"{a.run}/audit/multiplets"
    os.makedirs(out, exist_ok=True)
    pd.set_option("display.width", 220, "display.max_columns", 30)
    d = load_pairs(a.run)
    t = poisson_test(d, 1e-3, 2, universe_size(a.run), "total")
    calls = pd.read_csv(f"{a.run}/cell_calls.csv")
    pairs = pd.read_csv(f"{a.run}/clone_calls.csv")
    pairs = pairs[pairs.tier == "high"].drop_duplicates(["cb", "clone"])
    n_called = int((calls.call != "none").sum())
    n_multi = int(calls.call.isin(["multi_same_shRNA", "multi_shRNA"]).sum())
    obs_share = n_multi / n_called
    print(f"cells with a clone {n_called:,} | multiplets {n_multi} ({100 * obs_share:.2f}%)\n")
    print("expected multiplet share among infected cells if integrations are independent Poisson(lambda):")
    print(lambda_table().to_string(index=False), "\n")

    # 1. sensitivity
    p_cut = detect_cutoff(t)
    amb = d.groupby("clone").amb_frac.first()
    weight = pairs.groupby("clone").size().reindex(amb.index).fillna(0).values + 1e-3
    singles = calls[calls.call == "singlet"]
    T = t.groupby("cb").cell_total.first().reindex(singles.cell).values
    sizes = singles.top_umi.values
    rows = []
    for scale in (1.0, 0.5):
        s = sensitivity(T, amb.values, weight, sizes, p_cut, scale=scale)
        s["bin"] = size_bin(s["size"])
        overall = s.detected.mean()
        rows.append({"second_clone_size": f"as first clones x{scale:g}", "recall": round(overall, 3),
                     "implied_multi_pct": round(100 * obs_share / overall, 2),
                     **{f"recall_{k}": round(v, 3) for k, v in s.groupby("depth").detected.mean().items()}})
        if scale == 1.0:
            s.groupby(["bin", "depth"], observed=True).detected.mean().round(3).unstack().to_csv(f"{out}/recall_by_size_depth.csv")
    sens = pd.DataFrame(rows)
    sens.to_csv(f"{out}/sensitivity_implied_rate.csv", index=False)
    print(f"1. SENSITIVITY (detection p cutoff {p_cut:.2e}): chance a planted second clone would be called")
    print(sens.to_string(index=False), "\n")

    # 2. lineage scan
    lin = pairs.groupby("clone").cb.apply(list).to_dict()
    scan, n_tests = lineage_scan(d, amb, lin, a.min_lineage)
    scan.to_csv(f"{out}/lineage_scan.csv", index=False)
    tested = {X: m for X, m in lin.items() if len(m) >= a.min_lineage}
    sig = scan[scan.q < a.q] if len(scan) else scan
    sig_lin = set(sig.lineage) if len(sig) else set()
    cells_in_sig = sum(len(tested[x]) for x in sig_lin)
    cells_tested = sum(len(m) for m in tested.values())
    multi_cells = set(calls[calls.call.isin(["multi_same_shRNA", "multi_shRNA"])].cell)
    called_multi_lin = {X for X, m in tested.items() if multi_cells & set(m)}
    print(f"2. LINEAGE SCAN: {len(tested)} lineages with >= {a.min_lineage} cells ({cells_tested:,} cells), {n_tests:,} lineage x clone tests")
    print(f"   lineages with a significant second clone (q < {a.q}): {len(sig_lin)} ({100 * len(sig_lin) / max(len(tested), 1):.1f}%), "
          f"covering {cells_in_sig:,} cells ({100 * cells_in_sig / max(cells_tested, 1):.1f}% of cells in tested lineages)")
    print(f"   lineages containing a per-cell multiplet call: {len(called_multi_lin)} ({100 * len(called_multi_lin) / max(len(tested), 1):.1f}%)")
    print(f"   overlap (scan finds a second clone in a lineage that also has a called multiplet): {len(sig_lin & called_multi_lin)}")
    if len(sig):
        print(sig.sort_values("q").head(15).to_string(index=False))
    sizes_n = np.array([len(m) for m in tested.values()])
    dep = np.array([t[t.cb.isin(m)].groupby("cb").cell_total.first().median() for m in tested.values()])
    pw = planted_power(sizes_n, dep, amb.values, weight, n_tests)
    pw["lineage_size"] = pd.cut(pw["size"], [2, 5, 10, 30, 100, 10 ** 6], labels=["3-5", "6-10", "11-30", "31-100", ">100"])
    power = pw.groupby(["lineage_size", "r"], observed=True).found.mean().round(2).unstack()
    power.to_csv(f"{out}/power_planted.csv")
    print("\n   power to find a planted inherited clone (rows: lineage size; columns: per-cell dropout-free presence r):")
    print(power.to_string(), "\n")

    # 2b. pooled-UMI lineage scan (more power for weak or ambient-common second clones)
    scan_u, n_tests_u = lineage_scan_umi(d, amb, lin, a.min_lineage)
    scan_u.to_csv(f"{out}/lineage_scan_umi.csv", index=False)
    sig_u = scan_u[scan_u.q < a.q] if len(scan_u) else scan_u
    lin_u = set(sig_u.lineage) if len(sig_u) else set()
    cells_u = sum(len(tested[x]) for x in lin_u)
    print(f"2b. POOLED-UMI LINEAGE SCAN: {n_tests_u:,} tests | significant second clones (q < {a.q}): {len(sig_u)} in {len(lin_u)} lineages "
          f"({100 * len(lin_u) / max(len(tested), 1):.1f}% of lineages, {cells_u:,} cells = {100 * cells_u / max(cells_tested, 1):.1f}%)")
    print(f"    overlap with lineages that contain a called multiplet: {len(lin_u & called_multi_lin)}")
    if len(sig_u):
        print(sig_u.sort_values("q").head(15).to_string(index=False))
    exposures = []
    for X, m in tested.items():
        sub = t[t.cb.isin(m)].groupby("cb").cell_total.first()
        xu = pairs[(pairs.clone == X) & pairs.cb.isin(m)].set_index("cb").umis.reindex(sub.index).fillna(0)
        exposures.append(np.maximum((sub - xu).values, 1))
    pu = planted_power_umi(exposures, amb.values, weight, n_tests_u, p_cut)
    pu["lineage_size"] = pd.cut(pu["size"], [2, 5, 10, 30, 100, 10 ** 6], labels=["3-5", "6-10", "11-30", "31-100", ">100"])
    pw2 = pu.groupby(["lineage_size", "umis_per_sister"], observed=True)[["found", "per_cell_called"]].mean().round(2).unstack()
    pw2.to_csv(f"{out}/power_planted_umi.csv")
    print("\n    planted inherited clone giving Poisson(m) UMIs per sister: P(scan finds it) by lineage size, and the share of sisters in which")
    print("    the per-cell caller would have called it (does not depend on lineage size):")
    print(pw2.to_string(), "\n")

    # 2c. what UMI count does the per-cell caller need? (answers 'is ~10 UMIs the right line?')
    rng = np.random.default_rng(1)
    Ts = rng.choice(T, 20000)
    js = rng.choice(len(amb), 20000, p=weight / weight.sum())
    fj = amb.values[js]
    kmin = min_detectable_umi(Ts, fj, p_cut)
    df = pd.DataFrame({"depth": pd.qcut(pd.Series(Ts).rank(method="first"), 3, labels=["shallow", "middle", "deep"]).astype(str),
                       "clone_ambient": pd.qcut(pd.Series(fj).rank(method="first"), 3, labels=["rare", "mid", "common"]).astype(str), "kmin": kmin})
    km = df.groupby(["clone_ambient", "depth"]).kmin.median().unstack()[["shallow", "middle", "deep"]].reindex(["rare", "mid", "common"])
    km.to_csv(f"{out}/min_detectable_umi.csv")
    print("2c. MEDIAN UMIs a second clone needs to be called per cell (rows: how common the clone is in ambient; columns: cell depth):")
    print(km.to_string(), "\n")

    # 3. validation of called multiplets
    mouse = None
    if a.h5ad:
        import anndata as ad

        mouse = ad.read_h5ad(a.h5ad, backed="r").obs[a.mouse_col].astype(str)
        mouse = mouse[~mouse.isin(["doublet", "negative", "nan"])]
    val = multiplet_validation(calls, pairs, mouse)
    val.to_csv(f"{out}/multiplet_validation.csv", index=False)
    same = val[val.call == "multi_same_shRNA"]
    print(f"3. CALLED MULTIPLETS ({len(val)}): same-shRNA pairs with barcode Hamming distance <= 4 (likely errors): "
          f"{int((same.hamming <= 4).sum())} of {len(same)}")
    print(f"   pair recurs together in other cells: {int((val.other_cells_both > 0).sum())} of {len(val)}; "
          f"each clone seen alone elsewhere (no co-occurrence): {int(((val.other_cells_both == 0) & ((val.other_cells_a > 0) | (val.other_cells_b > 0))).sum())}; "
          f"neither clone seen in any other cell: {int(((val.other_cells_a == 0) & (val.other_cells_b == 0)).sum())}")
    print(f"\nwrote {out}/ (sensitivity_implied_rate.csv, recall_by_size_depth.csv, lineage_scan.csv, power_planted.csv, multiplet_validation.csv)")


if __name__ == "__main__":
    main()
