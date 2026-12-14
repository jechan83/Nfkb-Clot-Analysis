"""Validation audits on a finished lentibc run (and, for `null`, its saved molecule cache).

    python -m lentibc.audit exposure     --run out_final_filt
    python -m lentibc.audit disagreement --run out_final_filt        (needs eval/pair_calls.csv.gz from lentibc.evaluate)
    python -m lentibc.audit sensitivity --molecules out_final_filt/molecules.pkl.gz --whitelist data/barcodes-filt.tsv.gz
    python -m lentibc.audit empties --molecules out_final_filt/molecules.pkl.gz --whitelist data/barcodes-filt.tsv.gz
    python -m lentibc.audit null --molecules out_final_filt/molecules.pkl.gz --hashes data/barcodes.csv \\
                                 --whitelist data/barcodes-filt.tsv.gz --out out_final_filt/audit

Results are printed and written to <run>/audit/. These are checks of a model against itself and against held-out
non-cell droplets; none of them is ground truth.
"""
import argparse
import gzip
import os

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import poisson

from .background import call_presence, poisson_test
from .cache import load_molecules
from .evaluate import em_call, gmm2d_call, gmm_call, load_pairs, poisson_call, zt_poisson_rate
from .obs import read_matrix
from .pairs import make_pairs
from .parse import load_hashes


def universe_size(run):
    """Number of hypotheses = cells in the cell list x clones (every pair, including zero counts)."""
    m, cells, clones = read_matrix(run, "clone_counts_raw")
    return len(cells) * len(clones)


def _q(x, qs=(0.1, 0.5, 0.9)):
    return [round(float(v), 2) for v in np.quantile(x, qs)] if len(x) else []


def exposure_audit(run, alpha=1e-3, min_umi=2):
    """Does excluding a cell's called clones from its ambient exposure change the Poisson calls, and where?"""
    d = load_pairs(run)
    m = universe_size(run)
    tot = poisson_test(d, alpha, min_umi, m, "total")
    exc = poisson_test(d, alpha, min_umi, m, "excl_called")
    d = d.assign(present_total=tot.present.values, present_excl=exc.present.values,
                 expected_excl=exc.expected.values, p_total=tot.p.values, p_excl=exc.p.values)
    d["depth_q"] = pd.qcut(d.groupby("cb").cell_total.transform("first").rank(method="first"), 4,
                           labels=["Q1 shallow", "Q2", "Q3", "Q4 deep"])
    gained, lost = d.present_excl & ~d.present_total, d.present_total & ~d.present_excl
    by_depth = d.groupby("depth_q", observed=True).apply(lambda g: pd.Series({
        "pairs_called_total": int(g.present_total.sum()), "pairs_called_excl": int(g.present_excl.sum()),
        "gained": int((g.present_excl & ~g.present_total).sum()), "lost": int((g.present_total & ~g.present_excl).sum()),
        "median_cell_total": float(g.cell_total.median())}), include_groups=False)
    # the pairs with >= 10 UMIs that the total-exposure test leaves uncalled (the 24,071 in the first full run)
    hi = d[(d.umis >= 10) & ~d.present_total]
    hi_new = hi[hi.present_excl]
    summary = pd.Series({
        "universe_hypotheses": m, "observed_pairs": len(d), "calls_total": int(d.present_total.sum()),
        "calls_excl_called": int(d.present_excl.sum()), "gained": int(gained.sum()), "lost": int(lost.sum()),
        "uncalled_pairs_with_>=10_UMIs": len(hi), "of_which_called_under_excl_called": len(hi_new),
        "obs_over_exp_quantiles_10_50_90_uncalled_>=10_total_exposure": _q(hi.umis / hi.expected),
        "obs_over_exp_quantiles_10_50_90_uncalled_>=10_excl_exposure": _q(hi.umis / hi.expected_excl),
        "gained_pairs_UMI_quantiles_10_50_90": _q(d.umis[gained]),
        "gained_pairs_clones": int(d.clone[gained].nunique()),
        "gained_pairs_in_cells_with_a_total_exposure_call": float(d.cb[gained].isin(d.cb[d.present_total]).mean()) if gained.any() else 0.0,
    })
    return summary, by_depth, d[gained][["cb", "clone", "umis", "expected", "expected_excl", "p_total", "p_excl"]]


def disagreement_audit(run):
    """Profile the pairs on which the callers disagree (needs eval/pair_calls.csv.gz)."""
    d = pd.read_csv(f"{run}/eval/pair_calls.csv.gz")
    P, E, G = (d[c].values.astype(bool) for c in ("call_poisson", "call_em", "call_gmm"))
    cell_depth = d.groupby("cb").cell_total.transform("first")
    in_called_cell = d.cb.isin(d.cb[P])
    groups = {"Poisson-called": P, "EM-only (EM yes, Poisson no)": E & ~P, "Poisson-only (Poisson yes, EM no)": P & ~E,
              "GMM-only (GMM yes, Poisson no, EM no)": G & ~P & ~E, "called by nobody": ~P & ~E & ~G}
    rows = []
    for name, mask in groups.items():
        x = d[mask]
        top5 = x.clone.value_counts().head(5).sum() / max(len(x), 1)
        rows.append({"group": name, "pairs": len(x), "cells": x.cb.nunique(), "UMIs_p10": _q(x.umis)[0] if len(x) else np.nan,
                     "UMIs_median": float(x.umis.median()) if len(x) else np.nan,
                     "expected_median": float(x.expected.median()) if len(x) else np.nan,
                     "obs_over_exp_median": float((x.umis / x.expected).median()) if len(x) else np.nan,
                     "cell_depth_median": float(cell_depth[mask].median()) if len(x) else np.nan,
                     "share_in_cells_that_have_a_Poisson_call": float(in_called_cell[mask].mean()) if len(x) else np.nan,
                     "top5_clones_share": float(top5), "clones": x.clone.nunique()})
    return pd.DataFrame(rows).set_index("group")


ALPHAS = (1e-1, 1e-2, 1e-3, 1e-4, 1e-5)
DEPTH_BINS = [("1", 1, 1), ("2-3", 2, 3), ("4-9", 4, 9), ("10-49", 10, 49), ("50+", 50, 10 ** 9)]


def _block_stats(X, f, label, note, alpha=1e-3, min_umi=2):
    """Null calibration of the Poisson-vs-ambient test on a block of droplets X (droplets x clones, sparse counts).

    expected = droplet depth x ambient fraction f (estimated on a disjoint set of droplets). Under a correct null the
    fraction of ALL (droplet, clone) pairs, zeros included, with p < a is <= a (<1 x a for discrete counts).
    dispersion_index = mass-weighted Pearson chi-square per pair over all pairs (1 = Poisson; >1 overdispersed)."""
    n, K = X.shape
    depth = np.asarray(X.sum(axis=1)).ravel().astype(float)
    c = X.tocoo()
    i, j, k = c.row, c.col, c.data.astype(float)
    e = depth[i] * f[j]
    p = poisson.sf(k - 1, e)
    universe = n * K
    exp_all = float(depth.sum() * f.sum())  # sum of expected over every pair
    chi2 = float((((k - e) ** 2) / e).sum() + (exp_all - e.sum()))  # zeros contribute their expectation
    out = {"setting": label, "droplets": n, "mean_depth": round(float(depth.mean()), 2), "universe_pairs": universe,
           "mean_observed_over_expected": round(float(k.sum() / exp_all), 3), "dispersion_index": round(chi2 / universe, 3),
           "phi_estimate": round(estimate_phi(X, f), 3), "note": note}
    for a_ in ALPHAS:
        out[f"exceed_{a_:g}"] = int((p < a_).sum())
        out[f"ratio_{a_:g}"] = round(float((p < a_).sum() / universe / a_), 3)
    from .background import call_presence, poisson_test
    t = pd.DataFrame({"cb": i, "umis": k, "cell_total": depth[i], "amb_frac": f[j]})
    tt = poisson_test(t, alpha, min_umi, universe, "total")
    out["calls_pipeline_settings"] = int(tt.present.sum())
    calls = pd.DataFrame({"droplet": i[tt.present.values], "clone_index": j[tt.present.values], "umis": k[tt.present.values],
                          "expected": tt.expected.values[tt.present.values], "droplet_depth": depth[i[tt.present.values]]})
    return out, calls


def null_audit(df, cells, seed=0, targets=(50, 100, 200, 500), n_pseudo=1000):
    """Held-out empty-droplet negative control. df: cb, clone, umis for ALL barcodes; cells = barcodes to exclude.

    Empties are split 50/50: the ambient profile is estimated on one half and the test is run on the other. Direct
    validation covers only the depths empties reach (see mean_depth / strata); deeper depths use pseudo-droplets
    (disjoint groups of held-out empties summed to a target depth), which hide droplet-to-droplet heterogeneity, so a
    pass there is necessary, not sufficient. Empties may contain real low-quality cells: calls there are not all false."""
    rng = np.random.default_rng(seed)
    clones = np.array(sorted(df.clone.unique()))
    cj = {c: j for j, c in enumerate(clones)}
    K = len(clones)
    emp = df[~df.cb.isin(cells)]
    ids = np.array(sorted(emp.cb.unique()))
    rng.shuffle(ids)
    train_ids = set(ids[: len(ids) // 2])
    test_ids = ids[len(ids) // 2:]
    train, test = emp[emp.cb.isin(train_ids)], emp[~emp.cb.isin(train_ids)]
    amb = train.groupby("clone").umis.sum().reindex(clones).fillna(0).values
    f = (amb + 0.5) / (amb.sum() + 0.5 * K)  # same pseudocount as background.call_presence
    tix = {c: r for r, c in enumerate(test_ids)}
    X = sp.csr_matrix((test.umis.values, (test.cb.map(tix).values, test.clone.map(cj).values)), shape=(len(test_ids), K))
    depth = np.asarray(X.sum(axis=1)).ravel()
    rows, call_tables = [], []
    r, c_ = _block_stats(X, f, "held-out empties (all)", "direct: real droplets")
    rows.append(r); call_tables.append(("held-out empties (all)", c_, test_ids))
    for name, lo, hi in DEPTH_BINS:
        sel = np.where((depth >= lo) & (depth <= hi))[0]
        if len(sel) >= 20:
            r, c_ = _block_stats(X[sel], f, f"held-out empties, depth {name}", "direct: real droplets")
            rows.append(r); call_tables.append((r["setting"], c_, test_ids[sel]))
    mean_depth = max(float(depth.mean()), 1e-9)
    for T in targets:
        g = int(np.ceil(T / mean_depth))
        n_groups = min(n_pseudo, len(test_ids) // g)
        if n_groups < 20:
            continue
        perm = rng.permutation(len(test_ids))[: n_groups * g].reshape(n_groups, g)
        G = sp.csr_matrix((np.ones(perm.size), (np.repeat(np.arange(n_groups), g), perm.ravel())), shape=(n_groups, len(test_ids)))
        r, _ = _block_stats(G @ X, f, f"pseudo-droplets, target depth {T}", "POOLED empties: not direct validation")
        rows.append(r)
    # mean calibration by clone abundance on the held-out empties
    expected = depth.sum() * f
    observed = np.asarray(X.sum(axis=0)).ravel()
    q = pd.qcut(pd.Series(f).rank(method="first"), 4, labels=["rarest 25%", "25-50%", "50-75%", "most abundant 25%"])
    by_abundance = pd.DataFrame({"observed": observed, "expected": expected, "q": q}).groupby("q", observed=True).sum()
    by_abundance["observed_over_expected"] = by_abundance.observed / by_abundance.expected
    calls = pd.concat([cc.assign(setting=lab, barcode=ids_[cc.droplet.values] if len(cc) else [], clone=clones[cc.clone_index.values] if len(cc) else [])
                       for lab, cc, ids_ in call_tables[:1]], ignore_index=True)
    return pd.DataFrame(rows).set_index("setting"), by_abundance, calls


def estimate_phi(X, f):
    """Method-of-moments overdispersion of the ambient null on droplets X (droplets x clones, sparse counts); 0 = Poisson.

    e = depth x f uses each droplet's realised total, which removes some variance (the clone counts must sum to the
    depth). For a gamma-Poisson background, E[(k - e)^2] = e (1 - f) + phi e^2 c with c = (1 - f)^2 + sum_{l != j} f_l^2,
    so phi = sum_all [(k - e)^2 - e (1 - f)] / sum_all [e^2 c]  (zeros included). Assumes clones vary independently
    given the depth; a droplet dominated by one clone (clumpy ambient) violates this, so treat the value as an effective
    overdispersion, not a fitted mechanism."""
    depth = np.asarray(X.sum(axis=1)).ravel().astype(float)
    if X.shape[0] == 0 or depth.sum() == 0:
        return float("nan")  # no droplets at this depth: nothing to estimate
    c = X.tocoo()
    e = depth[c.row] * f[c.col]
    k = c.data.astype(float)
    sum_sq = float(((k - e) ** 2 - e ** 2).sum()) + (depth ** 2).sum() * (f ** 2).sum()  # sum_all (k - e)^2
    sum_pois = depth.sum() * float((f * (1 - f)).sum())
    cj = (1 - f) ** 2 + ((f ** 2).sum() - f ** 2)
    den = (depth ** 2).sum() * float((f ** 2 * cj).sum())
    return max((sum_sq - sum_pois) / den, 0.0)


def sensitivity_audit(df, cells, caps=(5, 10, 20), phi_grid=(0.5, 1, 2, 5, 10, 20), alpha=1e-3, min_umi=2):
    """How fragile are the cell calls to a heavier-tailed or cleaner ambient null?

    Re-calls with (a) the ambient profile estimated only from shallow empties and (b) a negative-binomial null whose
    overdispersion phi is estimated from non-cell droplets. Returns (summary, retention of baseline calls by UMI stratum, phis)."""
    clones = np.array(sorted(df.clone.unique()))
    cj = {c: j for j, c in enumerate(clones)}
    K = len(clones)
    emp = df[~df.cb.isin(cells)]
    ids = np.array(sorted(emp.cb.unique()))
    tix = {c: r for r, c in enumerate(ids)}
    X = sp.csr_matrix((emp.umis.values, (emp.cb.map(tix).values, emp.clone.map(cj).values)), shape=(len(ids), K))
    depth = np.asarray(X.sum(axis=1)).ravel()
    amb = np.asarray(X.sum(axis=0)).ravel()
    f = (amb + 0.5) / (amb.sum() + 0.5 * K)
    phis = {"all empties": estimate_phi(X, f)}
    for lo in (4, 10):
        phis[f"empties with depth >= {lo}"] = estimate_phi(X[np.where(depth >= lo)[0]], f)
    runs = {"baseline Poisson (ambient from all empties)": {}}
    for cap in caps:
        runs[f"Poisson, ambient from empties with <= {cap} UMIs"] = {"ambient_max_depth": cap}
    for ph in phi_grid:
        runs[f"negative binomial, phi = {ph:g}"] = {"phi": ph}
    for name, ph in phis.items():
        if np.isfinite(ph):
            runs[f"negative binomial, phi = {ph:.1f} (estimated from {name})"] = {"phi": ph}
    keys = {}
    base_d = None
    for label, kw in runs.items():
        d, _ = call_presence(df, cells, alpha, min_umi, "all", "total", **kw)
        keys[label] = set(zip(d.cb[d.present], d.clone[d.present]))
        if base_d is None:
            base_d = d
    base_keys = keys[next(iter(runs))]
    umi = base_d.set_index(["cb", "clone"]).umis
    strata = [("2-9", 2, 9), ("10-49", 10, 49), ("50-199", 50, 199), ("200+", 200, 10 ** 9)]
    rows, ret = [], {}
    for label, ks in keys.items():
        rows.append({"run": label, "calls": len(ks), "kept_from_baseline": len(ks & base_keys),
                     "pct_of_baseline_kept": round(100 * len(ks & base_keys) / max(len(base_keys), 1), 1),
                     "gained_vs_baseline": len(ks - base_keys)})
        ret[label] = {f"UMIs {n}": round(100 * np.mean([(k in ks) for k in base_keys if lo <= umi[k] <= hi] or [np.nan]), 1)
                      for n, lo, hi in strata}
    sizes = {f"UMIs {n}": sum(1 for k in base_keys if lo <= umi[k] <= hi) for n, lo, hi in strata}
    summary = pd.DataFrame(rows).set_index("run")
    retention = pd.DataFrame(ret).T
    retention.loc["(baseline calls in stratum)"] = sizes
    return summary, retention, phis


def empty_droplet_calls(df, cells, seed=0, alpha=1e-3, min_umi=2):
    """Calls the pipeline's test makes on EVERY non-cell droplet (two-fold cross-fitting: each half of the empties is
    scored with the ambient profile estimated on the other half). A droplet with a clone-dominated call is either a
    real low-quality cell the cell list excluded or a debris/lysed-cell droplet; compare its gene-expression library
    size, gene count and mitochondrial fraction with cells and with uncalled empties to tell which."""
    clones = np.array(sorted(df.clone.unique()))
    cj = {c: j for j, c in enumerate(clones)}
    K = len(clones)
    emp = df[~df.cb.isin(cells)]
    ids = np.array(sorted(emp.cb.unique()))
    rng = np.random.default_rng(seed)
    rng.shuffle(ids)
    halves = [ids[::2], ids[1::2]]
    depth_all = emp.groupby("cb").umis.sum()
    out = []
    for fold, (train_ids, test_ids) in enumerate([(halves[0], halves[1]), (halves[1], halves[0])]):
        amb = emp[emp.cb.isin(set(train_ids))].groupby("clone").umis.sum().reindex(clones).fillna(0).values
        f = (amb + 0.5) / (amb.sum() + 0.5 * K)
        te = emp[emp.cb.isin(set(test_ids))]
        tix = {c: r for r, c in enumerate(test_ids)}
        X = sp.csr_matrix((te.umis.values, (te.cb.map(tix).values, te.clone.map(cj).values)), shape=(len(test_ids), K))
        _, calls = _block_stats(X, f, f"fold {fold}", "", alpha, min_umi)
        calls["barcode"] = test_ids[calls.droplet.values]
        calls["clone"] = clones[calls.clone_index.values]
        calls["fold"] = fold
        out.append(calls[["barcode", "clone", "umis", "expected", "droplet_depth", "fold"]])
    calls = pd.concat(out, ignore_index=True)
    calls["clone_share_of_droplet"] = calls.umis / calls.droplet_depth
    summary = pd.Series({"non_cell_droplets": len(ids), "droplets_with_a_call": calls.barcode.nunique(),
                         "calls": len(calls), "median_called_clone_UMIs": float(calls.umis.median()),
                         "median_droplet_depth_of_called": float(calls.droplet_depth.median()),
                         "median_clone_share_of_called_droplet": float(calls.clone_share_of_droplet.median()),
                         "uncalled_empties_median_depth": float(depth_all[~depth_all.index.isin(calls.barcode)].median())})
    return calls.sort_values("umis", ascending=False), summary


def benchmark_table(run, null_calls_rate=None, thinning_retention=None):
    """One table, metrics grouped by how independent they are of the caller being judged.

    model-based: derived from the same ambient model (observed/expected) or from a prior (multi-clone rate vs low MOI).
    independent: measured on data the caller did not fit (held-out non-cell droplets, molecule thinning). These were run
    for the Poisson caller only; "n/a" elsewhere. This is a comparative validation of specificity, consistency and
    sensitivity proxies, NOT a precision/recall measurement: there is no ground truth for real data."""
    import time
    d = load_pairs(run)
    pairs = len(d)
    calls, secs = {}, {}

    def run_(name, fn):
        t = time.perf_counter()
        calls[name] = np.asarray(fn(), dtype=bool)
        secs[name] = round(time.perf_counter() - t, 1)

    run_("Poisson, BH over observed pairs (pre-0.3.0)", lambda: poisson_call(d, universe="observed"))
    run_("Poisson, BH over all cell x clone pairs (0.3.0 default)", lambda: poisson_call(d))
    run_("Poisson, exposure excluding called clones", lambda: poisson_call(d, exposure="excl_called"))
    run_("negative binomial, phi = 1", lambda: poisson_call(d, phi=1.0))
    run_("EM mixture (noise = zero-truncated Poisson + lognormal signal)", lambda: em_call(d, init_present=calls["Poisson, BH over all cell x clone pairs (0.3.0 default)"])[0])
    run_("GMM 1-D on log2 UMI (pooled)", lambda: gmm_call(d)[0])
    run_("GMM 2-D on (log2 UMI, log2 expected)", lambda: gmm2d_call(d)[0])
    run_("fixed cutoff >= 5 UMIs", lambda: d.umis.values >= 5)
    run_("fixed cutoff >= 10 UMIs", lambda: d.umis.values >= 10)
    ref = calls["Poisson, BH over all cell x clone pairs (0.3.0 default)"]
    cells_all = d.cb.unique()
    rows = []
    for name, p in calls.items():
        n_per_cell = d[p].groupby("cb").size()
        lam = zt_poisson_rate(n_per_cell.mean()) if len(n_per_cell) else np.nan
        dis = p & ~ref
        rows.append({"caller": name, "model: pairs called": int(p.sum()), "model: cells with a call": len(n_per_cell),
                     "model: % called cells with >=2 clones": round(100 * float((n_per_cell >= 2).mean()), 1) if len(n_per_cell) else np.nan,
                     "model: implied infections/cell": round(float(lam), 2) if lam == lam else np.nan,
                     "model: median UMIs of calls": float(d.umis[p].median()) if p.any() else np.nan,
                     "agreement: Jaccard with Poisson (0.3.0)": round(float((p & ref).sum() / max((p | ref).sum(), 1)), 3),
                     "agreement: obs/expected median of calls Poisson rejects": round(float((d.umis[dis] / d.expected[dis]).median()), 2) if dis.any() else np.nan,
                     "independent: calls per held-out empty droplet": null_calls_rate if name.startswith("Poisson, BH over all") else "n/a",
                     "independent: % of calls kept at 50% molecule thinning": thinning_retention if name.startswith("Poisson, BH over all") else "n/a",
                     "runtime s": secs[name]})
    return pd.DataFrame(rows).set_index("caller")


def _load_cells(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        return {l.strip().split(",")[0].split("\t")[0] for l in fh if l.strip()}


def main(argv=None):
    ap = argparse.ArgumentParser(prog="lentibc.audit")
    ap.add_argument("what", choices=["exposure", "disagreement", "null", "sensitivity", "empties", "benchmark"])
    ap.add_argument("--run", help="finished run folder (exposure, disagreement)")
    ap.add_argument("--molecules", help="molecule cache (null)")
    ap.add_argument("--hashes", default="data/barcodes.csv")
    ap.add_argument("--whitelist", help="cell list (null)")
    ap.add_argument("--out", default=None)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--empty-call-rate", type=float, default=None, help="benchmark: calls per held-out empty droplet (from audit null)")
    ap.add_argument("--thinning-retention", type=float, default=None, help="benchmark: %% of calls kept at 50%% thinning (from robustness)")
    a = ap.parse_args(argv)
    out = a.out or (f"{a.run}/audit" if a.run else os.path.join(os.path.dirname(os.path.abspath(a.molecules)), "audit"))
    os.makedirs(out, exist_ok=True)
    pd.set_option("display.width", 220, "display.max_columns", 40)
    if a.what == "benchmark":
        t = benchmark_table(a.run, null_calls_rate=a.empty_call_rate, thinning_retention=a.thinning_retention)
        print(t.T.to_string()); t.to_csv(f"{out}/benchmark_table.csv")
    elif a.what == "empties":
        molecules, _, _, _ = load_molecules(a.molecules)
        df, _, _ = make_pairs(molecules, load_hashes(a.hashes))
        calls, summ = empty_droplet_calls(df, _load_cells(a.whitelist), a.seed)
        print(summ.to_string()); calls.to_csv(f"{out}/empty_droplet_calls.csv", index=False)
        print(f"\nwrote {out}/empty_droplet_calls.csv ({calls.barcode.nunique()} barcodes): join these with the gene-expression "
              "library size / genes / %mito of the raw matrix and compare with cells and uncalled empties")
    elif a.what == "sensitivity":
        molecules, _, _, _ = load_molecules(a.molecules)
        df, _, _ = make_pairs(molecules, load_hashes(a.hashes))
        summary, retention, phis = sensitivity_audit(df, _load_cells(a.whitelist))
        print("overdispersion phi estimated from non-cell droplets:", {k: round(v, 3) for k, v in phis.items()})
        print("\n", summary.to_string()); print("\npercent of baseline calls still called, by the baseline call's UMI count\n", retention.to_string())
        summary.to_csv(f"{out}/sensitivity_summary.csv"); retention.to_csv(f"{out}/sensitivity_retention.csv")
    elif a.what == "null":
        molecules, _, _, _ = load_molecules(a.molecules)
        df, _, _ = make_pairs(molecules, load_hashes(a.hashes))
        tab, by_ab, calls = null_audit(df, _load_cells(a.whitelist), a.seed)
        show = ["droplets", "mean_depth", "mean_observed_over_expected", "dispersion_index", "phi_estimate", "ratio_0.01", "ratio_0.001", "ratio_0.0001", "calls_pipeline_settings", "note"]
        print(tab[show].to_string()); print("\nmean calibration by clone abundance (held-out empties)\n", by_ab.round(3).to_string())
        print(f"\ncalls on held-out empties (pipeline settings): {len(calls)} -> {out}/null_calls.csv (may include real low-quality cells)")
        tab.to_csv(f"{out}/null_calibration.csv"); by_ab.to_csv(f"{out}/null_mean_by_abundance.csv"); calls.to_csv(f"{out}/null_calls.csv", index=False)
    elif a.what == "exposure":
        summary, by_depth, gained = exposure_audit(a.run)
        print(summary.to_string()); print("\nby cell-depth quartile\n", by_depth.to_string())
        summary.to_csv(f"{out}/exposure_summary.csv", header=["value"]); by_depth.to_csv(f"{out}/exposure_by_depth.csv")
        gained.to_csv(f"{out}/exposure_gained_pairs.csv", index=False)
    else:
        t = disagreement_audit(a.run)
        print(t.round(3).T.to_string()); t.to_csv(f"{out}/disagreement_profile.csv")


if __name__ == "__main__":
    main()
