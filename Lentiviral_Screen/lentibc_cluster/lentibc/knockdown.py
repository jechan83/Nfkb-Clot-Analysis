"""Knockdown consistency: do cells assigned shRNA S express the target of S at a lower level than control cells?

    python -m lentibc.knockdown --h5ad allmice-noSCT.h5ad --run OUT --out OUT/audit/knockdown

This is an orthogonal check of the shRNA assignment (not of the 15-base clone identity: two clones carrying the same
hairpin show the same knockdown). It cannot prove an assignment right (a hairpin may fail, a target may be barely
expressed) and a missing effect does not prove it wrong. Effects are estimated per hairpin against control hairpins
(shRenilla, shPatch). CONTROL DESIGN matters: controls drawn from inside a weak evidence set are themselves weak and
contaminated (some are not controls), which dilutes the contrast toward zero. The default therefore uses one shared set of
high-confidence controls (control singlets with a top clone above 133 UMIs, and, if given, the same call in your earlier
assignment); the within-set controls version is kept as a sensitivity analysis. A placebo (cells with no call, labelled by
their unique top ambient clone) must come out null under the design in use.

UNITS: the effect (beta_log1p) is the coefficient on ln(1 + normalised counts per 10,000) for cells assigned the hairpin vs
control cells; it is NOT a log2 fold change. For lowly expressed targets it is close to the difference in mean normalised
expression, so the raw percent change in mean normalised expression (pct_change_mean_expr) is reported next to it.
INFERENCE: OLS with mouse, log library size and %mito as covariates. HC3 robust SEs treat cells as independent, which they are
not (cells of one clone share expression and the cells come from only six mice), so clone-clustered CR1 SEs (cells without a
clone call are their own cluster), per-mouse effects with leave-one-mouse-out pooling, and a within-mouse label-permutation
null are also reported. Pooling across targets assumes independence between targets although they share control cells; the
sign test and the pooled permutation p are the robustness checks for that. Compare evidence sets: strong vs weak Poisson calls, EM-only extras,
your own earlier assignment, and a negative control (cells with no call, labelled by their top ambient clone).
"""
import argparse
import os
import re

import numpy as np
import pandas as pd
from scipy import stats

CONTROL_PATTERN = re.compile(r"^(shrenilla|shpatch|patch)", re.I)
STRENGTH_BINS = [("<=30 UMIs", 0, 30), ("31-69", 31, 69), ("70-133", 70, 133), (">133 (above any non-cell droplet)", 134, 10 ** 9)]
FINE_BINS = [("2-4 UMIs", 2, 4), ("5-9", 5, 9), ("10-30", 10, 30)]   # splits the weakest bin (2-9 UMI calls are the fragile ones)


def hairpin_group(name):
    """'Fosl2 (60)' -> 'Fosl2'; '1660-Fosl2.752' -> 'Fosl2'; shRenilla / patch / shPatch -> 'control'; else NaN."""
    if not isinstance(name, str) or not name.strip():
        return np.nan
    n = name.strip()
    if CONTROL_PATTERN.match(n):
        return "control"
    if n.lower() in ("negative", "doublet", "mismatch", "nan", "none"):
        return np.nan
    m = re.match(r"^\d+-([A-Za-z0-9]+)", n)  # your earlier library ids: '1660-Fosl2.752', '1999-Cldn4-951'
    return m.group(1) if m else re.split(r"[ (\-]", n)[0]


def ols_effect(y, treat, covariates, cluster=None):
    """OLS of y on [1, treat, covariates]; returns (beta_treat, se, p, ci_low, ci_high).

    cluster=None: HC3 robust SEs (cells treated as independent). With cluster labels: CR1 cluster-robust SEs with the usual
    small-sample factor and t(G-1) inference (G = number of clusters)."""
    X = np.column_stack([np.ones(len(y)), treat.astype(float), covariates])
    n, k = X.shape
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    resid = y - X @ beta
    XtXi = np.linalg.pinv(X.T @ X)
    if cluster is None:
        h = np.einsum("ij,jk,ik->i", X, XtXi, X)
        w = (resid / np.clip(1 - h, 1e-6, None)) ** 2
        cov = XtXi @ (X.T * w) @ X @ XtXi
        df = max(n - k, 1)
    else:
        cl, _ = pd.factorize(np.asarray(cluster))
        g = int(cl.max()) + 1
        score = np.zeros((g, k))
        np.add.at(score, cl, X * resid[:, None])
        cov = XtXi @ (score.T @ score) @ XtXi * (g / max(g - 1, 1)) * ((n - 1) / max(n - k, 1))
        df = max(g - 1, 1)
    se = float(np.sqrt(max(cov[1, 1], 0)))
    t = beta[1] / se if se > 0 else 0.0
    p = float(2 * stats.t.sf(abs(t), df))
    q = stats.t.ppf(0.975, df)
    return float(beta[1]), se, p, float(beta[1] - q * se), float(beta[1] + q * se)


def design_covariates(obs, mouse_col="Classification", libsize_col="total_counts", mito_col="pct_counts_mt"):
    parts = [pd.get_dummies(obs[mouse_col].astype(str), drop_first=True).astype(float).values] if mouse_col in obs else []
    if libsize_col in obs:
        parts.append(np.log1p(obs[libsize_col].astype(float).values)[:, None])
    if mito_col in obs:
        parts.append(obs[mito_col].astype(float).values[:, None])
    return np.column_stack(parts) if parts else np.zeros((len(obs), 0))


def permutation_p(y, treat, covariates, mouse, n_perm=500, seed=0):
    """Two-sided empirical p of |beta| under within-mouse shuffling of the hairpin label."""
    rng = np.random.default_rng(seed)
    obs_b = ols_effect(y, treat, covariates)[0]
    mouse = np.asarray(mouse)
    groups = [np.where(mouse == g)[0] for g in np.unique(mouse)]
    ge = 0
    for _ in range(n_perm):
        t = treat.copy()
        for idx in groups:
            t[idx] = rng.permutation(t[idx])
        ge += abs(ols_effect(y, t, covariates)[0]) >= abs(obs_b)
    return (ge + 1) / (n_perm + 1)


def knockdown_table(expr, obs, label, targets, genes, set_name, mouse_col="Classification", min_cells=8, n_perm=0, seed=0, cluster=None):
    """expr: dense log-normalised matrix (cells x genes in `genes`); label: Series (index=cell) of hairpin groups
    ('control', a target symbol, or NaN). One row per target present in `genes`. cluster: optional Series (index=cell) of cluster
    labels (e.g. clone barcode); adds clone-clustered SEs next to the HC3 ones."""
    rows = []
    ctrl = (label == "control").values
    cov_all = design_covariates(obs, mouse_col)
    gidx = {g: i for i, g in enumerate(genes)}
    for tg in targets:
        if tg not in gidx:
            continue
        case = (label == tg).values
        row = {"set": set_name, "target": tg, "n_cells": int(case.sum()), "n_control": int(ctrl.sum())}
        if case.sum() < min_cells or ctrl.sum() < min_cells:
            rows.append({**row, "note": "too few cells"})
            continue
        use = case | ctrl
        y = expr[use, gidx[tg]].astype(float)
        treat = case[use].astype(float)
        cov = cov_all[use]
        cov = cov[:, cov.std(axis=0) > 0] if cov.shape[1] else cov  # drop constant columns (a mouse absent from this subset)
        beta, se, p, lo, hi = ols_effect(y, treat, cov)
        norm_case, norm_ctrl = np.expm1(y[treat == 1]), np.expm1(y[treat == 0])
        mice = obs[mouse_col].values[use] if mouse_col in obs else np.zeros(use.sum())
        row.update({"beta_log1p": round(beta, 4), "se": round(se, 4), "ci_low": round(lo, 4), "ci_high": round(hi, 4), "p": p,
                    "n_mice_case": int(pd.Series(mice[treat == 1]).nunique()), "n_mice_control": int(pd.Series(mice[treat == 0]).nunique()),
                    "mean_expr_case": round(float(norm_case.mean()), 4), "mean_expr_control": round(float(norm_ctrl.mean()), 4),
                    "pct_change_mean_expr": round(100 * (float(norm_case.mean()) / float(norm_ctrl.mean()) - 1), 1) if norm_ctrl.mean() > 0 else np.nan,
                    "pct_case_expressing": round(100 * float((y[treat == 1] > 0).mean()), 1),
                    "pct_control_expressing": round(100 * float((y[treat == 0] > 0).mean()), 1)})
        if cluster is not None:
            cl = cluster.reindex(obs.index).values[use]
            cl = np.where(pd.isna(cl), np.array([f"cell{i}" for i in np.where(use)[0]], dtype=object), cl)   # no clone call: own cluster
            _, se_c, p_c, lo_c, hi_c = ols_effect(y, treat, cov, cl)
            row.update({"se_clustered": round(se_c, 4), "ci_low_clustered": round(lo_c, 4), "ci_high_clustered": round(hi_c, 4),
                        "p_clustered": p_c, "n_clusters": int(pd.Series(cl).nunique())})
        if n_perm:
            row["perm_p"] = permutation_p(y, treat, cov, mice, n_perm, seed)
        rows.append(row)
    return pd.DataFrame(rows)


def combine_targets(tab, se_col="se"):
    """Inverse-variance pooled effect across targets (negative = knockdown), a sign count and the minimum detectable effect
    (2.8 x pooled SE = 80% power at two-sided alpha 0.05). se_col="se_clustered" pools with the clone-clustered SEs."""
    if tab.empty or "beta_log1p" not in tab or se_col not in tab:   # no target had enough cells
        return {"targets_tested": 0}
    t = tab.dropna(subset=["beta_log1p", se_col])
    t = t[t[se_col] > 0]
    if len(t) == 0:
        return {"targets_tested": 0}
    w = 1 / t[se_col] ** 2
    b = float((w * t.beta_log1p).sum() / w.sum())
    se = float(np.sqrt(1 / w.sum()))
    z = b / se
    return {"targets_tested": len(t), "pooled_beta": round(b, 4), "pooled_se": round(se, 4),
            "pooled_ci": (round(b - 1.96 * se, 4), round(b + 1.96 * se, 4)), "pooled_p": float(2 * stats.norm.sf(abs(z))),
            "min_detectable_effect": round(2.8 * se, 4), "targets_with_negative_effect": int((t.beta_log1p < 0).sum()),
            "sign_test_p": float(stats.binomtest(int((t.beta_log1p < 0).sum()), len(t), 0.5).pvalue)}


def pooled_permutation_p(expr, obs, label, targets, genes, mouse_col="Classification", n_perm=200, seed=0, min_cells=8):
    """Pooled-effect permutation p: shuffle the hairpin labels (control and targets together) among the labelled cells within
    each mouse, recompute every target's effect and the pooled effect. Robust to the targets sharing control cells."""
    rng = np.random.default_rng(seed)
    obs_pool = combine_targets(knockdown_table(expr, obs, label, targets, genes, "perm", mouse_col, min_cells)).get("pooled_beta", np.nan)
    if not np.isfinite(obs_pool):
        return np.nan
    lab = label.copy()
    labelled = lab.notna().values
    mice = obs[mouse_col].astype(str).values if mouse_col in obs else np.zeros(len(obs), dtype=str)
    groups = [np.where(labelled & (mice == g))[0] for g in np.unique(mice[labelled])]
    ge = 0
    for _ in range(n_perm):
        vals = lab.values.copy()
        for idx in groups:
            vals[idx] = rng.permutation(vals[idx])
        b = combine_targets(knockdown_table(expr, obs, pd.Series(vals, index=lab.index), targets, genes, "perm", mouse_col, min_cells)).get("pooled_beta", np.nan)
        ge += np.isfinite(b) and abs(b) >= abs(obs_pool)
    return float((ge + 1) / (n_perm + 1))


def mouse_sensitivity(expr, obs, label, targets, genes, mouse_col="Classification", min_cells=5):
    """Per-mouse pooled effects and leave-one-mouse-out pooling (the six mice, not the cells, are the independent units).
    Returns (per-mouse table, summary dict with the leave-one-out range and Cochran's Q / I^2)."""
    rows = []
    for m in sorted(obs[mouse_col].astype(str).unique()):
        sel = (obs[mouse_col].astype(str) == m).values
        tab = knockdown_table(expr[sel], obs[sel], label[sel], targets, genes, m, mouse_col, min_cells)
        pool = combine_targets(tab)
        rows.append({"mouse": m, "cells_labelled": int(label[sel].isin(targets).sum()), "controls": int((label[sel] == "control").sum()),
                     "targets_tested": pool.get("targets_tested", 0), "pooled_beta": pool.get("pooled_beta", np.nan),
                     "pooled_se": pool.get("pooled_se", np.nan)})
    t = pd.DataFrame(rows).set_index("mouse")
    ok = t.dropna(subset=["pooled_beta", "pooled_se"])
    ok = ok[ok.pooled_se > 0]
    if len(ok) < 2:
        return t, {"mice_with_estimate": len(ok)}
    w = 1 / ok.pooled_se ** 2
    est = (w * ok.pooled_beta).sum() / w.sum()
    q = float((w * (ok.pooled_beta - est) ** 2).sum())
    loo = {m: float(((w.drop(m)) * ok.pooled_beta.drop(m)).sum() / w.drop(m).sum()) for m in ok.index}
    return t, {"mice_with_estimate": len(ok), "pooled_over_mice": round(float(est), 4), "leave_one_out_min": round(min(loo.values()), 4),
               "leave_one_out_max": round(max(loo.values()), 4), "Q": round(q, 2), "I2_%": round(100 * max(0.0, (q - (len(ok) - 1)) / q), 1) if q > 0 else 0.0}


def assignment_sets(obs, calls_core, tiers, prior_col=None, top_ambient=None):
    """Label Series (hairpin group per cell) for each evidence set. calls_core: DataFrame indexed by barcode with
    lenti_shRNA, lenti_call, lenti_top_umi; tiers: clone_calls.csv (cb, clone, tier); top_ambient: Series barcode->shRNA name."""
    idx = obs.index
    c = calls_core.reindex(idx)
    high = c.lenti_call.eq("singlet")
    lab_high = c.lenti_shRNA.where(high).map(hairpin_group)
    sets = {"Poisson singlets (all)": lab_high}
    for name, lo, hi in STRENGTH_BINS:
        sel = high & c.lenti_top_umi.between(lo, hi)
        sets[f"Poisson singlets, top clone {name}"] = c.lenti_shRNA.where(sel).map(hairpin_group)
    for name, lo, hi in FINE_BINS:
        sel = high & c.lenti_top_umi.between(lo, hi)
        sets[f"Poisson singlets, top clone {name}"] = c.lenti_shRNA.where(sel).map(hairpin_group)
    t = tiers.copy()
    t["shRNA"] = t.clone.str.split("|").str[0]
    has_high = t[t.tier == "high"].cb.unique()
    extra = t[t.tier.isin(["medium", "low"]) & ~t.cb.isin(has_high)]
    if len(extra):   # only runs made with --em-tiers have medium/low calls
        one = extra.groupby("cb").shRNA.agg(lambda s: s.iloc[0] if s.nunique() == 1 else np.nan)
        sets["EM-only extras (no Poisson call; medium/low tier)"] = pd.Series(idx.map(one.to_dict()), index=idx).map(hairpin_group)
    if prior_col and prior_col in obs:
        prior = obs[prior_col].map(hairpin_group)
        sets[f"your earlier assignment ({prior_col})"] = prior
        sets["agreement: Poisson singlet AND your assignment"] = lab_high.where(lab_high.notna() & (lab_high == prior))
        sets["Poisson singlet only (your assignment disagrees or negative)"] = lab_high.where(lab_high.notna() & (lab_high != prior))
        sets["your assignment only (no Poisson singlet)"] = prior.where(prior.notna() & lab_high.isna())
    if top_ambient is not None:
        no_call = ~c.lenti_call.isin(["singlet", "multi_same_shRNA", "multi_shRNA"])
        amb = pd.Series(idx.map(top_ambient.to_dict()), index=idx).where(no_call).map(hairpin_group)
        sets["NEGATIVE CONTROL: no call, labelled by its unique top ambient clone"] = amb
    return sets


def clean_control_mask(poisson_label, top_umi, prior_label=None, min_umi=133):
    """High-confidence control cells: Poisson control singlet, top clone above min_umi UMIs (above any non-cell droplet) and,
    when an independent earlier assignment is available, the same call there."""
    m = (poisson_label == "control") & (top_umi > min_umi)
    return m & (prior_label == "control") if prior_label is not None else m


def with_clean_controls(label, clean):
    """Replace a set's own control labels by the shared clean controls."""
    out = label.where(label != "control")
    out[clean.values] = "control"
    return out


def frontier_table(L, umi, prior_sets, clean, expr, obs, targets, genes, thresholds=(2, 10, 20, 30, 50, 70, 100, 133, 200, 300),
                   mouse_col="Classification"):
    """Pooled knockdown effect against the NUMBER of cells labelled: Poisson singlets thresholded at increasing top-clone UMIs vs
    your earlier assignments. Compare methods at matched cell counts (a stricter, smaller set is purer by construction)."""
    rows = []

    def one(name, kind, lab):
        t = knockdown_table(expr, obs, with_clean_controls(lab, clean), targets, genes, name, mouse_col)
        p = combine_targets(t)
        rows.append({"method": name, "kind": kind, "cells": int(lab.isin(targets).sum()), "pooled_beta": p.get("pooled_beta", np.nan),
                     "ci_low": p.get("pooled_ci", (np.nan, np.nan))[0], "ci_high": p.get("pooled_ci", (np.nan, np.nan))[1]})

    for tval in thresholds:
        one(f"Poisson singlets, top clone >= {tval} UMIs", "lentibc", L.where(umi >= tval))
    for name, lab in prior_sets.items():
        one(name, "earlier", lab)
    return pd.DataFrame(rows)


def frontier_plot(fr, out):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(8, 5))
    a, b = fr[fr.kind == "lentibc"], fr[fr.kind == "earlier"]
    ax.errorbar(a.cells, a.pooled_beta, yerr=[a.pooled_beta - a.ci_low, a.ci_high - a.pooled_beta], fmt="o-", color="#2a78d6", lw=1.6, ms=5,
                capsize=2, label="lentibc Poisson singlets (threshold on top-clone UMIs)")
    ax.errorbar(b.cells, b.pooled_beta, yerr=[b.pooled_beta - b.ci_low, b.ci_high - b.pooled_beta], fmt="D", color="#eb6834", ms=7, capsize=2,
                label="your earlier assignments")
    for _, r in b.iterrows():
        ax.annotate(r.method.split("(")[-1].rstrip(")") if "(" in r.method else r.method, (r.cells, r.pooled_beta), textcoords="offset points",
                    xytext=(8, 14), fontsize=8, color="#b34a1e")
    for _, r in a.iterrows():   # label only a few thresholds so the labels stay readable
        k = r.method.split(">= ")[-1].replace(" UMIs", "")
        if k in ("2", "30", "133", "300"):
            ax.annotate(f">={k} UMIs", (r.cells, r.pooled_beta), textcoords="offset points", xytext=(-6, 16), fontsize=7.5, color="#2a78d6")
    ax.axhline(0, color="#52514e", lw=1)
    ax.set_xlabel("cells assigned a target hairpin (fewer = stricter set)")
    ax.set_ylabel("pooled knockdown effect (log1p units; more negative = stronger)")
    ax.invert_yaxis()
    ax.grid(color="#e4e3df", lw=0.7)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.legend(frameon=False, fontsize=8, loc="lower left")
    ax.set_title("Same cells, different strictness: effect vs number of cells", loc="left", fontsize=10.5, fontweight="bold")
    fig.tight_layout()
    fig.savefig(out, dpi=140, bbox_inches="tight")
    plt.close(fig)


def forest_plot(res, out, main_sets):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    palette = ["#2a78d6", "#eb6834", "#1baf7a", "#6250d6", "#8d8c86"]
    main_sets = [s for s in main_sets if res[res.set == s].beta_log1p.notna().any()]   # sets with nothing testable stay out of the legend
    targets = [t for t in res[res.set == main_sets[0]].target]
    fig, ax = plt.subplots(figsize=(9, 0.55 * len(targets) + 2.2))
    for k, s in enumerate(main_sets):
        d = res[(res.set == s)].set_index("target").reindex(targets)
        y = np.arange(len(targets)) + (k - (len(main_sets) - 1) / 2) * 0.17
        ok = d.beta_log1p.notna()
        ax.errorbar(d.beta_log1p[ok], y[ok.values], xerr=[d.beta_log1p[ok] - d.ci_low[ok], d.ci_high[ok] - d.beta_log1p[ok]],
                    fmt="o", ms=4.5, lw=1.4, color=palette[k % len(palette)], label=s)
    ax.axvline(0, color="#52514e", lw=1)
    ax.set_yticks(np.arange(len(targets)))
    ax.set_yticklabels(targets)
    ax.invert_yaxis()
    ax.set_xlabel("effect on target expression vs control hairpins (log1p units; negative = knockdown), 95% CI")
    ax.legend(frameon=False, fontsize=8, loc="lower center", bbox_to_anchor=(0.5, -0.17 - 0.04 * len(main_sets)), ncol=1)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.grid(axis="x", color="#e4e3df", lw=0.7)
    fig.tight_layout()
    fig.savefig(out, dpi=140, bbox_inches="tight")
    plt.close(fig)


def prepare_inputs(h5ad, run, prior_col="cLibrary"):
    """Load the expression object and the lentibc run and build everything the knockdown analyses share: evidence-set labels,
    targets, per-cell clone clusters and the shared clean-control mask."""
    import anndata as ad

    from .obs import read_matrix

    adata = ad.read_h5ad(h5ad)
    obs = adata.obs
    X = adata.X.toarray() if hasattr(adata.X, "toarray") else np.asarray(adata.X)
    ann = pd.read_csv(f"{run}/cell_annotations.csv", index_col=0)
    tiers = pd.read_csv(f"{run}/clone_calls.csv")
    m, cells, clones = read_matrix(run, "clone_counts_raw")
    dense = m.toarray()
    mx = dense.max(axis=1)
    unique_top = (mx > 0) & ((dense == mx[:, None]).sum(axis=1) == 1)   # ties would be broken by clone order, a bias
    top = dense.argmax(axis=1)
    top_ambient = pd.Series([clones[j].split("|")[0] if u else None for j, u in zip(top, unique_top)], index=cells).dropna()
    sets = assignment_sets(obs, ann, tiers, prior_col if prior_col in obs else None, top_ambient)
    targets = sorted({hairpin_group(s) for s in ann.lenti_shRNA.dropna().unique()} - {"control", np.nan})
    L = sets["Poisson singlets (all)"]
    umi = ann.lenti_top_umi.reindex(obs.index)
    prior_name = f"your earlier assignment ({prior_col})"
    prior = sets.get(prior_name)
    return {"obs": obs, "X": X, "ann": ann, "tiers": tiers, "sets": sets, "targets": targets, "L": L, "umi": umi, "prior_name": prior_name,
            "prior": prior, "genes": list(adata.var_names), "clean": clean_control_mask(L, umi, prior),
            "cluster": ann.lenti_clone.reindex(obs.index)}   # cells sharing a clone barcode share a cluster; no call = own cluster


def labels_from_pairs(pairs, index):
    """Hairpin group per cell for a set of called (cb, clone) pairs: the shRNA if the cell has exactly one distinct shRNA in the set."""
    g = pairs.assign(shRNA=pairs.clone.str.split("|").str[0]).groupby("cb").shRNA.agg(lambda s: s.iloc[0] if s.nunique() == 1 else np.nan)
    return pd.Series(index.map(g.to_dict()), index=index).map(hairpin_group)


def main(argv=None):
    import anndata as ad

    ap = argparse.ArgumentParser(prog="lentibc.knockdown")
    ap.add_argument("--h5ad", required=True, help="log-normalised expression with a mouse/hashtag column")
    ap.add_argument("--run", required=True, help="lentibc output folder (cell_annotations.csv, clone_calls.csv, clone_counts_raw/)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--mouse-col", default="Classification")
    ap.add_argument("--prior-col", default="cLibrary", help="your earlier shRNA assignment column (optional)")
    ap.add_argument("--n-perm", type=int, default=500, help="per-target within-mouse permutations (main set only)")
    ap.add_argument("--n-perm-pooled", type=int, default=200, help="pooled-effect permutations (main set only)")
    ap.add_argument("--min-cells", type=int, default=8)
    a = ap.parse_args(argv)
    from .obs import read_matrix

    os.makedirs(a.out, exist_ok=True)
    pd.set_option("display.width", 250, "display.max_columns", 30, "display.max_colwidth", 60)
    inp = prepare_inputs(a.h5ad, a.run, a.prior_col)
    obs, X, ann, tiers, sets, targets, L, umi, prior_name, prior, genes, cluster = (inp[k] for k in (
        "obs", "X", "ann", "tiers", "sets", "targets", "L", "umi", "prior_name", "prior", "genes", "cluster"))
    clean = clean_control_mask(L, umi, prior)
    print(f"clean controls: {int(clean.sum())} cells (control singlet, top clone > 133 UMIs" + (", same call in your earlier assignment)" if prior is not None else ")"))
    results, pooled = [], []
    for mode in ("clean", "within"):
        for name, lab in sets.items():
            use = with_clean_controls(lab, clean) if mode == "clean" else lab
            main_row = mode == "clean" and name.startswith("Poisson singlets (all)")
            res = knockdown_table(X, obs, use, targets, genes, name, a.mouse_col, a.min_cells, a.n_perm if main_row else 0, cluster=cluster)
            res.insert(0, "controls", mode)
            results.append(res)
            pc = combine_targets(res, "se_clustered")
            row = {"controls": mode, "set": name, "cells_labelled": int(use.isin(targets).sum()), "control_cells": int((use == "control").sum()),
                   **combine_targets(res), "pooled_se_clustered": pc.get("pooled_se"), "pooled_ci_clustered": pc.get("pooled_ci"),
                   "pooled_p_clustered": pc.get("pooled_p"), "mde_clustered": pc.get("min_detectable_effect")}
            if main_row and a.n_perm_pooled:
                row["pooled_perm_p"] = pooled_permutation_p(X, obs, use, targets, genes, a.mouse_col, a.n_perm_pooled)
            pooled.append(row)
    res = pd.concat(results, ignore_index=True)
    res.to_csv(f"{a.out}/knockdown_by_hairpin.csv", index=False)
    pool = pd.DataFrame(pooled).set_index(["controls", "set"])
    pool.to_csv(f"{a.out}/knockdown_pooled.csv")
    print("targets:", targets, "\n")
    show = ["cells_labelled", "control_cells", "targets_tested", "pooled_beta", "pooled_ci", "pooled_ci_clustered", "pooled_p_clustered",
            "min_detectable_effect", "targets_with_negative_effect", "sign_test_p"]
    print("=== shared CLEAN controls (default; placebo must be null). CIs: HC3 / clone-clustered ===")
    print(pool.loc["clean"][[c for c in show + ["pooled_perm_p"] if c in pool.columns]].to_string())
    print("\n=== controls drawn from WITHIN each evidence set (sensitivity; diluted when the set is weak) ===")
    print(pool.loc["within"][[c for c in show if c in pool.columns]].to_string())
    ms_sets = [n for n in sets if n in ("Poisson singlets (all)", "NEGATIVE CONTROL: no call, labelled by its unique top ambient clone")
               or n.startswith("Poisson singlets, top clone") or n.startswith("your earlier") or n.startswith("EM-only")]
    msens, msum = [], []
    for name in ms_sets:
        t, summ = mouse_sensitivity(X, obs, with_clean_controls(sets[name], clean), targets, genes, a.mouse_col)
        msens.append(t.reset_index().assign(set=name))
        msum.append({"set": name, **summ})
    pd.concat(msens).to_csv(f"{a.out}/knockdown_by_mouse.csv", index=False)
    msum = pd.DataFrame(msum).set_index("set")
    msum.to_csv(f"{a.out}/knockdown_mouse_summary.csv")
    print("\n=== mouse-level sensitivity (clean controls): pooled over mice, leave-one-mouse-out range, heterogeneity ===")
    print(msum.to_string())
    prior_sets = {n: sets[n] for n in sets if n.startswith("your earlier assignment")}
    if a.prior_col in obs:
        for col in ("library_id", "Library"):
            if col in obs:
                prior_sets[f"your {col}"] = obs[col].map(hairpin_group)
    fr = frontier_table(L, umi, prior_sets, clean, X, obs, targets, genes, mouse_col=a.mouse_col)
    fr.to_csv(f"{a.out}/knockdown_frontier.csv", index=False)
    frontier_plot(fr, f"{a.out}/knockdown_frontier.png")
    print("\nfrontier (effect vs cells; clean controls):\n", fr.round(4).to_string(index=False))
    res = res[res.controls == "clean"]
    main_sets = [x for x in sets if x in ("Poisson singlets (all)", "EM-only extras (no Poisson call; medium/low tier)",
                                          prior_name, "NEGATIVE CONTROL: no call, labelled by its unique top ambient clone")]
    forest_plot(res, f"{a.out}/knockdown_forest.png", main_sets)
    order = ["5-9", "10-30", "31-69", "70-133", ">133"]   # fine bins replace the coarse "<=30"; 2-4 UMIs is too small to test
    strength = sorted((s for s in sets if s.startswith("Poisson singlets, top clone") and any(s.endswith(o) or f"clone {o}" in s for o in order)),
                      key=lambda s: next(i for i, o in enumerate(order) if f"clone {o}" in s))
    forest_plot(res, f"{a.out}/knockdown_by_call_strength.png", strength)
    print(f"\\nwrote {a.out}/knockdown_by_hairpin.csv, knockdown_pooled.csv, knockdown_by_mouse.csv, knockdown_mouse_summary.csv, knockdown_frontier.csv/.png, knockdown_forest.png, knockdown_by_call_strength.png")


if __name__ == "__main__":
    main()
