"""Utility functions for depletion_stats.ipynb: construct recovery in the lentiviral hairpin screen.

Counted unit: lineage = animal x construct tag x 15-mer barcode. For each construct, recovery relative to the geometric mean of the two control
hairpins is estimated with a quasi-Poisson model (offset: lineages per animal x input share; batch term) and animal-clustered CR2 errors,
computed in R with clubSandwich.

Needs: numpy, pandas, scipy, anndata, statsmodels, matplotlib; R with clubSandwich.
R is found through the DEPLETION_RSCRIPT environment variable, else RSCRIPT below. If an Rlib/ folder sits next to this file it is searched first.
"""
import math
import os
import re
import subprocess
import tempfile
from types import SimpleNamespace

import anndata
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import binomtest, chisquare, norm
from scipy.stats import t as student_t

HERE = os.path.dirname(os.path.abspath(__file__))
RSCRIPT = os.environ.get("DEPLETION_RSCRIPT", os.path.expanduser("Rscript"))
RLIB = os.path.join(HERE, "Rlib")

# ---------------------------------------------------------------- constants
TARGETS = ["Fosl2", "Fhl2", "Myc", "Yap1", "Atf4", "Nfkb2", "Relb", "Onecut2", "Itga2", "Cldn4", "Lif", "Fosl1", "Nfkb1"]
CONTROLS = ["shRenilla", "shPatch"]
GROUPS = TARGETS + CONTROLS
SIBLINGS = {"shRenilla": ["shRenilla-1", "shRenilla-2"], "shPatch": ["patch4.4-1", "patch4.4-2"]}   # two tags per control hairpin
HASH_LABELS = [f"{t} ({n})" for t, n in zip(TARGETS, [60, 61, 63, 65, 67, 71, 73, 76, 1811, 1999, 2114, 2115, 2118])] + sum(SIBLINGS.values(), [])
BATCHES = ["First", "Second"]
PREPS = {"First": ["First_100K", "First_200K"], "Second": ["Second"]}                                # input-library preparations per batch
RAW_FILES = {"First_100K": "100K_Unique_Seq.csv", "First_200K": "200K_Unique_Seq.csv", "Second": "lentimix_Unique_Seq.csv"}
MOTIF = re.compile("GT[ATCG]{5}AA[ATCG]{5}TT[ATCG]{5}AA")
ANIMALS = {"AP1806a": "AP1806", "AQ1814a": "AQ1814", "AR1152a": "AR1152"}                             # one animal split over two hashtags
CELL_FIELDS = ["batch", "Classification", "lenti_call", "lenti_top_umi", "lenti_shRNA", "lenti_clone", "GFP_count"]
READ_KEY = ["prep", "hash_label", "bc15"]
ALPHA = 0.05


# ---------------------------------------------------------------- small helpers
def hash_to_hairpin(label):
    for control, tags in SIBLINGS.items():
        if label in tags:
            return control
    m = re.match(r"^([A-Za-z0-9]+) \(\d+\)$", str(label))
    if m and m.group(1) in TARGETS:
        return m.group(1)
    raise ValueError(f"unmapped construct tag: {label!r}")


def mouse_id(classification):
    """Mouse label without the hashtag suffix _B####."""
    return re.sub(r"_B\d+$", "", str(classification))


def low_complexity(bc15):
    return len(set(bc15)) <= 2


def holm(p):
    p = np.asarray(p, float)
    order, out, running = np.argsort(p), np.empty(len(p)), 0.0
    for rank, i in enumerate(order):
        running = max(running, (len(p) - rank) * p[i])
        out[i] = min(1.0, running)
    return out


def holm_threshold(p):
    """Raw-p threshold separating exactly the Holm-significant tests: ALPHA / (m - max(R, 1) + 1), R = number significant."""
    p = np.asarray(p, float)
    n_sig = int((holm(p) < ALPHA).sum())
    return ALPHA / (len(p) - max(n_sig, 1) + 1)


def sig3(table):
    return table.apply(lambda col: col.map(lambda v: f"{v:.3g}" if isinstance(v, float) else v))


# ---------------------------------------------------------------- cells
def read_obs(path):
    a = anndata.read_h5ad(path, backed="r")
    obs = a.obs[CELL_FIELDS].copy()
    a.file.close()
    assert obs.index.is_unique, f"duplicate cell IDs in {path}"
    return obs


def lentimix_filter(obs):
    """The filters Lentimix_all applies to its final object: singlet with a tag, barcode UMI >= 10, GFP count >= 1."""
    return obs[(obs.lenti_call.astype(str) == "singlet") & obs.lenti_shRNA.notna() & (obs.lenti_top_umi >= 10) & (obs.GFP_count >= 1)]


def same_cells(mine, other, name):
    """Align by cell ID and compare every field that decides animal, tag, barcode or filtering."""
    assert other.index.is_unique, f"duplicate cell IDs in {name}"
    only_a, only_b = mine.index.difference(other.index), other.index.difference(mine.index)
    assert len(only_a) == 0 and len(only_b) == 0, f"{name}: {len(only_a)} cells only here, {len(only_b)} only there"
    other = other.loc[mine.index]
    for col in CELL_FIELDS:
        if col in ("lenti_top_umi", "GFP_count"):
            same = np.array_equal(mine[col].to_numpy(float), other[col].to_numpy(float))
        else:
            same = (mine[col].astype(str).to_numpy() == other[col].astype(str).to_numpy()).all()
        assert same, f"{name}: field {col} differs"
    print(f"{name}: same {len(mine):,} cells, all {len(CELL_FIELDS)} fields equal")


def tagged_singlets(obs):
    d = obs[(obs.lenti_call.astype(str) == "singlet") & obs.lenti_shRNA.notna() & obs.lenti_clone.notna()].copy()
    assert d.Classification.notna().all() and not d.Classification.astype(str).isin(["nan", "doublet", "negative"]).any(), "unassigned mouse labels"
    assert d.GFP_count.notna().all()
    d["mouse"] = d.Classification.astype(str).map(mouse_id).replace(ANIMALS)     # biological animal
    d["batch"] = d.batch.astype(str)
    d["hash"] = d.lenti_shRNA.astype(str)
    d["hairpin"] = d["hash"].map(hash_to_hairpin)
    d["bc15"] = d.lenti_clone.astype(str)
    return d


def cell_sets(obs):
    tag = tagged_singlets(obs)
    return {"all tagged singlets (UMI>=2)": tag[tag.lenti_top_umi >= 2],
            "high-UMI, GFP-detected": tag[(tag.lenti_top_umi >= 10) & (tag.GFP_count >= 1)]}


def cell_summary(cells):
    return pd.DataFrame({"cells": {k: len(v) for k, v in cells.items()}, "animals": {k: v.mouse.nunique() for k, v in cells.items()}})


# ---------------------------------------------------------------- input library
def _find(folder, name):
    for path in (os.path.join(folder, name), os.path.join(folder, "Library1", name)):
        if os.path.exists(path):
            return path
    return None


def _parse_raw(path, tags):
    """Motif, next 8 bases as an exact construct tag, 15-mer barcode from the three 5-base blocks of the motif."""
    d = pd.read_csv(path, usecols=["Sequence", "Count"]).dropna()
    rows = []
    for seq, n in zip(d.Sequence, d.Count.astype(int)):
        m = MOTIF.search(seq)
        if not m:
            continue
        tag, block = seq[m.end():m.end() + 8], seq[m.end() - 21:m.end()]
        if len(tag) < 8 or len(block) < 21:
            continue
        bc = block[0:5] + block[7:12] + block[14:19]
        if "N" in tag or "N" in bc or tag not in tags:
            continue
        rows.append((tags[tag], bc, n))
    return pd.DataFrame(rows, columns=["hash_label", "bc15", "reads"])


def _read_table(t):
    return t.groupby(READ_KEY, as_index=False).reads.sum().sort_values(READ_KEY).reset_index(drop=True)[READ_KEY + ["reads"]].astype({"reads": "int64"})


def load_input_reads(raw_folder, stored_table):
    """Reads per (preparation, tag, barcode). Rebuilt from the raw files if raw_folder holds all of them, else read from stored_table."""
    found = {k: _find(raw_folder, v) for k, v in RAW_FILES.items()}
    found["hashes"] = _find(raw_folder, "hashes.csv")
    present = [k for k, v in found.items() if v is not None]
    if not present:
        print(f"input reads: stored table {stored_table}")
        return _read_table(pd.read_csv(stored_table))
    assert len(present) == len(found), f"incomplete raw input in {raw_folder}: found only {present}"
    h = pd.read_csv(found["hashes"])
    h.columns = [x.strip() for x in h.columns]
    tags = {s.strip(): name.strip() for s, name in zip(h.Seq, h.Hash)}
    assert set(tags.values()) == set(HASH_LABELS), "hashes.csv does not list the 17 expected tags"
    print(f"input reads: rebuilt from raw files in {raw_folder}")
    return _read_table(pd.concat([_parse_raw(found[k], tags).assign(prep=k) for k in RAW_FILES]))


def load_excluded(path, cells, reads):
    """The excluded-barcode list. Checks that it covers every low-complexity barcode present in the cells and the input."""
    excluded = frozenset(pd.read_csv(path).bc15)
    for name, barcodes in [("cells", set().union(*(set(v.bc15) for v in cells.values()))), ("input", set(reads.bc15))]:
        assert not {b for b in barcodes if low_complexity(b)} - excluded, f"{name}: a low-complexity barcode is missing from the list"
    return excluded


def input_shares(reads, excluded):
    """Expected share per construct and batch: reads per tag after removing excluded barcodes, averaged over the batch's preparations,
    normalised, then the two tags of each control hairpin summed."""
    shares = {}
    for batch, preps in PREPS.items():
        counts = [reads[(reads.prep == p) & ~reads.bc15.isin(excluded)].groupby("hash_label").reads.sum().reindex(HASH_LABELS).fillna(0) for p in preps]
        s = pd.concat(counts, axis=1).fillna(0).mean(axis=1)
        s = s / s.sum()
        pooled = {}
        for tag, value in s.items():
            pooled[hash_to_hairpin(tag)] = pooled.get(hash_to_hairpin(tag), 0.0) + value
        shares[batch] = pd.Series(pooled).reindex(GROUPS)
    return pd.DataFrame(shares)


# ---------------------------------------------------------------- model
def count_table(lineages, shares):
    """One row per animal x construct (zeros kept): lineage count, animal total, input share and log offset."""
    assert not lineages.duplicated(["mouse", "hash", "bc15"]).any()
    assert (lineages.groupby("mouse").batch.nunique() == 1).all(), "an animal spans two batches"
    counts, totals = lineages.groupby(["mouse", "hairpin"]).size(), lineages.groupby("mouse").size()
    rows = []
    for mouse, batch in lineages.drop_duplicates("mouse")[["mouse", "batch"]].itertuples(index=False):
        n = int(totals[mouse])
        for g in GROUPS:
            p = float(shares.loc[g, batch])
            rows.append({"mouse": mouse, "batch": batch, "group": g, "count": int(counts.get((mouse, g), 0)), "N_m": n, "p": p,
                         "off": (math.log(n) + math.log(p)) if p > 0 else float("nan")})
    return pd.DataFrame(rows)


R_CODE = r'''
args <- commandArgs(trailingOnly = TRUE)
if (nzchar(args[4])) .libPaths(c(args[4], .libPaths()))
suppressMessages(library(clubSandwich))
fmt <- function(x) if (is.null(x) || length(x) == 0 || is.na(x)) "NA" else sprintf("%.17g", x)
d <- read.csv(args[1], stringsAsFactors = FALSE)
fml <- as.formula(args[2]); spec <- strsplit(args[3], ";")[[1]]
for (v in all.vars(fml)) if (is.character(d[[v]])) d[[v]] <- factor(d[[v]])
fit <- suppressWarnings(glm(fml, data = d, family = quasipoisson(), offset = d$off, control = glm.control(epsilon = 1e-12, maxit = 200)))
b <- coef(fit)
sp <- do.call(rbind, lapply(spec, function(s) { kv <- strsplit(s, "=")[[1]]; data.frame(name = kv[1], weight = as.numeric(kv[2])) }))
if (!all(sp$name %in% names(b)) || any(is.na(b[sp$name]))) { cat("failure=contrast_coefficient_aliased_or_absent\n"); quit(status = 0) }
bk <- b[!is.na(b)]
w <- setNames(rep(0, length(bk)), names(bk)); w[sp$name] <- sp$weight
est <- sum(w * bk)
V <- tryCatch(vcovCR(fit, cluster = d$mouse, type = "CR2"), error = function(e) NULL)
if (is.null(V)) { cat("failure=covariance_failed\n"); quit(status = 0) }
Vm <- as.matrix(V)
if (is.null(rownames(Vm)) || !identical(rownames(Vm), names(bk))) { cat("failure=covariance_names_mismatch\n"); quit(status = 0) }
se <- sqrt(as.numeric(t(w) %*% Vm %*% w))
wt <- tryCatch(Wald_test(fit, constraints = matrix(w, nrow = 1), vcov = V, test = "HTZ"), error = function(e) NULL)
df <- if (is.null(wt)) NA else wt$df_denom; p <- if (is.null(wt)) NA else wt$p_val
cat(sprintf("est=%s\nse=%s\ndf=%s\np=%s\nconverged=%s\n", fmt(est), fmt(se), fmt(df), fmt(p), fit$converged))
'''


def _run_r(data, formula, contrast):
    with tempfile.TemporaryDirectory() as tmp:
        script, table = os.path.join(tmp, "cr2.R"), os.path.join(tmp, "data.csv")
        with open(script, "w") as fh:
            fh.write(R_CODE)
        data.to_csv(table, index=False)
        r = subprocess.run([RSCRIPT, script, table, formula, ";".join(f"{k}={v}" for k, v in contrast.items()), RLIB if os.path.isdir(RLIB) else ""],
                           capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"R failed: {r.stderr.strip()[-500:]}")
    return dict(line.split("=", 1) for line in r.stdout.strip().splitlines() if "=" in line)


def fit_target(tbl, target):
    """Contrast target - 1/2 (shRenilla + shPatch) on the log scale. Returns (result dict, failure reason)."""
    absent = [g for g in [target] + CONTROLS if g not in set(tbl.group)]
    if absent:
        return None, "construct_absent:" + ",".join(absent)
    if (~np.isfinite(tbl.p) | (tbl.p <= 0) | ~np.isfinite(tbl.off)).any():
        return None, "input_share_missing_or_zero"
    totals = tbl.groupby("group")["count"].sum()
    for control in CONTROLS:
        if totals[control] == 0:
            return None, f"no_lineages_for_reference:{control}"
    if totals[target] == 0:
        return None, "no_lineages_for_target"
    d = tbl[~tbl.group.isin([g for g in totals.index if totals[g] == 0])].copy()
    d["g"] = d.group
    batches = sorted(d.batch.astype(str).unique())
    d["batch_second"] = (d.batch.astype(str) != batches[0]).astype(int)
    design = pd.get_dummies(d.g).astype(float)
    if len(batches) > 1:
        design["batch_second"] = d.batch_second.astype(float)
    if np.linalg.matrix_rank(design.to_numpy()) < design.shape[1]:
        return None, "design_rank_deficient"
    formula = "count ~ 0 + g" + (" + batch_second" if len(batches) > 1 else "")
    out = _run_r(d, formula, {f"g{target}": 1, "gshRenilla": -0.5, "gshPatch": -0.5})
    if "failure" in out:
        return None, out["failure"].strip()
    if out.get("converged", "").strip() != "TRUE":
        return None, "not_converged"
    res = {k: float(out[k]) if out[k].strip() not in ("NA", "NaN") else np.nan for k in ("est", "se", "df", "p")}
    if not (np.isfinite(res["est"]) and res["se"] > 0 and res["df"] > 0 and 0 <= res["p"] <= 1):
        return None, "invalid_fit"
    return res, ""


def scenario(cells, reads, excluded):
    """Apply the barcode choice to cells and input reads alike, count lineages, and fit every target. Holm over the 13 targets."""
    used = cells[~cells.bc15.isin(excluded)]
    lineages = used.drop_duplicates(["mouse", "hash", "bc15"])[["mouse", "batch", "hash", "hairpin", "bc15"]]
    shares = input_shares(reads, excluded)
    tbl = count_table(lineages, shares)
    rows = []
    for t in TARGETS:
        r, failure = fit_target(tbl, t)
        if failure:
            rows.append({"target": t, "log_RR": np.nan, "se": np.nan, "df": np.nan, "RR": np.nan, "lo": np.nan, "hi": np.nan, "p": np.nan, "p_input": 1.0, "failure": failure})
            continue
        half = student_t.ppf(0.975, r["df"]) * r["se"]
        rows.append({"target": t, "log_RR": r["est"], "se": r["se"], "df": r["df"], "RR": np.exp(r["est"]), "lo": np.exp(r["est"] - half),
                     "hi": np.exp(r["est"] + half), "p": r["p"], "p_input": r["p"], "failure": ""})
    res = pd.DataFrame(rows).set_index("target")
    res["Holm-13 p"] = holm(res.p_input)
    return SimpleNamespace(used=used, lineages=lineages, tbl=tbl, shares=shares, res=res)


def run_scenarios(cells, reads, excluded):
    barcodes = {"exclusion list": excluded, "all barcodes": frozenset()}
    return {(c, b): scenario(v, reads, x) for c, v in cells.items() for b, x in barcodes.items()}


def scenario_summary(runs):
    return pd.DataFrame([{"cells": c, "barcodes": b, "cells used": len(r.used), "lineages": len(r.lineages), "animals": r.tbl.mouse.nunique(),
                          "unestimable targets": int((r.res.failure != "").sum())} for (c, b), r in runs.items()])


# ---------------------------------------------------------------- result tables
def result_table(run, order):
    r = run.res.loc[order]
    ci = ["unestimable" if pd.isna(x) else f"{x:.2f} [{a:.2f}, {b:.2f}]" for x, a, b in zip(r.RR, r.lo, r.hi)]
    call = np.where(r["Holm-13 p"] < ALPHA, np.where(r.log_RR < 0, "lower", "higher"), "")
    return sig3(pd.DataFrame({"RR [95% CI]": ci, "Holm-13 p": r["Holm-13 p"], "significant": call, "failure": r.failure}, index=r.index))


def lineage_counts(run):
    return run.lineages.groupby(["hairpin", "batch"]).size().unstack("batch").reindex(index=GROUPS, columns=BATCHES).fillna(0)


def share_comparison(runs, cell_set):
    return pd.concat({"all barcodes": runs[(cell_set, "all barcodes")].shares.loc[GROUPS],
                      "exclusion list": runs[(cell_set, "exclusion list")].shares.loc[GROUPS]}, axis=1).round(4)


def removed_lineages(runs, cell_set):
    a, b = lineage_counts(runs[(cell_set, "all barcodes")]), lineage_counts(runs[(cell_set, "exclusion list")])
    return pd.concat({"all barcodes": a.astype(int), "removed by list": (a - b).astype(int), "fraction removed": ((a - b) / a.where(a > 0)).round(3)}, axis=1)


# ---------------------------------------------------------------- walk-through of one scenario
def observed_expected(run):
    """Pooled observed lineages, input shares, batch totals and expected lineages per construct and batch."""
    o = run.tbl.groupby(["group", "batch"])["count"].sum().unstack("batch").loc[GROUPS, BATCHES]
    p = run.shares.loc[GROUPS, BATCHES]
    n = o.sum()
    return o, p, n, p * n


def counts_table(run):
    o, p, _, e = observed_expected(run)
    return pd.concat({"input share": p.round(4), "observed": o, "expected": e.round(1)}, axis=1)


def pooled_tests(run, order):
    """Per batch, all animals pooled: chi-square against input; adjusted residuals; exact binomial of each target against the pooled controls."""
    o, p, n, e = observed_expected(run)
    overall, tables = [], {}
    for batch in BATCHES:
        obs, exp, share = o[batch], e[batch], p[batch]
        x = chisquare(obs, exp)
        overall.append({"batch": batch, "lineages": int(n[batch]), "chi2": x.statistic, "df": len(obs) - 1, "p": x.pvalue})
        resid = (obs - exp) / np.sqrt(exp * (1 - share))
        oc, pc = obs[CONTROLS].sum(), share[CONTROLS].sum()
        pv = [binomtest(int(obs[t]), int(obs[t] + oc), share[t] / (share[t] + pc)).pvalue for t in TARGETS]
        tab = pd.DataFrame({"residual": resid, "residual Holm-15 p": holm(2 * norm.sf(np.abs(resid)))}, index=GROUPS)
        tab["RR vs pooled controls"] = pd.Series((obs[TARGETS] / share[TARGETS]) / (oc / pc))
        tab["binomial Holm-13 p"] = pd.Series(holm(pv), index=TARGETS)
        tables[batch] = tab
    return pd.DataFrame(overall), sig3(pd.concat(tables, axis=1).loc[list(order) + CONTROLS])


def hand_fit(run):
    """The model's point estimates without regression: alternate until fitted and observed totals agree for every construct and batch."""
    o, _, n, e = observed_expected(run)
    c = pd.Series(1.0, index=BATCHES)
    for _ in range(1000):
        a = o.sum(axis=1) / e.mul(c, axis=1).sum(axis=1)       # construct factors
        c = n / e.mul(a, axis=0).sum()                         # batch factors
    rr = a[TARGETS] / np.sqrt(a["shRenilla"] * a["shPatch"])
    ok = run.res.failure == ""
    assert np.allclose(np.log(rr[ok]), run.res.log_RR[ok], atol=1e-8), "hand calculation differs from the fitted model"
    return SimpleNamespace(construct=a, batch=c, rr=rr)


def hand_table(run, hand, order):
    print(f"batch factor Second / First: {hand.batch['Second'] / hand.batch['First']:.4f}")
    return pd.DataFrame({"RR by hand": hand.rr, "RR model": run.res.RR}).loc[order].round(4)


def pvalue_breakdown(run, hand, order):
    """Same estimate, three p-values: Poisson (lineages independent), animal-clustered with a normal reference, and the model's t reference."""
    tbl, m = run.tbl, run.res
    x = pd.get_dummies(tbl.group).astype(float)[GROUPS].assign(batch_second=(tbl.batch == "Second").astype(float))
    pois = sm.GLM(tbl["count"], x, family=sm.families.Poisson(), offset=tbl.off).fit(tol=1e-12, maxiter=200)
    w = pd.DataFrame(0.0, index=TARGETS, columns=x.columns)
    for t in TARGETS:
        w.loc[t, [t, "shRenilla", "shPatch"]] = [1, -0.5, -0.5]
    est = w @ pois.params
    se = pd.Series(np.sqrt(np.diag(w @ pois.cov_params() @ w.T)), index=TARGETS)
    assert np.isclose(hand.batch["Second"] / hand.batch["First"], np.exp(pois.params["batch_second"]), rtol=1e-6)
    fitted = tbl.N_m * tbl.p * tbl.group.map(hand.construct) * tbl.batch.map(hand.batch)
    pearson = ((tbl["count"] - fitted) ** 2 / fitted).groupby(tbl.group).sum() / (tbl.mouse.nunique() - 1)
    return sig3(pd.DataFrame({"Pearson diagnostic": pearson[TARGETS], "SE Poisson": se, "SE clustered": m.se, "df": m.df, "p Poisson": 2 * norm.sf(np.abs(est / se)),
                              "p clustered, normal": 2 * norm.sf(np.abs(m.log_RR / m.se)), "p model": m.p}).loc[order])


# ---------------------------------------------------------------- figures
def _label(key):
    return f"{key[0]} | {key[1]}"


def plot_forest(runs, main, order):
    fig, ax = plt.subplots(figsize=(8, 7))
    y = np.arange(len(order))[::-1]
    styles = [("o", "black", 0.27), ("o", "tab:grey", 0.09), ("s", "tab:blue", -0.09), ("s", "tab:orange", -0.27)]
    for (key, run), (marker, color, dy) in zip(runs.items(), styles):
        m = run.res.loc[order]
        ax.errorbar(m.RR, y + dy, xerr=[m.RR - m.lo, m.hi - m.RR], fmt=marker, color=color, ms=4, capsize=2, lw=1, label=_label(key) + (" (main)" if key == main else ""))
    ax.axvline(1, ls="--", color="grey")
    ax.set_xscale("log")
    ax.set_yticks(y, order)
    ax.set_xticks([0.25, 0.5, 1, 2, 4], ["0.25", "0.5", "1", "2", "4"])
    ax.minorticks_off()
    ax.set_xlabel("recovery relative to controls (below 1 = fewer lineages)")
    ax.legend(frameon=False, fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.09))
    fig.tight_layout()


def _bar_panels(run, order):
    o, p, n, e = observed_expected(run)
    o, e, var = o.loc[order], e.loc[order], (e * (1 - p)).loc[order]
    panels = {f"{b} batch": (o[b], e[b], var[b], n[b]) for b in BATCHES}
    panels["All batches"] = (o.sum(axis=1), e.sum(axis=1), var.sum(axis=1), n.sum())          # expected adds each batch's own input
    return panels


def plot_proportions(run, key, order):
    names = list(order) + CONTROLS
    x = np.arange(len(names))
    fig, axes = plt.subplots(3, 1, figsize=(11, 10), sharex=True, sharey=True)
    for ax, (title, (o, e, _, n)) in zip(axes, _bar_panels(run, names).items()):
        ax.bar(x - 0.2, o / n, 0.4, color="tab:blue", label="observed")
        ax.bar(x + 0.2, e / n, 0.4, color="lightgrey", edgecolor="grey", label="expected from input")
        ax.set_title(f"{title}: {int(n):,} lineages")
        ax.set_ylabel("proportion of lineages")
    axes[0].legend(frameon=False)
    axes[-1].set_xticks(x, names, rotation=60, ha="right")
    fig.suptitle(f"Observed and expected proportions ({_label(key)})")
    fig.tight_layout()


def _fold_panel(ax, names, value, low, high, significant, title, ylabel):
    colors = np.where(~significant, "lightgrey", np.where(value > 0, "tab:red", "tab:blue"))
    x = np.arange(len(names))
    ax.bar(x, value, 0.7, color=colors, edgecolor="grey")
    for k in range(len(names)):                           # dotted marks: how far from 0 this bar must reach to be significant
        for cut in (low[k], high[k]):
            if np.isfinite(cut):
                ax.hlines(cut, k - 0.42, k + 0.42, colors="black", linestyles=":", linewidth=1.6)
    ax.axhline(0, color="black", linewidth=0.8)
    ax.set_xticks(x, names, rotation=60, ha="right")
    ax.set_title(title)
    ax.set_ylabel(ylabel)


def plot_folds(run, key, order):
    """log2 fold from expected with per-bar significance cutoffs. A: against input (pooled counts). B: against controls (model)."""
    names = list(order) + CONTROLS
    fig, axes = plt.subplots(4, 1, figsize=(11, 15))
    for ax, (title, (o, e, v, _)) in zip(axes[:3], _bar_panels(run, names).items()):
        pv = 2 * norm.sf(np.abs((o - e) / np.sqrt(v)))
        sig = holm(pv) < ALPHA
        half = norm.isf(holm_threshold(pv) / 2) * np.sqrt(v) / e
        value = np.log2(o.where(o > 0) / e)
        high = np.log2(1 + half)
        low = np.log2((1 - half).where(half < 1))          # no lower cutoff if even zero lineages would not be significant
        ok = value.notna()
        assert (((value > high) | (value < low))[ok].to_numpy() == sig[ok.to_numpy()]).all(), "cutoffs disagree with the test"
        _fold_panel(ax, names, value.to_numpy(), low.to_numpy(), high.to_numpy(), sig, f"A. {title} vs input (pooled counts, Holm over 15; descriptive)",
                    "log2(observed / expected)")
    m = run.res.loc[list(order)]
    sig = (m["Holm-13 p"] < ALPHA).to_numpy()
    cut = (student_t.isf(holm_threshold(m.p_input) / 2, m.df) * m.se / np.log(2)).to_numpy()
    value = (m.log_RR / np.log(2)).to_numpy()
    ok = np.isfinite(value)
    assert ((np.abs(value) > cut)[ok] == sig[ok]).all(), "cutoffs disagree with the model"
    _fold_panel(axes[3], list(order), value, -cut, cut, sig, "B. All batches vs control hairpins (animal-clustered model, Holm over 13; controls are the reference)",
                "log2 recovery ratio")
    fig.suptitle(f"Fold from expected ({_label(key)}). Dotted marks = significance cutoff for that bar; red/blue = significant", y=0.995)
    fig.tight_layout()
#    plt.show()
