"""Confidence tiers for per-cell clone calls, a conservative-singlet flag, and (optionally) an estimate of how many calls in each
tier are false.

    python -m lentibc.tiers --run OUT                                  # tiers + counts only
    python -m lentibc.tiers --run OUT --h5ad expression.h5ad           # also estimated false / real calls per tier

Tiers are set by the UMIs of the cell's top clone (it is the only clone in a singlet):
    strong    > 133 UMIs   above the largest clone count seen in any non-cell droplet (the Poisson-test burst floor)
    moderate  31-133
    weak      2-30         the tier that holds most false calls (ambient bursts are mostly small)
    none      no clone passed the Poisson test

Flags written to tiers.csv:
    strong_singlet        singlet and strong
    conservative_singlet  singlet and (strong or moderate): the recommended set when false calls matter more than cell number

False-call estimate (needs mouse labels). A real clone lives in one mouse; ambient RNA is shared by the mice in the lane. The "home"
mouse of a clone is the mouse of its strong calls (strong calls cannot be ambient). A moderate/weak call in another mouse is
ambient-like; ambient lands in a random mouse, so  false rate ~ discordant / (1 - share of the home mouse).  Strong calls are
checked leave-one-out against the other strong cells of the same clone (clones with >= 3 labelled strong cells only).
Limits: only clones that have a strong call (or >= 3 strong cells) are testable; single-cell clones are not, and the estimate is
a lower bound for them. Counts are small, hence the Wilson intervals.
"""
import argparse
import os
from collections import Counter

import numpy as np
import pandas as pd

STRONG_MIN = 134      # > 133 UMIs
MODERATE_MIN = 31     # > 30 UMIs
TIER_ORDER = ["none", "weak", "moderate", "strong"]
CALLED = ("singlet", "multi_same_shRNA", "multi_shRNA")


def assign_tiers(calls, strong_min=STRONG_MIN, moderate_min=MODERATE_MIN):
    """calls: DataFrame with columns cell, call, top_umi. Returns a copy with tier, strong_singlet, conservative_singlet."""
    t = calls.copy()
    u = t.top_umi.fillna(0)
    called = t.call.isin(CALLED)
    tier = np.select([~called, u >= strong_min, u >= moderate_min], ["none", "strong", "moderate"], "weak")
    t["tier"] = pd.Categorical(tier, categories=TIER_ORDER, ordered=True)
    single = t.call == "singlet"
    t["strong_singlet"] = single & (t.tier == "strong")
    t["conservative_singlet"] = single & t.tier.isin(["strong", "moderate"])
    return t


def _wilson(k, n, z=1.96):
    if n == 0:
        return np.nan, np.nan
    p = k / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    w = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (c - w) / d, (c + w) / d


def _home_mouse(strong_pairs, mouse):
    """clone -> home mouse, for clones whose strong calls (in labelled cells) all sit in one mouse."""
    s = strong_pairs[strong_pairs.cb.isin(mouse.index)].assign(m=lambda x: x.cb.map(mouse))
    g = s.groupby("clone").m.agg(["nunique", lambda x: x.mode().iat[0]])
    g.columns = ["n", "home"]
    return g[g.n == 1].home


def _loo_strong(strong_pairs, mouse, min_cells=3):
    """Leave-one-out discordance for strong pairs: (cb, off_home, share_off_if_random) per testable pair."""
    s = strong_pairs[strong_pairs.cb.isin(mouse.index)].assign(m=lambda x: x.cb.map(mouse))
    share = mouse.value_counts(normalize=True)
    out = []
    for clone, g in s.groupby("clone"):
        if len(g) < min_cells:
            continue
        counts = Counter(g.m)
        for cb, m in zip(g.cb, g.m):
            counts[m] -= 1
            rest = +counts
            counts[m] += 1
            tot = sum(rest.values())
            if tot == 0:
                continue
            h, nh = rest.most_common(1)[0]
            if nh / tot < 0.5:     # no clear home among the other cells
                continue
            out.append((cb, m != h, 1 - share[h]))
    return pd.DataFrame(out, columns=["cb", "off", "exp_off"])


def estimate_false(calls, clone_calls, mouse, strong_min=STRONG_MIN, moderate_min=MODERATE_MIN):
    """Per-tier false-call estimate for singlet cells.

    calls: output of assign_tiers; clone_calls: clone_calls.csv rows (cb, clone, umis, tier); mouse: Series barcode -> mouse
    label (doublet / negative / nan already removed). Returns one row per tier (strong, moderate, weak)."""
    pairs = clone_calls[clone_calls.tier == "high"].drop_duplicates(["cb", "clone"])
    share = mouse.value_counts(normalize=True)
    strong_all = pairs[pairs.umis >= strong_min]
    home = _home_mouse(strong_all, mouse)
    single = calls[calls.call == "singlet"]
    n_cells = single.tier.value_counts()
    rows = []
    sp = pairs[pairs.cb.isin(single.cell)]
    for tier, lo_u, hi_u in [("strong", strong_min, 10 ** 9), ("moderate", moderate_min, strong_min - 1), ("weak", 2, moderate_min - 1)]:
        x = sp[sp.umis.between(lo_u, hi_u)]
        row = {"tier": tier, "cells": int(n_cells.get(tier, 0))}
        if tier == "strong":
            loo = _loo_strong(strong_all, mouse)
            loo = loo[loo.cb.isin(x.cb)]
            n, k, e = len(loo), int(loo.off.sum()) if len(loo) else 0, float(loo.exp_off.mean()) if len(loo) else np.nan
        else:
            p = x[x.cb.isin(mouse.index) & x.clone.isin(home.index)]
            n = len(p)
            k = int((p.cb.map(mouse) != p.clone.map(home)).sum()) if n else 0
            e = float((1 - p.clone.map(home).map(share)).mean()) if n else np.nan
        row.update({"testable": n, "discordant": k})
        if n and e > 0:
            r = min(k / n / e, 1.0)
            lo, hi = (min(v / e, 1.0) for v in _wilson(k, n))
        else:
            r = lo = hi = np.nan
        row.update({"est_false_rate": r, "rate_lo": lo, "rate_hi": hi,
                    "est_false": r * row["cells"], "est_false_lo": lo * row["cells"], "est_false_hi": hi * row["cells"]})
        rows.append(row)
    return pd.DataFrame(rows)


def expected_results(est):
    """Cumulative sets of singlet cells: strong, strong + moderate, all."""
    e = est.set_index("tier")
    out = []
    for name, tiers in [("strong only", ["strong"]), ("strong + moderate (conservative_singlet)", ["strong", "moderate"]),
                        ("all singlets", ["strong", "moderate", "weak"])]:
        d = e.loc[tiers]
        n, f = d.cells.sum(), d.est_false.sum()
        out.append({"set": name, "cells": int(n), "est_false": round(f, 1), "est_false_lo": round(d.est_false_lo.sum(), 1),
                    "est_false_hi": round(d.est_false_hi.sum(), 1), "est_false_pct": round(100 * f / n, 2) if n else np.nan,
                    "est_real": round(n - f, 1)})
    return pd.DataFrame(out)


def main(argv=None):
    ap = argparse.ArgumentParser(prog="lentibc.tiers")
    ap.add_argument("--run", required=True, help="lentibc output directory (cell_calls.csv, clone_calls.csv)")
    ap.add_argument("--out", default=None, help="output directory (default: RUN/tiers)")
    ap.add_argument("--h5ad", default=None, help="optional expression h5ad with mouse labels, for the false-call estimate")
    ap.add_argument("--mouse-col", default="Classification")
    ap.add_argument("--strong-min", type=int, default=STRONG_MIN)
    ap.add_argument("--moderate-min", type=int, default=MODERATE_MIN)
    a = ap.parse_args(argv)
    out = a.out or f"{a.run}/tiers"
    os.makedirs(out, exist_ok=True)
    pd.set_option("display.width", 220, "display.max_columns", 30)
    calls = assign_tiers(pd.read_csv(f"{a.run}/cell_calls.csv"), a.strong_min, a.moderate_min)
    keep = ["cell", "call", "top_shRNA", "top_clone", "top_umi", "n_clones_present", "tier", "strong_singlet", "conservative_singlet"]
    calls[[c for c in keep if c in calls.columns]].to_csv(f"{out}/tiers.csv", index=False)
    single = calls[calls.call == "singlet"]
    print(f"cells {len(calls):,} | singlets {len(single):,} | by tier (singlets): {single.tier.value_counts().reindex(TIER_ORDER[1:]).to_dict()}")
    print(f"strong_singlet {int(calls.strong_singlet.sum()):,} | conservative_singlet {int(calls.conservative_singlet.sum()):,}")
    if a.h5ad:
        import anndata as ad
        mouse = ad.read_h5ad(a.h5ad, backed="r").obs[a.mouse_col].astype(str)
        mouse = mouse[~mouse.isin(["doublet", "negative", "nan"])]
        est = estimate_false(calls, pd.read_csv(f"{a.run}/clone_calls.csv"), mouse, a.strong_min, a.moderate_min)
        est.round(4).to_csv(f"{out}/tier_false_estimate.csv", index=False)
        exp = expected_results(est)
        exp.to_csv(f"{out}/expected_results.csv", index=False)
        print("\nper-tier false-call estimate (cross-mouse):")
        print(est.round(3).to_string(index=False))
        print("\nexpected results by cell set:")
        print(exp.to_string(index=False))
    print(f"\nwrote {out}/tiers.csv" + (", tier_false_estimate.csv, expected_results.csv" if a.h5ad else ""))


if __name__ == "__main__":
    main()
