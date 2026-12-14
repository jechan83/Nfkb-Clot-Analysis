"""Stability of the calls to molecule thinning and to the calling thresholds (uses the saved molecule cache).

    python -m lentibc.robustness --molecules out_final_filt/molecules.pkl.gz --hashes data/barcodes.csv \\
                                 --whitelist data/barcodes-filt.tsv.gz --out out_final_filt/audit

Thinning keeps each molecule with probability f. A real low-expression clone can disappear simply because it loses
UMIs, so retention is compared with the loss expected from counts alone, P(Binomial(k, f) >= min_umi), and interpreted
by UMI stratum; non-replication of a 2-5 UMI call is not proof that it was false.
"""
import argparse
import os

import numpy as np
import pandas as pd
from scipy.stats import binom

from .audit import _load_cells
from .background import call_presence
from .cache import load_molecules
from .pairs import make_pairs
from .parse import load_hashes

STRATA = [("2-9", 2, 9), ("10-49", 10, 49), ("50-199", 50, 199), ("200+", 200, 10 ** 9)]


def thin_molecules(molecules, frac, seed):
    keys = list(molecules)
    keep = np.random.default_rng(seed).random(len(keys)) < frac
    return {k: molecules[k] for k, kp in zip(keys, keep) if kp}


def expected_retention(k, frac, min_umi=2):
    """Probability that a pair with k UMIs still has >= min_umi after thinning (count-only baseline)."""
    return 1.0 - binom.cdf(min_umi - 1, np.asarray(k), frac)


def _calls(molecules, hashes, cells, alpha, min_umi, **kw):
    df, _, _ = make_pairs(molecules, hashes)
    d, _ = call_presence(df, cells, alpha, min_umi, "all", "total", **kw)
    return d[d.present].set_index(["cb", "clone"]).umis


def robustness(molecules, hashes, cells, fractions=(0.5, 0.75, 0.9), seeds=(0, 1), alpha=1e-3, min_umi=2):
    base = _calls(molecules, hashes, cells, alpha, min_umi)
    rows = []
    for f in fractions:
        for seed in seeds:
            got = _calls(thin_molecules(molecules, f, seed), hashes, cells, alpha, min_umi)
            kept = base.index.isin(got.index)
            row = {"fraction": f, "seed": seed, "calls": len(got), "baseline_calls_retained_pct": round(100 * kept.mean(), 1),
                   "count_only_expected_retained_pct": round(100 * expected_retention(base.values, f, min_umi).mean(), 1),
                   "new_calls_not_in_baseline": int((~got.index.isin(base.index)).sum())}
            for n, lo, hi in STRATA:
                m = (base.values >= lo) & (base.values <= hi)
                row[f"retained_pct UMIs {n}"] = round(100 * kept[m].mean(), 1) if m.any() else np.nan
                row[f"expected_pct UMIs {n}"] = round(100 * expected_retention(base.values[m], f, min_umi).mean(), 1) if m.any() else np.nan
            rows.append(row)
    return base, pd.DataFrame(rows)


def threshold_sweep(molecules, hashes, cells):
    df, _, _ = make_pairs(molecules, hashes)
    rows = []
    for a_ in (1e-2, 1e-3, 1e-4):
        for mu in (2, 3, 5):
            d, _ = call_presence(df, cells, a_, mu, "all", "total")
            ks = set(zip(d.cb[d.present], d.clone[d.present]))
            rows.append({"alpha": a_, "min_umi": mu, "calls": len(ks), "_keys": ks})
    out = pd.DataFrame(rows)
    ref = next(r["_keys"] for r in rows if r["alpha"] == 1e-3 and r["min_umi"] == 2)
    out["overlap_with_default_pct"] = [round(100 * len(k & ref) / max(len(ref), 1), 1) for k in out._keys]
    return out.drop(columns="_keys")


def main(argv=None):
    ap = argparse.ArgumentParser(prog="lentibc.robustness")
    ap.add_argument("--molecules", required=True)
    ap.add_argument("--hashes", default="data/barcodes.csv")
    ap.add_argument("--whitelist", required=True)
    ap.add_argument("--out", default=None)
    ap.add_argument("--fractions", type=float, nargs="+", default=[0.5, 0.75, 0.9])
    ap.add_argument("--seeds", type=int, nargs="+", default=[0, 1])
    a = ap.parse_args(argv)
    out = a.out or os.path.join(os.path.dirname(os.path.abspath(a.molecules)), "audit")
    os.makedirs(out, exist_ok=True)
    pd.set_option("display.width", 230, "display.max_columns", 40)
    molecules, _, _, _ = load_molecules(a.molecules)
    hashes, cells = load_hashes(a.hashes), _load_cells(a.whitelist)
    base, thin = robustness(molecules, hashes, cells, tuple(a.fractions), tuple(a.seeds))
    print(f"baseline calls: {len(base):,}\n"); print(thin.to_string(index=False))
    thin.to_csv(f"{out}/robustness_thinning.csv", index=False)
    sweep = threshold_sweep(molecules, hashes, cells)
    print("\nthreshold sweep (default alpha 1e-3, min_umi 2)\n", sweep.to_string(index=False))
    sweep.to_csv(f"{out}/robustness_thresholds.csv", index=False)


if __name__ == "__main__":
    main()
