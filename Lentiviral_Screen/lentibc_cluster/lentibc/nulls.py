"""Null-model adjudication: do stricter nulls drop real clones?

    python -m lentibc.nulls --run OUT --h5ad expression.h5ad --calls OUT/audit/empty_droplet_calls.csv --out OUT/audit/nulls

A stricter null (negative binomial, or a Poisson + single-clone-burst mixture) drops some of the current Poisson calls. Without ground
truth, the dropped calls can be adjudicated with the two independent biological readouts: if they are confined to one mouse and show
target knockdown as the retained calls do, the stricter null is discarding genuine clones; if they look like ambient (not confined, no
knockdown), the stricter null is removing technical false positives. The burst-mixture grid also bounds how common bursts can be in
cells: the largest eps whose dropped calls still look real is an upper bound on the burst rate the data tolerate.
"""
import argparse
import os

import numpy as np
import pandas as pd

from .background import poisson_test
from .confinement import confinement
from .knockdown import clean_control_mask, combine_targets, knockdown_table, labels_from_pairs, prepare_inputs, with_clean_controls

NULLS = {"Poisson (current)": {}, "negative binomial phi=0.5": {"phi": 0.5}, "negative binomial phi=1": {"phi": 1.0},
         "negative binomial phi=2": {"phi": 2.0}, "negative binomial phi=5": {"phi": 5.0},
         "burst mixture eps=1e-6": {"eps": 1e-6}, "burst mixture eps=1e-5": {"eps": 1e-5}, "burst mixture eps=1e-4": {"eps": 1e-4},
         "burst mixture eps=1e-3": {"eps": 1e-3}, "burst mixture eps=1.52% (rate in empties)": {"eps": 0.0152}}
# Any eps >= ~0.1% already removes every call <= 133 UMIs: the empirical burst floor eps x S_burst(k) exceeds the BH threshold (~3e-7),
# so the useful range is below that; the grid is logarithmic for that reason.


def calls_under_nulls(d, universe, burst_sizes, nulls=NULLS, alpha=1e-3, min_umi=2):
    """{null name: set of called (cb, clone)} on the pair table d (cb, clone, umis, cell_total, amb_frac)."""
    out = {}
    for name, kw in nulls.items():
        burst = (kw["eps"], burst_sizes) if "eps" in kw else None
        t = poisson_test(d, alpha, min_umi, universe, "total", phi=kw.get("phi", 0.0), burst=burst)
        out[name] = t[t.present][["cb", "clone", "umis"]].reset_index(drop=True)
    return out


def evaluate_set(pairs, mouse, inp, n_perm=500, min_cells=6, mouse_col="Classification"):
    """Mouse confinement and knockdown for a set of called (cb, clone) pairs; clean controls shared with lentibc.knockdown."""
    row = {"pairs": len(pairs), "pct_<=30_UMIs": round(100 * float((pairs.umis <= 30).mean()), 1) if len(pairs) else np.nan,
           "pct_<=10_UMIs": round(100 * float((pairs.umis <= 10).mean()), 1) if len(pairs) else np.nan}
    if len(pairs) == 0:
        return row
    c = confinement(pairs, mouse, n_perm=n_perm)
    row.update({"clones_testable": c["clones_tested(>=2 cells)"], "confined_%": c["confined_%"], "chance_%": c["null_mean_%"]})
    lab = with_clean_controls(labels_from_pairs(pairs, inp["obs"].index), inp["clean"])
    t = knockdown_table(inp["X"], inp["obs"], lab, inp["targets"], inp["genes"], "x", mouse_col, min_cells, cluster=inp["cluster"])
    p = combine_targets(t, "se_clustered")
    row.update({"cells_labelled": int(lab.isin(inp["targets"]).sum()), "knockdown_effect": p.get("pooled_beta"),
                "knockdown_ci": p.get("pooled_ci"), "targets": p.get("targets_tested", 0)})
    return row


def adjudicate(d, universe, bursts, mouse, inp, n_perm=500, nulls=NULLS):
    calls = calls_under_nulls(d, universe, bursts.umis.values, nulls)
    base = calls["Poisson (current)"]
    bk = set(zip(base.cb, base.clone))
    rows = []
    for name, c in calls.items():
        k = set(zip(c.cb, c.clone))
        kept = c[[(a, b) in bk for a, b in zip(c.cb, c.clone)]]
        dropped = base[[(a, b) not in k for a, b in zip(base.cb, base.clone)]]
        rows.append({"null": name, "calls": len(c), "retained": len(kept), "dropped": len(dropped), "gained": len(k - bk), "which": "retained",
                     **evaluate_set(kept, mouse, inp, n_perm)})
        if name != "Poisson (current)":
            rows.append({"null": name, "calls": len(c), "retained": len(kept), "dropped": len(dropped), "gained": len(k - bk), "which": "DROPPED",
                         **evaluate_set(dropped, mouse, inp, n_perm)})
    return pd.DataFrame(rows)


def main(argv=None):
    ap = argparse.ArgumentParser(prog="lentibc.nulls")
    ap.add_argument("--run", required=True)
    ap.add_argument("--h5ad", required=True)
    ap.add_argument("--calls", required=True, help="audit/empty_droplet_calls.csv (the bursts)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--mouse-col", default="Classification")
    ap.add_argument("--prior-col", default="cLibrary")
    ap.add_argument("--n-perm", type=int, default=500)
    a = ap.parse_args(argv)
    from .audit import universe_size
    from .evaluate import load_pairs

    os.makedirs(a.out, exist_ok=True)
    pd.set_option("display.width", 250, "display.max_columns", 40, "display.max_colwidth", 44)
    inp = prepare_inputs(a.h5ad, a.run, a.prior_col)
    mouse = inp["obs"][a.mouse_col].astype(str)
    mouse = mouse[~mouse.isin(["doublet", "negative", "nan"])]
    bursts = pd.read_csv(a.calls)[["clone", "umis"]]
    res = adjudicate(load_pairs(a.run), universe_size(a.run), bursts, mouse, inp, a.n_perm)
    res.to_csv(f"{a.out}/null_adjudication.csv", index=False)
    show = ["null", "which", "calls", "dropped", "pairs", "pct_<=30_UMIs", "clones_testable", "confined_%", "chance_%", "cells_labelled", "knockdown_effect", "knockdown_ci", "targets"]
    print(res[show].to_string(index=False))
    print(f"\nwrote {a.out}/null_adjudication.csv")


if __name__ == "__main__":
    main()
