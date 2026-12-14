"""Gene-expression QC of non-cell droplets that carry a clone-dominated lentiviral signal.

    python -m lentibc.expression empties --raw raw_feature_bc_matrix.h5 --molecules OUT/molecules.pkl.gz \\
        --whitelist data/barcodes-filt.tsv.gz --qc-cells data/cellwhitelist0.txt \\
        --calls OUT/audit/empty_droplet_calls.csv --out OUT/audit

`audit empties` lists non-cell droplets in which the Poisson test calls a clone. They are either real low-quality cells
(Cell Ranger left them out of the filtered list) or debris / lysed-cell droplets. The gene-expression library size,
detected genes and mitochondrial fraction tell them apart: cells have thousands of UMIs, empties a handful.
This check is OPTIONAL: nothing else in lentibc needs the raw matrix. Without --raw (or if the file is missing) the command
prints a note and exits 0, so it is safe to leave in a script.
A barcode absent from the raw matrix has no gene-expression UMIs there (checked: the raw h5 reproduces the filtered
matrix exactly for every filtered cell, so it is the same run).
"""
import argparse
import gzip
import os
from collections import Counter

import numpy as np
import pandas as pd

QC_COLUMNS = ["n_counts", "n_genes", "n_mito", "pct_mito"]


def barcode_expression_qc(h5_path, mito_prefixes=("mt-",)):
    """Per-barcode gene-expression UMIs, detected genes and mitochondrial fraction from a 10x h5 (CSC by barcode)."""
    import h5py

    with h5py.File(h5_path, "r") as f:
        m = f["matrix"]
        barcodes = np.array([b.decode() for b in m["barcodes"][:]])
        indptr, indices, data = m["indptr"][:], m["indices"][:], m["data"][:].astype(np.float64)
        ftype = np.array([x.decode() for x in m["features"]["feature_type"][:]])
        names = np.array([x.decode() for x in m["features"]["name"][:]])
    gex = ftype == "Gene Expression"
    mito = gex & np.array([n.lower().startswith(tuple(mito_prefixes)) for n in names])
    col = np.repeat(np.arange(len(barcodes)), np.diff(indptr))
    keep = gex[indices]
    n_counts = np.bincount(col[keep], weights=data[keep], minlength=len(barcodes))
    n_genes = np.bincount(col[keep], minlength=len(barcodes))
    n_mito = np.bincount(col[mito[indices]], weights=data[mito[indices]], minlength=len(barcodes))
    qc = pd.DataFrame({"n_counts": n_counts, "n_genes": n_genes, "n_mito": n_mito}, index=pd.Index(barcodes, name="barcode"))
    qc["pct_mito"] = np.where(qc.n_counts > 0, 100 * qc.n_mito / qc.n_counts.where(qc.n_counts > 0, 1), np.nan)
    return qc


def lentiviral_depth(molecules):
    """Lentiviral molecules per barcode from the collapsed molecules."""
    return pd.Series(Counter(cb for cb, _ in molecules), name="lenti_molecules")


DEPTH_BINS = [("1", 1, 1), ("2-3", 2, 3), ("4-9", 4, 9), ("10-49", 10, 49), ("50+", 50, 10 ** 9)]


def matched_uncalled(called_depth, pool_depth, seed=0):
    """Sample uncalled non-cell barcodes with the same lentiviral-depth distribution as the called ones.

    Returns (barcodes, shortage per depth bin). Matching on lentiviral depth keeps the comparison from reflecting depth alone."""
    rng = np.random.default_rng(seed)
    chosen, short = [], {}
    for name, lo, hi in DEPTH_BINS:
        need = int(((called_depth >= lo) & (called_depth <= hi)).sum())
        pool = pool_depth.index[(pool_depth >= lo) & (pool_depth <= hi)].values
        take = min(need, len(pool))
        if take < need:
            short[name] = need - take
        if take:
            chosen.extend(rng.choice(pool, take, replace=False))
    return np.array(chosen), short


def summarize_groups(qc, groups, cell_floor):
    """One row per group; barcodes absent from the raw matrix count as 0 gene-expression UMIs."""
    rows = []
    for name, ids in groups.items():
        ids = pd.Index(ids)
        present = ids.isin(qc.index)
        x = qc.reindex(ids)
        x["n_counts"] = x.n_counts.fillna(0)
        x["n_genes"] = x.n_genes.fillna(0)
        have = x[x.n_counts > 0]
        rows.append({"group": name, "barcodes": len(ids), "in_raw_matrix_%": round(100 * present.mean(), 1),
                     "median_UMIs": float(x.n_counts.median()), "UMIs_p10": float(x.n_counts.quantile(.1)),
                     "UMIs_p90": float(x.n_counts.quantile(.9)), "median_genes": float(x.n_genes.median()),
                     "median_pct_mito_(barcodes_with_UMIs)": round(float(have.pct_mito.median()), 2) if len(have) else np.nan,
                     "%_zero_UMIs": round(100 * float((x.n_counts == 0).mean()), 1),
                     "%_>=500_UMIs": round(100 * float((x.n_counts >= 500).mean()), 1),
                     "%_>=1000_UMIs": round(100 * float((x.n_counts >= 1000).mean()), 1),
                     f"%_>=cell_floor_{int(cell_floor)}_UMIs": round(100 * float((x.n_counts >= cell_floor).mean()), 1)})
    return pd.DataFrame(rows).set_index("group")


def _read_ids(path):
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt") as fh:
        return [l.strip().split(",")[0].split("\t")[0] for l in fh if l.strip()]


def empties_check(qc, molecules, cells, qc_cells, calls, seed=0, n_background=50000):
    depth = lentiviral_depth(molecules)
    cells = set(cells)
    non_cell = depth[~depth.index.isin(cells)]
    called = pd.Index(calls.barcode.unique())
    called_depth = non_cell.reindex(called).fillna(0)
    uncalled_pool = non_cell[~non_cell.index.isin(called)]
    matched, short = matched_uncalled(called_depth[called_depth > 0], uncalled_pool, seed)
    rng = np.random.default_rng(seed)
    no_lenti = qc.index[~qc.index.isin(depth.index)]
    background = rng.choice(no_lenti, min(n_background, len(no_lenti)), replace=False)
    qc_cells = set(qc_cells) & cells
    groups = {"filtered cells that passed your QC": sorted(qc_cells),
              "filtered cells that did not pass your QC": sorted(cells - qc_cells),
              "called empties (clone-dominated, not in cell list)": list(called),
              "uncalled empties, matched on lentiviral depth": list(matched),
              "all uncalled empties with lentiviral reads": list(uncalled_pool.index),
              "barcodes with no lentiviral reads (sample)": list(background)}
    floor = float(qc.reindex(sorted(qc_cells)).n_counts.quantile(0.05))
    return summarize_groups(qc, groups, floor), groups, short, floor


def plot_groups(qc, groups, out):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    colors = {"filtered cells that passed your QC": "#2a78d6", "called empties (clone-dominated, not in cell list)": "#eb6834",
              "uncalled empties, matched on lentiviral depth": "#1baf7a", "barcodes with no lentiviral reads (sample)": "#8d8c86"}
    short = {"filtered cells that passed your QC": "cells (your QC)", "called empties (clone-dominated, not in cell list)": "called empties",
             "uncalled empties, matched on lentiviral depth": "uncalled empties, depth-matched",
             "barcodes with no lentiviral reads (sample)": "no lentiviral reads"}
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.3))
    for ax, (col, label, tr) in zip(axes, [("n_counts", "gene-expression UMIs", lambda v: np.log10(v + 1)),
                                           ("n_genes", "detected genes", lambda v: np.log10(v + 1)),
                                           ("pct_mito", "% mitochondrial (barcodes with UMIs)", lambda v: v)]):
        for name, c in colors.items():
            x = qc.reindex(groups[name])
            v = x[col].dropna() if col == "pct_mito" else x[col].fillna(0)
            v = v[x.n_counts.fillna(0).reindex(v.index) > 0] if col == "pct_mito" else v
            if len(v) == 0:
                continue
            s = np.sort(tr(v.values))
            ax.plot(s, np.arange(1, len(s) + 1) / len(s), color=c, lw=2, label=f"{short[name]} (n={len(v):,})")
        ax.set_xlabel(("log10(" + label + " + 1)") if col != "pct_mito" else label)
        ax.set_ylabel("cumulative fraction of barcodes")
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
        ax.grid(color="#e4e3df", lw=0.7)
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, frameon=False, fontsize=9, loc="lower center", ncol=4, bbox_to_anchor=(0.5, -0.06))
    fig.suptitle("Gene expression of called empties vs cells vs ordinary empties", fontweight="bold")
    fig.tight_layout()
    fig.savefig(out, dpi=140, bbox_inches="tight")
    plt.close(fig)


def main(argv=None):
    ap = argparse.ArgumentParser(prog="lentibc.expression")
    ap.add_argument("what", choices=["empties"])
    ap.add_argument("--raw", default=None, help="raw_feature_bc_matrix.h5 (optional: the check is skipped when it is absent)")
    ap.add_argument("--molecules", required=True)
    ap.add_argument("--whitelist", required=True, help="Cell Ranger filtered barcodes")
    ap.add_argument("--qc-cells", required=True, help="cells that passed your own QC (one barcode per line)")
    ap.add_argument("--calls", required=True, help="audit/empty_droplet_calls.csv")
    ap.add_argument("--out", required=True)
    ap.add_argument("--seed", type=int, default=0)
    a = ap.parse_args(argv)
    if not a.raw or not os.path.exists(a.raw):
        print("skipped: no raw_feature_bc_matrix.h5 given" + (f" ({a.raw} not found)" if a.raw else "") +
              ". This check is optional; the clone calls and every other audit are unaffected.")
        return 0
    from .cache import load_molecules

    os.makedirs(a.out, exist_ok=True)
    pd.set_option("display.width", 250, "display.max_columns", 40)
    qc = barcode_expression_qc(a.raw)
    molecules, _, _, _ = load_molecules(a.molecules)
    tab, groups, short, floor = empties_check(qc, molecules, _read_ids(a.whitelist), _read_ids(a.qc_cells), pd.read_csv(a.calls), a.seed)
    print(tab.T.to_string())
    if short:
        print("\\nnote: not enough uncalled empties to match these lentiviral-depth bins (shortfall):", short)
    print(f"\\ncell_floor = 5th percentile of gene-expression UMIs among QC-passing cells = {floor:.0f}")
    tab.to_csv(f"{a.out}/expression_groups_summary.csv")
    called = qc.reindex(groups["called empties (clone-dominated, not in cell list)"]).fillna({"n_counts": 0, "n_genes": 0})
    called.join(pd.read_csv(a.calls).groupby("barcode").agg(clone=("clone", "first"), clone_umis=("umis", "max"))).to_csv(f"{a.out}/called_empties_expression.csv")
    plot_groups(qc, groups, f"{a.out}/called_empties_expression.png")
    print(f"wrote {a.out}/expression_groups_summary.csv, called_empties_expression.csv, called_empties_expression.png")


if __name__ == "__main__":
    main()
