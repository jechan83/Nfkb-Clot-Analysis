"""Ambient model: clone fractions in non-cell droplets -> Poisson test per (cell, clone)."""
import numpy as np
import pandas as pd
from scipy.stats import nbinom, poisson


def bh(p, m=None):
    """Benjamini-Hochberg q-values. m = number of hypotheses (>= len(p)); pairs that were never tested because
    their count is 0 have p = 1 and only enlarge m, so pass the full universe size when zeros are not in p."""
    p = np.asarray(p)
    n = len(p)
    m = n if m is None else max(int(m), n)
    order = np.argsort(p)
    q = p[order] * m / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(q, 1)
    return out


def auto_min_umi(top_umi, default=2, max_u=30):
    """First interior valley of the top-clone UMI histogram; falls back to `default`."""
    h = np.bincount(np.minimum(top_umi, max_u), minlength=max_u + 1)[1:].astype(float)
    sm = np.convolve(h, [0.25, 0.5, 0.25], mode="same")
    for i in range(1, len(sm) - 1):
        if sm[i] < sm[i - 1] and sm[i] <= sm[i + 1] and sm[:i].max() > 2 * sm[i]:
            return i + 1
    return default


def _tail(k, e, phi, burst=None):
    """P(X >= k) for X ~ Poisson(e), or negative binomial with mean e and variance e + phi e^2 when phi > 0.

    burst=(eps, sizes): mixture null (1 - eps) Poisson + eps x empirical burst distribution, where `sizes` are the observed clone
    counts of single-clone bursts in non-cell droplets (analysis only; see lentibc.nulls). eps = 0 is the plain Poisson tail."""
    if phi <= 0:
        base = poisson.sf(k - 1, e)
    else:
        n = 1.0 / phi
        base = nbinom.sf(k - 1, n, n / (n + e))
    if burst is None or burst[0] <= 0:
        return base
    eps, sizes = burst
    sizes = np.sort(np.asarray(sizes))
    s_b = 1.0 - np.searchsorted(sizes, k, side="left") / len(sizes)      # P(burst size >= k)
    return (1 - eps) * base + eps * s_b


def poisson_test(d, alpha=1e-3, min_umi=2, universe_size=None, exposure="total", max_iter=3, phi=0.0, burst=None):
    """Poisson-vs-ambient test on a pair table with columns cb, umis, cell_total, amb_frac.

    Returns a copy with exposure, expected, p, q, present.
    universe_size: number of hypotheses for BH (all cells x clones); None = only the observed pairs.
    exposure "total": expected = cell_total x clone ambient fraction (cell_total includes the cell's real clone UMIs).
    exposure "excl_called": the cell's own called-clone UMIs are removed from its ambient exposure, iterated
    (calls can only be added, as exposures only shrink); the exposure never drops below the UMIs of uncalled pairs.
    phi > 0 swaps the Poisson null for a negative binomial with the same mean (variance = e + phi x e^2), i.e. an
    overdispersed ("clumpy") ambient; phi = 0 is the Poisson test.
    """
    d = d.copy()
    cell_idx = pd.factorize(d.cb)[0]
    d["exposure"] = d.cell_total.astype(float)
    n_iter = max_iter if exposure == "excl_called" else 1
    for it in range(n_iter):
        d["expected"] = d.exposure * d.amb_frac
        d["p"] = _tail(d.umis.values, d.expected.values, phi, burst)
        d["q"] = bh(d.p.values, universe_size)
        d["present"] = (d.q < alpha) & (d.umis >= min_umi)
        if exposure != "excl_called" or it == n_iter - 1:
            break
        called = np.bincount(cell_idx, weights=np.where(d.present.values, d.umis.values, 0))[cell_idx]
        new = np.maximum(d.cell_total.values - called, 1.0)
        if np.allclose(new, d.exposure.values):
            break
        d["exposure"] = new
    return d


def call_presence(df, whitelist, alpha=1e-3, min_umi=None, universe="all", exposure="total", ambient_max_depth=None, phi=0.0):
    """df: columns cb, clone, umis (molecule counts). Returns df of whitelisted rows with ambient stats.

    universe "all" (default): BH over every cell x clone pair (zero-count pairs included as p = 1);
    "observed": BH over observed pairs only (the behaviour before v0.3.0, ~8x too liberal).
    ambient_max_depth: only empty droplets with at most this many lentiviral UMIs shape the ambient profile (sensitivity
    option; deep "empties" are often dominated by one clone and look like cells or lysed-cell debris)."""
    inside = df.cb.isin(whitelist)
    out = df[~inside]
    if ambient_max_depth is not None:
        out = out[out.groupby("cb").umis.transform("sum") <= ambient_max_depth]
    amb = out.groupby("clone").umis.sum()
    k = df.clone.nunique()
    frac = ((amb.reindex(df.clone.unique()).fillna(0) + 0.5) / (amb.sum() + 0.5 * k)).rename("amb_frac")
    d = df[inside].copy()
    d["cell_total"] = d.groupby("cb").umis.transform("sum")
    d = d.join(frac, on="clone")
    if min_umi is None:
        min_umi = auto_min_umi(d.groupby("cb").umis.max().values)
    m = len(whitelist) * k if universe == "all" else None
    return poisson_test(d, alpha, min_umi, m, exposure, phi=phi), min_umi
