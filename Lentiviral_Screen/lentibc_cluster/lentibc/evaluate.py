"""Evaluate and compare presence-calling methods for (cell, clone) UMI counts.

Pair table columns: cb, clone, umis, cell_total, amb_frac, expected (= cell_total * amb_frac).
Methods return a boolean "present" array aligned to the table.
"""
import argparse
import gzip
import os

import numpy as np
import pandas as pd
import scipy.io
from scipy.optimize import minimize, minimize_scalar
from scipy.special import expit, gammaln
from scipy.stats import nbinom, norm, poisson
from sklearn.mixture import GaussianMixture

from .background import bh, poisson_test


# ---------------------------------------------------------------- loading
def load_pairs(outdir):
    """Rebuild the pair table from a lentibc output dir (raw clone matrix + clone_table)."""
    with gzip.open(f"{outdir}/clone_counts_raw/matrix.mtx.gz", "rb") as f:
        m = scipy.io.mmread(f).tocoo()
    rd = lambda n: [l.strip() for l in gzip.open(f"{outdir}/clone_counts_raw/{n}.tsv.gz", "rt")]
    cells, clones = np.array(rd("barcodes")), np.array(rd("features"))
    d = pd.DataFrame({"cb": cells[m.row], "clone": clones[m.col], "umis": m.data.astype(int)})
    amb = pd.read_csv(f"{outdir}/clone_table.csv", index_col=0).ambient_frac
    d["amb_frac"] = d.clone.map(amb)
    d["cell_total"] = d.groupby("cb").umis.transform("sum")
    d["expected"] = d.cell_total * d.amb_frac
    return d


# ---------------------------------------------------------------- method 1: Poisson vs ambient
def poisson_call(d, alpha=1e-3, min_umi=2, universe="all", n_cells=None, n_clones=None, exposure="total", phi=0.0):
    """Same test as the pipeline (background.poisson_test). universe "observed" reproduces releases before 0.3.0."""
    m = None
    if universe == "all":
        m = (n_cells or d.cb.nunique()) * (n_clones or d.clone.nunique())
    return poisson_test(d[["cb", "umis", "cell_total", "amb_frac"]], alpha, min_umi, m, exposure, phi=phi).present.values


def nb_call(d, phi, alpha=1e-3, min_umi=2, universe="all", **kw):
    """Negative-binomial ambient (variance = e + phi e^2); phi from audit.estimate_phi on non-cell droplets."""
    return poisson_call(d, alpha, min_umi, universe, phi=phi, **kw)


# ---------------------------------------------------------------- method 2: GMM variants
def _gmm_posterior(x, max_k=3, seed=0, max_fit=300_000, min_sep=0.0):
    """Fit 1..max_k Gaussians by BIC on feature x; return P(highest-mean component) and the fit.

    Returns zeros when BIC prefers one component or the top and next-highest means differ by < min_sep."""
    x = np.asarray(x, float).reshape(-1, 1)
    fit_x = x if len(x) <= max_fit else x[np.random.default_rng(seed).choice(len(x), max_fit, replace=False)]
    fits = [GaussianMixture(k, n_init=3, random_state=seed).fit(fit_x) for k in range(1, max_k + 1)]
    best = min(fits, key=lambda g: g.bic(fit_x))
    if best.n_components == 1:
        return np.zeros(len(x)), best
    means = np.sort(best.means_.ravel())
    if means[-1] - means[-2] < min_sep:
        return np.zeros(len(x)), best
    top = int(np.argmax(best.means_.ravel()))
    return best.predict_proba(x)[:, top], best


def gmm_call(d, max_k=3, seed=0, max_fit=300_000):
    """Original setup: pooled GMM on log2(UMI), posterior >= 0.5."""
    post, fit = _gmm_posterior(np.log2(d.umis.values), max_k, seed, max_fit)
    return post >= 0.5, post, fit


def gmm_variants(d, fdr=0.05, min_clone_pairs=150, seed=0):
    """Fairer GMM baselines. Returns {name: (present, posterior)}.

    gmm_fdr        pooled log2(UMI), Bayesian FDR instead of a 0.5 cutoff
    gmm_ratio_fdr  pooled log2(UMI / expected ambient): puts depth and clone abundance into the feature
    gmm_frac_fdr   pooled log2(UMI / cell total UMIs)
    gmm_clone_fdr  one GMM per clone on log2(UMI) (<= 2 components, means >= 1 log2 apart);
                   clones with few pairs fall back to the pooled ratio posterior
    """
    out = {}
    post, _ = _gmm_posterior(np.log2(d.umis.values), seed=seed)
    out["gmm_fdr"] = (bayes_fdr_call(post, fdr), post)
    ratio = np.log2(d.umis.values / d.expected.values)
    post_r, _ = _gmm_posterior(ratio, seed=seed)
    out["gmm_ratio_fdr"] = (bayes_fdr_call(post_r, fdr), post_r)
    frac = np.log2(d.umis.values / d.cell_total.values)
    post_f, _ = _gmm_posterior(frac, seed=seed)
    out["gmm_frac_fdr"] = (bayes_fdr_call(post_f, fdr), post_f)
    post_c = post_r.copy()
    lx = np.log2(d.umis.values)
    for _, idx in d.groupby("clone").indices.items():
        if len(idx) >= min_clone_pairs:
            post_c[idx], _ = _gmm_posterior(lx[idx], max_k=2, seed=seed, min_sep=1.0)
    out["gmm_clone_fdr"] = (bayes_fdr_call(post_c, fdr), post_c)
    return out


def gmm2d_call(d, max_k=3, seed=0, max_fit=300_000):
    """Covariate-aware GMM baseline: 2-D mixture on (log2 k, log2 expected ambient); BIC picks 1-3 full-covariance
    components and the component with the highest mean of log2(k / e) is 'signal' (posterior >= 0.5). Unlike the 1-D
    GMMs it can model the expected background directly."""
    x = np.column_stack([np.log2(d.umis.values), np.log2(d.expected.values)])
    fit_x = x if len(x) <= max_fit else x[np.random.default_rng(seed).choice(len(x), max_fit, replace=False)]
    fits = [GaussianMixture(k, n_init=2, random_state=seed).fit(fit_x) for k in range(1, max_k + 1)]
    best = min(fits, key=lambda g: g.bic(fit_x))
    if best.n_components == 1:
        return np.zeros(len(d), bool), np.zeros(len(d)), best
    top = int(np.argmax(best.means_[:, 0] - best.means_[:, 1]))
    post = best.predict_proba(x)[:, top]
    return post >= 0.5, post, best


# ---------------------------------------------------------------- method 3: EM mixture
def _lognorm_logpmf(k, mu, sigma):
    """Discretised lognormal on k >= 1, normalised for truncation at k >= 1."""
    hi = norm.cdf((np.log(k + 0.5) - mu) / sigma)
    lo = norm.cdf((np.log(k - 0.5) - mu) / sigma)
    z = 1 - norm.cdf((np.log(0.5) - mu) / sigma)
    return np.log(np.clip(hi - lo, 1e-300, None)) - np.log(max(z, 1e-300))


def _zt_pois_logpmf(k, m):
    m = np.clip(m, 1e-12, None)
    return k * np.log(m) - m - gammaln(k + 1) - np.log(-np.expm1(-m))


def _em_run(d, init_present, n_iter=200, tol=1e-7):
    """One EM fit from one starting set of 'present' pairs. Returns (posterior P(signal), params)."""
    k = d.umis.values.astype(float)
    cell_idx = pd.factorize(d.cb)[0]
    f = d.amb_frac.values
    r = np.where(init_present, 0.95, 0.05)
    lam, mu, sigma, pi, prev = 1.0, np.log(10.0), 1.0, r.mean(), -np.inf
    uk, inv = np.unique(k, return_inverse=True)
    for it in range(n_iter):
        pi = float(np.clip(r.mean(), 1e-6, 1 - 1e-6))
        wk = np.bincount(inv, weights=r)  # signal fit depends on k only
        nll = lambda t: -(wk * _lognorm_logpmf(uk, t[0], np.exp(t[1]))).sum()
        t = minimize(nll, [mu, np.log(sigma)], method="L-BFGS-B",
                     bounds=[(np.log(1.5), 8), (np.log(0.1), np.log(4))]).x
        mu, sigma = t[0], float(np.exp(t[1]))
        w0 = 1 - r
        # ambient depth per cell = UMIs not attributed to signal (cell_total also holds real-clone UMIs)
        amb_depth = np.bincount(cell_idx, weights=w0 * k)[cell_idx]
        ex = np.maximum(amb_depth - w0 * k, 0) * f + 1e-9  # leave the clone itself out of its own expectation
        lam = minimize_scalar(lambda L: -(w0 * _zt_pois_logpmf(k, L * ex)).sum(),
                              bounds=(0.2, 5), method="bounded").x
        ls = np.log(pi) + _lognorm_logpmf(k, mu, sigma)
        ln = np.log(1 - pi) + _zt_pois_logpmf(k, lam * ex)
        r = expit(ls - ln)
        ll = np.logaddexp(ls, ln).sum()
        if abs(ll - prev) < tol * abs(ll):
            break
        prev = ll
    return r, dict(pi=pi, lam=lam, mu=mu, sigma=sigma, iters=it + 1, loglik=float(ll),
                   mu_at_bound=bool(abs(mu - np.log(1.5)) < 1e-3))


def em_call(d, n_iter=200, tol=1e-7, fdr=0.05, init_present=None, multistart=True):
    """Two-component mixture over observed pairs.

    noise  ~ zero-truncated Poisson(lam * expected)   (ambient / chimeras, scales with depth & clone)
    signal ~ discretised lognormal(mu, sigma)
    Returns (present at Bayesian FDR, posterior P(signal), params).

    The likelihood has many local optima on real data (nine starts on the 9,206-cell run reached six distinct fixed
    points, log-likelihoods -953,424 to -964,554, and two starts that differed by five pairs landed in different ones),
    so a single start is not reproducible. With multistart (default) the fit is run from several data-driven starts
    (the given one, the top 0.3% / 1% of pairs by observed/expected, pairs with >= 20 and >= 50 UMIs) and the
    highest log-likelihood is kept; params["starts"] lists every start for the run record.
    The noise model is Poisson, so a heavy-tailed (clumpy) ambient can still be absorbed by the signal component: the
    mixture is a heuristic ranking, not a validated caller."""
    if init_present is None:
        init_present = poisson_call(d)
    starts = {"given": np.asarray(init_present, bool)}
    if multistart:
        ratio = d.umis.values / np.maximum(d.expected.values, 1e-12)
        starts["top 0.3% by observed/expected"] = ratio >= np.quantile(ratio, 0.997)
        starts["top 1% by observed/expected"] = ratio >= np.quantile(ratio, 0.99)
        starts["UMIs >= 20"] = d.umis.values >= 20
        starts["UMIs >= 50"] = d.umis.values >= 50
    fits = {n: _em_run(d, init, n_iter, tol) for n, init in starts.items() if init.any()}
    best = max(fits, key=lambda n: fits[n][1]["loglik"])
    r, par = fits[best]
    par = dict(par, start=best)
    par["starts"] = [{"start": n, "loglik": round(p["loglik"], 1), "mu": round(p["mu"], 3), "sigma": round(p["sigma"], 3),
                      "pi": round(p["pi"], 5), "calls": int(bayes_fdr_call(rr, fdr).sum()), "mu_at_bound": p["mu_at_bound"]}
                     for n, (rr, p) in fits.items()]
    par["n_starts_at_best"] = int(sum(abs(p["loglik"] - par["loglik"]) < 1.0 for _, p in fits.values()))
    par["distinct_optima"] = len({(round(p["mu"], 1), round(p["sigma"], 1)) for _, p in fits.values()})
    return bayes_fdr_call(r, fdr), r, par


def em_report(par):
    """Summary of the EM fit for run_info.json; warns when the optimum is not well determined."""
    import warnings
    info = {k: par[k] for k in ("start", "pi", "lam", "mu", "sigma", "loglik", "mu_at_bound", "n_starts_at_best", "distinct_optima")}
    info["starts"] = par["starts"]
    info["median_signal_UMIs"] = float(np.exp(par["mu"]))
    if par["mu_at_bound"] or (par["n_starts_at_best"] < 2 and par["distinct_optima"] > 1):
        warnings.warn("the EM mixture (medium/low tiers) was reached from only one start or sits on a parameter bound "
                      f"({par['distinct_optima']} distinct optima over {len(par['starts'])} starts); treat the medium/low tiers as "
                      "exploratory. The high tier does not depend on the EM.")
    return info


def bayes_fdr_call(post, alpha=0.05):
    """Call the largest set of pairs whose mean (1 - posterior) is <= alpha."""
    order = np.argsort(-post)
    cum = np.cumsum(1 - post[order]) / np.arange(1, len(post) + 1)
    ok = np.where(cum <= alpha)[0]
    out = np.zeros(len(post), bool)
    if len(ok):
        out[order[: ok[-1] + 1]] = True
    return out


# ---------------------------------------------------------------- diagnostics
def zt_poisson_rate(mean):
    """MLE of a zero-truncated Poisson rate from its mean: solve L / (1 - e^-L) = mean."""
    if mean <= 1:
        return 0.0
    return minimize_scalar(lambda L: (L / (1 - np.exp(-L)) - mean) ** 2, bounds=(1e-6, 50), method="bounded").x


def clones_per_cell(d, present, cells):
    n = d[present].groupby("cb").size().reindex(cells).fillna(0).astype(int)
    return n


def summarize(d, calls):
    """calls: {method: bool array}. Returns per-method table plus pairwise Jaccard."""
    cells = d.cb.unique()
    rows = []
    for name, p in calls.items():
        n = clones_per_cell(d, p, cells)
        pos = n[n > 0]
        lam = zt_poisson_rate(pos.mean()) if len(pos) else np.nan
        exp2 = lam ** 2 * np.exp(-lam) / (2 * (1 - np.exp(-lam))) if lam > 0 else np.nan  # P(n=2 | n>=1)
        rows.append(dict(method=name, pairs_present=int(p.sum()), cells_called=len(pos),
                         one=int((n == 1).sum()), two=int((n == 2).sum()), three_plus=int((n >= 3).sum()),
                         frac_multi=float((pos >= 2).mean()) if len(pos) else np.nan,
                         moi_lambda=lam, expected_frac_two_if_poisson=exp2,
                         median_umi_present=float(d.umis[p].median()) if p.any() else np.nan,
                         min_umi_present=int(d.umis[p].min()) if p.any() else 0))
    names = list(calls)
    jac = pd.DataFrame(index=names, columns=names, dtype=float)
    for a in names:
        for b in names:
            u = (calls[a] | calls[b]).sum()
            jac.loc[a, b] = (calls[a] & calls[b]).sum() / u if u else np.nan
    return pd.DataFrame(rows).set_index("method"), jac


# ---------------------------------------------------------------- simulation with known truth
def simulate(d, n_cells=3000, moi=1.3, sig_mu=3.0, sig_sigma=1.0, nb_size=2.0, noise_inflation=1.0, seed=0,
             depth_mode="exposure", nb_phi=0.0):
    """Truth-known pair table. Signal is negative binomial (a different family from the EM's lognormal)
    with a per-pair lognormal mean; noise is a multinomial draw from the observed ambient profile.
    depth_mode "exposure" (default): ambient depth is drawn from the real ambient exposure of ALL cells (cell total minus
    the UMIs of called clones), so deep cells are represented; "quiet": only cells with no strong clone (the old
    behaviour, which understates ambient in deep cells). noise_inflation > 1 adds extra gamma-distributed per-cell
    background; nb_phi > 0 makes each (cell, clone) background count overdispersed (gamma-Poisson, variance = mean(1 + phi x mean))."""
    rng = np.random.default_rng(seed)
    cl = d.groupby("clone").agg(f=("amb_frac", "first"), w=("umis", "sum"))
    f = (cl.f / cl.f.sum()).values
    w = (cl.w / cl.w.sum()).values
    if depth_mode == "quiet":
        quiet = d.groupby("cb").agg(t=("cell_total", "first"), m=("umis", "max"))
        depth = quiet[quiet.m <= 3].t.values
        depth = depth if len(depth) else quiet.t.values
    else:
        base = poisson_test(d[["cb", "umis", "cell_total", "amb_frac"]], 1e-3, 2, None, "excl_called")
        depth = base.groupby("cb").exposure.first().values
    rows = []
    for c in range(n_cells):
        n_true = 0
        while n_true == 0:
            n_true = rng.poisson(moi)
        true = rng.choice(len(f), size=min(n_true, len(f)), replace=False, p=w)
        T = max(int(rng.choice(depth) * (rng.gamma(4, 1 / 4) if noise_inflation > 1 else 1) * noise_inflation), 1)
        if nb_phi > 0:
            counts = rng.poisson(T * f * rng.gamma(1 / nb_phi, nb_phi, size=len(f))).astype(int)
        else:
            counts = rng.multinomial(T, f).astype(int)
        is_true = np.zeros(len(f), bool)
        for j in true:
            mean = np.exp(rng.normal(sig_mu, sig_sigma))
            counts[j] += nbinom.rvs(nb_size, nb_size / (nb_size + mean), random_state=rng)
            is_true[j] = True
        nz = np.nonzero(counts)[0]
        rows.append(pd.DataFrame({"cb": f"s{c}", "clone": cl.index.values[nz], "umis": counts[nz],
                                  "amb_frac": f[nz], "truth": is_true[nz]}))
    s = pd.concat(rows, ignore_index=True)
    s["cell_total"] = s.groupby("cb").umis.transform("sum")
    s["expected"] = s.cell_total * s.amb_frac
    return s


def score(s, calls):
    rows = []
    for name, p in calls.items():
        tp = int((p & s.truth.values).sum())
        fp = int((p & ~s.truth.values).sum())
        fn = int((~p & s.truth.values).sum())
        prec, rec = tp / max(tp + fp, 1), tp / max(tp + fn, 1)
        sets_ok = (s.assign(p=p).groupby("cb").apply(lambda g: (g.p == g.truth).all(), include_groups=False)).mean()
        rows.append(dict(method=name, precision=prec, recall=rec, f1=2 * prec * rec / max(prec + rec, 1e-12),
                         fp=fp, fn=fn, cells_exactly_right=float(sets_ok)))
    return pd.DataFrame(rows).set_index("method")


def run_methods(d, fdr=0.05):
    pc = poisson_call(d)
    gp, _, gfit = gmm_call(d)
    ep, post, par = em_call(d, fdr=fdr, init_present=pc)
    calls = {"poisson": pc, "gmm": gp, **{k: v[0] for k, v in gmm_variants(d, fdr).items()}, "em": ep}
    return calls, post, dict(gmm_components=gfit.n_components, **par)


# ---------------------------------------------------------------- plots + CLI
def plots(d, calls, post, par, sims, outdir):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    os.makedirs(outdir, exist_ok=True)
    k = np.arange(1, int(min(d.umis.max(), 300)) + 1)
    fig, ax = plt.subplots(1, 3, figsize=(16, 4))
    ax[0].hist(np.log2(d.umis), bins=60, density=True, color="0.8", label="all (cell, clone) pairs")
    xs = np.log2(k)
    ax[0].plot(xs, par["pi"] * np.exp(_lognorm_logpmf(k, par["mu"], par["sigma"])) * k * np.log(2) , label="signal comp.")
    ax[0].set(xlabel="log2 UMI", ylabel="density", title="EM mixture on pair UMI counts")
    ax[0].legend()
    for name, p in calls.items():
        n = clones_per_cell(d, p, d.cb.unique())
        n = n[n > 0]
        ax[1].plot(*np.unique(np.minimum(n, 6), return_counts=True), marker="o", label=name)
    ax[1].set(xlabel="clones per called cell (6 = 6+)", ylabel="cells", yscale="log", title="Multiplicity by method")
    ax[1].legend()
    for lab, df in sims.items():
        ax[2].scatter(df.recall, df.precision, label=None)
        for m, r in df.iterrows():
            ax[2].annotate(f"{m}\n{lab}", (r.recall, r.precision), fontsize=7)
    ax[2].set(xlabel="recall", ylabel="precision", title="Simulation (truth known)")
    fig.tight_layout()
    fig.savefig(f"{outdir}/evaluation.png", dpi=130)
    plt.close(fig)


def main(argv=None):
    ap = argparse.ArgumentParser(prog="lentibc.evaluate")
    ap.add_argument("--run", required=True, help="lentibc output dir")
    ap.add_argument("--out", default=None)
    ap.add_argument("--fdr", type=float, default=0.05)
    ap.add_argument("--sim-cells", type=int, default=3000)
    a = ap.parse_args(argv)
    out = a.out or f"{a.run}/eval"
    os.makedirs(out, exist_ok=True)

    d = load_pairs(a.run)
    calls, post, par = run_methods(d, a.fdr)
    summ, jac = summarize(d, calls)
    summ.to_csv(f"{out}/method_summary.csv")
    jac.to_csv(f"{out}/method_jaccard.csv")
    d.assign(**{f"call_{m}": v for m, v in calls.items()}, p_signal_em=post).to_csv(
        f"{out}/pair_calls.csv.gz", index=False)
    pd.Series(par).to_csv(f"{out}/em_params.csv", header=["value"])
    print("EM params:", {k: round(v, 3) if isinstance(v, float) else v for k, v in par.items()})
    print(summ.round(3).to_string()); print(jac.round(3).to_string())

    # simulations: matched to the fitted signal, plus a harder low-signal / high-background setting
    sims = {}
    for lab, kw in {"matched": dict(sig_mu=par["mu"], sig_sigma=par["sigma"]),
                    "weak_signal": dict(sig_mu=np.log(5), sig_sigma=0.8),
                    "noisy": dict(sig_mu=par["mu"], sig_sigma=par["sigma"], noise_inflation=2.0)}.items():
        s = simulate(d, n_cells=a.sim_cells, **kw)
        sc, _, _ = run_methods(s, a.fdr)
        sims[lab] = score(s, sc)
        print(f"\nsimulation: {lab}"); print(sims[lab].round(3).to_string())
        sims[lab].to_csv(f"{out}/sim_{lab}.csv")
    plots(d, calls, post, par, sims, out)


if __name__ == "__main__":
    main()
