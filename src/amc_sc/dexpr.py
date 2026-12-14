"""Differential expression for M24: TMM, voom weights, (weighted) least squares and moderated t.

Re-implementation in numpy / scipy / statsmodels of published, open-source methods:

* TMM normalisation factors        Robinson & Oshlack 2010 (edgeR ``calcNormFactors(method="TMM")``),
* voom precision weights           Law et al. 2014 (limma ``voom``),
* empirical-Bayes moderated t      Smyth 2004 (limma ``lmFit`` / ``eBayes``, no trend, not robust).

The code follows the published algorithms; it is tested against brute-force least squares and analytic identities
(tests/test_m24.py) and has NOT been compared numerically with the R packages.  Nothing here uses a random number.
"""
from __future__ import annotations

import numpy as np
from scipy import special, stats
from scipy.stats import rankdata
from statsmodels.nonparametric.smoothers_lowess import lowess


def bh(p: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg q-values (NaN stays NaN)."""
    p = np.asarray(p, float)
    q = np.full(p.shape, np.nan)
    ok = np.isfinite(p)
    m = int(ok.sum())
    if m == 0:
        return q
    order = np.argsort(p[ok], kind="mergesort")
    ranked = p[ok][order] * m / np.arange(1, m + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(m)
    out[order] = np.minimum(ranked, 1.0)
    q[ok] = out
    return q


def cpm(counts: np.ndarray, lib: np.ndarray | None = None) -> np.ndarray:
    lib = counts.sum(0) if lib is None else lib
    return counts / lib * 1e6


def filter_expressed(x: np.ndarray, min_value: float, min_samples: int) -> np.ndarray:
    """Boolean mask of rows with ``x >= min_value`` in at least ``min_samples`` columns."""
    return (x >= min_value).sum(1) >= min_samples


def tmm_factors(counts: np.ndarray, logratio_trim: float = 0.3, sum_trim: float = 0.05) -> np.ndarray:
    """TMM normalisation factors (geometric mean 1) for a genes x samples count matrix."""
    counts = np.asarray(counts, float)
    counts = counts[counts.sum(1) > 0]
    lib = counts.sum(0)
    f75 = np.quantile(counts / lib, 0.75, axis=0)
    ref = int(np.argmin(np.abs(f75 - f75.mean())))
    n_r = lib[ref]
    r = counts[:, ref]
    out = np.ones(counts.shape[1])
    for j in range(counts.shape[1]):
        obs, n_o = counts[:, j], lib[j]
        with np.errstate(divide="ignore", invalid="ignore"):
            log_r = np.log2((obs / n_o) / (r / n_r))
            abs_e = (np.log2(obs / n_o) + np.log2(r / n_r)) / 2.0
            v = (n_o - obs) / n_o / obs + (n_r - r) / n_r / r
        fin = np.isfinite(log_r) & np.isfinite(abs_e) & (abs_e > -1e10)
        log_r, abs_e, v = log_r[fin], abs_e[fin], v[fin]
        if log_r.size == 0 or np.max(np.abs(log_r)) < 1e-6:
            continue
        n = log_r.size
        lo_l = np.floor(n * logratio_trim) + 1
        hi_l = n + 1 - lo_l
        lo_s = np.floor(n * sum_trim) + 1
        hi_s = n + 1 - lo_s
        rl, rs = rankdata(log_r), rankdata(abs_e)
        keep = (rl >= lo_l) & (rl <= hi_l) & (rs >= lo_s) & (rs <= hi_s)
        out[j] = 2.0 ** (np.sum(log_r[keep] / v[keep]) / np.sum(1.0 / v[keep]))
    return out / np.exp(np.mean(np.log(out)))


def lm_fit(y: np.ndarray, design: np.ndarray, weights: np.ndarray | None = None) -> dict:
    """Row-wise (weighted) least squares of ``y`` (genes x samples) on ``design`` (samples x p)."""
    y = np.asarray(y, float)
    x = np.asarray(design, float)
    n, p = x.shape
    if np.linalg.matrix_rank(x) < p:
        raise ValueError("design matrix is rank deficient")
    if weights is None:
        xtx_inv = np.linalg.inv(x.T @ x)
        beta = y @ x @ xtx_inv
        cov = np.broadcast_to(xtx_inv, (y.shape[0], p, p))
        resid = y - beta @ x.T
        rss = (resid ** 2).sum(1)
    else:
        w = np.asarray(weights, float)
        xtwx = np.einsum("gs,si,sj->gij", w, x, x)
        xtwy = np.einsum("gs,si,gs->gi", w, x, y)
        cov = np.linalg.inv(xtwx)
        beta = np.einsum("gij,gj->gi", cov, xtwy)
        resid = y - beta @ x.T
        rss = (w * resid ** 2).sum(1)
    df = n - p
    return {"coef": beta, "cov_unscaled": cov, "sigma2": rss / df, "df_residual": df,
            "amean": y.mean(1), "design": x}


def voom_weights(counts: np.ndarray, design: np.ndarray, norm_factors: np.ndarray | None = None,
                 span: float = 0.5) -> tuple[np.ndarray, np.ndarray, dict]:
    """voom: log2-CPM matrix, precision weights and the fitted mean-variance trend."""
    counts = np.asarray(counts, float)
    lib = counts.sum(0) * (1.0 if norm_factors is None else np.asarray(norm_factors, float))
    y = np.log2((counts + 0.5) / (lib + 1.0) * 1e6)
    fit = lm_fit(y, design)
    sx = fit["amean"] + np.mean(np.log2(lib + 1.0)) - np.log2(1e6)
    sy = np.sqrt(np.sqrt(fit["sigma2"]))
    ok = np.isfinite(sx) & np.isfinite(sy)
    delta = 0.01 * (sx[ok].max() - sx[ok].min())
    lo = lowess(sy[ok], sx[ok], frac=span, it=3, delta=delta, return_sorted=True)
    xs, idx = np.unique(lo[:, 0], return_index=True)
    ys = lo[idx, 1]
    fitted = fit["coef"] @ fit["design"].T
    fitted_logcount = np.log2(1e-6 * 2.0 ** fitted * (lib + 1.0))
    pred = np.interp(fitted_logcount, xs, ys)               # clamps outside the range, as approxfun(rule = 2)
    w = 1.0 / np.maximum(pred, 1e-8) ** 4
    return y, w, {"x": xs, "y": ys}


def _trigamma_inverse(x: np.ndarray) -> np.ndarray:
    """Solve trigamma(y) = x by Newton iteration (limma ``trigammaInverse``)."""
    x = np.asarray(x, float)
    y = 0.5 + 1.0 / x
    for _ in range(50):
        tri = special.polygamma(1, y)
        dif = tri * (1.0 - tri / x) / special.polygamma(2, y)
        y = y + dif
        if np.max(-dif / y) < 1e-8:
            break
    return y


def fit_f_dist(s2: np.ndarray, df: float) -> tuple[float, float]:
    """Moment estimates (s0^2, d0) of the scaled-F prior for sample variances (limma ``fitFDist``)."""
    s2 = np.asarray(s2, float)
    s2 = s2[np.isfinite(s2) & (s2 > 0)]
    n = s2.size
    if n < 2:
        return float("nan"), 0.0
    z = np.log(np.maximum(s2, 1e-5 * np.median(s2)))
    e = z - special.digamma(df / 2.0) + np.log(df / 2.0)
    emean = e.mean()
    evar = np.sum((e - emean) ** 2) / (n - 1) - special.polygamma(1, df / 2.0)
    if evar > 0:
        d0 = 2.0 * float(_trigamma_inverse(np.array(evar)))
        s02 = float(np.exp(emean + special.digamma(d0 / 2.0) - np.log(d0 / 2.0)))
    else:
        d0 = float("inf")
        s02 = float(np.exp(emean))
    return s02, d0


def ebayes(fit: dict, contrast: np.ndarray) -> dict:
    """Moderated t for the contrast ``c' beta``; returns logFC, t, p, and the prior (s0^2, d0)."""
    c = np.asarray(contrast, float)
    est = fit["coef"] @ c
    stdev_unscaled = np.sqrt(np.einsum("i,gij,j->g", c, fit["cov_unscaled"], c))
    df = float(fit["df_residual"])
    s02, d0 = fit_f_dist(fit["sigma2"], df)
    if np.isinf(d0):
        post = np.full_like(fit["sigma2"], s02)
        df_total = float(df * fit["sigma2"].size)
    elif d0 == 0.0:
        post = fit["sigma2"].copy()
        df_total = df
    else:
        post = (d0 * s02 + df * fit["sigma2"]) / (d0 + df)
        df_total = min(df + d0, df * fit["sigma2"].size)
    t = est / (np.sqrt(post) * stdev_unscaled)
    p = 2.0 * stats.t.sf(np.abs(t), df_total)
    return {"logfc": est, "t": t, "p": p, "q": bh(p), "s2_prior": s02, "df_prior": d0, "df_total": df_total,
            "s2_post": post, "stdev_unscaled": stdev_unscaled}


def design_groups(group: list[str], first: str, second: str, block: list[str] | None = None
                  ) -> tuple[np.ndarray, np.ndarray]:
    """Design matrix and contrast vector for ``first - second``; ``block`` adds a blocking factor (paired designs).

    Unblocked: one column per group (cell means).  Blocked: indicator of ``first`` plus one column per block.
    """
    group = list(group)
    if block is None:
        x = np.column_stack([[1.0 if g == first else 0.0 for g in group],
                             [1.0 if g == second else 0.0 for g in group]])
        return x, np.array([1.0, -1.0])
    levels = sorted(set(block))
    cols = [[1.0 if g == first else 0.0 for g in group]]
    cols += [[1.0 if b == lev else 0.0 for b in block] for lev in levels]
    x = np.column_stack(cols)
    c = np.zeros(x.shape[1])
    c[0] = 1.0
    return x, c


def sample_qc(logexpr: np.ndarray, n_mad: float = 3.0) -> dict:
    """Sample correlation QC: median Pearson correlation of each sample with the others and an outlier flag."""
    r = np.corrcoef(np.asarray(logexpr, float).T)
    n = r.shape[0]
    med = np.array([np.median(np.delete(r[i], i)) for i in range(n)])
    centre = np.median(med)
    mad = 1.4826 * np.median(np.abs(med - centre))
    flag = med < centre - n_mad * mad if mad > 0 else np.zeros(n, bool)
    return {"corr": r, "median_corr": med, "outlier": flag, "centre": float(centre), "scaled_mad": float(mad)}
