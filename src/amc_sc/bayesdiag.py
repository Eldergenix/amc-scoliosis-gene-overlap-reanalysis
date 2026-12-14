"""M18 part 2: MCMC diagnostics and PSIS leave-one-out in plain numpy / scipy.

Rank-normalised split R-hat and bulk / tail effective sample size follow Vehtari, Gelman, Simpson, Carpenter and
Buerkner (2021, Bayesian Analysis 16:667); Pareto-smoothed importance sampling follows Vehtari, Simpson, Gelman, Yao and
Gabry (2024, JMLR 25:72) with the generalised-Pareto fit of Zhang and Stephens (2009). The functions are written to
reproduce ArviZ (checked against the values ArviZ computed at the build stage); they exist so that the `amcsc`
environment can regenerate every result without the sampler stack.
"""
from __future__ import annotations

import numpy as np
from scipy import special, stats


def split_chains(x: np.ndarray) -> np.ndarray:
    """(chains, draws) -> (2 chains, draws // 2); the middle draw is dropped if draws is odd."""
    x = np.asarray(x, float)
    n = x.shape[1]
    h = n // 2
    return np.concatenate([x[:, :h], x[:, n - h:]], axis=0)


def z_scale(x: np.ndarray) -> np.ndarray:
    r = stats.rankdata(x, method="average").reshape(x.shape)
    return stats.norm.ppf((r - 3.0 / 8.0) / (x.size + 0.25))


def _rhat(x: np.ndarray) -> float:
    n = x.shape[1]
    w = x.var(axis=1, ddof=1).mean()
    b = n * x.mean(axis=1).var(ddof=1)
    return float(np.sqrt(((n - 1) / n * w + b / n) / w))


def rhat_rank(x: np.ndarray) -> float:
    """Rank-normalised split R-hat: maximum of the bulk and the folded (tail) version."""
    s = split_chains(x)
    bulk = _rhat(z_scale(s))
    folded = _rhat(z_scale(np.abs(s - np.median(s))))
    return max(bulk, folded)


def _autocov(x: np.ndarray) -> np.ndarray:
    """Biased autocovariance of each chain (rows) by FFT."""
    n = x.shape[1]
    m = 1 << int(np.ceil(np.log2(2 * n - 1)))
    c = x - x.mean(axis=1, keepdims=True)
    f = np.fft.rfft(c, n=m, axis=1)
    return np.fft.irfft(f * np.conj(f), n=m, axis=1)[:, :n] / n


def _ess(x: np.ndarray) -> float:
    """Effective sample size from Geyer's initial monotone sequence over chains (Stan / ArviZ convention)."""
    x = np.asarray(x, float)
    nc, n = x.shape
    if np.ptp(x) == 0:
        return float("nan")
    acov = _autocov(x)
    mean_var = acov[:, 0].mean() * n / (n - 1.0)
    var_plus = mean_var * (n - 1.0) / n
    if nc > 1:
        var_plus += x.mean(axis=1).var(ddof=1)
    rho = np.zeros(n)
    even, odd = 1.0, 1.0 - (mean_var - acov[:, 1].mean()) / var_plus
    rho[0], rho[1] = even, odd
    t = 1
    while t < (n - 3) and (even + odd) > 0.0:
        even = 1.0 - (mean_var - acov[:, t + 1].mean()) / var_plus
        odd = 1.0 - (mean_var - acov[:, t + 2].mean()) / var_plus
        if even + odd >= 0:
            rho[t + 1], rho[t + 2] = even, odd
        t += 2
    max_t = t - 2
    if even > 0:
        rho[max_t + 1] = even
    t = 1
    while t <= max_t - 2:
        if rho[t + 1] + rho[t + 2] > rho[t - 1] + rho[t]:
            rho[t + 1] = (rho[t - 1] + rho[t]) / 2.0
            rho[t + 2] = rho[t + 1]
        t += 2
    ess = nc * n
    tau = -1.0 + 2.0 * rho[: max_t + 1].sum() + rho[max_t + 1: max_t + 2].sum()
    tau = max(tau, 1.0 / np.log10(ess))
    return float(ess / tau)


def ess_bulk(x: np.ndarray) -> float:
    return _ess(z_scale(split_chains(x)))


def ess_tail(x: np.ndarray) -> float:
    x = np.asarray(x, float)
    q05, q95 = np.quantile(x, [0.05, 0.95])
    return float(min(_ess(split_chains((x <= q05).astype(float))), _ess(split_chains((x >= q95).astype(float)))))


def ess_mean(x: np.ndarray) -> float:
    return _ess(split_chains(x))


def ebfmi(energy: np.ndarray) -> np.ndarray:
    """Estimated Bayesian fraction of missing information per chain (rows = chains)."""
    e = np.asarray(energy, float)
    return np.square(np.diff(e, axis=1)).mean(axis=1) / e.var(axis=1, ddof=0)


# ----------------------------------------------------------------------------------------------- PSIS
def gpdfit(x: np.ndarray) -> tuple[float, float]:
    """Generalised Pareto fit to a sorted positive sample (Zhang and Stephens 2009), with the weak prior on k of PSIS."""
    prior_bs, prior_k = 3.0, 10.0
    n = len(x)
    m = 30 + int(n ** 0.5)
    b = 1.0 - np.sqrt(m / (np.arange(1, m + 1, dtype=float) - 0.5))
    b /= prior_bs * x[int(n / 4 + 0.5) - 1]
    b += 1.0 / x[-1]
    k = np.log1p(-b[:, None] * x).mean(axis=1)
    L = n * (np.log(-(b / k)) - k - 1.0)
    with np.errstate(over="ignore"):                       # exp overflow gives weight 0 for that grid point, as intended
        w = 1.0 / np.exp(L - L[:, None]).sum(axis=1)
    keep = w >= 10 * np.finfo(float).eps
    w, b = w[keep], b[keep]
    w /= w.sum()
    b_post = float((b * w).sum())
    k_post = float(np.log1p(-b_post * x).mean())
    sigma = -k_post / b_post
    k_post = (n * k_post + prior_k * 0.5) / (n + prior_k)
    return k_post, sigma


def gpinv(p: np.ndarray, k: float, sigma: float) -> np.ndarray:
    if sigma <= 0:
        return np.full_like(p, np.nan)
    x = -np.log1p(-p) if k == 0 else np.expm1(-k * np.log1p(-p)) / k
    return x * sigma


def psis_weights(log_ratios: np.ndarray, reff: float = 1.0) -> tuple[np.ndarray, np.ndarray]:
    """Pareto-smoothed, normalised log importance weights. log_ratios: (draws, observations). Returns (log w, k)."""
    lw = np.array(log_ratios, float, copy=True)
    S, n = lw.shape
    cut_ind = -int(np.ceil(min(S / 5.0, 3 * (S / reff) ** 0.5))) - 1
    ks = np.empty(n)
    tiny = np.log(np.finfo(float).tiny)
    for i in range(n):
        x = lw[:, i] - lw[:, i].max()
        order = np.argsort(x, kind="stable")
        xcut = max(x[order[cut_ind]], tiny)
        tail = np.where(x > xcut)[0]
        nt = len(tail)
        if nt <= 4:
            k = np.inf
        else:
            tord = np.argsort(x[tail], kind="stable")
            xt = x[tail][tord]
            ecut = np.exp(xcut)
            k, sigma = gpdfit(np.exp(xt) - ecut)
            if np.isfinite(k):
                sm = np.log(gpinv((np.arange(0.5, nt)) / nt, k, sigma) + ecut)
                x[tail[tord]] = sm
                x[x > 0] = 0.0
        ks[i] = k
        lw[:, i] = x - special.logsumexp(x)
    return lw, ks


def psis_loo(loglik: np.ndarray, reff: float = 1.0) -> dict:
    """PSIS-LOO from a (draws, observations) log-likelihood matrix.

    reff = relative efficiency of the draws; ArviZ uses the mean over all sampled parameters of ESS(mean) / draws."""
    S, n = loglik.shape
    lw, k = psis_weights(-loglik, reff)
    elpd_i = special.logsumexp(lw + loglik, axis=0)
    lppd_i = special.logsumexp(loglik, axis=0) - np.log(S)
    return {"elpd_loo": float(elpd_i.sum()), "se": float(np.sqrt(n * elpd_i.var(ddof=0))), "p_loo": float((lppd_i - elpd_i).sum()),
            "pareto_k": k, "elpd_i": elpd_i, "log_weights": lw, "reff": reff}


def auroc(score: np.ndarray, y: np.ndarray) -> float:
    y = np.asarray(y).astype(bool)
    r = stats.rankdata(score)
    n1, n0 = y.sum(), (~y).sum()
    return float((r[y].sum() - n1 * (n1 + 1) / 2.0) / (n1 * n0))
