"""Extensions of the M0 Firth logistic regression used from M7 on.

``amc_sc.stats.firth_logistic`` gives Wald intervals and 1-df penalized likelihood-ratio tests.  This module adds,
without changing that code:

* a Firth fit for grouped binomial data in which any coefficient can be held at an arbitrary value (the penalty
  0.5 * log|X'WX| is always computed from the FULL design, Heinze & Schemper 2002);
* profile-penalized-likelihood confidence intervals;
* joint (multi-df) penalized likelihood-ratio tests;
* the closed-form Firth likelihood-ratio test of a 2 x 2 table and its exact power by complete enumeration.

Individual-level data are the special case trials = 1.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import optimize
from scipy import stats as st
from scipy.special import expit, xlogy

CHI2_95_1DF = float(st.chi2.ppf(0.95, 1))


class FirthNotConverged(RuntimeError):
    pass


def penalized_loglik(X: np.ndarray, s: np.ndarray, n: np.ndarray, beta: np.ndarray) -> float:
    """Binomial log-likelihood (without the constant binomial coefficient) + 0.5 * log|X' W X|."""
    pi = expit(X @ beta)
    w = n * pi * (1 - pi)
    sign, logdet = np.linalg.slogdet((X.T * w) @ X)
    if sign <= 0:
        return -np.inf
    return float(np.sum(xlogy(s, pi) + xlogy(n - s, 1 - pi)) + 0.5 * logdet)


def firth_fit(X: np.ndarray, s: np.ndarray, n: np.ndarray | None = None, fixed: dict[int, float] | None = None,
              max_iter: int = 500, tol: float = 1e-10) -> dict:
    """Maximize the Jeffreys-penalized binomial likelihood; coefficients in ``fixed`` are held at the given values.

    ``X`` (m x p) design incl. intercept, ``s`` successes, ``n`` trials (default 1 per row).
    Returns beta, the inverse Fisher information of the full design at the solution, the penalized log-likelihood
    and the number of iterations.
    """
    X = np.asarray(X, float)
    s = np.asarray(s, float)
    n = np.ones_like(s) if n is None else np.asarray(n, float)
    fixed = dict(fixed or {})
    p = X.shape[1]
    free = np.array([j for j in range(p) if j not in fixed], dtype=int)
    beta = np.zeros(p)
    for j, v in fixed.items():
        beta[j] = v
    pll = penalized_loglik(X, s, n, beta)
    if not np.isfinite(pll):
        raise FirthNotConverged("singular information matrix at the starting value")
    for it in range(1, max_iter + 1):
        pi = expit(X @ beta)
        w = n * pi * (1 - pi)
        info = (X.T * w) @ X
        inv = np.linalg.inv(info)
        h = np.einsum("ij,jk,ik->i", X, inv, X) * w                 # summed leverage of each group (full design)
        score = X.T @ (s - n * pi + h * (0.5 - pi))
        if len(free) == 0:
            break
        step = np.zeros(p)
        step[free] = np.linalg.solve(info[np.ix_(free, free)], score[free])
        mx = np.abs(step).max()
        if mx > 5:
            step *= 5 / mx
        for _ in range(40):                                         # step halving on the penalized likelihood
            new = penalized_loglik(X, s, n, beta + step)
            if new >= pll - 1e-12:
                break
            step = step / 2
        beta = beta + step
        pll = penalized_loglik(X, s, n, beta)
        if np.abs(step).max() < tol:
            break
    else:
        raise FirthNotConverged("Firth logistic regression did not converge")
    pi = expit(X @ beta)
    info = (X.T * (n * pi * (1 - pi))) @ X
    return {"beta": beta, "cov": np.linalg.inv(info), "pll": pll, "n_iter": it}


def profile_ci(X: np.ndarray, s: np.ndarray, n: np.ndarray | None, j: int, fit: dict | None = None,
               level_chi2: float = CHI2_95_1DF) -> tuple[float, float]:
    """Profile-penalized-likelihood interval for coefficient ``j``: {b : 2 (pll_max - pll_profile(b)) <= chi2}."""
    fit = fit or firth_fit(X, s, n)
    bhat, se = fit["beta"][j], float(np.sqrt(fit["cov"][j, j]))

    def g(b: float) -> float:
        return 2 * (fit["pll"] - firth_fit(X, s, n, fixed={j: b})["pll"]) - level_chi2

    out = []
    for sign in (-1.0, 1.0):
        lo, width = bhat, se
        for _ in range(60):
            hi = lo + sign * width
            if g(hi) > 0:
                break
            lo, width = hi, width * 2
        else:
            raise FirthNotConverged("profile interval could not be bracketed")
        a, b = (hi, lo) if sign < 0 else (lo, hi)
        out.append(float(optimize.brentq(g, a, b, xtol=1e-10, rtol=1e-12)))
    return out[0], out[1]


def plrt(X: np.ndarray, s: np.ndarray, n: np.ndarray | None, cols: list[int], fit: dict | None = None) -> dict:
    """Penalized likelihood-ratio test of H0: beta_j = 0 for all j in ``cols`` (df = len(cols))."""
    fit = fit or firth_fit(X, s, n)
    null = firth_fit(X, s, n, fixed={j: 0.0 for j in cols})
    lr = max(0.0, 2 * (fit["pll"] - null["pll"]))
    return {"lr": float(lr), "df": len(cols), "p": float(st.chi2.sf(lr, len(cols)))}


def firth_table(X: pd.DataFrame, y: np.ndarray, test: list[str], joint: dict[str, list[str]] | None = None
                ) -> pd.DataFrame:
    """Fit y ~ X (X contains the intercept) and return, for each term in ``test``: beta, Wald SE, odds ratio,
    profile-penalized-likelihood 95% interval and the 1-df penalized likelihood-ratio p-value.  ``joint`` maps a
    label to a list of terms tested together; such rows carry lr, df and p only."""
    cols = list(X.columns)
    Xm, y = X.to_numpy(float), np.asarray(y, float)
    fit = firth_fit(Xm, y)
    rows = []
    for t in test:
        j = cols.index(t)
        lo, hi = profile_ci(Xm, y, None, j, fit)
        r = plrt(Xm, y, None, [j], fit)
        rows.append({"term": t, "beta": float(fit["beta"][j]), "se_wald": float(np.sqrt(fit["cov"][j, j])),
                     "odds_ratio": float(np.exp(fit["beta"][j])), "ci95_low": float(np.exp(lo)),
                     "ci95_high": float(np.exp(hi)), "lr": r["lr"], "df": 1, "p_plrt": r["p"]})
    for label, terms in (joint or {}).items():
        r = plrt(Xm, y, None, [cols.index(t) for t in terms], fit)
        rows.append({"term": label, "beta": np.nan, "se_wald": np.nan, "odds_ratio": np.nan, "ci95_low": np.nan,
                     "ci95_high": np.nan, "lr": r["lr"], "df": r["df"], "p_plrt": r["p"]})
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------------------------------------------
# 2 x 2 table: closed form and exact power
# ----------------------------------------------------------------------------------------------------------------
def firth_2x2_plrt(k1, n1, k0, n0):
    """Firth likelihood-ratio p-value for the group effect in a 2 x 2 table (vectorized over k1, k0).

    Group 1: k1 events of n1; group 0: k0 of n0.  For the saturated model the penalized estimates are
    pi_g = (k_g + 0.5) / (n_g + 1); under H0 (penalty still from the two-parameter design) the common estimate is
    pi = (k1 + k0 + 1) / (n1 + n0 + 2).  The term 0.5 * log(n1 * n0) of the penalty cancels in the ratio.
    """
    k1, k0 = np.asarray(k1, float), np.asarray(k0, float)
    p1, p0 = (k1 + 0.5) / (n1 + 1), (k0 + 0.5) / (n0 + 1)
    full = ((k1 + 0.5) * np.log(p1) + (n1 - k1 + 0.5) * np.log(1 - p1)
            + (k0 + 0.5) * np.log(p0) + (n0 - k0 + 0.5) * np.log(1 - p0))
    pc = (k1 + k0 + 1) / (n1 + n0 + 2)
    null = (k1 + k0 + 1) * np.log(pc) + (n1 + n0 - k1 - k0 + 1) * np.log(1 - pc)
    lr = np.maximum(0.0, 2 * (full - null))
    return st.chi2.sf(lr, 1)


def exact_power_2x2(n1: int, n0: int, p0: float, odds_ratio, alpha: float = 0.05) -> np.ndarray:
    """Exact power of the two-sided Firth likelihood-ratio test of a 2 x 2 table: complete enumeration of
    k1 ~ Binomial(n1, p1), k0 ~ Binomial(n0, p0) with p1 = OR p0 / (1 - p0 + OR p0)."""
    orr = np.atleast_1d(np.asarray(odds_ratio, float))
    k1, k0 = np.arange(n1 + 1), np.arange(n0 + 1)
    reject = firth_2x2_plrt(k1[:, None], n1, k0[None, :], n0) < alpha          # (n1+1) x (n0+1)
    f0 = st.binom.pmf(k0, n0, p0)
    r0 = reject.astype(float) @ f0                                               # P(reject | k1)
    p1 = orr * p0 / (1 - p0 + orr * p0)
    f1 = st.binom.pmf(k1[None, :], n1, p1[:, None])
    return f1 @ r0


def minimal_detectable_or(n1: int, n0: int, p0: float, grid: np.ndarray, target: float = 0.80,
                          alpha: float = 0.05) -> float:
    """Smallest odds ratio on ``grid`` whose exact power is >= ``target`` (NaN if none)."""
    pw = exact_power_2x2(n1, n0, p0, grid, alpha)
    ok = np.flatnonzero(pw >= target)
    return float(grid[ok[0]]) if len(ok) else float("nan")
