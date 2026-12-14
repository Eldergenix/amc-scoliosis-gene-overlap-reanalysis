"""M0 statistics: overlap enrichment, bias-controlled contrast, capture-recapture."""
from __future__ import annotations

import itertools

import numpy as np
import pandas as pd
from scipy import stats as st
from scipy.special import expit


# ----------------------------------------------------------------------------- overlap
def hypergeom_overlap(N: int, K: int, n: int, k: int) -> dict:
    """P(X >= k) for X ~ Hypergeom(N, K, n); fold enrichment; odds ratio with exact CI."""
    if not (0 <= k <= min(n, K) and max(n, K) <= N):
        raise ValueError("inconsistent hypergeometric arguments")
    log_p = st.hypergeom.logsf(k - 1, N, K, n)
    table = np.array([[k, n - k], [K - k, N - K - n + k]])
    orr = st.contingency.odds_ratio(table, kind="conditional")
    ci = orr.confidence_interval(0.95)
    return {"N": N, "K": K, "n": n, "k": k,
            "expected": n * K / N, "fold_enrichment": k * N / (n * K),
            "log10_p": float(log_p / np.log(10)), "p": float(np.exp(log_p)),
            "odds_ratio_cmle": float(orr.statistic),
            "odds_ratio_ci95": [float(ci.low), float(ci.high)]}


# ------------------------------------------------------------------- capture-recapture
def chapman(n1: int, n2: int, m: int) -> dict:
    """Chapman-corrected Lincoln-Petersen estimate with variance and 95% CIs.

    The log-normal interval is placed on the number of unseen items f0 (Burnham et al.),
    so its lower bound can never fall below the number actually observed.
    """
    if m > min(n1, n2) or min(n1, n2, m) < 0:
        raise ValueError("overlap exceeds list size")
    N = (n1 + 1) * (n2 + 1) / (m + 1) - 1
    var = (n1 + 1) * (n2 + 1) * (n1 - m) * (n2 - m) / ((m + 1) ** 2 * (m + 2))
    se = float(np.sqrt(var))
    observed = n1 + n2 - m
    f0 = N - observed
    if f0 > 0 and var > 0:
        c = np.exp(1.96 * np.sqrt(np.log(1 + var / f0 ** 2)))
        ci_log = [observed + f0 / c, observed + f0 * c]
    else:
        ci_log = [float(observed), float(observed)]
    return {"n1": n1, "n2": n2, "m": m, "observed_union": observed, "N_hat": float(N),
            "var": float(var), "se": se, "ci95_normal": [N - 1.96 * se, N + 1.96 * se],
            "ci95_lognormal_f0": [float(ci_log[0]), float(ci_log[1])],
            "unseen_hat": float(f0), "fraction_observed": float(observed / N)}


def loglinear_three_source(counts: dict[str, int]) -> pd.DataFrame:
    """Poisson log-linear capture-recapture for three lists.

    ``counts`` maps capture histories '100','010','001','110','101','011','111' to
    observed counts. All hierarchical models without the three-way term are fitted;
    the unobserved cell '000' is predicted as exp(intercept). Returns one row per model
    with AIC/BIC, sorted by AIC.
    """
    import statsmodels.api as sm
    hist = ["100", "010", "001", "110", "101", "011", "111"]
    y = np.array([counts[h] for h in hist], float)
    main = np.array([[int(c) for c in h] for h in hist], float)
    pairs = {"12": main[:, 0] * main[:, 1], "13": main[:, 0] * main[:, 2],
             "23": main[:, 1] * main[:, 2]}
    rows = []
    for r in range(4):
        for combo in itertools.combinations(pairs, r):
            X = np.column_stack([np.ones(7), main] + [pairs[c] for c in combo])
            fit = sm.GLM(y, X, family=sm.families.Poisson()).fit()
            f0 = float(np.exp(fit.params[0]))
            se_log = float(fit.bse[0])
            rows.append({"interactions": "+".join(combo) or "independence",
                         "n_params": X.shape[1], "deviance": float(fit.deviance),
                         "aic": float(fit.aic), "bic": float(fit.bic_llf),
                         "unseen_hat": f0, "N_hat": float(y.sum() + f0),
                         "N_ci95": [float(y.sum() + f0 * np.exp(-1.96 * se_log)),
                                    float(y.sum() + f0 * np.exp(1.96 * se_log))]})
    return pd.DataFrame(rows).sort_values("aic").reset_index(drop=True)


# --------------------------------------------------------- Firth-penalized logistic fit
def _firth_fit(X: np.ndarray, y: np.ndarray, fixed_zero: tuple[int, ...] = (),
               max_iter: int = 200, tol: float = 1e-10):
    """Maximize the Jeffreys-penalized likelihood (Firth 1993) by Newton iterations.

    Coefficients listed in ``fixed_zero`` are held at 0 while the penalty
    0.5*log|X'WX| is still computed from the FULL design. This is the constrained fit
    needed for a penalized likelihood-ratio test (Heinze & Schemper 2002); dropping the
    column instead would change the penalty and give a wrong test statistic.
    """
    n, p = X.shape
    free = np.array([j for j in range(p) if j not in fixed_zero])
    beta = np.zeros(p)
    for it in range(max_iter):
        pi = expit(X @ beta)
        w = pi * (1 - pi)
        info = (X.T * w) @ X
        inv = np.linalg.inv(info)
        h = np.einsum("ij,jk,ik->i", X, inv, X) * w          # hat-matrix diagonal (full design)
        score = X.T @ (y - pi + h * (0.5 - pi))
        step = np.zeros(p)
        step[free] = np.linalg.solve(info[np.ix_(free, free)], score[free])
        mx = np.abs(step).max()
        if mx > 5:                                           # guard against overshooting
            step *= 5 / mx
        beta = beta + step
        if np.abs(step).max() < tol:
            break
    else:
        raise RuntimeError("Firth logistic regression did not converge")
    pi = expit(X @ beta)
    w = pi * (1 - pi)
    info = (X.T * w) @ X
    _, logdet = np.linalg.slogdet(info)
    eps = 1e-300
    pll = float(np.sum(y * np.log(pi + eps) + (1 - y) * np.log(1 - pi + eps)) + 0.5 * logdet)
    return beta, np.linalg.inv(info), pll, it + 1


def firth_logistic(X: pd.DataFrame, y: np.ndarray, test: list[str] | None = None) -> pd.DataFrame:
    """Firth logistic regression with penalized-likelihood-ratio tests.

    ``X`` must already contain an intercept column. Returns coefficient, Wald SE and
    95% Wald CI for every column, and the penalized LRT p-value (``p_plrt``) for each
    column in ``test`` (default: every non-constant column).
    """
    cols = list(X.columns)
    Xm = X.to_numpy(float)
    y = np.asarray(y, float)
    beta, cov, pll, n_iter = _firth_fit(Xm, y)
    se = np.sqrt(np.diag(cov))
    out = pd.DataFrame({"term": cols, "beta": beta, "se": se,
                        "ci_low": beta - 1.96 * se, "ci_high": beta + 1.96 * se,
                        "p_plrt": np.nan, "n_iter": n_iter})
    test = test if test is not None else [c for c in cols if X[c].nunique() > 1]
    for c in test:
        j = cols.index(c)
        _, _, pll0, _ = _firth_fit(Xm, y, fixed_zero=(j,))
        lr = max(0.0, 2 * (pll - pll0))
        out.loc[j, "p_plrt"] = float(st.chi2.sf(lr, 1))
    return out


def bh_fdr(p: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg q-values (NaNs preserved)."""
    p = np.asarray(p, float)
    q = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    pv = p[ok]
    order = np.argsort(pv)
    ranked = pv[order] * len(pv) / (np.arange(len(pv)) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    res = np.empty_like(pv)
    res[order] = np.minimum(ranked, 1.0)
    q[ok] = res
    return q
