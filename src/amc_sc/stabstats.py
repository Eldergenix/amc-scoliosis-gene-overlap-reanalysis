"""M21 statistics: stratified two-class contrast of a continuous score (fixed-effects OLS with HC3 interval,
stratified permutation test, van Elteren test) and benchmark agreement metrics."""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats as st


def informative_strata(strata, x, min_per_class: int = 2) -> list:
    """Strata with at least ``min_per_class`` units of each class (x = 1 / 0), sorted."""
    s = pd.DataFrame({"s": np.asarray(strata), "x": np.asarray(x).astype(int)})
    c = s.groupby("s")["x"].agg(n1="sum", n="size")
    return sorted(c.index[(c["n1"] >= min_per_class) & (c["n"] - c["n1"] >= min_per_class)])


def fe_ols(y, x, strata) -> dict:
    """OLS of y on stratum indicators and x (0/1). Returns beta of x, HC3 standard error, t interval, two-sided p."""
    y, x = np.asarray(y, float), np.asarray(x, float)
    lev = sorted(set(strata))
    X = np.column_stack([(np.asarray(strata) == s).astype(float) for s in lev] + [x])
    n, p = X.shape
    XtXi = np.linalg.inv(X.T @ X)
    coef = XtXi @ X.T @ y
    res = y - X @ coef
    h = np.einsum("ij,jk,ik->i", X, XtXi, X)
    if np.any(1 - h < 1e-12):
        raise ValueError("leverage 1: a class is represented by a single unit in a stratum")
    meat = (X * (res / (1 - h))[:, None] ** 2).T @ X
    cov = XtXi @ meat @ XtXi
    se = float(np.sqrt(cov[-1, -1]))
    df = n - p
    tq = float(st.t.ppf(0.975, df))
    beta = float(coef[-1])
    return {"beta": beta, "se_hc3": se, "ci_lo": beta - tq * se, "ci_hi": beta + tq * se, "df": int(df),
            "p_two_sided_t": float(2 * st.t.sf(abs(beta / se), df)) if se > 0 else np.nan, "n": int(n)}


def fe_ols_cov(y, x, strata, covariates) -> dict:
    """As ``fe_ols`` with additional numeric covariates (columns of ``covariates``); beta of x is reported."""
    y, x = np.asarray(y, float), np.asarray(x, float)
    C = np.asarray(covariates, float).reshape(len(y), -1)
    lev = sorted(set(strata))
    X = np.column_stack([(np.asarray(strata) == s).astype(float) for s in lev] + [C, x])
    n, p = X.shape
    XtXi = np.linalg.inv(X.T @ X)
    coef = XtXi @ X.T @ y
    res = y - X @ coef
    h = np.einsum("ij,jk,ik->i", X, XtXi, X)
    meat = (X * (res / (1 - h))[:, None] ** 2).T @ X
    cov = XtXi @ meat @ XtXi
    se, df, beta = float(np.sqrt(cov[-1, -1])), n - p, float(coef[-1])
    tq = float(st.t.ppf(0.975, df))
    return {"beta": beta, "se_hc3": se, "ci_lo": beta - tq * se, "ci_hi": beta + tq * se, "df": int(df),
            "p_two_sided_t": float(2 * st.t.sf(abs(beta / se), df)), "n": int(n)}


def fe_beta(y, x, strata) -> float:
    """Closed form of the fixed-effects slope: weighted mean of within-stratum mean differences,
    weights n1 * n0 / n."""
    y, x, s = np.asarray(y, float), np.asarray(x).astype(int), np.asarray(strata)
    num = den = 0.0
    for lev in sorted(set(s)):
        m = s == lev
        n1, n0 = int(x[m].sum()), int((1 - x[m]).sum())
        w = n1 * n0 / (n1 + n0)
        num += w * (y[m][x[m] == 1].mean() - y[m][x[m] == 0].mean())
        den += w
    return num / den


def strat_perm(y, x, strata, B: int, rng, chunk: int = 10000) -> np.ndarray:
    """Null distribution of ``fe_beta`` under permutation of x within strata (class sizes per stratum fixed)."""
    y, x, s = np.asarray(y, float), np.asarray(x).astype(int), np.asarray(strata)
    parts, den = [], 0.0
    for lev in sorted(set(s)):
        m = s == lev
        ys, n1 = y[m], int(x[m].sum())
        den += n1 * (len(ys) - n1) / len(ys)
        parts.append((ys, n1))
    out = np.empty(B)
    for start in range(0, B, chunk):
        b = min(chunk, B - start)
        num = np.zeros(b)
        for ys, n1 in parts:
            idx = np.argsort(rng.random((b, len(ys))), axis=1)[:, :n1]
            num += ys[idx].sum(axis=1) - n1 * ys.mean()
        out[start:start + b] = num / den
    return out


def perm_p_upper(obs: float, null: np.ndarray) -> float:
    return float((1 + np.sum(null >= obs - 1e-12)) / (len(null) + 1))


def perm_p_two_sided(obs: float, null: np.ndarray) -> float:
    return float((1 + np.sum(np.abs(null) >= abs(obs) - 1e-12)) / (len(null) + 1))


def van_elteren(y, x, strata) -> dict:
    """Van Elteren stratified Wilcoxon test (weights 1 / (n_s + 1), midranks, tie-corrected variance).
    z > 0 when class 1 has the larger values; one-sided p for that direction."""
    y, x, s = np.asarray(y, float), np.asarray(x).astype(int), np.asarray(strata)
    num = var = 0.0
    for lev in sorted(set(s)):
        m = s == lev
        ys, xs = y[m], x[m]
        n, n1 = len(ys), int(xs.sum())
        n0 = n - n1
        r = st.rankdata(ys)
        _, t = np.unique(ys, return_counts=True)
        v = n1 * n0 / 12.0 * ((n + 1) - np.sum(t ** 3 - t) / (n * (n - 1)))
        w = 1.0 / (n + 1)
        num += w * (r[xs == 1].sum() - n1 * (n + 1) / 2.0)
        var += w * w * v
    z = num / np.sqrt(var) if var > 0 else np.nan
    return {"z": float(z), "p_one_sided": float(st.norm.sf(z)) if var > 0 else np.nan}


def fisher_ci(r: float, n: int) -> tuple[float, float]:
    if n <= 3 or not np.isfinite(r) or abs(r) >= 1:
        return (np.nan, np.nan)
    z, se = np.arctanh(r), 1.0 / np.sqrt(n - 3)
    return float(np.tanh(z - 1.959964 * se)), float(np.tanh(z + 1.959964 * se))


def benchmark_metrics(pred, meas, groups, rng, n_boot: int = 2000, kcal: bool = True) -> dict:
    """Agreement of predicted and measured ddG (both positive = destabilising). Bootstrap resamples groups
    (proteins) with replacement."""
    d = pd.DataFrame({"p": np.asarray(pred, float), "m": np.asarray(meas, float), "g": np.asarray(groups)}).dropna()
    n = len(d)
    r, rho = float(st.pearsonr(d["p"], d["m"]).statistic), float(st.spearmanr(d["p"], d["m"]).statistic)
    lo, hi = fisher_ci(r, n)
    slo, shi = fisher_ci(rho, n)
    by = [g for _, g in d.groupby("g", sort=True)]
    br, bs = [], []
    for _ in range(n_boot):
        b = pd.concat([by[i] for i in rng.integers(0, len(by), len(by))])
        if b["p"].nunique() > 1 and b["m"].nunique() > 1:
            br.append(st.pearsonr(b["p"], b["m"]).statistic)
            bs.append(st.spearmanr(b["p"], b["m"]).statistic)
    nz = d[d["m"] != 0]
    return {"n": int(n), "n_proteins": int(len(by)), "pearson_r": r, "pearson_ci_fisher_lo": lo,
            "pearson_ci_fisher_hi": hi, "pearson_ci_boot_lo": float(np.percentile(br, 2.5)),
            "pearson_ci_boot_hi": float(np.percentile(br, 97.5)), "spearman_rho": rho,
            "spearman_ci_fisher_lo": slo, "spearman_ci_fisher_hi": shi,
            "spearman_ci_boot_lo": float(np.percentile(bs, 2.5)), "spearman_ci_boot_hi": float(np.percentile(bs, 97.5)),
            "rmse_kcal_per_mol": float(np.sqrt(((d["p"] - d["m"]) ** 2).mean())) if kcal else np.nan,
            "sign_agreement": float((np.sign(nz["p"]) == np.sign(nz["m"])).mean()), "n_sign": int(len(nz)),
            "share_measured_destabilising": float((nz["m"] > 0).mean())}
