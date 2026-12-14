"""Statistics for the matched gene-set burden test (M26).

All functions are deterministic.  Group vector ``g`` is 1 for list genes and 0 for comparison genes; ``cell`` is the
matching stratum.  Larger ``x`` means stronger burden signal.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats as st

P_MIN, P_MAX = 1e-300, 1.0 - 1e-16


def signed_z(p_burden, beta) -> np.ndarray:
    """Signed burden z: sign(beta) * Phi^-1(1 - p/2); positive = carriers have more disease.  NaN if p or beta is NaN."""
    p = np.asarray(p_burden, float)
    b = np.asarray(beta, float)
    z = np.sign(b) * st.norm.isf(np.clip(p, P_MIN, P_MAX) / 2.0)
    z[np.isnan(p) | np.isnan(b)] = np.nan
    return z


def one_sided_p_from_z(z) -> np.ndarray:
    """One-sided p (risk-increasing direction) of a signed z."""
    return st.norm.sf(np.asarray(z, float))


def quantile_bins(values: np.ndarray, tie: np.ndarray, n_bins: int) -> np.ndarray:
    """Equal-count bins 0..n_bins-1 by rank of ``values``; ties broken by ``tie`` (unique key), so bins are balanced."""
    order = np.lexsort((tie, values))
    rank = np.empty(len(values), dtype=np.int64)
    rank[order] = np.arange(len(values))
    return (rank * n_bins // max(len(values), 1)).astype(np.int64)


def nested_cells(df: pd.DataFrame, cols: list[str], bins: list[int], id_col: str) -> np.ndarray:
    """Nested quantile cells: bins of cols[0], then bins of cols[1] within each, and so on.  Returns integer labels."""
    if len(cols) != len(bins):
        raise ValueError("cols and bins differ in length")
    if df[cols].isna().any().any():
        raise ValueError("matching covariates contain missing values")
    tie = df[id_col].to_numpy()
    cell = np.zeros(len(df), dtype=np.int64)
    for col, nb in zip(cols, bins):
        v = df[col].to_numpy(float)
        new = np.zeros(len(df), dtype=np.int64)
        for c in np.unique(cell):
            idx = np.flatnonzero(cell == c)
            new[idx] = quantile_bins(v[idx], tie[idx], nb)
        cell = cell * nb + new
    return cell


def _usable(g: np.ndarray, cell: np.ndarray):
    """Cells that contain at least one list gene and one comparison gene."""
    keep, dropped = [], 0
    for c in np.unique(cell):
        idx = np.flatnonzero(cell == c)
        n1 = int(g[idx].sum())
        if n1 == 0 or n1 == len(idx):
            dropped += 1
        else:
            keep.append(idx)
    return keep, dropped


def van_elteren(x, g, cell) -> dict:
    """Van Elteren stratified Wilcoxon test (one-sided: list genes larger) and stratified probability of superiority.

    T = sum_s W_s/(N_s + 1); theta = sum_s w_s theta_s / sum_s w_s with theta_s = U_s/(n_s m_s), w_s = n_s m_s/(N_s + 1).
    """
    x = np.asarray(x, float)
    g = np.asarray(g).astype(int)
    cell = np.asarray(cell)
    if np.isnan(x).any():
        raise ValueError("statistic contains missing values")
    keep, dropped = _usable(g, cell)
    T = E = V = W = D = 0.0
    n1 = n0 = 0
    for idx in keep:
        xs, gs = x[idx], g[idx]
        N = len(idx)
        n = int(gs.sum())
        m = N - n
        r = st.rankdata(xs)
        _, counts = np.unique(xs, return_counts=True)
        tie = 1.0 - float((counts ** 3 - counts).sum()) / (N ** 3 - N) if N > 1 else 1.0
        T += r[gs == 1].sum() / (N + 1)
        E += n / 2.0
        V += n * m / (12.0 * (N + 1)) * tie
        w = n * m / (N + 1.0)
        W += w
        D += w * 0.5
        n1 += n
        n0 += m
    if not keep or V <= 0:
        return {"n_list": n1, "n_comparison": n0, "cells_used": len(keep), "cells_dropped": dropped, "T": np.nan,
                "E_T": np.nan, "var_T": np.nan, "z": np.nan, "p_one_sided": np.nan, "theta": np.nan,
                "sum_weights": W}
    z = (T - E) / np.sqrt(V)
    return {"n_list": n1, "n_comparison": n0, "cells_used": len(keep), "cells_dropped": dropped, "T": float(T),
            "E_T": float(E), "var_T": float(V), "z": float(z), "p_one_sided": float(st.norm.sf(z)),
            "theta": float(0.5 + (T - E) / W), "sum_weights": float(W)}


def bootstrap_theta_ci(x, g, cell, n_boot: int = 2000, seed: int = 42, level: float = 0.95) -> tuple[float, float]:
    """Percentile interval of theta; genes resampled with replacement within cell and group (multinomial counts)."""
    x = np.asarray(x, float)
    g = np.asarray(g).astype(int)
    keep, _ = _usable(g, np.asarray(cell))
    if not keep:
        return (np.nan, np.nan)
    rng = np.random.default_rng(seed)
    num = np.zeros(n_boot)
    den = 0.0
    for idx in keep:
        x1, x0 = x[idx][g[idx] == 1], x[idx][g[idx] == 0]
        n, m = len(x1), len(x0)
        h = (x1[:, None] > x0[None, :]) + 0.5 * (x1[:, None] == x0[None, :])
        c1 = rng.multinomial(n, np.full(n, 1.0 / n), size=n_boot)
        c0 = rng.multinomial(m, np.full(m, 1.0 / m), size=n_boot)
        u = np.einsum("bi,ij,bj->b", c1, h, c0, optimize=True)
        w = n * m / (n + m + 1.0)
        num += w * u / (n * m)
        den += w
    th = num / den
    a = (1.0 - level) / 2.0
    lo, hi = np.quantile(th, [a, 1.0 - a])
    return float(lo), float(hi)


def permutation_p(x, g, cell, n_perm: int = 10000, seed: int = 42) -> dict:
    """Within-cell label permutation of the van Elteren statistic; one-sided p = (1 + #(T* >= T))/(n_perm + 1)."""
    x = np.asarray(x, float)
    g = np.asarray(g).astype(int)
    keep, _ = _usable(g, np.asarray(cell))
    rng = np.random.default_rng(seed)
    t_obs = 0.0
    t_perm = np.zeros(n_perm)
    for idx in keep:
        N = len(idx)
        n = int(g[idx].sum())
        score = st.rankdata(x[idx]) / (N + 1)
        t_obs += score[g[idx] == 1].sum()
        pick = np.argpartition(rng.random((n_perm, N)), n - 1, axis=1)[:, :n]
        t_perm += score[pick].sum(axis=1)
    ge = int((t_perm >= t_obs - 1e-12).sum())
    return {"n_perm": n_perm, "n_perm_ge": ge, "p_perm_one_sided": (1 + ge) / (n_perm + 1), "T_obs": float(t_obs)}


def detectable_theta(res: dict, alpha: float = 0.05, power: float = 0.80) -> float:
    """Smallest theta detected with the given power by the one-sided test (normal approximation, null variance)."""
    return float(0.5 + (st.norm.isf(alpha) + st.norm.ppf(power)) * np.sqrt(res["var_T"]) / res["sum_weights"])


def mantel_haenszel(a, g, cell) -> dict:
    """Common odds ratio of a binary flag ``a`` (list vs comparison genes) over the cells: Mantel-Haenszel estimate,
    Robins-Breslow-Greenland interval, Cochran-Mantel-Haenszel test without continuity correction (one-sided: OR > 1)."""
    a = np.asarray(a).astype(int)
    g = np.asarray(g).astype(int)
    keep, dropped = _usable(g, np.asarray(cell))
    R = S = P_R = PS_QR = Q_S = 0.0
    obs = exp = var = 0.0
    k1 = k0 = n1 = n0 = 0
    for idx in keep:
        aa, gg = a[idx], g[idx]
        N = len(idx)
        A = int(((aa == 1) & (gg == 1)).sum()); B = int(((aa == 0) & (gg == 1)).sum())
        C = int(((aa == 1) & (gg == 0)).sum()); D = int(((aa == 0) & (gg == 0)).sum())
        r, s = A * D / N, B * C / N
        p, q = (A + D) / N, (B + C) / N
        R += r; S += s; P_R += p * r; PS_QR += p * s + q * r; Q_S += q * s
        obs += A; exp += (A + B) * (A + C) / N
        if N > 1:
            var += (A + B) * (C + D) * (A + C) * (B + D) / (N * N * (N - 1.0))
        k1 += A; k0 += C; n1 += A + B; n0 += C + D
    out = {"n_list": n1, "n_comparison": n0, "k_list": k1, "k_comparison": k0, "cells_used": len(keep),
           "cells_dropped": dropped, "or_mh": np.nan, "ci_low": np.nan, "ci_high": np.nan, "z": np.nan,
           "p_one_sided": np.nan}
    if R > 0 and S > 0:
        lor = np.log(R / S)
        se = np.sqrt(P_R / (2 * R * R) + PS_QR / (2 * R * S) + Q_S / (2 * S * S))
        out.update(or_mh=float(R / S), ci_low=float(np.exp(lor - 1.959963984540054 * se)),
                   ci_high=float(np.exp(lor + 1.959963984540054 * se)))
    if var > 0:
        z = (obs - exp) / np.sqrt(var)
        out.update(z=float(z), p_one_sided=float(st.norm.sf(z)))
    return out


def ols_hc3(y, X: np.ndarray, j: int) -> dict:
    """OLS coefficient j with HC3 standard error (normal reference); one-sided p for coefficient > 0."""
    y = np.asarray(y, float)
    X = np.asarray(X, float)
    xtx_inv = np.linalg.inv(X.T @ X)
    beta = xtx_inv @ X.T @ y
    resid = y - X @ beta
    lev = np.einsum("ij,jk,ik->i", X, xtx_inv, X)
    u = resid / (1.0 - lev)
    cov = xtx_inv @ (X.T * (u ** 2)) @ X @ xtx_inv
    se = float(np.sqrt(cov[j, j]))
    z = beta[j] / se
    return {"beta": float(beta[j]), "se_hc3": se, "ci_low": float(beta[j] - 1.959963984540054 * se),
            "ci_high": float(beta[j] + 1.959963984540054 * se), "z": float(z), "p_one_sided": float(st.norm.sf(z)),
            "p_two_sided": float(2 * st.norm.sf(abs(z))), "n": int(len(y))}


def weighted_smd(v, g, cell) -> dict:
    """Standardised mean difference of a covariate, list vs comparison genes: raw, and after stratification
    (comparison genes re-weighted within each cell to the list genes' cell distribution)."""
    v = np.asarray(v, float)
    g = np.asarray(g).astype(int)
    keep, _ = _usable(g, np.asarray(cell))
    sd = np.sqrt((v[g == 1].var(ddof=1) + v[g == 0].var(ddof=1)) / 2.0)
    raw = (v[g == 1].mean() - v[g == 0].mean()) / sd
    n1 = sum(int(g[idx].sum()) for idx in keep)
    m1 = sum(v[idx][g[idx] == 1].sum() for idx in keep) / n1
    m0 = sum(g[idx].sum() * v[idx][g[idx] == 0].mean() for idx in keep) / n1
    return {"smd_raw": float(raw), "smd_matched": float((m1 - m0) / sd)}
