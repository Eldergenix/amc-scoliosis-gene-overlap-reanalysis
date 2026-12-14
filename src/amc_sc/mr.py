"""Two-sample Mendelian randomisation with summary statistics (M27).

Inputs are per-instrument effects on the exposure (bx, sx) and on the outcome (by, sy), already harmonised to the
same effect allele.  Estimators: Wald ratio, inverse-variance weighted (fixed effect and multiplicative random
effects), MR-Egger, weighted median, weighted mode, multivariable IVW; diagnostics: Cochran Q, I^2, F statistics,
I^2_GX, leave-one-out, Steiger directionality, analytic power.  Everything is deterministic (seeded bootstrap).
Also: allele harmonisation and the derivation of a standard error from an odds ratio and its p-value.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats

SEED = 42
COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}


# ------------------------------------------------------------------------------------------------ estimators
def _arr(*xs):
    return [np.asarray(x, dtype=float) for x in xs]


def wald_ratio(bx, by, sx, sy):
    """Per-instrument ratio estimate with first-order and second-order (delta method) standard errors."""
    bx, by, sx, sy = _arr(bx, by, sx, sy)
    b = by / bx
    se1 = sy / np.abs(bx)
    se2 = np.sqrt(sy ** 2 / bx ** 2 + by ** 2 * sx ** 2 / bx ** 4)
    return b, se1, se2


def ivw(bx, by, sy) -> dict:
    """Weighted regression of by on bx through the origin, weights 1/sy^2.

    ``se`` is the multiplicative random-effects standard error: the fixed-effect value times max(1, phi^0.5) with
    phi = Q / (n - 1).  ``se_fixed`` is the fixed-effect value 1 / sqrt(sum(bx^2 / sy^2)).
    """
    bx, by, sy = _arr(bx, by, sy)
    n = len(bx)
    w = 1.0 / sy ** 2
    sxx = float(np.sum(w * bx * bx))
    b = float(np.sum(w * bx * by) / sxx)
    se_fixed = float(1.0 / np.sqrt(sxx))
    q = float(np.sum(w * (by - b * bx) ** 2))
    df = n - 1
    phi = q / df if df > 0 else np.nan
    se = se_fixed * (np.sqrt(max(1.0, phi)) if df > 0 else 1.0)
    return {"method": "IVW (multiplicative random effects)", "n": n, "b": b, "se": float(se),
            "p": float(2 * stats.norm.sf(abs(b / se))), "se_fixed": se_fixed,
            "p_fixed": float(2 * stats.norm.sf(abs(b / se_fixed))), "Q": q, "Q_df": df,
            "Q_p": float(stats.chi2.sf(q, df)) if df > 0 else np.nan,
            "I2": float(max(0.0, (q - df) / q)) if df > 0 and q > 0 else 0.0, "phi": float(phi)}


def egger(bx, by, sx, sy) -> dict:
    """MR-Egger: instruments oriented to bx > 0; weighted regression of by on (1, bx), weights 1/sy^2.

    Standard errors are the weighted-least-squares values times max(1, sigma); t reference with n - 2 d.f.
    """
    bx, by, sx, sy = _arr(bx, by, sx, sy)
    n = len(bx)
    sgn = np.where(bx < 0, -1.0, 1.0)
    bxo, byo = bx * sgn, by * sgn
    w = 1.0 / sy ** 2
    X = np.column_stack([np.ones(n), bxo])
    xtwx = X.T @ (w[:, None] * X)
    inv = np.linalg.inv(xtwx)
    coef = inv @ (X.T @ (w * byo))
    res = byo - X @ coef
    q = float(np.sum(w * res ** 2))
    df = n - 2
    sigma = np.sqrt(q / df) if df > 0 else np.nan
    se = np.sqrt(np.diag(inv)) * (max(1.0, sigma) if df > 0 else 1.0)
    p = 2 * stats.t.sf(np.abs(coef / se), df) if df > 0 else np.array([np.nan, np.nan])
    wx = 1.0 / sx ** 2
    mu = np.sum(wx * bxo) / np.sum(wx)
    qgx = float(np.sum(wx * (bxo - mu) ** 2))
    return {"method": "MR-Egger", "n": n, "b": float(coef[1]), "se": float(se[1]), "p": float(p[1]),
            "intercept": float(coef[0]), "intercept_se": float(se[0]), "intercept_p": float(p[0]),
            "Q": q, "Q_df": df, "Q_p": float(stats.chi2.sf(q, df)) if df > 0 else np.nan,
            "I2_GX": float(max(0.0, (qgx - (n - 1)) / qgx)) if qgx > 0 else 0.0}


def weighted_median_point(b_iv, weights) -> float:
    """Weighted median of ratio estimates (linear interpolation of the weighted empirical distribution)."""
    b_iv, weights = _arr(b_iv, weights)
    o = np.argsort(b_iv, kind="mergesort")
    b, w = b_iv[o], weights[o]
    s = (np.cumsum(w) - 0.5 * w) / np.sum(w)
    below = np.flatnonzero(s < 0.5)
    if len(below) == 0:
        return float(b[0])
    k = below[-1]
    if k == len(b) - 1:
        return float(b[-1])
    return float(b[k] + (b[k + 1] - b[k]) * (0.5 - s[k]) / (s[k + 1] - s[k]))


def weighted_median(bx, by, sx, sy, n_boot: int = 1000, seed: int = SEED) -> dict:
    """Weighted median with first-order weights (bx / sy)^2; SE = SD of ``n_boot`` parametric bootstrap draws."""
    bx, by, sx, sy = _arr(bx, by, sx, sy)
    w = (bx / sy) ** 2
    b = weighted_median_point(by / bx, w)
    rng = np.random.default_rng(seed)
    draws = np.empty(n_boot)
    for i in range(n_boot):
        draws[i] = weighted_median_point(rng.normal(by, sy) / rng.normal(bx, sx), w)
    se = float(np.std(draws, ddof=1))
    return {"method": "Weighted median", "n": len(bx), "b": b, "se": se, "p": float(2 * stats.norm.sf(abs(b / se)))}


def _mad(x) -> float:
    x = np.asarray(x, dtype=float)
    return float(1.4826 * np.median(np.abs(x - np.median(x))))


def weighted_mode_point(b_iv, se_iv, phi: float = 1.0, grid: int = 512) -> float:
    """Mode of the inverse-variance weighted Gaussian kernel density of the ratio estimates.

    Bandwidth h = phi * 0.9 * min(SD, MAD) * n^(-1/5); the density is evaluated exactly on ``grid`` equally spaced
    points from min - 3h to max + 3h and the first maximum is returned.
    """
    b_iv, se_iv = _arr(b_iv, se_iv)
    n = len(b_iv)
    s = 0.9 * min(np.std(b_iv, ddof=1), _mad(b_iv)) / n ** 0.2
    h = max(1e-8, s * phi)
    w = se_iv ** -2 / np.sum(se_iv ** -2)
    x = np.linspace(b_iv.min() - 3 * h, b_iv.max() + 3 * h, grid)
    dens = (w[None, :] * np.exp(-0.5 * ((x[:, None] - b_iv[None, :]) / h) ** 2)).sum(axis=1)
    return float(x[int(np.argmax(dens))])


def weighted_mode(bx, by, sx, sy, n_boot: int = 1000, seed: int = SEED, phi: float = 1.0) -> dict:
    """Weighted mode (second-order ratio SE as weights); SE = MAD of bootstrap draws; t reference, n - 1 d.f."""
    bx, by, sx, sy = _arr(bx, by, sx, sy)
    n = len(bx)
    r, _, se2 = wald_ratio(bx, by, sx, sy)
    b = weighted_mode_point(r, se2, phi)
    rng = np.random.default_rng(seed)
    draws = np.empty(n_boot)
    for i in range(n_boot):
        bxs, bys = rng.normal(bx, sx), rng.normal(by, sy)
        rr, _, ss = wald_ratio(bxs, bys, sx, sy)
        draws[i] = weighted_mode_point(rr, ss, phi)
    se = _mad(draws)
    return {"method": "Weighted mode", "n": n, "b": b, "se": se,
            "p": float(2 * stats.t.sf(abs(b / se), n - 1)) if se > 0 else np.nan}


def mvmr_ivw(BX, by, sy, names=None) -> pd.DataFrame:
    """Multivariable IVW: regression of by on the columns of BX through the origin, weights 1/sy^2."""
    BX = np.asarray(BX, dtype=float)
    by, sy = _arr(by, sy)
    n, k = BX.shape
    w = 1.0 / sy ** 2
    inv = np.linalg.inv(BX.T @ (w[:, None] * BX))
    coef = inv @ (BX.T @ (w * by))
    q = float(np.sum(w * (by - BX @ coef) ** 2))
    df = n - k
    sigma = np.sqrt(q / df)
    se = np.sqrt(np.diag(inv)) * max(1.0, sigma)
    return pd.DataFrame({"exposure": list(names) if names is not None else [f"x{i}" for i in range(k)],
                         "n": n, "b": coef, "se": se, "p": 2 * stats.norm.sf(np.abs(coef / se)),
                         "Q": q, "Q_df": df, "Q_p": stats.chi2.sf(q, df)})


def leave_one_out(bx, by, sy) -> pd.DataFrame:
    bx, by, sy = _arr(bx, by, sy)
    rows = []
    for i in range(len(bx)):
        m = np.arange(len(bx)) != i
        r = ivw(bx[m], by[m], sy[m])
        rows.append({"left_out": i, "b": r["b"], "se": r["se"], "p": r["p"]})
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------------------------ diagnostics
def f_statistics(bx, sx) -> dict:
    f = (np.asarray(bx, dtype=float) / np.asarray(sx, dtype=float)) ** 2
    return {"F_mean": float(f.mean()), "F_min": float(f.min()), "F_median": float(np.median(f))}


def r2_from_z(z, n) -> np.ndarray:
    """Variance explained by one variant from its z statistic and the sample size: z^2 / (z^2 + n - 2)."""
    z2 = np.asarray(z, dtype=float) ** 2
    return z2 / (z2 + np.asarray(n, dtype=float) - 2.0)


def steiger(bx, sx, n_x, by, sy, n_y) -> dict:
    """Steiger directionality: is more variance explained in the exposure than in the outcome?"""
    r2x, r2y = r2_from_z(np.asarray(bx) / np.asarray(sx), n_x), r2_from_z(np.asarray(by) / np.asarray(sy), n_y)
    rx, ry = np.sqrt(min(r2x.sum(), 0.999999)), np.sqrt(min(r2y.sum(), 0.999999))
    z = (np.arctanh(rx) - np.arctanh(ry)) / np.sqrt(1.0 / (n_x - 3) + 1.0 / (n_y - 3))
    return {"r2_exposure": float(r2x.sum()), "r2_outcome": float(r2y.sum()), "steiger_z": float(z),
            "steiger_p": float(2 * stats.norm.sf(abs(z))), "correct_direction": bool(rx > ry),
            "share_instruments_correct": float(np.mean(r2x > r2y)), "pass_mask": r2x > r2y}


def variance_explained(bx_sd, eaf) -> float:
    """Sum over instruments of 2 f (1 - f) b^2 for effects in SD units."""
    bx_sd, eaf = _arr(bx_sd, eaf)
    return float(np.sum(2 * eaf * (1 - eaf) * bx_sd ** 2))


def min_detectable_log_or(r2: float, n_cases: int, n_controls: int, alpha: float = 0.05,
                          power: float = 0.80) -> float:
    """Smallest |log odds ratio per SD| detectable by IVW with a binary outcome (normal approximation).

    Var(estimate) is approximately 1 / (N R^2 K (1 - K)), K = case fraction, so the detectable effect is
    (z_{1-alpha/2} + z_power) / sqrt(N R^2 K (1 - K)).
    """
    n = n_cases + n_controls
    k = n_cases / n
    return float((stats.norm.isf(alpha / 2) + stats.norm.ppf(power)) / np.sqrt(n * r2 * k * (1 - k)))


def power_for_log_or(b: float, r2: float, n_cases: int, n_controls: int, alpha: float = 0.05) -> float:
    n = n_cases + n_controls
    k = n_cases / n
    ncp = abs(b) * np.sqrt(n * r2 * k * (1 - k))
    za = stats.norm.isf(alpha / 2)
    return float(stats.norm.sf(za - ncp) + stats.norm.cdf(-za - ncp))


def se_from_or_p(odds_ratio, p):
    """(log OR, SE) from an odds ratio and its two-sided p-value: SE = |log OR| / |z|; NaN when undefined."""
    odds_ratio, p = _arr(odds_ratio, p)
    with np.errstate(divide="ignore", invalid="ignore"):
        b = np.log(odds_ratio)
        z = stats.norm.isf(p / 2.0)
        se = np.abs(b) / z
    se[~np.isfinite(se) | (se <= 0)] = np.nan
    return b, se


def run_all(bx, by, sx, sy, n_boot: int = 1000, seed: int = SEED) -> pd.DataFrame:
    """All single-exposure estimators as one table (columns method, n, b, se, p, extras)."""
    r_ivw = ivw(bx, by, sy)
    fixed = {"method": "IVW (fixed effect)", "n": r_ivw["n"], "b": r_ivw["b"], "se": r_ivw["se_fixed"],
             "p": r_ivw["p_fixed"]}
    rows = [r_ivw, fixed, egger(bx, by, sx, sy), weighted_median(bx, by, sx, sy, n_boot, seed),
            weighted_mode(bx, by, sx, sy, n_boot, seed)]
    t = pd.DataFrame(rows)
    keep = ["method", "n", "b", "se", "p", "Q", "Q_df", "Q_p", "I2", "intercept", "intercept_se", "intercept_p",
            "I2_GX"]
    t = t.reindex(columns=keep)
    t["ci_lo"], t["ci_hi"] = t.b - 1.959963984540054 * t.se, t.b + 1.959963984540054 * t.se
    return t


# ------------------------------------------------------------------------------------------------ harmonisation
def is_snp_pair(a1, a2) -> np.ndarray:
    a1, a2 = pd.Series(a1).astype(str).str.upper(), pd.Series(a2).astype(str).str.upper()
    return (a1.isin(list("ACGT")) & a2.isin(list("ACGT")) & (a1 != a2)).to_numpy()


def is_palindromic(a1, a2) -> np.ndarray:
    a1, a2 = pd.Series(a1).astype(str).str.upper(), pd.Series(a2).astype(str).str.upper()
    return (a1.map(COMPLEMENT) == a2).to_numpy()


def allele_relation(ea_x, oa_x, ea_y, oa_y) -> np.ndarray:
    """+1: same effect allele (directly or after strand flip); -1: swapped; 0: incompatible allele pair.

    Intended for non-palindromic pairs, for which the four cases are mutually exclusive.
    """
    f = lambda v: pd.Series(v).astype(str).str.upper().to_numpy()            # noqa: E731
    ex, ox, ey, oy = f(ea_x), f(oa_x), f(ea_y), f(oa_y)
    comp = np.vectorize(lambda a: COMPLEMENT.get(a, "N"))
    cey, coy = (comp(ey), comp(oy)) if len(ey) else (ey, oy)
    same = ((ex == ey) & (ox == oy)) | ((ex == cey) & (ox == coy))
    swap = ((ex == oy) & (ox == ey)) | ((ex == coy) & (ox == cey))
    out = np.zeros(len(ex), dtype=int)
    out[same] = 1
    out[swap & ~same] = -1
    return out
