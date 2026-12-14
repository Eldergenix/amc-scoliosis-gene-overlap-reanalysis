"""M18 part 1: intervals, minimum detectable effects and equivalence (TOST) statements for stored estimates.

All functions are pure. Scales: odds ratios are handled on the log scale; margins are given on the analysis scale.
"""
from __future__ import annotations

import functools
import math

import numpy as np
from scipy import optimize, stats

Z975 = float(stats.norm.ppf(0.975))
Z95 = float(stats.norm.ppf(0.95))
Z80 = float(stats.norm.ppf(0.80))

# Margins fixed in CHANGELOG_m18.md section 1.5 (analysis scale): (narrow, wide). None = no margin on this scale.
MARGINS = {
    "or_binary": (math.log(1.5), math.log(2.0)),
    "or_per_sd": (0.2, 0.5),
    "smd": (0.2, 0.5),
    "auroc_diff": (0.05, 0.10),
    "omnibus_f2": (0.02, 0.15),
    "relative": (0.20, 0.50),
    "angstrom": (5.0, 10.0),
    "zscore": (None, None),
}
LOG_TYPES = ("or_binary", "or_per_sd")


def mde_multiplier(sided: int, alpha: float = 0.05, power: float = 0.80) -> float:
    """(z_(1-alpha/sided) + z_power): MDE = multiplier x SE for a Wald test."""
    if sided not in (1, 2):
        raise ValueError("sided must be 1 or 2")
    return float(stats.norm.ppf(1 - alpha / sided) + stats.norm.ppf(power))


def tost_p(est: float, se: float, margin: float) -> float:
    """Two-one-sided-tests p-value for H0: |theta| >= margin (normal approximation)."""
    p_low = 1.0 - stats.norm.cdf((est + margin) / se)     # H0: theta <= -margin
    p_up = stats.norm.cdf((est - margin) / se)            # H0: theta >= +margin
    return float(max(p_low, p_up))


def wald_bounds(est: float, se: float, effect_type: str, sided: int = 2, alpha: float = 0.05) -> dict:
    """Intervals, MDE and TOST for an estimate with standard error (analysis scale, null value 0)."""
    if not (np.isfinite(est) and np.isfinite(se) and se > 0):
        raise ValueError("estimate and positive standard error required")
    narrow, wide = MARGINS[effect_type]
    out = {
        "ci95_lo": est - Z975 * se, "ci95_hi": est + Z975 * se,
        "ci90_lo": est - Z95 * se, "ci90_hi": est + Z95 * se,
        "mde": mde_multiplier(sided, alpha) * se,
        "upper_bound_95_one_sided": est + Z95 * se,
        "margin_narrow": narrow, "margin_wide": wide,
        "tost_p_narrow": tost_p(est, se, narrow) if narrow is not None else np.nan,
        "tost_p_wide": tost_p(est, se, wide) if wide is not None else np.nan,
    }
    out["bound_abs"] = max(abs(out["ci90_lo"]), abs(out["ci90_hi"]))
    return out


def classify(tost_narrow: float, tost_wide: float, alpha: float = 0.05) -> str:
    if np.isfinite(tost_narrow) and tost_narrow < alpha:
        return "equivalent_narrow"
    if np.isfinite(tost_wide) and tost_wide < alpha:
        return "equivalent_wide_only"
    if not (np.isfinite(tost_narrow) or np.isfinite(tost_wide)):
        return "interval_only"
    return "not_bounded_by_margins"


# ---------------------------------------------------------------- exact 2x2 (conditional on the margins)
def _nchg(n1: int, n0: int, m: int, odds_ratio: float):
    """Distribution of k1 (events in group 1) given margins; Fisher non-central hypergeometric."""
    return stats.nchypergeom_fisher(n1 + n0, n1, m, odds_ratio)


def _support(n1: int, n0: int, m: int) -> np.ndarray:
    return np.arange(max(0, m - n0), min(n1, m) + 1)


def _pmf(n1, n0, m, odds_ratio) -> np.ndarray:
    """Conditional pmf over the support, computed in log space (stable for any odds ratio)."""
    k = _support(n1, n0, m)
    lw = (stats.hypergeom(n1 + n0, n1, m).logpmf(k)) + k * math.log(odds_ratio)
    lw -= lw.max()
    w = np.exp(lw)
    return w / w.sum()


def fisher_p(k1: int, n1: int, n0: int, m: int, sided: str = "two") -> float:
    """Conditional exact p at odds ratio 1: 'two' (probability-ordered), 'greater' or 'less'."""
    k = _support(n1, n0, m)
    pm = _pmf(n1, n0, m, 1.0)
    i = int(np.where(k == k1)[0][0])
    if sided == "greater":
        return float(min(1.0, pm[i:].sum()))
    if sided == "less":
        return float(min(1.0, pm[: i + 1].sum()))
    return float(min(1.0, pm[pm <= pm[i] * (1 + 1e-7)].sum()))


def exact_cond_ci(k1: int, n1: int, n0: int, m: int, level: float = 0.95) -> tuple[float, float]:
    """Exact conditional (Clopper-Pearson type) interval for the odds ratio; 0 and inf at the boundaries."""
    k = _support(n1, n0, m)
    a = (1 - level) / 2
    i = int(np.where(k == k1)[0][0])

    def upper_tail(lor):       # P(K >= k1 | OR)
        return _pmf(n1, n0, m, math.exp(lor))[i:].sum()

    def lower_tail(lor):       # P(K <= k1 | OR)
        return _pmf(n1, n0, m, math.exp(lor))[: i + 1].sum()

    lo = 0.0 if k1 == k[0] else math.exp(optimize.brentq(lambda t: upper_tail(t) - a, -60, 60, xtol=1e-12))
    hi = math.inf if k1 == k[-1] else math.exp(optimize.brentq(lambda t: lower_tail(t) - a, -60, 60, xtol=1e-12))
    return lo, hi


def cond_mle(k1: int, n1: int, n0: int, m: int) -> float:
    k = _support(n1, n0, m)
    if k1 == k[0]:
        return 0.0
    if k1 == k[-1]:
        return math.inf
    f = lambda t: float((_pmf(n1, n0, m, math.exp(t)) * k).sum()) - k1
    return math.exp(optimize.brentq(f, -60, 60, xtol=1e-12))


@functools.lru_cache(maxsize=4096)
def rejection_region(n1: int, n0: int, m: int, sided: str = "two", alpha: float = 0.05) -> tuple:
    """Boolean mask over the support of k1: Fisher p < alpha (conditional on the margins)."""
    pm = _pmf(n1, n0, m, 1.0)
    if sided == "greater":
        p = np.cumsum(pm[::-1])[::-1]
    elif sided == "less":
        p = np.cumsum(pm)
    else:
        order = np.argsort(pm, kind="stable")
        cs = np.cumsum(pm[order])
        srt = pm[order]
        idx = np.searchsorted(srt, pm * (1 + 1e-7), side="right") - 1      # last element <= pm_i (1 + 1e-7)
        p = cs[idx]
    return tuple(bool(v) for v in (np.minimum(p, 1.0) < alpha))


def exact_power(n1: int, n0: int, m: int, odds_ratio: float, sided: str = "two", alpha: float = 0.05) -> float:
    """Power of the Fisher test conditional on the margins at a given odds ratio."""
    rej = np.array(rejection_region(n1, n0, m, sided, alpha))
    return float(_pmf(n1, n0, m, odds_ratio)[rej].sum())


def exact_mde(n1: int, n0: int, m: int, sided: str = "two", alpha: float = 0.05, power: float = 0.80,
              direction: str = "greater", or_max: float = 1e6) -> float:
    """Smallest odds ratio > 1 (direction 'greater') or largest < 1 ('less') with conditional power >= target.

    Returns nan when the target power is not attainable up to or_max (or down to 1/or_max)."""
    sgn = 1.0 if direction == "greater" else -1.0
    f = lambda t: exact_power(n1, n0, m, math.exp(sgn * t), sided, alpha) - power
    tmax = math.log(or_max)
    if f(tmax) < 0:
        return math.nan
    return math.exp(sgn * optimize.brentq(f, 0.0, tmax, xtol=1e-10))


def exact_tost_p(k1: int, n1: int, n0: int, m: int, margin_or: float) -> float:
    """Exact conditional TOST p for H0: OR >= margin or OR <= 1/margin."""
    k = _support(n1, n0, m)
    i = int(np.where(k == k1)[0][0])
    p_up = _pmf(n1, n0, m, margin_or)[: i + 1].sum()          # H0: OR >= margin, small k is evidence against
    p_low = _pmf(n1, n0, m, 1.0 / margin_or)[i:].sum()        # H0: OR <= 1/margin
    return float(min(1.0, max(p_up, p_low)))


def exact_2x2_bounds(k1: int, n1: int, k0: int, n0: int, sided: str = "two") -> dict:
    """All part-1 quantities for a 2x2 table (group 1: k1 of n1; group 0: k0 of n0), on the log odds ratio scale."""
    m = k1 + k0
    lo95, hi95 = exact_cond_ci(k1, n1, n0, m, 0.95)
    lo90, hi90 = exact_cond_ci(k1, n1, n0, m, 0.90)
    lg = lambda v: -math.inf if v == 0 else (math.inf if math.isinf(v) else math.log(v))
    narrow, wide = MARGINS["or_binary"]
    mde_up = exact_mde(n1, n0, m, sided if sided == "two" else "greater", direction="greater")
    mde_dn = exact_mde(n1, n0, m, sided if sided == "two" else "less", direction="less") if sided == "two" else math.nan
    est = cond_mle(k1, n1, n0, m)
    out = {"estimate": lg(est), "ci95_lo": lg(lo95), "ci95_hi": lg(hi95), "ci90_lo": lg(lo90), "ci90_hi": lg(hi90),
           "mde": math.log(mde_up) if np.isfinite(mde_up) else math.nan,
           "mde_lower_direction": math.log(mde_dn) if np.isfinite(mde_dn) else math.nan,
           "upper_bound_95_one_sided": lg(hi90), "margin_narrow": narrow, "margin_wide": wide,
           "tost_p_narrow": exact_tost_p(k1, n1, n0, m, math.exp(narrow)),
           "tost_p_wide": exact_tost_p(k1, n1, n0, m, math.exp(wide)),
           "p_exact_recomputed": fisher_p(k1, n1, n0, m, sided if sided == "two" else "greater")}
    out["bound_abs"] = max(abs(out["ci90_lo"]), abs(out["ci90_hi"]))
    return out


# ---------------------------------------------------------------- omnibus chi-square
def ncp_ci(chi2: float, df: int, level: float = 0.95) -> tuple[float, float]:
    """Interval for the non-centrality parameter by inversion of the non-central chi-square CDF."""
    a = (1 - level) / 2
    cdf = lambda lam: stats.chi2.cdf(chi2, df) if lam <= 0 else stats.ncx2.cdf(chi2, df, lam)
    hi_lim = max(10.0, 4 * chi2 + 100)
    lo = 0.0 if cdf(0.0) <= 1 - a else optimize.brentq(lambda l: cdf(l) - (1 - a), 0.0, hi_lim)
    hi = 0.0 if cdf(0.0) <= a else optimize.brentq(lambda l: cdf(l) - a, 0.0, hi_lim)
    return float(lo), float(hi)


def ncp_for_power(df: int, alpha: float = 0.05, power: float = 0.80) -> float:
    crit = stats.chi2.ppf(1 - alpha, df)
    return float(optimize.brentq(lambda l: stats.ncx2.sf(crit, df, l) - power, 1e-9, 500.0))


def omnibus_bounds(chi2: float, df: int, n: int) -> dict:
    """Bounds for a df > 1 likelihood-ratio / chi-square test, on the Cohen f2 = lambda / n scale."""
    narrow, wide = MARGINS["omnibus_f2"]
    lo95, hi95 = ncp_ci(chi2, df, 0.95)
    lo90, hi90 = ncp_ci(chi2, df, 0.90)
    eq = lambda f2: float(stats.ncx2.cdf(chi2, df, n * f2))    # H0: f2 >= margin
    est = max(chi2 - df, 0.0) / n
    return {"estimate": est, "ci95_lo": lo95 / n, "ci95_hi": hi95 / n, "ci90_lo": lo90 / n, "ci90_hi": hi90 / n,
            "mde": ncp_for_power(df) / n, "upper_bound_95_one_sided": hi90 / n,
            "margin_narrow": narrow, "margin_wide": wide, "tost_p_narrow": eq(narrow), "tost_p_wide": eq(wide),
            "bound_abs": hi90 / n}


def se_from_ci(lo: float, hi: float, level: float = 0.95) -> float:
    return (hi - lo) / (2 * float(stats.norm.ppf(0.5 + level / 2)))


def se_from_p(est: float, p: float, sided: int, min_abs_z: float = 0.5) -> float:
    """SE implied by an estimate and its p-value (normal); nan if |z| < min_abs_z (rule e of the design)."""
    p = min(max(p, 1e-300), 1 - 1e-12)
    z = stats.norm.isf(p / 2) if sided == 2 else stats.norm.isf(p)
    if abs(z) < min_abs_z or est == 0:
        return math.nan
    se = est / z if sided == 1 else abs(est) / z
    return float(se) if se > 0 else math.nan


def mannwhitney_null_se(n1: int, n0: int) -> float:
    """Null SD of the AUROC (Mann-Whitney U / (n1 n0)), no ties."""
    return math.sqrt((n1 + n0 + 1) / (12.0 * n1 * n0))
