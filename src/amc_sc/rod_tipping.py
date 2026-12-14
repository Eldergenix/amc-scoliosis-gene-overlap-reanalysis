"""Step M19, part 1: rate-induced tipping at the upper edge of the stability corridor.

Slow-adaptation limit (derivation in docs/m19_derivations.md).  When intrinsic curvature, Hif3a and Vegf relax
much faster than the stiffness (epsilon = fast time / stiffness adaptation time -> 0), they are slaved and the
lumped amplitude equations reduce to ONE non-autonomous equation for the stiffness,

    dE/dt = F(E; k(t)),   k(t) = 1 - exp(-(t - t0) / tau_k)   (force-onset ramp),

with a frozen-load separatrix E_u(Pi_F) (unstable root of F(E; 1) = 0) between the bent and the straight state.
In the time t / tau_E the equation depends on the onset only through rho = tau_k / tau_E, so the critical curve
Pi_c(rho) (equivalently the critical rise time tau_c(Pi_F) and the critical rate 1 / tau_c) is a property of this
scalar equation.  ASYMPTOTIC PREDICTION (level L2): the threshold of the scalar equation, integrated to term with
the same criterion as the full model (`simulate_slow`, `cobb_T_slow`).

Explicit first-order expansion for rho << 1 (inner layer = the ramp): the edge is the root of
E_u(Pi_F) = E_0 + tau_k I(Pi_F),  I = int_0^inf [F(E_0; k(x)) - F(E_0; 1)] dx,  k(x) = 1 - e^-x
(`small_ratio_threshold`; reported, not gated; with the M4 values I < 0 and the formula has a narrow range).

ALL PARAMETERS ARE DIMENSIONLESS MODELLING ASSUMPTIONS OF M4, NOT FITTED TO DATA; outputs are model predictions.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import brentq

from . import rod_kinetics as rk
from . import rod_reduced as rr

CURVE_THRESHOLD_DEG = 10.0
FORCE_SCAN = [round(1.0 + 0.1 * i, 1) for i in range(21)]        # Pi_F = 1.0 ... 3.0
BISECTION_TOL = 2e-3


def scaled_params(cfg, s=1.0, tau_kick=None, **overrides):
    """M4 parameters with the three fast kinetic processes accelerated by the factor s (epsilon = eps0 / s):
    tau_HV / s, gamma_H * s, gamma_V * s.  The time step is divided by s by the callers."""
    base = {k: v["value"] for k, v in cfg["parameters"].items() if v["value"] != "derived"}
    base["tau_HV_weeks"] = base["tau_HV_weeks"] / s
    base["gamma_H"] = base["gamma_H"] * s
    base["gamma_V"] = base["gamma_V"] * s
    if tau_kick is not None:
        base["tau_kick_weeks"] = float(tau_kick)
    base.update(overrides)
    return rk.derive(base)


def adaptation_time(p, Pi_F):
    """tau_E = 1 / (a + b) of the stiffness equation at full activation and V = 1 (weeks)."""
    M = float(rk.hill(p["Pi_M_WT"] * Pi_F / p["Pi_F_WT"], p["n_P"]))
    return 1.0 / (p["k_ecm"] * M / (p["K_V_oss"] + 1.0) + p["gamma_deg"] * (1.0 - M))


def fast_time(p):
    """Slowest of the three slaved processes (weeks): intrinsic curvature, Hif3a, Vegf."""
    return max(p["tau_HV_weeks"] / (p["eta_HV"] + p["gamma_0"]), 1.0 / p["gamma_H"], 1.0 / p["gamma_V"])


# --------------------------------------------------------------------------------------------
# Slaved fast variables and the slow stiffness law
# --------------------------------------------------------------------------------------------
def slaved(p, E, Pi, Pi_delta=None):
    """Quasi-steady amplitude, Hif3a and Vegf for frozen stiffness E and load Pi (vectorized).

    a0 = eta / (eta + gamma_0) a turns the amplitude equation into
        [E (gamma_0 / (gamma_0 + eta) + kbar) - Pi] a + A3 a^3 = q."""
    E = np.asarray(E, float)
    Pi = np.asarray(Pi, float)
    pdl = p["Pi_delta_WT"] if Pi_delta is None else Pi_delta
    fr = p["eta_HV"] / (p["eta_HV"] + p["gamma_0"])
    A1, A3 = rr.cubic_coefficients(Pi, E, E if p["foundation_tracks_stiffness"] else 1.0, p["kbar"], p["s0_shortening"])
    a = rr.solve_amplitude(A1 - fr * E, A3, rr.imperfection(p, Pi, pdl))
    ell = np.maximum(0.0, 1.0 - rr.shortening(a) / p["s0_shortening"])
    H = rr.weighted_hill_stress(p, Pi * ell, E * np.pi * np.abs(a) * (1.0 - fr), "mean") + p["H_basal"]
    V = 1.0 / (1.0 + (H / p["K_H"]) ** p["m_V"])
    return a, H, V


def slow_F(p, E, k, Pi_F, Pi_delta=None):
    """dE/dt of the slow equation at ramp level k in [0, 1] (weeks^-1)."""
    f = np.asarray(k, float) * Pi_F / p["Pi_F_WT"]
    M = rk.hill(p["Pi_M_WT"] * f, p["n_P"])
    _, _, V = slaved(p, E, p["Pi_pass"] + Pi_F * np.asarray(k, float), Pi_delta)
    return p["k_ecm"] * M * V / (p["K_V_oss"] + V) * (p["E_max"] - E) - p["gamma_deg"] * (1.0 - M) * (E - p["E_min"])


def growth_threshold_factor(p):
    return p["gamma_0"] / (p["gamma_0"] + p["eta_HV"]) + p["kbar"]


def separatrix(p, Pi_F, Pi_delta=None, n=4001):
    """Unstable root E_u of F(E; 1) = 0: the largest E below the growth threshold (Pi_pass + Pi_F) / c_g at
    which F changes sign from - to +.  NaN if F > 0 on the whole interval (no bent state: monostable)."""
    top = (p["Pi_pass"] + Pi_F) / growth_threshold_factor(p)
    Eg = np.linspace(p["E_min"] + 1e-6, min(top * 1.05, p["E_max"]), n)
    F = slow_F(p, Eg, 1.0, Pi_F, Pi_delta)
    i = np.flatnonzero((F[:-1] < 0.0) & (F[1:] >= 0.0))
    if len(i) == 0:
        return float("nan")
    j = i[-1]
    return float(brentq(lambda e: float(slow_F(p, e, 1.0, Pi_F, Pi_delta)), Eg[j], Eg[j + 1], xtol=1e-12))


def ramp_integral(p, Pi_F, E0=1.0, Pi_delta=None, n=4000, xmax=40.0):
    """I(Pi_F) = int_0^inf [F(E0; k(x)) - F(E0; 1)] dx with k = 1 - exp(-x) (dimension: weeks^-1; the stiffness
    gained during the ramp relative to a step onset is tau_k * I).  Substitution k = 1 - e^-x: dx = dk / (1 - k)."""
    x, w = np.polynomial.legendre.leggauss(200)
    k = 0.5 * (x + 1.0)
    F = slow_F(p, E0, k, Pi_F, Pi_delta)
    F1 = float(slow_F(p, E0, 1.0, Pi_F, Pi_delta))
    return float(np.sum(0.5 * w * (F - F1) / (1.0 - k)))


def small_ratio_threshold(p, tau_kick, E0=1.0, Pi_delta=None, lo=1.3, hi=2.0):
    """Explicit first-order formula in the rise time (valid for rho << 1 only): the ramp is an inner layer that
    shifts the stiffness seen by the frozen-load system from E0 to E0 + tau_k I(Pi_F); the upper edge is the root
    of E_u(Pi_F) = E0 + tau_k I(Pi_F).  Returns NaN if no root lies in [lo, hi]."""
    def g(f):
        Eu = separatrix(p, f, Pi_delta)
        return (Eu if np.isfinite(Eu) else p["E_min"]) - E0 - tau_kick * ramp_integral(p, f, E0, Pi_delta)
    if g(lo) * g(hi) > 0:
        return float("nan")
    return float(brentq(g, lo, hi, xtol=1e-10))


def step_onset_threshold(p, E0=1.0, Pi_delta=None, lo=1.3, hi=2.0):
    """Pi_c0: force at which the frozen separatrix reaches the initial stiffness, E_u(Pi_F) = E0."""
    return small_ratio_threshold(p, 0.0, E0, Pi_delta, lo, hi)


def simulate_slow(p, Pi_F, tau_kick=None, dt=0.05, Pi_delta=None):
    """Integrate the one-variable slow equation dE/dt = F(E; k(t)) (Heun) from t_start to T; returns (t, E, cobb)."""
    tk = p["tau_kick_weeks"] if tau_kick is None else tau_kick
    t0, T = p["t_start_weeks"], p["T_gest_weeks"]
    n = int(round((T - t0) / dt))
    t = t0 + dt * np.arange(n + 1)
    k = 1.0 - np.exp(-(t - t0) / tk)
    E = np.empty(n + 1)
    E[0] = 1.0
    for i in range(n):
        f0 = float(slow_F(p, E[i], k[i], Pi_F, Pi_delta))
        f1 = float(slow_F(p, E[i] + dt * f0, k[i + 1], Pi_F, Pi_delta))
        E[i + 1] = E[i] + 0.5 * dt * (f0 + f1)
    a, _, _ = slaved(p, E, p["Pi_pass"] + Pi_F * k, Pi_delta)
    return t, E, rr.cobb_deg(a)


# --------------------------------------------------------------------------------------------
# Numerical thresholds (same scan + bisection for every model level)
# --------------------------------------------------------------------------------------------
def upper_edge(curve_at_T, scan=FORCE_SCAN, tol=BISECTION_TOL):
    """Upper edge of the interval of Pi_F with Cobb(T) < 10 degrees: first scan point at or above the wild-type
    force with Cobb(T) >= 10 after one below it, refined by bisection.  curve_at_T: Pi_F -> Cobb(T) in degrees.

    Returns {"Pi_c", "bracket", "contiguous_above", "n_eval"}; Pi_c = NaN if no transition lies in the scan."""
    cache = {}

    def ok(f):
        f = float(f)
        if f not in cache:
            cache[f] = bool(curve_at_T(f) < CURVE_THRESHOLD_DEG)
        return cache[f]

    flags = [ok(f) for f in scan]
    j = next((i for i in range(1, len(scan)) if flags[i - 1] and not flags[i]), None)
    if j is None:
        return {"Pi_c": float("nan"), "bracket": [float("nan")] * 2, "contiguous_above": False, "n_eval": len(cache),
                "first_scan_ok": bool(flags[0])}
    good, bad = scan[j - 1], scan[j]
    while bad - good > tol:
        mid = 0.5 * (good + bad)
        if ok(mid):
            good = mid
        else:
            bad = mid
    return {"Pi_c": 0.5 * (good + bad), "bracket": [good, bad], "contiguous_above": bool(not any(flags[j:])),
            "n_eval": len(cache), "first_scan_ok": bool(flags[0])}


def cobb_T_full(p, Pi_F, dt):
    r = rk.simulate(p, {"beta": Pi_F / p["Pi_F_WT"]}, dt=dt)
    return float(r["final"]["cobb_deg"]) if not r["status"]["terminated"] else 999.0


def cobb_T_field(p, Pi_F, dt):
    return float(rr.simulate_field(p, {"beta": Pi_F / p["Pi_F_WT"]}, dt=dt)["final"]["cobb_deg"])


def cobb_T_ode(p, Pi_F, dt):
    return float(rr.simulate_ode(p, beta=Pi_F / p["Pi_F_WT"], dt=dt, weight="mean", record=False)["final"]["cobb_deg"][0])


def cobb_T_slow(p, Pi_F, dt=0.05):
    return float(simulate_slow(p, Pi_F, dt=dt)[2][-1])


# --------------------------------------------------------------------------------------------
# Grid jobs (module-level so that they can be mapped over processes)
# --------------------------------------------------------------------------------------------
LEVELS = {"L0": cobb_T_full, "L1": cobb_T_field, "L1p": cobb_T_ode}


def threshold_job(job):
    """job = {"cfg", "level" in L0 | L1 | L1p | L2, "s", "tau_k", "dt_factor" (default 1)}: quantity A."""
    cfg, level, s, tk = job["cfg"], job["level"], job["s"], job["tau_k"]
    if level == "L2":
        p = scaled_params(cfg, 1.0, tk)
        r = upper_edge(lambda f: cobb_T_slow(p, f))
    else:
        p = scaled_params(cfg, s, tk)
        dt = p["dt_weeks"] / s / job.get("dt_factor", 1)
        r = upper_edge(lambda f: LEVELS[level](p, f, dt))
    return {"level": level, "s": s, "tau_k": tk, **r}


def rise_time_job(job):
    """job = {"cfg", "level", "s", "Pi_F", "bracket": (lo, hi), "tol"}: quantity B, critical rise time by bisection
    in tau_k (curve at lo, none at hi; otherwise not bracketed)."""
    cfg, level, s, f = job["cfg"], job["level"], job["s"], job["Pi_F"]
    lo, hi = job.get("bracket", (2.0, 20.0))
    tol = job.get("tol", 0.05)

    def tips(tk):
        if level == "L2":
            return cobb_T_slow(scaled_params(cfg, 1.0, tk), f) >= CURVE_THRESHOLD_DEG
        p = scaled_params(cfg, s, tk)
        return LEVELS[level](p, f, p["dt_weeks"] / s) >= CURVE_THRESHOLD_DEG

    t_lo, t_hi = tips(lo), tips(hi)
    out = {"level": level, "s": s, "Pi_F": f, "tips_at_lo": bool(t_lo), "tips_at_hi": bool(t_hi), "n_eval": 2}
    if not (t_lo and not t_hi):
        return {**out, "tau_c": float("nan"), "bracketed": False}
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        out["n_eval"] += 1
        if tips(mid):
            lo = mid
        else:
            hi = mid
    return {**out, "tau_c": 0.5 * (lo + hi), "bracketed": True}


GRID_S = (1, 2, 4, 8)
GRID_TAU_K = (0.5, 1.0, 2.0, 4.0, 8.0, 16.0)
GRID_FORCE_B = (1.8, 1.9, 2.0, 2.1)
GRID_S_B = (1, 4, 8)
DT_CHECK = ((1, 1.0), (4, 4.0))


def tipping_jobs(cfg):
    """All jobs of part 1 in a fixed order: (kind, job) with kind in A | B | A_dt."""
    jobs = []
    for level in ("L0", "L1", "L1p"):
        for s in GRID_S:
            for tk in GRID_TAU_K:
                jobs.append(("A", {"cfg": cfg, "level": level, "s": s, "tau_k": tk}))
    for tk in GRID_TAU_K:
        jobs.append(("A", {"cfg": cfg, "level": "L2", "s": 0, "tau_k": tk}))
    for level in ("L0", "L1p"):
        for s in GRID_S_B:
            for f in GRID_FORCE_B:
                jobs.append(("B", {"cfg": cfg, "level": level, "s": s, "Pi_F": f}))
    for f in GRID_FORCE_B:
        jobs.append(("B", {"cfg": cfg, "level": "L2", "s": 0, "Pi_F": f}))
    for s, tk in DT_CHECK:
        jobs.append(("A_dt", {"cfg": cfg, "level": "L0", "s": s, "tau_k": tk, "dt_factor": 2}))
    return jobs


def run_tipping_job(kind_job):
    kind, job = kind_job
    r = threshold_job(job) if kind in ("A", "A_dt") else rise_time_job(job)
    return {"kind": kind, **r}


def fusion_full(p, Pi_F, dt):
    """Max fusion indicator and Cobb(T) of the full model (to flag where M4's homeostatic rule would differ)."""
    r = rk.simulate(p, {"beta": Pi_F / p["Pi_F_WT"]}, dt=dt)
    return float(r["final"]["phi_max"]), float(r["final"]["cobb_deg"])
