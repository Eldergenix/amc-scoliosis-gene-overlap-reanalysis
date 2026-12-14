"""Step M19, part 3: stochastic rod and predicted penetrance.

Model: lumped amplitude equations L1' (rod_reduced.simulate_ode) at the M4 baseline with one of two noises,
both driven by a stationary Ornstein-Uhlenbeck process xi(t) of unit variance and correlation time tau_c:

  A  multiplicative on the delivered active force:  f_act(t) -> f_act(t) max(0, 1 + sigma_F xi(t))
  B  additive on the asymmetry:                     Pi_delta(t) = Pi_delta_WT + sigma_delta xi(t)

Penetrance(Pi_F) = P(Cobb(T_gest) >= 10 degrees).  The curve is a PREDICTION of a dimensionless model whose
parameters are modelling assumptions, not fitted to data; noise intensities are assumptions too.
"""
from __future__ import annotations

import numpy as np
from scipy.stats import norm

from . import SEED
from . import rod_kinetics as rk
from . import rod_reduced as rr
from . import rod_tipping as rt

THRESHOLD_DEG = 10.0
NOISE_ID = {"A_force_multiplicative": 0, "B_asymmetry_additive": 1}
LATE_WEEK = 24.0


def rng_for(*key):
    """Independent generator for a tuple of small non-negative integers (numpy SeedSequence spawn key)."""
    return np.random.default_rng(np.random.SeedSequence(entropy=SEED, spawn_key=tuple(int(k) for k in key)))


def ou_paths(rng, nsteps, n_paths, dt, tau_c):
    """Stationary OU process sampled exactly on the time grid: shape (nsteps + 1, n_paths).
    tau_c = inf gives the frozen limit (one standard normal value per path)."""
    xi = np.empty((nsteps + 1, n_paths))
    xi[0] = rng.standard_normal(n_paths)
    if not np.isfinite(tau_c):
        xi[1:] = xi[0]
        return xi
    r = np.exp(-dt / tau_c)
    sd = np.sqrt(1.0 - r * r)
    for k in range(nsteps):
        xi[k + 1] = r * xi[k] + sd * rng.standard_normal(n_paths)
    return xi


def wilson(k, n, z=1.959963984540054):
    if n == 0:
        return float("nan"), float("nan")
    ph = k / n
    den = 1.0 + z * z / n
    c = (ph + z * z / (2 * n)) / den
    h = z * np.sqrt(ph * (1 - ph) / n + z * z / (4 * n * n)) / den
    return float(max(0.0, c - h)), float(min(1.0, c + h))


def simulate_paths(p, Pi_F, noise, sigma, tau_c, n_paths, dt, key):
    """Cobb angle at T, its running maximum and its value at LATE_WEEK for n_paths noise paths."""
    nsteps = int(round((p["T_gest_weeks"] - p["t_start_weeks"]) / dt))
    xi = ou_paths(rng_for(*key), nsteps, n_paths, dt, tau_c)
    kw = {"force_noise": np.maximum(0.0, 1.0 + sigma * xi)} if noise == "A_force_multiplicative" else {"delta_noise": sigma * xi}
    r = rr.simulate_ode(p, beta=Pi_F / p["Pi_F_WT"], dt=dt, n_paths=n_paths, record=False,
                        probe_step=int(round((LATE_WEEK - p["t_start_weeks"]) / dt)), **kw)
    return r["final"]["cobb_deg"], r["final"]["cobb_max_deg"], r["final"]["cobb_probe_deg"], xi


def penetrance_point(p, Pi_F, noise, sigma, tau_c, n_paths, dt, key):
    cT, cmax, c24, _ = simulate_paths(p, Pi_F, noise, sigma, tau_c, n_paths, dt, key)
    hit = cT >= THRESHOLD_DEG
    lo, hi = wilson(int(hit.sum()), n_paths)
    return {"n_paths": int(n_paths), "n_curve_at_T": int(hit.sum()), "penetrance": float(hit.mean()),
            "wilson95_lo": lo, "wilson95_hi": hi, "n_curve_ever": int((cmax >= THRESHOLD_DEG).sum()),
            "penetrance_ever": float((cmax >= THRESHOLD_DEG).mean()),
            "n_curve_at_T_straight_at_week_24": int((hit & (c24 < THRESHOLD_DEG)).sum()),
            "n_straight_at_week_24": int((c24 < THRESHOLD_DEG).sum()), "_hits": hit}


# --------------------------------------------------------------------------------------------
# Deterministic corridor of the lumped model and the analytic approximations
# --------------------------------------------------------------------------------------------
def deterministic_cobb(p, forces, dt=None, Pi_delta=None):
    f = np.asarray(forces, float)
    r = rr.simulate_ode(p, beta=f / p["Pi_F_WT"], dt=dt, n_paths=len(f), record=False, Pi_delta=Pi_delta)
    return r["final"]["cobb_deg"]


def corridor_edges(p, dt=None, tol=1e-4):
    """(Pi_lo, Pi_hi, contiguous): interval of Pi_F with Cobb(T) < 10 deg in the deterministic lumped model."""
    grid = np.round(np.arange(0.0, 3.0001, 0.01), 2)
    ok = deterministic_cobb(p, grid, dt) < THRESHOLD_DEG
    i = np.flatnonzero(ok)
    contiguous = bool(ok[i[0]:i[-1] + 1].all())

    def refine(bad, good):
        while abs(good - bad) > tol:
            mid = 0.5 * (good + bad)
            if deterministic_cobb(p, [mid], dt)[0] < THRESHOLD_DEG:
                good = mid
            else:
                bad = mid
        return 0.5 * (good + bad)

    lo = refine(grid[i[0] - 1], grid[i[0]]) if i[0] > 0 else 0.0
    hi = refine(grid[i[-1] + 1], grid[i[-1]])
    return float(lo), float(hi), contiguous


def frozen_limit_force(Pi_F, sigma, lo, hi):
    """Exact penetrance for frozen multiplicative force noise: P(Pi_F max(0, 1 + sigma xi) outside [lo, hi])."""
    Pi_F = np.asarray(Pi_F, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        zlo = (lo / Pi_F - 1.0) / sigma
        zhi = (hi / Pi_F - 1.0) / sigma
    return np.where(Pi_F > 0, norm.cdf(zlo) + norm.sf(zhi), 1.0)


def variance_reduction(x):
    """Variance of the time average of a unit OU process over a window of x correlation times."""
    x = np.asarray(x, float)
    xs = np.where(x > 1e-8, x, 1.0)
    return np.where(x > 1e-8, (2.0 / xs) * (1.0 - (1.0 - np.exp(-xs)) / xs), 1.0)


def time_average_approximation(p, Pi_F, sigma, tau_c, lo, hi):
    """Heuristic (iii): frozen-limit formula with sigma_eff = sigma sqrt(v(T_w / tau_c)), T_w = tau_E at the edge."""
    out = np.zeros(len(Pi_F))
    Pi_F = np.asarray(Pi_F, float)
    for edge, sign in ((lo, -1.0), (hi, 1.0)):
        if edge <= 0:
            continue
        se = sigma * np.sqrt(float(variance_reduction(rt.adaptation_time(p, edge) / tau_c)))
        with np.errstate(divide="ignore"):
            z = (edge / Pi_F - 1.0) / se
        out += norm.cdf(z) if sign < 0 else norm.sf(z)
    return np.clip(out, 0.0, 1.0)


def gaussian_asymmetry_approximation(p, Pi_F, sigma, tau_c, dt=0.01):
    """(ii) Linear-response (Gaussian) approximation for asymmetry noise.

    Amplitude equation linearized about the straight column, stiffness on its deterministic path with V = 1:
        a = (E a0 + q) / A1,  A1 = E (1 + kbar) - Pi(t),  q = 4 h Pi (delta + sigma xi),
        da0/dt = -alpha(t) a0 + b(t) (delta + sigma xi),  alpha = r_HV (1 - fr E / A1),  b = r_HV fr 4 h Pi / A1.
    Moment equations for (a0, xi) give mean and variance of a(T).  Returns (P(|a(T)| >= 5 deg), in_range) where
    in_range is True when A1 > 0 and alpha > 0 on the whole interval (stated range of the approximation)."""
    t0, T = p["t_start_weeks"], p["T_gest_weeks"]
    n = int(round((T - t0) / dt))
    fr = p["eta_HV"] / (p["eta_HV"] + p["gamma_0"])
    r_hv = (p["eta_HV"] + p["gamma_0"]) / p["tau_HV_weeks"]
    E, m, C, P = 1.0, 0.0, 0.0, 0.0
    ok = True

    def coef(t, E):
        k = 1.0 - np.exp(-(t - t0) / p["tau_kick_weeks"])
        f = Pi_F / p["Pi_F_WT"] * k
        M = float(rk.hill(p["Pi_M_WT"] * f, p["n_P"]))
        Pi = p["Pi_pass"] + Pi_F * k
        A1 = E * (1.0 + p["kbar"]) - Pi
        dE = p["k_ecm"] * M / (p["K_V_oss"] + 1.0) * (p["E_max"] - E) - p["gamma_deg"] * (1.0 - M) * (E - p["E_min"])
        return Pi, A1, dE

    def deriv(t, y):
        E, m, C, P = y
        Pi, A1, dE = coef(t, E)
        alpha = r_hv * (1.0 - fr * E / A1)
        b = r_hv * fr * 4.0 * p["h_arm"] * Pi / A1
        return np.array([dE, -alpha * m + b * p["Pi_delta_WT"], -(alpha + 1.0 / tau_c) * C + b * sigma,
                         -2.0 * alpha * P + 2.0 * b * sigma * C]), A1, alpha

    y = np.array([E, m, C, P])
    for i in range(n):
        t = t0 + i * dt
        k1, A1, al = deriv(t, y)
        ok = ok and A1 > 0 and al > 0
        if A1 <= 0:
            return float("nan"), False
        k2, A1b, _ = deriv(t + 0.5 * dt, y + 0.5 * dt * k1)
        k3, A1c, _ = deriv(t + 0.5 * dt, y + 0.5 * dt * k2)
        k4, A1d, _ = deriv(t + dt, y + dt * k3)
        if min(A1b, A1c, A1d) <= 0:
            return float("nan"), False
        y = y + dt / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)
    E, m, C, P = y
    Pi, A1, _ = coef(T, E)
    g = 4.0 * p["h_arm"] * Pi
    mean = (E * m + g * p["Pi_delta_WT"]) / A1
    var = (E * E * max(P, 0.0) + 2.0 * E * g * sigma * C + (g * sigma) ** 2) / A1 ** 2
    sd = np.sqrt(max(var, 1e-300))
    thr = np.radians(THRESHOLD_DEG) / 2.0
    return float(norm.sf((thr - mean) / sd) + norm.cdf((-thr - mean) / sd)), bool(ok)


# --------------------------------------------------------------------------------------------
# Full-rod spot check (L0, unchanged M4 code; noise through the dose channel)
# --------------------------------------------------------------------------------------------
def full_rod_spot_check(p, Pi_F, sigma, tau_c, n_paths, dt, key, n_total):
    """Run the first n_paths noise paths of the L1' point (same key, drawn n_total wide) through rod_kinetics.simulate."""
    t0 = p["t_start_weeks"]
    nsteps = int(round((p["T_gest_weeks"] - t0) / dt))
    xi = ou_paths(rng_for(*key), nsteps, n_total, dt, tau_c)[:, :n_paths]
    fac = np.maximum(0.0, 1.0 + sigma * xi)
    lump = rr.simulate_ode(p, beta=Pi_F / p["Pi_F_WT"], dt=dt, n_paths=n_paths, record=False, force_noise=fac)["final"]["cobb_deg"]
    full = np.empty(n_paths)
    ended = 0
    for j in range(n_paths):
        col = fac[:, j]
        ctrl = rk.Control(u_bleb=lambda t, col=col: 1.0 - col[int(round((t - t0) / dt))])
        r = rk.simulate(p, {"beta": Pi_F / p["Pi_F_WT"]}, ctrl, dt=dt)
        full[j] = r["final"]["cobb_deg"]
        ended += bool(r["status"]["terminated"])
    hf, hl = full >= THRESHOLD_DEG, lump >= THRESHOLD_DEG
    return {"Pi_F": Pi_F, "sigma_F": sigma, "n_paths": n_paths, "penetrance_full_rod_L0": float(hf.mean()),
            "penetrance_lumped_L1p": float(hl.mean()), "pathwise_agreement": float((hf == hl).mean()),
            "n_full_only": int((hf & ~hl).sum()), "n_lumped_only": int((~hf & hl).sum()), "n_full_runs_stopped_early": int(ended)}


# --------------------------------------------------------------------------------------------
# Kramers-type escape of the mature straight column under force noise (added after late events were seen)
# --------------------------------------------------------------------------------------------
_GH_X, _GH_W = np.polynomial.hermite_e.hermegauss(40)
_GH_W = _GH_W / _GH_W.sum()


def averaged_slow_drift(p, E, Pi_F, sigma):
    """Mean and variance over xi ~ N(0, 1) of the slow stiffness drift F(E; Pi_F max(0, 1 + sigma xi))."""
    E = np.atleast_1d(np.asarray(E, float))
    F = np.stack([rt.slow_F(p, E, 1.0, Pi_F * max(0.0, 1.0 + sigma * x)) for x in _GH_X], axis=1)
    mean = F @ _GH_W
    return mean, ((F - mean[:, None]) ** 2) @ _GH_W


def kramers_slow_rate(p, Pi_F, sigma, tau_c, n=3001):
    """Escape rate (per week) of the stiffness from the straight state E_h over the separatrix E_u in the slow
    one-variable model with the force noise treated as fast: dE = Fbar dt + sqrt(2 D) dW, D = tau_c Var_xi F.
    Exact mean first-passage time of the one-dimensional diffusion to the separatrix (reflecting at E_max),
        tau = int_{E_u}^{E_h} dy exp(Psi(y)) int_y^{E_max} exp(-Psi(z)) / D(z) dz,   Psi' = -Fbar / D,
    and rate = 1 / (2 tau); Kramers' formula is its saddle-point limit (checked on a synthetic double well).  Returns {"rate", "E_h", "E_u", "barrier"}; rate is NaN
    when the averaged drift has no straight state or no separatrix."""
    Eg = np.linspace(p["E_min"] + 1e-6, p["E_max"] - 1e-6, n)
    Fb, var = averaged_slow_drift(p, Eg, Pi_F, sigma)
    D = np.maximum(tau_c * var, 1e-14)
    sgn = np.sign(Fb)
    up = np.flatnonzero((sgn[:-1] < 0) & (sgn[1:] >= 0))          # unstable roots (- to +)
    dn = np.flatnonzero((sgn[:-1] > 0) & (sgn[1:] <= 0))          # stable roots (+ to -)
    if len(up) == 0 or len(dn) == 0 or dn[-1] < up[-1]:
        return {"rate": float("nan"), "E_h": float("nan"), "E_u": float("nan"), "barrier": float("nan")}
    iu, ih = up[-1] + 1, dn[-1]
    dE = Eg[1] - Eg[0]
    Psi = -np.concatenate([[0.0], np.cumsum(0.5 * (Fb[1:] / D[1:] + Fb[:-1] / D[:-1]) * dE)])
    Psi -= Psi[ih]
    inner_f = np.exp(-Psi) / D
    inner = np.concatenate([np.cumsum((0.5 * (inner_f[1:] + inner_f[:-1]) * dE)[::-1])[::-1], [0.0]])   # int_y^b
    outer = np.exp(Psi[iu:ih + 1]) * inner[iu:ih + 1]
    tau = float(np.trapezoid(outer, dx=dE))
    # a path that reaches the separatrix crosses with probability 1/2: escape rate = 1 / (2 tau)
    return {"rate": 0.5 / tau if tau > 0 else float("nan"), "E_h": float(Eg[ih]), "E_u": float(Eg[iu]),
            "barrier": float(Psi[iu] - Psi[ih])}


def mature_state(p, Pi_F, weeks=400.0):
    """State of the deterministic lumped model after `weeks` at constant full force, started on the straight
    branch with the steady stiffness of V = 1.  Returns (x0 tuple, Cobb in degrees)."""
    M = float(rk.hill(p["Pi_M_WT"] * Pi_F / p["Pi_F_WT"], p["n_P"]))
    a = p["k_ecm"] * M / (p["K_V_oss"] + 1.0)
    b = p["gamma_deg"] * (1.0 - M)
    q = dict(p, T_gest_weeks=p["t_start_weeks"] + weeks)
    r = rr.simulate_ode(q, beta=Pi_F / p["Pi_F_WT"], tau_kick=0.0, record=False,
                        x0=((a * p["E_max"] + b * p["E_min"]) / (a + b), 0.0, 0.0, 1.0, 0.0))
    return tuple(float(r["final"][k][0]) for k in rr.STATE), float(r["final"]["cobb_deg"][0])


def mature_escape(p, Pi_F, sigma, tau_c, n_paths, dt, key):
    """Simulated escape of the mature straight column over the M4 horizon (32 weeks) under force noise."""
    x0, c0 = mature_state(p, Pi_F)
    if c0 >= THRESHOLD_DEG:
        return {"straight_state_exists": False, "n_paths": n_paths, "n_escaped": -1, "rate_per_week": float("nan")}
    weeks = p["T_gest_weeks"] - p["t_start_weeks"]
    xi = ou_paths(rng_for(*key), int(round(weeks / dt)), n_paths, dt, tau_c)
    r = rr.simulate_ode(p, beta=Pi_F / p["Pi_F_WT"], tau_kick=0.0, dt=dt, n_paths=n_paths, record=False, x0=x0,
                        force_noise=np.maximum(0.0, 1.0 + sigma * xi))
    k = int((r["final"]["cobb_deg"] >= THRESHOLD_DEG).sum())
    rate = -np.log(1.0 - k / n_paths) / weeks if 0 < k < n_paths else (0.0 if k == 0 else float("inf"))
    return {"straight_state_exists": True, "n_paths": n_paths, "n_escaped": k, "rate_per_week": float(rate)}
