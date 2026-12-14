"""Step M19: lowest-order reduction of the M4 rod model near the first buckling mode.

Three levels (derivations in docs/m19_derivations.md):

  L0  full Kirchhoff rod + kinetics            rod_kinetics.simulate            (M4, unchanged)
  L1  "A-field": the rod solve is replaced by the single-mode cubic amplitude equation; the M4 kinetics
      (rod_kinetics.coefficients / advance, unchanged code) still run on the nodal fields
  L1' "A-ODE": lumped amplitude equations, five ODEs (E, a0, H, V, phi) plus the algebraic amplitude equation

Amplitude equation (slope ansatz theta(s) = a cos(pi s), intrinsic slope a0 cos(pi s); one-mode Ritz
expansion of the inextensible planar rod on a Winkler foundation with force-length attenuation, to a^3):

    [E_b + kbar E_f - Pi] a + [Pi (1/8 + 1/(4 s0)) - kbar E_f / 2] a^3 = E_b a0 + q,   q = 4 h Pi Pi_delta

E_b = 2 int E sin^2(pi s) ds (bending weight of mode 1), E_f = mean E (the M4 foundation tracks the mean).
Cobb angle of the mode = 2 a.  ALL PARAMETERS ARE DIMENSIONLESS MODELLING ASSUMPTIONS OF M4; nothing is
fitted to data, and every output is a model prediction, not a measurement.
"""
from __future__ import annotations

import numpy as np

from . import rod_kinetics as rk
from . import rod_model as rm

DISCLAIMER = "dimensionless model prediction conditional on the M4 modelling assumptions; parameters are not fitted to data"
_GL_X, _GL_W = np.polynomial.legendre.leggauss(24)
_QS = 0.25 * (_GL_X + 1.0)                    # quadrature nodes on [0, 1/2] (fields are symmetric about 1/2)
_QW = 0.25 * _GL_W * 2.0                      # weights for int_0^1 f ds of a symmetric f
_SIN = np.sin(np.pi * _QS)
_COS = np.cos(np.pi * _QS)


# --------------------------------------------------------------------------------------------
# Amplitude equation
# --------------------------------------------------------------------------------------------
def cubic_coefficients(Pi, E_b, E_f, kbar, s0):
    """(A1, A3) of A1 a + A3 a^3 = R."""
    c3 = 0.125 + (0.25 / s0 if np.isfinite(s0) else 0.0)
    return E_b + kbar * E_f - Pi, Pi * c3 - 0.5 * kbar * E_f


def solve_amplitude(A1, A3, R, a_prev=None, n_newton=40):
    """Stable root of A1 a + A3 a^3 = R (vectorized).

    A3 <= 0 (low load, far below any threshold): linear response R / A1.
    A3 > 0: the root on the branch connected to the unloaded state, i.e. the largest root with the sign of R.
    If a_prev is given and has the opposite sign to R, the column stays on its own (disconnected) branch as
    long as that branch exists (|R| below the fold value), as a physical column would.
    """
    A1, A3, R = np.broadcast_arrays(np.asarray(A1, float), np.asarray(A3, float), np.asarray(R, float))
    sgn = np.where(R >= 0.0, 1.0, -1.0)
    absR = np.abs(R)
    out = np.empty(A1.shape)
    lin = A3 <= 0.0
    with np.errstate(divide="ignore", invalid="ignore"):
        out[lin] = (R[lin] / A1[lin])
        nl = ~lin
        a1, a3, r = A1[nl], A3[nl], absR[nl]
        u = np.sqrt(np.maximum(-a1, 0.0) / a3)
        x = u + np.cbrt(r / a3) + 1e-300
        for _ in range(n_newton):                      # monotone Newton from above on a convex branch
            f = a1 * x + a3 * x ** 3 - r
            dx = f / (a1 + 3.0 * a3 * x * x)
            x = x - dx
            if x.size == 0 or np.max(np.abs(dx) - 1e-15 * np.maximum(1.0, np.abs(x))) <= 0.0:
                break
        root = sgn[nl] * x
        if a_prev is not None:
            ap = np.broadcast_to(np.asarray(a_prev, float), A1.shape)[nl]
            opp = (ap * sgn[nl] < 0.0) & (a1 < 0.0)
            fold = (2.0 / 3.0) * np.abs(a1) * np.sqrt(np.abs(a1) / (3.0 * a3))
            stay = opp & (r < fold)
            if np.any(stay):
                y = u.copy()                               # largest root of a1 y + a3 y^3 + r = 0, y > 0
                for _ in range(n_newton):
                    g = a1 * y + a3 * y ** 3 + r
                    dy = np.where(stay, g / np.where(stay, a1 + 3.0 * a3 * y * y, 1.0), 0.0)
                    y = y - dy
                    if np.max(np.abs(dy) - 1e-15 * np.maximum(1.0, np.abs(y))) <= 0.0:
                        break
                root = np.where(stay, -sgn[nl] * y, root)
        out[nl] = root
    return out


def imperfection(p, Pi, Pi_delta, lam_rel=1.0):
    """Mode-1 projection of the muscle couple h(s) P Pi_delta: q = 4 h Pi Pi_delta (the gradient of h is odd
    about s = 1/2 and does not project on mode 1)."""
    return 4.0 * p["h_arm"] / lam_rel * Pi * Pi_delta


def shortening(a):
    """End-to-end shortening of theta = a cos(pi s), lowest order."""
    return 0.25 * np.asarray(a, float) ** 2


def cobb_deg(a):
    return np.degrees(2.0 * np.abs(a))


def weighted_hill_stress(p, Pi_e, bend, weight="mean"):
    """< hill(sigma(s) / K_sigma, m_H) > over the rod, sigma(s) = max(0, Pi_e + c_bend bend sin(pi s)).

    `bend` = E pi |a - a0| is the midspan elastic moment.  weight "mean" = uniform (well-mixed closure, the one
    used by the lumped model), "sin2" = 2 sin^2(pi s), "mid" = midspan value (the two alternatives that were
    compared with the field model and rejected, see CHANGELOG_m19.md).
    """
    Pi_e = np.asarray(Pi_e, float)[..., None]
    bend = np.asarray(bend, float)[..., None]
    if weight == "mid":
        sig = np.maximum(0.0, Pi_e[..., 0] + p["c_bend"] * bend[..., 0])
        hs = sig ** p["m_H"]
        return hs / (p["K_sigma"] ** p["m_H"] + hs)
    sig = np.maximum(0.0, Pi_e + p["c_bend"] * bend * _SIN)
    hs = sig ** p["m_H"]
    hl = hs / (p["K_sigma"] ** p["m_H"] + hs)
    w = _QW * (2.0 * _SIN ** 2 if weight == "sin2" else 1.0)
    return hl @ w


# --------------------------------------------------------------------------------------------
# L1: amplitude equation + M4 field kinetics (rod_kinetics.coefficients / advance, unchanged)
# --------------------------------------------------------------------------------------------
def _mode_mechanics(p, g, y, d, N, a_prev):
    """Solve the amplitude equation for kinetic state y and drive d; return (a, mech dict for rk.coefficients)."""
    s = np.linspace(0.0, 1.0, N + 1)
    sn = np.sin(np.pi * s)
    E1 = g["E_scale"] * y.E
    E_b = 2.0 * float(np.trapezoid(E1 * sn ** 2, dx=1.0 / N))
    E_f = float(E1.mean()) if p["foundation_tracks_stiffness"] else 1.0
    a0 = 2.0 * float(np.trapezoid(y.k0[:, 0] * sn, dx=1.0 / N)) / np.pi
    A1, A3 = cubic_coefficients(d["Pi_ax"], E_b, E_f, d["kbar_eff"], p["s0_shortening"])
    R = E_b * a0 + imperfection(p, d["Pi_ax"], d["Pi_delta"], d["lam_rel"])
    a = float(solve_amplitude(A1, A3, R, a_prev))
    ell = max(0.0, 1.0 - float(shortening(a)) / p["s0_shortening"])
    kappa = np.zeros((N + 1, 3))
    kappa[:, 0] = np.pi * a * sn
    mech = {"kappa": kappa, "kappa_norm": np.abs(kappa[:, 0]), "N3": np.full(N + 1, -rm.PI2 * d["Pi_ax"] * ell),
            "m_el_norm": np.abs(E1 * (kappa[:, 0] - y.k0[:, 0])), "ell": ell, "E_b": E_b, "E_f": E_f, "a0": a0}
    return a, mech


def simulate_field(p, mods=None, ctrl=None, dt=None, N=None, kick=None):
    """L1 model: same Heun predictor-corrector and kinetics as rod_kinetics.simulate, with the rod equilibrium
    replaced by the cubic amplitude equation.  Returns {"ts": {...}, "final": {...}}."""
    g = {**rk.GENOTYPE_DEFAULTS, **(mods or {})}
    ctrl = ctrl or rk.Control()
    N = int(N or p["N_s"])
    dt = float(dt or p["dt_weeks"])
    t0, T = p["t_start_weeks"], p["T_gest_weeks"]
    nsteps = int(round((T - t0) / dt))
    y = rk.initial_state(p, g, N)
    d = rk.drive(p, g, ctrl, t0)
    a, mech = _mode_mechanics(p, g, y, d, N, None)
    cols = ["t_weeks", "cobb_deg", "a", "a0", "Pi_ax", "M", "Pi_E_mean", "E_b", "H_max", "V_min", "phi_max", "kappa_max"]
    ts = {k: np.empty(nsteps + 1) for k in cols}

    def record(k, t, y, d, a, mech):
        vals = (t, cobb_deg(a), a, mech["a0"], d["Pi_ax"], d["M"], float(g["E_scale"] * y.E.mean()), mech["E_b"],
                y.H.max(), y.V.min(), y.phi.max(), np.pi * abs(a))
        for name, v in zip(cols, vals):
            ts[name][k] = v

    record(0, t0, y, d, a, mech)
    for k in range(nsteps):
        t1 = t0 + (k + 1) * dt
        c0 = rk.coefficients(p, g, y, d, mech)
        y_pred = rk.advance(p, y, c0, dt, N)
        d1 = rk.drive(p, g, ctrl, t1)
        a_pred, mech_pred = _mode_mechanics(p, g, y_pred, d1, N, a)
        c1 = rk.coefficients(p, g, y_pred, d1, mech_pred)
        y = rk.advance(p, y, rk.average(c0, c1), dt, N)
        d = d1
        a, mech = _mode_mechanics(p, g, y, d, N, a_pred)
        record(k + 1, t1, y, d, a, mech)
    final = {name: float(ts[name][-1]) for name in cols if name != "t_weeks"}
    final["phi_integral"] = float(np.trapezoid(y.phi, dx=1.0 / N))
    return {"ts": ts, "final": final}


# --------------------------------------------------------------------------------------------
# L1': lumped amplitude ODEs
# --------------------------------------------------------------------------------------------
STATE = ("E", "a0", "H", "V", "phi")


def ode_drive(p, t, beta=1.0, u=0.0, a_nmj=1.0, tau_kick=None, force_factor=1.0):
    """Activation, load and mechanotransduction at week t (vectorized in u and force_factor).

    force_factor multiplies the delivered active force (used for multiplicative force noise)."""
    tk = p["tau_kick_weeks"] if tau_kick is None else tau_kick
    kick = 1.0 - np.exp(-(t - p["t_start_weeks"]) / tk) if tk > 0 else 1.0
    f_act = a_nmj * beta * (1.0 - u) * kick * force_factor
    return {"f_act": f_act, "Pi": p["Pi_pass"] + p["Pi_F_WT"] * f_act,
            "M": rk.hill(np.maximum(p["Pi_M_WT"] * f_act, 0.0), p["n_P"])}


def ode_amplitude(p, E, a0, Pi, Pi_delta, a_prev=None):
    A1, A3 = cubic_coefficients(Pi, E, E if p["foundation_tracks_stiffness"] else 1.0, p["kbar"], p["s0_shortening"])
    return solve_amplitude(A1, A3, E * a0 + imperfection(p, Pi, Pi_delta), a_prev)


def ode_rates(p, x, a, dr, weight="mean", theta_ecm=1.0):
    """Coefficients of the lumped kinetics for state x = (E, a0, H, V, phi) (arrays), amplitude a and drive dr.

    Returned in the 'linear relaxation' form used for the exponential update: each variable relaxes to
    `inf` at rate `rate` (all vectorized)."""
    E, a0, H, V, phi = x
    ell = np.maximum(0.0, 1.0 - shortening(a) / p["s0_shortening"])
    S = weighted_hill_stress(p, dr["Pi"] * ell, E * np.pi * np.abs(a - a0), weight)
    aE = p["k_ecm"] * theta_ecm * dr["M"] * V / (p["K_V_oss"] + V)
    bE = p["gamma_deg"] * (1.0 - dr["M"])
    rE = aE + bE
    Einf = np.where(rE > 0, (aE * p["E_max"] + bE * p["E_min"]) / np.where(rE > 0, rE, 1.0), E)
    r_hv = (p["eta_HV"] + p["gamma_0"]) / p["tau_HV_weeks"]
    gphi = (rk.sigmoid(p["beta_sig"] * (np.pi * np.abs(a) - p["kappa_kink"]) / p["kappa_kink"])
            * rk.sigmoid(p["beta_sig"] * (p["V_crit"] - V) / p["V_crit"]))
    return {"rate": (rE, r_hv, p["gamma_H"], p["gamma_V"], p["k_fuse"] * gphi),
            "inf": (Einf, p["eta_HV"] / (p["eta_HV"] + p["gamma_0"]) * a, S + p["H_basal"],
                    1.0 / (1.0 + (H / p["K_H"]) ** p["m_V"]), np.ones_like(E))}


def _exp_update(x, c, dt):
    return tuple(ci + (xi - ci) * np.exp(-ri * dt) for xi, ri, ci in zip(x, c["rate"], c["inf"]))


def _avg(c0, c1):
    return {k: tuple(0.5 * (u + v) for u, v in zip(c0[k], c1[k])) for k in c0}


def simulate_ode(p, beta=1.0, u=None, tau_kick=None, dt=None, Pi_delta=None, n_paths=None, weight="mean",
                 force_noise=None, delta_noise=None, a_nmj=1.0, record=True, x0=None, probe_step=None):
    """L1' model, Heun predictor-corrector with exponential updates (the scheme of M4), vectorized over paths.

    u            None, or callable week -> dose, or array of doses at the step ends (len nsteps + 1)
    beta         scalar or array (n_paths,): nominal force factor of each path
    force_noise  None or array (nsteps + 1, n_paths): multiplicative factor on the active force
    probe_step   optional step index at which the Cobb angle is also stored (final["cobb_probe_deg"])
    delta_noise  None or array (nsteps + 1, n_paths): additive term on the asymmetry Pi_delta
    Returns {"t", "cobb_deg" (nsteps + 1, n_paths), "E", "a", ... , "final": {...}}; with record=False only
    the running maximum of the Cobb angle and the final state are kept.
    """
    dt = float(dt or p["dt_weeks"])
    t0, T = p["t_start_weeks"], p["T_gest_weeks"]
    nsteps = int(round((T - t0) / dt))
    tgrid = t0 + dt * np.arange(nsteps + 1)
    shape = (1,) if n_paths is None else (int(n_paths),)
    pdl = p["Pi_delta_WT"] if Pi_delta is None else Pi_delta
    if u is None:
        ug = np.zeros(nsteps + 1)
    elif callable(u):
        ug = np.array([u(t) for t in tgrid])
    else:
        ug = np.asarray(u, float)
    x = tuple(np.full(shape, v) for v in (x0 if x0 is not None else (1.0, 0.0, p["H_basal"], 1.0 / (1.0 + (p["H_basal"] / p["K_H"]) ** p["m_V"]), 0.0)))

    def env(k):
        ff = 1.0 if force_noise is None else force_noise[k]
        dd = pdl if delta_noise is None else pdl + delta_noise[k]
        return ode_drive(p, tgrid[k], beta, ug[k], a_nmj, tau_kick, ff), dd

    dr, dd = env(0)
    a = ode_amplitude(p, x[0], x[1], dr["Pi"], dd)
    hist = {k: np.empty((nsteps + 1,) + shape) for k in ("a",) + STATE} if record else None
    cmax = cobb_deg(a)
    probe = None

    def rec(k):
        if record:
            hist["a"][k] = a
            for name, v in zip(STATE, x):
                hist[name][k] = v

    rec(0)
    for k in range(nsteps):
        c0 = ode_rates(p, x, a, dr, weight)
        xp = _exp_update(x, c0, dt)
        dr1, dd1 = env(k + 1)
        ap = ode_amplitude(p, xp[0], xp[1], dr1["Pi"], dd1, a)
        c1 = ode_rates(p, xp, ap, dr1, weight)
        x = _exp_update(x, _avg(c0, c1), dt)
        dr = dr1
        a = ode_amplitude(p, x[0], x[1], dr["Pi"], dd1, ap)
        cmax = np.maximum(cmax, cobb_deg(a))
        if probe_step is not None and k + 1 == probe_step:
            probe = cobb_deg(a)
        rec(k + 1)
    out = {"t": tgrid, "final": {"cobb_deg": cobb_deg(a), "cobb_max_deg": cmax, "cobb_probe_deg": probe, "a": a,
                                 **dict(zip(STATE, x))}}
    if record:
        out.update(hist)
        out["cobb_deg"] = cobb_deg(hist["a"])
    return out
