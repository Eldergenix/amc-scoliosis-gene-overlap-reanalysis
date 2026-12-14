"""Track M4: mechanochemical kinetics coupled to quasi-static rod equilibria (blueprint 5.3 - 5.5).

State fields on the N+1 rod nodes: stiffness E = Pi_E / E_scale, intrinsic Darboux vector kappa0 (3),
Hif3a H, Vegf V and the fusion indicator phi.  At every time the rod is in equilibrium under the loads
implied by the state (rod_model.track follows the stable branch); the kinetics advance by a Heun-type
predictor-corrector in which every linear (stiff) part is integrated exactly:

    E      linear relaxation with frozen coefficients  -> exponential update, stays inside [E_min, E_max]
    kappa0 linear relaxation towards eta/(eta+gamma_0) kappa -> exponential update
    H, V   reaction-diffusion, exact matrix exponential of (D Laplacian - gamma) in the eigenbasis of the
           no-flux Laplacian (non-negative kernel), source averaged over the step
    phi    (1 - phi) decays exponentially -> phi non-decreasing and inside [0, 1]

The corrector uses the average of the coefficients at t_k and at the predicted state at t_k+1, which makes
the scheme second order in the time step (checked in results/m4/convergence.json).

Modelling conventions (all logged in CHANGELOG_m4.md):
  * quantities are relative to the AGE-MATCHED wild type, whose steady state is Pi_E = 1 by normalization;
  * isometric scaling: muscle force ~ L^2, EI ~ L^4, foundation modulus constant, so growth L(t) drops out
    of the mechanical groups except through the relative length of growth mutants and the diffusion scale;
  * cyclic movement strain is proportional to the delivered active force a_NMJ beta (1 - u) freq_kick(t),
    so that Pi_M = Pi_M_WT * Pi_F,active / Pi_F_WT (the blueprint has a_NMJ freq_kick only);
  * outputs are dimensionless model predictions, not measurements.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path

import numpy as np
import yaml

from . import REPO_ROOT
from . import rod_model as rm

CONFIG_PATH = REPO_ROOT / "configs" / "m4_rod_params.yaml"
GENOTYPE_DEFAULTS = {"a_nmj": 1.0, "a_gamma": 1.0, "beta": 1.0, "K_piezo_factor": 1.0, "theta_ecm": 1.0,
                     "E_scale": 1.0, "kbar_factor": 1.0, "delta_factor": 1.0, "growth_factor": 1.0, "H_basal": 0.0}
REGIMES = ["out_of_range", "homeostatic", "hypotonic_collapse", "hypercontractile_fusion", "double_curve", "single_curve"]


# --------------------------------------------------------------------------------------------
# Configuration
# --------------------------------------------------------------------------------------------
def load_config(path: Path | str | None = None) -> dict:
    return yaml.safe_load(Path(path or CONFIG_PATH).read_text())


def derive(p: dict) -> dict:
    """Add the derived constants to a flat parameter dict (returns a new dict)."""
    p = dict(p)
    M_wt = hill(p["Pi_M_WT"], p["n_P"])
    p["M_WT"] = M_wt
    p["k_ecm"] = p["gamma_deg"] * (1.0 - M_wt) * (1.0 - p["E_min"]) / (M_wt / (p["K_V_oss"] + 1.0) * (p["E_max"] - 1.0))
    p["g_axial"] = np.log(p["length_ratio"]) / (p["T_gest_weeks"] - p["t_start_weeks"])
    p["D_H"] = p["ell_H"] ** 2 * p["gamma_H"]
    p["D_V"] = p["ell_V"] ** 2 * p["gamma_V"]
    p["c_bend"] = 4.0 / (rm.PI2 * p["slenderness"])
    return p


def base_params(cfg: dict | None = None, **overrides) -> dict:
    """Flat {name: value} dict of the model parameters with derived constants; overrides applied first."""
    cfg = cfg or load_config()
    p = {k: v["value"] for k, v in cfg["parameters"].items() if v["value"] != "derived"}
    p.update(overrides)
    return derive(p)


def genotype_mods(cfg: dict, name: str) -> dict:
    return dict(cfg["genotypes"][name]["mods"])


def hill(x, n):
    xn = np.asarray(x, dtype=float) ** n
    return xn / (1.0 + xn)


def sigmoid(z):
    return 1.0 / (1.0 + np.exp(-np.clip(z, -60.0, 60.0)))


# --------------------------------------------------------------------------------------------
# Controls
# --------------------------------------------------------------------------------------------
@dataclass
class Schedule:
    """Piecewise-linear dose schedule through (knot_times, knot_values); zero outside the knots."""
    knot_times: np.ndarray
    knot_values: np.ndarray

    def __call__(self, t):
        return float(np.interp(t, self.knot_times, self.knot_values, left=0.0, right=0.0))


@dataclass
class Control:
    """u_bleb: myosin inhibition; u_sirna: Hif3a-axis inhibition; u_gamma: rescue of the fetal gamma-AChR."""
    u_bleb: object = None
    u_sirna: object = None
    u_gamma: object = None

    def get(self, name, t):
        f = getattr(self, name)
        return 0.0 if f is None else float(f(t))


def knot_schedule(p, values):
    return Schedule(np.linspace(p["t_start_weeks"], p["T_gest_weeks"], len(values)), np.asarray(values, dtype=float))


def window_schedule(t_on, t_off, dose):
    """Constant dose on [t_on, t_off), zero elsewhere (used for the window-closure benchmark)."""
    return lambda t: dose if (t_on <= t < t_off) else 0.0


# --------------------------------------------------------------------------------------------
# Reaction-diffusion operator (no-flux ends)
# --------------------------------------------------------------------------------------------
@lru_cache(maxsize=8)
def neumann_laplacian(N):
    """Symmetric conservative second-difference matrix on N+1 nodes with zero-flux ends, and its eigen-system."""
    h = 1.0 / N
    L = np.zeros((N + 1, N + 1))
    i = np.arange(N)
    L[i, i] -= 1.0
    L[i + 1, i + 1] -= 1.0
    L[i, i + 1] += 1.0
    L[i + 1, i] += 1.0
    L /= h ** 2
    mu, Phi = np.linalg.eigh(L)
    mu[-1] = 0.0                                   # the constant mode: exactly conserved
    return L, mu, Phi


def reaction_diffusion_step(u, source, D, gamma, dt, N):
    """Exact solution over dt of u_t = D u_ss - gamma u + source with source frozen; clipped at 0 (round-off)."""
    _, mu, Phi = neumann_laplacian(N)
    lam = D * mu - gamma
    e = np.exp(lam * dt)
    with np.errstate(divide="ignore", invalid="ignore"):
        phi1 = np.where(np.abs(lam) > 1e-14, (e - 1.0) / np.where(lam == 0, 1.0, lam), dt)
    out = Phi @ (e * (Phi.T @ u) + phi1 * (Phi.T @ source))
    return np.maximum(out, 0.0)


# --------------------------------------------------------------------------------------------
# Kinetic state and one-step update
# --------------------------------------------------------------------------------------------
@dataclass
class KinState:
    E: np.ndarray
    k0: np.ndarray
    H: np.ndarray
    V: np.ndarray
    phi: np.ndarray

    def copy(self):
        return KinState(self.E.copy(), self.k0.copy(), self.H.copy(), self.V.copy(), self.phi.copy())


def initial_state(p, g, N):
    H0 = g["H_basal"] + p["H_basal"]
    V0 = 1.0 / (1.0 + (H0 / p["K_H"]) ** p["m_V"])
    return KinState(E=np.ones(N + 1), k0=np.zeros((N + 1, 3)), H=np.full(N + 1, H0), V=np.full(N + 1, V0),
                    phi=np.zeros(N + 1))


def drive(p, g, ctrl, t):
    """Time-dependent scalars: activation, loads and mechanotransduction at gestational week t."""
    t0, T = p["t_start_weeks"], p["T_gest_weeks"]
    kick = 1.0 - np.exp(-(t - t0) / p["tau_kick_weeks"])
    fetal = 1.0 if t < p["t_switch_weeks"] else 0.0               # fetal gamma-AChR in use
    a_gam = g["a_nmj"] * g["a_gamma"]
    a_gam = a_gam + ctrl.get("u_gamma", t) * (g["a_nmj"] - a_gam)  # gamma-specific rescue acts on the fetal form only
    a = fetal * a_gam + (1.0 - fetal) * g["a_nmj"]
    f_act = a * g["beta"] * (1.0 - ctrl.get("u_bleb", t)) * kick
    lam_rel = np.exp((g["growth_factor"] - 1.0) * p["g_axial"] * (t - t0))      # L / L_WT at the same age
    Pi_act = p["Pi_F_WT"] * f_act
    Pi_M = p["Pi_M_WT"] * f_act / g["K_piezo_factor"]
    diff_scale = np.exp(2.0 * p["g_axial"] * ((T - t0) - g["growth_factor"] * (t - t0)))   # (L_WT(T) / L(t))^2
    return {"t": t, "a_nmj": a, "f_act": f_act, "Pi_F_act": Pi_act * lam_rel ** 2,
            "Pi_ax": (p["Pi_pass"] + Pi_act) * lam_rel ** 2, "Pi_M": Pi_M, "M": float(hill(Pi_M, p["n_P"])),
            "lam_rel": lam_rel, "kbar_eff": p["kbar"] * g["kbar_factor"] * lam_rel ** 4,
            "Pi_delta": p["Pi_delta_WT"] * g["delta_factor"], "u_sirna": ctrl.get("u_sirna", t),
            "diff_scale": diff_scale}


def rod_problem(p, g, y, d, N):
    """Equilibrium problem implied by the kinetic state y and the drive d."""
    s = np.linspace(0.0, 1.0, N + 1)
    E1 = g["E_scale"] * y.E
    Eref = float(E1.mean()) if p["foundation_tracks_stiffness"] else 1.0
    P = rm.PI2 * d["Pi_ax"]
    cm = np.zeros((N + 1, 3))
    cm[:, 0] = p["h_arm"] * (1.0 - p["h_gradient"] * (s - 0.5)) / d["lam_rel"] * P * d["Pi_delta"]
    return rm.RodProblem(N=N, E1=E1, kappa0=y.k0, c_act=np.zeros((N + 1, 3)), P=P, chi=p["chi"],
                         kf=np.full(N + 1, rm.PI4 * d["kbar_eff"] * Eref), rho2=p["rho2"], rho3=p["rho3"],
                         c_musc=cm, inv_s0=(1.0 / p["s0_shortening"] if np.isfinite(p["s0_shortening"]) else 0.0))


def critical_number(p, g, y, d):
    """Instantaneous analytic threshold Pi_crit = min_n (<Pi_E> n^2 + k / n^2) of the current column, and its mode."""
    Em = float(g["E_scale"] * y.E.mean())
    if p["foundation_tracks_stiffness"]:
        fac, n = rm.analytic_min_factor(d["kbar_eff"])
        return Em * fac, n
    n = np.arange(1, 41, dtype=float)
    v = Em * n ** 2 + d["kbar_eff"] / n ** 2
    return float(v.min()), int(n[np.argmin(v)])


def coefficients(p, g, y, d, mech):
    """Rates and sources of the kinetic equations for state y, drive d and mechanical fields mech."""
    sigma = np.maximum(0.0, -mech["N3"] / rm.PI2 + p["c_bend"] * mech["m_el_norm"])
    hs = sigma ** p["m_H"]
    S_H = p["gamma_H"] * (hs / (p["K_sigma"] ** p["m_H"] + hs) + g["H_basal"] + p["H_basal"]) * (1.0 - d["u_sirna"])
    S_V = p["gamma_V"] / (1.0 + (y.H / p["K_H"]) ** p["m_V"])
    aE = p["k_ecm"] * g["theta_ecm"] * d["M"] * y.V / (p["K_V_oss"] + y.V)
    bE = p["gamma_deg"] * (1.0 - d["M"]) * np.ones_like(y.E)
    gphi = (sigmoid(p["beta_sig"] * (mech["kappa_norm"] - p["kappa_kink"]) / p["kappa_kink"])
            * sigmoid(p["beta_sig"] * (p["V_crit"] - y.V) / p["V_crit"]))
    return {"aE": aE, "bE": bE, "kappa": mech["kappa"], "S_H": S_H, "S_V": S_V, "gphi": gphi,
            "diff_scale": d["diff_scale"], "sigma": sigma}


def average(c1, c2):
    return {k: 0.5 * (c1[k] + c2[k]) for k in c1}


def advance(p, y, c, dt, N):
    """Exact update of every (linear) kinetic equation over dt with the coefficients c frozen."""
    rate = c["aE"] + c["bE"]
    safe = np.where(rate > 0.0, rate, 1.0)
    Einf = np.where(rate > 0.0, (c["aE"] * p["E_max"] + c["bE"] * p["E_min"]) / safe, y.E)
    E = Einf + (y.E - Einf) * np.exp(-rate * dt)
    r_hv = (p["eta_HV"] + p["gamma_0"]) / p["tau_HV_weeks"]
    k_inf = p["eta_HV"] / (p["eta_HV"] + p["gamma_0"]) * c["kappa"]
    k0 = k_inf + (y.k0 - k_inf) * np.exp(-r_hv * dt)
    H = reaction_diffusion_step(y.H, c["S_H"], p["D_H"] * c["diff_scale"], p["gamma_H"], dt, N)
    V = reaction_diffusion_step(y.V, c["S_V"], p["D_V"] * c["diff_scale"], p["gamma_V"], dt, N)
    phi = 1.0 - (1.0 - y.phi) * np.exp(-p["k_fuse"] * c["gphi"] * dt)
    return KinState(E=E, k0=k0, H=H, V=V, phi=phi)


# --------------------------------------------------------------------------------------------
# Simulation
# --------------------------------------------------------------------------------------------
TS_COLUMNS = ["t_weeks", "cobb_deg", "Pi_F_act", "Pi_ax", "Pi_M", "M", "a_nmj", "Pi_E_mean", "Pi_E_min", "kbar_eff",
              "Pi_crit", "load_ratio", "H_max", "V_min", "phi_max", "phi_mean", "kappa_max", "shortening",
              "half_waves", "substeps", "u_bleb", "u_sirna", "u_gamma"]


def simulate(p, mods=None, ctrl=None, dt=None, N=None, fields=False, kinetics=True):
    """Integrate the coupled model from t_start to T_gest.

    p        flat parameter dict from base_params()
    mods     genotype modifiers (see GENOTYPE_DEFAULTS)
    ctrl     Control with dose schedules
    kinetics False freezes E, H, V, phi (only the Hueter-Volkmann law runs) - used for verification

    Returns {"ts": {column: array}, "final": {...}, "status": {...}, and with fields=True "fields": {...}}.
    """
    g = {**GENOTYPE_DEFAULTS, **(mods or {})}
    ctrl = ctrl or Control()
    N = int(N or p["N_s"])
    dt = float(dt or p["dt_weeks"])
    t0, T = p["t_start_weeks"], p["T_gest_weeks"]
    nsteps = int(round((T - t0) / dt))
    assert abs(nsteps * dt - (T - t0)) < 1e-9, "dt must divide the simulated interval"
    y = initial_state(p, g, N)
    tol, max_turn = p["newton_tol"], p["max_turn"]

    d = drive(p, g, ctrl, t0)
    prob = rod_problem(p, g, y, d, N)
    x, info0 = rm.solve(prob, rm.RodState.straight(N, prob.P), tol=tol)
    ref_sign = rm.jacobian_det_sign(x, prob)
    ts = {k: np.full(nsteps + 1, np.nan) for k in TS_COLUMNS}
    status = {"terminated": False, "t_terminated": np.nan, "reason": "", "flags": 0, "max_residual": info0["residual"],
              "newton_iterations": info0["iterations"]}

    def record(k, t, y, d, x, prob, nsub):
        mech = rm.mechanics_fields(x, prob)
        pc, _ = critical_number(p, g, y, d)
        vals = (t, rm.cobb_angle(x), d["Pi_F_act"], d["Pi_ax"], d["Pi_M"], d["M"], d["a_nmj"],
                float(g["E_scale"] * y.E.mean()), float(g["E_scale"] * y.E.min()), d["kbar_eff"], pc,
                d["Pi_ax"] / pc if pc > 0 else np.inf, y.H.max(), y.V.min(), y.phi.max(), y.phi.mean(),
                mech["kappa_norm"].max(), 1.0 - x.r[-1, 2], rm.count_half_waves(x.r[:, 0]), nsub,
                ctrl.get("u_bleb", t), ctrl.get("u_sirna", t), ctrl.get("u_gamma", t))
        for name, v in zip(TS_COLUMNS, vals):
            ts[name][k] = v
        return mech

    def follow(prob_a, prob_b, x):
        # sub-steps limited to a change of 0.02 in the load ratio P / P_crit, so that the parity test of
        # rm.track cannot be fooled by two critical loads crossed at once
        n_init = int(min(512, np.ceil(abs(_ratio(prob_b) - _ratio(prob_a)) / 0.02 + 1e-12))) or 1
        xn, info = rm.track(prob_a, prob_b, x, ref_sign=ref_sign, tol=tol, max_turn=max_turn, n_init=n_init)
        status["newton_iterations"] += info["newton_iterations"]
        if info["converged"]:
            status["max_residual"] = max(status["max_residual"], info["residual"])
            status["flags"] += bool(info["flag"])
        return xn, info

    mech = record(0, t0, y, d, x, prob, 1)
    k_last = 0
    for k in range(nsteps):
        t1 = t0 + (k + 1) * dt
        c0 = coefficients(p, g, y, d, mech)
        if not kinetics:
            c0 = _freeze(c0)
        y_pred = advance(p, y, c0, dt, N)
        d1 = drive(p, g, ctrl, t1)
        prob_pred = rod_problem(p, g, y_pred, d1, N)
        x_pred, info = follow(prob, prob_pred, x)
        if not info["converged"]:
            status.update(terminated=True, t_terminated=t1, reason="equilibrium path lost (predictor)")
            break
        c1 = coefficients(p, g, y_pred, d1, rm.mechanics_fields(x_pred, prob_pred))
        if not kinetics:
            c1 = _freeze(c1)
        y_new = advance(p, y, average(c0, c1), dt, N)
        prob_new = rod_problem(p, g, y_new, d1, N)
        x_new, info = follow(prob_pred, prob_new, x_pred)
        if not info["converged"]:
            status.update(terminated=True, t_terminated=t1, reason="equilibrium path lost (corrector)")
            break
        y, d, prob, x = y_new, d1, prob_new, x_new
        mech = record(k + 1, t1, y, d, x, prob, info["substeps"])
        k_last = k + 1
        if ts["cobb_deg"][k_last] > p["cobb_cap_deg"]:
            status.update(terminated=True, t_terminated=t1, reason="Cobb angle above cobb_cap_deg")
            break
    if k_last < nsteps:                                    # freeze the last valid state
        for name in TS_COLUMNS:
            if name != "t_weeks":
                ts[name][k_last + 1:] = ts[name][k_last]
        ts["t_weeks"] = t0 + dt * np.arange(nsteps + 1)
    final = {name: float(ts[name][-1]) for name in TS_COLUMNS if name != "t_weeks"}
    final["cobb_max_deg"] = float(np.nanmax(ts["cobb_deg"]))
    # diagnostic for an undetected unstable branch: clearly supercritical load on a nearly straight column
    status["supercritical_straight_steps"] = int(np.sum((ts["load_ratio"] * (1.0 - ts["shortening"] / p["s0_shortening"]) > 1.2)
                                                        & (ts["cobb_deg"] < 5.0)))
    final["Pi_F_nominal"] = p["Pi_F_WT"] * g["a_nmj"] * g["beta"]
    final["phi_integral"] = float(np.trapezoid(y.phi, dx=1.0 / N))
    out = {"ts": ts, "final": final, "status": status}
    if fields:
        out["fields"] = {"s": np.linspace(0, 1, N + 1), "x": x.r[:, 0].copy(), "y": x.r[:, 1].copy(), "z": x.r[:, 2].copy(),
                         "Pi_E": g["E_scale"] * y.E, "kappa0": y.k0.copy(), "kappa": mech["kappa"].copy(), "H": y.H.copy(),
                         "V": y.V.copy(), "phi": y.phi.copy()}
        out["rod_state"], out["kin_state"], out["problem"] = x, y, prob
    return out


def _ratio(prob):
    """Load ratio P / P_crit of a problem from the analytic threshold of the uniform column with its mean stiffness."""
    Em = float(prob.E1.mean())
    kf = float(np.mean(prob.kf))
    n = np.arange(1, 41, dtype=float)
    return (1.0 - prob.chi) * prob.P / float((Em * n ** 2 * rm.PI2 + kf / (n ** 2 * rm.PI2)).min())


def _freeze(c):
    c = dict(c)
    c["aE"] = np.zeros_like(c["aE"])
    c["bE"] = np.zeros_like(c["bE"])
    c["gphi"] = np.zeros_like(c["gphi"])
    return c


def classify(final, rules=None, terminated=False):
    """Regime of a final state by the rule order fixed in the configuration.

    A run that was stopped early (Cobb angle above cobb_cap_deg, or equilibrium path lost at a limit point)
    has no end state at T_gest and is labelled `out_of_range` instead of being classified from its frozen,
    partial state.
    """
    if terminated:
        return "out_of_range"
    cobb_thr = 10.0 if rules is None else rules["cobb_threshold_deg"]
    fus_thr = 0.05 if rules is None else rules["fusion_threshold"]
    if final["cobb_deg"] < cobb_thr and final["phi_max"] < fus_thr:
        return "homeostatic"
    if final["Pi_M"] < 1.0:
        return "hypotonic_collapse"
    if final["phi_max"] >= fus_thr:
        return "hypercontractile_fusion"
    if final["half_waves"] >= 2:
        return "double_curve"
    return "single_curve"


def curve_pattern(final, cobb_thr=10.0):
    """Shape label independent of the regime: none (< 10 deg), C (one half wave), S (two), multi (three or more)."""
    if final["cobb_deg"] < cobb_thr:
        return "none"
    return {1: "C", 2: "S"}.get(int(final["half_waves"]), "multi")
