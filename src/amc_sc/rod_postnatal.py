"""M20: the M4 mechanochemical rod extended to three dimensions, postnatal growth, gravity and a reflex loop.

PARAMETERS ARE NOT FITTED TO DATA; outputs are dimensionless model predictions (see CHANGELOG_m20.md).

Time.  Developmental time theta (weeks): theta = gestational week before birth (the M4 clock, 8 to 40); after birth
d theta / d age = g(age) / g_fetal with g = d ln L / d age from the CDC median length / stature and
g_fetal = ln(length_ratio) / 32 weeks (M4).  Every kinetic rate of M4 runs on theta (assumption A-clock).

Slow-scale closure of the reflex loop (rod_feedback): the loop acts without delay as stiffness (1 + G) B with
intrinsic strain (kappa0 + G kappa_set) / (1 + G); the fast-scale stability (gain, delay) is evaluated along the
run through k_min and the critical delay D_c.

With sag_on = 0, Pi_G_adult = 0, G_fb = 0 and postnatal = False `simulate` reproduces rod_kinetics.simulate.
"""
from __future__ import annotations

import json

import numpy as np
import pandas as pd
import yaml

from . import EXTERNAL, PROCESSED, RAW, REPO_ROOT, fetch
from . import rod3d as r3
from . import rod_feedback as rf
from . import rod_kinetics as rk
from . import rod_model as rm

CONFIG_PATH = REPO_ROOT / "configs" / "m20_rod3d_params.yaml"
GROWTH_PATH = PROCESSED / "m20_growth_curve.parquet"
CDC_FILES = {"m20/cdc_lenageinf.csv": "https://www.cdc.gov/growthcharts/data/zscore/lenageinf.csv",
             "m20/cdc_statage.csv": "https://www.cdc.gov/growthcharts/data/zscore/statage.csv"}
GENOTYPE_DEFAULTS = {**rk.GENOTYPE_DEFAULTS, "fb_factor": 1.0}
WEEKS_PER_YEAR = 365.25 / 7.0
EXTRA_COLUMNS = ["age_years", "u_up", "Pi_G", "G_t", "curve_pos_deg", "curve_neg_deg", "double_curve",
                 "axial_rot_max_deg", "sag_range_deg", "kappa3_max", "k_min", "D_c"]
TS_COLUMNS = rk.TS_COLUMNS + EXTRA_COLUMNS
REGIMES = ["out_of_range", "feedback_instability", "homeostatic", "fusion", "double_curve_no_fusion",
           "single_curve_no_fusion"]


# --------------------------------------------------------------------------------------------
# Growth curve (CDC 2000 growth charts, median)
# --------------------------------------------------------------------------------------------
def cdc_path(name):
    """Cached CDC file; verified against the M20 manifest entries, fetched through the adapter if absent."""
    path = EXTERNAL / name
    ent = RAW / "MANIFEST_m20_entries.json"
    entries = json.loads(ent.read_text()) if ent.exists() else json.loads(fetch.MANIFEST.read_text())
    if path.exists() and name in entries and entries[name]["sha256"] == fetch.sha256_file(path):
        return path
    return fetch.fetch(CDC_FILES[name], name)


def build_growth_table():
    """Both sex codes: age (months), joined median length (cm), ln L / L(0), fractional growth rate, velocity.

    Length-for-age is used up to 24 months and stature-for-age from 24 months; the two are joined through the
    logarithmic increments, so the length / stature offset at 24 months does not enter."""
    ln_ = pd.read_csv(cdc_path("m20/cdc_lenageinf.csv"))
    st_ = pd.read_csv(cdc_path("m20/cdc_statage.csv"))
    for d in (ln_, st_):
        for c in ("Sex", "Agemos", "M"):
            d[c] = pd.to_numeric(d[c], errors="coerce")
    out = []
    for sex in (1, 2):
        a = ln_[ln_.Sex == sex].dropna(subset=["Agemos", "M"]).sort_values("Agemos")
        b = st_[st_.Sex == sex].dropna(subset=["Agemos", "M"]).sort_values("Agemos")
        la24 = float(np.interp(24.0, a.Agemos, np.log(a.M)))
        a = a[a.Agemos < 24.0]
        age = np.concatenate([a.Agemos.values, b.Agemos.values])
        lnl = np.concatenate([np.log(a.M.values), la24 + np.log(b.M.values) - np.log(b.M.values[0])])
        lnl_rel = lnl - lnl[0]
        g = np.gradient(lnl, age / 12.0)
        out.append(pd.DataFrame({"sex_code": sex, "age_months": age, "L_joined_cm": np.exp(lnl), "lnL_rel": lnl_rel,
                                 "g_frac_per_year": g, "velocity_cm_per_year": g * np.exp(lnl),
                                 "source_table": ["lenageinf"] * len(a) + ["statage"] * len(b)}))
    return pd.concat(out, ignore_index=True)


def growth_arrays(sex=2, table=None):
    """(age_years, lnL_rel) of one sex code; lnL_rel made strictly increasing (ties broken by 1e-12 steps)."""
    t = build_growth_table() if table is None else table
    t = t[t.sex_code == sex]
    age = t.age_months.values / 12.0
    lnl = np.maximum.accumulate(t.lnL_rel.values) + 1e-12 * np.arange(len(t))
    return age, lnl


# --------------------------------------------------------------------------------------------
# Configuration
# --------------------------------------------------------------------------------------------
def load_config(path=None):
    return yaml.safe_load(open(path or CONFIG_PATH).read())


def base_params(cfg=None, growth=None, **overrides):
    """Flat parameter dict: M4 parameters (from the M4 configuration), M20 parameters, growth arrays, derived."""
    cfg = cfg or load_config()
    p = {k: v["value"] for k, v in rk.load_config()["parameters"].items() if v["value"] != "derived"}
    p.update({k: v["value"] for k, v in cfg["parameters"].items()})
    p.update(overrides)
    p = rk.derive(p)
    age, lnl = growth if growth is not None else growth_arrays(int(p["growth_sex_code"]))
    p["growth_age"], p["growth_lnl"] = np.asarray(age), np.asarray(lnl)
    return p


def postnatal_grid(p, dtheta=None):
    """Developmental times and ages of the postnatal steps (equal steps in theta, last one at age_end)."""
    dth = float(dtheta or p["dtheta_post"])
    lnl_end = float(np.interp(p["age_end_years"], p["growth_age"], p["growth_lnl"]))
    total = lnl_end / p["g_axial"]
    n = int(np.ceil(total / dth - 1e-9))
    theta = p["T_gest_weeks"] + total * np.arange(1, n + 1) / n
    age = np.interp((theta - p["T_gest_weeks"]) * p["g_axial"], p["growth_lnl"], p["growth_age"])
    age[-1] = p["age_end_years"]
    return theta, age


# --------------------------------------------------------------------------------------------
# Drive, problem, kinetics
# --------------------------------------------------------------------------------------------
def drive(p, g, ctrl, theta, age, N):
    """M4 drive at developmental time theta plus the postnatal quantities (age = None before birth)."""
    d = rk.drive(p, g, ctrl, theta)
    if age is None:
        u, lrel = 0.0, 0.0
    else:
        u = 1.0 / (1.0 + np.exp(-(age - p["a_up_years"]) / p["w_up_years"]))
        lrel = float(np.exp(np.interp(age, p["growth_age"], p["growth_lnl"])
                            - np.interp(p["age_end_years"], p["growth_age"], p["growth_lnl"])))
    d["age"] = np.nan if age is None else float(age)
    d["u_up"] = float(u)
    d["Pi_G"] = float(p["Pi_G_adult"] * lrel * u * d["lam_rel"] ** 2)
    d["G_t"] = float(p["G_fb"] * g["fb_factor"] * u)
    d["kprog"] = (r3.sagittal_profile(N, p["sag_pre_deg"], p["sag_post_deg"], u) if p["sag_on"]
                  else np.zeros((N + 1, 3)))
    d["rprog"] = r3.programmed_centerline(d["kprog"]) if p["sag_on"] else None
    return d


def rod_problems(p, g, y, d, N):
    """(closed-loop problem solved on the slow scale, passive problem) for kinetic state y and drive d."""
    passive = rk.rod_problem(p, g, y, d, N)
    fd = None
    if d["Pi_G"] > 0.0:
        fd = r3.gravity_load(N, rm.PI2 * d["Pi_G"], p["f_top"])
    if p["sag_on"]:                                     # foundation anchored to the programmed centreline
        fd = np.zeros((N + 1, 3)) if fd is None else fd
        fd[:, 1] += np.broadcast_to(passive.kf, (N + 1,)) * d["rprog"][:, 1]
    passive.f_dead = fd
    if p["sag_on"] and p["sag_balanced"]:               # muscle resultant passes through the programmed centreline
        passive.c_musc[:, 1] += passive.P * d["rprog"][:, 1]
    return r3.closed_loop(passive, d["G_t"], d["kprog"]), passive


def mechanics(p, x, cl, passive, y, d):
    """Fields for the kinetics: total curvature, axial force, PASSIVE elastic moment, deviation from the programme."""
    mf = rm.mechanics_fields(x, cl)
    kappa = mf["kappa"]
    Bp = passive.E1[:, None] * np.array([1.0, passive.rho2, passive.rho3])
    return {"kappa": kappa, "N3": mf["N3"], "m_el_norm": np.linalg.norm(Bp * (kappa - y.k0), axis=1),
            "kappa_norm": np.linalg.norm(kappa - d["kprog"], axis=1), "ell": mf["ell"]}


def coefficients(p, g, y, d, mech, kinetics=True):
    c = rk.coefficients(p, g, y, d, mech)
    if not kinetics:
        c = rk._freeze(c)
    c["kprog"] = d["kprog"]
    return c


def advance(p, y, c, dt, N):
    """rod_kinetics.advance plus the pull of the intrinsic strain towards the programmed profile:
    d kappa0/dt = [eta (kappa - kappa0) - gamma_0 (kappa0 - kappa_prog)] / tau_HV (exact for frozen coefficients)."""
    y2 = rk.advance(p, y, c, dt, N)
    r_hv = (p["eta_HV"] + p["gamma_0"]) / p["tau_HV_weeks"]
    k_inf = (p["eta_HV"] * c["kappa"] + p["gamma_0"] * c["kprog"]) / (p["eta_HV"] + p["gamma_0"])
    if p.get("fusion_locks"):                           # variant: fused levels stop remodelling their shape
        y2.k0 = k_inf + (y.k0 - k_inf) * np.exp(-r_hv * dt * (1.0 - y.phi))[:, None]
    else:
        y2.k0 = y2.k0 + p["gamma_0"] / (p["eta_HV"] + p["gamma_0"]) * c["kprog"] * (1.0 - np.exp(-r_hv * dt))
    return y2


def k_min_of(x, cl, G, shift=0.05):
    """Smallest generalized eigenvalue of the passive tangent stiffness (shift-invert Arnoldi; dense fallback)."""
    try:
        return rf.kmin_arnoldi(x, cl, G, shift)[0]
    except Exception:                                   # ARPACK did not converge: dense generalized eigenproblem
        return rf.kmin_dense(x, cl, G)[0]


def load_ratio(prob):
    """Load ratio used to limit the homotopy sub-steps: (end load + total weight) / uniform-column threshold."""
    w = 0.0 if prob.f_dead is None else float(-prob.f_dead[:, 2].sum() / prob.N)
    Em = float(prob.E1.mean())
    kf = float(np.mean(prob.kf))
    n = np.arange(1, 41, dtype=float)
    return ((1.0 - prob.chi) * prob.P + w) / float((Em * n ** 2 * rm.PI2 + kf / (n ** 2 * rm.PI2)).min())


# --------------------------------------------------------------------------------------------
# Simulation
# --------------------------------------------------------------------------------------------
def simulate(p, mods=None, ctrl=None, dt=None, N=None, dtheta=None, postnatal=True, fields=False, kinetics=True,
             track_kmin=True):
    """Integrate from t_start (gestational week 8) to term and, with postnatal=True, on to age_end_years.

    Returns {"ts", "final", "status"} as rod_kinetics.simulate, with the extra columns EXTRA_COLUMNS; "t_weeks"
    is the developmental time theta.
    """
    g = {**GENOTYPE_DEFAULTS, **(mods or {})}
    ctrl = ctrl or rk.Control()
    N = int(N or p["N_s"])
    dt = float(dt or p["dt_weeks"])
    t0, T = p["t_start_weeks"], p["T_gest_weeks"]
    n_pre = int(round((T - t0) / dt))
    assert abs(n_pre * dt - (T - t0)) < 1e-9, "dt must divide the prenatal interval"
    theta = t0 + dt * np.arange(n_pre + 1)
    ages = [None] * (n_pre + 1)
    if postnatal:
        th_post, age_post = postnatal_grid(p, dtheta)
        theta = np.concatenate([theta, th_post])
        ages = ages + list(age_post)
    nsteps = len(theta) - 1
    tol, max_turn = p["newton_tol"], p["max_turn"]
    defs = p.get("_defs", {"cobb_threshold_deg": 10.0, "cobb_threshold_secondary_deg": 20.0,
                           "reversal_threshold_deg": 1.0})

    d = drive(p, g, ctrl, t0, None, N)
    y = rk.initial_state(p, g, N)
    y.k0 = d["kprog"].copy()
    cl, passive = rod_problems(p, g, y, d, N)
    if p["sag_on"]:
        flat = cl.with_(kappa0=np.zeros((N + 1, 3)), f_dead=None)
        x, info0 = rm.solve(flat, rm.RodState.straight(N, flat.P), tol=tol)
        ref_sign = rm.jacobian_det_sign(x, flat)
        x, inf = rm.track(flat, cl, x, ref_sign=ref_sign, tol=tol, max_turn=max_turn, n_init=8)
        if not inf["converged"]:
            raise rm.NewtonFailure("initial programmed shape not reached")
        info0 = {"residual": inf["residual"], "iterations": info0["iterations"] + inf["newton_iterations"]}
    else:
        x, info0 = rm.solve(cl, rm.RodState.straight(N, cl.P), tol=tol)
        ref_sign = rm.jacobian_det_sign(x, cl)
    ts = {k: np.full(nsteps + 1, np.nan) for k in TS_COLUMNS}
    status = {"terminated": False, "t_terminated": np.nan, "reason": "", "flags": 0,
              "max_residual": info0["residual"], "newton_iterations": info0["iterations"]}

    def record(k, t, y, d, x, cl, passive, nsub, last):
        mech = mechanics(p, x, cl, passive, y, d)
        pc, _ = rk.critical_number(p, g, y, d)
        cs = r3.curve_summary(r3.coronal_angles_ext(x), defs["cobb_threshold_deg"],
                              defs["cobb_threshold_secondary_deg"], defs["reversal_threshold_deg"])
        d3 = r3.descriptors_3d(x)
        kmin = dc = np.nan
        if track_kmin and (d["G_t"] > 0.0 or last):
            kmin = k_min_of(x, cl, d["G_t"], p["kmin_shift"])
            dc = rf.critical_delay(kmin, d["G_t"]) if d["G_t"] > 0.0 else np.inf
        vals = (t, rm.cobb_angle(x), d["Pi_F_act"], d["Pi_ax"], d["Pi_M"], d["M"], d["a_nmj"],
                float(g["E_scale"] * y.E.mean()), float(g["E_scale"] * y.E.min()), d["kbar_eff"], pc,
                d["Pi_ax"] / pc if pc > 0 else np.inf, y.H.max(), y.V.min(), y.phi.max(), y.phi.mean(),
                mech["kappa_norm"].max(), 1.0 - x.r[-1, 2], rm.count_half_waves(x.r[:, 0]), nsub,
                ctrl.get("u_bleb", t), ctrl.get("u_sirna", t), ctrl.get("u_gamma", t),
                d["age"], d["u_up"], d["Pi_G"], d["G_t"], cs["curve_pos_deg"], cs["curve_neg_deg"],
                float(cs["double_curve"]), d3["axial_rot_max_deg"], d3["sag_range_deg"],
                float(np.abs(mech["kappa"][:, 2]).max()), kmin, dc)
        for name, v in zip(TS_COLUMNS, vals):
            ts[name][k] = v
        return mech

    def follow(prob_a, prob_b, x):
        n_init = int(min(512, np.ceil(abs(load_ratio(prob_b) - load_ratio(prob_a)) / 0.02 + 1e-12))) or 1
        xn, info = rm.track(prob_a, prob_b, x, ref_sign=ref_sign, tol=tol, max_turn=max_turn, n_init=n_init)
        status["newton_iterations"] += info["newton_iterations"]
        if info["converged"]:
            status["max_residual"] = max(status["max_residual"], info["residual"])
            status["flags"] += bool(info["flag"])
        return xn, info

    mech = record(0, t0, y, d, x, cl, passive, 1, nsteps == 0)
    k_last = 0
    for k in range(nsteps):
        t1, a1 = theta[k + 1], ages[k + 1]
        h = t1 - theta[k]
        c0 = coefficients(p, g, y, d, mech, kinetics)
        y_pred = advance(p, y, c0, h, N)
        d1 = drive(p, g, ctrl, t1, a1, N)
        cl_pred, pas_pred = rod_problems(p, g, y_pred, d1, N)
        x_pred, info = follow(cl, cl_pred, x)
        if not info["converged"]:
            status.update(terminated=True, t_terminated=t1, reason="equilibrium path lost (predictor)")
            break
        c1 = coefficients(p, g, y_pred, d1, mechanics(p, x_pred, cl_pred, pas_pred, y_pred, d1), kinetics)
        y_new = advance(p, y, rk.average(c0, c1), h, N)
        cl_new, pas_new = rod_problems(p, g, y_new, d1, N)
        x_new, info = follow(cl_pred, cl_new, x_pred)
        if not info["converged"]:
            status.update(terminated=True, t_terminated=t1, reason="equilibrium path lost (corrector)")
            break
        y, d, cl, passive, x = y_new, d1, cl_new, pas_new, x_new
        mech = record(k + 1, t1, y, d, x, cl, passive, info["substeps"], k + 1 == nsteps)
        k_last = k + 1
        if ts["cobb_deg"][k_last] > p["cobb_cap_deg"]:
            status.update(terminated=True, t_terminated=t1, reason="Cobb angle above cobb_cap_deg")
            break
    if k_last < nsteps:                                    # freeze the last valid state (not classified)
        for name in TS_COLUMNS:
            if name not in ("t_weeks", "age_years"):
                ts[name][k_last + 1:] = ts[name][k_last]
    ts["t_weeks"] = theta.copy()
    ts["age_years"] = np.array([np.nan if a is None else a for a in ages], dtype=float)
    final = {name: float(ts[name][-1]) for name in TS_COLUMNS if name != "t_weeks"}
    final.update(r3.curve_summary(r3.coronal_angles_ext(x), defs["cobb_threshold_deg"],
                                  defs["cobb_threshold_secondary_deg"], defs["reversal_threshold_deg"]))
    final["cobb_max_deg"] = float(np.nanmax(ts["cobb_deg"]))
    final["Pi_F_nominal"] = p["Pi_F_WT"] * g["a_nmj"] * g["beta"]
    final["phi_integral"] = float(np.trapezoid(y.phi, dx=1.0 / N))
    final["cobb_term_deg"] = float(ts["cobb_deg"][n_pre])
    final["phi_term"] = float(ts["phi_max"][n_pre])
    rec = slice(0, k_last + 1)
    dc = ts["D_c"][rec]
    ok = np.isfinite(dc) | np.isinf(dc)
    final["Dc_min"] = float(np.nanmin(dc)) if np.any(~np.isnan(dc)) else np.inf
    final["age_Dc_min"] = float(ts["age_years"][rec][np.nanargmin(dc)]) if np.any(~np.isnan(dc)) else np.nan
    above = np.nonzero(ts["cobb_deg"][rec] >= defs["cobb_threshold_deg"])[0]
    final["theta_cobb10"] = float(theta[above[0]]) if len(above) else np.nan
    final["age_cobb10"] = float(ts["age_years"][above[0]]) if len(above) else np.nan
    if postnatal:
        post = slice(n_pre + 1, nsteps + 1)
        final["cobb_age10_deg"] = float(np.interp(10.0, ts["age_years"][post], ts["cobb_deg"][post]))
    out = {"ts": ts, "final": final, "status": status, "n_pre": n_pre}
    if fields:
        out["fields"] = {"s": np.linspace(0, 1, N + 1), "x": x.r[:, 0].copy(), "y": x.r[:, 1].copy(),
                         "z": x.r[:, 2].copy(), "Pi_E": g["E_scale"] * y.E, "kappa0": y.k0.copy(),
                         "kappa": mech["kappa"].copy(), "H": y.H.copy(), "V": y.V.copy(), "phi": y.phi.copy(),
                         "theta_coronal_deg": np.degrees(r3.coronal_angles_ext(x)),
                         "axial_rot_deg": r3.axial_rotation_deg(x)}
        out["rod_state"], out["kin_state"], out["problem"], out["passive"], out["drive"] = x, y, cl, passive, d
    return out


# --------------------------------------------------------------------------------------------
# Classification
# --------------------------------------------------------------------------------------------
def feedback_unstable(final, D):
    """True if the reflex loop with delay D (units t_v) is unstable at some recorded age of the run."""
    return bool(D > 0.0 and D >= final["Dc_min"])


def classify(final, terminated, D=0.0, defs=None):
    """Regime at the end of the run for loop delay D, in the order fixed in CHANGELOG_m20.md section 1.4."""
    cobb_thr = 10.0 if defs is None else defs["cobb_threshold_deg"]
    fus_thr = 0.05 if defs is None else defs["fusion_threshold"]
    if feedback_unstable(final, D):
        return "feedback_instability"
    if terminated:
        return "out_of_range"
    if final["cobb_deg"] < cobb_thr and final["phi_max"] < fus_thr:
        return "homeostatic"
    if final["phi_max"] >= fus_thr:
        return "fusion"
    return "double_curve_no_fusion" if final["double_curve"] else "single_curve_no_fusion"


def double_curve_without_fusion(final, terminated, D=0.0, defs=None, secondary=False):
    """Primary indicator of the pre-registered question."""
    fus_thr = 0.05 if defs is None else defs["fusion_threshold"]
    key = "double_curve_secondary" if secondary else "double_curve"
    return bool((not terminated) and (not feedback_unstable(final, D)) and final[key] and final["phi_max"] < fus_thr)
