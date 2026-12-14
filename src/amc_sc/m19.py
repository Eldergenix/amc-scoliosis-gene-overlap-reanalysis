"""Step M19 runner: mathematics of the rod.  `run()` regenerates every file under results/m19/ offline.

Stages (all serial, deterministic, seed 42; no downloaded data is read):
  tipping     rate-induced tipping: thresholds of L0 / L1 / L1' / L2 on the grid fixed in CHANGELOG_m19.md
  control     Pontryagin analysis of M4 benchmark (a)
  stochastic  penetrance curves of the stochastic lumped model, analytic limits, full-rod spot check
  summary     predictions table, primary-test record

EVERY NUMBER WRITTEN HERE IS A PREDICTION OF A DIMENSIONLESS MODEL WHOSE PARAMETERS ARE MODELLING ASSUMPTIONS
(configs/m4_rod_params.yaml), NOT FITTED TO DATA.  No p-value is produced.
"""
from __future__ import annotations

import json
import sys

import numpy as np
import pandas as pd

from . import RESULTS, SEED
from . import rod_kinetics as rk
from . import rod_pontryagin as rpo
from . import rod_reduced as rr
from . import rod_stochastic as rs
from . import rod_tipping as rt

OUT = RESULTS / "m19"
DESIGN_UTC = "2026-11-30T14:09:15Z"
STAGES = ("tipping", "control", "stochastic", "summary")
QT = rr.DISCLAIMER
TOL_G1, TOL_G2, TOL_G3, EPS_MAX = 0.05, 0.15, 0.02, 0.07
FLOAT = "%.10g"

# part 3 grids (fixed in the design)
FORCES = [round(0.10 + 0.05 * i, 2) for i in range(47)]
SIGMA = {"A_force_multiplicative": (0.05, 0.1, 0.2, 0.3), "B_asymmetry_additive": (0.01, 0.02, 0.05, 0.1)}
N_PATHS, DT_SDE, TAU_C = 4000, 0.25, 1.0
CONV_FORCES = (0.4, 1.0, 1.6, 1.7, 1.8)
CONV_CASES = (("A_force_multiplicative", 0.1), ("B_asymmetry_additive", 0.05))
SPOT_FORCES, SPOT_PATHS = (1.5, 1.6, 1.7, 1.8), 200
KRAMERS_FORCES, KRAMERS_SIGMA = (1.6, 1.8, 1.9, 2.0), (0.1, 0.2, 0.3)


def _log(msg):
    print(f"[m19] {msg}", flush=True)


def _write_json(path, obj):
    path.write_text(json.dumps(obj, indent=2, sort_keys=True, default=float) + "\n")


def _csv(df, path):
    df.to_csv(path, index=False, float_format=FLOAT)


# --------------------------------------------------------------------------------------------
# Stage 1: rate-induced tipping
# --------------------------------------------------------------------------------------------
def tipping_tables(cfg, results):
    """Build the comparison table and the gate summary from the job results (list aligned with tipping_jobs)."""
    A = pd.DataFrame([r for r in results if r["kind"] == "A"])
    B = pd.DataFrame([r for r in results if r["kind"] == "B"])
    Adt = pd.DataFrame([r for r in results if r["kind"] == "A_dt"])
    p0 = rk.base_params(cfg)
    rows = []
    L2 = A[A.level == "L2"].set_index("tau_k")["Pi_c"]
    for s in rt.GRID_S:
        for tk in rt.GRID_TAU_K:
            g = A[(A.s == s) & (A.tau_k == tk)].set_index("level")["Pi_c"]
            ps = rt.scaled_params(cfg, s, tk)
            v0 = float(g["L0"])
            eps = rt.fast_time(ps) / rt.adaptation_time(ps, v0)
            rows.append({"quantity": "A_critical_force_at_fixed_rise_time", "s": s, "tau_k_weeks": tk, "Pi_F": np.nan,
                         "epsilon": eps, "rho": tk / rt.adaptation_time(ps, v0), "tau_E_weeks": rt.adaptation_time(ps, v0),
                         "value_L0_full_numeric": v0, "value_L1_amplitude_field": float(g["L1"]),
                         "value_L1p_amplitude_ode": float(g["L1p"]), "value_L2_asymptotic": float(L2[tk]),
                         "value_small_ratio_formula": rt.small_ratio_threshold(rt.scaled_params(cfg, 1.0, tk), tk),
                         "seen_before_design": bool(s == 1 and tk in (1.0, 8.0, 16.0))})
    LB = B[B.level == "L2"].set_index("Pi_F")["tau_c"]
    for s in rt.GRID_S_B:
        for f in rt.GRID_FORCE_B:
            g = B[(B.s == s) & (B.Pi_F == f)].set_index("level")
            ps = rt.scaled_params(cfg, s)
            rows.append({"quantity": "B_critical_rise_time_at_fixed_force", "s": s, "tau_k_weeks": np.nan, "Pi_F": f,
                         "epsilon": rt.fast_time(ps) / rt.adaptation_time(ps, f), "rho": np.nan,
                         "tau_E_weeks": rt.adaptation_time(ps, f),
                         "value_L0_full_numeric": float(g.loc["L0", "tau_c"]), "value_L1_amplitude_field": np.nan,
                         "value_L1p_amplitude_ode": float(g.loc["L1p", "tau_c"]), "value_L2_asymptotic": float(LB[f]),
                         "value_small_ratio_formula": np.nan, "seen_before_design": False})
    T = pd.DataFrame(rows)
    T["rel_err_L2_vs_L0"] = (T.value_L2_asymptotic - T.value_L0_full_numeric) / T.value_L0_full_numeric
    T["rel_err_L1p_vs_L0"] = (T.value_L1p_amplitude_ode - T.value_L0_full_numeric) / T.value_L0_full_numeric
    T["rel_err_L1_vs_L0"] = (T.value_L1_amplitude_field - T.value_L0_full_numeric) / T.value_L0_full_numeric
    T["in_regime_of_validity"] = T.epsilon <= EPS_MAX
    isA = T.quantity.str.startswith("A")
    T["tolerance_L2"] = np.where(isA, TOL_G1, TOL_G2)
    T["L2_within_tolerance"] = T.rel_err_L2_vs_L0.abs() <= T.tolerance_L2
    T["tolerance_L1p"] = np.where(isA, TOL_G3, np.nan)
    T["L1p_within_tolerance"] = np.where(isA, T.rel_err_L1p_vs_L0.abs() <= TOL_G3, True)
    isB = ~isA
    T["critical_rate_per_week_L0"] = np.where(isB, 1.0 / T.value_L0_full_numeric, np.nan)
    T["critical_rate_per_week_L2"] = np.where(isB, 1.0 / T.value_L2_asymptotic, np.nan)
    T["critical_ratio_rho_c_L0"] = np.where(isB, T.value_L0_full_numeric / T.tau_E_weeks, np.nan)
    T["critical_ratio_rho_c_L2"] = np.where(isB, T.value_L2_asymptotic / T.tau_E_weeks, np.nan)
    T["quantity_type"] = QT

    reg = T[T.in_regime_of_validity]
    out = T[~T.in_regime_of_validity]
    g1, g2 = reg[reg.quantity.str.startswith("A")], reg[reg.quantity.str.startswith("B")]
    g3 = T[isA]
    gate = {
        "design_logged_utc": DESIGN_UTC, "regime_of_validity": f"epsilon = tau_fast / tau_E <= {EPS_MAX}",
        "G1_asymptotic_vs_full_critical_force": {"tolerance": TOL_G1, "n_points": int(len(g1)),
                                                 "max_abs_rel_err": float(g1.rel_err_L2_vs_L0.abs().max()),
                                                 "passed": bool(g1.L2_within_tolerance.all())},
        "G2_asymptotic_vs_full_critical_rise_time": {"tolerance": TOL_G2, "n_points": int(len(g2)),
                                                     "n_not_bracketed": int(g2.value_L0_full_numeric.isna().sum() + g2.value_L2_asymptotic.isna().sum()),
                                                     "max_abs_rel_err": float(g2.rel_err_L2_vs_L0.abs().max()),
                                                     "passed": bool(g2.L2_within_tolerance.all())},
        "G3_amplitude_odes_vs_full_critical_force": {"tolerance": TOL_G3, "n_points": int(len(g3)),
                                                     "max_abs_rel_err": float(g3.rel_err_L1p_vs_L0.abs().max()),
                                                     "max_abs_rel_err_excluding_seen_points": float(g3[~g3.seen_before_design].rel_err_L1p_vs_L0.abs().max()),
                                                     "passed": bool(g3.L1p_within_tolerance.all())},
        "amplitude_field_model_L1_vs_full_max_abs_rel_err": float(g3.rel_err_L1_vs_L0.abs().max()),
        "outside_regime_reported_not_gated": {
            f"s_{int(s)}": {"epsilon_range": [float(d.epsilon.min()), float(d.epsilon.max())],
                            "critical_force_max_abs_rel_err_L2": float(d[d.quantity.str.startswith("A")].rel_err_L2_vs_L0.abs().max()),
                            "critical_rise_time_max_abs_rel_err_L2": (float(d[d.quantity.str.startswith("B")].rel_err_L2_vs_L0.abs().max())
                                                                      if d.quantity.str.startswith("B").any() else None)}
            for s, d in out.groupby("s")},
        "time_step_check_L0": [{"s": int(r.s), "tau_k_weeks": float(r.tau_k), "Pi_c_at_half_step": float(r.Pi_c),
                                "Pi_c_at_design_step": float(A[(A.level == "L0") & (A.s == r.s) & (A.tau_k == r.tau_k)].Pi_c.iloc[0])}
                               for r in Adt.itertuples()],
        "all_upper_edges_contiguous_on_scan": bool(A.contiguous_above.all()),
        "step_onset_threshold_Pi_c0_slow_limit": rt.step_onset_threshold(p0),
        "quantity_type": QT}
    gate["gate_passed"] = bool(all(gate[k]["passed"] for k in gate if k.startswith("G")))
    raw = A.assign(bracket_lo=A.bracket.str[0], bracket_hi=A.bracket.str[1]).drop(columns=["bracket", "kind"])
    return T, gate, raw, B.drop(columns=["kind"])


def stage_tipping(cfg):
    jobs = rt.tipping_jobs(cfg)
    results = []
    for i, kj in enumerate(jobs):
        results.append(rt.run_tipping_job(kj))
        if i % 12 == 0:
            _log(f"tipping job {i + 1} / {len(jobs)}")
    T, gate, raw, B = tipping_tables(cfg, results)
    # where would M4's homeostatic rule (also max fusion < 0.05) give another bracket?
    flags = []
    for r in raw[raw.level == "L0"].itertuples():
        ps = rt.scaled_params(cfg, r.s, r.tau_k)
        phi, cobb = rt.fusion_full(ps, r.bracket_lo, ps["dt_weeks"] / r.s)
        flags.append({"s": r.s, "tau_k_weeks": r.tau_k, "Pi_F_last_without_curve": r.bracket_lo, "cobb_T_deg": cobb,
                      "fusion_max": phi, "m4_homeostatic_rule_differs": bool(phi >= 0.05)})
    gate["grid_points_where_M4_homeostatic_rule_differs"] = int(sum(f["m4_homeostatic_rule_differs"] for f in flags))
    _csv(T, OUT / "critical_rate_asymptotic_vs_numeric.csv")
    _csv(raw.assign(quantity_type=QT), OUT / "tipping_thresholds_raw.csv")
    _csv(B.assign(quantity_type=QT), OUT / "tipping_rise_times_raw.csv")
    _csv(pd.DataFrame(flags).assign(quantity_type=QT), OUT / "tipping_fusion_rule_check.csv")
    _write_json(OUT / "tipping_gate_summary.json", gate)
    _log(f"tipping gate: {gate['gate_passed']}")


# --------------------------------------------------------------------------------------------
# Stage 2: Pontryagin
# --------------------------------------------------------------------------------------------
def stage_control(cfg):
    Pi_min = float(pd.read_csv(RESULTS / "m4" / "stability_corridor.csv").query("varied == 'wild_type'")["Pi_min"].iloc[0])
    out, traj, rows = rpo.control_analysis(cfg, Pi_min, log=_log)
    m4 = json.loads((RESULTS / "m4" / "control_summary.json").read_text())["a_MYH3_myosin_inhibitor"]
    out["m4_reported"] = {"J": m4["optimized"]["J"], "cobb_deg": m4["optimized"]["cobb_deg"],
                          "knot_values": m4["optimized"]["knot_values"], "source": "results/m4/control_summary.json"}
    sp = out["schedules"]["S_pmp_33_nodes_L1p"]
    m4s = out["schedules"]["M4_numeric_5_knots_L0"]
    pc = out["pontryagin_conditions_at_S_pmp"]
    out["structure"] = {
        "bang_bang": {"pontryagin": bool(sp["bang_bang"]), "m4_numeric": bool(m4s["bang_bang"]),
                      "reason": "the upper dose bound is never reached and the dose varies continuously on the treated arc; "
                                "the only bound arc is u = 0 at onset (and the schedule is free to return to 0)"},
        "singular_arcs": {"pontryagin": False, "min_d2H_du2_over_admissible_doses": pc["min_d2H_du2_over_admissible_doses"],
                          "reason": "a singular arc needs H linear in u on an interval; H contains (w3 / T_gest) u^2 and a "
                                    "nonlinear lambda . f(u). H is NOT convex in u over the whole admissible interval (negative "
                                    "second derivative on part of it), but its global minimizer is interior and unique at the "
                                    "sampled times and coincides with the numerical schedule"},
        "front_loaded": {"pontryagin": bool(sp["front_loaded"]), "m4_numeric": bool(m4s["front_loaded"]),
                         "share_of_dose_before_week_24": {"pontryagin": sp["share_before_week_24"], "m4_numeric": m4s["share_before_week_24"]}},
        "differences": {
            "dose_at_week_8": {"pontryagin": sp["knots_at_weeks_8_16_24_32_40"][0], "m4_numeric": m4s["knots_at_weeks_8_16_24_32_40"][0]},
            "peak_week": {"pontryagin": sp["peak_week"], "m4_numeric": m4s["peak_week"]},
            "peak_dose": {"pontryagin": sp["peak_dose"], "m4_numeric": m4s["peak_dose"]},
            "J_in_full_model": {"pontryagin": sp["full_model_L0"]["J"], "m4_numeric": m4s["full_model_L0"]["J"]},
            "cobb_T_in_full_model_deg": {"pontryagin": sp["full_model_L0"]["cobb_deg"], "m4_numeric": m4s["full_model_L0"]["cobb_deg"]}}}
    out["quantity_type"] = QT
    _write_json(OUT / "pontryagin_vs_numeric.json", out)
    _csv(pd.DataFrame(traj).assign(quantity_type=QT), OUT / "pontryagin_costates.csv")
    _csv(pd.DataFrame(rows).assign(quantity_type=QT), OUT / "control_schedules.csv")


# --------------------------------------------------------------------------------------------
# Stage 3: stochastic rod
# --------------------------------------------------------------------------------------------
def stage_stochastic(cfg):
    p = rk.base_params(cfg)
    lo, hi, contiguous = rs.corridor_edges(p)
    det = rs.deterministic_cobb(p, FORCES)
    rows, hits = [], {}

    def point(noise, si, sigma, ti, tau_c, fi, f):
        r = rs.penetrance_point(p, f, noise, sigma, tau_c, N_PATHS, DT_SDE, (rs.NOISE_ID[noise], si, ti, fi, 0))
        hits[(noise, sigma, tau_c, f)] = r.pop("_hits")
        return {"noise_type": noise, "sigma": sigma, "tau_c_weeks": tau_c, "Pi_F": f, **r}

    # primary curves, tau_c = 1 week
    for noise, sig in SIGMA.items():
        for si, sigma in enumerate(sig):
            for fi, f in enumerate(FORCES):
                rows.append(point(noise, si, sigma, 0, TAU_C, fi, f))
            _log(f"penetrance {noise} sigma {sigma} done")
    # secondary: longer correlation times and the frozen limit, noise A sigma 0.1
    for ti, tau_c in ((1, 4.0), (2, 16.0), (3, np.inf)):
        for fi, f in enumerate(FORCES):
            rows.append(point("A_force_multiplicative", 1, 0.1, ti, tau_c, fi, f))
    P = pd.DataFrame(rows)
    P["deterministic_cobb_T_deg"] = P.Pi_F.map(dict(zip(FORCES, det)))
    isA = P.noise_type == "A_force_multiplicative"
    P["approx_frozen_limit"] = np.where(isA, rs.frozen_limit_force(P.Pi_F.to_numpy(), P.sigma.to_numpy(), lo, hi), np.nan)
    P["approx_time_average"] = np.nan
    for (sigma, tau_c), g in P[isA & np.isfinite(P.tau_c_weeks)].groupby(["sigma", "tau_c_weeks"]):
        P.loc[g.index, "approx_time_average"] = rs.time_average_approximation(p, g.Pi_F.to_numpy(), sigma, tau_c, lo, hi)
    P["approx_gaussian_linear"] = np.nan
    P["gaussian_in_stated_range"] = False
    for i in P[~isA].index:
        v, ok = rs.gaussian_asymmetry_approximation(p, P.at[i, "Pi_F"], P.at[i, "sigma"], P.at[i, "tau_c_weeks"])
        P.at[i, "approx_gaussian_linear"], P.at[i, "gaussian_in_stated_range"] = v, ok
    P["mc_standard_error"] = np.sqrt(np.maximum(P.penetrance * (1 - P.penetrance), 0.0) / P.n_paths)
    P["quantity_type"] = QT
    _csv(P, OUT / "penetrance_curve.csv")

    # frozen-limit simulator check (gate)
    fz = P[isA & ~np.isfinite(P.tau_c_weeks)].copy()
    slack = np.abs(rs.frozen_limit_force(fz.Pi_F.to_numpy(), 0.1, lo + 1e-3, hi - 1e-3) - rs.frozen_limit_force(fz.Pi_F.to_numpy(), 0.1, lo - 1e-3, hi + 1e-3))
    se = np.sqrt(np.maximum(fz.approx_frozen_limit * (1 - fz.approx_frozen_limit), 0.0) / fz.n_paths)
    fz["allowed_difference"] = 3.0 * se + slack + 0.5 / fz.n_paths
    fz["difference"] = fz.penetrance - fz.approx_frozen_limit
    frozen_ok = bool((fz.difference.abs() <= fz.allowed_difference).all())

    # convergence in the number of paths (nested) and in the time step (independent draws)
    conv = []
    for noise, sigma in CONV_CASES:
        si = SIGMA[noise].index(sigma)
        for f in CONV_FORCES:
            h = hits[(noise, sigma, TAU_C, f)]
            for n in (500, 1000, 2000, 4000):
                conv.append({"check": "paths", "noise_type": noise, "sigma": sigma, "Pi_F": f, "n_paths": n, "dt_weeks": DT_SDE,
                             "penetrance": float(h[:n].mean())})
            for di, dt in ((1, 0.125), (2, 0.0625)):
                r = rs.penetrance_point(p, f, noise, sigma, TAU_C, N_PATHS, dt, (rs.NOISE_ID[noise], si, 0, FORCES.index(f), di))
                conv.append({"check": "time_step", "noise_type": noise, "sigma": sigma, "Pi_F": f, "n_paths": N_PATHS, "dt_weeks": dt,
                             "penetrance": r["penetrance"]})
            conv.append({"check": "time_step", "noise_type": noise, "sigma": sigma, "Pi_F": f, "n_paths": N_PATHS, "dt_weeks": DT_SDE,
                         "penetrance": float(h.mean())})
    C = pd.DataFrame(conv)
    ref = C[(C.check == "time_step") & (C.dt_weeks == 0.0625)].set_index(["noise_type", "sigma", "Pi_F"])["penetrance"]
    C["reference_penetrance"] = [ref[(r.noise_type, r.sigma, r.Pi_F)] if r.check == "time_step"
                                 else float(hits[(r.noise_type, r.sigma, TAU_C, r.Pi_F)].mean()) for r in C.itertuples()]
    se2 = np.sqrt(np.maximum(C.reference_penetrance * (1 - C.reference_penetrance), 0.0) / N_PATHS
                  + np.maximum(C.penetrance * (1 - C.penetrance), 0.0) / C.n_paths)
    C["difference"] = C.penetrance - C.reference_penetrance
    C["criterion_met"] = (C.difference.abs() <= 0.03) | (C.difference.abs() <= 3.0 * se2)
    C["quantity_type"] = QT
    _csv(C, OUT / "stochastic_convergence.csv")
    _log("convergence done")

    # full-rod spot check
    spot = [rs.full_rod_spot_check(p, f, 0.1, TAU_C, SPOT_PATHS, DT_SDE, (0, 1, 0, FORCES.index(f), 0), N_PATHS) for f in SPOT_FORCES]
    _csv(pd.DataFrame(spot).assign(quantity_type=QT), OUT / "stochastic_full_rod_spot_check.csv")
    _log("full-rod spot check done")

    # Kramers-type escape of the mature column (added after late events were seen; see changelog)
    kr = []
    for fi, f in enumerate(KRAMERS_FORCES):
        for si, sigma in enumerate(KRAMERS_SIGMA):
            k = rs.kramers_slow_rate(p, f, sigma, TAU_C)
            m = rs.mature_escape(p, f, sigma, TAU_C, N_PATHS, DT_SDE, (2, si, 0, fi, 0))
            kr.append({"Pi_F": f, "sigma_F": sigma, "tau_c_weeks": TAU_C, "simulated_n_escaped": m["n_escaped"], "n_paths": m["n_paths"],
                       "simulated_rate_per_week": m["rate_per_week"], "straight_state_exists": m["straight_state_exists"],
                       "kramers_rate_per_week": k["rate"], "kramers_defined": bool(np.isfinite(k["rate"])),
                       "averaged_E_straight": k["E_h"], "averaged_E_separatrix": k["E_u"], "barrier_over_noise": k["barrier"]})
    K = pd.DataFrame(kr).assign(quantity_type=QT)
    _csv(K, OUT / "kramers_escape.csv")

    prim = P[np.isclose(P.tau_c_weeks, TAU_C)]
    late = prim.groupby(["noise_type", "sigma"]).apply(
        lambda g: float(g.n_curve_at_T_straight_at_week_24.sum() / max(1, g.n_curve_at_T.sum())), include_groups=False)
    gA = prim[~(prim.noise_type == "A_force_multiplicative")]
    in_rng = gA[gA.gaussian_in_stated_range]
    summary = {
        "model": "lumped amplitude equations L1' at the M4 baseline; the full rod is used for the spot check only",
        "deterministic_corridor_of_lumped_model": {"Pi_lo": lo, "Pi_hi": hi, "contiguous": contiguous},
        "n_paths": N_PATHS, "dt_weeks": DT_SDE, "tau_c_weeks": TAU_C, "seed": SEED,
        "frozen_limit_check": {"passed": frozen_ok, "max_abs_difference": float(fz.difference.abs().max()), "n_forces": int(len(fz))},
        "convergence": {"n_checks": int(len(C)), "n_meeting_criterion": int(C.criterion_met.sum()),
                        "max_abs_difference_paths": float(C[C.check == "paths"].difference.abs().max()),
                        "max_abs_difference_time_step": float(C[C.check == "time_step"].difference.abs().max())},
        "gaussian_approximation_noise_B": {"n_points_in_stated_range": int(len(in_rng)),
                                           "max_abs_difference_in_range": float((in_rng.penetrance - in_rng.approx_gaussian_linear).abs().max()),
                                           "max_abs_difference_all_defined": float((gA.penetrance - gA.approx_gaussian_linear).abs().max())},
        "time_average_heuristic_noise_A": {"max_abs_difference": float((prim[prim.noise_type == "A_force_multiplicative"].penetrance
                                                                         - prim[prim.noise_type == "A_force_multiplicative"].approx_time_average).abs().max())},
        "share_of_curves_at_T_that_were_straight_at_week_24": {f"{k[0]}|sigma={k[1]}": v for k, v in late.items()},
        "kramers": {"n_cases": int(len(K)), "n_defined": int(K.kramers_defined.sum()),
                    "n_cases_with_simulated_escape": int((K.simulated_n_escaped > 0).sum())},
        "quantity_type": QT}
    _write_json(OUT / "stochastic_summary.json", summary)


# --------------------------------------------------------------------------------------------
# Stage 4: predictions and primary-test record
# --------------------------------------------------------------------------------------------
def stage_summary(cfg):
    from .m19_text import predictions_table
    _csv(predictions_table(OUT), OUT / "predictions.csv")
    gate = json.loads((OUT / "tipping_gate_summary.json").read_text())
    _write_json(OUT / "m19_primary_test.json", {
        "step": "M19", "question": "Mathematics of the M4 rod model: rate-induced tipping, Pontryagin structure of the inhibitor schedule, stochastic penetrance.",
        "primary_test": "None. M19 is a modelling step: it produces predictions conditional on stated assumptions and passes on verification gates only.",
        "design_logged_utc": DESIGN_UTC, "n_total": None, "n_by_group": None, "effect_name": None, "effect": None, "ci95": [None, None],
        "p_value": None, "outcome": "not assessable", "reason_if_not_assessable": "modelling step: verification gates only",
        "covariate_adjusted": False,
        "caveats": ["All parameters are dimensionless modelling assumptions of M4, not fitted to data; every output is a model prediction, not a measurement.",
                    "No gene-level data are used; the step makes no statement about intersection versus AMC-only genes.",
                    f"Verification gate of part 1 (asymptotic vs full numerical thresholds, tolerances fixed in advance): passed = {gate['gate_passed']}.",
                    "The asymptotic formula is valid for slow stiffness adaptation (epsilon <= 0.07); the M4 baseline (epsilon about 0.25) lies outside and its discrepancy is reported.",
                    "The penetrance curve is computed on the lumped amplitude model; the full rod is used for a spot check only. Noise type, intensity and correlation time are assumptions."]})


def run(stages=None):
    """Regenerate results/m19/.  `stages` restricts the run (the summary stage needs the other three on disk)."""
    cfg = rk.load_config()
    OUT.mkdir(parents=True, exist_ok=True)
    np.random.seed(SEED)
    for st in (stages or STAGES):
        _log(f"stage {st}")
        {"tipping": stage_tipping, "control": stage_control, "stochastic": stage_stochastic, "summary": stage_summary}[st](cfg)
    return OUT


if __name__ == "__main__":
    run(sys.argv[1:] or None)
