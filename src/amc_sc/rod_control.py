"""Track M4: in-silico control benchmarks (blueprint 5.5).

  (a) MYH3-type hypercontractile case, myosin-inhibitor schedule u_bleb(t)
  (b) TNNI2-type case, Hif3a-axis schedule u_sirna(t)
  (c) CHRNG-type window closure for an intervention acting only on the fetal gamma receptor

Cost (blueprint):  J[u] = w1 max(0, Cobb(T) - 10 deg)^2 + w2 int_0^1 phi(s, T) ds + w3 int u^2 d(t / T_gest)
Constraint (a):    Pi_F_WT beta (1 - u(t)) > Pi_min for all t, i.e. an upper bound on u; Pi_min is the lower
                   edge of the wild-type corridor computed by bisection.
Schedules are piecewise linear through n_knots values; scipy L-BFGS-B with bounds and finite-difference
gradients is started from n_starts points.  Results are dimensionless model predictions.  No zebrafish or
mouse experiment is reproduced quantitatively.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.optimize import minimize

from . import SEED
from . import rod_kinetics as rk
from . import rod_phase as rp

TRAJ_COLS = ["t_weeks", "cobb_deg", "phi_max", "phi_mean", "Pi_F_act", "Pi_ax", "Pi_M", "Pi_E_mean", "Pi_crit",
             "load_ratio", "H_max", "V_min", "u_bleb", "u_sirna", "u_gamma"]


def dose_integral(p, values):
    """int u^2 d(t / T_gest) of the piecewise-linear schedule (exact for piecewise-linear u)."""
    v = np.asarray(values, dtype=float)
    dt = (p["T_gest_weeks"] - p["t_start_weeks"]) / (len(v) - 1) / p["T_gest_weeks"]
    return float(np.sum((v[:-1] ** 2 + v[:-1] * v[1:] + v[1:] ** 2) / 3.0) * dt)


def cost_terms(p, final, values):
    excess = max(0.0, final["cobb_deg"] - 10.0)
    return {"curve": p["w1"] * excess ** 2, "fusion": p["w2"] * final["phi_integral"],
            "dose": p["w3"] * dose_integral(p, values)}


def evaluate(p, mods, channel, values, **sim_kw):
    ctrl = rk.Control(**{channel: rk.knot_schedule(p, values)})
    r = rk.simulate(p, mods, ctrl, **sim_kw)
    terms = cost_terms(p, r["final"], values)
    return sum(terms.values()), terms, r


def _optimize_start(job):
    """One start: L-BFGS-B (finite-difference gradients) into the low-cost valley, then a bounded Nelder-Mead
    polish.  The cost has a cliff where the column buckles, which gradient steps alone handle poorly."""
    p, mods, channel, x0, ub = job["p"], job["mods"], job["channel"], np.asarray(job["x0"]), job["ub"]
    sim_kw = job.get("sim_kw") or {}
    p = rk.derive(p)
    nfev = [0]

    def fun(x):
        nfev[0] += 1
        return evaluate(p, mods, channel, np.clip(x, 0.0, ub), **sim_kw)[0]

    bounds = [(0.0, ub)] * len(x0)
    r1 = minimize(fun, x0, method="L-BFGS-B", bounds=bounds,
                  options={"eps": 1e-4, "ftol": 1e-10, "gtol": 1e-7, "maxiter": 200, "maxfun": int(p["opt_maxfun_lbfgs"])})
    x1 = np.clip(r1.x, 0.0, ub)
    simplex = np.vstack([x1] + [np.clip(x1 + (0.05 * ub if x1[i] + 0.05 * ub <= ub else -0.05 * ub) * np.eye(len(x1))[i], 0.0, ub)
                                for i in range(len(x1))])
    r2 = minimize(fun, x1, method="Nelder-Mead", bounds=bounds,
                  options={"initial_simplex": simplex, "xatol": 1e-3, "fatol": 1e-6, "maxfev": int(p["opt_maxfev_nm"]), "adaptive": True})
    x = np.clip(r2.x if r2.fun <= r1.fun else x1, 0.0, ub)
    J, terms, r = evaluate(p, mods, channel, x, **sim_kw)
    return {"x0": [float(v) for v in x0], "x": [float(v) for v in x], "J": float(J), "terms": terms,
            "J_after_lbfgs": float(r1.fun), "function_evaluations": int(nfev[0]),
            "nelder_mead_converged": bool(r2.success), "message": str(r2.message),
            "cobb_deg": r["final"]["cobb_deg"], "phi_max": r["final"]["phi_max"]}


def optimize_schedule(cfg, praw, mods, channel, ub, n_jobs=None, sim_kw=None):
    """Multi-start optimization of the knot values of one control channel; returns per-start records."""
    n, ns = int(praw["n_knots"]), int(praw["n_starts"])
    rng = np.random.default_rng(SEED)
    starts = [np.zeros(n), np.full(n, 0.5 * ub)] + [rng.uniform(0.0, ub, n) for _ in range(ns - 2)]
    jobs = [{"p": praw, "mods": mods, "channel": channel, "x0": x0, "ub": ub, "sim_kw": sim_kw} for x0 in starts[:ns]]
    return rp.pmap(_optimize_start, jobs, n_jobs)


def _traj(r, benchmark, scenario):
    df = pd.DataFrame({k: r["ts"][k] for k in TRAJ_COLS})
    df.insert(0, "scenario", scenario)
    df.insert(0, "benchmark", benchmark)
    return df


def _final(r):
    f = r["final"]
    return {"cobb_deg": f["cobb_deg"], "fusion_max": f["phi_max"], "fusion_integral": f["phi_integral"],
            "Pi_E_mean": f["Pi_E_mean"], "H_max": f["H_max"], "V_min": f["V_min"],
            "terminated_early": bool(r["status"]["terminated"])}


def _summarize(starts, tol_J=1e-3, tol_x=0.02):
    best = min(starts, key=lambda s: s["J"])
    return {"best_J": best["J"], "best_schedule": best["x"],
            "J_of_each_start": [s["J"] for s in starts],
            "starts_within_tolerance_of_best": int(sum(abs(s["J"] - best["J"]) <= tol_J * max(1.0, abs(best["J"])) for s in starts)),
            "max_schedule_distance_among_those": float(max(np.abs(np.array(s["x"]) - np.array(best["x"])).max()
                                                         for s in starts if abs(s["J"] - best["J"]) <= tol_J * max(1.0, abs(best["J"])))),
            "tolerances": {"relative_J": tol_J}, "n_starts": len(starts)}


def calibrate_tnni2_case(cfg, praw, n_jobs=None):
    """Benchmark (b) needs a case whose pathology depends on the Hif3a axis.  Rule fixed beforehand: scan
    H_basal in (0.3, 0.6, 0.9, 1.2) (outer) and beta in (1.5, 1.6, 1.7, 1.8) (inner) and take the first pair
    with uncontrolled Cobb(T) >= 20 degrees and max fusion >= 0.05.  This is CALIBRATION."""
    grid = [(hb, b) for hb in (0.3, 0.6, 0.9, 1.2) for b in (1.5, 1.6, 1.7, 1.8)]
    res = rp.pmap(rp.run_job, [{"p": praw, "mods": {"beta": b, "H_basal": hb}, "rules": cfg["regime_rules"]} for hb, b in grid], n_jobs)
    scan = [{"H_basal": hb, "beta": b, "cobb_deg": r["cobb_deg"], "fusion_max": r["phi_max"], "regime": r["regime"]}
            for (hb, b), r in zip(grid, res)]
    chosen = next((s for s in scan if s["cobb_deg"] >= 20.0 and s["fusion_max"] >= 0.05), None)
    return chosen, scan


def run_benchmarks(cfg, Pi_min, n_jobs=None):
    """Run the three benchmarks.  Returns (trajectories DataFrame, summary dict)."""
    praw = rp.raw_params(cfg)
    p = rk.derive(praw)
    traj, summary = [], {"cost": "J = w1 max(0, Cobb(T) - 10)^2 + w2 int phi ds + w3 int u^2 d(t/T_gest)",
                         "weights": {"w1": p["w1"], "w2": p["w2"], "w3": p["w3"]},
                         "schedule": f"piecewise linear through {int(p['n_knots'])} knots on [{p['t_start_weeks']}, {p['T_gest_weeks']}] weeks",
                         "optimizer": "scipy.optimize.minimize: L-BFGS-B (bounds, 2-point gradients, eps 1e-4) followed by a bounded Nelder-Mead polish",
                         "quantity_type": "dimensionless model predictions; no animal experiment is reproduced quantitatively"}

    # ---------------- (a) MYH3-type + myosin inhibitor ----------------
    mods = rk.genotype_mods(cfg, "MYH3_gain")
    beta = mods["beta"]
    ub = float(min(p["u_max"], 1.0 - Pi_min / (p["Pi_F_WT"] * beta)))
    starts = optimize_schedule(cfg, praw, mods, "u_bleb", ub, n_jobs)
    sm = _summarize(starts)
    r0 = rk.simulate(p, mods)
    Jb, terms, rb = evaluate(p, mods, "u_bleb", sm["best_schedule"])
    u_norm = min(ub, 1.0 - 1.0 / beta)
    Jn, terms_n, rn = evaluate(p, mods, "u_bleb", [u_norm] * int(p["n_knots"]))
    traj += [_traj(r0, "a_MYH3_myosin_inhibitor", "uncontrolled"), _traj(rb, "a_MYH3_myosin_inhibitor", "optimized"),
             _traj(rn, "a_MYH3_myosin_inhibitor", "constant_normalizing_dose")]
    summary["a_MYH3_myosin_inhibitor"] = {
        "genotype_mods": mods, "constraint": "Pi_F_WT beta (1 - u) > Pi_min", "Pi_min": Pi_min, "dose_upper_bound": ub,
        "uncontrolled": _final(r0), "optimized": {**_final(rb), "J": Jb, "cost_terms": terms, "knot_values": sm["best_schedule"],
                                                    "min_Pi_F_over_Pi_min": float(p["Pi_F_WT"] * beta * (1 - max(sm["best_schedule"])) / Pi_min)},
        "constant_normalizing_dose": {**_final(rn), "u": u_norm, "J": Jn, "cost_terms": terms_n,
                                      "note": "u = 1 - 1/beta restores the wild-type force exactly; by construction of the model this reproduces the wild-type run"},
        "optimizer_convergence": sm, "starts": starts}

    # ---------------- (b) TNNI2-type + Hif3a-axis control ----------------
    mods_apriori = rk.genotype_mods(cfg, "TNNI2_gain")
    r_ap = rk.simulate(p, mods_apriori)
    chosen, scan = calibrate_tnni2_case(cfg, praw, n_jobs)
    b = {"a_priori_genotype": {"mods": mods_apriori, "uncontrolled": _final(r_ap),
                               "note": "the a-priori TNNI2 map of the configuration"},
         "calibration_scan": scan,
         "calibration_rule": "first (H_basal, beta) on the fixed grid with uncontrolled Cobb(T) >= 20 deg and max fusion >= 0.05"}
    traj.append(_traj(r_ap, "b_TNNI2_hif3a_axis", "a_priori_genotype_uncontrolled"))
    if chosen is None:
        b["status"] = "no grid point produced a Hif3a-dependent pathology; benchmark not solvable"
    else:
        mods_b = {"beta": chosen["beta"], "H_basal": chosen["H_basal"]}
        starts = optimize_schedule(cfg, praw, mods_b, "u_sirna", float(p["u_max"]), n_jobs)
        sm = _summarize(starts)
        r0 = rk.simulate(p, mods_b)
        Jb, terms, rb = evaluate(p, mods_b, "u_sirna", sm["best_schedule"])
        Jm, terms_m, rmx = evaluate(p, mods_b, "u_sirna", [p["u_max"]] * int(p["n_knots"]))
        traj += [_traj(r0, "b_TNNI2_hif3a_axis", "calibrated_case_uncontrolled"), _traj(rb, "b_TNNI2_hif3a_axis", "calibrated_case_optimized"),
                 _traj(rmx, "b_TNNI2_hif3a_axis", "calibrated_case_maximal_dose")]
        b.update({"calibrated_case_mods": mods_b, "uncontrolled": _final(r0),
                  "optimized": {**_final(rb), "J": Jb, "cost_terms": terms, "knot_values": sm["best_schedule"]},
                  "maximal_dose": {**_final(rmx), "J": Jm, "cost_terms": terms_m, "u": p["u_max"]},
                  "optimizer_convergence": sm, "starts": starts})
    summary["b_TNNI2_hif3a_axis"] = b

    # ---------------- (c) CHRNG-type window closure ----------------
    mods = rk.genotype_mods(cfg, "CHRNG_loss")
    r0 = rk.simulate(p, mods)
    traj.append(_traj(r0, "c_CHRNG_window", "uncontrolled"))
    rows = []
    T = p["T_gest_weeks"]
    for t_on in np.arange(p["t_start_weeks"], T, 1.0):
        r = rk.simulate(p, mods, rk.Control(u_gamma=rk.window_schedule(float(t_on), T + 1.0, 1.0)))
        rows.append({"t_on_weeks": float(t_on), "cobb_deg": r["final"]["cobb_deg"], "fusion_max": r["final"]["phi_max"],
                     "cobb_difference_from_untreated": r["final"]["cobb_deg"] - r0["final"]["cobb_deg"],
                     "identical_to_untreated": bool(np.array_equal(r["ts"]["cobb_deg"], r0["ts"]["cobb_deg"]))})
        if t_on in (8.0, 16.0, 24.0, 32.0, 33.0, 36.0):
            traj.append(_traj(r, "c_CHRNG_window", f"gamma_rescue_from_week_{int(t_on)}"))
    ts = p["t_switch_weeks"]
    after = [r for r in rows if r["t_on_weeks"] >= ts]
    before = [r for r in rows if r["t_on_weeks"] < ts]
    ok10 = [r["t_on_weeks"] for r in rows if r["cobb_deg"] < 10.0]
    summary["c_CHRNG_window"] = {
        "genotype_mods": mods, "intervention": "full rescue of the fetal gamma receptor (u_gamma = 1) from t_on to term",
        "t_switch_weeks": ts, "uncontrolled": _final(r0), "by_start_week": rows,
        "max_abs_cobb_difference_when_started_at_or_after_switch": float(max(abs(r["cobb_difference_from_untreated"]) for r in after)),
        "all_runs_started_at_or_after_switch_identical_to_untreated": bool(all(r["identical_to_untreated"] for r in after)),
        "min_abs_cobb_difference_when_started_before_switch": float(min(abs(r["cobb_difference_from_untreated"]) for r in before)),
        "latest_start_week_with_cobb_below_10": float(max(ok10)) if ok10 else None,
        "by_construction": "The zero effect at or after week 33 follows from the definition of the target in the model: "
                           "u_gamma multiplies only the fetal-receptor term, which is switched off at t_switch. It is not an emergent result.",
        "model_output": "How early the rescue must start to keep Cobb(T) below 10 degrees (latest_start_week_with_cobb_below_10) "
                        "is not fixed by construction; it depends on the remodelling kinetics."}
    return pd.concat(traj, ignore_index=True), summary
