"""Track M4: phase diagram, stability corridor, genotype mapping and sensitivity analysis.

Everything here calls rod_kinetics.simulate; nothing is fitted.  The corridor is the interval of the
active contractility number Pi_F in which the end state is `homeostatic` under the rules fixed in the
configuration (Cobb(T) < 10 degrees and max fusion < 0.05).
"""
from __future__ import annotations

import json
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import qmc

from . import SEED
from . import rod_kinetics as rk
from . import rod_model as rm

FINAL_KEYS = ["cobb_deg", "cobb_max_deg", "phi_max", "phi_integral", "Pi_E_mean", "Pi_E_min", "Pi_ax", "Pi_crit",
              "load_ratio", "Pi_M", "H_max", "V_min", "kappa_max", "shortening", "half_waves"]


def n_jobs_default():
    env = os.environ.get("AMC_SC_JOBS")
    if env:
        return max(1, int(env))
    return max(1, min(8, (os.cpu_count() or 2) - 2))


def pmap(func, items, n_jobs=None):
    """Ordered map over processes; results do not depend on n_jobs."""
    items = list(items)
    n_jobs = n_jobs or n_jobs_default()
    if n_jobs == 1 or len(items) < 2:
        return [func(it) for it in items]
    src = str(Path(__file__).resolve().parents[1])
    os.environ["PYTHONPATH"] = src + os.pathsep + os.environ.get("PYTHONPATH", "")
    chunk = max(1, len(items) // (n_jobs * 8))
    with ProcessPoolExecutor(max_workers=n_jobs) as ex:
        return list(ex.map(func, items, chunksize=chunk))


# --------------------------------------------------------------------------------------------
# Single runs
# --------------------------------------------------------------------------------------------
def run_job(job):
    """job = {"p": flat parameter dict (before derive), "mods": genotype modifiers}; returns final scalars."""
    p = rk.derive(job["p"])
    r = rk.simulate(p, job.get("mods"))
    out = {k: r["final"][k] for k in FINAL_KEYS}
    out["regime"] = rk.classify(r["final"], job.get("rules"), r["status"]["terminated"])
    out["curve_pattern"] = rk.curve_pattern(r["final"])
    out["terminated"] = bool(r["status"]["terminated"])
    out["termination_reason"] = r["status"]["reason"]
    out["branch_flags"] = int(r["status"]["flags"])
    out["supercritical_straight_steps"] = int(r["status"]["supercritical_straight_steps"])
    out["max_residual"] = float(r["status"]["max_residual"])
    return out


def raw_params(cfg, **overrides):
    p = {k: v["value"] for k, v in cfg["parameters"].items() if v["value"] != "derived"}
    p.update(overrides)
    return p


def steady_stiffness(p, Pi_F, K_piezo_factor=1.0, theta_ecm=1.0, V=1.0):
    """Steady state of the stiffness equation at constant activation (analytic)."""
    M = rk.hill(p["Pi_M_WT"] * Pi_F / p["Pi_F_WT"] / K_piezo_factor, p["n_P"])
    a = p["k_ecm"] * theta_ecm * M * V / (p["K_V_oss"] + V)
    b = p["gamma_deg"] * (1.0 - M)
    return float((a * p["E_max"] + b * p["E_min"]) / (a + b))


def growth_factor_min(p, kbar, n_max=40):
    """min_n (n^2 gamma_0 / (gamma_0 + eta_HV) + kbar / n^2): threshold factor of the growth instability."""
    n = np.arange(1, n_max + 1, dtype=float)
    v = n ** 2 * p["gamma_0"] / (p["gamma_0"] + p["eta_HV"]) + kbar / n ** 2
    return float(v.min()), int(n[np.argmin(v)])


# --------------------------------------------------------------------------------------------
# Phase diagram
# --------------------------------------------------------------------------------------------
def sweep_jobs(cfg):
    sw, rules = cfg["sweep"], cfg["regime_rules"]
    base = raw_params(cfg)
    jobs, coords = [], []
    for kb in sw["kbar"]:
        for dl in sw["Pi_delta"]:
            for pe in sw["Pi_E"]:
                for pf in sw["Pi_F"]:
                    p = dict(base, kbar=kb, Pi_delta_WT=dl)
                    jobs.append({"p": p, "mods": {"beta": pf / base["Pi_F_WT"], "E_scale": pe}, "rules": rules})
                    coords.append((pf, pe, dl, kb))
    return jobs, coords


def run_sweep(cfg, n_jobs=None):
    """Phase diagram over (Pi_F, Pi_E, Pi_delta, kbar) with analytic thresholds attached."""
    jobs, coords = sweep_jobs(cfg)
    res = pmap(run_job, jobs, n_jobs)
    p = rk.base_params(cfg)
    df = pd.DataFrame(coords, columns=["Pi_F", "Pi_E", "Pi_delta", "kbar"])
    df["Pi_M"] = p["Pi_M_WT"] * df["Pi_F"] / p["Pi_F_WT"]
    df["Pi_ax_nominal"] = p["Pi_pass"] + df["Pi_F"]
    res = pd.DataFrame(res)
    df = pd.concat([df, res.rename(columns={"Pi_M": "Pi_M_at_T", "Pi_E_mean": "Pi_E_final_mean", "Pi_E_min": "Pi_E_final_min",
                                             "Pi_ax": "Pi_ax_final", "Pi_crit": "Pi_crit_final",
                                             "load_ratio": "load_ratio_final"})], axis=1)
    Ess = np.array([steady_stiffness(p, f) for f in df["Pi_F"]])
    eul = np.array([rm.analytic_min_factor(k) for k in df["kbar"]])
    gro = np.array([growth_factor_min(p, k) for k in df["kbar"]])
    df["Pi_E_steady_analytic"] = df["Pi_E"] * Ess
    df["Pi_crit_euler_analytic"] = df["Pi_E"] * Ess * eul[:, 0]
    df["first_mode_analytic"] = eul[:, 1].astype(int)
    df["Pi_crit_growth_analytic"] = df["Pi_E"] * Ess * gro[:, 0]
    df["half_waves"] = df["half_waves"].astype(int)
    df["quantity_type"] = "dimensionless model prediction (not a measurement)"
    return df


def corridor_from_grid(df):
    """Corridor per (Pi_E, Pi_delta, kbar) read off the sweep grid (resolution = grid spacing)."""
    rows = []
    for (pe, dl, kb), g in df.groupby(["Pi_E", "Pi_delta", "kbar"], sort=True):
        g = g.sort_values("Pi_F")
        hom = (g["regime"] == "homeostatic").to_numpy()
        f = g["Pi_F"].to_numpy()
        if hom.any():
            i0, i1 = np.flatnonzero(hom)[[0, -1]]
            contiguous = bool(hom[i0:i1 + 1].all())
            rows.append({"Pi_E": pe, "Pi_delta": dl, "kbar": kb, "exists": True,
                         "Pi_min_grid_lo": float(f[i0 - 1]) if i0 > 0 else np.nan, "Pi_min_grid_hi": float(f[i0]),
                         "Pi_max_grid_lo": float(f[i1]), "Pi_max_grid_hi": float(f[i1 + 1]) if i1 + 1 < len(f) else np.nan,
                         "contiguous": contiguous,
                         "regime_below": g["regime"].iloc[i0 - 1] if i0 > 0 else "none",
                         "regime_above": g["regime"].iloc[i1 + 1] if i1 + 1 < len(f) else "none"})
        else:
            rows.append({"Pi_E": pe, "Pi_delta": dl, "kbar": kb, "exists": False, "Pi_min_grid_lo": np.nan,
                         "Pi_min_grid_hi": np.nan, "Pi_max_grid_lo": np.nan, "Pi_max_grid_hi": np.nan,
                         "contiguous": False, "regime_below": "none", "regime_above": "none"})
    return pd.DataFrame(rows)


def corridor_job(job):
    """Corridor (Pi_min, Pi_max) along Pi_F by bisection for one parameter set.

    job = {"p": raw params, "mods": extra genotype modifiers, "rules": ..., "scan": Pi_F values, "tol": float}
    A coarse scan locates the homeostatic interval; each edge is then bisected to `tol`.
    """
    p, rules, tol = job["p"], job.get("rules"), job.get("tol", 2e-3)
    extra = dict(job.get("mods") or {})
    cache = {}

    def hom(pf):
        pf = float(pf)
        if pf not in cache:
            mods = dict(extra)
            mods["beta"] = mods.get("beta", 1.0) * pf / p["Pi_F_WT"]
            cache[pf] = run_job({"p": p, "mods": mods, "rules": rules})["regime"] == "homeostatic"
        return cache[pf]

    scan = [float(v) for v in job["scan"]]
    flags = [hom(v) for v in scan]
    if not any(flags):
        return {"exists": False, "Pi_min": np.nan, "Pi_max": np.nan, "contiguous": False, "n_sim": len(cache)}
    i0, i1 = np.flatnonzero(flags)[[0, -1]]

    def bisect(bad, good):
        while abs(good - bad) > tol:
            mid = 0.5 * (good + bad)
            if hom(mid):
                good = mid
            else:
                bad = mid
        return 0.5 * (good + bad)

    lo = bisect(scan[i0 - 1], scan[i0]) if i0 > 0 else 0.0
    hi = bisect(scan[i1 + 1], scan[i1]) if i1 + 1 < len(scan) else np.inf
    return {"exists": True, "Pi_min": lo, "Pi_max": hi, "contiguous": bool(all(flags[i0:i1 + 1])),
            "lower_edge_is_zero": bool(i0 == 0), "n_sim": len(cache)}


CORRIDOR_SCAN = [0.0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 13.0, 16.0, 20.0]


def analytic_corridor(p, Pi_E=1.0, kbar=None, growth=True):
    """Roots of Pi_pass + Pi_F = Pi_E E_ss(Pi_F) c(kbar): corridor of the perfect (Pi_delta -> 0) column.

    growth=True uses the growth-instability factor, False the Euler factor.  Returns (Pi_min, Pi_max);
    NaN if the inequality never holds.
    """
    kbar = p["kbar"] if kbar is None else kbar
    c = growth_factor_min(p, kbar)[0] if growth else rm.analytic_min_factor(kbar)[0]
    f = np.linspace(0.0, 40.0, 400001)
    M = rk.hill(p["Pi_M_WT"] * f / p["Pi_F_WT"], p["n_P"])
    a = p["k_ecm"] * M / (p["K_V_oss"] + 1.0)
    b = p["gamma_deg"] * (1.0 - M)
    margin = Pi_E * (a * p["E_max"] + b * p["E_min"]) / (a + b) * c - (p["Pi_pass"] + f)
    ok = margin > 0
    if not ok.any():
        return float("nan"), float("nan")
    i = np.flatnonzero(ok)
    return float(f[i[0]]), float(f[i[-1]])


def corridor_table(cfg, n_jobs=None):
    """Bisection-refined corridor along one-at-a-time variations of Pi_E, Pi_delta and kbar around the wild type."""
    sw, rules = cfg["sweep"], cfg["regime_rules"]
    base = raw_params(cfg)
    combos = [(1.0, base["Pi_delta_WT"], base["kbar"], "wild_type")]
    combos += [(v, base["Pi_delta_WT"], base["kbar"], "Pi_E") for v in sw["Pi_E"] if v != 1.0]
    combos += [(1.0, v, base["kbar"], "Pi_delta") for v in sw["Pi_delta"] if v != base["Pi_delta_WT"]]
    combos += [(1.0, base["Pi_delta_WT"], v, "kbar") for v in sw["kbar"] if v != base["kbar"]]
    jobs = [{"p": dict(base, kbar=kb, Pi_delta_WT=dl), "mods": {"E_scale": pe}, "rules": rules, "scan": CORRIDOR_SCAN}
            for pe, dl, kb, _ in combos]
    res = pmap(corridor_job, jobs, n_jobs)
    rows = []
    for (pe, dl, kb, varied), r in zip(combos, res):
        pp = rk.derive(dict(base, kbar=kb, Pi_delta_WT=dl))
        ag = analytic_corridor(pp, pe, kb, growth=True)
        ae = analytic_corridor(pp, pe, kb, growth=False)
        rows.append({"varied": varied, "Pi_E": pe, "Pi_delta": dl, "kbar": kb, "exists": r["exists"],
                     "Pi_min": r["Pi_min"], "Pi_max": r["Pi_max"], "contiguous": r["contiguous"],
                     "analytic_growth_Pi_min": ag[0], "analytic_growth_Pi_max": ag[1],
                     "analytic_euler_Pi_min": ae[0], "analytic_euler_Pi_max": ae[1]})
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------------------------
# Genotype mapping
# --------------------------------------------------------------------------------------------
def genotype_mapping(cfg, table1=None):
    """Simulate every genotype class; returns (mapping table, trajectories).  Positions are model outputs of
    ASSUMED genotype -> parameter maps, not measurements."""
    p = rk.base_params(cfg)
    rows, traj = [], []
    for name, spec in cfg["genotypes"].items():
        mods = dict(spec["mods"])
        r = rk.simulate(p, mods)
        f = r["final"]
        cat = None
        if table1 is not None and spec.get("table1_gene"):
            hit = table1[(table1["approved_symbol"] == spec["table1_gene"]) & table1["listed_in_table1"].astype(bool)]
            cat = "; ".join(sorted(hit["table1_category"].dropna().unique())) if len(hit) else "not listed in Table 1"
        rows.append({"genotype_class": name, "gene": spec.get("table1_gene"), "latypova_table1_category": cat,
                     "parameter_changes": json.dumps(mods, sort_keys=True), "biological_rationale": spec["rationale"],
                     "rationale_source": spec["source"], "mapping_status": "modelling assumption (not a measurement)",
                     "Pi_F": f["Pi_F_nominal"], "Pi_F_active_at_T": f["Pi_F_act"], "Pi_ax_at_T": f["Pi_ax"],
                     "Pi_E_at_T": f["Pi_E_mean"], "Pi_E_min_at_T": f["Pi_E_min"], "Pi_M_at_T": f["Pi_M"],
                     "Pi_delta": p["Pi_delta_WT"] * mods.get("delta_factor", 1.0), "kbar_at_T": f["kbar_eff"],
                     "Pi_crit_at_T": f["Pi_crit"], "load_ratio_at_T": f["load_ratio"], "cobb_deg_at_T": f["cobb_deg"],
                     "cobb_max_deg": f["cobb_max_deg"], "fusion_max_at_T": f["phi_max"], "H_max_at_T": f["H_max"],
                     "V_min_at_T": f["V_min"], "half_waves": int(f["half_waves"]), "curve_pattern": rk.curve_pattern(f),
                     "regime": rk.classify(f, cfg["regime_rules"], r["status"]["terminated"]),
                     "terminated_early": bool(r["status"]["terminated"])})
        t = pd.DataFrame({k: r["ts"][k] for k in ["t_weeks", "cobb_deg", "Pi_F_act", "Pi_ax", "Pi_M", "Pi_E_mean",
                                                   "Pi_crit", "load_ratio", "H_max", "V_min", "phi_max"]})
        t = t.iloc[::4].copy()                         # weekly samples
        t.insert(0, "genotype_class", name)
        traj.append(t)
    return pd.DataFrame(rows), pd.concat(traj, ignore_index=True)


# --------------------------------------------------------------------------------------------
# Sensitivity
# --------------------------------------------------------------------------------------------
def target_jobs(cfg, p):
    """The three uncontrolled calibration runs for a raw parameter dict p."""
    rules = cfg["regime_rules"]
    return [{"p": p, "mods": rk.genotype_mods(cfg, g), "rules": rules} for g in ("WT", "MYH3_gain", "CHRNA1_loss")]


def targets_hold(cfg, wt, myh3, chrna1):
    t = cfg["targets"]
    return {"wt": bool(wt["cobb_deg"] < t["wt_cobb_lt_deg"] and wt["phi_max"] < t["wt_fusion_lt"]),
            "myh3": bool(myh3["cobb_deg"] >= t["uncontrolled_cobb_ge_deg"]),
            "chrna1": bool(chrna1["cobb_deg"] >= t["uncontrolled_cobb_ge_deg"]),
            "distinct": bool(distinct_mechanisms(myh3, chrna1, wt))}


def distinct_mechanisms(myh3, chrna1, wt):
    """Operational definition fixed beforehand: the hypercontractile case exceeds the threshold because the load
    rose at preserved stiffness (Pi_ax above wild type, Pi_E(T) >= 0.9), the hypotonic case because the threshold
    fell at reduced load (Pi_ax below wild type, Pi_E(T) < 0.5)."""
    return (myh3["Pi_ax"] > wt["Pi_ax"] and myh3["Pi_E_mean"] >= 0.9
            and chrna1["Pi_ax"] < wt["Pi_ax"] and chrna1["Pi_E_mean"] < 0.5)


def _eval_param_sets(cfg, plist, n_jobs, with_corridor=True):
    """For each raw parameter dict: the three target runs and (optionally) the corridor."""
    rules = cfg["regime_rules"]
    jobs = [j for p in plist for j in target_jobs(cfg, p)]
    res = pmap(run_job, jobs, n_jobs)
    cor = pmap(corridor_job, [{"p": p, "rules": rules, "scan": CORRIDOR_SCAN} for p in plist], n_jobs) if with_corridor else [None] * len(plist)
    out = []
    for i, p in enumerate(plist):
        wt, my, ch = res[3 * i:3 * i + 3]
        h = targets_hold(cfg, wt, my, ch)
        row = {"wt_cobb": wt["cobb_deg"], "wt_fusion": wt["phi_max"], "myh3_cobb": my["cobb_deg"],
               "myh3_fusion": my["phi_max"], "chrna1_cobb": ch["cobb_deg"], "chrna1_fusion": ch["phi_max"],
               "chrna1_Pi_E": ch["Pi_E_mean"], "myh3_regime": my["regime"], "chrna1_regime": ch["regime"],
               "wt_regime": wt["regime"], "any_run_out_of_range": bool("out_of_range" in (wt["regime"], my["regime"], ch["regime"])),
               "target_wt": h["wt"], "target_myh3": h["myh3"], "target_chrna1": h["chrna1"],
               "target_distinct": h["distinct"], "all_targets": bool(all(h.values()))}
        if with_corridor:
            row.update({"corridor_exists": cor[i]["exists"], "Pi_min": cor[i]["Pi_min"], "Pi_max": cor[i]["Pi_max"],
                        "corridor_contiguous_on_scan": cor[i]["contiguous"]})
        out.append(row)
    return out


def scaled(base, name, factor):
    """Value of parameter `name` multiplied by `factor`.  E_max is varied through its excess over the wild-type
    level, E_max -> 1 + factor (E_max - 1), because the normalization Pi_E(WT) = 1 requires E_max > 1."""
    if name == "E_max":
        return 1.0 + factor * (base[name] - 1.0)
    return base[name] * factor


def sensitivity(cfg, n_jobs=None):
    """One-at-a-time, global (Latin hypercube) and calibration-region scans.  Returns a JSON-serializable dict."""
    sc = cfg["sensitivity"]
    base = raw_params(cfg)
    fac = sc["one_at_a_time_factor"]
    names = sc["parameters"]
    out = {"terminated_runs": "A run stopped early (regime out_of_range: Cobb above cobb_cap_deg, or equilibrium path lost at a limit point) "
                              "counts as not homeostatic. Its recorded Cobb angle is the last valid value; after a lost path that is the "
                              "PRE-SNAP angle, so a '>= 20 deg' target can read false although the column has left the stable branch "
                              "(this is what happens to the MYH3-type run of the dead-load variant).",
           "description": "Sensitivity of the corridor (Pi_min, Pi_max along Pi_F, wild-type background) and of the "
                          "uncontrolled calibration targets to the model parameters. All values are dimensionless "
                          "model predictions; none is a measurement."}
    # baseline and structural variants
    variants = {"baseline": {}, "dead_load_no_force_length (blueprint)": {"s0_shortening": float("inf")},
                "fixed_tissue_stiffness": {"foundation_tracks_stiffness": 0},
                "no_moment_arm_gradient": {"h_gradient": 0.0},
                "slow_onset_tau_kick_8_weeks": {"tau_kick_weeks": 8.0},
                "slow_onset_tau_kick_16_weeks": {"tau_kick_weeks": 16.0}}
    rows = _eval_param_sets(cfg, [dict(base, **v) for v in variants.values()], n_jobs)
    out["structural_variants"] = {k: r for k, r in zip(variants, rows)}
    # one at a time
    plist, labels = [], []
    for nm in names:
        for f in (1.0 / fac, fac):
            plist.append(dict(base, **{nm: scaled(base, nm, f)}))
            labels.append((nm, f))
    rows = _eval_param_sets(cfg, plist, n_jobs)
    out["one_at_a_time"] = {"factor": fac, "note": "E_max is varied through its excess over 1 (see rod_phase.scaled)",
                            "rows": [dict(parameter=nm, factor=f, value=scaled(base, nm, f), **r)
                                                    for (nm, f), r in zip(labels, rows)]}
    # global Latin hypercube
    n = sc["global_samples"]
    u = qmc.LatinHypercube(d=len(names), seed=SEED).random(n)
    mult = fac ** (2.0 * u - 1.0)
    plist = [dict(base, **{nm: scaled(base, nm, mult[i, j]) for j, nm in enumerate(names)}) for i in range(n)]
    rows = _eval_param_sets(cfg, plist, n_jobs)
    g = pd.DataFrame(rows)
    ex = g["corridor_exists"].to_numpy(bool)
    q = lambda col: [float(v) for v in np.quantile(g.loc[ex, col], [0.05, 0.25, 0.5, 0.75, 0.95])] if ex.any() else None
    width = (g.loc[ex, "Pi_max"] - g.loc[ex, "Pi_min"])
    out["global"] = {"n_samples": n, "design": f"Latin hypercube, log-uniform multipliers in [1/{fac}, {fac}], seed {SEED}; E_max through its excess over 1",
                     "fraction_corridor_contiguous_on_scan": float(g.loc[ex, "corridor_contiguous_on_scan"].mean()) if ex.any() else None,
                     "parameters": names, "fraction_corridor_exists": float(ex.mean()),
                     "Pi_min_quantiles_5_25_50_75_95": q("Pi_min"), "Pi_max_quantiles_5_25_50_75_95": q("Pi_max"),
                     "width_quantiles_5_25_50_75_95": [float(v) for v in np.quantile(width, [0.05, 0.25, 0.5, 0.75, 0.95])] if ex.any() else None,
                     "fraction_target_wt": float(g["target_wt"].mean()), "fraction_target_myh3": float(g["target_myh3"].mean()),
                     "fraction_target_chrna1": float(g["target_chrna1"].mean()),
                     "fraction_target_distinct": float(g["target_distinct"].mean()),
                     "fraction_all_targets": float(g["all_targets"].mean()),
                     "fraction_any_target_run_out_of_range": float(g["any_run_out_of_range"].mean()),
                     "wt_inside_corridor_fraction": float(((g["Pi_min"] < base["Pi_F_WT"]) & (g["Pi_max"] > base["Pi_F_WT"]) & ex).mean()),
                     "spearman_with_Pi_min": {}, "spearman_with_Pi_max": {}}
    if ex.sum() > 10:
        from scipy.stats import spearmanr
        for j, nm in enumerate(names):
            out["global"]["spearman_with_Pi_min"][nm] = float(spearmanr(mult[ex, j], g.loc[ex, "Pi_min"]).statistic)
            out["global"]["spearman_with_Pi_max"][nm] = float(spearmanr(mult[ex, j], g.loc[ex, "Pi_max"]).statistic)
    # calibration region: one-dimensional scans of the four calibrated values and a 2-D scan of the two loads
    cs = sc["calibration_scan"]
    cal = {}
    wt_mods = {}
    for key in ("Pi_F_WT", "Pi_pass"):
        rows = _eval_param_sets(cfg, [dict(base, **{key: v}) for v in cs[key]], n_jobs, with_corridor=False)
        cal[key] = [dict(value=v, **r) for v, r in zip(cs[key], rows)]
    rules = cfg["regime_rules"]
    r_b = pmap(run_job, [{"p": base, "mods": {"beta": v}, "rules": rules} for v in cs["beta_MYH3"]], n_jobs)
    cal["beta_MYH3"] = [dict(value=v, cobb=r["cobb_deg"], fusion=r["phi_max"], regime=r["regime"],
                             target_myh3=bool(r["cobb_deg"] >= cfg["targets"]["uncontrolled_cobb_ge_deg"]))
                        for v, r in zip(cs["beta_MYH3"], r_b)]
    r_a = pmap(run_job, [{"p": base, "mods": {"a_nmj": v}, "rules": rules} for v in cs["a_CHRNA1"]], n_jobs)
    cal["a_CHRNA1"] = [dict(value=v, cobb=r["cobb_deg"], fusion=r["phi_max"], Pi_E=r["Pi_E_mean"], regime=r["regime"],
                            target_chrna1=bool(r["cobb_deg"] >= cfg["targets"]["uncontrolled_cobb_ge_deg"]))
                       for v, r in zip(cs["a_CHRNA1"], r_a)]
    grid = [(a, b) for a in cs["Pi_F_WT"] for b in cs["Pi_pass"]]
    rows = _eval_param_sets(cfg, [dict(base, Pi_F_WT=a, Pi_pass=b) for a, b in grid], n_jobs, with_corridor=False)
    cal["Pi_F_WT_x_Pi_pass"] = {"Pi_F_WT": cs["Pi_F_WT"], "Pi_pass": cs["Pi_pass"],
                                "all_targets": [[bool(rows[i * len(cs["Pi_pass"]) + j]["all_targets"])
                                                 for j in range(len(cs["Pi_pass"]))] for i in range(len(cs["Pi_F_WT"]))],
                                "fraction_all_targets": float(np.mean([r["all_targets"] for r in rows]))}
    for key, tname in (("Pi_F_WT", "all_targets"), ("Pi_pass", "all_targets"), ("beta_MYH3", "target_myh3"), ("a_CHRNA1", "target_chrna1")):
        ok = [r["value"] for r in cal[key] if r[tname]]
        cal[key + "_range_where_targets_hold"] = [min(ok), max(ok)] if ok else None
    out["calibration_region"] = cal
    return out
