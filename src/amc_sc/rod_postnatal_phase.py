"""M20 analyses: parameter sweep, delay overlay, genotype table and the CHRNG-type course.

PARAMETERS ARE NOT FITTED TO DATA; all outputs are model predictions conditional on the stated assumptions.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from . import rod_kinetics as rk
from . import rod_phase as rph
from . import rod_postnatal as rpn

RUN_KEYS = ["cobb_deg", "cobb_term_deg", "cobb_max_deg", "cobb_age10_deg", "phi_max", "phi_term", "curve_pos_deg",
            "curve_neg_deg", "double_curve", "double_curve_secondary", "balance_ratio", "n_curves", "half_waves",
            "Pi_E_mean", "Pi_M", "Pi_ax", "Pi_G", "G_t", "axial_rot_max_deg", "sag_range_deg", "kappa3_max", "k_min",
            "Dc_min", "age_Dc_min", "theta_cobb10", "age_cobb10", "shortening"]
TRAJ_KEYS = ["t_weeks", "age_years", "cobb_deg", "curve_pos_deg", "curve_neg_deg", "Pi_ax", "Pi_M", "Pi_E_mean", "Pi_G",
             "G_t", "phi_max", "axial_rot_max_deg", "sag_range_deg", "k_min", "D_c"]
COORDS = ["Pi_F", "kbar", "Pi_G_adult", "G_fb", "Pi_delta", "sag_on", "sag_balanced"]


def run_job(job):
    """job = {"p": flat parameter dict, "over": overrides, "mods": genotype modifiers, "u_gamma_from": week or None,
    "postnatal": bool, "m4": bool (use rod_kinetics as delivered), "traj": bool}.  Returns a flat result dict."""
    p = dict(job["p"], **job.get("over", {}))
    ctrl = None
    if job.get("u_gamma_from") is not None:
        ctrl = rk.Control(u_gamma=rk.window_schedule(float(job["u_gamma_from"]), p["T_gest_weeks"] + 1.0, 1.0))
    if job.get("m4"):
        r = rk.simulate(p, job.get("mods"), ctrl)
        f = dict(r["final"], cobb_term_deg=r["final"]["cobb_deg"], phi_term=r["final"]["phi_max"])
        n_pre = len(r["ts"]["t_weeks"]) - 1
    else:
        r = rpn.simulate(p, job.get("mods"), ctrl, postnatal=job.get("postnatal", True))
        f, n_pre = r["final"], r["n_pre"]
    out = {k: (float(f[k]) if k in f else np.nan) for k in RUN_KEYS}
    out["terminated"] = bool(r["status"]["terminated"])
    out["termination_reason"] = r["status"]["reason"]
    out["theta_terminated"] = float(r["status"]["t_terminated"])
    out["branch_flags"] = int(r["status"]["flags"])
    out["max_residual"] = float(r["status"]["max_residual"])
    out["regime_m4_rule"] = rk.classify(f, None, r["status"]["terminated"])
    ts = r["ts"]
    for wk in (16, 20, 32, 33):
        i = int(np.argmin(np.abs(ts["t_weeks"][:n_pre + 1] - wk)))
        out[f"cobb_week{wk}_deg"] = float(ts["cobb_deg"][i])
        out[f"Pi_M_week{wk}"] = float(ts["Pi_M"][i])
    if job.get("traj"):
        out["_traj"] = {k: ts[k].copy() for k in TRAJ_KEYS if k in ts}
    return out


def sweep_jobs(cfg, p, which="main"):
    """Jobs and coordinates of one sweep: "main", "planar_control" or "unbalanced_variant"."""
    sw = cfg["sweep"]
    deltas = sw["Pi_delta"]
    extra = {"sag_on": 1, "sag_balanced": 1}
    if which == "planar_control":
        deltas = sw["planar_control"]["Pi_delta"]
        extra = {"sag_on": 0, "sag_balanced": 1}
    elif which == "unbalanced_variant":
        extra = {"sag_on": 1, "sag_balanced": 0}
    elif which != "main":
        raise ValueError(which)
    jobs, coords = [], []
    for kb in sw["kbar"]:
        for dl in deltas:
            for pg in sw["Pi_G_adult"]:
                for gf in sw["G_fb"]:
                    for pf in sw["Pi_F"]:
                        over = dict(extra, kbar=kb, Pi_delta_WT=dl, Pi_G_adult=pg, G_fb=gf)
                        jobs.append({"p": p, "over": over, "mods": {"beta": pf / p["Pi_F_WT"]}})
                        coords.append({"Pi_F": pf, "kbar": kb, "Pi_G_adult": pg, "G_fb": gf, "Pi_delta": dl, **extra})
    return jobs, coords


def run_sweep(cfg, p, which="main", n_jobs=None):
    """One row per run (no delay overlay)."""
    jobs, coords = sweep_jobs(cfg, p, which)
    res = rph.pmap(run_job, jobs, n_jobs)
    df = pd.DataFrame([{**c, **r} for c, r in zip(coords, res)])
    df.insert(0, "sweep", which)
    df.insert(1, "run_id", np.arange(len(df)))
    return df


def with_delays(runs, cfg):
    """Delay overlay: one row per run and delay D with the regime and the primary indicator."""
    defs = cfg["definitions"]
    rows = []
    for D in cfg["sweep"]["D_delay"]:
        d = runs.copy()
        d.insert(2, "D_delay", float(D))
        fin = d.to_dict("records")
        d["feedback_unstable"] = [rpn.feedback_unstable(f, D) for f in fin]
        d["regime"] = [rpn.classify(f, f["terminated"], D, defs) for f in fin]
        d["double_curve_no_fusion"] = [rpn.double_curve_without_fusion(f, f["terminated"], D, defs) for f in fin]
        d["double_curve_no_fusion_20deg"] = [rpn.double_curve_without_fusion(f, f["terminated"], D, defs, secondary=True)
                                             for f in fin]
        d["balanced"] = d["double_curve_no_fusion"] & (d["balance_ratio"] >= defs["balance_ratio_threshold"])
        d["hypotonic"] = d["Pi_M"] < 1.0
        rows.append(d)
    out = pd.concat(rows, ignore_index=True)
    return out.sort_values(["run_id", "D_delay"], kind="stable").reset_index(drop=True)


def genotype_table(cfg, p, n_jobs=None):
    """Eleven M4 classes under five model variants, plus the PIEZO2 variant without feedback; with trajectories."""
    cfg4 = rk.load_config()
    variants = {"extended_default": {}, "planar_control": {"sag_on": 0}, "no_feedback": {"G_fb": 0.0},
                "sex_code_1": None, "fusion_locks": {"fusion_locks": 1}, "unbalanced_sagittal": {"sag_balanced": 0}}
    p_male = rpn.base_params(cfg, growth_sex_code=1)
    jobs, meta = [], []
    classes = {name: dict(g["mods"]) for name, g in cfg4["genotypes"].items()}
    for vname, spec in cfg["genotype_variants"].items():
        classes[vname] = {**classes[spec["base"]], **spec["mods"]}
    for vname, over in variants.items():
        for gname, mods in classes.items():
            jobs.append({"p": p_male if over is None else p, "over": over or {}, "mods": mods,
                         "traj": vname == "extended_default"})
            meta.append({"variant": vname, "genotype_class": gname, "mods": str(dict(sorted(mods.items())))})
    res = rph.pmap(run_job, jobs, n_jobs)
    defs = cfg["definitions"]
    rows, traj = [], []
    for m, r in zip(meta, res):
        tr = r.pop("_traj", None)
        row = {**m, **r}
        row["regime_no_delay"] = rpn.classify(r, r["terminated"], 0.0, defs)
        row["regime_default_delay"] = rpn.classify(r, r["terminated"], p["D_delay"], defs)
        row["double_curve_no_fusion"] = rpn.double_curve_without_fusion(r, r["terminated"], 0.0, defs)
        rows.append(row)
        if tr is not None:
            t = pd.DataFrame(tr)
            t.insert(0, "genotype_class", m["genotype_class"])
            traj.append(t)
    return pd.DataFrame(rows), pd.concat(traj, ignore_index=True)


CHRNG_VARIANTS = ("m4_as_delivered", "prenatal_3d", "extended_default", "extended_no_feedback", "extended_fusion_locks")


def chrng_runs(cfg, p, starts, n_jobs=None):
    """CHRNG-type class (a_gamma = 0.2): untreated run and full rescue of the fetal receptor from each start week,
    in the four variants of the design plus the fusion-locks variant."""
    mods = rk.genotype_mods(rk.load_config(), "CHRNG_loss")
    base = {"m4_as_delivered": {"p": rk.base_params(), "m4": True}, "prenatal_3d": {"p": p, "postnatal": False},
            "extended_default": {"p": p}, "extended_no_feedback": {"p": p, "over": {"G_fb": 0.0}},
            "extended_fusion_locks": {"p": p, "over": {"fusion_locks": 1}}}
    jobs, meta = [], []
    for vname in CHRNG_VARIANTS:
        for t_on in [None] + list(starts):
            jobs.append({**base[vname], "mods": mods, "u_gamma_from": t_on})
            meta.append({"variant": vname, "rescue_start_week": np.nan if t_on is None else float(t_on)})
    res = rph.pmap(run_job, jobs, n_jobs)
    return pd.DataFrame([{**m, **r} for m, r in zip(meta, res)])


def chrng_summary(df, cfg):
    """Statements C1-C3 of the design for every variant (rescue starts at or after week 33 are not counted)."""
    thr, fus = cfg["definitions"]["cobb_threshold_deg"], cfg["definitions"]["fusion_threshold"]
    summ = []
    for vname in CHRNG_VARIANTS:
        d = df[df.variant == vname]
        un = d[d.rescue_start_week.isna()].iloc[0]
        resc = d[d.rescue_start_week.notna() & (d.rescue_start_week < 33)]
        ok_term = resc[resc.cobb_term_deg < thr]
        ok_end = resc[(~resc.terminated) & (resc.cobb_deg < thr) & (resc.phi_max < fus)]
        summ.append({"variant": vname,
                     "C1_collapse_by_week_20": bool(un.cobb_week20_deg >= thr and un.Pi_M_week20 < 1.0),
                     "cobb_week20_deg": float(un.cobb_week20_deg), "Pi_M_week20": float(un.Pi_M_week20),
                     "C2_overload_at_week_33": bool(un.cobb_week33_deg - un.cobb_week32_deg >= thr),
                     "cobb_week32_deg": float(un.cobb_week32_deg), "cobb_week33_deg": float(un.cobb_week33_deg),
                     "cobb_term_deg": float(un.cobb_term_deg), "phi_term": float(un.phi_term),
                     "cobb_end_deg": float(un.cobb_deg), "phi_end": float(un.phi_max),
                     "untreated_terminated": bool(un.terminated),
                     "C3_latest_rescue_start_cobb_term_lt_10": float(ok_term.rescue_start_week.max()) if len(ok_term) else np.nan,
                     "C3_latest_rescue_start_end_state_ok": (float(ok_end.rescue_start_week.max()) if len(ok_end) else np.nan)
                     if vname.startswith("extended") else np.nan})
    return pd.DataFrame(summ)
