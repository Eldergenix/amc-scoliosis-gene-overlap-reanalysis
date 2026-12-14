"""M20 runner: three-dimensional, postnatal and closed-loop rod.  Regenerates every file under results/m20/.

MODELLING STEP.  PARAMETERS ARE NOT FITTED TO DATA; every output is a prediction of a dimensionless model,
conditional on the assumptions flagged in configs/m20_rod3d_params.yaml.  No p-value is produced.

Usage (from the repository root; `src` must be importable):
    python -c "import sys; sys.path.insert(0, 'src'); import amc_sc.m20 as m; m.run()"
Stage names may be given to `run(steps=...)`; a skipped stage is read back from its files.
Set AMC_SC_JOBS to choose the number of worker processes; results do not depend on it.
"""
from __future__ import annotations

import json
import shutil
import sys

import numpy as np
import pandas as pd

from . import PROCESSED, RESULTS
from . import rod3d_verify as v3
from . import rod_feedback as rf
from . import rod_kinetics as rk
from . import rod_postnatal as rpn
from . import rod_postnatal_phase as rpp
from .m4 import _clean

OUT = RESULTS / "m20"
NOT_FITTED = "parameters are not fitted to data; model prediction conditional on the stated assumptions"
ALL_STEPS = ("growth", "verify", "feedback", "genotypes", "chrng", "sweep", "summary")
SWEEPS = ("main", "planar_control", "unbalanced_variant")


def write_json(name, obj):
    (OUT / name).write_text(json.dumps(_clean(obj), indent=1, sort_keys=True) + "\n")


def _csv(df, name):
    df.to_csv(OUT / name, index=False, float_format="%.8g")


def stage_growth(cfg):
    t = rpn.build_growth_table()
    PROCESSED.mkdir(parents=True, exist_ok=True)
    t.to_parquet(rpn.GROWTH_PATH, index=False)
    p = rpn.base_params(cfg)
    rows = []
    for sex in (1, 2):
        age, lnl = rpn.growth_arrays(sex, t)
        pp = dict(p, growth_age=age, growth_lnl=lnl)
        th, ag = rpn.postnatal_grid(pp)
        q = t[t.sex_code == sex]
        for a in (0, 0.5, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20):
            rows.append({"sex_code": sex, "age_years": a, "L_joined_cm": float(np.interp(a * 12, q.age_months, q.L_joined_cm)),
                         "velocity_cm_per_year": float(np.interp(a * 12, q.age_months, q.velocity_cm_per_year)),
                         "g_frac_per_year": float(np.interp(a * 12, q.age_months, q.g_frac_per_year)),
                         "theta_dev_weeks_after_birth": float(np.interp(a, age, lnl) / p["g_axial"]),
                         "postnatal_steps_total": len(th), "source": "CDC 2000 growth charts, median (cited)",
                         "note": NOT_FITTED})
    _csv(pd.DataFrame(rows), "growth_curve.csv")


def stage_feedback(cfg):
    rows = []
    for G in (0.25, 0.5, 1.0, 1.5, 2.0, 3.0):
        for k in (-2.0, -1.0, -0.5, -0.25, 0.0, 0.25, 0.5, 0.75, 1.0):
            dc = rf.critical_delay(k, G)
            rows.append({"G": G, "k_min": k, "statically_stable": bool(G + k > 0), "D_c": dc,
                         "hopf_frequency_per_tv": rf.hopf_frequency(k, G) if np.isfinite(dc) and dc > 0 else np.nan,
                         "stabilizable_bound_1_over_abs_k": (1.0 / abs(k)) if k < 0 else np.inf, "note": NOT_FITTED})
    _csv(pd.DataFrame(rows), "feedback_margins.csv")
    ts = []
    for case in ("uniform", "curved"):
        pas, kset, start, kmin = (v3.onset_case_uniform if case == "uniform" else v3.onset_case_curved)(G=1.5)
        Dc = rf.critical_delay(kmin, 1.5)
        for fac in (0.9, 1.1):
            sim = rf.simulate_dde(pas, kset, 1.5, fac * Dc, m=20, n_delays=40, start=start)
            ts.append(pd.DataFrame({"case": case, "G": 1.5, "k_min": kmin, "D_c_linear": Dc, "D_over_Dc": fac,
                                    "t_over_tv": sim["t"], "deviation": sim["y"]}))
    pd.concat(ts, ignore_index=True).to_parquet(OUT / "feedback_onset_simulation.parquet", index=False)


def stage_chrng(cfg, p, n_jobs):
    pre = [float(v) for v in cfg["chrng"]["rescue_start_weeks"]]
    added = [9.0, 10.0, 11.0]                      # added after the first look at the pre-specified grid (labelled)
    df = rpp.chrng_runs(cfg, p, sorted(pre + added) + [33.0], n_jobs)
    df["rescue_grid"] = ["untreated" if np.isnan(v) else ("switch_week" if v == 33 else
                         ("prespecified" if v in pre else "added_after_first_look")) for v in df.rescue_start_week]
    summ = rpp.chrng_summary(df[df.rescue_grid != "added_after_first_look"], cfg)
    summ["latest_rescue_start_incl_added_weeks"] = rpp.chrng_summary(df, cfg)["C3_latest_rescue_start_cobb_term_lt_10"].values
    df["note"] = NOT_FITTED
    summ["note"] = NOT_FITTED
    _csv(df, "chrng_course.csv")
    _csv(summ, "chrng_summary.csv")


def regime_fractions(reg):
    rows = []
    for sweep, d in reg.groupby("sweep", sort=False):
        groups = [("all", "all", d)] + [(ax, v, g) for ax in ("D_delay", "kbar", "Pi_G_adult", "G_fb", "Pi_delta", "Pi_F")
                                         for v, g in d.groupby(ax)]
        for ax, v, g in groups:
            row = {"sweep": sweep, "axis": ax, "value": v, "n_rows": len(g)}
            for r in rpn.REGIMES:
                row[f"n_{r}"] = int((g.regime == r).sum())
                row[f"frac_{r}"] = float((g.regime == r).mean())
            row["n_double_curve_no_fusion_indicator"] = int(g.double_curve_no_fusion.sum())
            row["n_indicator_20deg"] = int(g.double_curve_no_fusion_20deg.sum())
            row["n_indicator_balanced"] = int(g.balanced.sum())
            rows.append(row)
    return pd.DataFrame(rows)


def build_answer(cfg, reg):
    out = {"question": "Does a double curve without fusion appear in the 3D, postnatal, closed-loop rod model?",
           "statement_type": NOT_FITTED,
           "definition": {"double_curve": "at least one coronal curve of each sign with Cobb-like angle >= 10 deg at age 20 y "
                                          "(curves = monotone stretches of the coronal tangent angle, reversal threshold 1 deg)",
                          "without_fusion": "max fusion indicator < 0.05",
                          "indicator": "run reached age 20 y, reflex loop stable at the delay considered, double curve, no fusion",
                          "fixed_before_sweep": True, "design_logged_utc": cfg["meta"]["design_logged_utc"]},
           "m4_reference": "0 of 4,680 sweep points in M4 (planar, prenatal, open loop)", "sweeps": {}}
    for sweep, d in reg.groupby("sweep", sort=False):
        ind = d[d.double_curve_no_fusion]
        runs_any = ind.run_id.nunique()
        d0 = d[d.D_delay == 0.0]
        s = {"n_rows": int(len(d)), "n_runs": int(d.run_id.nunique()),
             "rows_with_indicator": int(len(ind)), "fraction_of_rows": float(len(ind) / len(d)),
             "runs_with_indicator_at_any_delay": int(runs_any), "fraction_of_runs": float(runs_any / d.run_id.nunique()),
             "runs_with_indicator_at_zero_delay": int(d0.double_curve_no_fusion.sum()),
             "rows_with_indicator_20deg": int(d.double_curve_no_fusion_20deg.sum()),
             "rows_with_indicator_balanced": int(d.balanced.sum()),
             "rows_with_indicator_hypotonic": int((d.double_curve_no_fusion & d.hypotonic).sum()),
             "regime_fractions_rows": {r: float((d.regime == r).mean()) for r in rpn.REGIMES},
             "regime_counts_rows": {r: int((d.regime == r).sum()) for r in rpn.REGIMES},
             "regime_counts_runs_zero_delay": {r: int((d0.regime == r).sum()) for r in rpn.REGIMES},
             "double_curve_with_fusion_runs_zero_delay": int(((d0.double_curve > 0) & (d0.phi_max >= 0.05) & ~d0.terminated).sum()),
             "runs_stopped_before_age_20": int(d0.terminated.sum()),
             "stopped_runs_with_double_shape_at_the_stop_not_classified": int((d0.terminated & (d0.double_curve > 0)).sum()),
             "runs_closed_loop_G_gt_0": int((d0.G_fb > 0).sum()),
             "runs_with_indicator_closed_loop_G_gt_0": int((d0.double_curve_no_fusion & (d0.G_fb > 0)).sum()),
             "runs_open_loop_G_eq_0": int((d0.G_fb == 0).sum()),
             "runs_with_indicator_open_loop_G_eq_0": int((d0.double_curve_no_fusion & (d0.G_fb == 0)).sum()),
             "max_newton_residual": float(d0.max_residual.max()), "runs_with_branch_flags": int((d0.branch_flags > 0).sum())}
        if len(ind):
            i0 = ind[ind.D_delay == ind.D_delay.min()]
            s["indicator_runs_by_axis_at_smallest_delay"] = {ax: {str(k): int(v) for k, v in i0.groupby(ax).size().items()}
                                                             for ax in ("kbar", "Pi_G_adult", "G_fb", "Pi_delta", "Pi_F")}
            s["indicator_curve_angles_deg"] = {"smaller_curve_min": float(i0[["curve_pos_deg", "curve_neg_deg"]].min(axis=1).min()),
                                               "smaller_curve_max": float(i0[["curve_pos_deg", "curve_neg_deg"]].min(axis=1).max()),
                                               "larger_curve_max": float(i0[["curve_pos_deg", "curve_neg_deg"]].max(axis=1).max())}
            s["indicator_axial_rotation_deg_range"] = [float(i0.axial_rot_max_deg.min()), float(i0.axial_rot_max_deg.max())]
            s["indicator_onset_age_years_range"] = [float(i0.age_cobb10.min()), float(i0.age_cobb10.max())]
            s["indicator_runs_with_prenatal_onset"] = int(i0.age_cobb10.isna().sum())
        out["sweeps"][sweep] = s
    m = out["sweeps"]["main"]
    out["answer"] = ("yes" if m["rows_with_indicator"] > 0 else "no")
    out["answer_statement"] = (
        f"Main sweep (3D, postnatal): {m['rows_with_indicator']} of {m['n_rows']} run-delay rows "
        f"({100 * m['fraction_of_rows']:.2f} %) and {m['runs_with_indicator_at_any_delay']} of {m['n_runs']} runs "
        f"({100 * m['fraction_of_runs']:.2f} %) end as a double curve without fusion; "
        f"{m['runs_with_indicator_closed_loop_G_gt_0']} of {m['runs_closed_loop_G_gt_0']} runs with the reflex loop closed (G > 0) "
        f"and {m['runs_with_indicator_open_loop_G_eq_0']} of {m['runs_open_loop_G_eq_0']} runs without it (G = 0).")
    out["indicator_refinement"] = indicator_refinement(cfg, reg)
    return out


def indicator_refinement(cfg, reg, max_runs=10):
    """Runs with the primary indicator, repeated on a finer mesh and with a halved step (added after the sweep;
    a numerical-robustness check, not a new analysis).  At most `max_runs` runs, largest smaller-curve angle first."""
    ind = reg[reg.double_curve_no_fusion].drop_duplicates("run_id").copy()
    ind["smaller"] = ind[["curve_pos_deg", "curve_neg_deg"]].min(axis=1)
    ind = ind.sort_values(["smaller", "run_id"], ascending=[False, True]).head(max_runs)
    p = rpn.base_params(cfg)
    rows = []
    for _, r in ind.iterrows():
        over = {"kbar": float(r.kbar), "Pi_delta_WT": float(r.Pi_delta), "Pi_G_adult": float(r.Pi_G_adult),
                "G_fb": float(r.G_fb), "sag_on": int(r.sag_on), "sag_balanced": int(r.sag_balanced)}
        mods = {"beta": float(r.Pi_F) / p["Pi_F_WT"]}
        for label, kw in (("N=60, step 0.25 (sweep)", {}), ("N=120, step 0.25", {"N": 120}),
                          ("N=60, step 0.125", {"dt": 0.125, "dtheta": 0.125})):
            s = rpn.simulate(dict(p, **over), mods, track_kmin=False, **kw)
            f = s["final"]
            rows.append({"sweep": r.sweep, "run_id": int(r.run_id), "Pi_F": float(r.Pi_F), **over, "resolution": label,
                         "curve_pos_deg": f["curve_pos_deg"], "curve_neg_deg": f["curve_neg_deg"], "phi_max": f["phi_max"],
                         "axial_rot_max_deg": f["axial_rot_max_deg"], "age_cobb10": f["age_cobb10"],
                         "indicator": rpn.double_curve_without_fusion(dict(f, Dc_min=np.inf), s["status"]["terminated"],
                                                                      0.0, cfg["definitions"])})
    return rows


def predictions_table(cfg, ans, gm, chs, reg, conv):
    """Predictions with their assumptions and the measurement that would test each (values read from the results)."""
    m = ans["sweeps"]["main"]
    pc = ans["sweeps"]["planar_control"]
    d0 = reg[(reg.sweep == "main") & (reg.D_delay == 0.0)]
    g = gm[gm.variant == "extended_default"].set_index("genotype_class")
    ch = chs.set_index("variant")
    prog = d0[(~d0.terminated) & (d0.cobb_deg >= 10.0) & d0.age_cobb10.notna()]
    late = prog[prog.age_cobb10 >= 1.0]
    share_after10 = ((late.cobb_deg - late.cobb_age10_deg) / late.cobb_deg).median() if len(late) else np.nan
    unstable = reg[(reg.sweep == "main") & (reg.G_fb > 0)].groupby("D_delay").feedback_unstable.mean()
    ax = d0[(~d0.terminated) & (d0.cobb_deg >= 10.0) & (d0.cobb_deg < 90.0)]   # descriptor valid below 90 deg only
    slope = float(np.polyfit(ax.cobb_deg, ax.axial_rot_max_deg, 1)[0]) if len(ax) > 2 else np.nan
    P = []

    def add(pid, pred, value, assumptions, test, kind):
        P.append({"id": pid, "prediction": pred, "model_value": value, "assumptions": assumptions,
                  "measurement_that_would_test_it": test, "kind": kind, "note": NOT_FITTED})

    add("P1", "A double curve (two opposite-sign coronal curves, each >= 10 deg) without fusion at skeletal maturity "
              + ("occurs in a small part of the swept parameter space of the 3D, postnatal rod" if m["rows_with_indicator"]
                 else "does not occur anywhere in the swept parameter space of the 3D, postnatal, closed-loop rod"),
        f"{m['rows_with_indicator']} of {m['n_rows']} run-delay rows; {m['runs_with_indicator_at_any_delay']} of {m['n_runs']} runs "
        f"({m['runs_with_indicator_closed_loop_G_gt_0']} of {m['runs_closed_loop_G_gt_0']} with reflex gain G > 0, "
        f"{m['runs_with_indicator_open_loop_G_eq_0']} of {m['runs_open_loop_G_eq_0']} with G = 0); "
        f"planar control {pc['runs_with_indicator_at_any_delay']} of {pc['n_runs']} runs; "
        f"unbalanced-sagittal variant {ans['sweeps']['unbalanced_variant']['runs_with_indicator_at_any_delay']} of "
        f"{ans['sweeps']['unbalanced_variant']['n_runs']} runs",
        "pinned-roller ends; Winkler foundation anchored to the programmed sagittal shape; kinetics on a growth-coupled clock; "
        "reflex gain equal on bending and twist; sweep grid of CHANGELOG_m20.md section 1.5",
        "Curve-pattern counts (single vs double, with vs without vertebral fusion) in a genotyped cohort followed to maturity, "
        "stratified by trunk tone and by a measure of lateral tissue support",
        "pre-registered question")
    add("P2", "The reflex loop can hold a passively unstable column only if the delay is shorter than the e-folding time of the "
              "passive instability: |k_min| tau / t_v < 1; for a given gain the largest stable delay is "
              "arccos(-k_min/G)/sqrt(G^2 - k_min^2) t_v",
        "exact for the linearized loop; nonlinear rod integration agrees within "
        f"{100 * max(conv['onset_uniform']['relative_error'][1], conv['onset_curved']['relative_error'][1]):.2f} % (20 steps per delay)",
        "Kelvin-Voigt tissue, inertia neglected; reflex couple proportional to local stiffness; one delay for all levels",
        "Trunk perturbation experiments giving reflex delay and gain together with the passive relaxation time of the trunk; "
        "onset frequency of postural oscillation near sqrt(G^2 - k_min^2)/t_v",
        "verified mathematics")
    add("P3", "Fraction of closed-loop runs in which the reflex loop becomes unstable at some age, by delay D = tau/t_v",
        "; ".join(f"D={k:g}: {100 * v:.1f} %" for k, v in unstable.items()),
        "as P2; quasi-static slow scale; k_min evaluated at every postnatal step",
        "Age at which postural tremor or loss of trunk control appears in conditions with slowed proprioceptive conduction",
        "sweep result")
    add("P4", "Among runs that pass 10 deg after the first year of life, the median share of the final angle acquired after age 10 y",
        f"{100 * share_after10:.1f} % of the final angle ({len(late)} runs)" if len(late) else "no such run",
        "BY CONSTRUCTION of assumption A-clock (all remodelling rates proportional to the fractional growth rate); CDC median "
        "stature stands in for spine length; cross-sectional medians flatten the individual pubertal spurt",
        "Longitudinal Cobb angle against height velocity in individual patients", "by construction")
    add("P5", "Coronal curves in the 3D model carry axial rotation through geometric twist-bend coupling with the sagittal profile",
        f"{slope:.3f} deg of axial rotation per deg of total Cobb angle (least-squares slope over {len(ax)} runs with 10 deg <= total Cobb < 90 deg at age 20 y)",
        "geometric coupling only (diagonal stiffness, EI_2 = 2 EI_1, GJ = 0.75 EI_1); sagittal curves of 30 deg",
        "Apical vertebral rotation against Cobb angle in 3D radiographic reconstructions, by sagittal profile", "sweep result")
    add("P6", "CHRNG-type course in the extended model: hypotonic collapse by week 20 and overload at the receptor switch persist "
              "in 3D; the rescue window closes earlier than in M4",
        f"Cobb(week 20) {ch.loc['prenatal_3d', 'cobb_week20_deg']:.1f} deg (M4 {ch.loc['m4_as_delivered', 'cobb_week20_deg']:.1f}); "
        f"week 32 -> 33: {ch.loc['prenatal_3d', 'cobb_week32_deg']:.1f} -> {ch.loc['prenatal_3d', 'cobb_week33_deg']:.1f} deg; "
        f"latest rescue start with Cobb(term) < 10 deg on the pre-specified grid: week "
        f"{ch.loc['prenatal_3d', 'C3_latest_rescue_start_cobb_term_lt_10']:g} (M4: week "
        f"{ch.loc['m4_as_delivered', 'C3_latest_rescue_start_cobb_term_lt_10']:g}); with the added weeks 9-11: week "
        f"{ch.loc['prenatal_3d', 'latest_rescue_start_incl_added_weeks']:g}",
        "a_gamma = 0.2 before week 33 (assumed); step switch at week 33; rescue = full restoration of the fetal receptor",
        "Longitudinal fetal ultrasound of spine curvature in CHRNG-related disease; timing of any prenatal intervention in an animal model",
        "re-examination of an M4 prediction")
    add("P7", "After birth, with the default reflex gain, prenatal curves of the CHRNG-, MYH3- and TNNI2-type classes regress in the "
              "primary model, because the fusion indicator has no mechanical effect; with fused levels keeping their shape they persist",
        f"CHRNG-type total Cobb at age 20 y: {ch.loc['extended_default', 'cobb_end_deg']:.1f} deg (primary), "
        f"{ch.loc['extended_fusion_locks', 'cobb_end_deg']:.1f} deg (fusion-locks variant), "
        f"{ch.loc['extended_no_feedback', 'cobb_end_deg']:.1f} deg (no reflex)",
        "fusion indicator is diagnostic only (M4); variant: growth modulation multiplied by (1 - fusion); both are assumptions",
        "Postnatal course of congenital curves with and without vertebral fusion", "model limitation made explicit")
    add("P8", "Class maps that were homeostatic at term can progress after birth: ZC4H2-type loss of drive",
        f"total Cobb {g.loc['ZC4H2_loss', 'cobb_term_deg']:.1f} deg at term, {g.loc['ZC4H2_loss', 'cobb_deg']:.1f} deg at age 20 y, "
        f"fusion {g.loc['ZC4H2_loss', 'phi_max']:.3f}, axial rotation {g.loc['ZC4H2_loss', 'axial_rot_max_deg']:.1f} deg",
        "a_nmj = 0.4 (assumed M4 map); defaults Pi_G = 1, G = 1", "Age of onset and progression of scoliosis in ZC4H2-associated disease",
        "genotype map (assumption)")
    return pd.DataFrame(P)


def primary_test(cfg):
    return {"step": "M20", "question": "Does a double curve without fusion appear in the 3D, postnatal, closed-loop rod model?",
            "primary_test": "none: modelling step; predictions conditional on stated assumptions; verification gates only",
            "design_logged_utc": cfg["meta"]["design_logged_utc"], "n_total": None, "n_by_group": None,
            "effect_name": None, "effect": None, "ci95": [None, None], "p_value": None, "outcome": "not assessable",
            "reason_if_not_assessable": "modelling step: verification gates only", "covariate_adjusted": False,
            "caveats": ["parameters are not fitted to data", "no p-value is produced by this step",
                        "the answer to the pre-registered question is in double_curve_answer.json"]}


def run(n_jobs=None, steps=ALL_STEPS):
    """Regenerate results/m20 (deterministic; offline from the cached CDC files)."""
    OUT.mkdir(parents=True, exist_ok=True)
    cfg = rpn.load_config()
    shutil.copyfile(rpn.CONFIG_PATH, OUT / "m20_rod3d_params.yaml")
    if "growth" in steps:
        stage_growth(cfg)
        print("[m20] growth curve written", flush=True)
    p = rpn.base_params(cfg)
    write_json("derived_parameters.json", {"statement_type": NOT_FITTED, "g_fetal_per_week": p["g_axial"],
                                           "postnatal_steps": len(rpn.postnatal_grid(p)[0]),
                                           "postnatal_developmental_weeks": float(rpn.postnatal_grid(p)[0][-1] - p["T_gest_weeks"]),
                                           "k_ecm": p["k_ecm"], "M_WT": p["M_WT"]})
    if "verify" in steps:
        write_json("verification.json", v3.run_all())
        print("[m20] verification written", flush=True)
    conv = json.loads((OUT / "verification.json").read_text())
    if "feedback" in steps:
        stage_feedback(cfg)
        print("[m20] feedback tables written", flush=True)
    if "genotypes" in steps:
        gm, traj = rpp.genotype_table(cfg, p, n_jobs)
        gm["note"] = NOT_FITTED
        _csv(gm, "genotype_mapping_extended.csv")
        traj.to_parquet(OUT / "genotype_trajectories.parquet", index=False)
        print("[m20] genotype table written", flush=True)
    gm = pd.read_csv(OUT / "genotype_mapping_extended.csv")
    if "chrng" in steps:
        stage_chrng(cfg, p, n_jobs)
        print("[m20] CHRNG course written", flush=True)
    chs = pd.read_csv(OUT / "chrng_summary.csv")
    if "sweep" in steps:
        runs = pd.concat([rpp.run_sweep(cfg, p, w, n_jobs) for w in SWEEPS], ignore_index=True)
        runs["run_id"] = np.arange(len(runs))
        reg = rpp.with_delays(runs, cfg)
        reg["note"] = NOT_FITTED
        reg.to_parquet(OUT / "sweep_regimes.parquet", index=False)
        print("[m20] sweep written", flush=True)
    reg = pd.read_parquet(OUT / "sweep_regimes.parquet")
    if "summary" in steps:
        _csv(regime_fractions(reg), "sweep_regime_fractions.csv")
        ans = build_answer(cfg, reg)
        write_json("double_curve_answer.json", ans)
        _csv(predictions_table(cfg, ans, gm, chs, reg, conv), "predictions.csv")
        write_json("m20_primary_test.json", primary_test(cfg))
        print("[m20] summary written", flush=True)
    return json.loads((OUT / "double_curve_answer.json").read_text())


if __name__ == "__main__":
    a = run(steps=tuple(sys.argv[1:]) or ALL_STEPS)
    print("[m20]", a["answer_statement"])
