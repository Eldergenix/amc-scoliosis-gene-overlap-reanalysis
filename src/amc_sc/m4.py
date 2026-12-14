"""Milestone M4 runner: growing Kirchhoff rod with mechanochemical kinetics (blueprint section 5).

    cd src && python -m amc_sc.m4          (or PYTHONPATH=src python -m amc_sc.m4)

regenerates every file in results/m4/.  The track uses no external data.  Three kinds of statement are
kept apart in every output: (i) verified mathematics, (ii) calibration, (iii) model predictions.
Set AMC_SC_JOBS to choose the number of worker processes; results do not depend on it.
"""
from __future__ import annotations

import json
import math
import shutil
import sys

import numpy as np
import pandas as pd

from . import PROCESSED, RESULTS
from . import rod_control as rc
from . import rod_kinetics as rk
from . import rod_phase as rp
from . import rod_verify as rv

OUT = RESULTS / "m4"


def _clean(o):
    """JSON-safe copy: numpy scalars to Python, non-finite floats to strings."""
    if isinstance(o, dict):
        return {str(k): _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, (np.bool_, bool)):
        return bool(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating, float)):
        f = float(o)
        if math.isnan(f):
            return None
        if math.isinf(f):
            return "inf" if f > 0 else "-inf"
        return f
    if isinstance(o, np.ndarray):
        return _clean(o.tolist())
    return o


def write_json(name, obj):
    (OUT / name).write_text(json.dumps(_clean(obj), indent=1, sort_keys=True) + "\n")


def build_targets(cfg, conv, table, gm, control, sens):
    t = cfg["targets"]
    g = gm.set_index("genotype_class")
    wt, my, ch = g.loc["WT"], g.loc["MYH3_gain"], g.loc["CHRNA1_loss"]
    planar = table[table["method"].str.startswith("planar") & (table["N_s"] == 60)]
    switch = float(table[table["method"].str.startswith("mode_switch") & (table["N_s"] == 60)]["kbar"].iloc[0])
    opt = control["a_MYH3_myosin_inhibitor"]["optimized"]
    distinct = bool(my["Pi_ax_at_T"] > wt["Pi_ax_at_T"] and my["Pi_E_at_T"] >= 0.9
                    and ch["Pi_ax_at_T"] < wt["Pi_ax_at_T"] and ch["Pi_E_at_T"] < 0.5)
    cal_note = ("CALIBRATION target, not validation: Pi_F_WT, Pi_pass, the MYH3 gain and the CHRNA1 residual activation "
                "were set by hand calculation so that this behaviour occurs; no parameter was changed after the first run.")
    targets = {
        "buckling_load_within_1pct_modes_1_to_3_N60": {
            "kind": "verified mathematics", "threshold": "max abs(relative error) < 0.01",
            "observed": float(planar["relative_error"].abs().max()), "met": bool(planar["relative_error"].abs().max() < 0.01)},
        "mode_switch_at_kbar_4_pm_0.1_N60": {
            "kind": "verified mathematics", "threshold": "abs(kbar_switch - 4) <= 0.1", "observed": switch, "met": bool(abs(switch - 4.0) <= 0.1)},
        "wt_cobb_lt_5deg": {"kind": "calibration", "threshold": f"Cobb(T) < {t['wt_cobb_lt_deg']} deg",
                            "observed": float(wt["cobb_deg_at_T"]), "met": bool(wt["cobb_deg_at_T"] < t["wt_cobb_lt_deg"]), "note": cal_note},
        "wt_fusion_lt_0.05": {"kind": "calibration", "threshold": f"max fusion < {t['wt_fusion_lt']}",
                              "observed": float(wt["fusion_max_at_T"]), "met": bool(wt["fusion_max_at_T"] < t["wt_fusion_lt"]), "note": cal_note},
        "myh3_uncontrolled_cobb_ge_20deg": {"kind": "calibration", "threshold": f"Cobb(T) >= {t['uncontrolled_cobb_ge_deg']} deg",
                                            "observed": float(my["cobb_deg_at_T"]), "met": bool(my["cobb_deg_at_T"] >= t["uncontrolled_cobb_ge_deg"]), "note": cal_note},
        "chrna1_uncontrolled_cobb_ge_20deg": {"kind": "calibration", "threshold": f"Cobb(T) >= {t['uncontrolled_cobb_ge_deg']} deg",
                                              "observed": float(ch["cobb_deg_at_T"]), "met": bool(ch["cobb_deg_at_T"] >= t["uncontrolled_cobb_ge_deg"]), "note": cal_note},
        "myh3_chrna1_distinct_mechanisms": {
            "kind": "calibration", "threshold": "MYH3: Pi_ax above wild type with Pi_E(T) >= 0.9; CHRNA1: Pi_ax below wild type with Pi_E(T) < 0.5",
            "observed": {"myh3_Pi_ax": float(my["Pi_ax_at_T"]), "myh3_Pi_E": float(my["Pi_E_at_T"]), "myh3_fusion": float(my["fusion_max_at_T"]),
                         "chrna1_Pi_ax": float(ch["Pi_ax_at_T"]), "chrna1_Pi_E": float(ch["Pi_E_at_T"]), "chrna1_fusion": float(ch["fusion_max_at_T"]),
                         "wt_Pi_ax": float(wt["Pi_ax_at_T"])}, "met": distinct, "note": cal_note},
        "myh3_optimized_cobb_lt_10deg": {"kind": "calibration", "threshold": f"Cobb(T) < {t['controlled_myh3_cobb_lt_deg']} deg under the optimized inhibitor schedule",
                                         "observed": float(opt["cobb_deg"]), "met": bool(opt["cobb_deg"] < t["controlled_myh3_cobb_lt_deg"]),
                                         "note": "Follows from the model structure: any dose that returns beta (1 - u) into the wild-type corridor restores the wild-type behaviour."},
        "myh3_optimized_fusion_lt_0.10": {"kind": "calibration", "threshold": f"max fusion < {t['controlled_myh3_fusion_lt']} under the optimized inhibitor schedule",
                                          "observed": float(opt["fusion_max"]), "met": bool(opt["fusion_max"] < t["controlled_myh3_fusion_lt"]),
                                          "note": "See myh3_optimized_cobb_lt_10deg."},
    }
    cal = sens["calibration_region"]
    targets["_calibration_summary"] = {
        "observed": {"parameters_set_with_the_targets_in_mind": ["Pi_F_WT", "Pi_pass", "beta (MYH3_gain)", "a_nmj (CHRNA1_loss)"],
                     "parameters_changed_after_first_run": 0,
                     "range_where_targets_hold_Pi_F_WT": cal["Pi_F_WT_range_where_targets_hold"],
                     "range_where_targets_hold_Pi_pass": cal["Pi_pass_range_where_targets_hold"],
                     "range_where_target_holds_beta_MYH3": cal["beta_MYH3_range_where_targets_hold"],
                     "range_where_target_holds_a_CHRNA1": cal["a_CHRNA1_range_where_targets_hold"],
                     "fraction_of_Pi_F_WT_x_Pi_pass_grid_with_all_targets": cal["Pi_F_WT_x_Pi_pass"]["fraction_all_targets"],
                     "fraction_of_global_samples_with_all_targets": sens["global"]["fraction_all_targets"]},
        "met": True, "kind": "bookkeeping (not a target)"}
    return targets


ALL_STEPS = ("verify", "genotypes", "phase", "control", "sensitivity")


def run(n_jobs=None, steps=ALL_STEPS):
    """Regenerate results/m4.  `steps` selects stages; a skipped stage is read back from its files on disk
    (the stages are deterministic, so a partial run reproduces what a full run writes)."""
    OUT.mkdir(parents=True, exist_ok=True)
    cfg = rk.load_config()
    shutil.copyfile(rk.CONFIG_PATH, OUT / "m4_rod_params.yaml")
    p = rk.base_params(cfg)
    write_json("derived_parameters.json", {k: p[k] for k in ("k_ecm", "M_WT", "g_axial", "D_H", "D_V", "c_bend")})

    # (i) verified mathematics
    if "verify" in steps:
        table, conv = rv.run_all(cfg)
        table.to_csv(OUT / "linear_buckling_validation.csv", index=False, float_format="%.10g")
        write_json("convergence.json", conv)
        print("[m4] verification written", flush=True)
    table = pd.read_csv(OUT / "linear_buckling_validation.csv")
    conv = json.loads((OUT / "convergence.json").read_text())

    # genotype classes (assumed maps -> model outputs)
    if "genotypes" in steps:
        t1 = pd.read_parquet(PROCESSED / "table1_categories.parquet")
        gm, traj = rp.genotype_mapping(cfg, t1)
        gm.to_csv(OUT / "genotype_mapping.csv", index=False, float_format="%.6g")
        traj.to_parquet(OUT / "genotype_trajectories.parquet", index=False)
        print("[m4] genotype mapping written", flush=True)
    gm = pd.read_csv(OUT / "genotype_mapping.csv")

    # (iii) phase diagram and corridor
    if "phase" in steps:
        df = rp.run_sweep(cfg, n_jobs)
        df.to_parquet(OUT / "mechanobiological_phase_diagram.parquet", index=False)
        grid_cor = rp.corridor_from_grid(df)
        grid_cor.to_csv(OUT / "stability_corridor_grid.csv", index=False, float_format="%.6g")
        cor = rp.corridor_table(cfg, n_jobs)
        cor.to_csv(OUT / "stability_corridor.csv", index=False, float_format="%.6g")
        wt_cor = cor[cor["varied"] == "wild_type"].iloc[0]
        write_json("phase_summary.json", {
            "statement_type": "model predictions of an uncalibrated-to-data dimensionless model; regime rules fixed beforehand",
            "n_points": int(len(df)), "regime_counts": df.groupby("regime").size().to_dict(),
            "regime_counts_by_kbar": {str(k): g.groupby("regime").size().to_dict() for k, g in df.groupby("kbar")},
            "terminated_early": int(df["terminated"].sum()),
            "termination_reasons": df[df["terminated"]].groupby("termination_reason").size().to_dict(),
            "curve_pattern_by_kbar": {str(k): g.groupby("curve_pattern").size().to_dict() for k, g in df.groupby("kbar")},
            "regime_by_curve_pattern": {str(k): g.groupby("regime").size().to_dict() for k, g in df.groupby("curve_pattern")},
            "points_with_branch_flags": int((df["branch_flags"] > 0).sum()),
            "points_with_supercritical_straight_steps": int((df["supercritical_straight_steps"] > 0).sum()),
            "max_newton_residual": float(df["max_residual"].max()),
            "half_waves_by_kbar_among_buckled": {str(k): g[g["regime"] != "homeostatic"].groupby("half_waves").size().to_dict()
                                                 for k, g in df.groupby("kbar")},
            "wild_type_corridor": {"Pi_min": float(wt_cor["Pi_min"]), "Pi_max": float(wt_cor["Pi_max"]),
                                   "analytic_growth_instability": [float(wt_cor["analytic_growth_Pi_min"]), float(wt_cor["analytic_growth_Pi_max"])],
                                   "analytic_euler": [float(wt_cor["analytic_euler_Pi_min"]), float(wt_cor["analytic_euler_Pi_max"])],
                                   "note": "numerical corridor: Cobb(T) < 10 deg and max fusion < 0.05 along Pi_F at wild-type Pi_E, Pi_delta, kbar; "
                                           "analytic values are steady-state thresholds of the perfect column (Pi_delta -> 0)"},
            "corridor_combinations_on_grid": int(len(grid_cor)), "corridor_exists_on_grid": int(grid_cor["exists"].sum()),
            "corridor_not_contiguous_on_grid": int((grid_cor["exists"] & ~grid_cor["contiguous"]).sum())})
        print("[m4] phase diagram written", flush=True)
    Pi_min_wt = json.loads((OUT / "phase_summary.json").read_text())["wild_type_corridor"]["Pi_min"]

    # control benchmarks
    if "control" in steps:
        ctraj, csum = rc.run_benchmarks(cfg, float(Pi_min_wt), n_jobs)
        ctraj.to_parquet(OUT / "optimal_control_trajectories.parquet", index=False)
        write_json("control_summary.json", csum)
        print("[m4] control benchmarks written", flush=True)
    csum = json.loads((OUT / "control_summary.json").read_text())

    # sensitivity
    if "sensitivity" in steps:
        write_json("sensitivity.json", rp.sensitivity(cfg, n_jobs))
        print("[m4] sensitivity written", flush=True)
    sens = json.loads((OUT / "sensitivity.json").read_text())

    targets = build_targets(cfg, conv, table, gm, csum, sens)
    write_json("m4_targets.json", targets)
    return targets


if __name__ == "__main__":
    tg = run(steps=tuple(sys.argv[1:]) or ALL_STEPS)
    for k, v in tg.items():
        if not k.startswith("_"):
            print(f"[m4] target {k}: observed {v['observed']} -> {'met' if v['met'] else 'UNMET'}")
    sys.exit(0)
