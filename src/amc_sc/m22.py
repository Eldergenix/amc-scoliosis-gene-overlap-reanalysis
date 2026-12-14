"""Step M22 runner: cross-bridge model and the variant-to-spine chain (modelling step; predictions only).

`run()` regenerates every file under results/m22/ offline from the cache (data/raw/external/m22/, the curated
tables data/processed/m22_variant_*_curated.csv, the M4 / M19 / M20 rod modules and the M21 stability table).
Stages: sources, xbridge, chain, uncertainty, stability, validation, summary.  Seed 42.  Results do not depend on
AMC_SC_JOBS (default 1: serial; process pools do not work inside a notebook kernel in this sandbox).
"""
from __future__ import annotations

import json
import os

import numpy as np
import pandas as pd

from . import PROCESSED, RESULTS
from . import rod_kinetics as rk
from . import rod_phase as rph
from . import xb_chain as xc
from . import xb_sources as xs
from . import xbridge as xb

OUT = RESULTS / "m22"
SEED = 42
N_BASE = 1024
N_BOOT = 1000
DESIGN_UTC = "2026-11-30T18:09:19Z"
ADDENDUM_UTC = "2026-11-30T18:50:22Z"
ALL_STAGES = ("sources", "xbridge", "chain", "uncertainty", "stability", "validation", "summary")
HUBS = {"MYH3": "HGNC:7573", "TNNI2": "HGNC:11946"}
V1_MIN_PAIRS, V1_MIN_PER_CLASS, V1S_MIN_VARIANTS, V2_MIN_PER_CLASS = 8, 3, 6, 5
NOTE = xc.DISCLAIMER


def _jobs():
    return max(1, int(os.environ.get("AMC_SC_JOBS", "1")))


def _csv(df, name):
    OUT.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT / name, index=False, float_format="%.10g", lineterminator="\n")


def _json(obj, name):
    OUT.mkdir(parents=True, exist_ok=True)

    def clean(o):
        if isinstance(o, dict):
            return {str(k): clean(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [clean(v) for v in o]
        if isinstance(o, (np.floating, float)):
            return None if not np.isfinite(o) else float(f"{float(o):.10g}")
        if isinstance(o, (np.integer,)):
            return int(o)
        if isinstance(o, (np.bool_,)):
            return bool(o)
        return o

    (OUT / name).write_text(json.dumps(clean(obj), indent=2, sort_keys=True) + "\n")


def corridor_edges():
    c = pd.read_csv(RESULTS / "m4" / "stability_corridor.csv")
    w = c[c["varied"] == "wild_type"].iloc[0]
    return float(w["Pi_min"]), float(w["Pi_max"])


# ---------------------------------------------------------------------------------------------------
# Stage: sources
# ---------------------------------------------------------------------------------------------------
def stage_sources():
    cur = xs.load_curated()
    ver = xs.verify(cur)
    ok = ver.groupby("measurement_id").agg(quotes_verified=("quote_in_cached_text", "all"),
                                           values_in_quotes=("value_in_quote", "all"),
                                           image_cached=("image_cached", "all")).reset_index()
    rat = xc.measurement_ratios(cur)
    tab = cur.merge(rat, on="measurement_id", how="left").merge(ok, on="measurement_id", how="left")
    tab = tab.rename(columns={"ratio": "ratio_mut_over_wt", "cv": "ratio_cv"})
    tab["verification"] = np.where(tab["source_form"] == "table_image",
                                   "table cell read from the cached image; corroborating sentence verified in the cached text",
                                   "verbatim quote verified in the cached text")
    _csv(tab, "variant_kinetics_sources.csv")
    scr = xs.screening_table(("K1", "K2", "P1", "P2"))
    _csv(scr, "literature_screening.csv")
    not_modelled = pd.DataFrame([
        {"gene": "TNNI2", "hgnc_id": HUBS["TNNI2"], "source": "Robinson et al. 2007, PMID 17194691, doi:10.1096/fj.06-6899com",
         "status": "not modelled", "reason": "closed access: no full text retrievable; the abstract states increased calcium "
                                              "sensitivity for Arg174Gln and Arg156ter without a number"},
        {"gene": "MYH3", "hgnc_id": HUBS["MYH3"], "source": "Das et al. 2019, PMID 30826400 (Drosophila)",
         "status": "not modelled", "reason": "no numeric value for a specific substitution in the retrieved text (figures only)"},
        {"gene": "MYH3", "hgnc_id": HUBS["MYH3"], "source": "Whittle et al. 2020, PMID 33016623 (zebrafish smyhc1 R673H)",
         "status": "not modelled", "reason": "no numeric kinetic or force value in the retrieved text (figures only)"},
        {"gene": "MYH3", "hgnc_id": HUBS["MYH3"], "source": "Vogel et al. 2024, PMID 39054317 (UNC-45 folding)",
         "status": "not modelled", "reason": "reports impaired chaperone-assisted folding of a Freeman-Sheldon variant; "
                                              "no kinetic or force ratio in the retrieved text"}])
    _csv(not_modelled, "sources_not_modelled.csv")
    return tab


# ---------------------------------------------------------------------------------------------------
# Stage: xbridge (verification of the cross-bridge model; gates X1-X5)
# ---------------------------------------------------------------------------------------------------
def stage_xbridge():
    g2 = xc.G2_OVER_LAMBDA
    out = {"scheme": "Huxley 1957 two-state, strain-dependent (see src/amc_sc/xbridge.py)",
           "half_time_constant_c": xb.HALF_TIME_CONSTANT, "note": "verification of mathematics; no biology"}
    # X1 isometric steady state, rise, relaxation (numerical solver against closed forms)
    x1 = []
    cons = 0.0
    lo_hi = [0.0, 0.0]
    times = np.array([0.25, 0.5, 1.0, 2.0, 5.0, 10.0, 40.0])

    def isometric_errors(F1, nx):
        f1, g1 = F1, 1.0 - F1
        F0 = xb.isometric_force(f1, g1)
        s = xb.HuxleySolver(f1, g1, g2, nx=nx, x_lo=-2.0 / nx, x_hi=1.0 + 2.0 / nx)
        rise = s.run_isometric(times)
        e_rise = float(np.max(np.abs(rise / (F0 * xb.rise(times, f1, g1)) - 1.0)))
        s.step_isometric(1e12)                       # the approach to the steady state is algebraic, 2 / (lambda t)^2
        e_ss = abs(s.force() / F0 - 1.0)
        rel = s.run_isometric(times, a=0.0)
        e_rel = float(np.max(np.abs(rel / (F0 * xb.relax(times, g1)) - 1.0)))
        return e_ss, e_rise, e_rel, s

    for F1 in (0.25, 0.5, 0.8):
        e_ss, e_rise, e_rel, s = isometric_errors(F1, 100000)
        coarse = isometric_errors(F1, 20000)
        cons = max(cons, s.max_conservation_error)
        lo_hi = [min(lo_hi[0], s.min_att), max(lo_hi[1], s.max_att)]
        x1.append({"F1w": F1, "cells_per_h": 100000, "rel_error_steady_state": e_ss, "rel_error_rise": e_rise,
                   "rel_error_relaxation": e_rel, "rel_error_relaxation_20000_cells": coarse[2],
                   "observed_order_relaxation": float(np.log(coarse[2] / e_rel) / np.log(5.0)) if e_rel > 0 else None})
    out["X1_isometric"] = {"cases": x1, "tolerance": 1e-8,
                           "note": "time integration is exact; the remaining error is the midpoint quadrature of the force "
                                   "integral over strain (second order in the cell width), largest where the force has "
                                   "decayed to 0.2 % of F0",
                           "max_error": max(max(c["rel_error_steady_state"], c["rel_error_rise"], c["rel_error_relaxation"]) for c in x1)}
    # X2 force-velocity relation
    x2 = []
    for F1 in (0.25, 0.5, 0.8):
        f1, g1 = F1, 1.0 - F1
        vm = xb.v_max(f1, g1, g2)
        for frac in (0.1, 0.25, 0.5, 0.75, 0.9):
            v = frac * vm
            exact = float(xb.force_velocity(v, f1, g1, g2))
            errs = {}
            for nx in (400, 1000, 2000):
                P, s = xb.numeric_force_velocity(v, f1, g1, g2, nx=nx)
                errs[nx] = abs(P - exact)
                cons = max(cons, s.max_conservation_error)
                lo_hi = [min(lo_hi[0], s.min_att), max(lo_hi[1], s.max_att)]
            order = float(np.log(errs[400] / errs[2000]) / np.log(5.0)) if errs[2000] > 0 else float("inf")
            x2.append({"F1w": F1, "v_over_vmax": frac, "P_exact": exact, "abs_error_nx400": errs[400],
                       "abs_error_nx1000": errs[1000], "abs_error_nx2000": errs[2000], "observed_order": order})
    out["X2_force_velocity"] = {"cases": x2, "tolerance_nx2000": 2e-3, "min_order_required": 0.9,
                                "max_error_nx2000": max(c["abs_error_nx2000"] for c in x2),
                                "min_observed_order": min(c["observed_order"] for c in x2),
                                "P_at_vmax": [abs(float(xb.force_velocity(xb.v_max(F1, 1 - F1, g2), F1, 1 - F1, g2))) for F1 in (0.25, 0.5, 0.8)],
                                "P_at_v_to_0": float(xb.force_velocity(1e-9, 0.5, 0.5, g2)),
                                "v_max_in_units_of_h_lambda": {str(F1): xb.v_max(F1, 1 - F1, g2) for F1 in (0.25, 0.5, 0.8)}}
    out["X3_conservation"] = {"max_abs_attached_plus_detached_minus_1": cons, "tolerance": 1e-12,
                              "min_attached": lo_hi[0], "max_attached": lo_hi[1]}
    # X4 periodic activation
    x4 = []
    for F1 in (0.25, 0.5, 0.8):
        for name, pat in xc.PATTERNS.items():
            if pat is None:
                continue
            a = xb.periodic_force(F1, 1 - F1, *pat)["mean"]
            b = xb.periodic_force_bruteforce(F1, 1 - F1, *pat)
            x4.append({"F1w": F1, "pattern": name, "closed_form": a, "brute_force": b, "rel_error": abs(a / b - 1.0)})
    out["X4_periodic"] = {"cases": x4, "tolerance": 1e-8, "max_error": max(c["rel_error"] for c in x4),
                          "limit_T_on_infinite_over_F0": xb.periodic_force(0.5, 0.5, 1e9, 1.0)["mean"] / xb.isometric_force(0.5, 0.5),
                          "limit_T_off_infinite": xb.periodic_force(0.5, 0.5, 1.0, 1e12)["mean"]}
    # X5 parameter solution round trip
    worst = 0.0
    for F1 in xc.F1W_GRID:
        for pg, pj in ((0.9, 0.5), (0.3, 0.2), (1.2, 0.03), (0.5, 0.4)):
            if pj * F1 < pg:
                f1m, g1m = xb.solve_case_A(pg, pj, F1)
                r = xb.ratios_from_parameters(f1m, g1m, F1)
                worst = max(worst, abs(r["phi_g"] / pg - 1), abs(r["phi_J"] / pj - 1))
        f1m, g1m = xb.solve_case_B(0.3, 0.6, F1) if 0.6 > 0.3 * (1 - F1) else (None, None)
        if f1m is not None:
            r = xb.ratios_from_parameters(f1m, g1m, F1)
            worst = max(worst, abs(r["phi_g"] / 0.3 - 1), abs(r["phi_lambda"] / 0.6 - 1))
    out["X5_round_trip"] = {"max_rel_error": worst, "tolerance": 1e-12}
    _json(out, "xbridge_verification.json")
    return out


# ---------------------------------------------------------------------------------------------------
# Stage: chain (point predictions)
# ---------------------------------------------------------------------------------------------------
def point_table():
    """All point predictions of the cross-bridge link (no rod yet)."""
    cur = xs.load_curated()
    inputs = xc.row_inputs(cur)
    rows = []
    for rid, inp in inputs.items():
        base = {k: inp[k] for k in ("row_id", "gene", "hgnc_id", "protein_change", "chain", "source_key", "species", "mixture")}
        base["m_mutant_fraction"] = inp["m"]
        base["phi_S_measured"] = inp["S"]["ratio"] if inp["S"] else np.nan
        variants = []
        if inp["case"] in ("A", "B", "D_only"):
            variants.append(("K", True))
            if inp["U"]:
                variants.append(("K_without_U", False))
        grid = [(f, "central" if f == xc.F1W_CENTRAL else "grid") for f in xc.F1W_GRID]
        if inp["F1w_source"] is not None:
            grid.append((inp["F1w_source"], "source_duty_ratio"))
        for cv, use_U in variants:
            for F1w, kind in grid:
                for di in range(len(inp["D"])):
                    sol = xc.point_solution(inp, F1w, di, use_U)
                    pats = xc.PATTERN_NAMES if di == 0 else ("tet",)
                    ro = xc.kinetic_readouts(sol["f1m"], sol["g1m"], F1w, sol["phi_u"]) if sol["feasible"] else {}
                    for pat in pats:
                        row = dict(base, chain_variant=cv, F1w=F1w, F1w_kind=kind, d_proxy=sol["d_proxy"],
                                   d_proxy_rank="central" if di == 0 else "alternative", pattern=pat, case=inp["case"],
                                   feasible=sol["feasible"], reason=sol["reason"], phi_g=sol["phi_g"], phi_J=sol["phi_J"],
                                   phi_lambda=sol["phi_lambda"], phi_u=sol["phi_u"], f1m=sol["f1m"], g1m=sol["g1m"])
                        for k in ("duty_mut", "phi_F_isometric", "half_rise_ratio", "half_relax_ratio", "turnover_ratio",
                                  "vmax_ratio", "residual_over_peak_int_2_2", "residual_over_peak_wt_int_2_2"):
                            row[k] = ro.get(k, np.nan)
                        if sol["feasible"]:
                            pf = float(xc.force_ratio_pattern(sol["f1m"], sol["g1m"], F1w, pat, sol["phi_u"]))
                            row["phi_force_pattern"] = pf
                            row["beta"] = float(xc.beta_mixture(pf, inp["m"]))
                        else:
                            row["phi_force_pattern"], row["beta"] = np.nan, np.nan
                        row["is_central"] = bool(cv == "K" and kind == "central" and di == 0 and pat == "tet")
                        rows.append(row)
        if inp["S"]:
            row = dict(base, chain_variant="S_measured_force", F1w=np.nan, F1w_kind="not used", d_proxy=inp["S"]["id"],
                       d_proxy_rank="central", pattern="tet", case=inp["case"], feasible=True, reason="",
                       phi_force_pattern=inp["S"]["ratio"], beta=float(xc.beta_mixture(inp["S"]["ratio"], inp["m"])),
                       is_central=bool(inp["case"] == "S_only"))
            rows.append(row)
    rows.append({"row_id": "WT", "gene": "MYH3", "hgnc_id": HUBS["MYH3"], "protein_change": "wild type", "chain": "reference",
                 "source_key": "definition", "species": "", "mixture": "wild_type", "m_mutant_fraction": 0.0,
                 "chain_variant": "reference", "F1w_kind": "not used", "d_proxy_rank": "central", "pattern": "tet",
                 "case": "reference", "feasible": True, "reason": "", "phi_force_pattern": 1.0, "beta": 1.0, "is_central": True})
    return pd.DataFrame(rows), inputs


def stage_chain():
    cfg = rk.load_config()
    p = rk.base_params(cfg)
    tab, inputs = point_table()
    lo, hi = corridor_edges()
    ok = tab["feasible"] & tab["beta"].notna()
    betas = np.sort(tab.loc[ok, "beta"].unique())
    cobb, phi, reg = xc.rod_lumped(p, betas, rules=cfg["regime_rules"])
    l1 = pd.DataFrame({"beta": betas, "L1_cobb_deg": cobb, "L1_phi": phi, "L1_regime": reg})
    l0 = pd.DataFrame(rph.pmap(xc.rod_full_job, [{"beta": float(b)} for b in betas], _jobs()))
    tab = tab.merge(l1, on="beta", how="left").merge(l0, on="beta", how="left")
    tab["corridor_Pi_min_M4"], tab["corridor_Pi_max_M4"] = lo, hi
    tab["rel_distance_to_nearest_edge"] = np.minimum(np.abs(tab["beta"] - lo) / lo, np.abs(tab["beta"] - hi) / hi)
    tab["L1_equals_L0_regime"] = np.where(ok, tab["L1_regime"] == tab["L0_regime"], np.nan)
    # M20 (3D, postnatal, reflex) for the central rows and the measured-force variant
    sel = tab[ok & (tab["is_central"] | (tab["chain_variant"] == "S_measured_force"))]
    jobs = [{"beta": float(b), "fusion_locks": fl} for b in np.sort(sel["beta"].unique()) for fl in (0, 1)]
    m20 = pd.DataFrame(rph.pmap(xc.rod_m20_job, jobs, _jobs()))
    a = m20[m20.fusion_locks == 0].drop(columns="fusion_locks").rename(columns=lambda c: c if c == "beta" else "M20_" + c)
    b = m20[m20.fusion_locks == 1][["beta", "cobb_20y_deg", "regime_20y"]].rename(
        columns={"cobb_20y_deg": "M20_fusion_locks_cobb_20y_deg", "regime_20y": "M20_fusion_locks_regime_20y"})
    key = tab["is_central"] | (tab["chain_variant"] == "S_measured_force")
    tab = tab.merge(a, on="beta", how="left").merge(b, on="beta", how="left")
    for c in [c for c in tab.columns if c.startswith("M20_")]:
        tab.loc[~key.to_numpy(), c] = np.nan
    tab["note"] = NOTE
    tab = tab.sort_values(["row_id", "chain_variant", "F1w_kind", "F1w", "d_proxy_rank", "pattern"], kind="stable").reset_index(drop=True)
    _csv(tab, "chain_predictions.csv")
    return tab


# ---------------------------------------------------------------------------------------------------
# Stage: uncertainty (propagation through the chain and attribution to links)
# ---------------------------------------------------------------------------------------------------
def stability_units():
    """MYH3 / TNNI2 substitutions of the M21 table with a ThermoMPNN prediction (one row per unit; joined by HGNC ID)."""
    s = pd.read_parquet(PROCESSED / "m21_variant_stability.parquet")
    s = s[s["hgnc_id"].isin(list(HUBS.values())) & (s["status_thermompnn"] == "ok")]
    s = s.sort_values(["gene", "uniprot_position", "alt", "clinvar_variation_id"], kind="stable").drop_duplicates("unit_id")
    return s.reset_index(drop=True)


def ddg_rmse():
    b = pd.read_csv(RESULTS / "m21" / "benchmark_s669.csv")
    return float(b.loc[b["predictor"] == "ThermoMPNN", "rmse_kcal_per_mol"].iloc[0])


def _samplers():
    inputs = xc.row_inputs(xs.load_curated())
    units, rmse = stability_units(), ddg_rmse()
    samplers = {"WT": (lambda U: np.ones(len(U)))}
    meta = {"WT": {"entry": "reference", "gene": "MYH3", "hgnc_id": HUBS["MYH3"], "protein_change": "wild type", "source_key": "definition"}}
    for rid, inp in inputs.items():
        samplers[rid] = (lambda U, inp=inp: xc.beta_samples(inp, U))
        meta[rid] = {"entry": "measured_kinetics" if inp["case"] != "S_only" else "measured_force", "gene": inp["gene"],
                     "hgnc_id": inp["hgnc_id"], "protein_change": inp["protein_change"], "source_key": inp["source_key"]}
    for _, r in units.iterrows():
        key = "E2|" + r["unit_id"]
        samplers[key] = (lambda U, d=float(r["ddg_thermompnn"]): xc.beta_stability_samples(d, rmse, U))
        meta[key] = {"entry": "M21_stability_M-A", "gene": r["gene"], "hgnc_id": r["hgnc_id"],
                     "protein_change": r["protein_change"], "source_key": "M21 ThermoMPNN"}
    return samplers, meta


def stage_uncertainty(N=N_BASE, write=True):
    cfg = rk.load_config()
    samplers, meta = _samplers()
    res = xc.propagate(samplers, cfg, N=N, seed=SEED, progress=128 if write else None)
    groups = list(xc.COLS)
    rows, summ = [], []
    wt = res["WT"]
    for key, r in res.items():
        outs = {"ln_beta": {k: np.log(v) for k, v in r["beta"].items()}, "cobb_term_deg": r["cobb"],
                "not_homeostatic": r["nonhomeostatic"]}
        dom = {}
        for oname, o in outs.items():
            fAB = {g: o[g] for g in groups}
            idx, n_used, var = xc.sobol_indices(o["A"], o["B"], fAB)
            ci = xc.sobol_bootstrap(o["A"], o["B"], fAB, n_boot=N_BOOT, seed=SEED) if var > 0 else None
            for g in groups:
                rows.append({"row": key, **meta[key], "output": oname, "link": g, "first_order": idx[g][0],
                             "first_order_lo": ci[g][0][0] if ci else np.nan, "first_order_hi": ci[g][0][1] if ci else np.nan,
                             "total_order": idx[g][1], "total_order_lo": ci[g][1][0] if ci else np.nan,
                             "total_order_hi": ci[g][1][1] if ci else np.nan, "n_base_points_used": n_used,
                             "output_variance": var})
            dom[oname] = max(groups, key=lambda g: (idx[g][1] if not np.isnan(idx[g][1]) else -1.0)) if var > 0 else \
                "none (no variance under the stated ranges)"
        beta = np.concatenate([r["beta"]["A"], r["beta"]["B"]])
        reg = np.concatenate([r["regime_A"], r["regime_B"]])
        regw = np.concatenate([wt["regime_A"], wt["regime_B"]])
        ok = ~np.isnan(beta)
        q = np.nanpercentile(beta, [5, 50, 95]) if ok.any() else [np.nan] * 3
        s = {"row": key, **meta[key], "n_samples": int(len(beta)), "share_infeasible": float(1.0 - ok.mean()),
             "beta_q05": q[0], "beta_median": q[1], "beta_q95": q[2]}
        for name in ("homeostatic", "hypotonic_collapse", "hypercontractile_fusion", "single_curve"):
            s["p_" + name] = float(np.mean(reg[ok] == name)) if ok.any() else np.nan
        s["p_not_homeostatic"] = float(np.mean(reg[ok] != "homeostatic")) if ok.any() else np.nan
        s["p_not_homeostatic_wild_type_same_rod_samples"] = float(np.mean(regw[ok] != "homeostatic")) if ok.any() else np.nan
        s["p_regime_differs_from_wild_type_same_rod_parameters"] = float(np.mean(reg[ok] != regw[ok])) if ok.any() else np.nan
        s["dominant_link_ln_beta"] = dom["ln_beta"]
        s["dominant_link_cobb"] = dom["cobb_term_deg"]
        s["dominant_link_regime"] = dom["not_homeostatic"]
        s["note"] = "probabilities are properties of the assumption ranges of CHANGELOG_m22.md 1.7, not data-based; " + NOTE
        summ.append(s)
    by_link, summary = pd.DataFrame(rows), pd.DataFrame(summ)
    if write:
        _csv(by_link, "uncertainty_by_link.csv")
        _csv(summary, "uncertainty_summary.csv")
    return by_link, summary


# ---------------------------------------------------------------------------------------------------
# Stage: stability (chain entry from M21)
# ---------------------------------------------------------------------------------------------------
def stage_stability():
    cfg = rk.load_config()
    p = rk.base_params(cfg)
    units = stability_units()
    inputs = xc.row_inputs(xs.load_curated())
    ddg = units.set_index(["hgnc_id", "protein_change"])["ddg_thermompnn"]
    # M-B: how much of the measured kinetic change does the predicted stability explain?
    link_rows, fits = [], {}
    sets = {}
    for rid, inp in inputs.items():
        if inp["chain"] == "primary_human" and inp["case"] == "A" and (inp["hgnc_id"], inp["protein_change"]) in ddg.index:
            sets.setdefault(inp["source_key"], []).append((rid, inp, float(ddg.loc[(inp["hgnc_id"], inp["protein_change"])])))
    for src, items in sorted(sets.items()):
        x = [d for _, _, d in items]
        for qname, getter in (("phi_g", lambda i: i["D"][0]["ratio"]), ("phi_J", lambda i: i["J"]["ratio"])):
            y = [float(np.log(getter(inp))) for _, inp, _ in items]
            fit = xc.origin_fit(x, y)
            assessable = fit["n"] >= 3
            fits[(src, qname)] = (fit, assessable)
            for (rid, inp, d), yi, loo in zip(items, y, fit["loo_errors"]):
                link_rows.append({"calibration_set": src, "quantity": qname, "row_id": rid, "protein_change": inp["protein_change"],
                                  "hgnc_id": inp["hgnc_id"], "ddg_thermompnn": d, "ln_ratio_measured": yi,
                                  "ratio_measured": float(np.exp(yi)), "slope_through_origin": fit["slope"],
                                  "ln_ratio_fitted": fit["slope"] * d, "residual_sd": fit["residual_sd"],
                                  "loo_error": loo, "loo_rmse": fit["loo_rmse"],
                                  "explained_share_uncentered": fit["explained_share_uncentered"], "n_variants": fit["n"],
                                  "assessable_min_3": assessable})
    link = pd.DataFrame(link_rows)
    _csv(link, "stability_kinetics_link.csv")
    # M-A
    out = units[["gene", "hgnc_id", "uniprot_acc", "uniprot_position", "protein_change", "unit_id", "ddg_thermompnn", "plddt"]].copy()
    for ms in xc.MARGIN_GRID:
        out[f"functional_fraction_margin_{ms:g}"] = xc.functional_fraction(out["ddg_thermompnn"], ms)
    q = xc.functional_fraction(out["ddg_thermompnn"], xc.MARGIN_CENTRAL)
    out["beta_MA_central"] = xc.beta_mixture(q, xc.M_CENTRAL)
    out["beta_MA_all_heads_mutant"] = xc.beta_mixture(q, 1.0)
    for col in ("beta_MA_central", "beta_MA_all_heads_mutant"):
        b = out[col].to_numpy()
        c, ph, reg = xc.rod_lumped(p, b, rules=cfg["regime_rules"])
        out[col.replace("beta_", "L1_regime_")] = reg
        out[col.replace("beta_", "L1_cobb_deg_")] = c
    l0 = pd.DataFrame(rph.pmap(xc.rod_full_job, [{"beta": float(b)} for b in out["beta_MA_central"]], _jobs()))
    out["L0_regime_MA_central"] = l0["L0_regime"].to_numpy()
    out["L0_cobb_deg_MA_central"] = l0["L0_cobb_deg"].to_numpy()
    # M-B predictions (only from an assessable calibration set; myosin only)
    rng = np.random.default_rng([SEED, 22, 1])
    ok_sets = sorted({s for (s, qn), (f, a) in fits.items() if a})
    out["MB_calibration_set"] = ""
    for c in ("MB_beta_central", "MB_beta_q05", "MB_beta_q95", "MB_share_infeasible"):
        out[c] = np.nan
    if ok_sets:
        src = ok_sets[0]
        fg, fj = fits[(src, "phi_g")][0], fits[(src, "phi_J")][0]
        eg, ej = rng.standard_normal(2000), rng.standard_normal(2000)
        for i, r in out.iterrows():
            if r["hgnc_id"] != HUBS["MYH3"]:
                continue
            d = r["ddg_thermompnn"]
            f1, g1 = xc.solve_vec("A", xc.F1W_CENTRAL, np.exp(fg["slope"] * d), np.exp(fj["slope"] * d))
            f1s, g1s = xc.solve_vec("A", np.full(2000, xc.F1W_CENTRAL), np.exp(fg["slope"] * d + fg["residual_sd"] * eg),
                                    np.exp(fj["slope"] * d + fj["residual_sd"] * ej))
            bs = xc.beta_mixture(f1s / (f1s + g1s) / xc.F1W_CENTRAL, xc.M_CENTRAL)
            out.loc[i, "MB_calibration_set"] = src
            out.loc[i, "MB_beta_central"] = float(xc.beta_mixture(f1 / (f1 + g1) / xc.F1W_CENTRAL, xc.M_CENTRAL))
            if not np.all(np.isnan(bs)):
                out.loc[i, ["MB_beta_q05", "MB_beta_q95"]] = np.nanpercentile(bs, [5, 95])
            out.loc[i, "MB_share_infeasible"] = float(np.mean(np.isnan(bs)))
    summ = pd.read_csv(OUT / "uncertainty_summary.csv")
    summ = summ[summ["entry"] == "M21_stability_M-A"].assign(unit_id=lambda d: d["row"].str.slice(3))
    out = out.merge(summ[["unit_id", "beta_q05", "beta_median", "beta_q95", "p_not_homeostatic",
                          "p_not_homeostatic_wild_type_same_rod_samples", "p_regime_differs_from_wild_type_same_rod_parameters",
                          "dominant_link_ln_beta", "dominant_link_regime"]], on="unit_id", how="left", validate="one_to_one")
    out["note"] = "M-A and M-B are mapping ASSUMPTIONS (CHANGELOG_m22.md 1.6); " + NOTE
    _csv(out, "stability_entry_predictions.csv")
    return out, link


# ---------------------------------------------------------------------------------------------------
# Stage: validation attempt
# ---------------------------------------------------------------------------------------------------
def stage_validation():
    chain = pd.read_csv(OUT / "chain_predictions.csv")
    ph = pd.read_csv(xs.PHENO_CURATED, dtype={"pmid": str})
    texts = {}
    ph["quote_verified"] = [bool(isinstance(q, str) and xs.normalize(q) in texts.setdefault(f, xs.source_text(f)))
                            if isinstance(f, str) else False for q, f in zip(ph["quote"], ph["source_file"])]
    cen = chain[(chain["chain"] == "primary_human") & chain["is_central"]]
    rows = []
    for _, r in ph.iterrows():
        sub = cen[(cen["hgnc_id"] == r["hgnc_id"]) & (cen["protein_change"] == r["protein_change"])]
        preds = [f"{s.source_key}: " + (f"{s.L0_regime} (beta {s.beta:.3f}, Cobb {s.L0_cobb_deg:.2f} deg)" if s.feasible
                                         else "no central prediction (infeasible at F1w = 0.5)") for s in sub.itertuples()]
        classes = sorted({("curve" if s.L0_regime != "homeostatic" else "no curve") for s in sub.itertuples() if s.feasible})
        rows.append({**r.to_dict(), "n_central_predictions": int(sub["feasible"].sum()) if len(sub) else 0,
                     "central_predictions_L0": " | ".join(preds), "predicted_class": "/".join(classes) if classes else "none",
                     "counts_as_V1_pair": bool(r["pair_id"].startswith("V1_") and r["spine_label"] in ("scoliosis reported", "explicitly absent")
                                               and len(classes) == 1)})
    pairs = pd.DataFrame(rows)
    _csv(pairs, "validation_pairs.csv")
    v1 = pairs[pairs["counts_as_V1_pair"]]
    n_pos = int((v1["spine_label"] == "scoliosis reported").sum())
    n_neg = int((v1["spine_label"] == "explicitly absent").sum())
    v1_ok = len(v1) >= V1_MIN_PAIRS and min(n_pos, n_neg) >= V1_MIN_PER_CLASS
    # V2: M-A central beta against the M12 entity classes of MYH3 positions (not unseen; description only)
    st = pd.read_csv(OUT / "stability_entry_predictions.csv")
    lab = pd.read_parquet(PROCESSED / "m21_variant_stability.parquet")[["unit_id", "hgnc_id", "uniprot_position", "entity_class"]]
    lab = lab[lab["hgnc_id"] == HUBS["MYH3"]].drop_duplicates("unit_id")
    d = st[st["hgnc_id"] == HUBS["MYH3"]].merge(lab[["unit_id", "entity_class"]], on="unit_id", how="left", validate="one_to_one")
    d = d[d["entity_class"].isin(["vertebral_fusion", "distal_arthrogryposis"])]
    pos = d.groupby(["uniprot_position", "entity_class"], as_index=False)["beta_MA_central"].mean()
    amb = pos["uniprot_position"].duplicated(keep=False)
    pos = pos[~amb]
    fus = pos.loc[pos["entity_class"] == "vertebral_fusion", "beta_MA_central"].to_numpy()
    da = pos.loc[pos["entity_class"] == "distal_arthrogryposis", "beta_MA_central"].to_numpy()
    v2 = {"n_positions_vertebral_fusion": int(len(fus)), "n_positions_distal_arthrogryposis": int(len(da)),
          "positions_with_both_classes_excluded": int(amb.sum() // 2), "minimum_per_class": V2_MIN_PER_CLASS,
          "flag": "NOT an unseen test: under M-A the predicted beta is a monotone function of the M21 ddG, whose "
                  "contrast with these labels was seen in M21; description only, no p-value"}
    if min(len(fus), len(da)) >= V2_MIN_PER_CLASS:
        rng = np.random.default_rng([SEED, 22, 2])
        boot = [xc.auroc(rng.choice(fus, len(fus)), rng.choice(da, len(da))) for _ in range(2000)]
        v2.update(assessable=True, statistic="AUROC = P(predicted beta of a vertebral-fusion position < that of a "
                                             "distal-arthrogryposis position) + 0.5 P(tie)",
                  auroc=xc.auroc(fus, da), auroc_boot95=[float(np.percentile(boot, 2.5)), float(np.percentile(boot, 97.5))],
                  median_beta_vertebral_fusion=float(np.median(fus)), median_beta_distal_arthrogryposis=float(np.median(da)))
    else:
        v2.update(assessable=False, reason="fewer than 5 positions in a class")
    summary = {
        "V1": {"statement": "concordance of the predicted class (central L0 prediction not homeostatic = curve) with the "
                            "reported spine status of the same substitution",
               "n_pairs": int(len(v1)), "n_scoliosis_reported": n_pos, "n_explicitly_absent": n_neg,
               "minimum_pairs": V1_MIN_PAIRS, "minimum_per_class": V1_MIN_PER_CLASS, "assessable": bool(v1_ok),
               "outcome": "not assessable" if not v1_ok else "assessable",
               "reason": "" if v1_ok else f"{len(v1)} pairs ({n_pos} with scoliosis reported, {n_neg} explicitly absent); "
                                          f"the pre-set minimum is {V1_MIN_PAIRS} pairs with at least {V1_MIN_PER_CLASS} per class. "
                                          "Only three MYH3 substitutions have verified human kinetic measurements.",
               "descriptive": "see validation_pairs.csv; counts below the minimum are a description, not a validation"},
        "V1s": {"assessable": False, "minimum_variants": V1S_MIN_VARIANTS,
                "reason": "no retrieved source gives per-variant numbers of examined carriers and of carriers with scoliosis "
                          "(the genotype-phenotype study of Freeman-Sheldon syndrome, PMID 25256237, is closed access)"},
        "V2": v2,
        "caveat": "a missing statement about the spine is not 'no scoliosis'; AMC-only genes are not used as negatives",
    }
    _json(summary, "validation_summary.json")
    return pairs, summary


# ---------------------------------------------------------------------------------------------------
# Stage: summary (predictions table and primary-test record)
# ---------------------------------------------------------------------------------------------------
def _fmt(x, nd=2):
    return "n/a" if x is None or (isinstance(x, float) and not np.isfinite(x)) else f"{x:.{nd}f}"


def build_predictions():
    ch = pd.read_csv(OUT / "chain_predictions.csv")
    us = pd.read_csv(OUT / "uncertainty_summary.csv")
    ul = pd.read_csv(OUT / "uncertainty_by_link.csv")
    st = pd.read_csv(OUT / "stability_entry_predictions.csv")
    lk = pd.read_csv(OUT / "stability_kinetics_link.csv")
    src = pd.read_csv(OUT / "variant_kinetics_sources.csv")
    val = json.loads((OUT / "validation_summary.json").read_text())
    lo, hi = corridor_edges()
    cfg = rk.load_config()
    beta_m4 = cfg["genotypes"]["MYH3_gain"]["mods"]["beta"]
    hum = ch[(ch["chain"] == "primary_human")]
    cen = hum[hum["is_central"]]
    lab = lambda r: f"{r.protein_change} ({r.source_key})"   # noqa: E731
    rows = []
    c_txt = "; ".join(f"{lab(r)}: beta {_fmt(r.beta, 3)}, Cobb {_fmt(r.L0_cobb_deg)} deg, {r.L0_regime}" if r.feasible
                      else f"{lab(r)}: no solution at F1w = 0.5" for r in cen.itertuples())
    rows.append(("P1", "At the central assumptions the measured kinetics of the MYH3 substitutions R672C, R672H and T178I give a rod "
                 "force parameter inside the M4 stability corridor: no curve at term",
                 f"corridor {lo:.3f} < Pi_F < {hi:.3f}; " + c_txt, "chain, central point predictions (full M4 rod)",
                 "Huxley two-state scheme; F1w = 0.5; sustained activation; 50 % mutant heads for recombinant protein; "
                 "detachment ratio from the preferred proxy; solution ATPase scales like isometric turnover",
                 "isometric force and stiffness of fetal-type human myofibrils (or myotubes) carrying each substitution, "
                 "with the fraction of attached heads; spinal imaging of carriers by genotype"))
    k = hum[hum["chain_variant"].isin(["K", "K_without_U"]) & hum["feasible"]]
    above = k[k["beta"] >= beta_m4]
    rows.append(("P2", f"The M4 calibration value beta = {beta_m4:g} for the MYH3-type class is not reached by any substitution at "
                 "the central assumptions; it is reached only under low wild-type duty ratio, intermittent activation, or "
                 "when the measured step-size reduction is ignored",
                 f"central beta range {cen['beta'].min():.3f}-{cen['beta'].max():.3f}; point predictions with beta >= {beta_m4:g}: "
                 f"{len(above)} of {len(k)} feasible ({', '.join(sorted(set(lab(r) + ' ' + r.chain_variant for r in above.itertuples())))})",
                 "chain, all point predictions", "as P1, over the assumption grid (F1w, detachment proxy, activation pattern, step size)",
                 "the same measurements as P1; the M4 class value is a calibration, not a measurement"))
    nonh = k[k["L0_regime"] != "homeostatic"]
    by = "; ".join(f"{name}: {int((g['L0_regime'] != 'homeostatic').sum())} of {len(g)}" for name, g in
                   k.groupby(k["protein_change"] + " (" + k["source_key"] + ") " + k["chain_variant"], sort=True))
    rows.append(("P3", "Whether a curve is predicted depends on quantities that have not been measured for fetal muscle: the "
                 "isometric attached fraction of the wild type (F1w) and the activation pattern",
                 f"non-homeostatic point predictions (full rod): {len(nonh)} of {len(k)} feasible; by row: {by}",
                 "chain, assumption grid", "F1w in {0.1, 0.25, 0.5, 0.8} and the source duty ratios; five activation patterns",
                 "fraction of force-generating heads in activated fetal muscle (fibre stiffness, X-ray or EPR); electromyographic "
                 "pattern of fetal trunk muscle activity"))
    relax = cen[cen["feasible"]]
    rows.append(("P4", "Slower relaxation is the common kinetic signature in the model: predicted half-relaxation time of a pure mutant "
                 "population relative to wild type",
                 "; ".join(f"{lab(r)}: x{_fmt(r.half_relax_ratio)} (half-rise x{_fmt(r.half_rise_ratio)})" for r in relax.itertuples()),
                 "cross-bridge model, central", "detachment ratio from ADP release (recombinant protein) or from myofibril relaxation; "
                 "relaxation in the scheme is governed by g1 alone",
                 "relaxation kinetics of myofibrils from fetal-type muscle carrying R672H and T178I (measured so far for R672C only)"))
    s_rows = ch[(ch["chain_variant"] == "K") & ch["is_central"] & ch["feasible"] & ch["phi_S_measured"].notna()]
    rows.append(("P5", "Internal check of the kinetics-to-force link where kinetics and force were measured in the same preparation: "
                 "isometric force ratio of the scheme against the measured specific-force ratio",
                 "; ".join(f"{lab(r)}: model force ratio {_fmt(r.phi_force_pattern, 3)}, measured {_fmt(r.phi_S_measured, 3)}"
                           for r in s_rows.itertuples()) or "no row with both",
                 "consistency check, not a validation", "case B (detachment and force-development rate) or D-only; F1w = 0.5",
                 "specific force and kinetics in one preparation for more substitutions"))
    u = hum[hum["is_central"] | ((hum["chain_variant"] == "K_without_U") & (hum["F1w_kind"] == "central") &
                                  (hum["d_proxy_rank"] == "central") & (hum["pattern"] == "tet"))]
    u = u[u["source_key"] == "Liu2024"]
    kk = hum[(hum["source_key"] == "Liu2024") & hum["feasible"]]
    rng_u = lambda v: f"{kk[kk.chain_variant == v]['beta'].min():.2f}-{kk[kk.chain_variant == v]['beta'].max():.2f}"   # noqa: E731
    rows.append(("P6", "The measured reduction of the single-molecule step size decides the sign of the predicted force change for the "
                 "Arg672 substitutions: with it the force parameter stays near or below the wild type, without it the same kinetics "
                 "give a large gain",
                 f"Liu 2024 rows, feasible assumption sets: beta {rng_u('K')} with the step size, {rng_u('K_without_U')} without",
                 "chain, variant K against K_without_U", "unitary force proportional to the step size (stiffness unchanged)",
                 "unitary force or isometric ensemble force of R672C / R672H embryonic myosin"))
    m = us[us["entry"].isin(["measured_kinetics", "measured_force"])]
    wt = us[us["row"] == "WT"].iloc[0]
    n_rod = int((m["dominant_link_regime"] == "rod").sum())
    rows.append(("P7", "Uncertainty attribution: the link with the largest total-order index for the force parameter differs by row "
                 "(cross-bridge model form, mixing fraction or measurement error); for the curve regime it is the rod link "
                 f"(assumed rod parameters and developmental force-onset time) in {n_rod} of {len(m)} rows",
                 "dominant link for ln(beta) | regime: " + "; ".join(f"{r.row} {r.protein_change}: {r.dominant_link_ln_beta} | {r.dominant_link_regime}"
                                                                       for r in m.itertuples()) +
                 f"; wild type itself not homeostatic in {wt.p_not_homeostatic:.3f} of the rod samples",
                 "variance decomposition (pick-freeze, N = 1024, lumped rod model)",
                 "assumption ranges of CHANGELOG_m22.md 1.7 (not data-based priors)",
                 "any measurement that narrows the rod parameters (parked item P1) or the force-onset time course"))
    rows.append(("P8", "Probability of a non-homeostatic regime under the stated assumption ranges, against the wild type at the same "
                 "rod parameters",
                 "; ".join(f"{r.row} {r.protein_change} ({r.source_key}): {r.p_not_homeostatic:.3f} vs {r.p_not_homeostatic_wild_type_same_rod_samples:.3f} "
                           f"(regime differs from wild type in {r.p_regime_differs_from_wild_type_same_rod_parameters:.3f}; beta "
                           f"{r.beta_q05:.2f}-{r.beta_q95:.2f}; infeasible {r.share_infeasible:.2f})" for r in m.itertuples()),
                 "Monte Carlo over all links (lumped rod model)", "as P7; probabilities are properties of the assumption ranges",
                 "as P1 and P7"))
    three = st[(st["hgnc_id"] == HUBS["MYH3"]) & st["protein_change"].isin(["p.R672C", "p.R672H", "p.T178I"])]
    j1 = src[(src["source_key"] == "Walklate2016") & (src["mtype"] == "J1")]
    lkw = lk[lk["calibration_set"] == "Walklate2016"].drop_duplicates("quantity")
    rows.append(("P9", "The stability entry does not reproduce the measured kinetic changes: ThermoMPNN predicts no destabilisation "
                 "(ddG <= 0) for the three substitutions with human kinetic measurements, so assumption M-A keeps them at wild-type "
                 "force although their measured ATPase is reduced; the empirical line M-B rests on three points",
                 "; ".join(f"{r.protein_change}: ddG {r.ddg_thermompnn:+.2f} kcal/mol, beta(M-A) {r.beta_MA_central:.3f}" for r in three.itertuples()) +
                 "; measured ATPase ratio " + ", ".join(f"{r.protein_change} {r.ratio_mut_over_wt:.3f}" for r in j1.itertuples()) +
                 "; line through the origin ln(ratio) = b ddG: " + ", ".join(
                     f"{r.quantity}: b = {r.slope_through_origin:+.2f} per kcal/mol, residual SD {r.residual_sd:.2f}, explained share "
                     f"{r.explained_share_uncentered:.2f} (n = {int(r.n_variants)})" for r in lkw.itertuples()),
                 "M21 entry, links M-A and M-B", "M-A: loss by instability with margin 2-6 kcal/mol; M-B: empirical line on three variants",
                 "kinetics of substitutions with large predicted destabilisation; thermal stability of the mutant motor domains"))
    ma = st[st["hgnc_id"].isin(list(HUBS.values()))]
    rows.append(("P10", "Stability entry for all hub substitutions of the M21 table: the force parameter under M-A stays inside the corridor "
                 "for every substitution at the central assumptions",
                 f"{len(ma)} substitutions (MYH3 {int((ma.gene == 'MYH3').sum())}, TNNI2 {int((ma.gene == 'TNNI2').sum())}); beta(M-A, central) "
                 f"{ma['beta_MA_central'].min():.3f}-{ma['beta_MA_central'].max():.3f}; non-homeostatic at central (full rod): "
                 f"{int((ma['L0_regime_MA_central'] != 'homeostatic').sum())}; with all heads mutant (lumped): "
                 f"{int((ma['L1_regime_MA_all_heads_mutant'] != 'homeostatic').sum())}",
                 "M21 entry, M-A", "loss by instability; margin 4 kcal/mol; 50 % mutant heads; kinetics of folded heads unchanged; "
                 "beta <= 1 by construction", "as P9"))
    ract = src[(src["source_key"] == "Racca2015") & (src["mtype"] == "R")].iloc[0]
    week_s = 7 * 24 * 3600.0
    th_w, th_m = np.log(2.0) / ract["value_wt"], np.log(2.0) / ract["value_mut"]
    rows.append(("P11", "The cross-bridge force rise time cannot set the rod's force-onset time: the two time scales differ by several "
                 "orders of magnitude",
                 f"half-time of force development from the measured kACT (single exponential): control {th_w:.2f} s, R672C {th_m:.2f} s; "
                 f"rod onset time constant {cfg['parameters']['tau_kick_weeks']['value']:g} week = {week_s * cfg['parameters']['tau_kick_weeks']['value']:.0f} s; "
                 f"ratio {week_s * cfg['parameters']['tau_kick_weeks']['value'] / th_w:.2e}",
                 "scale comparison", "kACT of adult myofibrils (Racca 2015); tau_kick is an M4 modelling assumption",
                 "time course of fetal trunk muscle force or movement over gestational weeks (the developmental onset), not cross-bridge kinetics"))
    m20 = ch[ch["M20_regime_20y"].notna() & (ch["chain"] != "reference")]
    rows.append(("P12", "In the 3D, postnatal, reflex-controlled rod (M20) the central predictions stay homeostatic to age 20 y",
                 "; ".join(f"{r.row_id} {r.protein_change} {r.chain_variant}: term {_fmt(r.M20_cobb_term_deg)} deg, 20 y {_fmt(r.M20_cobb_20y_deg)} deg, "
                           f"{r.M20_regime_20y} (fusion-locks variant: {r.M20_fusion_locks_regime_20y})" for r in m20.itertuples()),
                 "M20 model, central point predictions", "M20 assumptions (reflex gain, growth clock, gravity); beta as P1",
                 "longitudinal spinal imaging of carriers"))
    rows.append(("P13", "Validation against reported genotype-phenotype pairs", f"V1 {val['V1']['outcome']}: {val['V1']['reason']} V1s not assessable. "
                 f"V2 (not unseen, description): " + (f"AUROC {val['V2']['auroc']:.3f} ({val['V2']['auroc_boot95'][0]:.3f}-{val['V2']['auroc_boot95'][1]:.3f}), "
                                                      f"{val['V2']['n_positions_vertebral_fusion']} vertebral-fusion vs {val['V2']['n_positions_distal_arthrogryposis']} "
                                                      "distal-arthrogryposis positions" if val["V2"].get("assessable") else "not assessable"),
                 "validation attempt", "pre-set minimum of 8 pairs with at least 3 per class",
                 "per-variant counts of carriers with and without scoliosis (closed-access genotype-phenotype study, PMID 25256237), "
                 "and kinetic measurements for more substitutions (parked item P2)"))
    rows.append(("P14", "TNNI2 and other sarcomeric hub genes", "not modelled: no verified numeric measurement could be retrieved "
                 "(Robinson et al. 2007, PMID 17194691, closed access; abstract without numbers)", "scope statement", "none",
                 "calcium sensitivity (pCa50, Hill coefficient) and maximal force of TNNI2 substitutions from the full text"))
    df = pd.DataFrame(rows, columns=["id", "prediction", "model_value", "kind", "assumptions", "measurement_that_would_test_it"])
    df["status"] = "research hypothesis; " + NOTE
    return df


def stage_summary():
    df = build_predictions()
    _csv(df, "predictions.csv")
    ch = pd.read_csv(OUT / "chain_predictions.csv")
    val = json.loads((OUT / "validation_summary.json").read_text())
    cen = ch[(ch["chain"] == "primary_human") & ch["is_central"]]
    rec = {"step": "M22",
           "question": "Which rod force parameter and curve regime follow from measured cross-bridge kinetics of MYH3 variants, "
                       "and which link of the chain carries the uncertainty?",
           "primary_test": "none: modelling step (predictions conditional on stated assumptions; verification gates only)",
           "design_logged_utc": DESIGN_UTC, "addendum_logged_utc": ADDENDUM_UTC,
           "n_total": int(len(cen)), "n_by_group": {"primary_human_rows": int(len(cen)),
                                                    "distinct_substitutions": int(cen["protein_change"].nunique()),
                                                    "validation_pairs": int(val["V1"]["n_pairs"])},
           "effect_name": None, "effect": None, "ci95": [None, None], "p_value": None, "outcome": "not assessable",
           "reason_if_not_assessable": "modelling step: verification gates only",
           "covariate_adjusted": False,
           "caveats": ["no p-value is produced in this step", "rod parameters are dimensionless modelling assumptions of M4, not fitted to data",
                       "every mapping between layers is an assumption fixed before the chain was run",
                       "validation attempt not assessable: " + val["V1"]["reason"],
                       "a missing statement about the spine is not 'no scoliosis'"]}
    _json(rec, "m22_primary_test.json")
    return df


def run(stages=ALL_STAGES, out=None):
    """Regenerate results/m22/ (all stages, or the named ones in the fixed order).  `out` redirects every output
    to another directory (used for the byte-identity check of a second run)."""
    global OUT
    if out is not None:
        from pathlib import Path
        OUT = Path(out)
    todo = [s for s in ALL_STAGES if s in set(stages)]
    funcs = {"sources": stage_sources, "xbridge": stage_xbridge, "chain": stage_chain, "uncertainty": stage_uncertainty,
             "stability": stage_stability, "validation": stage_validation, "summary": stage_summary}
    for s in todo:
        print(f"[m22] stage {s}", flush=True)
        funcs[s]()
    return {"stages": todo, "out": str(OUT)}
