"""Step M22: variant-to-spine chain.

measured kinetic ratios (or M21 stability)  ->  cross-bridge parameters (xbridge.py)  ->  rod force parameter beta
->  curve regime of the M4 / M19 / M20 rod model.

Every mapping between layers is an ASSUMPTION fixed in CHANGELOG_m22.md (sections 1.4-1.7 and 1.11) before the
chain was run.  Outputs are model predictions conditional on those assumptions, not measurements.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import constants
from scipy.stats import norm

from . import rod_kinetics as rk
from . import rod_phase as rph
from . import rod_reduced as rr
from . import xbridge as xb

DISCLAIMER = ("model prediction conditional on the stated assumptions (CHANGELOG_m22.md 1.4-1.7, 1.11) and on the "
              "M4 rod assumptions; rod parameters are not fitted to data; not a measurement")
F1W_GRID = (0.1, 0.25, 0.5, 0.8)
F1W_CENTRAL = 0.5
G2_OVER_LAMBDA = 4.0
PATTERNS = {"tet": None, "int_2_2": (2.0, 2.0), "int_2_20": (2.0, 20.0), "int_20_2": (20.0, 2.0),
            "int_20_20": (20.0, 20.0)}
PATTERN_NAMES = tuple(PATTERNS)
M_CENTRAL = 0.5
M_RANGE = (0.25, 0.75)
ASSUMED_CV = 0.2
RT_KCAL = constants.R * 310.15 / (constants.calorie * 1000.0)        # kcal / mol at 310.15 K
MARGIN_GRID = (2.0, 4.0, 6.0)
MARGIN_CENTRAL = 4.0
DDG_RMSE_FALLBACK = None                                              # read from results/m21 by the runner
TAU_KICK_RANGE = (0.5, 16.0)
ROD_FACTOR = 1.5
# column layout of the unit hypercube used in the uncertainty propagation
COLS = {"measurement": list(range(0, 6)), "xbridge_form": [6, 7], "mixing": [8], "activation": [9],
        "rod": list(range(10, 35)), "ddG_error": [35], "stability_mapping": [36]}
N_COLS = 37
MEAS_SLOT = {"D0": 0, "D1": 1, "J": 2, "R": 3, "S": 4, "U": 5}


# ---------------------------------------------------------------------------------------------------
# Measurements -> ratios
# ---------------------------------------------------------------------------------------------------
def _se(value, err, n, kind):
    if err is None or pd.isna(err):
        return np.nan
    if isinstance(kind, str) and kind.upper().startswith("SD"):
        return float(err) / np.sqrt(float(n))
    return float(err)


def measurement_ratios(cur: pd.DataFrame) -> pd.DataFrame:
    """Ratio mutant / wild type and its coefficient of variation (delta method) for every curated measurement."""
    rows = []
    for _, r in cur.iterrows():
        if pd.isna(r["value_mut"]) or pd.isna(r["value_wt"]):
            rows.append({"measurement_id": r["measurement_id"], "ratio": np.nan, "cv": np.nan, "cv_assumed": False})
            continue
        ratio = float(r["value_mut"]) / float(r["value_wt"])
        sm = _se(r["value_mut"], r["err_mut"], r["n_mut"], r["err_kind"])
        sw = _se(r["value_wt"], r["err_wt"], r["n_wt"], r["err_kind"])
        if np.isnan(sm) or np.isnan(sw):
            cv, assumed = ASSUMED_CV, True
        else:
            cv, assumed = float(np.hypot(sm / float(r["value_mut"]), sw / float(r["value_wt"]))), False
        rows.append({"measurement_id": r["measurement_id"], "ratio": ratio, "cv": cv, "cv_assumed": assumed})
    return pd.DataFrame(rows)


def _pool_S(sub):
    """n-weighted mean of several specific-force measurements against one control (CHANGELOG_m22.md 1.11)."""
    n = sub["n_mut"].astype(float).to_numpy()
    v = sub["value_mut"].astype(float).to_numpy()
    se = sub["err_mut"].astype(float).to_numpy()
    vm = float(np.sum(n * v) / n.sum())
    sem = float(np.sqrt(np.sum((n * se) ** 2)) / n.sum())
    vw, sw = float(sub["value_wt"].iloc[0]), float(sub["err_wt"].iloc[0])
    return vm / vw, float(np.hypot(sem / vm, sw / vw))


def row_inputs(cur: pd.DataFrame) -> dict:
    """Per chain row: usable ratios by measurement type, case, mixing fraction, source duty ratio."""
    ratios = measurement_ratios(cur).set_index("measurement_id")
    duty_by_source = {r["source_key"]: float(r["value_wt"]) for _, r in cur[cur.mtype == "WTduty"].iterrows()}
    out = {}
    used = cur[cur["use"].isin(["central", "alternative"])]
    for rid, sub in used.groupby("row_id", sort=True):
        first = sub.iloc[0]
        inp = {"row_id": rid, "gene": first["gene"], "hgnc_id": first["hgnc_id"], "protein_change": first["protein_change"],
               "chain": first["chain"], "source_key": first["source_key"], "species": first["species"],
               "mixture": first["mixture"], "m": M_CENTRAL if first["mixture"] == "pure_mutant" else 1.0,
               "D": [], "J": None, "R": None, "S": None, "U": None, "F1w_source": duty_by_source.get(first["source_key"])}
        d = sub[sub.mtype.str.startswith("D")]
        d = pd.concat([d[d["use"] == "central"], d[d["use"] == "alternative"]])
        for _, r in d.iterrows():
            q = ratios.loc[r["measurement_id"]]
            inp["D"].append({"id": r["measurement_id"], "mtype": r["mtype"], "ratio": float(q["ratio"]), "cv": float(q["cv"]),
                             "cv_assumed": bool(q["cv_assumed"])})
        for key, mt in (("J", ("J1", "J2")), ("R", ("R",)), ("U", ("U",))):
            s = sub[sub.mtype.isin(mt) & (sub["use"] == "central")]
            if len(s):
                q = ratios.loc[s.iloc[0]["measurement_id"]]
                inp[key] = {"id": s.iloc[0]["measurement_id"], "ratio": float(q["ratio"]), "cv": float(q["cv"]),
                            "cv_assumed": bool(q["cv_assumed"])}
        s = sub[(sub.mtype == "S") & (sub["use"] == "central")]
        if len(s) == 1:
            q = ratios.loc[s.iloc[0]["measurement_id"]]
            inp["S"] = {"id": s.iloc[0]["measurement_id"], "ratio": float(q["ratio"]), "cv": float(q["cv"]), "cv_assumed": False}
        elif len(s) > 1:
            ratio, cv = _pool_S(s)
            inp["S"] = {"id": "+".join(s["measurement_id"]), "ratio": ratio, "cv": cv, "cv_assumed": False}
        if inp["D"] and inp["J"]:
            inp["case"] = "A"
        elif inp["D"] and inp["R"]:
            inp["case"] = "B"
        elif inp["D"]:
            inp["case"] = "D_only"
        elif inp["J"]:
            inp["case"] = "J_only"
        else:
            inp["case"] = "S_only"
        out[rid] = inp
    return out


# ---------------------------------------------------------------------------------------------------
# Ratios -> cross-bridge parameters -> force parameter (vectorized; NaN marks an infeasible solution)
# ---------------------------------------------------------------------------------------------------
def solve_vec(case, F1w, phi_g=None, phi_J=None, phi_lambda=None):
    """Vectorized parameter solution in units of lambda_w = 1 (NaN where the scheme has no solution)."""
    F1w = np.asarray(F1w, float)
    f1w, g1w = F1w, 1.0 - F1w
    if case == "A":
        g1m = phi_g * g1w
        J2 = phi_J * f1w * g1w
        ok = g1m > J2
        f1m = np.where(ok, J2 * g1m / np.where(ok, g1m - J2, 1.0), np.nan)
    elif case == "B":
        g1m = phi_g * g1w
        f1m = phi_lambda - g1m
        f1m = np.where(f1m > 0, f1m, np.nan)
    elif case == "D_only":
        g1m = phi_g * g1w
        f1m = f1w + 0.0 * g1m
    else:
        raise ValueError(case)
    g1m = np.where(np.isnan(f1m), np.nan, g1m)
    return f1m, g1m


def periodic_mean_vec(f1, g1, T_on, T_off):
    """Cycle-averaged force integral  int x n_mean dx  for arrays f1, g1 (xbridge.periodic_state, vectorized)."""
    f1 = np.atleast_1d(np.asarray(f1, float))[:, None]
    g1 = np.atleast_1d(np.asarray(g1, float))[:, None]
    x = xb._QX[None, :]
    lam = f1 + g1
    F1 = f1 / lam
    a_on, a_off = lam * x * T_on, g1 * x * T_off
    den = -np.expm1(-(a_on + a_off))
    n_on = F1 * (-np.expm1(-a_on)) / den
    n_off = np.exp(-a_off) * n_on
    mean_on = F1 + (n_off - F1) * (-np.expm1(-a_on) / a_on)
    mean_off = n_on * (-np.expm1(-a_off) / a_off)
    n_mean = (T_on * mean_on + T_off * mean_off) / (T_on + T_off)
    return (x * n_mean) @ xb._QW


def force_ratio_pattern(f1m, g1m, F1w, pattern, phi_u=1.0):
    """Ratio mutant / wild type of the (cycle-averaged) force of a pure population under one activation pattern."""
    f1m, g1m, F1w = np.broadcast_arrays(np.asarray(f1m, float), np.asarray(g1m, float), np.asarray(F1w, float))
    if PATTERNS[pattern] is None:
        return phi_u * (f1m / (f1m + g1m)) / F1w
    T_on, T_off = PATTERNS[pattern]
    bad = np.isnan(f1m)
    fm = periodic_mean_vec(np.where(bad, 0.5, f1m).ravel(), np.where(bad, 0.5, g1m).ravel(), T_on, T_off).reshape(f1m.shape)
    fw = periodic_mean_vec(F1w.ravel(), (1.0 - F1w).ravel(), T_on, T_off).reshape(f1m.shape)
    return np.where(bad, np.nan, phi_u * fm / fw)


def beta_mixture(phi_force, m):
    """Independent force generators: (1 - m) wild type + m mutant."""
    return (1.0 - m) + m * phi_force


def point_solution(inp, F1w, d_index=0, use_U=True):
    """Central (no sampling) cross-bridge solution of one row.  Returns a dict; `feasible` False with a reason
    when the scheme has no solution at this F1w."""
    out = {"case": inp["case"], "F1w": F1w, "d_proxy": None, "phi_g": np.nan, "phi_J": np.nan, "phi_lambda": np.nan,
           "phi_u": 1.0, "f1m": np.nan, "g1m": np.nan, "feasible": False, "reason": ""}
    if inp["case"] == "S_only":
        out["reason"] = "no kinetic measurement: only the measured force ratio (chain variant S) is available"
        return out
    if inp["case"] == "J_only":
        out["reason"] = "under-determined (cycle flux only)"
        return out
    d = inp["D"][d_index]
    out.update(d_proxy=d["id"], phi_g=d["ratio"])
    if use_U and inp["U"]:
        out["phi_u"] = inp["U"]["ratio"]
    try:
        if inp["case"] == "A":
            out["phi_J"] = inp["J"]["ratio"]
            f1m, g1m = xb.solve_case_A(d["ratio"], inp["J"]["ratio"], F1w)
        elif inp["case"] == "B":
            out["phi_lambda"] = inp["R"]["ratio"]
            f1m, g1m = xb.solve_case_B(d["ratio"], inp["R"]["ratio"], F1w)
        else:
            f1m, g1m = xb.solve_case_D(d["ratio"], F1w)
    except xb.Infeasible as exc:
        out["reason"] = f"infeasible: {exc}"
        return out
    out.update(f1m=f1m, g1m=g1m, feasible=True)
    return out


def kinetic_readouts(f1m, g1m, F1w, phi_u=1.0):
    """Model read-outs of a pure mutant population relative to the wild type (lambda_w = 1)."""
    f1w, g1w = F1w, 1.0 - F1w
    g2w = G2_OVER_LAMBDA
    g2m = g2w * g1m / g1w
    per = {k: xb.periodic_force(f1m, g1m, *v) for k, v in PATTERNS.items() if v is not None}
    return {"duty_mut": xb.duty(f1m, g1m), "phi_F_isometric": phi_u * xb.duty(f1m, g1m) / F1w,
            "half_rise_ratio": xb.half_rise_time(f1m, g1m) / xb.half_rise_time(f1w, g1w),
            "half_relax_ratio": xb.half_relaxation_time(g1m) / xb.half_relaxation_time(g1w),
            "turnover_ratio": xb.isometric_turnover(f1m, g1m) / xb.isometric_turnover(f1w, g1w),
            "vmax_ratio": phi_u * xb.v_max(f1m, g1m, g2m) / xb.v_max(f1w, g1w, g2w),
            "residual_over_peak_int_2_2": per["int_2_2"]["residual"] / per["int_2_2"]["peak"],
            "residual_over_peak_wt_int_2_2": (lambda q: q["residual"] / q["peak"])(xb.periodic_force(f1w, g1w, 2.0, 2.0))}


# ---------------------------------------------------------------------------------------------------
# Rod link
# ---------------------------------------------------------------------------------------------------
def classify_lumped(p, beta, cobb, phi, tau_kick=None, rules=None):
    """M4 regime rules applied to the lumped (L1') end state; one half wave by construction."""
    cobb_thr = 10.0 if rules is None else rules["cobb_threshold_deg"]
    fus_thr = 0.05 if rules is None else rules["fusion_threshold"]
    tk = p["tau_kick_weeks"] if tau_kick is None else tau_kick
    kick = 1.0 - np.exp(-(p["T_gest_weeks"] - p["t_start_weeks"]) / tk)
    Pi_M = p["Pi_M_WT"] * np.asarray(beta, float) * kick
    reg = np.where((cobb < cobb_thr) & (phi < fus_thr), "homeostatic",
                   np.where(Pi_M < 1.0, "hypotonic_collapse",
                            np.where(phi >= fus_thr, "hypercontractile_fusion", "single_curve")))
    return reg


def rod_lumped(p, beta, tau_kick=None, rules=None):
    """L1' (M19) end state for an array of beta values: Cobb angle, fusion indicator, regime."""
    beta = np.atleast_1d(np.asarray(beta, float))
    o = rr.simulate_ode(p, beta=beta, n_paths=len(beta), record=False, tau_kick=tau_kick)["final"]
    cobb, phi = np.asarray(o["cobb_deg"], float), np.asarray(o["phi"], float)
    return cobb, phi, classify_lumped(p, beta, cobb, phi, tau_kick, rules)


def rod_full_job(job):
    """L0 (M4 full rod as delivered) for one beta.  job = {"beta": float}."""
    cfg = rk.load_config()
    r = rk.simulate(rk.base_params(cfg), {"beta": float(job["beta"])})
    f = r["final"]
    return {"beta": float(job["beta"]), "L0_cobb_deg": float(f["cobb_deg"]), "L0_phi_max": float(f["phi_max"]),
            "L0_Pi_E_mean": float(f["Pi_E_mean"]), "L0_Pi_M": float(f["Pi_M"]),
            "L0_terminated": bool(r["status"]["terminated"]),
            "L0_regime": rk.classify(f, cfg["regime_rules"], r["status"]["terminated"])}


def rod_m20_job(job):
    """M20 (3D, postnatal, reflex) for one beta.  job = {"beta": float, "fusion_locks": 0 | 1, "H_basal": float}."""
    from . import rod_postnatal as rpn
    from . import rod_postnatal_phase as rpp
    cfg = rpn.load_config()
    mods = {"beta": float(job["beta"])}
    if job.get("H_basal"):
        mods["H_basal"] = float(job["H_basal"])
    r = rpp.run_job({"p": rpn.base_params(cfg), "over": {"fusion_locks": 1} if job.get("fusion_locks") else {},
                     "mods": mods})
    return {"beta": float(job["beta"]), "fusion_locks": int(bool(job.get("fusion_locks"))),
            "cobb_term_deg": float(r["cobb_term_deg"]), "phi_term": float(r["phi_term"]),
            "cobb_20y_deg": float(r["cobb_deg"]), "phi_20y": float(r["phi_max"]), "terminated": bool(r["terminated"]),
            "regime_20y": rpn.classify(r, r["terminated"], 0.0, cfg["definitions"])}


def rod_params_from_uniform(cfg, u):
    """Rod parameters for one point of the unit cube (25 coordinates): the 24 parameters of the M4 sensitivity
    list, log-uniform within a factor ROD_FACTOR, and tau_kick log-uniform on TAU_KICK_RANGE."""
    names = cfg["sensitivity"]["parameters"]
    base = rph.raw_params(cfg)
    raw = dict(base)
    for name, ui in zip(names, u[:len(names)]):
        raw[name] = rph.scaled(base, name, ROD_FACTOR ** (2.0 * ui - 1.0))
    lo, hi = TAU_KICK_RANGE
    raw["tau_kick_weeks"] = float(lo * (hi / lo) ** u[len(names)])
    return rk.derive(raw)


# ---------------------------------------------------------------------------------------------------
# Sampling of the force parameter from the unit cube
# ---------------------------------------------------------------------------------------------------
def _lognormal(ratio, cv, u):
    return ratio * np.exp(np.sqrt(np.log1p(cv ** 2)) * norm.ppf(u))


def _index(u, n):
    return np.minimum((u * n).astype(int), n - 1)


def beta_samples(inp, U):
    """Force parameter of one measured row for the points U (n, N_COLS) of the unit cube (chain K; chain S for
    rows that have only a measured force).  NaN where the scheme has no solution."""
    n = len(U)
    m = (M_RANGE[0] + (M_RANGE[1] - M_RANGE[0]) * U[:, COLS["mixing"][0]]) if inp["mixture"] == "pure_mutant" else np.ones(n)
    if inp["case"] == "S_only":
        return beta_mixture(_lognormal(inp["S"]["ratio"], inp["S"]["cv"], U[:, MEAS_SLOT["S"]]), m)
    F1w = np.asarray(F1W_GRID)[_index(U[:, COLS["xbridge_form"][0]], len(F1W_GRID))]
    choice = _index(U[:, COLS["xbridge_form"][1]], len(inp["D"]))
    phi_g = np.empty(n)
    for i, d in enumerate(inp["D"]):
        v = _lognormal(d["ratio"], d["cv"], U[:, MEAS_SLOT[f"D{i}"]])
        phi_g = np.where(choice == i, v, phi_g)
    phi_J = _lognormal(inp["J"]["ratio"], inp["J"]["cv"], U[:, MEAS_SLOT["J"]]) if inp["J"] else None
    phi_l = _lognormal(inp["R"]["ratio"], inp["R"]["cv"], U[:, MEAS_SLOT["R"]]) if inp["R"] else None
    phi_u = _lognormal(inp["U"]["ratio"], inp["U"]["cv"], U[:, MEAS_SLOT["U"]]) if inp["U"] else np.ones(n)
    f1m, g1m = solve_vec(inp["case"], F1w, phi_g, phi_J, phi_l)
    pat = _index(U[:, COLS["activation"][0]], len(PATTERN_NAMES))
    phi_force = np.full(n, np.nan)
    for i, name in enumerate(PATTERN_NAMES):
        sel = pat == i
        if sel.any():
            phi_force[sel] = force_ratio_pattern(f1m[sel], g1m[sel], F1w[sel], name, phi_u[sel])
    return beta_mixture(phi_force, m)


def functional_fraction(ddg, margin):
    """M-A: fraction of folded, functional mutant heads, q = 1 / (1 + exp((ddG - margin) / RT))."""
    return 1.0 / (1.0 + np.exp((np.asarray(ddg, float) - margin) / RT_KCAL))


def beta_stability_samples(ddg, rmse, U):
    """Force parameter under M-A for one substitution (ddG error, margin grid, mixing fraction sampled)."""
    d = ddg + rmse * norm.ppf(U[:, COLS["ddG_error"][0]])
    margin = np.asarray(MARGIN_GRID)[_index(U[:, COLS["stability_mapping"][0]], len(MARGIN_GRID))]
    m = M_RANGE[0] + (M_RANGE[1] - M_RANGE[0]) * U[:, COLS["mixing"][0]]
    return beta_mixture(functional_fraction(d, margin), m)


# ---------------------------------------------------------------------------------------------------
# Variance decomposition by link (pick-freeze estimators with grouped inputs)
# ---------------------------------------------------------------------------------------------------
def sobol_design(N, seed=42, n_cols=N_COLS):
    rng = np.random.default_rng([seed, 22, 0])
    return rng.random((N, n_cols)), rng.random((N, n_cols))


def pick_freeze(A, B, cols):
    AB = A.copy()
    AB[:, cols] = B[:, cols]
    return AB


def sobol_indices(fA, fB, fAB):
    """First-order (Saltelli 2010) and total-order (Jansen) indices from model outputs at A, B and AB_g.

    fAB: dict group -> array.  Rows with a NaN in any array are dropped (complete case).  Returns
    (table dict group -> (S1, ST), n_used, variance)."""
    ok = ~(np.isnan(fA) | np.isnan(fB))
    for v in fAB.values():
        ok &= ~np.isnan(v)
    a, b = fA[ok], fB[ok]
    var = float(np.var(np.concatenate([a, b]))) if ok.any() else 0.0
    out = {}
    for g, v in fAB.items():
        c = v[ok]
        if var <= 0.0:
            out[g] = (np.nan, np.nan)
        else:
            out[g] = (float(np.mean(b * (c - a)) / var), float(0.5 * np.mean((a - c) ** 2) / var))
    return out, int(ok.sum()), var


def sobol_bootstrap(fA, fB, fAB, n_boot=1000, seed=42):
    """Percentile 95 % intervals of the indices by resampling the base points."""
    ok = ~(np.isnan(fA) | np.isnan(fB))
    for v in fAB.values():
        ok &= ~np.isnan(v)
    idx = np.flatnonzero(ok)
    rng = np.random.default_rng([seed, 22, 3])
    res = {g: ([], []) for g in fAB}
    if len(idx) < 2:
        return {g: ((np.nan, np.nan), (np.nan, np.nan)) for g in fAB}
    draws = rng.integers(0, len(idx), size=(n_boot, len(idx)))
    for d in draws:
        ii = idx[d]
        a, b = fA[ii], fB[ii]
        var = np.var(np.concatenate([a, b]))
        for g, v in fAB.items():
            c = v[ii]
            res[g][0].append(np.mean(b * (c - a)) / var if var > 0 else np.nan)
            res[g][1].append(0.5 * np.mean((a - c) ** 2) / var if var > 0 else np.nan)
    out = {}
    for g, (s1, st) in res.items():
        s1, st = np.asarray(s1), np.asarray(st)
        if np.all(np.isnan(s1)):
            out[g] = ((np.nan, np.nan), (np.nan, np.nan))
        else:
            out[g] = (tuple(np.nanpercentile(s1, [2.5, 97.5])), tuple(np.nanpercentile(st, [2.5, 97.5])))
    return out


def propagate(samplers, cfg, N=1024, seed=42, groups=None, progress=None):
    """Monte Carlo over all links for several chain rows at once.

    samplers: dict row name -> callable(U) -> beta array.  The rod parameters of base point j are shared by
    all rows, so one lumped-model call evaluates every row.  Returns dict name -> {"beta": {A, B, AB}, "cobb":
    {...}, "nonhomeostatic": {...}, "regime_A", "regime_B"}."""
    groups = list(groups or COLS)
    A, B = sobol_design(N, seed)
    names = list(samplers)
    bA = np.array([samplers[k](A) for k in names])
    bB = np.array([samplers[k](B) for k in names])
    nonrod = [g for g in groups if g != "rod"]
    bAB = {g: np.array([samplers[k](pick_freeze(A, B, COLS[g])) for k in names]) for g in nonrod}
    bAB["rod"] = bA                                            # beta does not depend on the rod link
    rules = cfg["regime_rules"]
    nn = len(names)
    cobb = {k: np.full((nn, N), np.nan) for k in ["A", "B"] + groups}
    reg = {k: np.full((nn, N), "", dtype=object) for k in ["A", "B"] + groups}
    for j in range(N):
        pA = rod_params_from_uniform(cfg, A[j, COLS["rod"]])
        pB = rod_params_from_uniform(cfg, B[j, COLS["rod"]])
        stackA = np.concatenate([bA[:, j]] + [bAB[g][:, j] for g in nonrod])
        stackB = np.concatenate([bB[:, j], bA[:, j]])
        for p, stack, keys in ((pA, stackA, ["A"] + nonrod), (pB, stackB, ["B", "rod"])):
            bad = np.isnan(stack)
            c, _, r = rod_lumped(p, np.where(bad, 1.0, stack), rules=rules)
            c = np.where(bad, np.nan, c)
            r = np.where(bad, "", r)
            for i, key in enumerate(keys):
                cobb[key][:, j] = c[i * nn:(i + 1) * nn]
                reg[key][:, j] = r[i * nn:(i + 1) * nn]
        if progress and (j + 1) % progress == 0:
            print(f"[m22] propagate {j + 1}/{N}", flush=True)
    out = {}
    for i, k in enumerate(names):
        nonh = {key: np.where(reg[key][i] == "", np.nan, (reg[key][i] != "homeostatic").astype(float)) for key in reg}
        out[k] = {"beta": {"A": bA[i], "B": bB[i], **{g: bAB[g][i] for g in groups}},
                  "cobb": {key: cobb[key][i] for key in cobb}, "nonhomeostatic": nonh,
                  "regime_A": reg["A"][i], "regime_B": reg["B"][i]}
    return out


# ---------------------------------------------------------------------------------------------------
# Chain entry from M21 stability
# ---------------------------------------------------------------------------------------------------
def origin_fit(x, y):
    """Least-squares line through the origin y = b x: slope, residual SD (n - 1 d.o.f.), leave-one-out errors,
    share of sum y^2 explained."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    n = len(x)
    sxx = float(np.sum(x * x))
    b = float(np.sum(x * y) / sxx) if sxx > 0 else np.nan
    res = y - b * x
    sd = float(np.sqrt(np.sum(res ** 2) / (n - 1))) if n > 1 else np.nan
    loo = []
    for i in range(n):
        keep = np.arange(n) != i
        s = float(np.sum(x[keep] ** 2))
        loo.append(float(y[i] - (np.sum(x[keep] * y[keep]) / s) * x[i]) if s > 0 else np.nan)
    syy = float(np.sum(y * y))
    return {"slope": b, "residual_sd": sd, "loo_errors": loo, "loo_rmse": float(np.sqrt(np.nanmean(np.square(loo)))) if n > 1 else np.nan,
            "explained_share_uncentered": float(1.0 - np.sum(res ** 2) / syy) if syy > 0 else np.nan, "n": n}


def auroc(lower_class, higher_class):
    """P(x < y) + 0.5 P(x = y) for x in lower_class, y in higher_class."""
    x = np.asarray(lower_class, float)[:, None]
    y = np.asarray(higher_class, float)[None, :]
    return float(np.mean((x < y) + 0.5 * (x == y)))
