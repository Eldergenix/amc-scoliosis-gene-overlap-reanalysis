"""M20 gate: verification of the three-dimensional, postnatal, closed-loop rod.

No test asserts a model outcome (which regime a parameter set falls into, or the answer to the pre-registered
question).  The tests check analytic limits, agreement with independent reference solvers, convergence under
refinement, invariants, determinism, the definitions fixed in CHANGELOG_m20.md section 1, and file schemas.
Synthetic inputs are labelled SYNTHETIC and are never written to results/.
"""
import json

import numpy as np
import pandas as pd
import pytest
import yaml

from amc_sc import EXTERNAL, RAW, REPO_ROOT, RESULTS, fetch
from amc_sc import rod3d as r3
from amc_sc import rod3d_verify as v3
from amc_sc import rod_feedback as rf
from amc_sc import rod_kinetics as rk
from amc_sc import rod_model as rm
from amc_sc import rod_postnatal as rpn
from amc_sc import rod_postnatal_phase as rpp
from amc_sc import m20

OUT = RESULTS / "m20"
RHO2, RHO3 = 2.0, 0.75


@pytest.fixture(scope="module")
def cfg():
    return rpn.load_config()


@pytest.fixture(scope="module")
def tol(cfg):
    return cfg["tolerances"]


@pytest.fixture(scope="module")
def p(cfg):
    return rpn.base_params(cfg)


@pytest.fixture(scope="module")
def cfg4():
    return rk.load_config()


@pytest.fixture(scope="module")
def coarse_runs(cfg4, p):
    """Extended runs on a coarse grid (N = 30, steps 0.5) with full fields, for invariant checks."""
    return {g: rpn.simulate(p, rk.genotype_mods(cfg4, g), N=30, dt=0.5, dtheta=0.5, fields=True)
            for g in ("WT", "ZC4H2_loss", "CHRNG_loss", "MYH3_gain")}


@pytest.fixture(scope="module")
def state3d():
    """Equilibrium of a fully coupled 3D problem (sagittal programme, coronal couple, gravity, foundation)."""
    return v3.coupled_3d_problem(30, 0.5)


@pytest.fixture(scope="module")
def stored():
    return json.loads((OUT / "verification.json").read_text())


@pytest.fixture(scope="module")
def reg():
    return pd.read_parquet(OUT / "sweep_regimes.parquet")


# ------------------------------------------------------------------------------------------------
# Configuration, inputs, growth curve
# ------------------------------------------------------------------------------------------------
def test_config_flags_every_parameter(cfg, cfg4):
    flags = {"assumption", "cited", "normalization", "numerical"}
    for sec in ("inherited_m4", "parameters"):
        for name, v in cfg[sec].items():
            assert v["flag"] in flags, name
            if v["flag"] == "cited":
                assert v.get("citation"), name
    for name, v in cfg["genotype_variants"].items():
        assert v["flag"] == "assumption"
    assert cfg["meta"]["parameters_fitted_to_data"] is False
    assert cfg["meta"]["design_logged_utc"].startswith("2026-11-30T")
    for name, v in cfg["inherited_m4"].items():                      # inherited values identical to M4
        assert v["value"] == cfg4["parameters"][name]["value"], name
    assert (OUT / "m20_rod3d_params.yaml").read_text() == rpn.CONFIG_PATH.read_text()


def test_cdc_cache_matches_manifest_entries():
    ent = json.loads((RAW / "MANIFEST_m20_entries.json").read_text())
    assert set(ent) == set(rpn.CDC_FILES)
    for name, e in ent.items():
        path = EXTERNAL / name
        assert path.exists(), name
        assert fetch.sha256_file(path) == e["sha256"] and path.stat().st_size == e["bytes"]
        assert e["url"] == rpn.CDC_FILES[name] and e["http_status"] == 200


def test_growth_table_is_monotone_and_reproducible():
    t = rpn.build_growth_table()
    pd.testing.assert_frame_equal(t, pd.read_parquet(rpn.GROWTH_PATH))
    for sex in (1, 2):
        q = t[t.sex_code == sex]
        assert q.age_months.iloc[0] == 0.0 and q.age_months.iloc[-1] == 240.0
        assert np.all(np.diff(q.age_months) > 0) and np.all(np.diff(q.lnL_rel) > 0)
        step = np.diff(q.lnL_rel)
        i24 = int(np.searchsorted(q.age_months.values, 24.0))
        assert step[i24 - 1] < 3 * step[i24 - 2]                       # no jump where length meets stature
        age, lnl = rpn.growth_arrays(sex, t)
        assert np.all(np.diff(lnl) > 0) and abs(lnl[-1] - q.lnL_rel.iloc[-1]) < 1e-9


def test_postnatal_grid_has_equal_developmental_steps(p):
    th, age = rpn.postnatal_grid(p)
    d = np.diff(np.concatenate([[p["T_gest_weeks"]], th]))
    assert np.allclose(d, d[0], rtol=1e-12) and d[0] <= p["dtheta_post"] + 1e-12
    assert age[-1] == p["age_end_years"] and np.all(np.diff(age) > 0)
    total = np.interp(p["age_end_years"], p["growth_age"], p["growth_lnl"]) / p["g_axial"]
    assert abs((th[-1] - p["T_gest_weeks"]) - total) < 1e-9
    th2, _ = rpn.postnatal_grid(p, 0.125)
    assert len(th2) == 2 * len(th) or abs(len(th2) - 2 * len(th)) <= 1


# ------------------------------------------------------------------------------------------------
# Definitions: curves, double curve, regimes
# ------------------------------------------------------------------------------------------------
def test_turning_points_on_synthetic_sequences():
    """SYNTHETIC angle sequences."""
    s = np.linspace(0, 1, 201)
    assert r3.turning_points(np.zeros(50), 1.0) == []
    assert r3.turning_points(10 * s, 1.0) == [0, 200]
    a = 20 * np.cos(2 * np.pi * s)
    assert r3.turning_points(a, 1.0) == [0, 100, 200]
    wig = 10 * s + 0.2 * np.sin(40 * np.pi * s)                       # ripples below the reversal threshold
    tp = r3.turning_points(wig, 1.0)
    assert len(tp) == 2 and tp[0] == 0
    assert len(r3.turning_points(wig, 0.05)) > 2


def test_curve_summary_on_synthetic_shapes():
    """SYNTHETIC tangent-angle profiles: C curve, S curve, unequal S curve."""
    s = np.linspace(0, 1, 401)
    c = r3.curve_summary(np.radians(15 * np.cos(np.pi * s)))
    assert c["n_curves"] == 1 and not c["double_curve"] and abs(c["cobb_total_deg"] - 30) < 1e-9
    assert abs(c["curve_neg_deg"] - 30) < 1e-9 and c["curve_pos_deg"] == 0.0
    d = r3.curve_summary(np.radians(15 * np.cos(2 * np.pi * s)))
    assert d["n_curves"] == 2 and d["double_curve"] and d["double_curve_secondary"]
    assert abs(d["curve_pos_deg"] - 30) < 1e-9 and abs(d["curve_neg_deg"] - 30) < 1e-9 and abs(d["balance_ratio"] - 1) < 1e-9
    prof = np.where(s < 0.7, 15 * np.cos(np.pi * s / 0.7), -15 + 4 * (1 - np.cos(np.pi * (s - 0.7) / 0.3)))
    e = r3.curve_summary(np.radians(prof))
    assert e["n_curves"] == 2 and not e["double_curve"]                # second curve is 8 deg < 10 deg
    assert abs(e["curve_pos_deg"] - 8) < 1e-9 and abs(e["balance_ratio"] - 8 / 30) < 1e-9
    assert r3.curve_summary(np.radians(prof), thr=5.0)["double_curve"]
    m = r3.curve_summary(-np.radians(prof))                              # mirror image swaps the signs
    assert abs(m["curve_neg_deg"] - 8) < 1e-9 and abs(m["curve_pos_deg"] - 30) < 1e-9


def test_regime_rules_and_primary_indicator(cfg):
    """SYNTHETIC end states: order of the rules fixed in the design."""
    defs = cfg["definitions"]
    base = {"cobb_deg": 3.0, "phi_max": 0.0, "double_curve": False, "double_curve_secondary": False, "Dc_min": np.inf}
    f = lambda **kw: {**base, **kw}
    assert rpn.classify(f(), False, 0.0, defs) == "homeostatic"
    assert rpn.classify(f(), True, 0.0, defs) == "out_of_range"
    assert rpn.classify(f(Dc_min=0.8), True, 1.0, defs) == "feedback_instability"
    assert rpn.classify(f(Dc_min=0.8), False, 0.5, defs) == "homeostatic"
    assert rpn.classify(f(Dc_min=0.8), False, 0.8, defs) == "feedback_instability"
    assert rpn.classify(f(Dc_min=0.0), False, 0.0, defs) == "homeostatic"          # D = 0: no delay instability
    assert rpn.classify(f(phi_max=0.05), False, 0.0, defs) == "fusion"
    assert rpn.classify(f(cobb_deg=30.0, phi_max=0.2, double_curve=True), False, 0.0, defs) == "fusion"
    assert rpn.classify(f(cobb_deg=30.0, double_curve=True), False, 0.0, defs) == "double_curve_no_fusion"
    assert rpn.classify(f(cobb_deg=30.0), False, 0.0, defs) == "single_curve_no_fusion"
    assert rpn.classify(f(cobb_deg=10.0), False, 0.0, defs) == "single_curve_no_fusion"
    dc = f(cobb_deg=30.0, double_curve=True)
    assert rpn.double_curve_without_fusion(dc, False, 0.0, defs)
    assert not rpn.double_curve_without_fusion(dc, True, 0.0, defs)
    assert not rpn.double_curve_without_fusion({**dc, "phi_max": 0.05}, False, 0.0, defs)
    assert not rpn.double_curve_without_fusion({**dc, "Dc_min": 0.4}, False, 0.5, defs)
    assert not rpn.double_curve_without_fusion(dc, False, 0.0, defs, secondary=True)
    assert defs["cobb_threshold_deg"] == 10.0 and defs["fusion_threshold"] == 0.05
    assert defs["regime_order"] == rpn.REGIMES


# ------------------------------------------------------------------------------------------------
# V1-V4: the M4 benchmarks and regression
# ------------------------------------------------------------------------------------------------
def test_m4_benchmarks_helix_twist_elastica(tol):
    b = v3.m4_benchmarks()
    assert b["helix"]["max_elastic_strain"] < tol["helix_strain"]
    assert abs(b["helix"]["end_to_end_numeric"] - b["helix"]["end_to_end_discrete_helix"]) < tol["helix_end_to_end"]
    assert b["twist"]["kappa3_numeric_max_error"] < tol["twist"]
    for lr in ("load_ratio_1.2", "load_ratio_1.5"):
        e = b["elastica"][lr]
        assert e["end_slope_rel_error"][1] < tol["elastica_end_slope_rel"]
        assert min(e["end_slope_order"]) >= tol["order_min"]


def test_extension_switched_off_reproduces_m4(tol, cfg4):
    reg_ = v3.m4_regression()
    gm4 = pd.read_csv(RESULTS / "m4" / "genotype_mapping.csv").set_index("genotype_class")
    for name, r in reg_.items():
        assert r["max_abs_diff_cobb_deg"] < tol["m4_regression_deg"], name
        assert r["max_abs_diff_phi"] < 1e-9 and r["max_abs_diff_Pi_E"] < 1e-9
        assert abs(r["cobb_T_deg"] - gm4.loc[name, "cobb_deg_at_T"]) < 1e-4       # stored M4 table (6 significant digits)


# ------------------------------------------------------------------------------------------------
# V5-V6: gravity
# ------------------------------------------------------------------------------------------------
def test_gravity_axial_force_profile(tol):
    g = v3.gravity_statics()
    assert g["max_abs_error_vs_nodal_sum"] < tol["gravity_axial_force"] and g["lateral_displacement"] == 0.0
    N, W, ft = 60, 5.0, 0.3
    above = r3.weight_above(N, W, ft)
    cont = W * r3.weight_above_continuous((np.arange(N) + 0.5) / N, ft)
    assert np.abs(above[:-1] - cont[:-1]).max() < 2.0 * W / N ** 2        # second order except in the last segment
    assert abs(above[0] + r3.weight_density(N, W, ft)[0] / (2 * N) - W) < 2.0 * W / N ** 2
    assert abs(np.trapezoid(r3.weight_density(4000, 1.0, ft), dx=1 / 4000) - 1.0) < 1e-6


def test_reference_solver_reproduces_greenhill_and_euler(tol):
    g = r3.greenhill_clamped_free()
    assert abs(g - 7.8373) < 1e-4                                           # tabulated value of (9/4) j^2
    assert abs(r3.column_critical_load(lambda s: 1.0 - s, "clamped_free") / g - 1.0) < tol["greenhill_rel"]
    assert abs(r3.column_critical_load(lambda s: np.ones_like(s), "pinned") / rm.PI2 - 1.0) < tol["greenhill_rel"]
    kb = 9.0                                                                # Winkler column: min_n (n^2 + kbar / n^2) pi^2
    ref = rm.PI2 * rm.analytic_min_factor(kb)[0]
    assert abs(r3.column_critical_load(lambda s: np.ones_like(s), "pinned", k_found=rm.PI4 * kb) / ref - 1.0) < 1e-6


def test_selfweight_buckling_of_the_3d_rod_converges(tol):
    sw = v3.selfweight_buckling()
    assert sw["greenhill_relative_error"] < tol["greenhill_rel"]
    for c in sw["pinned_cases"]:
        assert abs(c["relative_error"][1]) < tol["selfweight_rel_N60"], c["case"]
        assert min(c["order"]) >= tol["order_min"], c["case"]


# ------------------------------------------------------------------------------------------------
# V7-V8 and structure of the 3D statics
# ------------------------------------------------------------------------------------------------
def test_3d_rod_agrees_with_independent_bvp_solution(tol):
    for c in v3.bvp_crosscheck(us=(0.0, 0.5, 1.0)):
        assert c["bvp_status"] == 0 and c["bvp_rms_residual"] < 1e-7
        assert c["max_position_error"][1] < tol["bvp_position_N60"]
        assert min(c["position_order"]) >= tol["order_min"] and min(c["frame_order"]) >= tol["order_min"]
        assert c["axial_rot_max_deg"] > 0.1 and c["cobb_deg"] > 1.0          # the case exercises twist-bend coupling


def test_twist_bend_identity(tol):
    tb = v3.twist_bend()
    assert tb["relative"][2] < tol["twist_bend_identity_rel_N120"]
    assert min(tb["order"]) >= tol["order_min"]
    assert max(tb["discrete_torsional_balance_error"]) < 1e-11


def test_programmed_centerline_is_the_unloaded_shape():
    for u in (0.0, 0.4, 1.0):
        kp = r3.sagittal_profile(40, 30.0, 30.0, u)
        assert abs(kp[0, 1]) < 1e-12 and abs(kp[-1, 1]) < 1e-12 and not kp[:, [0, 2]].any()
        pr = rm.RodProblem.uniform(40, rho2=RHO2, rho3=RHO3)
        st = rm.load_path(lambda t: pr.with_(kappa0=t * kp), np.linspace(0, 1, 6))[-1][1]
        assert np.abs(st.r - r3.programmed_centerline(kp)).max() < 1e-10
    k0 = r3.sagittal_profile(4000, 30.0, 30.0, 0.0)[:, 1]
    assert abs(np.degrees(np.trapezoid(k0, dx=1 / 4000)) - 30.0) < 1e-4       # prenatal C curve of 30 deg
    k1 = r3.sagittal_profile(3000, 30.0, 30.0, 1.0)[:, 1]
    thirds = [np.degrees(np.trapezoid(k1[i:i + 1001], dx=1 / 3000)) for i in (0, 1000, 2000)]
    assert np.allclose(thirds, [-30.0, 30.0, -30.0], atol=1e-4)                # lordosis, kyphosis, lordosis


def test_balanced_programme_is_an_equilibrium_of_the_loaded_column(p):
    """Without coronal asymmetry the loaded wild-type column keeps its programmed sagittal shape exactly."""
    N = 30
    p0 = dict(p, Pi_delta_WT=0.0)
    g = dict(rpn.GENOTYPE_DEFAULTS)
    for theta, age in ((20.0, None), (45.0, 0.5)):
        d = rpn.drive(p0, g, rk.Control(), theta, age, N)
        d["Pi_G"] = 0.0
        y = rk.initial_state(p0, g, N)
        y.k0 = d["kprog"].copy()
        cl, pas = rpn.rod_problems(p0, g, y, d, N)
        flat = cl.with_(kappa0=np.zeros((N + 1, 3)), f_dead=None)
        x, _ = rm.solve(flat, rm.RodState.straight(N, flat.P))
        x, info = rm.track(flat, cl, x, ref_sign=rm.jacobian_det_sign(x, flat), n_init=8)
        assert info["converged"]
        assert np.abs(rm._kinematics(x, cl)["kap"] - d["kprog"][1:N]).max() < 1e-8
        assert np.abs(x.r - d["rprog"]).max() < 1e-8


def test_closed_loop_is_equivalent_to_a_reflex_couple(state3d):
    """Stiffness (1 + G) B with shifted intrinsic strain == passive rod + couple G B (kappa - kappa_set)."""
    pr, x = state3d
    rng = np.random.default_rng(42)                                           # SYNTHETIC perturbation of the state
    xp = rm.retract(x, 1e-3 * rng.standard_normal(9 * pr.N + 4))
    kset = r3.sagittal_profile(pr.N, 30.0, 30.0, 0.5)
    for G in (0.5, 2.0):
        cl = r3.closed_loop(pr, G, kset)
        kap = rm._kinematics(xp, pr)["kap"]
        B = pr.E1[1:pr.N, None] * np.array([1.0, pr.rho2, pr.rho3])
        ca = pr.c_act.copy()
        ca[1:pr.N] += G * B * (kap - kset[1:pr.N])
        assert np.abs(rm.residual(xp, cl) - rm.residual(xp, pr.with_(c_act=ca))).max() < 1e-11
    assert r3.closed_loop(pr, 0.0, kset) is pr


def test_stiffness_scaling_keeps_the_equilibrium_and_is_affine(state3d):
    pr, x = state3d
    R0 = rm.residual(x, pr)
    for a in (0.3, 2.0, 5.0):
        assert np.abs(rm.residual(x, r3.scaled_stiffness(pr, x, a)) - R0).max() < 1e-11
    J1, JB = r3.jacobian_stiffness_part(x, pr)
    J3 = rm.dense_jacobian(x, r3.scaled_stiffness(pr, x, 3.0))
    assert np.abs(J3 - J1 - 2.0 * JB).max() < 1e-8 * np.abs(J1).max()


# ------------------------------------------------------------------------------------------------
# V10: feedback loop with gain and delay
# ------------------------------------------------------------------------------------------------
def test_lambert_roots_against_independent_collocation(tol):
    assert v3.lambert_check()["max_abs_difference_lambert_vs_collocation"] < tol["lambert_root"]
    for k, G, D in ((-0.5, 1.5, 0.7), (0.2, 1.0, 1.3), (-1.0, 3.0, 0.2)):   # the root satisfies the characteristic equation
        lam = rf.rightmost_root(k, G, D)
        assert abs(lam + k + G * np.exp(-lam * D)) < 1e-12
    assert rf.rightmost_root(0.3, 0.0, 1.0) == -0.3 and rf.rightmost_root(0.3, 1.0, 0.0) == -1.3


def test_critical_delay_formula_properties():
    for k, G in ((-0.5, 1.5), (0.0, 1.0), (0.4, 0.9), (-1.9, 2.0)):
        Dc = rf.critical_delay(k, G)
        lam = rf.rightmost_root(k, G, Dc)
        assert abs(lam.real) < 1e-9 and abs(abs(lam.imag) - rf.hopf_frequency(k, G)) < 1e-9
        assert rf.rightmost_root(k, G, 0.95 * Dc).real < 0 < rf.rightmost_root(k, G, 1.05 * Dc).real
        assert rf.loop_stable(k, G, 0.95 * Dc) and not rf.loop_stable(k, G, 1.05 * Dc)
    assert rf.critical_delay(0.5, 0.5) == np.inf and rf.critical_delay(0.9, 0.2) == np.inf   # delay-independent
    assert rf.critical_delay(-1.0, 1.0) == 0.0 and rf.critical_delay(-2.0, 1.0) == 0.0       # statically unstable
    ks = np.linspace(-0.99, 0.99, 50)
    dc = np.array([rf.critical_delay(k, 1.0) for k in ks])
    assert np.all(np.diff(dc) > 0)                                           # the smallest k is the critical mode
    assert abs(rf.critical_delay(-1.0 + 1e-9, 1.0) - 1.0) < 1e-4            # limit 1 / G as k -> -G
    for k in (-0.5, -1.0, -2.0):                                             # stabilizable iff D < 1 / |k|
        best = max(rf.critical_delay(k, G) for G in np.linspace(abs(k) + 1e-6, 20 * abs(k), 4000))
        assert best <= 1.0 / abs(k) + 1e-9 and best > 0.999 / abs(k)


def test_kmin_three_ways(tol):
    rows = v3.kmin_checks()
    N = 40
    h = 1.0 / N
    mu1 = (4.0 / h ** 2) * np.sin(np.pi * h / 2.0) ** 2
    for G, load, kb in ((1.5, 1.5, 0.0), (0.5, 0.8, 1.0), (2.0, 2.5, 4.5)):
        pas = rm.RodProblem.uniform(N, Pi_F=load * mu1 / rm.PI2, kbar=kb, rho2=RHO2, rho3=RHO3)
        cl = r3.closed_loop(pas, G, np.zeros((N + 1, 3)))
        st = rm.RodState.straight(N, pas.P)
        ka, im = rf.kmin_arnoldi(st, cl, G)
        assert im == 0.0 and abs(ka - rf.kmin_uniform(N, pas.P, rm.PI4 * kb)) < tol["kmin_closed_form"]
        assert abs(ka - rf.kmin_dense(st, cl, G)[0]) < tol["kmin_dense"]
        assert rf.kmin_arnoldi(st, cl, G) == (ka, im)                         # deterministic
    for r in rows:
        assert r["max_imag_dense"] < 1e-9
        if r["state"].startswith("curved") or r["G"] < 2.0:                   # determinant search: non-degenerate cases
            assert abs(r["k_min_det"] - r["k_min_dense"]) < tol["kmin_dense"]
    assert abs(rf.kmin_uniform(N, 0.0, 0.0) - 1.0) < 1e-12                    # unloaded rod: k = 1 for every mode


def test_kmin_along_a_run_matches_dense_eigenproblem(coarse_runs, tol):
    for g in ("WT", "ZC4H2_loss"):
        r = coarse_runs[g]
        x, cl, d = r["rod_state"], r["problem"], r["drive"]
        dense, im = rf.kmin_dense(x, cl, d["G_t"])
        assert im < 1e-9 and abs(r["final"]["k_min"] - dense) < tol["kmin_dense"]
        assert r["final"]["k_min"] + d["G_t"] > 0                             # tracked branch is statically stable
        assert abs(r["ts"]["D_c"][-1] - rf.critical_delay(r["final"]["k_min"], d["G_t"])) < 1e-12


def test_static_margin_of_the_closed_loop(tol):
    for r in v3.static_margin_check(N=60, Gs=(0.5, 2.0), kbars=(1.0, 9.0)):
        assert r["relative_error"] < tol["static_margin_rel"]


@pytest.mark.parametrize("case", ["uniform", "curved"])
def test_simulated_onset_agrees_with_linear_margin(case, tol):
    o = v3.simulated_onset(case, ms=(10, 20))
    assert o["k_min"] < 0 < o["k_min"] + o["G"]                               # passively unstable, statically stabilized
    assert o["relative_error"][1] < tol["onset_delay_rel"]
    assert o["order"][0] >= tol["onset_order_min"]
    for r in o["roots"]:
        assert r["relative_difference"] < tol["root_rel"]
    assert o["roots"][0]["simulated_real"] < 0 < o["roots"][1]["simulated_real"]


def test_delay_integration_recovers_the_static_closed_loop():
    """Far below the critical delay the perturbed rod relaxes to the closed-loop equilibrium."""
    pas, kset, start, kmin = v3.onset_case_curved(G=1.5)
    Dc = rf.critical_delay(kmin, 1.5)
    sim = rf.simulate_dde(pas, kset, 1.5, 0.3 * Dc, m=10, n_delays=60, start=start)
    assert abs(sim["y"][-1]) < 1e-6 and sim["y"][0] == 1.0
    cl = r3.closed_loop(pas, 1.5, kset)
    assert np.abs(rm.residual(sim["x_eq"], cl)).max() < 1e-10
    assert np.abs(sim["state"].r - sim["x_eq"].r).max() < 1e-8


# ------------------------------------------------------------------------------------------------
# Coupled model: invariants, symmetry, determinism, refinement
# ------------------------------------------------------------------------------------------------
def test_coarse_runs_invariants(coarse_runs, p):
    for g, r in coarse_runs.items():
        ts, f = r["ts"], r["fields"]
        assert r["status"]["max_residual"] <= 1.0001 * p["newton_tol"], g
        assert rm.director_orthonormality_error(r["rod_state"]) < 1e-12
        assert rm.inextensibility_error(r["rod_state"]) < 1e-9
        assert np.all(f["phi"] >= 0) and np.all(f["phi"] <= 1) and np.all(np.diff(ts["phi_max"]) >= -1e-12)
        assert np.all(f["H"] >= 0) and np.all(f["V"] >= 0)
        assert np.all(f["Pi_E"] >= p["E_min"] - 1e-12) and np.all(f["Pi_E"] <= p["E_max"] + 1e-12)
        assert np.all(ts["k_min"][np.isfinite(ts["k_min"])] + ts["G_t"][np.isfinite(ts["k_min"])] > 0)
        n_pre = r["n_pre"]
        assert np.all(np.isnan(ts["age_years"][:n_pre + 1])) and ts["age_years"][-1] == p["age_end_years"]
        assert np.all(ts["Pi_G"][:n_pre + 1] == 0) and np.all(ts["G_t"][:n_pre + 1] == 0)
        u = ts["u_up"][n_pre + 1:]
        assert np.all(np.diff(u) >= 0) and 0 < u[0] < 0.01 and u[-1] > 0.999
        assert abs(ts["Pi_G"][-1] - p["Pi_G_adult"] * u[-1]) < 1e-12 and abs(ts["G_t"][-1] - p["G_fb"] * u[-1]) < 1e-12
        assert np.all(np.diff(ts["t_weeks"]) > 0)
        assert abs(max(f["theta_coronal_deg"]) - min(f["theta_coronal_deg"]) - r["final"]["cobb_deg"]) < 1e-9


def test_prenatal_part_does_not_depend_on_the_postnatal_extension(p, cfg4):
    mods = rk.genotype_mods(cfg4, "CHRNG_loss")
    a = rpn.simulate(p, mods, N=30, dt=0.5, dtheta=0.5)
    b = rpn.simulate(p, mods, N=30, dt=0.5, postnatal=False)
    n = b["n_pre"] + 1
    for k in ("cobb_deg", "phi_max", "Pi_E_mean", "axial_rot_max_deg"):
        assert np.array_equal(a["ts"][k][:n], b["ts"][k])
    assert a["final"]["cobb_term_deg"] == b["final"]["cobb_deg"]


def test_simulation_is_deterministic(p, cfg4):
    mods = rk.genotype_mods(cfg4, "ZC4H2_loss")
    a = rpn.simulate(p, mods, N=30, dt=0.5, dtheta=0.5)
    b = rpn.simulate(p, mods, N=30, dt=0.5, dtheta=0.5)
    for k in rpn.TS_COLUMNS:
        assert np.array_equal(a["ts"][k], b["ts"][k], equal_nan=True), k


def test_mirror_symmetry_of_the_extended_model(p):
    a = rpn.simulate(p, {"a_nmj": 0.4}, N=30, dt=0.5, dtheta=0.5, fields=True, track_kmin=False)
    b = rpn.simulate(p, {"a_nmj": 0.4, "delta_factor": -1.0}, N=30, dt=0.5, dtheta=0.5, fields=True, track_kmin=False)
    assert np.abs(a["fields"]["x"] + b["fields"]["x"]).max() < 1e-7
    assert np.abs(a["fields"]["y"] - b["fields"]["y"]).max() < 1e-7
    assert abs(a["final"]["curve_pos_deg"] - b["final"]["curve_neg_deg"]) < 1e-6
    assert abs(a["final"]["curve_neg_deg"] - b["final"]["curve_pos_deg"]) < 1e-6
    assert abs(a["final"]["axial_rot_max_deg"] - b["final"]["axial_rot_max_deg"]) < 1e-6


def test_planar_control_stays_planar_and_3d_model_twists(p):
    a = rpn.simulate(dict(p, sag_on=0), {"a_nmj": 0.4}, N=30, dt=0.5, dtheta=0.5, fields=True, track_kmin=False)
    assert np.abs(a["fields"]["y"]).max() < 1e-9 and a["final"]["axial_rot_max_deg"] < 1e-6
    assert a["final"]["kappa3_max"] < 1e-9 and a["final"]["sag_range_deg"] < 1e-6
    b = rpn.simulate(p, {"a_nmj": 0.4}, N=30, dt=0.5, dtheta=0.5, track_kmin=False)
    assert b["final"]["kappa3_max"] > 1e-6 and b["final"]["sag_range_deg"] > 1.0     # twist-bend coupling is active


def test_without_reflex_the_delay_is_irrelevant(p, cfg):
    r = rpn.simulate(dict(p, G_fb=0.0), {}, N=30, dt=0.5, dtheta=0.5)
    assert r["final"]["Dc_min"] == np.inf and np.all(r["ts"]["G_t"] == 0)
    regs = {rpn.classify(r["final"], r["status"]["terminated"], D, cfg["definitions"]) for D in cfg["sweep"]["D_delay"]}
    assert len(regs) == 1
    r2 = rpn.simulate(p, {"fb_factor": 0.0}, N=30, dt=0.5, dtheta=0.5)                # genotype route to G = 0
    assert np.array_equal(r["ts"]["cobb_deg"], r2["ts"]["cobb_deg"])


def test_fusion_lock_variant_equals_primary_without_fusion(p):
    a = rpn.simulate(p, {}, N=30, dt=0.5, dtheta=0.5, track_kmin=False)
    b = rpn.simulate(dict(p, fusion_locks=1), {}, N=30, dt=0.5, dtheta=0.5, track_kmin=False)
    assert a["final"]["phi_max"] < 1e-3
    assert np.abs(a["ts"]["cobb_deg"] - b["ts"]["cobb_deg"]).max() < 1e-3


def test_mesh_and_time_step_convergence_of_the_extended_model(stored, tol):
    """Stored refinement study (N = 60 -> 120, step 0.25 -> 0.125) against the tolerance fixed in the design."""
    for g, rows in stored["coupled_refinement"].items():
        base = rows[0]
        for key in ("mesh", "time_step"):
            for when in ("end", "term"):
                ok = (base[f"{key}_rel_change_{when}"] < tol["coupled_refinement_rel"]
                      or base[f"{key}_abs_change_{when}_deg"] < tol["coupled_refinement_abs_deg"])
                assert ok, (g, key, when)


def test_refinement_on_coarse_grids_is_monotone_for_the_wild_type(p):
    c = [rpn.simulate(p, {}, N=N, dt=0.5, dtheta=0.5, track_kmin=False)["final"]["cobb_term_deg"] for N in (15, 30, 60)]
    assert abs(c[2] - c[1]) < abs(c[1] - c[0])
    s = [rpn.simulate(p, {}, N=30, dt=dt, dtheta=dt, track_kmin=False)["final"]["cobb_deg"] for dt in (1.0, 0.5, 0.25)]
    assert abs(s[2] - s[1]) < abs(s[1] - s[0])


# ------------------------------------------------------------------------------------------------
# Sweep machinery, schemas, agreement of stored tables with fresh runs
# ------------------------------------------------------------------------------------------------
def test_sweep_grid_is_the_pre_registered_one(cfg, p):
    sw = cfg["sweep"]
    assert sw["Pi_F"] == [0.2, 0.4, 0.6, 0.8, 1.0, 1.25, 1.5, 1.75, 2.0, 2.5, 3.0, 4.0, 6.0]
    assert sw["kbar"] == [1.0, 2.0, 6.0, 9.0] and sw["Pi_G_adult"] == [0.0, 0.5, 1.0, 2.0]
    assert sw["G_fb"] == [0.0, 0.5, 1.0, 2.0] and sw["Pi_delta"] == [0.01, 0.04]
    assert sw["D_delay"] == [0.0, 0.25, 0.5, 1.0, 2.0]
    for which, n in (("main", 1664), ("planar_control", 832), ("unbalanced_variant", 1664)):
        jobs, coords = rpp.sweep_jobs(cfg, p, which)
        assert len(jobs) == n and len({tuple(sorted(c.items())) for c in coords}) == n


def test_delay_overlay_on_synthetic_runs(cfg):
    """SYNTHETIC run table: the overlay adds one row per delay and applies the rules."""
    runs = pd.DataFrame({"sweep": "main", "run_id": [0, 1, 2], "cobb_deg": [2.0, 30.0, 30.0], "phi_max": [0.0, 0.0, 0.5],
                         "double_curve": [0.0, 1.0, 1.0], "double_curve_secondary": [0.0, 0.0, 1.0],
                         "balance_ratio": [0.0, 0.7, 0.9], "Dc_min": [np.inf, 0.6, 0.6], "terminated": [False, False, False],
                         "Pi_M": [2.0, 0.4, 2.0]})
    o = rpp.with_delays(runs, cfg)
    assert len(o) == 15 and list(o.D_delay[:5]) == cfg["sweep"]["D_delay"]
    r1 = o[o.run_id == 1].set_index("D_delay")
    assert list(r1.regime) == ["double_curve_no_fusion"] * 3 + ["feedback_instability"] * 2
    assert list(r1.double_curve_no_fusion) == [True] * 3 + [False] * 2 and bool(r1.balanced.iloc[0]) and bool(r1.hypotonic.iloc[0])
    assert set(o[o.run_id == 2].regime) == {"fusion", "feedback_instability"} and not o[o.run_id == 2].double_curve_no_fusion.any()
    assert set(o[o.run_id == 0].regime) == {"homeostatic"}


def test_schema_sweep_regimes(reg, cfg, p):
    need = {"sweep", "run_id", "D_delay", "Pi_F", "kbar", "Pi_G_adult", "G_fb", "Pi_delta", "sag_on", "sag_balanced",
            "regime", "double_curve_no_fusion", "double_curve_no_fusion_20deg", "balanced", "hypotonic", "feedback_unstable",
            "cobb_deg", "phi_max", "curve_pos_deg", "curve_neg_deg", "Dc_min", "k_min", "terminated", "max_residual",
            "axial_rot_max_deg", "regime_m4_rule", "note"}
    assert need <= set(reg.columns)
    assert reg.groupby("sweep").size().to_dict() == {"main": 8320, "planar_control": 4160, "unbalanced_variant": 8320}
    assert reg.run_id.nunique() == 4160 and set(reg.regime) <= set(rpn.REGIMES)
    assert set(reg.D_delay) == set(cfg["sweep"]["D_delay"]) and (reg.groupby("run_id").size() == 5).all()
    assert reg.max_residual.max() <= 1.0001 * p["newton_tol"]
    assert not reg[["cobb_deg", "phi_max", "curve_pos_deg", "curve_neg_deg", "Dc_min"]].isna().any().any()
    defs = cfg["definitions"]
    small = reg[["curve_pos_deg", "curve_neg_deg"]].min(axis=1)
    ind = (~reg.terminated) & (~reg.feedback_unstable) & (small >= defs["cobb_threshold_deg"]) & (reg.phi_max < defs["fusion_threshold"])
    assert (ind == reg.double_curve_no_fusion).all()
    assert (reg.double_curve_no_fusion == (reg.regime == "double_curve_no_fusion")).all()
    fb = reg[reg.regime == "feedback_instability"]
    assert (fb.G_fb > 0).all() and (fb.D_delay > 0).all() and (fb.D_delay >= fb.Dc_min).all()
    assert (reg[(reg.G_fb == 0)].Dc_min == np.inf).all()
    pc = reg[reg.sweep == "planar_control"]
    assert (pc.kappa3_max < 1e-9).all() and (pc[pc.cobb_deg < 120.0].axial_rot_max_deg < 1e-6).all()
    assert reg.note.str.contains("not fitted").all()
    stable = reg[~reg.terminated & (reg.G_fb > 0)]
    assert (stable.k_min + stable.G_t > 0).all()


def test_schema_answer_and_fractions(reg, cfg):
    a = json.loads((OUT / "double_curve_answer.json").read_text())
    assert a["answer"] in ("yes", "no") and a["definition"]["fixed_before_sweep"] is True
    assert a["definition"]["design_logged_utc"] == cfg["meta"]["design_logged_utc"] and "not fitted" in a["statement_type"]
    assert set(a["sweeps"]) == set(m20.SWEEPS)
    for sweep, s in a["sweeps"].items():
        d = reg[reg.sweep == sweep]
        assert s["n_rows"] == len(d) and s["n_runs"] == d.run_id.nunique()
        assert s["rows_with_indicator"] == int(d.double_curve_no_fusion.sum())
        assert abs(s["fraction_of_rows"] - d.double_curve_no_fusion.mean()) < 1e-12
        assert sum(s["regime_counts_rows"].values()) == len(d)
        assert abs(sum(s["regime_fractions_rows"].values()) - 1.0) < 1e-12
        assert s["runs_closed_loop_G_gt_0"] + s["runs_open_loop_G_eq_0"] == s["n_runs"]
    assert (a["answer"] == "yes") == (a["sweeps"]["main"]["rows_with_indicator"] > 0)
    fr = pd.read_csv(OUT / "sweep_regime_fractions.csv")
    cols = [f"frac_{r}" for r in rpn.REGIMES]
    assert np.allclose(fr[cols].sum(axis=1), 1.0) and set(fr.sweep) == set(m20.SWEEPS)
    for r in a["indicator_refinement"]:
        assert r["resolution"] in ("N=60, step 0.25 (sweep)", "N=120, step 0.25", "N=60, step 0.125")


def test_schema_predictions_and_primary_test():
    pr = pd.read_csv(OUT / "predictions.csv")
    assert list(pr.columns) == ["id", "prediction", "model_value", "assumptions", "measurement_that_would_test_it", "kind", "note"]
    assert len(pr) >= 6 and pr.id.is_unique and not pr.isna().any().any()
    assert pr.note.str.contains("not fitted").all()
    assert (pr.assumptions.str.len() > 20).all() and (pr.measurement_that_would_test_it.str.len() > 20).all()
    t = json.loads((OUT / "m20_primary_test.json").read_text())
    keys = {"step", "question", "primary_test", "design_logged_utc", "n_total", "n_by_group", "effect_name", "effect", "ci95",
            "p_value", "outcome", "reason_if_not_assessable", "covariate_adjusted", "caveats"}
    assert set(t) == keys and t["step"] == "M20" and t["p_value"] is None and t["outcome"] == "not assessable"
    assert t["reason_if_not_assessable"] == "modelling step: verification gates only" and t["covariate_adjusted"] is False
    assert any("not fitted" in c for c in t["caveats"])


def test_schema_genotype_and_chrng_tables(cfg, cfg4):
    gm = pd.read_csv(OUT / "genotype_mapping_extended.csv")
    classes = set(cfg4["genotypes"]) | set(cfg["genotype_variants"])
    assert set(gm.genotype_class) == classes and gm.groupby("variant").size().eq(len(classes)).all()
    assert set(gm.variant) == {"extended_default", "planar_control", "no_feedback", "sex_code_1", "fusion_locks", "unbalanced_sagittal"}
    assert set(gm.regime_no_delay) <= set(rpn.REGIMES) and gm.note.str.contains("not fitted").all()
    tr = pd.read_parquet(OUT / "genotype_trajectories.parquet")
    assert set(tr.genotype_class) == classes and {"t_weeks", "age_years", "cobb_deg", "k_min", "D_c"} <= set(tr.columns)
    ch = pd.read_csv(OUT / "chrng_course.csv")
    assert set(ch.variant) == set(rpp.CHRNG_VARIANTS)
    assert set(ch.rescue_grid) == {"untreated", "prespecified", "added_after_first_look", "switch_week"}
    pre = ch[ch.rescue_grid == "prespecified"]
    assert sorted(pre.rescue_start_week.unique()) == [float(v) for v in cfg["chrng"]["rescue_start_weeks"]]
    sm = pd.read_csv(OUT / "chrng_summary.csv").set_index("variant")
    assert list(sm.index) == list(rpp.CHRNG_VARIANTS)
    m4 = pd.read_csv(RESULTS / "m4" / "genotype_mapping.csv").set_index("genotype_class")
    assert abs(sm.loc["m4_as_delivered", "cobb_term_deg"] - m4.loc["CHRNG_loss", "cobb_deg_at_T"]) < 1e-4
    c4 = json.loads((RESULTS / "m4" / "control_summary.json").read_text())["c_CHRNG_window"]
    assert sm.loc["m4_as_delivered", "C3_latest_rescue_start_cobb_term_lt_10"] == c4["latest_start_week_with_cobb_below_10"]
    sw = ch[(ch.rescue_grid == "switch_week")].set_index("variant")           # by construction: no effect from week 33 on
    un = ch[(ch.rescue_grid == "untreated")].set_index("variant")
    assert np.allclose(sw.cobb_term_deg, un.cobb_term_deg, atol=1e-12)


def test_schema_verification_feedback_and_growth_files(stored):
    assert {"m4_benchmarks", "m4_regression", "gravity_statics", "selfweight_buckling", "bvp_crosscheck", "twist_bend",
            "coupled_refinement", "lambert", "static_margin", "k_min", "onset_uniform", "onset_curved"} <= set(stored)
    fm = pd.read_csv(OUT / "feedback_margins.csv")
    for _, r in fm.iterrows():
        assert r.D_c == rf.critical_delay(r.k_min, r.G) or abs(r.D_c - rf.critical_delay(r.k_min, r.G)) < 1e-7
    sim = pd.read_parquet(OUT / "feedback_onset_simulation.parquet")
    assert set(sim.case) == {"uniform", "curved"} and set(sim.D_over_Dc) == {0.9, 1.1}
    gc = pd.read_csv(OUT / "growth_curve.csv")
    assert set(gc.sex_code) == {1, 2} and (gc.velocity_cm_per_year >= 0).all() and gc.source.str.contains("CDC").all()
    d = json.loads((OUT / "derived_parameters.json").read_text())
    assert "not fitted" in d["statement_type"] and d["postnatal_steps"] > 10


def test_no_output_carries_a_p_value():
    for f in sorted(OUT.glob("*.csv")):
        cols = [c.lower() for c in pd.read_csv(f, nrows=1).columns]
        assert not any(c in ("p", "p_value", "pvalue", "q_value") for c in cols), f.name
    assert json.loads((OUT / "m20_primary_test.json").read_text())["p_value"] is None


def test_result_files_agree_with_a_fresh_run(reg, cfg, p):
    """Stored sweep rows, one genotype row and one CHRNG row are reproduced by fresh runs."""
    runs = reg[reg.D_delay == 0.0].set_index("run_id")
    all_jobs = []
    for w in m20.SWEEPS:
        all_jobs += rpp.sweep_jobs(cfg, p, w)[0]
    assert len(all_jobs) == len(runs)
    for rid in (3, 611, 1245, 1560, 2001, 3333):
        fresh = rpp.run_job(all_jobs[rid])
        for k in ("cobb_deg", "phi_max", "curve_pos_deg", "curve_neg_deg", "Dc_min", "axial_rot_max_deg"):
            a, b = fresh[k], runs.loc[rid, k]
            assert a == b or abs(a - b) <= 1e-8 * max(1.0, abs(b)), (rid, k)
        assert fresh["terminated"] == bool(runs.loc[rid, "terminated"])
        assert rpn.classify(fresh, fresh["terminated"], 0.0, cfg["definitions"]) == runs.loc[rid, "regime"]
    gm = pd.read_csv(OUT / "genotype_mapping_extended.csv")
    row = gm[(gm.variant == "extended_default") & (gm.genotype_class == "ZC4H2_loss")].iloc[0]
    fresh = rpp.run_job({"p": p, "mods": {"a_nmj": 0.4}})
    assert abs(fresh["cobb_deg"] - row.cobb_deg) < 1e-6 * max(1.0, row.cobb_deg)
    ch = pd.read_csv(OUT / "chrng_course.csv")
    row = ch[(ch.variant == "prenatal_3d") & (ch.rescue_start_week == 12.0)].iloc[0]
    fresh = rpp.run_job({"p": p, "mods": {"a_gamma": 0.2}, "u_gamma_from": 12.0, "postnatal": False})
    assert abs(fresh["cobb_term_deg"] - row.cobb_term_deg) < 1e-6 * max(1.0, row.cobb_term_deg)


def test_summary_tables_are_regenerated_identically(reg, cfg):
    """The cheap summary stage is a pure function of the stored sweep table."""
    fr = m20.regime_fractions(reg)
    stored_fr = pd.read_csv(OUT / "sweep_regime_fractions.csv")
    assert list(fr.columns) == list(stored_fr.columns) and len(fr) == len(stored_fr)
    num = [c for c in fr.columns if c.startswith(("n_", "frac_"))]
    assert np.allclose(fr[num].values.astype(float), stored_fr[num].values.astype(float), rtol=1e-7, atol=0)
    assert m20.primary_test(cfg) == json.loads((OUT / "m20_primary_test.json").read_text())
