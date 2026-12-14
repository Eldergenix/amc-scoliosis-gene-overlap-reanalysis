"""Gate of step M19 (mathematics of the rod).  Tests assert invariants, analytic limits, agreement with brute
force, schemas and reproducibility.  M19 has no empirical outcome; the three pre-registered verification
criteria of part 1 (asymptotic against numerical thresholds, tolerances fixed in CHANGELOG_m19.md before the
comparison) are mathematical statements and are asserted.  Fixtures labelled SYNTHETIC are made-up inputs for
testing logic only and are never written to results/."""
import hashlib
import json

import numpy as np
import pandas as pd
import pytest
from scipy.stats import norm

from amc_sc import REPO_ROOT, RESULTS, PROCESSED
from amc_sc import m19
from amc_sc import rod_control as rc
from amc_sc import rod_kinetics as rk
from amc_sc import rod_model as rm
from amc_sc import rod_pontryagin as rpo
from amc_sc import rod_reduced as rr
from amc_sc import rod_stochastic as rs
from amc_sc import rod_tipping as rt

OUT = RESULTS / "m19"
DESIGN_BYTES = 13302
DESIGN_SHA256 = "730c7a6d3fd9e88c1c161e4feadc397598c23c5c3344af38defcb422c4388b77"
DISCLAIMER_WORDS = ("not fitted to data", "model prediction")


@pytest.fixture(scope="module")
def cfg():
    return rk.load_config()


@pytest.fixture(scope="module")
def p(cfg):
    return rk.base_params(cfg)


@pytest.fixture(scope="module")
def table():
    return pd.read_csv(OUT / "critical_rate_asymptotic_vs_numeric.csv")


@pytest.fixture(scope="module")
def gate():
    return json.loads((OUT / "tipping_gate_summary.json").read_text())


@pytest.fixture(scope="module")
def control():
    return json.loads((OUT / "pontryagin_vs_numeric.json").read_text())


@pytest.fixture(scope="module")
def pen():
    return pd.read_csv(OUT / "penetrance_curve.csv")


# ------------------------------------------------------------------------------------------------
# Amplitude equation
# ------------------------------------------------------------------------------------------------
@pytest.mark.parametrize("kbar,s0", [(0.0, np.inf), (0.2, np.inf), (1.0, np.inf), (1.0, 0.4), (2.0, 0.4)])
def test_cubic_recovers_m4_postbuckling_coefficient(kbar, s0):
    """Perfect column, a0 = 0: Pi = (1 + kbar) + C a^2 with the coefficient verified numerically in M4."""
    C = (1.0 - 3.0 * kbar) / 8.0 + ((1.0 + kbar) / (4.0 * s0) if np.isfinite(s0) else 0.0)
    for a in (1e-3, 1e-2):
        # load at which amplitude a is an equilibrium of the perfect column: A1 + A3 a^2 = 0
        f = lambda Pi: sum(c * w for c, w in zip(rr.cubic_coefficients(Pi, 1.0, 1.0, kbar, s0), (1.0, a * a)))
        lo, hi = 1.0 + kbar - 0.5, 1.0 + kbar + 0.5
        for _ in range(80):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if f(mid) > 0 else (lo, mid)
        assert (0.5 * (lo + hi) - (1.0 + kbar)) / a ** 2 == pytest.approx(C, rel=1e-3, abs=1e-6)


def test_solve_amplitude_against_numpy_roots():
    """SYNTHETIC coefficients: the solver returns the largest real root with the sign of the right-hand side."""
    rng = np.random.default_rng(42)
    A1 = rng.uniform(-1.5, 2.0, 400)
    A3 = rng.uniform(0.05, 2.0, 400)
    R = rng.uniform(-0.3, 0.3, 400)
    a = rr.solve_amplitude(A1, A3, R)
    for a1, a3, r, x in zip(A1, A3, R, a):
        roots = np.roots([a3, 0.0, a1, -r])
        real = roots[np.abs(roots.imag) < 1e-9].real
        same = real[real * np.sign(r) >= 0]
        assert abs(x) == pytest.approx(np.abs(same).max(), rel=1e-9, abs=1e-12)
        assert abs(a1 * x + a3 * x ** 3 - r) < 1e-10


def test_solve_amplitude_linear_regime_and_branch_memory():
    assert rr.solve_amplitude(2.0, -0.1, 0.01) == pytest.approx(0.005)
    # buckled column (A1 < 0) with a small imperfection of the opposite sign stays on its own branch ...
    stay = float(rr.solve_amplitude(-0.2, 1.0, 0.01, a_prev=-0.4))
    assert stay < 0 and abs(-0.2 * stay + stay ** 3 - 0.01) < 1e-12
    # ... and snaps to the other branch when the imperfection exceeds the fold value
    fold = (2.0 / 3.0) * 0.2 * np.sqrt(0.2 / 3.0)
    assert float(rr.solve_amplitude(-0.2, 1.0, 1.5 * fold, a_prev=-0.4)) > 0


def test_amplitude_equation_matches_full_rod_statics(p):
    """Cubic amplitude equation against the Kirchhoff rod at frozen stiffness: within 2 % from 8 to 50 degrees
    and within 0.2 degree below."""
    N = 60
    s = np.linspace(0, 1, N + 1)
    x, prev, got = None, None, []
    loads = [0.3, 1.5, 1.9, 1.95, 2.0, 2.05, 2.1, 2.2]
    for Pi in loads:
        P = rm.PI2 * Pi
        cm = np.zeros((N + 1, 3))
        cm[:, 0] = p["h_arm"] * (1 - p["h_gradient"] * (s - 0.5)) * P * p["Pi_delta_WT"]
        prob = rm.RodProblem(N=N, E1=np.ones(N + 1), kappa0=np.zeros((N + 1, 3)), c_act=np.zeros((N + 1, 3)), P=P,
                             kf=np.full(N + 1, rm.PI4 * p["kbar"]), rho2=p["rho2"], rho3=p["rho3"], c_musc=cm,
                             inv_s0=1.0 / p["s0_shortening"])
        if x is None:
            x, _ = rm.solve(prob, rm.RodState.straight(N, P))
        else:
            x, _ = rm.track(prev, prob, x, n_init=8)
        prev = prob
        got.append(rm.cobb_angle(x))
    A1, A3 = rr.cubic_coefficients(np.array(loads), 1.0, 1.0, p["kbar"], p["s0_shortening"])
    amp = rr.cobb_deg(rr.solve_amplitude(A1, A3, rr.imperfection(p, np.array(loads), p["Pi_delta_WT"])))
    got = np.array(got)
    big = got > 8.0
    assert big.sum() >= 5
    assert np.max(np.abs(amp[big] - got[big]) / got[big]) < 0.02
    assert np.max(np.abs(amp[~big] - got[~big])) < 0.2          # higher odd modes: about 0.1 degree


def test_growth_rate_matches_m4_formula(p):
    """Linearized lumped model without imperfection: da0/dt = sigma a0 with the Hueter-Volkmann rate of M4
    (CHANGELOG_m4: 0.2083 per week at load 1.85, -0.2083 at 1.7, kbar = 1, E = 1)."""
    for Pi, expect in ((1.6, -0.3125), (1.7, -0.2083), (1.85, 0.2083), (1.9, 0.6250)):
        a0 = 1e-6
        x = tuple(np.array([v]) for v in (1.0, a0, 0.0, 1.0, 0.0))
        dr = {"Pi": np.array([Pi]), "M": np.array([p["M_WT"]]), "f_act": np.array([1.0])}
        a = rr.ode_amplitude(p, x[0], x[1], dr["Pi"], 0.0)
        c = rr.ode_rates(p, x, a, dr)
        rate = float(c["rate"][1] * (c["inf"][1][0] - a0) / a0)
        assert rate == pytest.approx(expect, abs=2e-4)
        assert rate == pytest.approx(0.625 * (Pi - rt.growth_threshold_factor(p)) / (2.0 - Pi), rel=1e-6)


def test_wild_type_stiffness_is_a_steady_state(p):
    x = tuple(np.array([v]) for v in (1.0, 0.0, 0.0, 1.0, 0.0))
    dr = {"Pi": np.array([1.3]), "M": np.array([p["M_WT"]])}
    c = rr.ode_rates(p, x, np.array([0.0]), dr)
    assert c["inf"][0][0] == pytest.approx(1.0, abs=1e-12)


def test_field_model_follows_full_model_at_baseline(p):
    """L1 against L0 for the wild type and for a force just below the edge (trajectories, not thresholds)."""
    for f, tol in ((1.0, 0.15), (1.7, 1.0)):
        r0 = rk.simulate(p, {"beta": f})
        r1 = rr.simulate_field(p, {"beta": f})
        assert np.max(np.abs(r0["ts"]["cobb_deg"] - r1["ts"]["cobb_deg"])) < tol
        assert np.max(np.abs(r0["ts"]["Pi_E_mean"] - r1["ts"]["Pi_E_mean"])) < 5e-3


def test_lumped_kinetic_fields_stay_in_bounds(p):
    r = rr.simulate_ode(p, beta=np.array([0.2, 1.0, 1.7, 2.0, 3.0]), n_paths=5)
    assert np.all((r["E"] >= p["E_min"] - 1e-12) & (r["E"] <= p["E_max"] + 1e-12))
    for k in ("H", "V", "phi"):
        assert np.all((r[k] >= -1e-12) & (r[k] <= 1 + 1e-12))
    assert np.all(np.diff(r["phi"], axis=0) >= -1e-15)          # fusion is irreversible


def test_lumped_model_time_step_refinement(p):
    c = [float(rr.simulate_ode(p, beta=1.0, dt=dt, record=False)["final"]["cobb_deg"][0]) for dt in (0.5, 0.25, 0.125, 0.0625)]
    e = np.abs(np.diff(c))
    assert e.max() < 1e-4 and e[2] < e[1]


# ------------------------------------------------------------------------------------------------
# Slow-adaptation theory
# ------------------------------------------------------------------------------------------------
def test_separatrix_is_the_unstable_root_and_rises_with_force(p):
    Eu = [rt.separatrix(p, f) for f in (1.65, 1.75, 1.85, 1.95)]
    assert np.all(np.diff(Eu) > 0)
    for f, e in zip((1.65, 1.75, 1.85, 1.95), Eu):
        assert abs(float(rt.slow_F(p, e, 1.0, f))) < 1e-8
        assert float(rt.slow_F(p, e - 1e-3, 1.0, f)) < 0 < float(rt.slow_F(p, e + 1e-3, 1.0, f))
        # near the stiffness at which the load equals the growth threshold (the imperfection shifts it by < 2 %)
        assert e < 1.02 * (p["Pi_pass"] + f) / rt.growth_threshold_factor(p)
    assert np.isnan(rt.separatrix(p, 1.0))                                 # wild type: no bent state


def test_slaved_variables_are_fixed_points_of_the_lumped_kinetics(p):
    E, Pi = 1.05, 2.0
    a, H, V = rt.slaved(p, E, Pi)
    fr = p["eta_HV"] / (p["eta_HV"] + p["gamma_0"])
    x = tuple(np.array([v]) for v in (E, fr * float(a), float(H), float(V), 0.0))
    dr = {"Pi": np.array([Pi]), "M": np.array([0.9])}
    aa = rr.ode_amplitude(p, x[0], x[1], dr["Pi"], p["Pi_delta_WT"])
    assert float(aa[0]) == pytest.approx(float(a), rel=1e-9)
    c = rr.ode_rates(p, x, aa, dr)
    for i in (1, 2, 3):
        assert float(c["inf"][i][0]) == pytest.approx(float(x[i][0]), rel=1e-8, abs=1e-12)


def test_ramp_integral_against_brute_force_quadrature(p):
    f = 1.7
    x = np.linspace(0.0, 40.0, 400001)
    brute = np.trapezoid(rt.slow_F(p, 1.0, 1.0 - np.exp(-x), f) - float(rt.slow_F(p, 1.0, 1.0, f)), x)
    assert rt.ramp_integral(p, f) == pytest.approx(brute, rel=2e-3)


def test_slow_equation_reaches_step_onset_threshold_for_fast_ramps(cfg, p):
    """tau_k -> 0 and a long horizon: the threshold of the scalar slow equation tends to the root of
    E_u(Pi_F) = E_0 + tau_k I; with the M4 horizon (32 weeks) it lies slightly lower, because a column that
    starts just above the separatrix has not straightened by term."""
    pc0 = rt.step_onset_threshold(p)
    assert rt.separatrix(p, pc0) == pytest.approx(1.0, abs=1e-6)
    assert rt.small_ratio_threshold(p, 0.0) == pytest.approx(pc0, abs=1e-9)
    long_p = rt.scaled_params(cfg, 1.0, 0.05, T_gest_weeks=208.0)
    edge_long = rt.upper_edge(lambda f: rt.cobb_T_slow(long_p, f, dt=0.1))["Pi_c"]
    assert edge_long == pytest.approx(rt.small_ratio_threshold(p, 0.05), abs=0.01)
    edge_term = rt.upper_edge(lambda f: rt.cobb_T_slow(rt.scaled_params(cfg, 1.0, 0.05), f, dt=0.1))["Pi_c"]
    assert edge_long - 0.03 < edge_term <= edge_long + rt.BISECTION_TOL


def test_lumped_model_converges_to_slow_limit(cfg):
    """Asymptotics: the edge of the lumped model approaches the edge of the scalar slow equation as the fast
    processes are accelerated (epsilon -> 0)."""
    tk = 1.0
    slow = rt.upper_edge(lambda f: rt.cobb_T_slow(rt.scaled_params(cfg, 1.0, tk), f))["Pi_c"]
    err = []
    for s in (1, 2, 4, 8):
        ps = rt.scaled_params(cfg, s, tk)
        err.append(abs(rt.upper_edge(lambda f: rt.cobb_T_ode(ps, f, 0.25 / s))["Pi_c"] - slow))
    assert err[0] > err[1] > err[2] > err[3]
    assert err[3] < 0.3 * err[0]


def test_upper_edge_bisection_on_synthetic_function():
    """SYNTHETIC outcome function with a known edge."""
    r = rt.upper_edge(lambda f: 0.0 if f < 1.2345 else 50.0)
    assert r["Pi_c"] == pytest.approx(1.2345, abs=rt.BISECTION_TOL) and r["contiguous_above"]
    assert np.isnan(rt.upper_edge(lambda f: 0.0)["Pi_c"])


def test_scaling_changes_only_the_three_fast_processes(cfg):
    a, b = rt.scaled_params(cfg, 1.0), rt.scaled_params(cfg, 4.0)
    changed = {k for k in a if isinstance(a[k], (int, float)) and a[k] != b[k]}
    assert changed == {"tau_HV_weeks", "gamma_H", "gamma_V", "D_H", "D_V"}
    assert rt.fast_time(b) == pytest.approx(rt.fast_time(a) / 4.0)
    assert a == rk.base_params(cfg)                         # s = 1 is the M4 model itself


# ------------------------------------------------------------------------------------------------
# Part 1 result table and the pre-registered verification criteria
# ------------------------------------------------------------------------------------------------
def test_tipping_table_schema_and_grid(table):
    A = table[table.quantity == "A_critical_force_at_fixed_rise_time"]
    B = table[table.quantity == "B_critical_rise_time_at_fixed_force"]
    assert len(A) == 24 and len(B) == 12
    assert sorted(A.s.unique()) == [1, 2, 4, 8] and sorted(A.tau_k_weeks.unique()) == [0.5, 1, 2, 4, 8, 16]
    assert sorted(B.s.unique()) == [1, 4, 8] and sorted(B.Pi_F.unique()) == [1.8, 1.9, 2.0, 2.1]
    for c in ("value_L0_full_numeric", "value_L1p_amplitude_ode", "value_L2_asymptotic", "epsilon"):
        assert table[c].notna().all()
    assert set(A[A.seen_before_design][["s", "tau_k_weeks"]].itertuples(index=False, name=None)) == {(1, 1.0), (1, 8.0), (1, 16.0)}
    assert all(w in table.quantity_type.iloc[0] for w in DISCLAIMER_WORDS)


def test_tipping_table_is_internally_consistent(table):
    assert np.allclose(table.rel_err_L2_vs_L0, (table.value_L2_asymptotic - table.value_L0_full_numeric) / table.value_L0_full_numeric)
    assert np.allclose(table.rel_err_L1p_vs_L0, (table.value_L1p_amplitude_ode - table.value_L0_full_numeric) / table.value_L0_full_numeric)
    assert (table.in_regime_of_validity == (table.epsilon <= m19.EPS_MAX)).all()
    assert (table.L2_within_tolerance == (table.rel_err_L2_vs_L0.abs() <= table.tolerance_L2)).all()
    B = table[table.quantity.str.startswith("B")]
    assert np.allclose(B.critical_rate_per_week_L0 * B.value_L0_full_numeric, 1.0)
    assert np.allclose(B.critical_ratio_rho_c_L0 * B.tau_E_weeks, B.value_L0_full_numeric)
    # the asymptotic prediction does not depend on s
    for _, g in table.groupby(["quantity", "tau_k_weeks", "Pi_F"], dropna=False):
        assert g.value_L2_asymptotic.nunique() == 1


def test_tolerances_and_regime_are_those_of_the_design():
    design = (REPO_ROOT / "CHANGELOG_m19.md").read_bytes()[:DESIGN_BYTES].decode()
    assert (m19.TOL_G1, m19.TOL_G2, m19.TOL_G3, m19.EPS_MAX) == (0.05, 0.15, 0.02, 0.07)
    for token in ("<= **0.05**", "<= **0.15**", "<= **0.02**", "epsilon <= 0.07"):
        assert token in design
    assert m19.DESIGN_UTC in design


def test_GATE_asymptotic_and_numerical_thresholds_agree_within_prefixed_tolerance(table, gate):
    """The M19 gate.  Inside the pre-stated regime of validity (epsilon <= 0.07) the asymptotic prediction agrees
    with the full numerical model within the tolerances fixed in the design; the lumped amplitude equations
    agree with the full model within 2 % on the whole grid."""
    reg = table[table.epsilon <= m19.EPS_MAX]
    A, B = reg[reg.quantity.str.startswith("A")], reg[reg.quantity.str.startswith("B")]
    assert len(A) == 12 and sorted(A.s.unique()) == [4, 8]
    assert A.rel_err_L2_vs_L0.abs().max() <= m19.TOL_G1
    assert len(B) == 8 and B.rel_err_L2_vs_L0.abs().max() <= m19.TOL_G2
    allA = table[table.quantity.str.startswith("A")]
    assert allA.rel_err_L1p_vs_L0.abs().max() <= m19.TOL_G3
    assert gate["gate_passed"] and all(gate[k]["passed"] for k in gate if k.startswith("G"))
    assert gate["G1_asymptotic_vs_full_critical_force"]["max_abs_rel_err"] == pytest.approx(A.rel_err_L2_vs_L0.abs().max())


def test_discrepancy_outside_regime_is_reported_not_hidden(table, gate):
    out = table[table.epsilon > m19.EPS_MAX]
    assert sorted(out.s.unique()) == [1, 2]
    rep = gate["outside_regime_reported_not_gated"]
    for s, g in out.groupby("s"):
        assert rep[f"s_{int(s)}"]["critical_force_max_abs_rel_err_L2"] == pytest.approx(g[g.quantity.str.startswith("A")].rel_err_L2_vs_L0.abs().max())


def test_stored_thresholds_equal_fresh_runs(cfg, table):
    """One grid point per model level is recomputed from scratch (full model: the M4 baseline, tau_k = 2 weeks)."""
    A = table[table.quantity.str.startswith("A")].set_index(["s", "tau_k_weeks"])
    r = rt.threshold_job({"cfg": cfg, "level": "L0", "s": 1, "tau_k": 2.0})
    assert r["Pi_c"] == pytest.approx(A.loc[(1, 2.0), "value_L0_full_numeric"], abs=1e-9)
    r = rt.threshold_job({"cfg": cfg, "level": "L1p", "s": 4, "tau_k": 8.0})
    assert r["Pi_c"] == pytest.approx(A.loc[(4, 8.0), "value_L1p_amplitude_ode"], abs=1e-9)
    r = rt.threshold_job({"cfg": cfg, "level": "L2", "s": 0, "tau_k": 4.0})
    assert r["Pi_c"] == pytest.approx(A.loc[(4, 4.0), "value_L2_asymptotic"], abs=1e-9)
    B = table[table.quantity.str.startswith("B")].set_index(["s", "Pi_F"])
    r = rt.rise_time_job({"cfg": cfg, "level": "L1p", "s": 1, "Pi_F": 1.9})
    assert r["tau_c"] == pytest.approx(B.loc[(1, 1.9), "value_L1p_amplitude_ode"], abs=1e-9)


def test_baseline_edge_matches_m4_corridor(table):
    """Consistency with M4: at s = 1, tau_k = 1 week the Cobb-only edge equals the M4 upper edge within the
    two bisection tolerances (M4 uses the homeostatic rule; the fusion check table shows the rules agree)."""
    m4 = pd.read_csv(RESULTS / "m4" / "stability_corridor.csv").query("varied == 'wild_type'")["Pi_max"].iloc[0]
    v = table[(table.s == 1) & (table.tau_k_weeks == 1.0)].value_L0_full_numeric.iloc[0]
    assert abs(v - m4) <= 0.004
    fz = pd.read_csv(OUT / "tipping_fusion_rule_check.csv")
    assert len(fz) == 24 and set(fz.columns) >= {"fusion_max", "m4_homeostatic_rule_differs"}


# ------------------------------------------------------------------------------------------------
# Pontryagin
# ------------------------------------------------------------------------------------------------
def test_schedule_dose_integral_and_gradient(p):
    v = np.array([0.15, 0.2, 0.07, 0.05, 0.01])
    s5 = rpo.Schedule(rpo.weekly_nodes(p, 5))
    assert s5.dose_integral(v, p["T_gest_weeks"]) == pytest.approx(rc.dose_integral(p, v), rel=1e-12)
    g = s5.dose_gradient(v, p["T_gest_weeks"])
    for j in range(5):
        e = np.zeros(5)
        e[j] = 1e-6
        fd = (s5.dose_integral(v + e, p["T_gest_weeks"]) - s5.dose_integral(v - e, p["T_gest_weeks"])) / 2e-6
        assert g[j] == pytest.approx(fd, rel=1e-6)
    for t in (8.0, 13.3, 40.0):
        assert s5.weights(t) @ v == pytest.approx(s5.u(v, t), abs=1e-14)


def test_rk4_scheme_has_fourth_order(p):
    s = rpo.Schedule(rpo.weekly_nodes(p, 5))
    v = np.full(5, 0.3)
    E = [rpo.forward(p, 2.0, s, v, dt, store=False)["X"][-1, 0] for dt in (0.8, 0.4, 0.2, 0.1)]
    order = np.log2(abs(E[0] - E[1]) / abs(E[1] - E[2]))
    assert order > 3.0
    # and it integrates the same equations as the exponential Heun scheme of the lumped model
    heun = float(rr.simulate_ode(p, beta=2.0, u=lambda t: 0.3, dt=0.0625, record=False)["final"]["E"][0])
    assert E[-1] == pytest.approx(heun, abs=2e-4)


def test_adjoint_gradient_equals_finite_differences(p):
    """Exact discrete adjoint against central differences, with the terminal cost active (tipped column)."""
    s9 = rpo.Schedule(rpo.weekly_nodes(p, 9))
    v = np.full(9, 0.05)
    J, g, lam, Hu, fw = rpo.adjoint_gradient(p, 2.0, s9, v, 0.2)
    assert J > 100.0                                            # curve term active
    fd = rpo.fd_gradient(p, 2.0, s9, v, 0.2)
    big = np.abs(fd) > 1e-3 * np.abs(fd).max()
    assert np.max(np.abs(g - fd)[big] / np.abs(fd)[big]) < 1e-3
    assert lam.shape == (len(fw["t"]), 5) and lam[-1, 4] == pytest.approx(p["w2"])     # dPhi/dphi = w2
    c, gc, *_ = rpo.adjoint_gradient(p, 2.0, s9, v, 0.2, functional="cobb")
    assert c == pytest.approx(float(rr.cobb_deg(fw["a"][-1])))


def test_stored_adjoint_checks(control):
    ch = control["adjoint_vs_finite_difference"]
    assert ch["design_u_0.3"]["max_relative_error"] <= 1e-3                 # the check named in the design
    assert ch["added_u_0.05_active_terminal_cost"]["max_relative_error"] <= 1e-3
    assert ch["added_u_0.05_active_terminal_cost"]["terminal_cost_active"]


def test_schedule_metrics_on_synthetic_schedules(p):
    """SYNTHETIC schedules with known shape."""
    t = np.linspace(8.0, 40.0, 641)
    ub = 0.8
    bang = np.where(t < 16.0, ub, 0.0)
    m = rpo.schedule_metrics(p, t, bang, ub)
    assert m["bang_bang"] and m["front_loaded"] and m["share_before_week_24"] == pytest.approx(1.0)
    assert m["dose_integral"] == pytest.approx(ub ** 2 * 8.0 / p["T_gest_weeks"], rel=0.01)
    late = np.where(t > 30.0, 0.2, 0.0)
    m = rpo.schedule_metrics(p, t, late, ub)
    assert not m["front_loaded"] and not m["bang_bang"] and m["centroid_week"] > 30.0
    const = np.full_like(t, 0.3)
    m = rpo.schedule_metrics(p, t, const, ub)
    assert m["share_before_week_24"] == pytest.approx(0.5, abs=0.01) and m["centroid_week"] == pytest.approx(24.0, abs=0.05)


def test_prestated_slow_law_sits_on_the_separatrix(p):
    """Why the pre-stated slow-limit law never tapers: on the separatrix the stiffness drift vanishes."""
    table = rpo.separatrix_force_table(p, np.round(np.arange(1.5, 2.1001, 0.02), 2))
    E = 1.15
    f = rpo.safe_force(E, table)
    assert rt.separatrix(p, f) == pytest.approx(E, abs=2e-3)
    assert abs(float(rt.slow_F(p, E, 1.0, f))) < 2e-3
    assert rpo.safe_force(0.5, table) == table[0][np.isfinite(table[1])][0]


def test_stored_control_results_recompute(cfg, p, control):
    beta, ub = control["problem"]["beta"], control["problem"]["dose_upper_bound"]
    assert ub == pytest.approx(min(p["u_max"], 1.0 - control["problem"]["Pi_min"] / (p["Pi_F_WT"] * beta)))
    best = [r for r in control["S_pmp_runs"] if r["start"] == control["S_pmp_best"]["start"] and r["method"] == control["S_pmp_best"]["method"]][0]
    assert best["J"] == min(r["J"] for r in control["S_pmp_runs"])
    s33 = rpo.Schedule(rpo.weekly_nodes(p, 33))
    x = np.array(best["x"])
    assert np.all((x >= 0) & (x <= ub))
    assert rpo.cost(p, beta, s33, x, 0.1)[0] == pytest.approx(best["J"], rel=1e-9)
    # full-model evaluation of the M4 schedule reproduces M4's own record
    m4 = control["schedules"]["M4_numeric_5_knots_L0"]["full_model_L0"]
    assert m4["J"] == pytest.approx(control["m4_reported"]["J"], rel=1e-9)
    assert m4["cobb_deg"] == pytest.approx(control["m4_reported"]["cobb_deg"], rel=1e-9)
    r = rpo.run_in_full_model(p, cfg, beta, rpo.weekly_nodes(p, 5), control["m4_reported"]["knot_values"])
    assert r["J"] == pytest.approx(m4["J"], rel=1e-12)


def test_pontryagin_conditions_hold_at_the_stored_schedule(p, control):
    """Recompute the stationarity residual of the constrained form and the pointwise minimizer of H."""
    beta, ub = control["problem"]["beta"], control["problem"]["dose_upper_bound"]
    best = [r for r in control["S_pmp_runs"] if r["start"] == control["S_pmp_best"]["start"] and r["method"] == control["S_pmp_best"]["method"]][0]
    s33 = rpo.Schedule(rpo.weekly_nodes(p, 33))
    x = np.array(best["x"])
    c, gc, lamc, _, fw = rpo.adjoint_gradient(p, beta, s33, x, 0.1, functional="cobb")
    _, gf, lamf, _, _ = rpo.adjoint_gradient(p, beta, s33, x, 0.1, functional="fusion")
    gd = p["w3"] * s33.dose_gradient(x, p["T_gest_weeks"])
    free = (x > 1e-6) & (x < ub - 1e-6)
    nu = -np.dot((gd + gf)[free], gc[free]) / np.dot(gc[free], gc[free])
    pc = control["pontryagin_conditions_at_S_pmp"]
    assert nu == pytest.approx(pc["terminal_multiplier_nu_per_degree"], rel=1e-6) and nu > 0
    res = gd + gf + nu * gc
    assert np.linalg.norm(res[free]) / np.linalg.norm(gd[free]) == pytest.approx(pc["kkt_residual_relative_free_nodes"], rel=1e-5)
    u_pmp = rpo.hamiltonian_minimizer(p, beta, fw, nu * lamc + lamf, ub)
    inner = (fw["t"] >= 9.0) & (fw["t"] <= 39.0)
    assert np.mean(np.abs(fw["u"] - u_pmp)[inner]) == pytest.approx(pc["mean_abs_u_minus_argmin_H_weeks_9_to_39"], rel=1e-5)
    assert set(control["structure"]) == {"bang_bang", "singular_arcs", "front_loaded", "differences"}


def test_terminal_spike_of_the_literal_cost(p, control):
    """Literal cost on the scalar slow problem: the optimum is a pulse at T whose cost falls with the step."""
    sp = control["literal_cost_slow_problem_terminal_spike"]
    assert [r["dt_weeks"] for r in sp] == [0.25, 0.125, 0.0625]
    t, u, E, J = rpo.slow_dp_schedule(p, control["problem"]["beta"], control["problem"]["dose_upper_bound"], dt=0.25, n_E=281, n_u=83, terminal="dosed")
    assert J == pytest.approx(sp[0]["J_slow"], rel=1e-9)
    assert J <= (p["w3"] / p["T_gest_weeks"]) * control["problem"]["dose_upper_bound"] ** 2 * 0.25 + 1e-12   # never worse than a full pulse


# ------------------------------------------------------------------------------------------------
# Stochastic rod
# ------------------------------------------------------------------------------------------------
def test_ou_paths_are_stationary_with_the_right_correlation():
    xi = rs.ou_paths(rs.rng_for(9, 9, 9), 400, 20000, 0.25, 2.0)
    assert xi.var(axis=1).mean() == pytest.approx(1.0, abs=0.01)
    assert abs(xi.mean()) < 0.01
    lag = 8                                                          # two weeks = one correlation time
    r = np.mean(xi[:-lag] * xi[lag:])
    assert r == pytest.approx(np.exp(-1.0), abs=0.01)
    fz = rs.ou_paths(rs.rng_for(9, 9, 8), 16, 50, 0.25, np.inf)
    assert np.all(fz == fz[0])
    assert np.array_equal(rs.ou_paths(rs.rng_for(1, 2, 3), 8, 5, 0.25, 1.0), rs.ou_paths(rs.rng_for(1, 2, 3), 8, 5, 0.25, 1.0))
    assert not np.array_equal(rs.ou_paths(rs.rng_for(1, 2, 3), 8, 5, 0.25, 1.0), rs.ou_paths(rs.rng_for(1, 2, 4), 8, 5, 0.25, 1.0))


def test_wilson_interval_against_statsmodels():
    from statsmodels.stats.proportion import proportion_confint
    for k, n in ((0, 4000), (3, 4000), (1856, 4000), (4000, 4000), (7, 50)):
        lo, hi = proportion_confint(k, n, method="wilson")
        a, b = rs.wilson(k, n)
        assert a == pytest.approx(max(0.0, lo), abs=1e-9) and b == pytest.approx(min(1.0, hi), abs=1e-9)


def test_frozen_limit_formula_against_brute_force():
    """SYNTHETIC corridor edges."""
    lo, hi, sigma = 0.4, 1.7, 0.2
    z = np.random.default_rng(42).standard_normal(2_000_000)
    for f in (0.3, 0.45, 1.0, 1.6, 2.0):
        eff = f * np.maximum(0.0, 1.0 + sigma * z)
        brute = np.mean((eff < lo) | (eff > hi))
        assert float(rs.frozen_limit_force([f], sigma, lo, hi)[0]) == pytest.approx(brute, abs=2e-3)


def test_variance_reduction_against_double_integral():
    for x in (0.5, 2.0, 8.0):
        t = np.linspace(0.0, x, 1201)
        cov = np.exp(-np.abs(t[:, None] - t[None, :]))
        brute = np.trapezoid(np.trapezoid(cov, t, axis=1), t) / x ** 2
        assert float(rs.variance_reduction(x)) == pytest.approx(brute, rel=1e-4)
    assert float(rs.variance_reduction(0.0)) == 1.0


def test_gaussian_approximation_against_simulation_in_its_range(p):
    """Inside its stated range the linear-response formula agrees with the simulated lumped model."""
    for f in (0.7, 1.0):
        v, ok = rs.gaussian_asymmetry_approximation(p, f, 0.1, 1.0)
        r = rs.penetrance_point(p, f, "B_asymmetry_additive", 0.1, 1.0, 8000, 0.25, (7, 7, 7, int(10 * f), 0))
        se = np.sqrt(v * (1 - v) / 8000)
        assert ok and abs(r["penetrance"] - v) < 4 * se + 0.01
    v, ok = rs.gaussian_asymmetry_approximation(p, 2.3, 0.1, 1.0)                                          # above the Euler load
    assert np.isnan(v) and not ok


def test_zero_noise_reproduces_the_deterministic_model(p):
    for noise in rs.NOISE_ID:
        cT, cmax, c24, _ = rs.simulate_paths(p, 1.0, noise, 0.0, 1.0, 3, 0.25, (5, 5, 5))
        det = rs.deterministic_cobb(p, [1.0])[0]
        assert np.allclose(cT, det, rtol=0, atol=1e-12) and np.all(cmax >= cT - 1e-12)


def test_penetrance_table_schema_and_invariants(pen):
    assert set(pen.noise_type) == set(rs.NOISE_ID)
    prim = pen[np.isclose(pen.tau_c_weeks, 1.0)]
    assert len(prim) == 2 * 4 * 47 and len(pen) == 2 * 4 * 47 + 3 * 47
    assert (pen.n_paths == 4000).all()
    assert np.allclose(pen.penetrance, pen.n_curve_at_T / pen.n_paths)
    assert ((pen.wilson95_lo <= pen.penetrance + 1e-12) & (pen.penetrance <= pen.wilson95_hi + 1e-12)).all()
    assert (pen.penetrance_ever >= pen.penetrance - 1e-12).all()                 # a curve at T was a curve at some time
    assert (pen.n_curve_at_T_straight_at_week_24 <= pen[["n_curve_at_T", "n_straight_at_week_24"]].min(axis=1)).all()
    assert sorted(prim[prim.noise_type == "A_force_multiplicative"].sigma.unique()) == [0.05, 0.1, 0.2, 0.3]
    assert sorted(prim[prim.noise_type == "B_asymmetry_additive"].sigma.unique()) == [0.01, 0.02, 0.05, 0.1]
    assert all(w in pen.quantity_type.iloc[0] for w in DISCLAIMER_WORDS)
    assert not any("p_value" in c or c == "p" for c in pen.columns)


def test_stored_penetrance_points_equal_fresh_runs(p, pen):
    for noise, si, sigma, fi in (("A_force_multiplicative", 1, 0.1, 30), ("B_asymmetry_additive", 2, 0.05, 6)):
        f = m19.FORCES[fi]
        r = rs.penetrance_point(p, f, noise, sigma, 1.0, 4000, 0.25, (rs.NOISE_ID[noise], si, 0, fi, 0))
        row = pen[(pen.noise_type == noise) & np.isclose(pen.sigma, sigma) & np.isclose(pen.Pi_F, f) & np.isclose(pen.tau_c_weeks, 1.0)].iloc[0]
        assert (r["n_curve_at_T"], r["n_curve_ever"]) == (row.n_curve_at_T, row.n_curve_ever)


def test_frozen_noise_simulation_agrees_with_exact_formula(p, pen):
    """Simulator check named in the design: frozen force noise against the closed form from the corridor edges."""
    S = json.loads((OUT / "stochastic_summary.json").read_text())
    lo, hi = S["deterministic_corridor_of_lumped_model"]["Pi_lo"], S["deterministic_corridor_of_lumped_model"]["Pi_hi"]
    assert rs.corridor_edges(p)[:2] == (lo, hi)
    fz = pen[(pen.noise_type == "A_force_multiplicative") & ~np.isfinite(pen.tau_c_weeks)]
    assert len(fz) == 47
    exact = rs.frozen_limit_force(fz.Pi_F.to_numpy(), 0.1, lo, hi)
    assert np.allclose(exact, fz.approx_frozen_limit)
    slack = np.abs(rs.frozen_limit_force(fz.Pi_F.to_numpy(), 0.1, lo + 1e-3, hi - 1e-3) - rs.frozen_limit_force(fz.Pi_F.to_numpy(), 0.1, lo - 1e-3, hi + 1e-3))
    se = np.sqrt(exact * (1 - exact) / 4000)
    assert np.all(np.abs(fz.penetrance.to_numpy() - exact) <= 3 * se + slack + 0.5 / 4000)
    assert S["frozen_limit_check"]["passed"]


def test_convergence_and_spot_check_tables(p):
    C = pd.read_csv(OUT / "stochastic_convergence.csv")
    assert len(C) == 2 * 5 * (4 + 3)
    assert set(C.check) == {"paths", "time_step"} and set(C.dt_weeks) == {0.25, 0.125, 0.0625}
    assert (C.criterion_met == ((C.difference.abs() <= 0.03) | (C.difference.abs() <= 3 * np.sqrt(
        C.reference_penetrance * (1 - C.reference_penetrance) / 4000 + C.penetrance * (1 - C.penetrance) / C.n_paths)))).all()
    S = json.loads((OUT / "stochastic_summary.json").read_text())
    assert S["convergence"]["n_meeting_criterion"] == int(C.criterion_met.sum())      # reported as found, not asserted to be all
    sp = pd.read_csv(OUT / "stochastic_full_rod_spot_check.csv")
    assert list(sp.Pi_F) == [1.5, 1.6, 1.7, 1.8] and (sp.n_paths == 200).all()
    assert ((sp.pathwise_agreement >= 0) & (sp.pathwise_agreement <= 1)).all()
    r = rs.full_rod_spot_check(p, 1.6, 0.1, 1.0, 12, 0.25, (0, 1, 0, m19.FORCES.index(1.6), 0), 4000)
    assert 0.0 <= r["penetrance_full_rod_L0"] <= 1.0 and r["n_full_runs_stopped_early"] == 0


def test_kramers_mean_first_passage_time_on_synthetic_double_well(monkeypatch):
    """SYNTHETIC drift with constant noise: the quadrature reproduces Kramers' formula for a high barrier."""
    pp = {"E_min": 0.0, "E_max": 3.0}
    Dc = 0.01
    drift = lambda E: -(E - 1.0) * (E - 2.0) * (E - 2.8) * 1.0          # stable 1.0 (bent), unstable 2.0, stable 2.8
    monkeypatch.setattr(rs, "averaged_slow_drift", lambda p, E, Pi_F, sigma: (drift(np.asarray(E)), np.full(np.shape(E), Dc)))
    k = rs.kramers_slow_rate(pp, 1.0, 1.0, 1.0, n=20001)
    assert k["E_h"] == pytest.approx(2.8, abs=1e-3) and k["E_u"] == pytest.approx(2.0, abs=1e-3)
    U = lambda E: np.polyval(np.polyint(np.poly([1.0, 2.0, 2.8])), E)     # potential, U' = -drift
    dU = U(2.0) - U(2.8)
    assert k["barrier"] == pytest.approx(dU / Dc, rel=1e-3)
    upp_h = np.polyval(np.polyder(np.poly([1.0, 2.0, 2.8])), 2.8)
    upp_u = abs(np.polyval(np.polyder(np.poly([1.0, 2.0, 2.8])), 2.0))
    kramers = np.sqrt(upp_h * upp_u) / (2 * np.pi) * np.exp(-dU / Dc)
    assert k["rate"] == pytest.approx(kramers, rel=0.2)
    # no separatrix -> not defined
    monkeypatch.setattr(rs, "averaged_slow_drift", lambda p, E, Pi_F, sigma: (2.5 - np.asarray(E), np.full(np.shape(E), Dc)))
    assert np.isnan(rs.kramers_slow_rate(pp, 1.0, 1.0, 1.0)["rate"])


def test_kramers_table_reports_where_the_estimate_does_not_exist():
    K = pd.read_csv(OUT / "kramers_escape.csv")
    assert len(K) == 12 and (K.n_paths == 4000).all()
    assert (K.kramers_defined == K.kramers_rate_per_week.notna()).all()
    S = json.loads((OUT / "stochastic_summary.json").read_text())
    assert S["kramers"]["n_defined"] == int(K.kramers_defined.sum())


# ------------------------------------------------------------------------------------------------
# Outputs, design, reproducibility
# ------------------------------------------------------------------------------------------------
def test_design_section_is_the_preregistered_artifact_byte_for_byte():
    log = (REPO_ROOT / "CHANGELOG_m19.md").read_bytes()
    assert hashlib.sha256(log[:DESIGN_BYTES]).hexdigest() == DESIGN_SHA256
    assert b"design_logged_utc: **2026-11-30T14:09:15Z**" in log[:DESIGN_BYTES]
    assert len(log) > DESIGN_BYTES and b"## 2." in log[DESIGN_BYTES:]


def test_primary_test_record():
    r = json.loads((OUT / "m19_primary_test.json").read_text())
    assert set(r) == {"step", "question", "primary_test", "design_logged_utc", "n_total", "n_by_group", "effect_name", "effect",
                      "ci95", "p_value", "outcome", "reason_if_not_assessable", "covariate_adjusted", "caveats"}
    assert r["outcome"] == "not assessable" and r["reason_if_not_assessable"] == "modelling step: verification gates only"
    assert r["p_value"] is None and r["effect"] is None and r["ci95"] == [None, None]
    assert r["design_logged_utc"] == m19.DESIGN_UTC and any("not fitted to data" in c for c in r["caveats"])


def test_predictions_table():
    T = pd.read_csv(OUT / "predictions.csv")
    assert list(T.columns) == ["prediction_id", "part", "prediction", "value_from_results", "source_file", "model_level",
                               "assumptions", "measurement_that_would_test_it", "status", "quantity_type"]
    assert T.prediction_id.is_unique and len(T) >= 8 and T.notna().all().all()
    assert set(T.part) == {"rate-induced tipping", "optimal control", "stochastic rod"}
    assert (T.status == "model prediction, not tested against any measurement").all()
    assert T.quantity_type.str.contains("not fitted to data").all()
    from amc_sc.m19_text import predictions_table
    assert predictions_table(OUT).to_csv(index=False) == (OUT / "predictions.csv").read_text()   # every value comes from the result files


def test_every_output_says_parameters_are_assumptions_and_reports_no_p_value():
    files = sorted(f for f in OUT.iterdir() if f.is_file())
    assert {f.name for f in files} >= {"critical_rate_asymptotic_vs_numeric.csv", "pontryagin_vs_numeric.json", "penetrance_curve.csv",
                                       "predictions.csv", "m19_primary_test.json", "tipping_gate_summary.json", "stochastic_summary.json"}
    for f in files:
        text = f.read_text()
        assert "not fitted to data" in text, f.name
        if f.suffix == ".csv":
            assert not any(c.lower() in ("p", "p_value", "pvalue", "q_value") for c in pd.read_csv(f, nrows=1).columns), f.name


def test_results_are_those_of_two_identical_runs():
    """The runner was executed twice from scratch; the hashes of both runs were recorded and must be equal to
    each other and to the files in results/m19/."""
    rec = json.loads((PROCESSED / "m19_run_hashes.json").read_text())
    assert rec["run_1"] == rec["run_2"] and len(rec["run_1"]) >= 15
    now = {f.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in sorted(OUT.iterdir()) if f.is_file()}
    assert now == rec["run_2"]


def test_small_stages_are_deterministic(cfg, p):
    a = rs.penetrance_point(p, 1.7, "A_force_multiplicative", 0.2, 1.0, 500, 0.25, (3, 1, 4, 1, 5))
    b = rs.penetrance_point(p, 1.7, "A_force_multiplicative", 0.2, 1.0, 500, 0.25, (3, 1, 4, 1, 5))
    assert np.array_equal(a.pop("_hits"), b.pop("_hits")) and a == b
    t1 = rpo.slow_dp_schedule(p, 2.0, 0.8, dt=0.5, n_E=141, n_u=41)
    t2 = rpo.slow_dp_schedule(p, 2.0, 0.8, dt=0.5, n_E=141, n_u=41)
    assert all(np.array_equal(x, y) for x, y in zip(t1[:3], t2[:3])) and t1[3] == t2[3]


def test_no_gene_table_and_no_download_is_used():
    """M19 is a pure modelling step: its modules read no gene-level table, no specificity score and no raw cache."""
    for name in ("rod_reduced", "rod_tipping", "rod_pontryagin", "rod_stochastic", "m19", "m19_text"):
        src = (REPO_ROOT / "src" / "amc_sc" / f"{name}.py").read_text()
        for token in ("harmonized_gene_sets", "m8_", "specificity", "EXTERNAL", "fetch", "requests", "read_parquet"):
            assert token not in src, (name, token)
