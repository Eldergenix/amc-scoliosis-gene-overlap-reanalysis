"""M4 gate: mathematical invariants, numerical convergence and output schemas of the rod model.

No test asserts an empirical or calibration outcome (those are recorded as met / unmet in
results/m4/m4_targets.json); the tests check analytical limits, convergence under refinement,
conservation / positivity / boundedness, symmetry, determinism and file schemas.
"""
import json

import numpy as np
import pandas as pd
import pytest

from amc_sc import RESULTS
from amc_sc import rod_control as rc
from amc_sc import rod_kinetics as rk
from amc_sc import rod_model as rm
from amc_sc import rod_phase as rp
from amc_sc import rod_verify as rv

OUT = RESULTS / "m4"
RHO2, RHO3 = 2.0, 0.75


@pytest.fixture(scope="module")
def cfg():
    return rk.load_config()


@pytest.fixture(scope="module")
def p(cfg):
    return rk.base_params(cfg)


@pytest.fixture(scope="module")
def coarse_runs(cfg, p):
    """Coupled runs on a coarse grid (N = 30, dt = 0.5 week) with full fields, for invariant checks."""
    out = {}
    for g in ("WT", "MYH3_gain", "CHRNA1_loss", "CHRNG_loss", "TNNI2_gain", "PIEZO2_loss"):
        out[g] = rk.simulate(p, rk.genotype_mods(cfg, g), N=30, dt=0.5, fields=True)
    return out


# ------------------------------------------------------------------------------------------------
# 1. Planar reduction: analytical thresholds
# ------------------------------------------------------------------------------------------------
@pytest.mark.parametrize("kbar", [0.0, 1.0, 2.0, 3.5, 4.5, 9.0, 16.0, 25.0])
@pytest.mark.parametrize("Pi_E", [0.5, 1.0, 1.5])
def test_buckling_loads_within_one_percent(kbar, Pi_E):
    for n in (1, 2, 3):
        num, _ = rv.mode_load(60, Pi_E, kbar, n)
        ana = Pi_E * (n ** 2 + kbar / n ** 2)
        assert abs(num - ana) / ana < 0.01


def test_euler_limit():
    lb = rm.linear_buckling(60, 1.0, 0.0, 3)
    assert np.allclose(lb["critical_loads"], [1.0, 4.0, 9.0], rtol=3e-3)
    assert list(lb["half_waves"]) == [1, 2, 3]
    lb2 = rm.linear_buckling(60, 0.37, 0.0, 1)
    assert abs(lb2["critical_loads"][0] / 0.37 - 1.0) < 1e-3          # scales with Pi_E


def test_eigen_solver_matches_exact_discrete_spectrum():
    for kb in (0.0, 2.0, 9.0):
        for n in (1, 2, 3):
            assert abs(rv.mode_load(60, 1.0, kb, n)[0] - rm.discrete_critical_load(n, 60, 1.0, kb)) < 1e-8


def test_mode_switch_at_kbar_four():
    for N in (30, 60, 120):
        assert abs(rm.mode_switch_kbar(N) - 4.0) <= 0.1
    assert rm.linear_buckling(60, 1.0, 3.5, 1)["half_waves"][0] == 1
    assert rm.linear_buckling(60, 1.0, 4.5, 1)["half_waves"][0] == 2
    assert rm.analytic_min_factor(3.9)[1] == 1 and rm.analytic_min_factor(4.1)[1] == 2


def test_mode_shapes_are_sines():
    lb = rm.linear_buckling(60, 1.0, 1.0, 3)
    s = lb["s"]
    for k, n in enumerate(lb["half_waves"]):
        ref = np.sin(n * np.pi * s)
        m = lb["modes"][k] * np.sign(lb["modes"][k] @ ref)
        assert np.abs(m - ref).max() < 1e-6


def test_critical_load_mesh_convergence():
    c = rv.critical_load_convergence(Ns=(15, 30, 60, 120))
    for n in (2, 3):
        err = c[f"mode_{n}"]["relative_error"]
        assert all(a > b for a, b in zip(err[:-1], err[1:]))
        assert all(1.8 < o < 2.2 for o in c[f"mode_{n}"]["order"])
    assert c["mode_1"]["relative_error"][-1] < 1e-6


def test_nonuniform_stiffness_lowers_threshold_consistently():
    # softer middle third: threshold between the uniform soft and uniform stiff values
    E = np.ones(61)
    E[20:41] = 0.5
    lam = rm.linear_buckling(60, E, 0.0, 1)["critical_loads"][0]
    assert 0.5 < lam < 1.0


# ------------------------------------------------------------------------------------------------
# 2. 3D rod: Jacobian, exact solutions, invariants
# ------------------------------------------------------------------------------------------------
def test_analytic_jacobian_matches_finite_differences():
    rng = np.random.default_rng(42)                      # SYNTHETIC random state, test fixture only
    N = 8
    prob = rm.RodProblem.uniform(N, Pi_F=0.7, Pi_E=1.3, kbar=1.5, couple=0.2, rho2=RHO2, rho3=RHO3, chi=0.3,
                                 musc_couple=0.3, inv_s0=2.5)
    prob.kappa0[:] = rng.normal(size=(N + 1, 3)) * 0.3
    prob.c_act[:] = rng.normal(size=(N + 1, 3)) * 0.2
    prob.c_musc[:] = rng.normal(size=(N + 1, 3)) * 0.3
    prob.c_top = np.array([0.1, -0.2, 0.3])
    prob.E1 = 1.0 + 0.3 * rng.random(N + 1)
    st = rm.retract(rm.RodState.straight(N, prob.P), rng.normal(size=9 * N + 4) * 0.1)
    J = rm.dense_jacobian(st, prob)
    n = J.shape[0]
    Jfd = np.zeros((n, n))
    eps = 1e-6
    for j in range(n):
        e = np.zeros(n)
        e[j] = eps
        Jfd[:, j] = (rm.residual(rm.retract(st, e), prob) - rm.residual(rm.retract(st, -e), prob)) / (2 * eps)
    assert np.abs(J - Jfd).max() < 1e-6
    b = rng.normal(size=n)
    x = rm.linear_solve(rm.jacobian(st, prob), rm.border_vector(st, prob), b)
    assert np.abs(J @ x - b).max() < 1e-9
    assert rm.jacobian_det_sign(st, prob) == np.sign(np.linalg.det(J))


def test_zero_load_zero_asymmetry_is_exactly_straight():
    for N in (30, 60):
        prob = rm.RodProblem.uniform(N, Pi_F=0.0, kbar=1.0, rho2=RHO2, rho3=RHO3)
        st, info = rm.solve(prob, rm.RodState.straight(N))
        assert info["iterations"] == 0 and info["residual"] < 1e-15          # round-off of the node spacing only
        assert np.array_equal(st.r[:, 0], np.zeros(N + 1)) and np.array_equal(st.r[:, 1], np.zeros(N + 1))
        assert rm.cobb_angle(st) == 0.0
    # with load but no asymmetry the straight state is an exact equilibrium as well
    prob = rm.RodProblem.uniform(60, Pi_F=0.8, kbar=1.0, rho2=RHO2, rho3=RHO3, inv_s0=2.5)
    assert np.abs(rm.residual(rm.RodState.straight(60, prob.P), prob)).max() < 1e-13


def test_newton_residual_orthonormality_inextensibility():
    path = rm.load_path(lambda lam: rm.RodProblem.uniform(60, Pi_F=lam, kbar=1.0, musc_couple=0.01, rho2=RHO2, rho3=RHO3, inv_s0=2.5),
                        [0.0, 1.0, 1.8, 2.3, 3.0])
    for lam, st, info in path:
        prob = rm.RodProblem.uniform(60, Pi_F=lam, kbar=1.0, musc_couple=0.01, rho2=RHO2, rho3=RHO3, inv_s0=2.5)
        assert info["converged"] and np.abs(rm.residual(st, prob)).max() <= 1e-10
        assert rm.director_orthonormality_error(st) < 1e-13
        assert rm.inextensibility_error(st) < 1e-9
        assert np.allclose(np.linalg.norm(st.q, axis=1), 1.0, atol=1e-14)
    assert rm.cobb_angle(path[-1][1]) > rm.cobb_angle(path[1][1])


def test_mirror_symmetry():
    m = rv.mirror_symmetry()
    assert m["max_abs_x"] > 0.05                         # genuinely deflected
    assert m["max_abs_x_sum"] < 1e-9 and m["max_abs_z_difference"] < 1e-9
    assert abs(m["cobb_deg"][0] - m["cobb_deg"][1]) < 1e-8


def test_planar_loads_keep_the_rod_planar_and_untwisted():
    st = rm.load_path(lambda lam: rm.RodProblem.uniform(60, Pi_F=lam, musc_couple=0.01, rho2=RHO2, rho3=RHO3, inv_s0=2.5),
                      [0.0, 0.8, 1.3])[-1][1]
    assert np.abs(st.r[:, 1]).max() < 1e-12
    f = rm.mechanics_fields(st, rm.RodProblem.uniform(60, Pi_F=1.3, musc_couple=0.01, rho2=RHO2, rho3=RHO3, inv_s0=2.5))
    assert np.abs(f["kappa"][:, 1:]).max() < 1e-10


def test_helix_and_twist_exact_solutions():
    h = rv.helix_check()
    assert h["max_elastic_strain"] < 1e-10 and h["max_internal_force"] < 1e-10
    assert abs(h["end_to_end_numeric"] - h["end_to_end_discrete_helix"]) < 1e-10
    assert abs(h["end_to_end_numeric"] - h["end_to_end_continuum_helix"]) < 1e-4
    assert h["director_orthonormality_error"] < 1e-13 and h["inextensibility_error"] < 1e-12
    t = rv.twist_check()
    assert t["kappa3_numeric_max_error"] < 1e-10 and t["bending_max"] < 1e-10
    assert abs(t["reaction_torque"] - t["torque"]) < 1e-10


def test_small_lateral_load_matches_beam_theory_second_order():
    c = rv.lateral_load_check()
    assert c["relative_error"][-1] < 1e-4
    assert all(1.9 < o < 2.1 for o in c["order"])


def test_pure_follower_load_never_buckles():
    f = rv.follower_load_check()
    assert f["never_loses_stability"]
    assert max(f["straight_state_residual"]) < 1e-12
    assert abs(f["cobb_deg_with_couple_at_Pi_F_0_and_5"][0] - f["cobb_deg_with_couple_at_Pi_F_0_and_5"][1]) < 1e-6


def test_bifurcation_threshold_converges_to_analytic_value():
    c = rv.bifurcation_threshold_convergence(Ns=(15, 30, 60, 120), kbars=(0.0, 9.0))
    for key, ana in (("kbar_0.0", 1.0), ("kbar_9.0", 6.25)):
        err = c[key]["relative_error"]
        assert c[key]["analytic"] == ana
        assert all(a > b for a, b in zip(err[:-1], err[1:])) and err[-1] < 1e-4
        assert all(1.8 < o < 2.2 for o in c[key]["order"])
        assert max(c[key]["difference_to_planar_eigenvalue"]) < 1e-7     # 3D rod and planar reduction agree
    # the force-length factor does not move the threshold
    prob = rm.RodProblem.uniform(60, Pi_F=1.0, rho2=RHO2, rho3=RHO3, inv_s0=2.5)
    lam_c = rm.discrete_critical_load(1, 60)
    s_lo = rm.jacobian_det_sign(rm.RodState.straight(60, 0.999 * lam_c * rm.PI2), prob.with_(P=0.999 * lam_c * rm.PI2))
    s_hi = rm.jacobian_det_sign(rm.RodState.straight(60, 1.001 * lam_c * rm.PI2), prob.with_(P=1.001 * lam_c * rm.PI2))
    assert s_lo != s_hi


def test_post_buckling_matches_exact_elastica_and_converges():
    c = rv.elastica_convergence(Ns=(30, 60, 120), load_ratios=(1.2, 1.5))
    for lr in (1.2, 1.5):
        d = c[f"load_ratio_{lr}"]
        assert d["end_slope_rel_error"][1] < 5e-3 and d["midspan_deflection_rel_error"][1] < 2e-3      # N = 60
        for key in ("end_slope", "midspan_deflection"):
            err = d[f"{key}_rel_error"]
            assert all(a > b for a, b in zip(err[:-1], err[1:]))
            assert all(1.7 < o < 2.3 for o in d[f"{key}_order"])
        assert d["shape_max_difference_to_finest"][0] > d["shape_max_difference_to_finest"][1]
    assert abs(rm.elastica_load_ratio(rm.elastica_end_slope(1.37)) - 1.37) < 1e-10


def test_asymmetry_turns_pitchfork_into_imperfect_bifurcation():
    r = rv.imperfect_bifurcation(couples=(0.008, 0.016, 0.032))
    assert r["perfect_rod_straight_residual_above_threshold"] < 1e-12       # straight branch persists ...
    assert r["perfect_rod_det_sign_below_and_above"][0] != r["perfect_rod_det_sign_below_and_above"][1]   # ... unstable
    cob = np.array(r["imperfect_path_cobb_deg"])
    assert np.all(np.diff(cob) > 0) and r["imperfect_path_det_sign_constant"]  # smooth, stable connected branch
    assert all(f > r["critical_load_discrete"] for f in r["fold_loads"])       # disconnected branch ends in a fold
    assert all(abs(e - 2.0 / 3.0) < 0.03 for e in r["scaling_exponents"])      # cusp scaling


def test_post_buckling_coefficient_sign_and_value():
    # dead load on a Winkler foundation: supercritical only for kbar < 1/3; force-length attenuation restores it
    for kbar, inv_s0 in ((0.2, 0.0), (1.0, 0.0), (1.0, 2.5)):
        r = rv.postbuckling_coefficient(60, kbar, inv_s0)
        assert np.sign(r["C_numeric"]) == np.sign(r["C_analytic"])
        assert abs(r["C_numeric"] - r["C_analytic"]) < 0.02 * max(abs(r["C_analytic"]), 0.05)
    assert rv.postbuckling_coefficient_analytic(1.0 / 3.0) == pytest.approx(0.0, abs=1e-12)
    assert rv.postbuckling_coefficient_analytic(0.0) == pytest.approx(0.125)        # elastica: P/P_E = 1 + a^2/8


def test_tracking_does_not_land_on_unstable_branch_after_a_load_jump():
    # regression for a defect found during development: a jump across two critical loads (coronal at 2.0,
    # sagittal at 3.0 for kbar = 1) kept the rod on the unstable straight branch because the determinant
    # sign only sees parity.  With sub-steps bounded in load ratio the rod must end up buckled.
    mk = lambda f: rm.RodProblem.uniform(60, Pi_F=f, kbar=1.0, musc_couple=0.005, rho2=RHO2, rho3=RHO3, inv_s0=2.5)
    pa, pb = mk(1.0), mk(3.4)
    st, _ = rm.solve(pa, rm.RodState.straight(60, pa.P))
    ref = rm.jacobian_det_sign(st, pa)
    out, info = rm.track(pa, pb, st, ref_sign=ref, n_init=int(np.ceil((3.4 - 1.0) / 2.0 / 0.02)))
    assert info["converged"] and info["det_sign"] == ref
    assert rm.cobb_angle(out) > 20.0 and (1.0 - out.r[-1, 2]) > 0.01


def test_cobb_angle_of_known_shapes():
    # circular arc of total angle Theta: Cobb = Theta exactly (tangent angle linear in s)
    for theta in (0.2, 1.0, 2.5):
        N = 60
        ang = theta * (np.arange(N) + 0.5) / N - theta / 2
        assert abs(rm.cobb_from_angles(ang) - np.degrees(theta)) < 1e-10
        s = np.linspace(0, 1, N + 1)
        r = np.column_stack([-(np.cos(theta * s - theta / 2) - np.cos(theta / 2)) / theta, np.zeros(N + 1),
                             (np.sin(theta * s - theta / 2) + np.sin(theta / 2)) / theta])
        assert abs(rm.cobb_from_centerline(r) - np.degrees(theta)) < 1e-9
    # sinusoidal C curve x = a sin(pi z): Cobb = 2 atan(a pi); S curve x = a sin(2 pi z): 2 atan(2 pi a)
    z = np.linspace(0, 1, 2001)
    for a, n in ((0.05, 1), (0.03, 2)):
        r = np.column_stack([a * np.sin(n * np.pi * z), 0 * z, z])
        assert abs(rm.cobb_from_centerline(r) - 2 * np.degrees(np.arctan(a * n * np.pi))) < 1e-3
    assert rm.cobb_from_centerline(np.column_stack([0 * z, 0 * z, z])) == 0.0
    assert rm.count_half_waves(np.sin(np.pi * z)) == 1 and rm.count_half_waves(np.sin(2 * np.pi * z)) == 2


# ------------------------------------------------------------------------------------------------
# 3. Kinetics: conservation, positivity, boundedness, refinement, determinism
# ------------------------------------------------------------------------------------------------
def test_diffusion_operator_conserves_mass_and_keeps_positivity():
    N = 60
    L, mu, Phi = rk.neumann_laplacian(N)
    assert np.allclose(L, L.T) and np.abs(L.sum(axis=0)).max() < 1e-9 and mu.max() <= 1e-9
    rng = np.random.default_rng(42)                      # SYNTHETIC field, test fixture only
    u = np.zeros(N + 1)
    u[N // 2] = 1.0
    u += 0.01 * rng.random(N + 1)
    for dt in (0.25, 5.0, 500.0):
        v = rk.reaction_diffusion_step(u, np.zeros(N + 1), 0.01, 0.0, dt, N)
        assert abs(v.sum() - u.sum()) < 1e-10 and v.min() >= 0.0          # conservation without reaction
    assert np.allclose(rk.reaction_diffusion_step(u, np.zeros(N + 1), 0.01, 0.0, 1e6, N), u.mean(), atol=1e-8)
    w = rk.reaction_diffusion_step(u, np.full(N + 1, 0.3), 0.01, 0.6, 1e4, N)
    assert np.allclose(w, 0.5, atol=1e-10)                                # steady state = source / decay
    d = rk.reaction_diffusion_step(u, np.zeros(N + 1), 0.0, 0.7, 2.0, N)
    assert np.allclose(d, u * np.exp(-1.4), atol=1e-12)                   # exact decay


def test_kinetic_fields_bounded_positive_monotone(coarse_runs, p):
    for g, r in coarse_runs.items():
        ts, f = r["ts"], r["fields"]
        assert np.all(np.isfinite(ts["cobb_deg"])), g
        assert f["H"].min() >= 0.0 and f["V"].min() >= 0.0, g
        assert f["V"].max() <= 1.0 + 1e-12 and f["H"].max() <= 1.0 + 0.3 + 1e-12, g       # k_H = gamma_H, basal <= 0.3
        E = r["kin_state"].E
        assert E.min() >= p["E_min"] - 1e-12 and E.max() <= p["E_max"] + 1e-12, g
        assert f["phi"].min() >= 0.0 and f["phi"].max() <= 1.0, g
        assert np.all(np.diff(ts["phi_max"]) >= -1e-15) and np.all(np.diff(ts["phi_mean"]) >= -1e-15), g
        assert np.all(ts["Pi_E_min"] >= p["E_min"] - 1e-12) and np.all(ts["H_max"] >= 0) and np.all(ts["V_min"] >= 0), g
        assert r["status"]["max_residual"] <= p["newton_tol"], g
        assert rm.director_orthonormality_error(r["rod_state"]) < 1e-13, g
        assert rm.inextensibility_error(r["rod_state"]) < 1e-9, g
        assert np.abs(f["y"]).max() < 1e-10, g                                             # planar loads -> planar rod


def test_advance_keeps_bounds_for_extreme_coefficients(p):
    N = 20
    rng = np.random.default_rng(42)                      # SYNTHETIC coefficients, test fixture only
    y = rk.KinState(E=rng.uniform(p["E_min"], p["E_max"], N + 1), k0=rng.normal(size=(N + 1, 3)),
                    H=rng.random(N + 1), V=rng.random(N + 1), phi=rng.random(N + 1))
    c = {"aE": rng.random(N + 1) * 50, "bE": rng.random(N + 1) * 50, "kappa": rng.normal(size=(N + 1, 3)) * 5,
         "S_H": rng.random(N + 1), "S_V": rng.random(N + 1) * 0.5, "gphi": rng.random(N + 1), "diff_scale": 100.0}
    for dt in (0.01, 1.0, 100.0):
        z = rk.advance(p, y, c, dt, N)
        assert z.E.min() >= p["E_min"] - 1e-12 and z.E.max() <= p["E_max"] + 1e-12
        assert z.H.min() >= 0 and z.V.min() >= 0
        assert np.all(z.phi >= y.phi - 1e-15) and z.phi.max() <= 1.0
    z0 = rk.advance(p, y, c, 0.0, N)
    assert np.allclose(z0.E, y.E) and np.allclose(z0.k0, y.k0) and np.allclose(z0.H, y.H) and np.allclose(z0.phi, y.phi)


def test_wild_type_steady_state_is_unit_stiffness(p):
    assert abs(rp.steady_stiffness(p, p["Pi_F_WT"]) - 1.0) < 1e-12        # normalization of k_ecm
    assert abs(rp.steady_stiffness(p, 0.0) - p["E_min"]) < 1e-12
    assert rp.steady_stiffness(p, 1e6) <= p["E_max"]
    assert abs(float(rk.hill(1.0, 3.0)) - 0.5) < 1e-15 and abs(float(rk.sigmoid(0.0)) - 0.5) < 1e-15


def test_time_step_refinement(cfg, p):
    for g in ("WT", "CHRNA1_loss", "MYH3_gain"):
        mods = rk.genotype_mods(cfg, g)
        cob = [rk.simulate(p, mods, N=30, dt=dt)["final"]["cobb_deg"] for dt in (1.0, 0.5, 0.25, 0.125)]
        d = np.abs(np.diff(cob))
        assert d[-1] < d[0], g                               # successive differences shrink
        assert d[-1] < 2e-3 * max(1.0, abs(cob[-1])), g      # baseline step is converged to 0.2 % of the readout


def test_hueter_volkmann_growth_rate_matches_analytic_threshold():
    below, above = rv.hv_growth_rate(1.7), rv.hv_growth_rate(1.85)
    assert below["threshold_analytic"] == pytest.approx(1.8)
    assert below["rate_numeric_per_week"] < 0 < above["rate_numeric_per_week"]
    for r in (below, above):
        assert abs(r["rate_numeric_per_week"] - r["rate_analytic_per_week"]) < 0.03 * abs(r["rate_analytic_per_week"])


def test_determinism(cfg, p):
    mods = rk.genotype_mods(cfg, "MYH3_gain")
    a = rk.simulate(p, mods, N=30, dt=0.5, fields=True)
    b = rk.simulate(p, mods, N=30, dt=0.5, fields=True)
    for k in a["ts"]:
        assert np.array_equal(a["ts"][k], b["ts"][k], equal_nan=True)
    for k in a["fields"]:
        assert np.array_equal(a["fields"][k], b["fields"][k])
    j = {"p": rp.raw_params(cfg), "mods": mods, "rules": cfg["regime_rules"]}
    assert rp.run_job(j) == rp.run_job(j)
    assert rp.pmap(abs, [-1, 2, -3], n_jobs=1) == [1, 2, 3]


def test_model_identities_of_the_force_law(cfg, p):
    # (1) a dose u = 1 - 1/beta restores the wild-type force and therefore the wild-type run exactly
    beta = 2.0
    wt = rk.simulate(p, {}, N=30, dt=0.5)
    dosed = rk.simulate(p, {"beta": beta}, rk.Control(u_bleb=lambda t: 1.0 - 1.0 / beta), N=30, dt=0.5)
    assert np.allclose(wt["ts"]["cobb_deg"], dosed["ts"]["cobb_deg"], atol=1e-9)
    # (2) a gamma-specific intervention started at or after the subunit switch changes nothing (by construction)
    mods = rk.genotype_mods(cfg, "CHRNG_loss")
    base = rk.simulate(p, mods, N=30, dt=0.5)
    for t_on in (p["t_switch_weeks"], p["t_switch_weeks"] + 3.0):
        late = rk.simulate(p, mods, rk.Control(u_gamma=rk.window_schedule(t_on, 99.0, 1.0)), N=30, dt=0.5)
        assert np.array_equal(base["ts"]["cobb_deg"], late["ts"]["cobb_deg"])
    early = rk.simulate(p, mods, rk.Control(u_gamma=rk.window_schedule(p["t_start_weeks"], 99.0, 1.0)), N=30, dt=0.5)
    assert np.allclose(early["ts"]["cobb_deg"], wt["ts"]["cobb_deg"], atol=1e-9)      # full rescue from the start = wild type
    # (3) sweep coordinates: Pi_M is tied to Pi_F
    d = rk.drive(p, {**rk.GENOTYPE_DEFAULTS, "beta": 0.5}, rk.Control(), p["T_gest_weeks"])
    assert d["Pi_M"] == pytest.approx(p["Pi_M_WT"] * d["Pi_F_act"] / p["Pi_F_WT"])


def test_regime_rules_and_control_helpers(cfg, p):
    f = {"cobb_deg": 3.0, "phi_max": 0.0, "Pi_M": 2.0, "half_waves": 1}
    assert rk.classify(f, cfg["regime_rules"]) == "homeostatic"
    assert rk.classify({**f, "cobb_deg": 30.0, "Pi_M": 0.4, "phi_max": 0.9}) == "hypotonic_collapse"
    assert rk.classify({**f, "cobb_deg": 30.0, "phi_max": 0.2}) == "hypercontractile_fusion"
    assert rk.classify({**f, "cobb_deg": 30.0, "half_waves": 2}) == "double_curve"
    assert rk.classify({**f, "cobb_deg": 30.0}) == "single_curve"
    assert rk.classify({**f, "cobb_deg": 3.0, "phi_max": 0.2}) == "hypercontractile_fusion"
    assert rk.classify(f, cfg["regime_rules"], terminated=True) == "out_of_range"      # stopped runs are not classified
    assert rk.curve_pattern({"cobb_deg": 3.0, "half_waves": 1}) == "none" and rk.curve_pattern({"cobb_deg": 30.0, "half_waves": 2}) == "S"
    base = rp.raw_params(cfg)
    assert rp.scaled(base, "E_max", 1.0 / 1.5) > 1.0 and rp.scaled(base, "kbar", 1.5) == pytest.approx(1.5 * base["kbar"])
    sched = rk.knot_schedule(p, [0.0, 0.4, 0.4, 0.0, 0.0])
    assert sched(p["t_start_weeks"]) == 0.0 and sched(16.0) == pytest.approx(0.4) and sched(12.0) == pytest.approx(0.2)
    assert sched(p["T_gest_weeks"] + 1) == 0.0
    # dose integral exact for piecewise-linear schedules
    T, t0 = p["T_gest_weeks"], p["t_start_weeks"]
    assert rc.dose_integral(p, [0.5] * 5) == pytest.approx(0.25 * (T - t0) / T)
    assert rc.dose_integral(p, [0.0, 1.0]) == pytest.approx((T - t0) / T / 3.0)
    terms = rc.cost_terms(p, {"cobb_deg": 12.0, "phi_integral": 0.01}, [0.0] * 5)
    assert terms == {"curve": pytest.approx(4.0 * p["w1"]), "fusion": pytest.approx(0.01 * p["w2"]), "dose": 0.0}
    assert rc.cost_terms(p, {"cobb_deg": 9.0, "phi_integral": 0.0}, [0.0] * 5)["curve"] == 0.0


def test_optimizer_wrapper_runs_and_is_deterministic(cfg):
    praw = dict(rp.raw_params(cfg), opt_maxfun_lbfgs=12, opt_maxfev_nm=12, n_knots=2, n_starts=2)
    kw = {"N": 20, "dt": 1.0}
    a = rc.optimize_schedule(cfg, praw, {"beta": 2.0}, "u_bleb", 0.8, n_jobs=1, sim_kw=kw)
    b = rc.optimize_schedule(cfg, praw, {"beta": 2.0}, "u_bleb", 0.8, n_jobs=1, sim_kw=kw)
    assert len(a) == 2 and a == b
    for s in a:
        assert all(0.0 <= v <= 0.8 for v in s["x"]) and np.isfinite(s["J"])
        assert s["J"] <= s["J_after_lbfgs"] + 1e-12
        assert s["J"] == pytest.approx(sum(s["terms"].values()))


def test_corridor_bisection_on_coarse_model(cfg):
    praw = dict(rp.raw_params(cfg), N_s=20, dt_weeks=1.0)
    r = rp.corridor_job({"p": praw, "rules": cfg["regime_rules"], "scan": [0.0, 0.5, 1.0, 2.0, 4.0], "tol": 0.05})
    assert set(r) >= {"exists", "Pi_min", "Pi_max", "contiguous"}
    if r["exists"]:
        assert r["Pi_min"] < r["Pi_max"]
    a = rp.analytic_corridor(rk.derive(praw), growth=True)
    e = rp.analytic_corridor(rk.derive(praw), growth=False)
    assert e[0] <= a[0] < a[1] <= e[1]                       # growth-instability corridor lies inside the Euler corridor


# ------------------------------------------------------------------------------------------------
# 4. Configuration and output schemas
# ------------------------------------------------------------------------------------------------
def test_config_flags_every_parameter(cfg):
    allowed = {"blueprint", "cited_measurement", "normalization", "modelling_assumption", "calibration", "numerical"}
    for name, spec in cfg["parameters"].items():
        assert set(spec) >= {"value", "source", "rationale"}, name
        assert spec["source"] in allowed, name
        assert len(spec["rationale"]) > 10, name
        if spec["source"] == "cited_measurement":
            assert len(spec.get("citation", "")) > 20, name
    for g, spec in cfg["genotypes"].items():
        assert set(spec["mods"]) <= set(rk.GENOTYPE_DEFAULTS), g
        assert spec["rationale"] and spec["source"], g
    assert [o["regime"] for o in cfg["regime_rules"]["order"]] == rk.REGIMES
    assert (OUT / "m4_rod_params.yaml").read_text() == rk.CONFIG_PATH.read_text()      # results carry the config used


def test_schema_linear_buckling_and_convergence():
    t = pd.read_csv(OUT / "linear_buckling_validation.csv")
    assert list(t.columns) == ["method", "N_s", "Pi_E", "kbar", "mode_n", "Pi_F_crit_numeric", "Pi_F_crit_analytic",
                               "relative_error", "is_first_mode_numeric", "is_first_mode_analytic"]
    assert t["relative_error"].notna().all() and len(t) > 100
    assert np.allclose(t["relative_error"], (t["Pi_F_crit_numeric"] - t["Pi_F_crit_analytic"]) / t["Pi_F_crit_analytic"], atol=1e-8)
    c = json.loads((OUT / "convergence.json").read_text())
    assert set(c) >= {"critical_load_convergence", "bifurcation_threshold_convergence", "elastica_post_buckling",
                      "imperfect_bifurcation", "post_buckling_coefficient", "mirror_symmetry", "follower_load", "helix_3d", "pure_twist",
                      "lateral_load_beam", "hueter_volkmann_growth_rate", "coupled_model_refinement", "statement_type"}
    for g in ("WT", "MYH3_gain", "CHRNA1_loss"):
        assert set(c["coupled_model_refinement"][g]) == {"time", "mesh", "invariants_at_baseline"}


def test_schema_phase_diagram(cfg):
    df = pd.read_parquet(OUT / "mechanobiological_phase_diagram.parquet")
    sw = cfg["sweep"]
    assert len(df) == len(sw["Pi_F"]) * len(sw["Pi_E"]) * len(sw["Pi_delta"]) * len(sw["kbar"])
    need = {"Pi_F", "Pi_E", "Pi_delta", "kbar", "Pi_M", "cobb_deg", "phi_max", "Pi_E_final_mean", "Pi_crit_final",
            "load_ratio_final", "half_waves", "regime", "terminated", "branch_flags", "Pi_crit_euler_analytic",
            "Pi_crit_growth_analytic", "first_mode_analytic", "quantity_type"}
    assert need <= set(df.columns)
    assert not df.duplicated(["Pi_F", "Pi_E", "Pi_delta", "kbar"]).any()
    assert set(df["regime"]) <= set(rk.REGIMES)
    for col, vals in (("Pi_F", sw["Pi_F"]), ("Pi_E", sw["Pi_E"]), ("Pi_delta", sw["Pi_delta"]), ("kbar", sw["kbar"])):
        assert sorted(df[col].unique()) == sorted(float(v) for v in vals)
    num = df[["cobb_deg", "phi_max", "Pi_E_final_mean", "Pi_crit_final"]]
    assert np.isfinite(num.to_numpy()).all()
    assert df["phi_max"].between(0, 1).all() and (df["cobb_deg"] >= 0).all()
    assert (df["max_residual"] <= 1e-10).all()
    # the stored regime is the rule applied to the stored readouts
    recs = df[["cobb_deg", "phi_max", "Pi_M_at_T", "half_waves", "terminated"]].rename(columns={"Pi_M_at_T": "Pi_M"}).to_dict("records")
    again = [rk.classify(r, cfg["regime_rules"], r["terminated"]) for r in recs]
    assert again == list(df["regime"])
    assert ((df["regime"] == "out_of_range") == df["terminated"]).all()
    assert set(df["curve_pattern"]) <= {"none", "C", "S", "multi"}
    assert (df.loc[df["terminated"], "termination_reason"].str.len() > 0).all()
    assert df["quantity_type"].str.contains("not a measurement").all()
    cor = pd.read_csv(OUT / "stability_corridor.csv")
    assert {"varied", "Pi_E", "Pi_delta", "kbar", "exists", "Pi_min", "Pi_max", "analytic_growth_Pi_max"} <= set(cor.columns)
    ok = cor[cor["exists"]]
    assert (ok["Pi_min"] < ok["Pi_max"]).all()


def test_schema_genotype_mapping(cfg):
    g = pd.read_csv(OUT / "genotype_mapping.csv")
    assert list(g["genotype_class"]) == list(cfg["genotypes"])
    need = {"gene", "parameter_changes", "biological_rationale", "rationale_source", "mapping_status", "Pi_F", "Pi_E_at_T",
            "Pi_delta", "kbar_at_T", "Pi_M_at_T", "cobb_deg_at_T", "fusion_max_at_T", "regime"}
    assert need <= set(g.columns)
    assert g["mapping_status"].str.contains("assumption").all()
    assert g["biological_rationale"].str.len().min() > 10 and g["rationale_source"].notna().all()
    for row in g.itertuples():
        assert json.loads(row.parameter_changes) == cfg["genotypes"][row.genotype_class]["mods"]
    assert set(g["regime"]) <= set(rk.REGIMES)
    tr = pd.read_parquet(OUT / "genotype_trajectories.parquet")
    assert set(tr["genotype_class"]) == set(cfg["genotypes"]) and {"t_weeks", "cobb_deg", "Pi_E_mean"} <= set(tr.columns)


def test_schema_control_outputs(p):
    tr = pd.read_parquet(OUT / "optimal_control_trajectories.parquet")
    assert {"benchmark", "scenario", "t_weeks", "cobb_deg", "phi_max", "u_bleb", "u_sirna", "u_gamma", "Pi_F_act"} <= set(tr.columns)
    assert set(tr["benchmark"]) == {"a_MYH3_myosin_inhibitor", "b_TNNI2_hif3a_axis", "c_CHRNG_window"}
    assert tr["u_bleb"].between(0, p["u_max"]).all() and tr["u_sirna"].between(0, p["u_max"]).all()
    n_t = int(round((p["T_gest_weeks"] - p["t_start_weeks"]) / p["dt_weeks"])) + 1
    assert (tr.groupby(["benchmark", "scenario"]).size() == n_t).all()
    s = json.loads((OUT / "control_summary.json").read_text())
    a = s["a_MYH3_myosin_inhibitor"]
    assert len(a["starts"]) == int(p["n_starts"])
    assert all(0.0 <= v <= a["dose_upper_bound"] + 1e-12 for st in a["starts"] for v in st["x"])   # constraint respected
    assert a["optimized"]["min_Pi_F_over_Pi_min"] >= 1.0 - 1e-9
    assert a["optimized"]["J"] == pytest.approx(min(st["J"] for st in a["starts"]))
    assert a["optimized"]["J"] <= a["uncontrolled"]["cobb_deg"] ** 2 * p["w1"] + 1e3          # finite, sensible scale
    c = s["c_CHRNG_window"]
    assert c["all_runs_started_at_or_after_switch_identical_to_untreated"] is True               # by construction
    assert c["max_abs_cobb_difference_when_started_at_or_after_switch"] == 0.0
    assert "by_construction" in c and "calibration_rule" in s["b_TNNI2_hif3a_axis"]


def test_schema_sensitivity_and_targets(cfg):
    s = json.loads((OUT / "sensitivity.json").read_text())
    assert set(s) >= {"structural_variants", "one_at_a_time", "global", "calibration_region"}
    assert len(s["one_at_a_time"]["rows"]) == 2 * len(cfg["sensitivity"]["parameters"])
    assert s["global"]["n_samples"] == cfg["sensitivity"]["global_samples"]
    for k in ("fraction_corridor_exists", "fraction_all_targets", "fraction_target_wt"):
        assert 0.0 <= s["global"][k] <= 1.0
    t = json.loads((OUT / "m4_targets.json").read_text())
    names = {"buckling_load_within_1pct_modes_1_to_3_N60", "mode_switch_at_kbar_4_pm_0.1_N60", "wt_cobb_lt_5deg",
             "wt_fusion_lt_0.05", "myh3_uncontrolled_cobb_ge_20deg", "chrna1_uncontrolled_cobb_ge_20deg",
             "myh3_chrna1_distinct_mechanisms", "myh3_optimized_cobb_lt_10deg", "myh3_optimized_fusion_lt_0.10"}
    assert names <= set(t)
    for k in names:
        assert set(t[k]) >= {"observed", "met", "kind"} and isinstance(t[k]["met"], bool)
        assert t[k]["kind"] in ("verified mathematics", "calibration")
    # each recorded verdict is the stated comparison applied to the recorded value (not an assertion that it is met)
    tg = cfg["targets"]
    assert t["wt_cobb_lt_5deg"]["met"] == (t["wt_cobb_lt_5deg"]["observed"] < tg["wt_cobb_lt_deg"])
    assert t["wt_fusion_lt_0.05"]["met"] == (t["wt_fusion_lt_0.05"]["observed"] < tg["wt_fusion_lt"])
    assert t["myh3_uncontrolled_cobb_ge_20deg"]["met"] == (t["myh3_uncontrolled_cobb_ge_20deg"]["observed"] >= tg["uncontrolled_cobb_ge_deg"])
    assert t["chrna1_uncontrolled_cobb_ge_20deg"]["met"] == (t["chrna1_uncontrolled_cobb_ge_20deg"]["observed"] >= tg["uncontrolled_cobb_ge_deg"])
    assert t["myh3_optimized_cobb_lt_10deg"]["met"] == (t["myh3_optimized_cobb_lt_10deg"]["observed"] < tg["controlled_myh3_cobb_lt_deg"])
    assert t["myh3_optimized_fusion_lt_0.10"]["met"] == (t["myh3_optimized_fusion_lt_0.10"]["observed"] < tg["controlled_myh3_fusion_lt"])


def test_result_files_agree_with_a_fresh_run(cfg, p):
    """Stored tables are reproduced by re-running individual points (run-to-run determinism of the pipeline)."""
    g = pd.read_csv(OUT / "genotype_mapping.csv").set_index("genotype_class")
    for name in ("WT", "CHRNA1_loss"):
        f = rk.simulate(p, rk.genotype_mods(cfg, name))["final"]
        assert f["cobb_deg"] == pytest.approx(g.loc[name, "cobb_deg_at_T"], rel=1e-5)
    df = pd.read_parquet(OUT / "mechanobiological_phase_diagram.parquet")
    for idx in (0, len(df) // 3, len(df) - 7):
        row = df.iloc[idx]
        job = {"p": dict(rp.raw_params(cfg), kbar=float(row["kbar"]), Pi_delta_WT=float(row["Pi_delta"])),
               "mods": {"beta": float(row["Pi_F"]) / p["Pi_F_WT"], "E_scale": float(row["Pi_E"])}, "rules": cfg["regime_rules"]}
        r = rp.run_job(job)
        assert r["cobb_deg"] == row["cobb_deg"] and r["regime"] == row["regime"]
