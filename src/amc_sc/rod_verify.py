"""Track M4: verified mathematics - analytical limits and convergence of the rod solver and of the time stepping.

Every number produced here is a comparison of the code with an exact result or with itself under
refinement.  No biological parameter is involved except in the refinement studies of the coupled model.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from . import rod_kinetics as rk
from . import rod_model as rm

RHO2, RHO3 = 2.0, 0.75


def observed_orders(hs, errs):
    """Convergence orders between consecutive resolutions (h decreasing)."""
    hs, errs = np.asarray(hs, float), np.asarray(errs, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        return [float(v) for v in np.log(errs[:-1] / errs[1:]) / np.log(hs[:-1] / hs[1:])]


# --------------------------------------------------------------------------------------------
# Linear buckling table
# --------------------------------------------------------------------------------------------
def mode_load(N, Pi_E, kbar, n, n_modes=10):
    """Numerical critical load of the mode with n half waves (planar finite-difference eigenproblem)."""
    lb = rm.linear_buckling(N, Pi_E, kbar, n_modes)
    idx = np.flatnonzero(lb["half_waves"] == n)
    return float(lb["critical_loads"][idx[0]]), int(idx[0])


def linear_buckling_table(Ns=(30, 60, 120), kbars=(0.0, 1.0, 2.0, 3.5, 4.5, 9.0, 16.0, 25.0), modes=(1, 2, 3),
                          Pi_Es=(0.5, 1.0, 1.5), rod_Ns=(30, 60, 120), rod_kbars=(0.0, 1.0, 2.0, 9.0, 16.0)):
    rows = []
    for N in Ns:
        for Pi_E in (Pi_Es if N == 60 else (1.0,)):
            for kb in kbars:
                first_analytic = rm.analytic_min_factor(kb)[1]
                for n in modes:
                    num, rank = mode_load(N, Pi_E, kb, n)
                    ana = float(rm.analytic_critical_load(n, Pi_E, kb))
                    rows.append({"method": "planar_finite_difference_eigenproblem", "N_s": N, "Pi_E": Pi_E, "kbar": kb,
                                 "mode_n": n, "Pi_F_crit_numeric": num, "Pi_F_crit_analytic": ana,
                                 "relative_error": (num - ana) / ana, "is_first_mode_numeric": rank == 0,
                                 "is_first_mode_analytic": n == first_analytic})
    for N in rod_Ns:
        for kb in rod_kbars:
            num = rm.straight_bifurcation_load(N, 1.0, kb, RHO2, RHO3)
            fac, n = rm.analytic_min_factor(kb)
            rows.append({"method": "3D_rod_loss_of_stability_of_straight_state", "N_s": N, "Pi_E": 1.0, "kbar": kb,
                         "mode_n": n, "Pi_F_crit_numeric": num, "Pi_F_crit_analytic": fac,
                         "relative_error": (num - fac) / fac, "is_first_mode_numeric": True, "is_first_mode_analytic": True})
    for N in Ns:
        ks = rm.mode_switch_kbar(N)
        rows.append({"method": "mode_switch_kbar (first mode changes from n=1 to n=2)", "N_s": N, "Pi_E": 1.0, "kbar": ks,
                     "mode_n": 2, "Pi_F_crit_numeric": ks, "Pi_F_crit_analytic": 4.0, "relative_error": (ks - 4.0) / 4.0,
                     "is_first_mode_numeric": True, "is_first_mode_analytic": True})
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------------------------
# Rod solver checks
# --------------------------------------------------------------------------------------------
def elastica_path(N, load_ratios, couple=1e-5):
    mk = lambda lam: rm.RodProblem.uniform(N, Pi_F=lam, couple=couple, rho2=RHO2, rho3=RHO3)
    lams = [0.0, 0.6, 0.9] + list(load_ratios)
    return rm.load_path(mk, lams)[3:]


def elastica_convergence(Ns=(30, 60, 120, 240), load_ratios=(1.2, 1.5)):
    out = {"load_ratios": list(load_ratios), "N_s": list(Ns), "note": "pinned-pinned elastica, dead load, no foundation; exact relation P/P_E = (2K(k)/pi)^2, k = sin(alpha/2); midspan deflection k/K(k)"}
    for j, lr in enumerate(load_ratios):
        alpha_ex = rm.elastica_end_slope(lr)
        defl_ex = rm.elastica_midspan_deflection(alpha_ex)
        ea, ed, shapes = [], [], []
        for N in Ns:
            lam, st, info = elastica_path(N, load_ratios)[j]
            ea.append(abs(np.radians(rm.cobb_angle(st)) / 2.0 - alpha_ex) / alpha_ex)
            ed.append(abs(np.abs(st.r[:, 0]).max() - defl_ex) / defl_ex)
            shapes.append(np.abs(st.r[::N // Ns[0], 0]))
        shape_err = [float(np.abs(a - shapes[-1]).max()) for a in shapes[:-1]]
        hs = [1.0 / N for N in Ns]
        out[f"load_ratio_{lr}"] = {"end_slope_exact_rad": alpha_ex, "end_slope_rel_error": [float(v) for v in ea],
                                   "end_slope_order": observed_orders(hs, ea),
                                   "midspan_deflection_exact": defl_ex, "midspan_deflection_rel_error": [float(v) for v in ed],
                                   "midspan_deflection_order": observed_orders(hs, ed),
                                   "shape_max_difference_to_finest": shape_err,
                                   "shape_order_vs_finest": observed_orders(hs[:-1], shape_err)}
    return out


def critical_load_convergence(Ns=(15, 30, 60, 120, 240), kbar=1.0):
    hs = [1.0 / N for N in Ns]
    out = {"N_s": list(Ns), "kbar": kbar}
    for n in (1, 2, 3):
        ana = float(rm.analytic_critical_load(n, 1.0, kbar))
        err = [abs(mode_load(N, 1.0, kbar, n)[0] - ana) / ana for N in Ns]
        out[f"mode_{n}"] = {"analytic": ana, "relative_error": [float(e) for e in err], "order": observed_orders(hs, err)}
    return out


def bifurcation_threshold_convergence(Ns=(15, 30, 60, 120), kbars=(0.0, 1.0, 9.0)):
    hs = [1.0 / N for N in Ns]
    out = {"N_s": list(Ns), "method": "first sign change of det(Newton matrix) on the straight branch of the 3D rod"}
    for kb in kbars:
        ana = rm.analytic_min_factor(kb)[0]
        num = [rm.straight_bifurcation_load(N, 1.0, kb, RHO2, RHO3) for N in Ns]
        err = [abs(v - ana) / ana for v in num]
        out[f"kbar_{kb}"] = {"analytic": ana, "numeric": [float(v) for v in num], "relative_error": [float(e) for e in err],
                             "order": observed_orders(hs, err),
                             "difference_to_planar_eigenvalue": [float(abs(v - min(mode_load(N, 1.0, kb, m)[0] for m in (1, 2, 3)))) for v, N in zip(num, Ns)]}
    return out


def fold_load(N, couple, lam_hi=1.25, ds=0.05, n_steps=500):
    """Limit load of the branch disconnected by the imperfection `couple` (pseudo-arclength continuation).

    A coarse pass brackets the fold; a second pass with ds / 10 from three points before the minimum and a
    parabola through the five points around the new minimum refine it.
    """
    mk = lambda lam, c=couple: rm.RodProblem.uniform(N, Pi_F=lam, couple=c, rho2=RHO2, rho3=RHO3)
    st_neg = rm.load_path(lambda lam: mk(lam, -couple), [0.0, 0.6, 0.9, 1.1, lam_hi])[-1][1]
    st, _ = rm.solve(mk(lam_hi), st_neg)                       # same rod, opposite side: disconnected branch
    path = rm.arclength_continuation(mk, lam_hi, st, ds, n_steps, direction=-1.0)
    lams = np.array([q[0] for q in path])
    i = int(np.argmin(lams))
    if i < 3 or i == len(lams) - 1:
        raise RuntimeError("fold not bracketed")
    fine = rm.arclength_continuation(mk, path[i - 3][0], path[i - 3][1], ds / 10.0, 60, direction=-1.0)
    fl = np.array([q[0] for q in fine])
    fx = np.array([q[1].r[N // 2, 0] for q in fine])
    j = int(np.argmin(fl))
    if j < 2 or j > len(fl) - 3:
        raise RuntimeError("fold not bracketed in the fine pass")
    co = np.polyfit(fx[j - 2:j + 3] - fx[j], fl[j - 2:j + 3], 2)
    return float(co[2] - co[1] ** 2 / (4.0 * co[0])), float(lams[-1])


def imperfect_bifurcation(N=60, couples=(0.004, 0.008, 0.016, 0.032)):
    lam_c = float(rm.discrete_critical_load(1, N))
    folds = [fold_load(N, c) for c in couples]
    gap = [f[0] - lam_c for f in folds]
    expo = [float(v) for v in np.diff(np.log(gap)) / np.diff(np.log(couples))]
    # perfect rod: straight state persists but is unstable above the threshold; imperfect rod: smooth stable path
    perfect = rm.RodProblem.uniform(N, Pi_F=1.2, rho2=RHO2, rho3=RHO3)
    st0 = rm.RodState.straight(N, perfect.P)
    sign_below = rm.jacobian_det_sign(rm.RodState.straight(N, 0.8 * rm.PI2), rm.RodProblem.uniform(N, Pi_F=0.8, rho2=RHO2, rho3=RHO3))
    sign_above = rm.jacobian_det_sign(st0, perfect)
    path = rm.load_path(lambda lam: rm.RodProblem.uniform(N, Pi_F=lam, couple=0.008, rho2=RHO2, rho3=RHO3),
                        np.linspace(0.0, 1.2, 25))
    return {"N_s": N, "couples": list(couples), "fold_loads": [f[0] for f in folds], "critical_load_discrete": lam_c,
            "fold_minus_critical": gap, "scaling_exponents": expo, "theoretical_exponent": 2.0 / 3.0,
            "perfect_rod_straight_residual_above_threshold": float(np.abs(rm.residual(st0, perfect)).max()),
            "perfect_rod_det_sign_below_and_above": [sign_below, sign_above],
            "imperfect_path_cobb_deg": [float(rm.cobb_angle(q[1])) for q in path],
            "imperfect_path_loads": [float(q[0]) for q in path],
            "imperfect_path_det_sign_constant": bool(len({q[2]["det_sign"] for q in path}) == 1),
            "note": "delta > 0 replaces the pitchfork by a smooth connected branch plus a disconnected branch that ends in a "
                    "fold; (fold load - critical load) ~ couple^(2/3) (cusp unfolding)"}


def mirror_symmetry(N=60, couple=0.01, Pi_F=2.3, kbar=1.0):
    """delta -> -delta on a post-buckled rod (threshold 2.0) with foundation and force-length factor."""
    mk = lambda c: (lambda lam: rm.RodProblem.uniform(N, Pi_F=lam, kbar=kbar, musc_couple=c, rho2=RHO2, rho3=RHO3, inv_s0=2.5))
    a = rm.load_path(mk(couple), [0.0, 1.0, 1.8, Pi_F])[-1][1]
    b = rm.load_path(mk(-couple), [0.0, 1.0, 1.8, Pi_F])[-1][1]
    return {"max_abs_x_sum": float(np.abs(a.r[:, 0] + b.r[:, 0]).max()), "max_abs_z_difference": float(np.abs(a.r[:, 2] - b.r[:, 2]).max()),
            "max_abs_x": float(np.abs(a.r[:, 0]).max()), "cobb_deg": [rm.cobb_angle(a), rm.cobb_angle(b)]}


def follower_load_check(N=60, loads=(0.5, 1.0, 2.0, 5.0, 20.0, 50.0)):
    s0 = rm.jacobian_det_sign(rm.RodState.straight(N), rm.RodProblem.uniform(N, rho2=RHO2, rho3=RHO3))
    signs, resid = [], []
    for f in loads:
        prob = rm.RodProblem.uniform(N, Pi_F=f, chi=1.0, rho2=RHO2, rho3=RHO3)
        st = rm.RodState.straight(N, prob.P)
        signs.append(rm.jacobian_det_sign(st, prob))
        resid.append(float(np.abs(rm.residual(st, prob)).max()))
    # with a small couple the deflection under a pure follower load does not grow with the load
    cob = []
    for f in (0.0, 5.0):
        st = rm.load_path(lambda lam: rm.RodProblem.uniform(N, Pi_F=lam, chi=1.0, couple=0.01, rho2=RHO2, rho3=RHO3), [0.0, f] if f else [0.0])[-1][1]
        cob.append(rm.cobb_angle(st))
    return {"loads_Pi_F": list(loads), "det_sign_zero_load": s0, "det_signs_pure_follower": signs,
            "never_loses_stability": bool(all(v == s0 for v in signs)), "straight_state_residual": resid,
            "cobb_deg_with_couple_at_Pi_F_0_and_5": cob,
            "note": "a tangential (follower) compression with its sheath reaction leaves m' = 0: no buckling at any load"}


def helix_check(N=60, kappa0=(1.2, 0.5, 0.8)):
    k0 = np.tile(np.asarray(kappa0, float), (N + 1, 1))

    def mk(t):
        pr = rm.RodProblem.uniform(N, rho2=RHO2, rho3=RHO3)
        pr.kappa0 = t * k0
        return pr
    path = rm.load_path(mk, np.linspace(0.0, 1.0, 6))
    st = path[-1][1]
    f = rm.mechanics_fields(st, mk(1.0))
    # discrete Darboux measure (2/h) sin(psi/2) = |kappa0| -> rotation per node psi; exact chord of the discrete helix
    h = 1.0 / N
    om = np.linalg.norm(kappa0)
    psi = 2.0 * np.arcsin(om * h / 2.0)
    ax = np.asarray(kappa0) / om                         # rotation axis in the material frame
    t_par = ax[2]                                        # component of the tangent along the helix axis
    perp = np.sqrt(1.0 - t_par ** 2)
    j = np.arange(N)
    chord = h * np.sqrt((t_par * N) ** 2 + perp ** 2 * (np.cos(j * psi).sum() ** 2 + np.sin(j * psi).sum() ** 2))
    kb, tau = np.hypot(kappa0[0], kappa0[1]), kappa0[2]
    chord_cont = np.sqrt((2.0 * kb / om ** 2 * np.sin(om / 2.0)) ** 2 + (tau / om) ** 2)
    return {"kappa0": list(kappa0), "max_elastic_strain": float(np.abs(f["strain"]).max()), "max_internal_force": float(np.abs(st.n).max()),
            "end_to_end_numeric": float(st.r[-1, 2]), "end_to_end_discrete_helix": float(chord),
            "end_to_end_continuum_helix": float(chord_cont), "lateral_offset_of_roller": float(np.abs(st.r[-1, :2]).max()),
            "director_orthonormality_error": rm.director_orthonormality_error(st), "inextensibility_error": rm.inextensibility_error(st)}


def twist_check(N=60, torque=0.3):
    pr = rm.RodProblem.uniform(N, rho2=RHO2, rho3=RHO3)
    pr.c_top = np.array([0.0, 0.0, torque])
    st, info = rm.solve(pr, rm.RodState.straight(N))
    f = rm.mechanics_fields(st, pr)
    return {"torque": torque, "kappa3_numeric_max_error": float(np.abs(f["kappa"][1:N, 2] - torque / RHO3).max()),
            "bending_max": float(np.abs(f["kappa"][1:N, :2]).max()), "reaction_torque": float(st.tau0), "residual": info["residual"]}


def lateral_load_check(Ns=(30, 60, 120), q=1e-3):
    """Simply supported beam under a uniform dead lateral load: midspan deflection 5 q / 384 (EI = L = 1)."""
    err = []
    for N in Ns:
        pr = rm.RodProblem.uniform(N, rho2=RHO2, rho3=RHO3)
        fd = np.zeros((N + 1, 3))
        fd[:, 0] = q
        pr.f_dead = fd
        st, _ = rm.solve(pr, rm.RodState.straight(N))
        err.append(abs(st.r[N // 2, 0] - 5.0 * q / 384.0) / (5.0 * q / 384.0))
    return {"N_s": list(Ns), "relative_error": [float(e) for e in err], "order": observed_orders([1.0 / N for N in Ns], err)}


def hv_growth_rate(Pi_load, N=60, kbar=1.0, eta=0.5, gamma0=2.0, tau=4.0, dt=0.25, weeks=24.0, eps=1e-4, tol=1e-9):
    """Growth rate of a mode-1 intrinsic curvature under the Hueter-Volkmann law at fixed stiffness and load.

    Analytic (derived in CHANGELOG_m4.md):  lambda = (1/tau) [eta (Pi - kbar) / (1 + kbar - Pi) - gamma0]  for n = 1,
    positive above the growth-instability threshold  Pi = gamma0 / (gamma0 + eta) + kbar.
    """
    s = np.linspace(0.0, 1.0, N + 1)
    mode = np.sin(np.pi * s)
    k0 = np.zeros((N + 1, 3))
    k0[:, 0] = eps * mode
    prob = rm.RodProblem.uniform(N, Pi_F=Pi_load, kbar=kbar, rho2=RHO2, rho3=RHO3).with_(kappa0=k0)
    st, _ = rm.solve(prob, rm.RodState.straight(N, prob.P), tol=tol)
    ref = rm.jacobian_det_sign(st, prob)
    r_hv = (eta + gamma0) / tau
    amp = [eps]
    kap = rm.mechanics_fields(st, prob)["kappa"]
    for _ in range(int(round(weeks / dt))):
        pred = eta / (eta + gamma0) * kap + (k0 - eta / (eta + gamma0) * kap) * np.exp(-r_hv * dt)
        prob_p = prob.with_(kappa0=pred)
        st_p, info = rm.track(prob, prob_p, st, ref_sign=ref, tol=tol)
        kap_avg = 0.5 * (kap + rm.mechanics_fields(st_p, prob_p)["kappa"])
        k0 = eta / (eta + gamma0) * kap_avg + (k0 - eta / (eta + gamma0) * kap_avg) * np.exp(-r_hv * dt)
        prob_n = prob.with_(kappa0=k0)
        st, info = rm.track(prob_p, prob_n, st_p, ref_sign=ref, tol=tol)
        prob = prob_n
        kap = rm.mechanics_fields(st, prob)["kappa"]
        amp.append(2.0 * np.trapezoid(k0[:, 0] * mode, s))
        if abs(amp[-1]) > 100 * eps:                      # left the linear regime: enough data for the rate
            break
    amp = np.asarray(amp)
    t = dt * np.arange(len(amp))
    sel = (np.abs(amp) < 50 * eps) & (np.abs(amp) > 1e-3 * eps)
    lam_num = float(np.polyfit(t[sel], np.log(np.abs(amp[sel])), 1)[0])
    lam_ana = (eta * (Pi_load - kbar) / (1.0 + kbar - Pi_load) - gamma0) / tau
    return {"Pi_load": Pi_load, "rate_numeric_per_week": lam_num, "rate_analytic_per_week": float(lam_ana),
            "threshold_analytic": gamma0 / (gamma0 + eta) + kbar, "euler_threshold": 1.0 + kbar}


def postbuckling_coefficient_analytic(kbar, inv_s0=0.0, n=1):
    """Initial post-buckling curvature C of Pi = Pi_c + C a^2 (a = end-slope amplitude of mode n).

    One-mode expansion of the inextensible rod on a Winkler foundation (derivation in CHANGELOG_m4.md):
        C = (n^2 - 3 kbar / n^2) / 8  +  (n^2 + kbar / n^2) / (4 s0)
    The first term is the dead-load result: the pitchfork is supercritical only for kbar < n^4 / 3.
    The second term is the force-length attenuation (zero for a dead load, s0 -> infinity).
    """
    return (n ** 2 - 3.0 * kbar / n ** 2) / 8.0 + (n ** 2 + kbar / n ** 2) * inv_s0 / 4.0


def postbuckling_coefficient(N, kbar, inv_s0=0.0, eps=1e-3, ds=0.05, a_lo=0.08, a_hi=0.4):
    """Numerical post-buckling curvature of the PERFECT rod (mode 1, kbar < 4), stable or unstable branch alike.

    The imperfect path (couple eps) is followed by pseudo-arclength continuation until the end slope exceeds
    a_hi; from there Newton with the couple removed lands on the perfect rod's buckled branch, which is then
    continued back towards the bifurcation point.  C is fitted to Pi - Pi_c = C a^2 + C2 a^4 on a_lo < a < a_hi.
    """
    lam_c = float(rm.discrete_critical_load(1, N, 1.0, kbar))
    mk = lambda lam, c=eps: rm.RodProblem.uniform(N, Pi_F=lam, kbar=kbar, couple=c, rho2=RHO2, rho3=RHO3, inv_s0=inv_s0)
    amp = lambda st: np.radians(rm.cobb_angle(st)) / 2.0
    st = rm.load_path(mk, [0.0, 0.4 * lam_c, 0.8 * lam_c])[-1][1]
    lam, st = rm.arclength_continuation(mk, 0.8 * lam_c, st, ds, 2000, direction=1.0, stop=lambda l, s: amp(s) > a_hi)[-1]
    if amp(st) <= a_hi:
        raise RuntimeError("imperfect path did not reach the requested amplitude")
    mk0 = lambda l: mk(l, 0.0)
    st0, _ = rm.solve(mk0(lam), st)
    if amp(st0) < 0.5 * a_hi:
        raise RuntimeError("Newton fell back to the straight state")
    # continue the perfect branch towards smaller amplitude: try both directions, keep the one that shrinks
    best = None
    for direction in (1.0, -1.0):
        path = rm.arclength_continuation(mk0, lam, st0, ds, 12, direction=direction)
        if amp(path[-1][1]) < amp(st0):
            best = direction
            break
    if best is None:
        raise RuntimeError("could not orient the perfect branch")
    path = rm.arclength_continuation(mk0, lam, st0, ds / 2.0, 4000, direction=best, stop=lambda l, s: amp(s) < a_lo)
    a = np.array([amp(q[1]) for q in path])
    L = np.array([q[0] for q in path])
    sel = (a < a_hi) & (a >= a_lo)
    A = np.column_stack([a[sel] ** 2, a[sel] ** 4])
    coef = np.linalg.lstsq(A, L[sel] - lam_c, rcond=None)[0]
    return {"kbar": kbar, "inv_s0": inv_s0, "C_numeric": float(coef[0]), "C_analytic": float(postbuckling_coefficient_analytic(kbar, inv_s0)),
            "n_points": int(sel.sum()), "critical_load_discrete": lam_c,
            "branch": "supercritical (stable)" if coef[0] > 0 else "subcritical (unstable)"}


def postbuckling_study(N=60):
    cases = [(0.0, 0.0), (0.2, 0.0), (1.0, 0.0), (2.0, 0.0), (1.0, 2.5), (2.0, 2.5)]
    rows = [postbuckling_coefficient(N, kb, inv) for kb, inv in cases]
    return {"N_s": N, "cases": rows, "dead_load_supercritical_only_below_kbar": 1.0 / 3.0,
            "note": "Blueprint 5.4 calls the bifurcation supercritical. For a dead (chord-directed) load on a Winkler foundation "
                    "that holds only for kbar < n^4 / 3 (mode 1: kbar < 1/3); at the wild-type kbar = 1 the dead-load pitchfork is "
                    "subcritical and the imperfect column snaps at a limit load below the Euler/Winkler threshold. The force-length "
                    "attenuation (s0 = 0.4, inv_s0 = 2.5) makes it supercritical again."}


# --------------------------------------------------------------------------------------------
# Coupled-model refinement
# --------------------------------------------------------------------------------------------
def coupled_refinement(cfg, genotypes=("WT", "MYH3_gain", "CHRNA1_loss"), dts=(1.0, 0.5, 0.25, 0.125), Ns=(30, 60, 120)):
    p = rk.base_params(cfg)
    out = {"dt_weeks": list(dts), "N_s": list(Ns), "note": "time-step study at N_s = 60 against the finest step; mesh study at dt = 0.25 against the finest mesh"}
    for g in genotypes:
        mods = rk.genotype_mods(cfg, g)
        runs = [rk.simulate(p, mods, dt=dt) for dt in dts]
        cob = [r["final"]["cobb_deg"] for r in runs]
        fus = [r["final"]["phi_max"] for r in runs]
        pe = [r["final"]["Pi_E_mean"] for r in runs]
        e_c = [abs(c - cob[-1]) for c in cob[:-1]]
        e_e = [abs(c - pe[-1]) for c in pe[:-1]]
        mesh = [rk.simulate(p, mods, N=N, fields=True) for N in Ns]
        mc = [r["final"]["cobb_deg"] for r in mesh]
        mf = [r["final"]["phi_max"] for r in mesh]
        m_e = [abs(c - mc[-1]) for c in mc[:-1]]
        inv = mesh[1]
        out[g] = {"time": {"cobb_deg": cob, "fusion_max": fus, "Pi_E_mean": pe, "cobb_abs_diff_to_finest": e_c,
                           "cobb_order": observed_orders(dts[:-1], e_c), "Pi_E_abs_diff_to_finest": e_e,
                           "Pi_E_order": observed_orders(dts[:-1], e_e),
                           "cobb_change_baseline_to_half_step": abs(cob[2] - cob[3])},
                  "mesh": {"cobb_deg": mc, "fusion_max": mf, "cobb_abs_diff_to_finest": m_e,
                           "cobb_order": observed_orders([1.0 / N for N in Ns[:-1]], m_e),
                           "cobb_relative_change_60_to_120": abs(mc[1] - mc[2]) / max(abs(mc[2]), 1e-12)},
                  "invariants_at_baseline": {"max_newton_residual": inv["status"]["max_residual"],
                                             "director_orthonormality_error": rm.director_orthonormality_error(inv["rod_state"]),
                                             "inextensibility_error": rm.inextensibility_error(inv["rod_state"]),
                                             "branch_flags": inv["status"]["flags"],
                                             "max_abs_sagittal_displacement": float(np.abs(inv["fields"]["y"]).max()),
                                             "max_abs_twist": float(np.abs(inv["fields"]["kappa"][:, 2]).max())}}
    return out


def run_all(cfg):
    """All verification studies -> (linear buckling table, convergence dict)."""
    table = linear_buckling_table()
    conv = {"statement_type": "verified mathematics (analytical limits and numerical convergence); no biological claim",
            "critical_load_convergence": critical_load_convergence(),
            "bifurcation_threshold_convergence": bifurcation_threshold_convergence(),
            "elastica_post_buckling": elastica_convergence(),
            "imperfect_bifurcation": imperfect_bifurcation(),
            "post_buckling_coefficient": postbuckling_study(),
            "mirror_symmetry": mirror_symmetry(),
            "follower_load": follower_load_check(),
            "helix_3d": helix_check(),
            "pure_twist": twist_check(),
            "lateral_load_beam": lateral_load_check(),
            "hueter_volkmann_growth_rate": [hv_growth_rate(v) for v in (1.6, 1.7, 1.85, 1.9)],
            "coupled_model_refinement": coupled_refinement(cfg)}
    return table, conv
