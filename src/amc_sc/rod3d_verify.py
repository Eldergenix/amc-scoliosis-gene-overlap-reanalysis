"""M20 verification studies (verified mathematics; no biology).  Each function returns a JSON-safe dict."""
from __future__ import annotations

import numpy as np

from . import rod3d as r3
from . import rod_feedback as rf
from . import rod_kinetics as rk
from . import rod_model as rm
from . import rod_postnatal as rpn
from . import rod_verify as rv

RHO2, RHO3 = 2.0, 0.75


def orders(errs):
    e = np.asarray(errs, dtype=float)
    return [float(np.log2(a / b)) if a > 0 and b > 0 else float("nan") for a, b in zip(e[:-1], e[1:])]


# ---- V1-V3: the M4 benchmarks, re-run ------------------------------------------------------
def m4_benchmarks():
    hx, tw = rv.helix_check(60), rv.twist_check(60)
    el = rv.elastica_convergence(Ns=(30, 60, 120), load_ratios=(1.2, 1.5))
    return {"helix": hx, "twist": tw, "elastica": el}


# ---- V4: regression against rod_kinetics ---------------------------------------------------
def m4_regression(genotypes=("WT", "MYH3_gain", "CHRNA1_loss", "CHRNG_loss")):
    cfg4 = rk.load_config()
    p4 = rk.base_params(cfg4)
    p0 = rpn.base_params(sag_on=0, Pi_G_adult=0.0, G_fb=0.0)
    out = {}
    for name in genotypes:
        mods = rk.genotype_mods(cfg4, name)
        a = rk.simulate(p4, mods)
        b = rpn.simulate(p0, mods, postnatal=False, track_kmin=False)
        out[name] = {"max_abs_diff_cobb_deg": float(np.abs(a["ts"]["cobb_deg"] - b["ts"]["cobb_deg"]).max()),
                     "max_abs_diff_phi": float(np.abs(a["ts"]["phi_max"] - b["ts"]["phi_max"]).max()),
                     "max_abs_diff_Pi_E": float(np.abs(a["ts"]["Pi_E_mean"] - b["ts"]["Pi_E_mean"]).max()),
                     "cobb_T_deg": float(b["final"]["cobb_deg"])}
    return out


# ---- V5-V6: gravity -------------------------------------------------------------------------
def gravity_statics(N=60, W=5.0, f_top=0.3, Pi_F=0.3):
    pr = rm.RodProblem.uniform(N, Pi_F=Pi_F, rho2=RHO2, rho3=RHO3)
    pr.f_dead = r3.gravity_load(N, W, f_top)
    st, info = rm.solve(pr, rm.RodState.straight(N, pr.P))
    exact = -(pr.P + r3.weight_above(N, W, f_top))
    s_mid = (np.arange(N) + 0.5) / N
    cont = -(pr.P + W * r3.weight_above_continuous(s_mid, f_top))
    return {"N": N, "max_abs_error_vs_nodal_sum": float(np.abs(st.n[:, 2] - exact).max()),
            "max_abs_error_vs_continuous_profile": float(np.abs(st.n[:, 2] - cont).max()),
            "lateral_displacement": float(np.abs(st.r[:, :2]).max()), "residual": info["residual"]}


def selfweight_buckling(Ns=(30, 60, 120)):
    g_exact = r3.greenhill_clamped_free()
    g_cheb = r3.column_critical_load(lambda s: 1.0 - s, "clamped_free")
    euler = r3.column_critical_load(lambda s: np.ones_like(s), "pinned")
    cases = []
    for label, f_top, P, kbar in (("uniform weight", 0.0, 0.0, 0.0), ("top-weighted", 0.3, 0.0, 0.0),
                                  ("top-weighted + end load + foundation", 0.3, 3.0, 1.0)):
        ref = r3.column_critical_load(lambda s: r3.weight_above_continuous(s, f_top), "pinned",
                                      k_found=rm.PI4 * kbar, P0=P)
        err = [r3.selfweight_bifurcation(N, f_top=f_top, P=P, kbar=kbar) / ref - 1.0 for N in Ns]
        cases.append({"case": label, "f_top": f_top, "P": P, "kbar": kbar, "reference_W_crit": ref, "N_s": list(Ns),
                      "relative_error": [float(e) for e in err], "order": orders(np.abs(err))})
    return {"greenhill_exact": g_exact, "greenhill_collocation": g_cheb,
            "greenhill_relative_error": float(abs(g_cheb / g_exact - 1.0)),
            "euler_collocation_relative_error": float(abs(euler / rm.PI2 - 1.0)), "pinned_cases": cases}


# ---- V7-V8: three-dimensional coupled statics ----------------------------------------------
def coupled_3d_problem(N, u=0.5, W=6.0, f_top=0.3, Pi=1.2, kbar=1.0, couple=0.15, deg=30.0):
    """Sagittal programme + coronal muscle couple + end load with force-length factor + gravity + foundation."""
    pr = rm.RodProblem.uniform(N, Pi_F=Pi, kbar=kbar, rho2=RHO2, rho3=RHO3, musc_couple=couple, inv_s0=2.5)
    pr.kappa0 = r3.sagittal_profile(N, deg, deg, u)
    pr.f_dead = r3.gravity_load(N, W, f_top)
    flat = pr.with_(kappa0=np.zeros((N + 1, 3)), f_dead=None, c_musc=None)
    x, _ = rm.solve(flat, rm.RodState.straight(N, flat.P))
    ref = rm.jacobian_det_sign(x, flat)
    x, info = rm.track(flat, pr, x, ref_sign=ref, n_init=16)
    assert info["converged"]
    return pr, x


def coupled_3d_reference(N, x, u=0.5, W=6.0, f_top=0.3, Pi=1.2, kbar=1.0, couple=0.15, deg=30.0):
    K = np.radians(deg)
    one = lambda s: np.ones_like(s)
    prof = lambda s: (1.0 - u) * K * (np.pi / 2) * np.sin(np.pi * s) - u * K * 1.5 * np.pi * np.sin(3 * np.pi * s)
    return r3.kirchhoff_bvp(N, E1=one, kappa0=lambda s: np.stack([0 * s, prof(s), 0 * s]),
                            cm=lambda s: np.stack([couple * one(s), 0 * s, 0 * s]),
                            fz=lambda s: -W * ((1 - f_top) + f_top * 3 * s ** 2), kf=rm.PI4 * kbar, P=rm.PI2 * Pi,
                            inv_s0=2.5, rho2=RHO2, rho3=RHO3, guess=x)


def bvp_crosscheck(us=(0.0, 0.5, 1.0), Ns=(30, 60, 120)):
    out = []
    for u in us:
        e, a, sol = [], [], None
        for N in Ns:
            pr, x = coupled_3d_problem(N, u)
            if sol is None:
                sol = coupled_3d_reference(N, x, u)
            e.append(float(np.abs(x.r - sol.sol(np.linspace(0, 1, N + 1))[0:3].T).max()))
            qb = sol.sol((np.arange(N) + 0.5) / N)[3:7].T
            qb /= np.linalg.norm(qb, axis=1, keepdims=True)
            a.append(float(2.0 * np.arccos(np.clip(np.abs((qb * x.q).sum(1)), 0.0, 1.0)).max()))
        out.append({"u": u, "bvp_status": int(sol.status), "bvp_rms_residual": float(sol.rms_residuals.max()),
                    "N_s": list(Ns), "max_position_error": e, "position_order": orders(e),
                    "max_frame_angle_error_rad": a, "frame_order": orders(a), "cobb_deg": rm.cobb_angle(x),
                    "axial_rot_max_deg": float(np.abs(r3.axial_rotation_deg(x)).max()),
                    "sagittal_range_deg": r3.sagittal_range_deg(x)})
    return out


def twist_bend(Ns=(30, 60, 120), u=0.5):
    res, rhs, ex = [], [], []
    for N in Ns:
        pr, x = coupled_3d_problem(N, u)
        a, b, c = r3.twist_bend_identity(x, pr)
        res.append(a), rhs.append(b), ex.append(c)
    return {"N_s": list(Ns), "max_residual": res, "max_rhs": rhs, "relative": [a / b for a, b in zip(res, rhs)],
            "order": orders(res), "discrete_torsional_balance_error": ex}


# ---- V9: refinement of the extended coupled model -------------------------------------------
def coupled_refinement(genotypes=("WT", "MYH3_gain", "CHRNA1_loss"), Ns=(60, 120), steps=(0.25, 0.125)):
    cfg4 = rk.load_config()
    p = rpn.base_params()
    out = {}
    for name in genotypes:
        mods = rk.genotype_mods(cfg4, name)
        rows = []
        for N, st in [(Ns[0], steps[0]), (Ns[1], steps[0]), (Ns[0], steps[1])]:
            r = rpn.simulate(p, mods, N=N, dt=st, dtheta=st, track_kmin=False)
            rows.append({"N_s": N, "step": st, "cobb_end_deg": r["final"]["cobb_deg"],
                         "cobb_term_deg": r["final"]["cobb_term_deg"], "phi_max": r["final"]["phi_max"],
                         "axial_rot_max_deg": r["final"]["axial_rot_max_deg"],
                         "terminated": bool(r["status"]["terminated"]), "t_terminated": r["status"]["t_terminated"]})
        base = rows[0]
        for key, other in (("mesh", rows[1]), ("time_step", rows[2])):
            d_end = abs(other["cobb_end_deg"] - base["cobb_end_deg"])
            d_term = abs(other["cobb_term_deg"] - base["cobb_term_deg"])
            base[f"{key}_abs_change_end_deg"] = d_end
            base[f"{key}_rel_change_end"] = d_end / max(abs(base["cobb_end_deg"]), 1e-300)
            base[f"{key}_abs_change_term_deg"] = d_term
            base[f"{key}_rel_change_term"] = d_term / max(abs(base["cobb_term_deg"]), 1e-300)
        out[name] = rows
    return out


# ---- V10: feedback loop ----------------------------------------------------------------------
def lambert_check():
    worst = 0.0
    for k in (-1.0, -0.5, 0.0, 0.3, 0.9):
        for G in (0.5, 1.0, 1.5, 3.0):
            for D in (0.1, 0.5, 1.0, 2.5):
                lw = rf.rightmost_root(k, G, D)
                sp = rf.spectral_roots(k, G, D)
                s0 = sp[np.argmax(sp.real)]
                worst = max(worst, abs(lw.real - s0.real), abs(abs(lw.imag) - abs(s0.imag)))
    return {"max_abs_difference_lambert_vs_collocation": float(worst), "n_cases": 80}


def static_margin_check(N=60, Gs=(0.5, 1.0, 2.0), kbars=(1.0, 9.0)):
    rows = []
    for G in Gs:
        for kb in kbars:
            def sgn(Pi):
                pas = rm.RodProblem.uniform(N, Pi_F=Pi, kbar=kb, rho2=RHO2, rho3=RHO3)
                return rm.jacobian_det_sign(rm.RodState.straight(N, pas.P), r3.closed_loop(pas, G, np.zeros((N + 1, 3))))
            exact = min((1.0 + G) * n ** 2 + kb / n ** 2 for n in range(1, 30))
            s0 = sgn(0.0)
            lo = 0.0
            for hi in np.linspace(0.0, 1.5 * exact, 241)[1:]:
                if sgn(hi) != s0:
                    break
                lo = hi
            while hi - lo > 1e-9:
                mid = 0.5 * (lo + hi)
                lo, hi = (mid, hi) if sgn(mid) == s0 else (lo, mid)
            rows.append({"G": G, "kbar": kb, "analytic": exact, "numeric": 0.5 * (lo + hi),
                         "relative_error": abs(0.5 * (lo + hi) / exact - 1.0)})
    return rows


def kmin_checks(N=40):
    rows = []
    h = 1.0 / N
    mu1 = (4.0 / h ** 2) * np.sin(np.pi * h / 2.0) ** 2
    for G, load, kb in ((1.5, 1.5, 0.0), (0.5, 0.8, 1.0), (2.0, 2.5, 4.5)):
        pas = rm.RodProblem.uniform(N, Pi_F=load * mu1 / rm.PI2, kbar=kb, rho2=RHO2, rho3=RHO3)
        cl = r3.closed_loop(pas, G, np.zeros((N + 1, 3)))
        st = rm.RodState.straight(N, pas.P)
        closed = rf.kmin_uniform(N, pas.P, rm.PI4 * kb)
        dense, im = rf.kmin_dense(st, cl, G)
        rows.append({"state": "straight uniform", "G": G, "k_min_closed_form": closed, "k_min_det": rf.kmin_det(st, cl, G),
                     "k_min_dense": dense, "max_imag_dense": im})
    for G, W in ((1.0, 6.0), (1.5, 20.0)):
        pas, _ = coupled_3d_problem(N, 1.0, W=W)
        kset = pas.kappa0.copy()
        cl = r3.closed_loop(pas, G, kset)
        _, x0 = coupled_3d_problem(N, 1.0, W=0.0)
        x, info = rm.track(pas.with_(f_dead=None), cl, x0, ref_sign=None, n_init=16)
        assert info["converged"]
        dense, im = rf.kmin_dense(x, cl, G)
        rows.append({"state": f"curved 3D, W = {W}", "G": G, "k_min_closed_form": None,
                     "k_min_det": rf.kmin_det(x, cl, G), "k_min_dense": dense, "max_imag_dense": im})
    return rows


def onset_case_uniform(N=20, G=1.5, load=1.5):
    h = 1.0 / N
    mu1 = (4.0 / h ** 2) * np.sin(np.pi * h / 2.0) ** 2
    pas = rm.RodProblem.uniform(N, Pi_F=load * mu1 / rm.PI2, rho2=RHO2, rho3=RHO3)
    return pas, np.zeros((N + 1, 3)), None, rf.kmin_uniform(N, pas.P, 0.0)


def onset_case_curved(N=20, G=1.5, W=20.0):
    pas, _ = coupled_3d_problem(N, 1.0, W=W)
    kset = pas.kappa0.copy()
    cl = r3.closed_loop(pas, G, kset)
    _, x0 = coupled_3d_problem(N, 1.0, W=0.0)
    x, info = rm.track(pas.with_(f_dead=None), cl, x0, ref_sign=None, n_init=16)
    assert info["converged"]
    return pas, kset, x, rf.kmin_det(x, cl, G, tol=1e-9)


def simulated_onset(case="uniform", G=1.5, ms=(10, 20, 40), n_delays=40):
    pas, kset, start, kmin = (onset_case_uniform if case == "uniform" else onset_case_curved)(G=G)
    Dc = rf.critical_delay(kmin, G)
    out = {"case": case, "N_s": pas.N, "G": G, "k_min": kmin, "D_c_linear": Dc, "hopf_frequency": rf.hopf_frequency(kmin, G),
           "steps_per_delay": list(ms), "D_c_simulated": [], "roots": []}
    for m in ms:
        out["D_c_simulated"].append(rf.simulated_critical_delay(pas, kset, G, 0.8 * Dc, 1.2 * Dc, m=m, n_delays=n_delays,
                                                                start=start))
    err = [abs(d / Dc - 1.0) for d in out["D_c_simulated"]]
    out["relative_error"] = err
    out["order"] = orders(err)
    for fac in (0.9, 1.1):
        sim = rf.simulate_dde(pas, kset, G, fac * Dc, m=ms[1], n_delays=n_delays, start=start)
        lam = rf.fit_root(sim["t"], sim["y"], t_min=0.5 * sim["t"][-1])
        ref = rf.rightmost_root(kmin, G, fac * Dc)
        out["roots"].append({"D_over_Dc": fac, "simulated_real": lam.real, "simulated_imag": abs(lam.imag),
                             "linear_real": ref.real, "linear_imag": abs(ref.imag),
                             "relative_difference": abs(complex(lam.real, abs(lam.imag)) - complex(ref.real, abs(ref.imag))) / abs(ref),
                             "max_abs_y": float(np.abs(sim["y"]).max())})
    return out


def run_all():
    return {"statement_type": "verified mathematics (no biology, no data)",
            "m4_benchmarks": m4_benchmarks(), "m4_regression": m4_regression(), "gravity_statics": gravity_statics(),
            "selfweight_buckling": selfweight_buckling(), "bvp_crosscheck": bvp_crosscheck(), "twist_bend": twist_bend(),
            "coupled_refinement": coupled_refinement(), "lambert": lambert_check(), "static_margin": static_margin_check(),
            "k_min": kmin_checks(), "onset_uniform": simulated_onset("uniform"), "onset_curved": simulated_onset("curved")}
