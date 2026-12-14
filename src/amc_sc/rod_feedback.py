"""M20: proprioceptive feedback with gain and delay on the Kirchhoff rod (verified-mathematics territory).

Fast-time model (time in units of the tissue relaxation time t_v, inertia neglected):

    m = B (kappa - kappa0) + B d kappa/dt + G B (kappa(t - D) - kappa_set) + muscle couple

i.e. a Kelvin-Voigt rod with a delayed stretch-reflex moment that resists the deviation of the strain from its set
point.  Linearized about an equilibrium the system decouples, mode by mode, into

    da/dt = -k a(t) - G a(t - D)                                                     (*)

where k runs over the generalized eigenvalues of the passive tangent stiffness J_0 relative to its bending-twist part
J_B (J_0 v = k J_B v).  The loop is stable iff every k satisfies G + k > 0 (no static instability) and
[G <= k or D < D_c(k, G)], D_c = arccos(-k / G) / sqrt(G^2 - k^2) (Hopf).  The mode with the smallest k is critical.

Contents: characteristic roots of (*) (Lambert W; independent Chebyshev check), margins, k_min of a rod state
(determinant search, dense generalized eigenproblem, closed form for the uniform straight rod), and the nonlinear
delay-differential integration of the full rod (BDF2; each step is one M4 equilibrium solve with stiffness
(1 + a) B and a history-dependent intrinsic strain).
"""
from __future__ import annotations

import numpy as np
from scipy.special import lambertw

from . import rod3d as r3
from . import rod_model as rm


# --------------------------------------------------------------------------------------------
# 1. Scalar delay equation  da/dt = -k a - G a(t - D)
# --------------------------------------------------------------------------------------------
def rightmost_root(k, G, D):
    """Rightmost characteristic root of lambda + k + G exp(-lambda D) = 0 (complex in general)."""
    if D == 0.0 or G == 0.0:
        return complex(-(k + G) if D == 0.0 else -k)
    z = -G * D * np.exp(k * D)
    cand = [lambertw(z, b) / D - k for b in (0, -1, 1)]
    return complex(max(cand, key=lambda c: c.real))


def critical_delay(k, G):
    """Largest stable delay D_c: 0.0 if statically unstable (G + k <= 0), inf if stable for every delay (G <= k)."""
    if G + k <= 0.0:
        return 0.0
    if G <= k:
        return float("inf")
    return float(np.arccos(-k / G) / np.sqrt(G * G - k * k))


def hopf_frequency(k, G):
    """Angular frequency at the Hopf point (per t_v); nan when there is none."""
    return float(np.sqrt(G * G - k * k)) if G > abs(k) else float("nan")


def loop_stable(k_min, G, D):
    return bool(G + k_min > 0.0 and D < critical_delay(k_min, G))


def spectral_roots(k, G, D, m=40):
    """Characteristic roots of (*) from a Chebyshev discretization of the solution-operator generator
    (independent of the Lambert-W formula); returns all eigenvalues, the rightmost ones are converged."""
    sig, Ds = r3.cheb(m)                         # sigma in [0, 1], theta = -D sigma
    A = -Ds / D
    A[0] = 0.0
    A[0, 0] = -k
    A[0, m] += -G
    return np.linalg.eigvals(A)


# --------------------------------------------------------------------------------------------
# 2. Smallest generalized eigenvalue k_min of a rod state
# --------------------------------------------------------------------------------------------
def kmin_uniform(N, P, kf, E=1.0, rho2=2.0):
    """Closed form for the straight uniform rod (discrete operator): min over modes and both bending planes of
    k_n = 1 + (kf - P mu_n) / (EI mu_n^2), mu_n = (4 / h^2) sin^2(n pi h / 2), EI = E or rho2 E."""
    h = 1.0 / N
    mu = (4.0 / h ** 2) * np.sin(np.arange(1, N) * np.pi * h / 2.0) ** 2
    return float(min((1.0 + (kf - P * mu) / (EI * mu ** 2)).min() for EI in (E, rho2 * E)))


def kmin_det(state, prob_cl, G, ref_sign=None, n_scan=16, tol=1e-6):
    """k_min = 1 - (1 + G) alpha*, alpha* the stiffness margin of the closed-loop equilibrium (determinant search).

    The search sees real eigenvalues only (parity of the number of unstable directions)."""
    alpha = r3.stiffness_margin(state, prob_cl, ref_sign, n_scan=n_scan, tol=tol / (1.0 + G))
    return 1.0 - (1.0 + G) * alpha


def kmin_dense(state, prob_cl, G):
    """k_min from the dense generalized eigenproblem; returns (smallest real part, largest |imaginary part| found)."""
    w = r3.generalized_stiffness_eigenvalues(state, prob_cl, G)
    return float(w.real.min()), float(np.abs(w.imag).max())


def kmin_arnoldi(state, prob_cl, G, shift=0.05, k=3, tol=1e-12):
    """k_min by shift-invert Arnoldi on the pencil (J_0, J_B) with banded solves.

    The shift sits just below -G, the lower bound of the spectrum of a statically stable closed loop, so the
    dominant eigenvalue nu of (J_0 - sigma J_B)^-1 J_B gives k_min = sigma + 1 / nu.  Unlike the determinant
    search it does not miss pairs of close eigenvalues.  Deterministic (fixed start vector).
    Returns (k_min, largest |imaginary part| among the k converged eigenvalues).
    """
    from scipy.sparse import dia_matrix
    from scipy.sparse.linalg import LinearOperator, eigs
    sigma = -G - shift
    n = 9 * prob_cl.N + 4
    ab1 = rm.jacobian(state, prob_cl)
    JB = (rm.jacobian(state, r3.scaled_stiffness(prob_cl, state, 2.0)) - ab1) / (1.0 + G)
    JBs = dia_matrix((JB, rm.KU - np.arange(JB.shape[0])), shape=(n, n)).tocsr()
    alpha = (1.0 - sigma) / (1.0 + G)
    pa = r3.scaled_stiffness(prob_cl, state, alpha)
    ab = rm.jacobian(state, pa)
    U = rm.border_vector(state, pa)
    op = LinearOperator((n, n), matvec=lambda v: rm.linear_solve(ab, U, JBs @ v), dtype=float)
    nu = eigs(op, k=k, which="LM", v0=np.ones(n), tol=tol, maxiter=5000, return_eigenvectors=False)
    kk = sigma + 1.0 / nu
    return float(kk.real.min()), float(np.abs(kk.imag).max())


# --------------------------------------------------------------------------------------------
# 3. Nonlinear delay-differential integration of the rod
# --------------------------------------------------------------------------------------------
def perturbation_load(N, eps, mode=1, axis=0):
    f = np.zeros((N + 1, 3))
    f[:, axis] = eps * np.sin(mode * np.pi * np.linspace(0.0, 1.0, N + 1))
    return f


def simulate_dde(prob, kappa_set, G, D, m=20, n_delays=40, eps=1e-3, start=None, tol=1e-12, bdf=2, mode=1):
    """Integrate the closed loop with delay D for n_delays delays, m steps per delay.

    prob       passive problem (stiffness B, intrinsic strain kappa0, loads)
    history    for t <= 0 the rod sits in the closed-loop equilibrium under an extra lateral load of size eps
               (shape sin(mode pi s)); the extra load is removed at t = 0
    Returns {"t", "y" (deviation from the equilibrium projected on the initial deviation), "x_eq", "states" (last)}.
    """
    N = prob.N
    dt = D / m
    cl = r3.closed_loop(prob, G, kappa_set)
    x_eq, _ = rm.solve(cl, start or rm.RodState.straight(N, prob.P), tol=tol)
    fd = perturbation_load(N, eps, mode) + (0.0 if prob.f_dead is None else prob.f_dead)
    x_p, _ = rm.solve(cl.with_(f_dead=fd), x_eq, tol=tol)
    shape = x_p.r - x_eq.r
    nrm = float((shape * shape).sum())
    kap = lambda st, pr: rm._kinematics(st, pr)["kap"]
    hist = [kap(x_p, cl)] * (m + 2)                 # hist[-1] = kappa at the current time
    x = x_p
    n_steps = m * n_delays
    y = np.empty(n_steps + 1)
    y[0] = 1.0
    for n in range(n_steps):
        if bdf == 2 and n > 0:
            a, kh = 1.5 / dt, (4.0 * hist[-1] - hist[-2]) / 3.0
        else:
            a, kh = 1.0 / dt, hist[-1]
        kd = hist[-m]                                # kappa at t_{n+1} - D
        k0 = prob.kappa0.copy()
        k0[1:N] = (prob.kappa0[1:N] + a * kh - G * (kd - kappa_set[1:N])) / (1.0 + a)
        pr = prob.with_(E1=(1.0 + a) * prob.E1, kappa0=k0)
        x, _ = rm.solve(pr, x, tol=tol)
        hist.append(kap(x, pr))
        hist.pop(0)
        y[n + 1] = float(((x.r - x_eq.r) * shape).sum()) / nrm
    return {"t": dt * np.arange(n_steps + 1), "y": y, "x_eq": x_eq, "state": x, "dt": dt}


def fit_root(t, y, t_min=None):
    """Dominant exponent lambda of y(t) ~ Re(A exp(lambda t)) from a two-pole linear prediction on t >= t_min."""
    t = np.asarray(t)
    y = np.asarray(y)
    i0 = 0 if t_min is None else int(np.searchsorted(t, t_min))
    seg = y[i0:]
    scale = np.abs(seg).max()
    seg = seg / scale
    A = np.column_stack([seg[1:-1], seg[:-2]])
    c, *_ = np.linalg.lstsq(A, seg[2:], rcond=None)
    z = np.roots([1.0, -c[0], -c[1]])
    lam = np.log(z.astype(complex)) / (t[1] - t[0])
    return complex(max(lam, key=lambda v: v.real))


def simulated_critical_delay(prob, kappa_set, G, D_lo, D_hi, m=20, n_delays=40, n_bisect=12, **kw):
    """Delay at which the measured growth rate of the nonlinear rod changes sign (bisection between D_lo, D_hi)."""
    def rate(D):
        out = simulate_dde(prob, kappa_set, G, D, m=m, n_delays=n_delays, **kw)
        return fit_root(out["t"], out["y"], t_min=0.5 * out["t"][-1]).real
    r_lo, r_hi = rate(D_lo), rate(D_hi)
    if not (r_lo < 0.0 < r_hi):
        raise RuntimeError(f"bracket does not straddle the onset: rates {r_lo:.3e}, {r_hi:.3e}")
    for _ in range(n_bisect):
        mid = 0.5 * (D_lo + D_hi)
        if rate(mid) < 0.0:
            D_lo = mid
        else:
            D_hi = mid
    return 0.5 * (D_lo + D_hi)
