"""M20: three-dimensional extras for the M4 Kirchhoff rod (verified-mathematics territory, no biology).

Everything here works through fields the M4 solver (`rod_model`) already has; `rod_model` is not modified.

  * curve decomposition of the coronal tangent angle (definition of a double curve)
  * 3D descriptors: axial rotation, sagittal angle range
  * gravity as a dead distributed load, programmed sagittal curvature profiles
  * closed-loop equivalence: a reflex couple -G B (kappa - kappa_set) is the rod with stiffness (1 + G) B and
    intrinsic strain (kappa0 + G kappa_set) / (1 + G)
  * stiffness scaling at fixed equilibrium (used for the smallest generalized eigenvalue k_min)
  * independent reference solvers: Greenhill's self-weight column (Bessel zero), a Chebyshev collocation
    eigen-solver for columns under non-uniform compression, and a collocation solution of the continuous
    Kirchhoff equations (scipy.integrate.solve_bvp)
"""
from __future__ import annotations

import numpy as np
from scipy import integrate, linalg, optimize, special

from . import rod_model as rm


# --------------------------------------------------------------------------------------------
# 1. Curves of the coronal tangent angle
# --------------------------------------------------------------------------------------------
def coronal_angles_ext(state):
    """Coronal tangent angle (radians) of the segments, linearly extrapolated to the two end nodes (as M4)."""
    th = rm.segment_coronal_angles(state)
    return np.concatenate([[1.5 * th[0] - 0.5 * th[1]], th, [1.5 * th[-1] - 0.5 * th[-2]]])


def turning_points(a, rev):
    """Indices of the turning points of the sequence `a` (peak-valley pass); reversals smaller than `rev` are ignored.

    The first index is the start of the first monotone stretch and the last one the end of the last stretch.
    Returns an empty list when the sequence never moves by `rev`.
    """
    a = np.asarray(a, dtype=float)
    lo = hi = 0
    piv, direction, ext = [], 0, 0
    for i in range(1, len(a)):
        if direction == 0:
            if a[i] < a[lo]:
                lo = i
            if a[i] > a[hi]:
                hi = i
            if a[i] - a[lo] >= rev:
                piv, direction, ext = [lo], 1, i
            elif a[hi] - a[i] >= rev:
                piv, direction, ext = [hi], -1, i
        elif direction > 0:
            if a[i] > a[ext]:
                ext = i
            elif a[ext] - a[i] >= rev:
                piv.append(ext)
                direction, ext = -1, i
        else:
            if a[i] < a[ext]:
                ext = i
            elif a[i] - a[ext] >= rev:
                piv.append(ext)
                direction, ext = 1, i
    if direction != 0:
        piv.append(ext)
    return piv


def curve_angles_deg(theta_ext, rev_deg=1.0):
    """Signed Cobb-like angles (degrees) of the monotone stretches of the extended tangent-angle sequence."""
    a = np.degrees(np.asarray(theta_ext, dtype=float))
    piv = turning_points(a, rev_deg)
    return np.diff(a[piv]) if len(piv) > 1 else np.zeros(0)


def curve_summary(theta_ext, thr=10.0, thr2=20.0, rev_deg=1.0):
    """Curve descriptors of one shape (all angles in degrees).

    double curve = at least one curve of each sign with angle >= thr.
    """
    a = np.degrees(np.asarray(theta_ext, dtype=float))
    c = curve_angles_deg(theta_ext, rev_deg)
    pos = float(c[c > 0].max()) if np.any(c > 0) else 0.0
    neg = float(-c[c < 0].min()) if np.any(c < 0) else 0.0
    big, small = max(pos, neg), min(pos, neg)
    return {"cobb_total_deg": float(a.max() - a.min()), "n_curves": int(len(c)),
            "n_curves_ge_thr": int(np.sum(np.abs(c) >= thr)), "curve_pos_deg": pos, "curve_neg_deg": neg,
            "double_curve": bool(small >= thr), "double_curve_secondary": bool(small >= thr2),
            "balance_ratio": float(small / big) if big > 0 else 0.0}


# --------------------------------------------------------------------------------------------
# 2. Three-dimensional descriptors
# --------------------------------------------------------------------------------------------
def axial_rotation_deg(state):
    """Axial rotation of every segment: angle of the horizontal projection of d_2 from e_x (degrees).

    Meaningful while the tangent stays within 90 degrees of the vertical; beyond that the projection of d_2
    reverses and the angle jumps by 180 degrees even without twist (use kappa_3 as the twist measure there)."""
    d2 = rm.qrot(state.q)[:, :, 1]
    return np.degrees(np.unwrap(np.arctan2(d2[:, 1], d2[:, 0])))


def sagittal_range_deg(state):
    """Range of the sagittal tangent angle atan2(d3_y, d3_z) over the rod (degrees)."""
    d3 = rm.qrot(state.q)[:, :, 2]
    th = np.unwrap(np.arctan2(d3[:, 1], d3[:, 2]))
    return float(np.degrees(th.max() - th.min()))


def descriptors_3d(state):
    psi = axial_rotation_deg(state)
    return {"axial_rot_max_deg": float(np.abs(psi).max()), "sag_range_deg": sagittal_range_deg(state),
            "y_max": float(np.abs(state.r[:, 1]).max())}


# --------------------------------------------------------------------------------------------
# 3. Loads and programmed shape
# --------------------------------------------------------------------------------------------
def weight_density(N, W, f_top=0.0):
    """Weight per unit length w(s) at the N+1 nodes: W [(1 - f_top) + f_top 3 s^2] (total W, top-weighted part f_top)."""
    s = np.linspace(0.0, 1.0, N + 1)
    return W * ((1.0 - f_top) + f_top * 3.0 * s ** 2)


def weight_above_continuous(s, f_top=0.0):
    """Weight above s per unit total weight for the density of `weight_density`: (1 - f_top)(1 - s) + f_top (1 - s^3)."""
    s = np.asarray(s, dtype=float)
    return (1.0 - f_top) * (1.0 - s) + f_top * (1.0 - s ** 3)


def gravity_load(N, W, f_top=0.0):
    """Dead load (N+1, 3) along -e_z.  Node i carries h w(s_i); the half-cell weight of the top node, which has
    no force row of its own in the M4 discretization, is added to the uppermost interior node."""
    w = weight_density(N, W, f_top)
    f = np.zeros((N + 1, 3))
    f[:, 2] = -w
    f[N - 1, 2] -= 0.5 * w[N]
    f[N, 2] = 0.0
    f[0, 2] = 0.0
    return f


def weight_above(N, W, f_top=0.0):
    """Weight carried by segment j (between nodes j and j+1) under `gravity_load`: sum of the nodal loads above."""
    f = gravity_load(N, W, f_top)
    nodal = -f[:, 2] / N
    return np.array([nodal[j + 1:].sum() for j in range(N)])


def straight_state_under_gravity(N, P, W, f_top=0.0):
    """Exact straight equilibrium under end load P and weight W (no couples, no intrinsic curvature)."""
    st = rm.RodState.straight(N, P)
    st.n[:, 2] = -(P + weight_above(N, W, f_top))
    return st


def selfweight_bifurcation(N, f_top=0.0, P=0.0, kbar=0.0, rho2=2.0, rho3=0.75, lo=0.5, hi=60.0, n_scan=120, tol=1e-10):
    """Smallest weight W at which the straight 3D rod under gravity loses stability (det-sign scan + bisection)."""
    def sgn(W):
        pr = rm.RodProblem.uniform(N, Pi_F=P / rm.PI2, kbar=kbar, rho2=rho2, rho3=rho3)
        pr.f_dead = gravity_load(N, W, f_top)
        return rm.jacobian_det_sign(straight_state_under_gravity(N, P, W, f_top), pr)

    s0 = sgn(1e-9)
    grid = np.linspace(lo, hi, n_scan + 1)
    a = grid[0]
    for b in grid[1:]:
        if sgn(b) != s0:
            break
        a = b
    else:
        raise RuntimeError("no stability loss found in the scanned range")
    while b - a > tol:
        mid = 0.5 * (a + b)
        if sgn(mid) == s0:
            a = mid
        else:
            b = mid
    return 0.5 * (a + b)


def sagittal_profile(N, pre_deg, post_deg, u):
    """Programmed Darboux vector (N+1, 3): kappa_2 = (1 - u) K_pre (pi/2) sin(pi s) - u K_post (3 pi/2) sin(3 pi s).

    K = radians(angle).  Prenatal: one C curve of total angle pre_deg.  Postnatal: the middle third turns by
    post_deg (kyphosis), the two end thirds by post_deg with the opposite sign (lordoses).  Both profiles vanish
    at the ends: the M4 discretization places the twist constraint on the first segment and is only first-order
    accurate when the intrinsic curvature is non-zero at the pinned end (CHANGELOG_m20.md).
    """
    s = np.linspace(0.0, 1.0, N + 1)
    k = np.zeros((N + 1, 3))
    k[:, 1] = ((1.0 - u) * np.radians(pre_deg) * (np.pi / 2.0) * np.sin(np.pi * s)
               - u * np.radians(post_deg) * (1.5 * np.pi) * np.sin(3.0 * np.pi * s))
    return k


def programmed_centerline(kprog):
    """Stress-free node positions (N+1, 3) of the discrete rod with a purely sagittal programme kappa_2(s),
    placed with both ends on the e_z axis (exact for the discrete Darboux measure (2/h) sin(psi/2))."""
    N = kprog.shape[0] - 1
    h = 1.0 / N
    psi = 2.0 * np.arcsin(np.clip(kprog[1:N, 1] * h / 2.0, -1.0, 1.0))
    phi = np.concatenate([[0.0], np.cumsum(psi)])
    for _ in range(2):                                   # rigid rotation that puts the top node on the axis
        y = -h * np.sin(phi).sum()
        z = h * np.cos(phi).sum()
        phi = phi + np.arctan2(y, z)
    r = np.zeros((N + 1, 3))
    r[1:, 1] = -h * np.cumsum(np.sin(phi))
    r[1:, 2] = h * np.cumsum(np.cos(phi))
    return r


# --------------------------------------------------------------------------------------------
# 4. Closed loop and stiffness scaling
# --------------------------------------------------------------------------------------------
def closed_loop(prob, G, kappa_set):
    """Rod problem equivalent to `prob` plus the reflex couple -G B (kappa - kappa_set) (no delay)."""
    if not G:
        return prob
    return prob.with_(E1=(1.0 + G) * prob.E1, kappa0=(prob.kappa0 + G * kappa_set) / (1.0 + G))


def scaled_stiffness(prob, state, alpha):
    """Problem with stiffness alpha B whose elastic couple at `state` equals that of `prob` (same equilibrium)."""
    kap = rm.mechanics_fields(state, prob)["kappa"]
    return prob.with_(E1=alpha * prob.E1, kappa0=kap - (kap - prob.kappa0) / alpha)


def stiffness_margin(state, prob, ref_sign=None, n_scan=16, tol=1e-6, alpha_min=1e-4):
    """Largest alpha < 1 at which det(Newton matrix) of the alpha-scaled problem changes sign (0.0 if none).

    1 - alpha is the fraction of bending-twist stiffness the equilibrium can lose before it becomes unstable.
    """
    ref = rm.jacobian_det_sign(state, prob) if ref_sign is None else ref_sign
    sg = lambda a: rm.jacobian_det_sign(state, scaled_stiffness(prob, state, a))
    grid = np.linspace(1.0, 0.0, n_scan + 1)[1:]
    grid[-1] = alpha_min
    hi = 1.0
    for a in grid:
        if sg(a) != ref:
            lo = a
            while hi - lo > tol:
                mid = 0.5 * (lo + hi)
                if sg(mid) == ref:
                    hi = mid
                else:
                    lo = mid
            return 0.5 * (lo + hi)
        hi = a
    return 0.0


def jacobian_stiffness_part(state, prob):
    """Dense matrices (J, J_B): Newton matrix and its part proportional to the stiffness B (J = J_geo + J_B)."""
    J = rm.dense_jacobian(state, prob)
    J2 = rm.dense_jacobian(state, scaled_stiffness(prob, state, 2.0))
    return J, J2 - J


def generalized_stiffness_eigenvalues(state, prob, G=0.0):
    """Finite eigenvalues k of J_0 v = k J_B v, J_0 = passive tangent stiffness, for a closed-loop problem with gain G.

    `prob` is the closed-loop problem (stiffness (1 + G) B); J_B is taken for the passive stiffness B.
    """
    J, JBcl = jacobian_stiffness_part(state, prob)
    JB = JBcl / (1.0 + G)
    w = linalg.eigvals(J - G * JB, JB)
    w = w[np.isfinite(w)]
    return w[np.abs(w) < 1e6]


# --------------------------------------------------------------------------------------------
# 5. Twist-bend identity
# --------------------------------------------------------------------------------------------
def twist_bend_identity(state, prob):
    """Residual of m_3' = kappa_2 m_1 - kappa_1 m_2 at the interior nodes 2..N-2 (central differences).

    Returns (max |residual|, max |right-hand side|, exactness of the discrete torsional balance).
    """
    k = rm._kinematics(state, prob)
    c, kap, h = k["c"], k["kap"], k["h"]
    lhs = (c[2:, 2] - c[:-2, 2]) / (2.0 * h)
    rhs = kap[1:-1, 1] * c[1:-1, 0] - kap[1:-1, 0] * c[1:-1, 1]
    m = k["m"]
    exact = np.einsum("ni,ni->n", m[1:] - m[:-1], k["d3"][1:-1])     # (m_{j+1} - m_j) . d3_j = 0 exactly
    return float(np.abs(lhs - rhs).max()), float(np.abs(rhs).max()), float(np.abs(exact).max())


# --------------------------------------------------------------------------------------------
# 6. Independent reference solvers (none of them uses the rod discretization)
# --------------------------------------------------------------------------------------------
def greenhill_clamped_free():
    """Critical self-weight w L^3 / EI of a clamped-free column: (9/4) j^2, j = first zero of J_{-1/3}."""
    j = optimize.brentq(lambda x: special.jv(-1.0 / 3.0, x), 1.0, 3.0, xtol=1e-15, rtol=1e-15)
    return 2.25 * j * j


def cheb(n):
    """Chebyshev points on [0, 1] (ascending) and the differentiation matrix d/ds (Trefethen, cheb.m)."""
    x = np.cos(np.pi * np.arange(n + 1) / n)
    c = np.hstack([2.0, np.ones(n - 1), 2.0]) * (-1.0) ** np.arange(n + 1)
    X = np.tile(x, (n + 1, 1)).T
    dX = X - X.T
    D = np.outer(c, 1.0 / c) / (dX + np.eye(n + 1))
    D -= np.diag(D.sum(axis=1))
    s = (1.0 - x) / 2.0                       # s ascending from 0 to 1
    return s, -2.0 * D


def column_critical_load(shape, bc="pinned", k_found=0.0, P0=0.0, n=28):
    """Smallest q > 0 with a non-trivial solution of EI w_ssss + ((P0 + q c(s)) w_s)_s + k w = 0 (EI = L = 1).

    shape(s) = c(s) is the compression profile per unit q (c = 1: end load q; c = 1 - s: uniform self-weight q).
    bc = "pinned" (w = w_ss = 0 at both ends) or "clamped_free" (w = w_s = 0 at s = 0; w_ss = 0 and zero shear
    w_sss + (P0 + q c(1)) w_s = 0 at s = 1, which requires c(1) = 0 here).
    Chebyshev collocation; generalized eigenproblem A w = q Bm w.
    """
    s, D = cheb(n)
    D2 = D @ D
    D3 = D2 @ D
    D4 = D2 @ D2
    c = np.asarray(shape(s), dtype=float)
    A = D4 + P0 * D2 + k_found * np.eye(n + 1)
    Bm = -(D @ (c[:, None] * D))
    rows = [0, 1, n - 1, n]
    if bc == "pinned":
        ops = [np.eye(n + 1)[0], D2[0], D2[n], np.eye(n + 1)[n]]
    elif bc == "clamped_free":
        assert abs(c[-1]) < 1e-12
        ops = [np.eye(n + 1)[0], D[0], D2[n], D3[n] + P0 * D[n]]
    else:
        raise ValueError(bc)
    for r_, op in zip(rows, ops):
        A[r_] = op
        Bm[r_] = 0.0
    w = linalg.eigvals(A, Bm)
    w = w[np.isfinite(w)]
    w = w[(np.abs(w.imag) < 1e-6 * np.abs(w.real)) & (w.real > 1e-9)].real
    return float(w.min())


def kirchhoff_bvp(N, E1, kappa0, cm, fz, kf=0.0, P=0.0, inv_s0=0.0, rho2=1.0, rho3=1.0, guess=None, tol=1e-9):
    """Collocation solution of the continuous Kirchhoff rod with the M4 end conditions.

    E1(s), kappa0(s) -> (3, m), cm(s) -> (3, m) muscle couple at full force, fz(s) dead load density along e_z.
    Unknown parameters: reaction torque tau0 and end-to-end distance z_N.  `guess` is a discrete RodState.
    Returns the scipy solution object (y = r(3), q(4), n(3), m(3)).
    """
    stiff = np.array([1.0, rho2, rho3])

    def ell_of(zN):
        return max(0.0, 1.0 - (1.0 - zN) * inv_s0) if inv_s0 else 1.0

    def rhs(s, y, p):
        q = y[3:7] / np.linalg.norm(y[3:7], axis=0)
        R = rm.qrot(q.T)
        d3 = R[:, :, 2]
        c = np.einsum("nji,jn->ni", R, y[10:13])
        B = E1(s)[:, None] * stiff
        kap = kappa0(s).T + (c - ell_of(p[1]) * cm(s).T) / B
        dq = 0.5 * rm.qmul(q.T, np.concatenate([np.zeros((len(s), 1)), kap], axis=1))
        dn = np.stack([kf * y[0], kf * y[1], -fz(s)])
        dm = -np.cross(d3, y[7:10].T)
        return np.vstack([d3.T, dq.T, dn, dm.T])

    def bc(ya, yb, p):
        Ra = rm.qrot(ya[3:7] / np.linalg.norm(ya[3:7]))
        return np.array([ya[0], ya[1], ya[2], ya[10], ya[11], ya[12] - p[0], Ra[0, 0], ya[3:7] @ ya[3:7] - 1.0,
                         yb[0], yb[1], -yb[9] - P * ell_of(p[1]), yb[10], yb[11], yb[12], yb[2] - p[1]])

    x = np.linspace(0.0, 1.0, N + 1)
    y0 = np.zeros((13, N + 1))
    if guess is None:
        guess = rm.RodState.straight(N, P)
    y0[0:3] = guess.r.T
    qn = np.vstack([guess.q[:1], 0.5 * (guess.q[:-1] + guess.q[1:]), guess.q[-1:]])
    y0[3:7] = (qn / np.linalg.norm(qn, axis=1, keepdims=True)).T
    nn = np.vstack([guess.n[:1], 0.5 * (guess.n[:-1] + guess.n[1:]), guess.n[-1:]])
    y0[7:10] = nn.T
    y0[12, 0] = guess.tau0
    return integrate.solve_bvp(rhs, bc, x, y0, p=np.array([guess.tau0, guess.r[-1, 2]]), tol=tol, max_nodes=20000)
