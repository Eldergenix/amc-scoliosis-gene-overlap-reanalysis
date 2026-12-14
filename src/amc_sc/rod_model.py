"""Track M4 (blueprint section 5): Kirchhoff rod mechanics in dimensionless form.

Scaling (blueprint 5.4): length by L, bending stiffness by EI_WT, force by EI_WT / L^2, so that an
axial load P corresponds to the contractility number Pi_F = P / pi^2 and a Winkler foundation
k_tissue to kbar = k / (pi^4 Pi_E).  Everything in this module is VERIFIED-MATHEMATICS territory:
no biological parameter enters here.

Contents
  * planar linearized rod on a Winkler foundation (finite differences, generalized eigenproblem)
  * exact planar elastica relations (pinned-pinned post-buckling)
  * 3D inextensible, unshearable Kirchhoff rod: staggered discretization (positions on nodes, unit
    quaternions and internal forces on segments), analytic banded Jacobian, damped Newton on the
    rotation manifold, load continuation and pseudo-arclength continuation
  * Cobb angle readout

Geometry.  Lab axes: e_x lateral (left-right), e_y antero-posterior, e_z cranio-caudal.  Reference
directors d_2 = e_x (muscle moment arms +-h d_2), d_3 = e_z (tangent), d_1 = d_2 x d_3 = -e_y.
kappa_1 is bending about d_1, i.e. in the coronal (e_x, e_z) plane; kappa_2 sagittal; kappa_3 twist.

Boundary conditions.  s = 0: position fixed, bending-moment free, twist prevented by the scalar
constraint d_1(0) . e_x = 0 with a reaction torque about e_z.  s = 1: roller on the e_z axis
(x = y = 0), free of moment, loaded by the axial resultant.

Loads (see CHANGELOG_m4.md for the reasoning).  The compressive muscle resultant P is split into a
chord-directed part (1 - chi) P e_z applied at the cranial end, which is the load of the blueprint's
Euler / Winkler thresholds, and a tangential follower part chi P d_3 with its distributed normal
reaction (a tensioned cable in a sheath), which provably cannot buckle an unshearable rod.  The
bilateral asymmetry enters as a follower couple c_act(s) about the material axis d_1 acting in
parallel with the elastic moment: m = Q [B (kappa - kappa0) + c_act].
"""
from __future__ import annotations

from dataclasses import dataclass, field, replace
from functools import lru_cache

import numpy as np
from scipy.linalg import eigh, solve_banded
from scipy.linalg.lapack import dgbtrf
from scipy.special import ellipk

PI2 = np.pi ** 2
PI4 = np.pi ** 4
KL = KU = 11                      # half bandwidths of the Newton matrix
Q_REF = np.array([np.sqrt(0.5), 0.0, 0.0, -np.sqrt(0.5)])   # d1 = -e_y, d2 = e_x, d3 = e_z


# --------------------------------------------------------------------------------------------
# 1. Planar linearized rod on a Winkler foundation
# --------------------------------------------------------------------------------------------
def analytic_critical_load(n, Pi_E=1.0, kbar=0.0):
    """Pi_F,crit(n) = Pi_E (n^2 + kbar / n^2)  (blueprint 5.4)."""
    n = np.asarray(n, dtype=float)
    return Pi_E * (n ** 2 + kbar / n ** 2)


def analytic_min_factor(kbar, n_max=40):
    """min over n >= 1 of (n^2 + kbar / n^2) and the minimizing mode number."""
    n = np.arange(1, n_max + 1, dtype=float)
    v = n ** 2 + kbar / n ** 2
    i = int(np.argmin(v))
    return float(v[i]), int(n[i])


def discrete_critical_load(n, N, Pi_E=1.0, kbar=0.0):
    """Exact eigenvalue of the finite-difference operator (used to check the eigen-solver itself)."""
    h = 1.0 / N
    mu = (4.0 / h ** 2) * np.sin(np.asarray(n) * np.pi * h / 2.0) ** 2
    return Pi_E * (mu ** 2 + PI4 * kbar) / (PI2 * mu)


def planar_operators(N, Pi_E=1.0, kbar=0.0):
    """Bending + foundation matrix A and geometric matrix G of the simply supported linearized rod.

    Unknowns are the lateral deflections of the N-1 interior nodes; w = 0 and w'' = 0 at both ends.
    Pi_E may be a scalar or an array over the N+1 nodes; the foundation is k = pi^4 kbar <Pi_E>.
    The critical contractility numbers are the eigenvalues of A w = Pi_F G w.
    """
    h = 1.0 / N
    Efull = np.broadcast_to(np.asarray(Pi_E, dtype=float), (N + 1,))
    E = Efull[1:N]
    D2 = (np.diag(-2.0 * np.ones(N - 1)) + np.diag(np.ones(N - 2), 1) + np.diag(np.ones(N - 2), -1)) / h ** 2
    A = D2.T @ (E[:, None] * D2) + PI4 * kbar * float(Efull.mean()) * np.eye(N - 1)
    G = -PI2 * D2
    return A, G


def linear_buckling(N, Pi_E=1.0, kbar=0.0, n_modes=3):
    """Lowest critical loads (ascending) with mode shapes and half-wave counts."""
    A, G = planar_operators(N, Pi_E, kbar)
    lam, vec = eigh(A, G, subset_by_index=[0, n_modes - 1])
    s = np.linspace(0, 1, N + 1)
    modes = np.zeros((n_modes, N + 1))
    modes[:, 1:N] = vec.T
    modes /= np.abs(modes).max(axis=1, keepdims=True)
    half = np.array([count_half_waves(m) for m in modes])
    return {"s": s, "critical_loads": lam, "modes": modes, "half_waves": half}


def count_half_waves(x, rel_tol=0.02):
    """Number of half waves of a deflection profile: 1 + sign changes among nodes above rel_tol of the maximum."""
    x = np.asarray(x, dtype=float)
    a = np.abs(x).max()
    if a == 0.0:
        return 0
    sig = np.sign(x[np.abs(x) > rel_tol * a])
    return int(1 + np.count_nonzero(sig[1:] != sig[:-1]))


def mode_switch_kbar(N, lo=1.0, hi=9.0, tol=1e-6):
    """kbar at which the first numerical buckling mode switches from one to two half waves (bisection)."""
    def nfirst(kb):
        return linear_buckling(N, 1.0, kb, 1)["half_waves"][0]
    assert nfirst(lo) == 1 and nfirst(hi) == 2
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        if nfirst(mid) == 1:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


# --------------------------------------------------------------------------------------------
# 2. Exact planar elastica (pinned-pinned, dead axial load, no foundation)
# --------------------------------------------------------------------------------------------
def elastica_load_ratio(alpha):
    """P / P_Euler for end slope alpha (radians): (2 K(k) / pi)^2 with k = sin(alpha / 2)."""
    k = np.sin(np.asarray(alpha, dtype=float) / 2.0)
    return (2.0 * ellipk(k ** 2) / np.pi) ** 2


def elastica_end_slope(load_ratio):
    """Inverse of elastica_load_ratio on (0, pi) by bisection; 0 for load_ratio <= 1."""
    if load_ratio <= 1.0:
        return 0.0
    lo, hi = 0.0, np.pi - 1e-9
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if elastica_load_ratio(mid) < load_ratio:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def elastica_midspan_deflection(alpha):
    """Maximum lateral deflection / L of the pinned elastica: k / K(k)."""
    k = np.sin(alpha / 2.0)
    return k / ellipk(k ** 2)


# --------------------------------------------------------------------------------------------
# 3. Quaternion helpers (w, x, y, z), vectorized over the leading axis
# --------------------------------------------------------------------------------------------
def qmul(a, b):
    aw, ax, ay, az = a[..., 0], a[..., 1], a[..., 2], a[..., 3]
    bw, bx, by, bz = b[..., 0], b[..., 1], b[..., 2], b[..., 3]
    return np.stack([aw * bw - ax * bx - ay * by - az * bz,
                     aw * bx + ax * bw + ay * bz - az * by,
                     aw * by - ax * bz + ay * bw + az * bx,
                     aw * bz + ax * by - ay * bx + az * bw], axis=-1)


_QCONJ = np.array([1.0, -1.0, -1.0, -1.0])


def qconj(a):
    return a * _QCONJ


def qexp(theta):
    """Unit quaternion of the rotation vector theta (..., 3)."""
    ang = np.linalg.norm(theta, axis=-1)
    half = 0.5 * ang
    small = ang < 1e-8
    sc = np.where(small, 0.5 - ang ** 2 / 48.0, np.sin(half) / np.where(small, 1.0, ang))
    return np.concatenate([np.cos(half)[..., None], theta * sc[..., None]], axis=-1)


def qrot(q):
    """Rotation matrices (..., 3, 3) whose columns are the directors d1, d2, d3."""
    w, x, y, z = q[..., 0], q[..., 1], q[..., 2], q[..., 3]
    R = np.empty(q.shape[:-1] + (3, 3))
    R[..., 0, 0] = 1 - 2 * (y * y + z * z)
    R[..., 0, 1] = 2 * (x * y - w * z)
    R[..., 0, 2] = 2 * (x * z + w * y)
    R[..., 1, 0] = 2 * (x * y + w * z)
    R[..., 1, 1] = 1 - 2 * (x * x + z * z)
    R[..., 1, 2] = 2 * (y * z - w * x)
    R[..., 2, 0] = 2 * (x * z - w * y)
    R[..., 2, 1] = 2 * (y * z + w * x)
    R[..., 2, 2] = 1 - 2 * (x * x + y * y)
    return R


def skew(v):
    S = np.zeros(v.shape[:-1] + (3, 3))
    S[..., 0, 1] = -v[..., 2]
    S[..., 0, 2] = v[..., 1]
    S[..., 1, 0] = v[..., 2]
    S[..., 1, 2] = -v[..., 0]
    S[..., 2, 0] = -v[..., 1]
    S[..., 2, 1] = v[..., 0]
    return S


# --------------------------------------------------------------------------------------------
# 4. 3D Kirchhoff rod
# --------------------------------------------------------------------------------------------
@dataclass
class RodProblem:
    """Loads and material fields of one equilibrium problem (all dimensionless).

    E1      (N+1,) bending stiffness about d1 at the nodes (= Pi_E(s)); EI2 = rho2 E1, GJ = rho3 E1
    kappa0  (N+1, 3) intrinsic Darboux vector in the material frame
    c_act   (N+1, 3) active (muscle) couple in the material frame, acting in parallel with the elastic moment
    P       axial compressive resultant, in units EI_WT / L^2  (P = pi^2 Pi_F)
    chi     fraction of P carried as a tangential follower load (0 = chord-directed load)
    kf      (N+1,) Winkler foundation stiffness in units EI_WT / L^4  (kf = pi^4 kbar Pi_E)
    f_dead  (N+1, 3) dead distributed force per unit length (lab frame)
    c_top   (3,) follower end couple at s = 1 in the material frame
    c_musc  (N+1, 3) muscle couple at full force; like the chord-directed load it is multiplied by the
            force-length factor ell(z_N) = max(0, 1 - (1 - z_N) inv_s0), z_N being the end-to-end distance
    inv_s0  1 / (fractional shortening at which the muscle force vanishes); 0 = dead load (blueprint)
    """
    N: int
    E1: np.ndarray
    kappa0: np.ndarray
    c_act: np.ndarray
    P: float = 0.0
    chi: float = 0.0
    kf: np.ndarray | float = 0.0
    rho2: float = 1.0
    rho3: float = 1.0
    f_dead: np.ndarray | None = None
    c_top: np.ndarray = field(default_factory=lambda: np.zeros(3))
    c_musc: np.ndarray | None = None
    inv_s0: float = 0.0

    @staticmethod
    def uniform(N, Pi_F=0.0, Pi_E=1.0, kbar=0.0, couple=0.0, rho2=1.0, rho3=1.0, chi=0.0,
                musc_couple=0.0, inv_s0=0.0):
        """Uniform rod: P = pi^2 Pi_F, kf = pi^4 kbar Pi_E, constant active couple about d1."""
        c = np.zeros((N + 1, 3))
        c[:, 0] = couple
        cm = None
        if musc_couple:
            cm = np.zeros((N + 1, 3))
            cm[:, 0] = musc_couple
        return RodProblem(N=N, E1=np.full(N + 1, float(Pi_E)), kappa0=np.zeros((N + 1, 3)), c_act=c,
                          P=PI2 * Pi_F, chi=chi, kf=np.full(N + 1, PI4 * kbar * Pi_E), rho2=rho2, rho3=rho3,
                          c_musc=cm, inv_s0=inv_s0)

    def with_(self, **kw):
        return replace(self, **kw)


@dataclass
class RodState:
    r: np.ndarray        # (N+1, 3) node positions
    q: np.ndarray        # (N, 4) unit quaternions of the segments
    n: np.ndarray        # (N, 3) internal force of the segments (lab frame)
    tau0: float = 0.0    # reaction torque about e_z at s = 0

    @staticmethod
    def straight(N, P=0.0):
        """Straight rod along e_z carrying the axial force of a load P (exact solution without asymmetry)."""
        r = np.zeros((N + 1, 3))
        r[:, 2] = np.linspace(0.0, 1.0, N + 1)
        n = np.zeros((N, 3))
        n[:, 2] = -P
        return RodState(r=r, q=np.tile(Q_REF, (N, 1)), n=n, tau0=0.0)

    def copy(self):
        return RodState(self.r.copy(), self.q.copy(), self.n.copy(), float(self.tau0))


class _Index:
    """Flat indices into the banded Newton matrix for every block family (cached per N)."""

    def __init__(self, N):
        self.N = N
        self.size = n = 9 * N + 4
        self.nb = KL + KU + 1
        cell = 1 + 9 * np.arange(N)
        self.cell = cell
        a3 = np.arange(3)

        def blk(rb, cb):
            R = np.asarray(rb)[:, None, None] + a3[None, :, None]
            C = np.asarray(cb)[:, None, None] + a3[None, None, :]
            return (KU + R - C) * n + C

        last = 1 + 9 * N
        rcol = np.append(cell, last)                       # column base of r_i, i = 0..N
        ab0 = np.zeros(self.nb * n)
        eye = np.eye(3)
        ab0[blk(cell + 6, rcol[:-1])] = -eye               # K_j / r_j
        ab0[blk(cell + 6, rcol[1:])] = eye                 # K_j / r_{j+1}
        ab0[blk(cell[1:], cell[1:] + 6)] = eye             # F_i / n_i
        ab0[blk(cell[1:], cell[:-1] + 6)] = -eye           # F_i / n_{i-1}
        ab0[blk(cell[:1], cell[:1])] = eye                 # F_0 = r_0
        top = blk([last], [last])[0]
        ab0[top[0, 0]] = 1.0                               # x_N = 0
        ab0[top[1, 1]] = 1.0                               # y_N = 0
        ab0[blk([last], [cell[-1] + 6])[0][2, 2]] = -1.0   # -n_{N-1,z}
        rows_m0 = cell[0] + 3 + a3
        ab0[(KU + rows_m0 - 0) * n + 0] = [0.0, 0.0, -1.0]  # M_0 / tau0  (m_0 = tau0 e_z)
        self.ab0 = ab0
        self.K_th = blk(cell + 6, cell + 3)
        fr = blk(cell[1:], cell[1:])
        self.F_rx, self.F_ry = fr[:, 0, 0], fr[:, 1, 1]
        self.F_th_i = blk(cell[1:], cell[1:] + 3)
        self.F_th_im = blk(cell[1:], cell[:-1] + 3)
        self.FN_th = blk([last], [cell[-1] + 3])[0][2, :]
        self.M_th_m = blk(cell[1:] + 3, cell[:-1] + 3)     # M_j / theta_{j-1}, j = 1..N-1
        self.M_th_0 = blk(cell + 3, cell + 3)              # M_j / theta_j
        self.M_th_p = blk(cell[:-1] + 3, cell[1:] + 3)     # M_j / theta_{j+1}, j = 0..N-2
        self.M_n = blk(cell + 3, cell + 6)
        cols_tw = cell[0] + 3 + a3
        self.tw_th = (KU + 0 - cols_tw) * n + cols_tw


@lru_cache(maxsize=16)
def _index(N):
    return _Index(N)


_DIAG3 = np.eye(3)


def _kinematics(state, prob):
    N = prob.N
    h = 1.0 / N
    Q = qrot(state.q)
    d3 = Q[:, :, 2]
    p = qmul(qconj(state.q[:-1]), state.q[1:])              # nodes 1..N-1
    p0, pv = p[:, 0], p[:, 1:]
    kap = (2.0 / h) * pv
    B = prob.E1[1:N, None] * np.array([1.0, prob.rho2, prob.rho3])
    c = B * (kap - prob.kappa0[1:N]) + prob.c_act[1:N]
    ell, dell = 1.0, 0.0
    if prob.inv_s0:
        val = 1.0 - (1.0 - state.r[N, 2]) * prob.inv_s0
        ell, dell = (val, prob.inv_s0) if val > 0.0 else (0.0, 0.0)
    if prob.c_musc is not None:
        c = c + ell * prob.c_musc[1:N]
    Qm = 0.5 * (Q[:-1] + Q[1:])
    m = np.einsum("nij,nj->ni", Qm, c)
    return {"Q": Q, "d3": d3, "p0": p0, "pv": pv, "kap": kap, "B": B, "c": c, "Qm": Qm, "m": m, "h": h,
            "ell": ell, "dell": dell}


def residual(state, prob, kin=None):
    """Equilibrium residual vector (length 9N + 4) in the unknown ordering of the Newton matrix."""
    N = prob.N
    k = kin or _kinematics(state, prob)
    h, d3, Q = k["h"], k["d3"], k["Q"]
    kf = np.broadcast_to(np.asarray(prob.kf, dtype=float), (N + 1,))
    R = np.empty(9 * N + 4)
    R[0] = Q[0, 0, 0]                                        # d1(0) . e_x
    cells = R[1:1 + 9 * N].reshape(N, 9)
    F = cells[:, 0:3]                                        # force balance / support on nodes 0..N-1
    F[0] = state.r[0]
    F[1:] = state.n[1:] - state.n[:-1]
    F[1:, 0] -= h * kf[1:N] * state.r[1:N, 0]
    F[1:, 1] -= h * kf[1:N] * state.r[1:N, 1]
    if prob.f_dead is not None:
        F[1:] += h * prob.f_dead[1:N]
    if prob.chi:
        F[1:] += prob.chi * prob.P * (d3[1:] - d3[:-1])
    mfull = np.zeros((N + 1, 3))                             # moment balance on segments
    mfull[0, 2] = state.tau0
    mfull[1:N] = k["m"]
    mfull[N] = Q[N - 1] @ prob.c_top
    cells[:, 3:6] = mfull[1:] - mfull[:-1] + h * np.cross(d3, state.n)
    cells[:, 6:9] = state.r[1:] - state.r[:-1] - h * d3      # inextensible, unshearable
    R[-3] = state.r[N, 0]
    R[-2] = state.r[N, 1]
    R[-1] = -state.n[N - 1, 2] - (1.0 - prob.chi) * prob.P * k["ell"] - prob.chi * prob.P * d3[N - 1, 2]
    return R


def jacobian(state, prob, kin=None):
    """Analytic Newton matrix in LAPACK band storage (KL + KU + 1, 9N + 4).

    Rotations are perturbed on the left, Q_j <- exp([dtheta_j]x) Q_j, with dtheta in the lab frame.
    """
    N = prob.N
    ix = _index(N)
    k = kin or _kinematics(state, prob)
    h, d3, Q, Qm, B, c = k["h"], k["d3"], k["Q"], k["Qm"], k["B"], k["c"]
    kf = np.broadcast_to(np.asarray(prob.kf, dtype=float), (N + 1,))
    ab = ix.ab0.copy()
    Sd3 = skew(d3)
    ab[ix.K_th] = h * Sd3
    ab[ix.F_rx] = -h * kf[1:N]
    ab[ix.F_ry] = -h * kf[1:N]
    if prob.chi:
        cp = prob.chi * prob.P
        ab[ix.F_th_i] = -cp * Sd3[1:]
        ab[ix.F_th_im] = cp * Sd3[:-1]
        ab[ix.FN_th] = cp * Sd3[N - 1][2, :]
    W = k["p0"][:, None, None] * _DIAG3 - skew(k["pv"])
    G = np.einsum("nij,nj,njk,nlk->nil", Qm, B, W, Q[:-1]) / h          # Qm B W Q_{i-1}^T / h
    A_m = -0.5 * skew(np.einsum("nij,nj->ni", Q[:-1], c)) - G           # d m_i / d theta_{i-1}
    A_p = -0.5 * skew(np.einsum("nij,nj->ni", Q[1:], c)) + G            # d m_i / d theta_i
    D0 = h * np.einsum("nij,njk->nik", skew(state.n), Sd3)              # h [n]x [d3]x
    D0[:-1] += A_m                                                      # + d m_{j+1} / d theta_j
    D0[1:] -= A_p                                                       # - d m_j / d theta_j
    D0[N - 1] -= skew(Q[N - 1] @ prob.c_top)                            # follower end couple
    ab[ix.M_th_0] = D0
    ab[ix.M_th_m] = -A_m
    ab[ix.M_th_p] = A_p
    ab[ix.M_n] = h * Sd3
    ab[ix.tw_th] = np.cross(Q[0, :, 0], np.array([1.0, 0.0, 0.0]))
    if k["dell"]:
        ab[KU * ix.size + ix.size - 1] -= (1.0 - prob.chi) * prob.P * k["dell"]     # d(top z-force row) / d z_N
    return ab.reshape(ix.nb, ix.size)


def border_vector(state, prob, kin=None):
    """Column d R / d z_N outside the band: the force-length factor scales every muscle couple.

    Returns None when there is no such coupling.  The Newton matrix is J = band + U e_zN^T.
    """
    k = kin or _kinematics(state, prob)
    if not k["dell"] or prob.c_musc is None:
        return None
    N = prob.N
    mm = np.zeros((N + 1, 3))
    mm[1:N] = np.einsum("nij,nj->ni", k["Qm"], prob.c_musc[1:N])
    U = np.zeros(9 * N + 4)
    U[1:1 + 9 * N].reshape(N, 9)[:, 3:6] = (mm[1:] - mm[:-1]) * k["dell"]
    return U


def linear_solve(ab, U, rhs):
    """Solve (band + U e_last^T) x = rhs by one banded factorization and the Sherman-Morrison formula."""
    if U is None:
        return solve_banded((KL, KU), ab, rhs, check_finite=False)
    one = rhs.ndim == 1
    sol = solve_banded((KL, KU), ab, np.column_stack([rhs, U]), check_finite=False)
    y, w = sol[:, :-1], sol[:, -1]
    x = y - np.outer(w, y[-1] / (1.0 + w[-1]))
    return x[:, 0] if one else x


def dense_jacobian(state, prob):
    """Full Newton matrix as a dense array (tests and diagnostics only)."""
    ab = jacobian(state, prob)
    n = ab.shape[1]
    J = np.zeros((n, n))
    for d in range(-KL, KU + 1):                     # d = column - row
        i = np.arange(max(0, -d), min(n, n - d))
        J[i, i + d] = ab[KU - d, i + d]
    U = border_vector(state, prob)
    if U is not None:
        J[:, -1] += U
    return J


def retract(state, dx):
    """Apply a Newton increment: additive in r, n, tau0; multiplicative (exact rotation) in q."""
    N = state.q.shape[0]
    cells = dx[1:1 + 9 * N].reshape(N, 9)
    r = state.r.copy()
    r[:N] += cells[:, 0:3]
    r[N] += dx[-3:]
    q = qmul(qexp(cells[:, 3:6]), state.q)
    q /= np.linalg.norm(q, axis=1, keepdims=True)
    return RodState(r=r, q=q, n=state.n + cells[:, 6:9], tau0=state.tau0 + dx[0])


class NewtonFailure(RuntimeError):
    pass


def solve(prob, state, tol=1e-10, maxit=40, raise_on_fail=True):
    """Damped Newton iteration; returns (state, info) with info = {converged, iterations, residual}."""
    kin = _kinematics(state, prob)
    R = residual(state, prob, kin)
    nrm = float(np.abs(R).max())
    it = 0
    while nrm > tol and it < maxit:
        ab = jacobian(state, prob, kin)
        try:
            dx = linear_solve(ab, border_vector(state, prob, kin), -R)
        except Exception as exc:                              # singular matrix
            if raise_on_fail:
                raise NewtonFailure(str(exc))
            return state, {"converged": False, "iterations": it, "residual": nrm}
        if not np.all(np.isfinite(dx)):
            if raise_on_fail:
                raise NewtonFailure("non-finite Newton step")
            return state, {"converged": False, "iterations": it, "residual": nrm}
        t, n2 = 1.0, float(R @ R)
        while True:
            trial = retract(state, t * dx)
            kin_t = _kinematics(trial, prob)
            Rt = residual(trial, prob, kin_t)
            if np.all(np.isfinite(Rt)) and float(Rt @ Rt) <= (1.0 - 1e-4 * t) * n2:
                break
            if t < 1e-3:
                break
            t *= 0.5
        state, kin, R = trial, kin_t, Rt
        nrm = float(np.abs(R).max())
        it += 1
    ok = bool(nrm <= tol)
    if not ok and raise_on_fail:
        raise NewtonFailure(f"Newton did not converge: residual {nrm:.3e} after {it} iterations")
    return state, {"converged": ok, "iterations": it, "residual": nrm}


def continuation(make_problem, lambdas, state=None, tol=1e-10):
    """Natural-parameter (load) continuation: solve make_problem(lam) along `lambdas`, warm-started."""
    out = []
    for lam in lambdas:
        prob = make_problem(lam)
        if state is None:
            state = RodState.straight(prob.N, prob.P)
        state, info = solve(prob, state, tol=tol)
        out.append((lam, state, info))
    return out


def interpolate_problem(pa, pb, t):
    """Problem with every load / material field linearly interpolated between pa (t = 0) and pb (t = 1)."""
    if t >= 1.0:
        return pb
    mix = lambda a, b: (1.0 - t) * np.asarray(a, dtype=float) + t * np.asarray(b, dtype=float)
    fd = None
    if pa.f_dead is not None or pb.f_dead is not None:
        z = np.zeros((pa.N + 1, 3))
        fd = mix(z if pa.f_dead is None else pa.f_dead, z if pb.f_dead is None else pb.f_dead)
    cm = None
    if pa.c_musc is not None or pb.c_musc is not None:
        z = np.zeros((pa.N + 1, 3))
        cm = mix(z if pa.c_musc is None else pa.c_musc, z if pb.c_musc is None else pb.c_musc)
    return RodProblem(N=pa.N, E1=mix(pa.E1, pb.E1), kappa0=mix(pa.kappa0, pb.kappa0), c_act=mix(pa.c_act, pb.c_act),
                      P=float(mix(pa.P, pb.P)), chi=float(mix(pa.chi, pb.chi)),
                      kf=mix(np.broadcast_to(pa.kf, (pa.N + 1,)), np.broadcast_to(pb.kf, (pa.N + 1,))),
                      rho2=float(mix(pa.rho2, pb.rho2)), rho3=float(mix(pa.rho3, pb.rho3)), f_dead=fd,
                      c_top=mix(pa.c_top, pb.c_top), c_musc=cm, inv_s0=float(mix(pa.inv_s0, pb.inv_s0)))


def max_rotation_change(sa, sb):
    """Largest rotation angle (radians) between corresponding segments of two states."""
    d = np.abs(np.einsum("ni,ni->n", sa.q, sb.q)).clip(0.0, 1.0)
    return float(2.0 * np.arccos(d.min()))


def track(prob_a, prob_b, state_a, ref_sign=None, tol=1e-10, max_turn=0.25, min_step=1.0 / 4096, n_init=1):
    """Follow the equilibrium path from (prob_a, state_a) to prob_b without leaving the branch.

    Plain Newton is blind to stability: close to a bifurcation a full parameter step can land on the
    unstable branch or on the mirror-image branch.  The homotopy step is therefore halved whenever
    (i) Newton fails, (ii) the sign of det(Newton matrix) differs from `ref_sign` (an odd number of
    eigenvalues crossed zero, i.e. the iterate sits beyond a fold or bifurcation point), or (iii) any
    segment turned by more than `max_turn` radians in one sub-step.

    The determinant sign only sees the PARITY of the number of unstable directions, so the caller must
    choose `n_init` (number of equal sub-steps the homotopy starts with and never exceeds) large enough
    that one sub-step cannot cross two critical loads; rod_kinetics limits the change of the load ratio
    per sub-step for this reason.

    At the smallest step a large turn is accepted and flagged (a snap to another stable state); a
    persistent sign mismatch or Newton failure is reported as a lost path (converged = False).

    Returns (state, info); info = {converged, substeps, newton_iterations, residual, det_sign, flag}
    with flag in {"", "large_turn", "sign_change", "newton_failure"}.
    """
    dt_max = 1.0 / max(1, int(n_init))
    t, dt, state = 0.0, dt_max, state_a
    nsub = nit = 0
    flag, res, sgn = "", 0.0, ref_sign
    while t < 1.0:
        t_new = min(1.0, t + dt)
        prob = interpolate_problem(prob_a, prob_b, t_new)
        trial, info = solve(prob, state, tol=tol, raise_on_fail=False)
        nit += info["iterations"]
        why = ""
        if not info["converged"]:
            why = "newton_failure"
        else:
            sgn = jacobian_det_sign(trial, prob)
            if ref_sign is not None and sgn != ref_sign:
                why = "sign_change"
            elif max_rotation_change(trial, state) > max_turn:
                why = "large_turn"
        if why and dt > min_step:
            dt *= 0.5
            continue
        if why in ("newton_failure", "sign_change"):
            return state, {"converged": False, "substeps": nsub, "newton_iterations": nit,
                           "residual": info["residual"], "det_sign": sgn, "flag": why}
        if why:
            flag = why
        state, t, res = trial, t_new, info["residual"]
        nsub += 1
        dt = min(dt_max, 2.0 * dt)
    return state, {"converged": True, "substeps": nsub, "newton_iterations": nit, "residual": res,
                   "det_sign": sgn, "flag": flag}


def load_path(make_problem, lambdas, state=None, tol=1e-10, **kw):
    """Branch-following load continuation: like `continuation` but through `track` (stable branch only)."""
    out, prev, ref = [], None, None
    for lam in lambdas:
        prob = make_problem(lam)
        if prev is None:
            state = state or RodState.straight(prob.N, prob.P)
            state, info = solve(prob, state, tol=tol)
            ref = jacobian_det_sign(state, prob)
            info = {"converged": True, "substeps": 1, "newton_iterations": info["iterations"],
                    "residual": info["residual"], "det_sign": ref, "flag": ""}
        else:
            state, info = track(prev, prob, state, ref_sign=ref, tol=tol, **kw)
        prev = prob
        out.append((lam, state, info))
    return out


def arclength_continuation(make_problem, lam0, state0, ds, n_steps, direction=1.0, tol=1e-10,
                           dlam_fd=1e-6, max_newton=30, stop=None):
    """Pseudo-arclength continuation of R(x, lam) = 0 through folds (Keller's bordering).

    Returns a list of (lam, state).  `direction` gives the initial sign of d lam / ds; the optional
    `stop(lam, state)` ends the continuation early when it returns True.
    """
    def dR_dlam(state, lam):
        return (residual(state, make_problem(lam + dlam_fd)) - residual(state, make_problem(lam - dlam_fd))) / (2 * dlam_fd)

    def tangent(state, lam, prev=None):
        pr = make_problem(lam)
        b = linear_solve(jacobian(state, pr), border_vector(state, pr), -dR_dlam(state, lam))
        tl = 1.0 / np.sqrt(1.0 + b @ b)
        tx = b * tl
        if prev is None:
            if np.sign(tl) != np.sign(direction):
                tx, tl = -tx, -tl
        elif tx @ prev[0] + tl * prev[1] < 0:
            tx, tl = -tx, -tl
        return tx, tl

    out = [(lam0, state0)]
    state, lam = state0, lam0
    tx, tl = tangent(state, lam)
    for _ in range(n_steps):
        step = ds
        ok = False
        for _attempt in range(8):
            trial, lam_t = retract(state, step * tx), lam + step * tl
            for _it in range(max_newton):
                prob = make_problem(lam_t)
                R = residual(trial, prob)
                if np.abs(R).max() <= tol:
                    ok = True
                    break
                sol = linear_solve(jacobian(trial, prob), border_vector(trial, prob),
                                   np.column_stack([-R, -dR_dlam(trial, lam_t)]))
                a, b = sol[:, 0], sol[:, 1]
                dl = -(tx @ a) / (tl + tx @ b)
                trial, lam_t = retract(trial, a + dl * b), lam_t + dl
            if ok:
                break
            step *= 0.5
        if not ok:
            raise NewtonFailure("arclength corrector failed")
        state, lam = trial, lam_t
        tx, tl = tangent(state, lam, prev=(tx, tl))
        out.append((lam, state))
        if stop is not None and stop(lam, state):
            break
    return out


def jacobian_det_sign(state, prob):
    """Sign of the determinant of the Newton matrix (banded LU), used to detect loss of stability."""
    ab = jacobian(state, prob)
    n = ab.shape[1]
    lu_in = np.zeros((2 * KL + KU + 1, n))
    lu_in[KL:] = ab
    lu, piv, info = dgbtrf(lu_in, KL, KU)
    if info > 0:
        return 0.0
    diag = lu[KL + KU]
    swaps = np.count_nonzero(piv != np.arange(n))
    sign = float(np.prod(np.sign(diag)) * (-1.0) ** swaps)
    U = border_vector(state, prob)
    if U is not None:                                 # det(band + U e^T) = det(band) (1 + e^T band^-1 U)
        w = solve_banded((KL, KU), ab, U, check_finite=False)
        sign *= float(np.sign(1.0 + w[-1]))
    return sign


def straight_bifurcation_load(N, Pi_E=1.0, kbar=0.0, rho2=2.0, rho3=0.75, tol=1e-9, n_scan=240):
    """Smallest Pi_F at which the straight state of the 3D discrete rod loses stability.

    Found from the first sign change of det(Newton matrix) along the straight branch (scan + bisection).
    """
    def sgn(Pi_F):
        prob = RodProblem.uniform(N, Pi_F=Pi_F, Pi_E=Pi_E, kbar=kbar, rho2=rho2, rho3=rho3)
        return jacobian_det_sign(RodState.straight(N, prob.P), prob)

    s0 = sgn(0.0)
    grid = np.linspace(0.0, 1.5 * Pi_E * analytic_min_factor(kbar)[0], n_scan + 1)
    lo = hi = None
    for a, b in zip(grid[:-1], grid[1:]):
        if sgn(b) != s0:
            lo, hi = a, b
            break
    if lo is None:
        raise RuntimeError("no stability loss found in the scanned range")
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        if sgn(mid) == s0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


# --------------------------------------------------------------------------------------------
# 5. Readouts
# --------------------------------------------------------------------------------------------
def segment_coronal_angles(state):
    """Tangent angle of every segment in the coronal plane, atan2(dx, dz) (radians).

    Equals arctan(dx/dz) of the blueprint while dz > 0 and stays continuous beyond 90 degrees.
    """
    d3 = qrot(state.q)[:, :, 2]
    return np.unwrap(np.arctan2(d3[:, 0], d3[:, 2]))


def cobb_from_angles(theta):
    """Cobb angle (degrees) = max - min tangent angle, with linear extrapolation to the two end nodes."""
    theta = np.asarray(theta, dtype=float)
    ext = np.concatenate([[1.5 * theta[0] - 0.5 * theta[1]], theta, [1.5 * theta[-1] - 0.5 * theta[-2]]])
    return float(np.degrees(ext.max() - ext.min()))


def cobb_angle(state):
    return cobb_from_angles(segment_coronal_angles(state))


def cobb_from_centerline(r):
    """Cobb angle (degrees) of a sampled centerline r (N+1, 3) projected on the coronal plane."""
    d = np.diff(np.asarray(r, dtype=float), axis=0)
    return cobb_from_angles(np.unwrap(np.arctan2(d[:, 0], d[:, 2])))


def mechanics_fields(state, prob):
    """Nodal fields used by the kinetics: Darboux vector, elastic strain, axial force, moment norm.

    At the two moment-free end nodes the elastic strain follows from m = 0: kappa - kappa0 = -B^-1 c_act.
    """
    N = prob.N
    k = _kinematics(state, prob)
    Bfull = prob.E1[:, None] * np.array([1.0, prob.rho2, prob.rho3])
    strain = np.empty((N + 1, 3))
    strain[1:N] = k["kap"] - prob.kappa0[1:N]
    ca = prob.c_act if prob.c_musc is None else prob.c_act + k["ell"] * prob.c_musc
    strain[0] = -ca[0] / Bfull[0]
    strain[N] = (prob.c_top - ca[N]) / Bfull[N]
    kappa = strain + prob.kappa0
    N3seg = np.einsum("ni,ni->n", state.n, k["d3"])
    N3 = np.empty(N + 1)
    N3[1:N] = 0.5 * (N3seg[:-1] + N3seg[1:])
    N3[0], N3[N] = N3seg[0], N3seg[-1]
    m_el = Bfull * strain
    return {"kappa": kappa, "strain": strain, "N3": N3, "m_el_norm": np.linalg.norm(m_el, axis=1),
            "kappa_norm": np.linalg.norm(kappa, axis=1), "ell": k["ell"]}


def director_orthonormality_error(state):
    Q = qrot(state.q)
    return float(np.abs(np.einsum("nij,nik->njk", Q, Q) - np.eye(3)).max())


def inextensibility_error(state):
    N = state.q.shape[0]
    return float(np.abs(np.linalg.norm(np.diff(state.r, axis=0), axis=1) * N - 1.0).max())
