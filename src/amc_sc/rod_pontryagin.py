"""Step M19, part 2: Pontryagin necessary conditions for the inhibitor-dose problem of M4 benchmark (a).

State x = (E, a0, H, V, phi) of the lumped amplitude equations (rod_reduced, level L1'), control u(t) in
[0, u_b] acting on the delivered force beta (1 - u) k(t).  Cost as in rod_control:

    J = w1 max(0, Cobb(T) - 10)^2 + w2 phi(T) + (w3 / T_gest) int u^2 dt

(the lumped fusion indicator phi(T) stands for int phi(s, T) ds of M4 and bounds it from above).
Hamiltonian H = (w3 / T_gest) u^2 + lambda . f(x, u, t); costate d(lambda)/dt = -f_x^T lambda,
lambda(T) = dPhi/dx; minimum condition u*(t) = argmin over [0, u_b] of H.

The equations are discretized by classical RK4 with a fixed step; the costates are those of the exact discrete
adjoint of that scheme (Jacobians by central differences), so that the adjoint gradient of J with respect to
the nodal doses can be verified against finite differences.  ALL PARAMETERS ARE DIMENSIONLESS MODELLING
ASSUMPTIONS OF M4, NOT FITTED TO DATA.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import minimize

from . import rod_reduced as rr
from . import rod_tipping as rt

NX = 5
FD_EPS = 1e-6


def initial_state(p):
    return np.array([1.0, 0.0, p["H_basal"], 1.0 / (1.0 + (p["H_basal"] / p["K_H"]) ** p["m_V"]), 0.0])


def rhs(p, X, u, t, beta):
    """f(x, u, t) for a batch X of shape (m, 5) and doses u of shape (m,) (or scalar)."""
    X = np.atleast_2d(X)
    u = np.broadcast_to(np.asarray(u, float), (X.shape[0],))
    dr = rr.ode_drive(p, t, beta, u)
    x = tuple(X[:, i] for i in range(NX))
    a = rr.ode_amplitude(p, x[0], x[1], dr["Pi"], p["Pi_delta_WT"])
    c = rr.ode_rates(p, x, a, dr)
    return np.stack([r * (ci - xi) for r, ci, xi in zip(c["rate"], c["inf"], x)], axis=1)


def amplitude(p, x, u, t, beta):
    dr = rr.ode_drive(p, t, beta, u)
    return rr.ode_amplitude(p, x[..., 0], x[..., 1], dr["Pi"], p["Pi_delta_WT"])


def _jac(p, x, u, t, beta):
    """(f, f_x (5x5), f_u (5,)) by central differences in one batched call."""
    h = FD_EPS * np.maximum(1.0, np.abs(x))
    X = np.repeat(x[None, :], 2 * NX + 3, axis=0)
    U = np.full(2 * NX + 3, float(u))
    for i in range(NX):
        X[1 + 2 * i, i] += h[i]
        X[2 + 2 * i, i] -= h[i]
    U[-2] += FD_EPS
    U[-1] -= FD_EPS
    F = rhs(p, X, U, t, beta)
    fx = np.stack([(F[1 + 2 * i] - F[2 + 2 * i]) / (2 * h[i]) for i in range(NX)], axis=1)
    return F[0], fx, (F[-2] - F[-1]) / (2 * FD_EPS)


class Schedule:
    """Piecewise-linear dose through (node_times, values); hat-function weights give exact nodal gradients."""

    def __init__(self, node_times):
        self.tn = np.asarray(node_times, float)

    def u(self, values, t):
        return float(np.interp(t, self.tn, values))

    def weights(self, t):
        """Vector w with u(t) = w . values."""
        w = np.zeros(len(self.tn))
        j = int(np.clip(np.searchsorted(self.tn, t, side="right") - 1, 0, len(self.tn) - 2))
        th = (t - self.tn[j]) / (self.tn[j + 1] - self.tn[j])
        w[j], w[j + 1] = 1.0 - th, th
        return w

    def dose_integral(self, values, T_gest):
        v = np.asarray(values, float)
        return float(np.sum(np.diff(self.tn) * (v[:-1] ** 2 + v[:-1] * v[1:] + v[1:] ** 2) / 3.0) / T_gest)

    def dose_gradient(self, values, T_gest):
        v = np.asarray(values, float)
        d = np.diff(self.tn) / (3.0 * T_gest)
        g = np.zeros(len(v))
        g[:-1] += d * (2 * v[:-1] + v[1:])
        g[1:] += d * (2 * v[1:] + v[:-1])
        return g


def weekly_nodes(p, n):
    return np.linspace(p["t_start_weeks"], p["T_gest_weeks"], n)


def forward(p, beta, sched, values, dt=0.05, store=True):
    """RK4 integration.  Returns dict with t, X (n+1, 5), a (n+1), and the stage states when store is True."""
    t0, T = p["t_start_weeks"], p["T_gest_weeks"]
    n = int(round((T - t0) / dt))
    t = t0 + dt * np.arange(n + 1)
    X = np.empty((n + 1, NX))
    X[0] = initial_state(p)
    stages = np.empty((n, 4, NX)) if store else None
    for i in range(n):
        tm = t[i] + 0.5 * dt
        u0, um, u1 = sched.u(values, t[i]), sched.u(values, tm), sched.u(values, t[i + 1])
        x = X[i]
        k1 = rhs(p, x, u0, t[i], beta)[0]
        x2 = x + 0.5 * dt * k1
        k2 = rhs(p, x2, um, tm, beta)[0]
        x3 = x + 0.5 * dt * k2
        k3 = rhs(p, x3, um, tm, beta)[0]
        x4 = x + dt * k3
        k4 = rhs(p, x4, u1, t[i + 1], beta)[0]
        X[i + 1] = x + dt / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)
        if store:
            stages[i] = (x, x2, x3, x4)
    uu = np.array([sched.u(values, ti) for ti in t])
    a = np.array([float(amplitude(p, X[i], uu[i], t[i], beta)) for i in range(n + 1)])
    return {"t": t, "X": X, "a": a, "u": uu, "stages": stages, "dt": dt}


def terminal_cost(p, xT, uT, beta):
    a = float(amplitude(p, xT, uT, p["T_gest_weeks"], beta))
    excess = max(0.0, float(rr.cobb_deg(a)) - 10.0)
    return {"curve": p["w1"] * excess ** 2, "fusion": p["w2"] * float(xT[4])}


def cost(p, beta, sched, values, dt=0.05):
    fw = forward(p, beta, sched, values, dt, store=False)
    terms = terminal_cost(p, fw["X"][-1], fw["u"][-1], beta)
    terms["dose"] = p["w3"] * sched.dose_integral(values, p["T_gest_weeks"])
    return sum(terms.values()), terms, fw


def adjoint_gradient(p, beta, sched, values, dt=0.05, functional="cost"):
    """J, dJ/d(values) and the costates lambda (n+1, 5) of the RK4 scheme.

    functional = "cost": the full cost J.  functional = "cobb": the terminal Cobb angle alone (degrees), used
    as the constraint function of the constrained form; "fusion": the term w2 phi(T) alone.  For the last two,
    J, the gradient and the costates refer to that functional (no dose term)."""
    fw = forward(p, beta, sched, values, dt)
    t, X, st = fw["t"], fw["X"], fw["stages"]
    n = len(t) - 1
    T = p["T_gest_weeks"]
    xT, uT = X[-1], fw["u"][-1]

    w_dose = p["w3"] if functional == "cost" else 0.0

    def phi(x, u):
        if functional == "cobb":
            return float(rr.cobb_deg(float(amplitude(p, x, u, T, beta))))
        if functional == "fusion":
            return p["w2"] * float(x[4])
        return sum(terminal_cost(p, x, u, beta).values())

    lam = np.empty((n + 1, NX))
    h = FD_EPS * np.maximum(1.0, np.abs(xT))
    for i in range(NX):
        e = np.zeros(NX)
        e[i] = h[i]
        lam[n, i] = (phi(xT + e, uT) - phi(xT - e, uT)) / (2 * h[i])
    grad = w_dose * sched.dose_gradient(values, T)
    grad += (phi(xT, uT + FD_EPS) - phi(xT, uT - FD_EPS)) / (2 * FD_EPS) * sched.weights(T)
    Hu = np.zeros(n + 1)                                   # lambda . f_u at the step ends (for the PMP check)
    for i in range(n - 1, -1, -1):
        tm = t[i] + 0.5 * dt
        u0, um, u1 = fw["u"][i], sched.u(values, tm), fw["u"][i + 1]
        _, J1, B1 = _jac(p, st[i, 0], u0, t[i], beta)
        _, J2, B2 = _jac(p, st[i, 1], um, tm, beta)
        _, J3, B3 = _jac(p, st[i, 2], um, tm, beta)
        _, J4, B4 = _jac(p, st[i, 3], u1, t[i + 1], beta)
        l1 = lam[i + 1]
        w4 = dt / 6.0 * l1
        w3 = dt / 3.0 * l1 + dt * (J4.T @ w4)
        w2 = dt / 3.0 * l1 + 0.5 * dt * (J3.T @ w3)
        w1 = dt / 6.0 * l1 + 0.5 * dt * (J2.T @ w2)
        lam[i] = l1 + J1.T @ w1 + J2.T @ w2 + J3.T @ w3 + J4.T @ w4
        grad += (B1 @ w1) * sched.weights(t[i]) + (B2 @ w2 + B3 @ w3) * sched.weights(tm) + (B4 @ w4) * sched.weights(t[i + 1])
        if i == n - 1:
            Hu[n] = B4 @ l1
        Hu[i] = B1 @ lam[i]
    J = phi(xT, uT) + w_dose * sched.dose_integral(values, T)
    return J, grad, lam, Hu, fw


def fd_gradient(p, beta, sched, values, dt=0.05, eps=1e-5):
    v = np.asarray(values, float)
    g = np.empty(len(v))
    for j in range(len(v)):
        e = np.zeros(len(v))
        e[j] = eps
        g[j] = (cost(p, beta, sched, v + e, dt)[0] - cost(p, beta, sched, v - e, dt)[0]) / (2 * eps)
    return g


def hamiltonian_minimizer(p, beta, fw, lam, ub, n_u=401):
    """u_PMP(t) = argmin over [0, ub] of H(x*(t), u, lambda(t), t), by a grid search refined by a parabola."""
    ug = np.linspace(0.0, ub, n_u)
    out = np.empty(len(fw["t"]))
    wr = p["w3"] / p["T_gest_weeks"]
    for i, t in enumerate(fw["t"]):
        F = rhs(p, np.repeat(fw["X"][i][None, :], n_u, axis=0), ug, t, beta)
        Hh = wr * ug ** 2 + F @ lam[i]
        j = int(np.argmin(Hh))
        if 0 < j < n_u - 1:
            den = Hh[j - 1] - 2 * Hh[j] + Hh[j + 1]
            out[i] = ug[j] + (0.5 * (Hh[j - 1] - Hh[j + 1]) / den * (ug[1] - ug[0]) if den > 0 else 0.0)
        else:
            out[i] = ug[j]
    return out


def hamiltonian_convexity(p, beta, fw, lam, ub, n_u=101):
    """min over t and u of d2H/du2 (finite differences on a u grid): > 0 everywhere excludes singular arcs."""
    ug = np.linspace(0.0, ub, n_u)
    du = ug[1] - ug[0]
    wr = p["w3"] / p["T_gest_weeks"]
    lo = np.inf
    for i in range(0, len(fw["t"]), 4):
        F = rhs(p, np.repeat(fw["X"][i][None, :], n_u, axis=0), ug, fw["t"][i], beta)
        Hh = wr * ug ** 2 + F @ lam[i]
        lo = min(lo, float(np.min((Hh[:-2] - 2 * Hh[1:-1] + Hh[2:]) / du ** 2)))
    return lo


# --------------------------------------------------------------------------------------------
# Slow-limit feedback law (state-constrained boundary arc)
# --------------------------------------------------------------------------------------------
def separatrix_force_table(p, forces=None):
    """E_u as a function of the delivered force Pi_F (NaN where the frozen system has no bent state)."""
    forces = np.round(np.arange(1.30, 2.3001, 0.005), 3) if forces is None else np.asarray(forces)
    return forces, np.array([rt.separatrix(p, f) for f in forces])


def safe_force(E, table):
    """F_sep(E): largest delivered force at which stiffness E lies on the straight side of the separatrix.
    Below the first force with a bent state every force is safe; the function is the inverse of E_u."""
    forces, Eu = table
    ok = np.isfinite(Eu)
    i0, i1 = np.flatnonzero(ok)[[0, -1]]
    f, e = forces[i0:i1 + 1], Eu[i0:i1 + 1]
    if E <= e[0]:
        return float(f[0])
    if E >= e[-1]:
        return float(f[-1])
    return float(np.interp(E, e, f))


def slow_law_schedule(p, beta, ub, table=None, dt=0.05):
    """Closed-loop slow-limit law u(t) = clip(1 - F_sep(E(t)) / (Pi_F_WT beta k(t)), 0, ub), E from the scalar
    slow equation under that dose.  Returns (t, u, E)."""
    table = table or separatrix_force_table(p)
    t0, T = p["t_start_weeks"], p["T_gest_weeks"]
    n = int(round((T - t0) / dt))
    t = t0 + dt * np.arange(n + 1)
    k = 1.0 - np.exp(-(t - t0) / p["tau_kick_weeks"])
    E = np.empty(n + 1)
    u = np.zeros(n + 1)
    E[0] = 1.0
    nominal = p["Pi_F_WT"] * beta

    def law(Ei, ki):
        return float(np.clip(1.0 - safe_force(Ei, table) / max(nominal * ki, 1e-12), 0.0, ub))

    def F(Ei, ki, ui):
        # delivered force nominal (1 - u) k: use the frozen-load slow law at ramp level 1 with that force
        return float(rt.slow_F(p, Ei, 1.0, nominal * (1.0 - ui) * ki))

    u[0] = law(E[0], k[0])
    for i in range(n):
        f0 = F(E[i], k[i], u[i])
        Ep = E[i] + dt * f0
        up = law(Ep, k[i + 1])
        E[i + 1] = E[i] + 0.5 * dt * (f0 + F(Ep, k[i + 1], up))
        u[i + 1] = law(E[i + 1], k[i + 1])
    return t, u, E


# --------------------------------------------------------------------------------------------
# Metrics and optimizers
# --------------------------------------------------------------------------------------------
def schedule_metrics(p, t, u, ub):
    """Shape descriptors of a dose schedule sampled on a fine uniform grid t (weeks)."""
    t = np.asarray(t, float)
    u = np.asarray(u, float)
    u2 = u ** 2
    tot = float(np.trapezoid(u2, t))

    def share(week):
        m = t <= week
        return float(np.trapezoid(u2[m], t[m]) / tot) if tot > 0 else float("nan")

    at_ub = float(np.mean(u >= ub - 1e-6))
    at_0 = float(np.mean(u <= 1e-6))
    return {"knots_at_weeks_8_16_24_32_40": [float(np.interp(w, t, u)) for w in (8, 16, 24, 32, 40)],
            "peak_dose": float(u.max()), "peak_week": float(t[int(np.argmax(u))]),
            "dose_integral": tot / p["T_gest_weeks"], "share_before_week_16": share(16.0),
            "share_before_week_24": share(24.0),
            "centroid_week": float(np.trapezoid(u2 * t, t) / tot) if tot > 0 else float("nan"),
            "fraction_time_at_upper_bound": at_ub, "fraction_time_at_zero": at_0,
            "front_loaded": bool(share(24.0) > 0.5) if tot > 0 else False,
            "bang_bang": bool(at_ub + at_0 > 0.9 and at_ub >= 0.05)}


def optimize_fine(p, beta, sched, ub, x0, dt=0.05, maxiter=300):
    """L-BFGS-B on J with adjoint gradients (bounds [0, ub])."""
    def fg(v):
        J, g, *_ = adjoint_gradient(p, beta, sched, np.clip(v, 0.0, ub), dt)
        return J, g
    r = minimize(fg, np.clip(x0, 0.0, ub), jac=True, method="L-BFGS-B", bounds=[(0.0, ub)] * len(x0),
                 options={"maxiter": maxiter, "ftol": 1e-13, "gtol": 1e-9, "maxls": 40})
    return {"x": np.clip(r.x, 0.0, ub), "J": float(r.fun), "nit": int(r.nit), "nfev": int(r.nfev), "message": str(r.message)}


def optimize_constrained(p, beta, sched, ub, x0, dt=0.05, maxiter=60):
    """SLSQP on the equivalent constrained form: minimize the dose term subject to Cobb(T) <= 10 degrees
    (constraint gradient from the adjoint)."""
    T = p["T_gest_weeks"]
    cache = {}

    def dose(v):
        return p["w3"] * sched.dose_integral(v, T), p["w3"] * sched.dose_gradient(v, T)

    def con(v):
        key = np.clip(v, 0.0, ub).tobytes()
        if key not in cache:
            c, g, *_ = adjoint_gradient(p, beta, sched, np.clip(v, 0.0, ub), dt, functional="cobb")
            cache.clear()
            cache[key] = (10.0 - c, -g)
        return cache[key]

    r = minimize(dose, np.clip(x0, 0.0, ub), jac=True, method="SLSQP", bounds=[(0.0, ub)] * len(x0),
                 constraints=[{"type": "ineq", "fun": lambda v: con(v)[0], "jac": lambda v: con(v)[1]}],
                 options={"maxiter": maxiter, "ftol": 1e-10})
    x = np.clip(r.x, 0.0, ub)
    return {"x": x, "J": float(cost(p, beta, sched, x, dt)[0]), "nit": int(r.nit), "message": str(r.message)}


def optimize_knots_m4_style(p, beta, sched, ub, x0, dt=0.05):
    """The M4 optimizer (rod_control._optimize_start) applied to the lumped model: L-BFGS-B with 2-point
    gradients (eps 1e-4), then a bounded Nelder-Mead polish; same budgets as the configuration."""
    def fun(x):
        return cost(p, beta, sched, np.clip(x, 0.0, ub), dt)[0]
    bounds = [(0.0, ub)] * len(x0)
    r1 = minimize(fun, x0, method="L-BFGS-B", bounds=bounds,
                  options={"eps": 1e-4, "ftol": 1e-10, "gtol": 1e-7, "maxiter": 200, "maxfun": int(p["opt_maxfun_lbfgs"])})
    x1 = np.clip(r1.x, 0.0, ub)
    simplex = np.vstack([x1] + [np.clip(x1 + (0.05 * ub if x1[i] + 0.05 * ub <= ub else -0.05 * ub) * np.eye(len(x1))[i], 0.0, ub)
                                for i in range(len(x1))])
    r2 = minimize(fun, x1, method="Nelder-Mead", bounds=bounds,
                  options={"initial_simplex": simplex, "xatol": 1e-3, "fatol": 1e-6, "maxfev": int(p["opt_maxfev_nm"]), "adaptive": True})
    x = np.clip(r2.x if r2.fun <= r1.fun else x1, 0.0, ub)
    return {"x": x, "J": float(fun(x))}


# --------------------------------------------------------------------------------------------
# Optimal control of the scalar slow problem by dynamic programming (post hoc addition, see CHANGELOG_m19.md)
# --------------------------------------------------------------------------------------------
def slow_dp_schedule(p, beta, ub, dt=0.125, n_E=561, n_u=164, n_f=401, terminal="undosed"):
    """Global optimum of  min (w3/T_gest) int u^2 dt + w1 max(0, Cobb(T) - 10)^2  for the one-variable slow
    equation dE/dt = F(E; delivered force beta (1 - u) k(t)), by backward value iteration on a stiffness grid
    (explicit Euler step, linear interpolation of the value function and of a precomputed table of F).
    terminal = "dosed": the cost exactly as written (Cobb angle at T under the force delivered at T; the terminal
    dose is charged for one step).  terminal = "undosed": the curve at T is judged under the full, undosed force,
    which removes the terminal-spike degeneracy of the literal cost (see docs/m19_derivations.md).
    Returns (t, u, E, J_slow)."""
    t0, T = p["t_start_weeks"], p["T_gest_weeks"]
    n = int(round((T - t0) / dt))
    t = t0 + dt * np.arange(n + 1)
    k = 1.0 - np.exp(-(t - t0) / p["tau_kick_weeks"])
    Eg = np.linspace(p["E_min"], p["E_max"], n_E)
    ug = np.linspace(0.0, ub, n_u)
    nominal = p["Pi_F_WT"] * beta
    fg = np.linspace(0.0, nominal, n_f)
    Ftab = np.stack([rt.slow_F(p, Eg, 1.0, f) for f in fg], axis=1)            # (n_E, n_f)
    run = p["w3"] / p["T_gest_weeks"] * ug ** 2 * dt
    # terminal stage: the dose at T acts on the load at T and is charged for one step
    aT = np.stack([rt.slaved(p, Eg, p["Pi_pass"] + nominal * (1.0 - u_) * k[-1])[0] for u_ in ug], axis=1)
    QT = p["w1"] * np.maximum(0.0, rr.cobb_deg(aT) - 10.0) ** 2 + run[None, :]
    if terminal == "undosed":                              # curve at T judged under the full (undosed) force
        QT = np.repeat(QT[:, :1], n_u, axis=1) + run[None, :]
    policy_T = np.argmin(QT, axis=1)
    V = QT[np.arange(n_E), policy_T]
    policy = np.empty((n, n_E), dtype=np.int32)
    df = fg[1] - fg[0]
    for i in range(n - 1, -1, -1):
        f = nominal * (1.0 - ug) * k[i]                                         # (n_u,)
        j = np.minimum((f / df).astype(int), n_f - 2)
        w = f / df - j
        F = Ftab[:, j] * (1.0 - w) + Ftab[:, j + 1] * w                          # (n_E, n_u)
        En = np.clip(Eg[:, None] + dt * F, Eg[0], Eg[-1])
        Q = run[None, :] + np.interp(En.ravel(), Eg, V).reshape(En.shape)
        policy[i] = np.argmin(Q, axis=1)
        V = Q[np.arange(n_E), policy[i]]
    E = np.empty(n + 1)
    u = np.zeros(n + 1)
    E[0] = 1.0
    for i in range(n):
        m = int(np.clip(round((E[i] - Eg[0]) / (Eg[1] - Eg[0])), 0, n_E - 1))
        u[i] = ug[policy[i, m]]
        E[i + 1] = float(np.clip(E[i] + dt * float(rt.slow_F(p, E[i], 1.0, nominal * (1.0 - u[i]) * k[i])), Eg[0], Eg[-1]))
    u[n] = ug[policy_T[int(np.clip(round((E[n] - Eg[0]) / (Eg[1] - Eg[0])), 0, n_E - 1))]]
    return t, u, E, float(np.interp(1.0, Eg, V))


def run_in_full_model(p, cfg, beta, node_times, values):
    """Cost of a piecewise-linear schedule in the full model L0 (rod_control.cost_terms on rod_kinetics.simulate)."""
    from . import rod_control as rc
    from . import rod_kinetics as rk
    ctrl = rk.Control(u_bleb=rk.Schedule(np.asarray(node_times, float), np.asarray(values, float)))
    r = rk.simulate(p, {"beta": beta}, ctrl)
    f = r["final"]
    excess = max(0.0, f["cobb_deg"] - 10.0)
    v = np.asarray(values, float)
    tn = np.asarray(node_times, float)
    dose = float(np.sum(np.diff(tn) * (v[:-1] ** 2 + v[:-1] * v[1:] + v[1:] ** 2) / 3.0) / p["T_gest_weeks"])
    terms = {"curve": p["w1"] * excess ** 2, "fusion": p["w2"] * f["phi_integral"], "dose": p["w3"] * dose}
    return {"J": float(sum(terms.values())), "cost_terms": terms, "cobb_deg": f["cobb_deg"], "cobb_max_deg": f["cobb_max_deg"],
            "fusion_max": f["phi_max"], "terminated_early": bool(r["status"]["terminated"])}


def control_analysis(cfg, Pi_min, dt=0.1, log=print):
    """Part 2 of M19: everything written to results/m19/pontryagin_vs_numeric.json (returns dict, tables)."""
    import json
    from . import SEED
    from . import rod_kinetics as rk
    p = rk.base_params(cfg)
    beta = float(cfg["genotypes"]["MYH3_gain"]["mods"]["beta"])
    ub = float(min(p["u_max"], 1.0 - Pi_min / (p["Pi_F_WT"] * beta)))
    T = p["T_gest_weeks"]
    s5, s33 = Schedule(weekly_nodes(p, int(p["n_knots"]))), Schedule(weekly_nodes(p, 33))
    fine_t = np.linspace(p["t_start_weeks"], T, 641)
    out = {"problem": {"beta": beta, "dose_upper_bound": ub, "Pi_min": Pi_min, "weights": {k: p[k] for k in ("w1", "w2", "w3")},
                       "model": "L1' lumped amplitude equations, RK4, step %.3g week" % dt}}

    # ---- adjoint against finite differences -------------------------------------------------
    checks = {}
    for name, u0 in (("design_u_0.3", 0.3), ("added_u_0.05_active_terminal_cost", 0.05)):
        v = np.full(33, u0)
        J, g, *_ = adjoint_gradient(p, beta, s33, v, dt)
        gfd = fd_gradient(p, beta, s33, v, dt)
        big = np.abs(gfd) > 1e-3 * np.abs(gfd).max()
        checks[name] = {"J": float(J), "max_relative_error": float(np.max(np.abs(g - gfd)[big] / np.abs(gfd)[big])),
                        "n_nodes_compared": int(big.sum()), "max_abs_gradient": float(np.abs(gfd).max()),
                        "terminal_cost_active": bool(J - p["w3"] * s33.dose_integral(v, T) > 1e-6)}
    out["adjoint_vs_finite_difference"] = checks
    log("  adjoint checks done")

    # ---- semi-analytic schedules ------------------------------------------------------------
    sch = {}
    v_m4 = np.array(json.loads((rk.REPO_ROOT / "results" / "m4" / "control_summary.json").read_text())
                    ["a_MYH3_myosin_inhibitor"]["optimized"]["knot_values"])
    sch["M4_numeric_5_knots_L0"] = (s5.tn, v_m4)
    table = separatrix_force_table(p)
    ts, us, _ = slow_law_schedule(p, beta, ub, table)
    v_slow = np.interp(s33.tn, ts, us)
    sch["S_slow_prestated_law"] = (s33.tn, v_slow)
    td, ud, _, Jd = slow_dp_schedule(p, beta, ub, terminal="undosed")
    s129 = Schedule(weekly_nodes(p, 129))
    v_dp = np.interp(s129.tn, td, ud)
    sch["S_slow_dp_undosed_terminal"] = (s129.tn, v_dp)
    spike = []
    for d_, nE, nu in ((0.25, 281, 83), (0.125, 561, 164), (0.0625, 1121, 327)):
        t_, u_, E_, J_ = slow_dp_schedule(p, beta, ub, dt=d_, n_E=nE, n_u=nu, terminal="dosed")
        spike.append({"dt_weeks": d_, "J_slow": J_, "dose_at_T": float(u_[-1]), "max_dose_before_last_week": float(u_[t_ < T - 1.0].max()),
                      "E_at_T": float(E_[-1])})
    out["literal_cost_slow_problem_terminal_spike"] = spike
    log("  slow-limit schedules done")

    # ---- S-5: M4 parametrization and optimizer on the lumped model ---------------------------
    n = int(p["n_knots"])
    rng = np.random.default_rng(SEED)
    starts5 = [np.zeros(n), np.full(n, 0.5 * ub)] + [rng.uniform(0.0, ub, n) for _ in range(int(p["n_starts"]) - 2)]
    r5 = [optimize_knots_m4_style(p, beta, s5, ub, x0, dt) for x0 in starts5]
    b5 = min(r5, key=lambda r: r["J"])
    sch["S_5_knots_L1p"] = (s5.tn, b5["x"])
    out["S_5_knots_L1p_starts"] = [{"J": r["J"], "x": [float(v) for v in r["x"]]} for r in r5]
    log("  5-knot optimization done")

    # ---- S-pmp: 33 weekly nodes ---------------------------------------------------------------
    starts = {"zero": np.zeros(33), "S_slow_prestated_law": v_slow, "M4_schedule": np.interp(s33.tn, s5.tn, v_m4),
              "S_slow_dp (added start)": np.interp(s33.tn, td, ud)}
    runs = []
    for name, x0 in starts.items():
        a = optimize_fine(p, beta, s33, ub, x0, dt, maxiter=200)
        runs.append({"start": name, "method": "L-BFGS-B, adjoint gradient", **a})
        b = optimize_constrained(p, beta, s33, ub, x0, dt, maxiter=60)
        runs.append({"start": name, "method": "SLSQP, constrained form", **b})
        log(f"  33-node start {name}: L-BFGS-B J = {a['J']:.6f}, SLSQP J = {b['J']:.6f}")
    best = min(runs, key=lambda r: r["J"])
    sch["S_pmp_33_nodes_L1p"] = (s33.tn, best["x"])
    out["S_pmp_runs"] = [{k: ([float(v) for v in r[k]] if k == "x" else r[k]) for k in r} for r in runs]
    out["S_pmp_best"] = {"start": best["start"], "method": best["method"], "J": best["J"]}

    # ---- Pontryagin conditions at the best 33-node schedule -----------------------------------
    # The penalty w1 max(0, Cobb - 10)^2 acts as the terminal constraint Cobb(T) <= 10 deg: its multiplier
    # 2 w1 (Cobb(T) - 10) is not resolved numerically on the cliff of the cost, so the multiplier nu is taken
    # from the stationarity condition itself (least squares on the free nodes) and the residual is reported.
    xb = best["x"]
    c, gc, lamc, Huc, fw = adjoint_gradient(p, beta, s33, xb, dt, functional="cobb")
    _, gf, lamf, Huf, _ = adjoint_gradient(p, beta, s33, xb, dt, functional="fusion")
    gd = p["w3"] * s33.dose_gradient(xb, T)
    free = (xb > 1e-6) & (xb < ub - 1e-6)
    nu = float(-np.dot((gd + gf)[free], gc[free]) / np.dot(gc[free], gc[free]))
    res = gd + gf + nu * gc
    lam = nu * lamc + lamf
    Hu = nu * Huc + Huf
    u_pmp = hamiltonian_minimizer(p, beta, fw, lam, ub)
    wr = p["w3"] / T
    inner = (fw["t"] >= p["t_start_weeks"] + 1.0) & (fw["t"] <= T - 1.0)
    Jpen, gpen, *_ = adjoint_gradient(p, beta, s33, xb, dt)
    out["pontryagin_conditions_at_S_pmp"] = {
        "J": float(Jpen), "cobb_T_deg": float(c), "excess_over_10_deg": float(c - 10.0),
        "terminal_multiplier_nu_per_degree": nu,
        "multiplier_implied_by_penalty_2_w1_excess": float(2.0 * p["w1"] * max(0.0, c - 10.0)),
        "kkt_residual_relative_free_nodes": float(np.linalg.norm(res[free]) / np.linalg.norm(gd[free])),
        "kkt_residual_at_nodes_on_lower_bound": [float(v) for v in res[xb <= 1e-6]],
        "lower_bound_nodes_have_nonnegative_residual": bool(np.all(res[xb <= 1e-6] >= 0.0)),
        "n_free_nodes": int(free.sum()), "n_nodes_at_upper_bound": int(np.sum(xb >= ub - 1e-6)), "n_nodes_at_zero": int(np.sum(xb <= 1e-6)),
        "penalty_form_projected_gradient_max_abs": float(np.max(np.abs(np.where(free, gpen, np.where(xb <= 1e-6, np.minimum(gpen, 0.0), np.maximum(gpen, 0.0)))))),
        "max_abs_u_minus_argmin_H_weeks_9_to_39": float(np.max(np.abs(fw["u"] - u_pmp)[inner])),
        "mean_abs_u_minus_argmin_H_weeks_9_to_39": float(np.mean(np.abs(fw["u"] - u_pmp)[inner])),
        "abs_u_minus_argmin_H_at_T": float(abs(fw["u"][-1] - u_pmp[-1])),
        "min_d2H_du2_over_admissible_doses": hamiltonian_convexity(p, beta, fw, lam, ub), "running_cost_d2_du2": 2.0 * wr,
        "costate_E_at_weeks_8_12_16_24_32_40": [float(np.interp(w, fw["t"], lam[:, 0])) for w in (8, 12, 16, 24, 32, 40)],
        "costate_a0_at_weeks_8_12_16_24_32_40": [float(np.interp(w, fw["t"], lam[:, 1])) for w in (8, 12, 16, 24, 32, 40)],
        "minimum_condition": "u*(t) = argmin over [0, u_b] of (w3 / T_gest) u^2 + lambda(t) . f(x*(t), u, t); "
                             "lambda = nu lambda_cobb + lambda_fusion, d(lambda)/dt = -f_x^T lambda"}
    traj = {"t_weeks": fw["t"], "u_S_pmp": fw["u"], "u_argmin_H": u_pmp, "lambda_dot_f_u": Hu,
            **{f"lambda_{nm}": lam[:, k] for k, nm in enumerate(rr.STATE)}, "E": fw["X"][:, 0], "cobb_deg": rr.cobb_deg(fw["a"])}

    # ---- metrics and full-model evaluation ------------------------------------------------------
    rows, sched_rows = {}, []
    for name, (tn, v) in sch.items():
        uf = np.interp(fine_t, tn, v)
        m = schedule_metrics(p, fine_t, uf, ub)
        Jl, terms_l, fwl = cost(p, beta, Schedule(tn), v, 0.05)
        m["lumped_model_L1p"] = {"J": float(Jl), "cost_terms": terms_l, "cobb_T_deg": float(rr.cobb_deg(fwl["a"][-1])),
                                 "cobb_max_deg": float(rr.cobb_deg(fwl["a"]).max())}
        m["full_model_L0"] = run_in_full_model(p, cfg, beta, tn, v)
        rows[name] = m
        for w in range(int(p["t_start_weeks"]), int(T) + 1):
            sched_rows.append({"schedule": name, "week": float(w), "dose": float(np.interp(w, tn, v))})
    out["schedules"] = rows
    return out, traj, sched_rows
