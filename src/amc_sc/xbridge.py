"""Step M22: two-state, strain-dependent cross-bridge model (scheme of A. F. Huxley, 1957).

n(x, t) = fraction of cross-bridges attached at strain x (x in units of the stroke h), 1 - n detached:

    dn/dt - v dn/dx = a(t) f(x) (1 - n) - g(x) n
    f(x) = f1 x on 0 <= x <= 1, 0 elsewhere;      g(x) = g1 x for x >= 0,   g(x) = g2 for x < 0
    force per site  F = kappa h * integral x n dx      (v = shortening velocity in units of h per unit time)

Closed forms (derived here from the equations above; no constant is taken from the literature):

  lambda = f1 + g1,  F1 = f1 / lambda  (isometric attached fraction, "duty ratio in the working range")
  isometric steady state      n = F1 on [0, 1];           F0 = kappa h F1 / 2
  isometric rise from rest    n = F1 (1 - exp(-lambda x t));   F / F0 = 1 - R(lambda t)
  relaxation (a -> 0)         n = F1 exp(-g1 x t);             F / F0 = R(g1 t)
      R(z) = 2 int_0^1 x exp(-z x) dx = 2 [1 - exp(-z)(1 + z)] / z^2
  isometric turnover          J = int_0^1 f (1 - n) dx = f1 g1 / (2 lambda)
  steady shortening, phi = lambda / 2:
      on [0, 1]  -v n' = f1 x - lambda x n   =>  n = F1 [1 - exp((x^2 - 1) phi / v)]
      x < 0      -v n' = -g2 n               =>  n = n(0) exp(g2 x / v)
      P / P0 = 1 - (v/phi)(1 - exp(-phi/v)) [1 + (1/2)(lambda/g2)^2 (v/phi)]
  periodic rectangular activation (on T_on, off T_off): every strain bin is a two-state system with
      piecewise-constant rates; periodic state in closed form, cycle mean by Gauss-Legendre quadrature in x.

The rate constants are DIMENSIONLESS MODEL PARAMETERS; ratios mutant / wild type come from published
measurements (xb_chain.py).  Outputs are model predictions, not measurements.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import brentq

_GL_X, _GL_W = np.polynomial.legendre.leggauss(200)
_QX = 0.5 * (_GL_X + 1.0)          # nodes on [0, 1]
_QW = 0.5 * _GL_W


def R(z):
    """R(z) = 2 int_0^1 x exp(-z x) dx; series for small z (R(0) = 1)."""
    z = np.asarray(z, float)
    small = np.abs(z) < 1e-2
    zs = np.where(small, 1.0, z)
    big = 2.0 * (1.0 - np.exp(-zs) * (1.0 + zs)) / zs ** 2
    # R(z) = sum_k 2 (-z)^k / (k! (k + 2)); truncation error below 1e-18 for |z| < 1e-2
    ser = 1.0 - 2.0 * z / 3.0 + z ** 2 / 4.0 - z ** 3 / 15.0 + z ** 4 / 72.0 - z ** 5 / 420.0 + z ** 6 / 2880.0
    return np.where(small, ser, big)


HALF_TIME_CONSTANT = float(brentq(lambda z: float(R(z)) - 0.5, 0.1, 10.0, xtol=1e-14))   # R(c) = 1/2


def duty(f1, g1):
    return f1 / (f1 + g1)


def isometric_force(f1, g1, unitary=1.0):
    """F0 = kappa h F1 / 2 with kappa h = `unitary`."""
    return 0.5 * unitary * duty(f1, g1)


def isometric_turnover(f1, g1):
    """ATP turnover per site in the working range, J = f1 g1 / (2 lambda)."""
    return 0.5 * f1 * g1 / (f1 + g1)


def rise(t, f1, g1):
    """F(t) / F0 after activation is switched on at t = 0 from rest (isometric)."""
    return 1.0 - R((f1 + g1) * np.asarray(t, float))


def relax(t, g1):
    """F(t) / F0 after activation is switched off at t = 0 from the isometric steady state."""
    return R(g1 * np.asarray(t, float))


def half_rise_time(f1, g1):
    return HALF_TIME_CONSTANT / (f1 + g1)


def half_relaxation_time(g1):
    return HALF_TIME_CONSTANT / g1


def force_velocity(v, f1, g1, g2):
    """P / P0 at steady shortening velocity v >= 0 (units of h per unit time)."""
    v = np.asarray(v, float)
    lam = f1 + g1
    phi = 0.5 * lam
    vs = np.where(v > 0, v, 1.0)
    u = vs / phi
    out = 1.0 - u * (-np.expm1(-1.0 / u)) * (1.0 + 0.5 * (lam / g2) ** 2 * u)
    return np.where(v > 0, out, 1.0)


def v_max(f1, g1, g2):
    """Unloaded shortening velocity: root of the force-velocity relation."""
    lam = f1 + g1
    hi = lam
    while float(force_velocity(hi, f1, g1, g2)) > 0:
        hi *= 2.0
    return float(brentq(lambda v: float(force_velocity(v, f1, g1, g2)), 1e-9 * lam, hi, xtol=1e-15, rtol=1e-14))


def steady_shortening_distribution(x, v, f1, g1, g2):
    """Closed-form n(x) at steady shortening velocity v > 0."""
    x = np.asarray(x, float)
    lam = f1 + g1
    phi = 0.5 * lam
    F1 = f1 / lam
    n0 = F1 * (-np.expm1(-phi / v))
    mid = F1 * (-np.expm1((np.clip(x, 0.0, 1.0) ** 2 - 1.0) * phi / v))
    return np.where(x > 1.0, 0.0, np.where(x >= 0.0, mid, n0 * np.exp(g2 * np.minimum(x, 0.0) / v)))


def periodic_state(f1, g1, T_on, T_off, x=None):
    """Periodic state under rectangular activation, per strain bin x in [0, 1].

    Returns (x, w, n_end_on, n_end_off, n_mean): attached fraction at the end of the on and off phases and its
    cycle mean; w are quadrature weights for int_0^1 . dx."""
    x = _QX if x is None else np.asarray(x, float)
    lam = f1 + g1
    F1 = f1 / lam
    a_on = lam * x * T_on
    a_off = g1 * x * T_off
    A = np.exp(-a_on)
    B = np.exp(-a_off)
    den = -np.expm1(-(a_on + a_off))                       # 1 - A B
    den = np.where(den > 0, den, 1.0)
    n_on = F1 * (-np.expm1(-a_on)) / den                   # end of the on phase
    n_off = B * n_on                                       # end of the off phase = start of the on phase
    # mean over the on phase: F1 + (n_off - F1)(1 - A) / a_on ;  over the off phase: n_on (1 - B) / a_off
    r_on = np.where(a_on > 1e-12, -np.expm1(-a_on) / np.where(a_on > 1e-12, a_on, 1.0), 1.0)
    r_off = np.where(a_off > 1e-12, -np.expm1(-a_off) / np.where(a_off > 1e-12, a_off, 1.0), 1.0)
    mean_on = F1 + (n_off - F1) * r_on
    mean_off = n_on * r_off
    n_mean = (T_on * mean_on + T_off * mean_off) / (T_on + T_off)
    return x, (_QW if x is _QX else None), n_on, n_off, n_mean


def periodic_force(f1, g1, T_on, T_off, unitary=1.0):
    """Cycle-averaged, peak (end of on phase) and residual (end of off phase) force under periodic activation."""
    x, w, n_on, n_off, n_mean = periodic_state(f1, g1, T_on, T_off)
    return {"mean": float(unitary * np.sum(w * x * n_mean)), "peak": float(unitary * np.sum(w * x * n_on)),
            "residual": float(unitary * np.sum(w * x * n_off))}


# ---------------------------------------------------------------------------------------------------
# Numerical solver: two populations per strain bin, Strang splitting, exact reaction and exact advection
# ---------------------------------------------------------------------------------------------------


class HuxleySolver:
    """Finite-volume solver on cells of width dx = 1 / nx aligned with x = 0 and x = 1.

    State: att[i], det[i] (attached / detached fraction of the sites whose strain lies in cell i).
    Reaction: exact solution of the two-state system with the rates at the cell centre.
    Advection (shortening, v > 0): time step dx / v, every population is shifted by exactly one cell towards
    lower strain; unattached sites enter at the upper edge.  Strang splitting: half reaction at the old
    position, shift, half reaction at the new position (a discontinuity of the rates at a cell edge is
    crossed exactly at mid-step)."""

    def __init__(self, f1, g1, g2, nx=400, x_lo=-4.0, x_hi=1.5):
        self.f1, self.g1, self.g2 = float(f1), float(g1), float(g2)
        self.nx = int(nx)
        self.dx = 1.0 / self.nx
        n_lo = int(np.ceil(-x_lo * self.nx))
        n_hi = int(np.ceil(x_hi * self.nx))
        self.xc = (np.arange(-n_lo, n_hi) + 0.5) * self.dx
        self.f = np.where((self.xc > 0) & (self.xc < 1), self.f1 * self.xc, 0.0)
        self.g = np.where(self.xc > 0, self.g1 * self.xc, self.g2)
        self.att = np.zeros_like(self.xc)
        self.det = np.ones_like(self.xc)
        self.max_conservation_error = 0.0
        self.min_att, self.max_att = 0.0, 0.0

    def react(self, dt, a=1.0):
        F, G = a * self.f, self.g
        k = F + G
        ks = np.where(k > 0, k, 1.0)
        s = self.att + self.det
        e = np.exp(-k * dt)
        att_inf = np.where(k > 0, s * F / ks, self.att)
        det_inf = np.where(k > 0, s * G / ks, self.det)
        self.att = att_inf + (self.att - att_inf) * e
        self.det = det_inf + (self.det - det_inf) * e
        self._check()

    def shift(self):
        self.att[:-1] = self.att[1:]
        self.det[:-1] = self.det[1:]
        self.att[-1], self.det[-1] = 0.0, 1.0

    def _check(self):
        self.max_conservation_error = max(self.max_conservation_error, float(np.abs(self.att + self.det - 1.0).max()))
        self.min_att = min(self.min_att, float(self.att.min()))
        self.max_att = max(self.max_att, float(self.att.max()))

    def force(self, unitary=1.0):
        return float(unitary * np.sum(self.xc * self.att) * self.dx)

    def turnover(self, a=1.0):
        return float(np.sum(a * self.f * self.det) * self.dx)

    def step_isometric(self, dt, a=1.0):
        self.react(dt, a)

    def step_shortening(self, a=1.0):
        """One step of length dx / v at shortening velocity v (set by the caller through self.v)."""
        dt = self.dx / self.v
        self.react(0.5 * dt, a)
        self.shift()
        self.react(0.5 * dt, a)
        return dt

    def run_isometric(self, times, a=1.0):
        """Force at the given increasing times under constant activation a (from the current state)."""
        out, t = [], 0.0
        for tk in times:
            self.step_isometric(tk - t, a)
            t = tk
            out.append(self.force())
        return np.array(out)

    def run_shortening(self, v, t_end=None, a=1.0):
        """March at constant shortening velocity v to t_end (default: 1.05 transits of the grid, after which every site has entered at the upper edge); returns force."""
        self.v = float(v)
        span = self.xc[-1] - self.xc[0]
        t_end = 1.05 * span / self.v if t_end is None else t_end
        for _ in range(int(np.ceil(t_end * self.v / self.dx))):
            self.step_shortening(a)
        return self.force()


def steady_shortening_sweep(v, f1, g1, g2, nx=400, x_lo=None):
    """Steady state of the HuxleySolver scheme at shortening velocity v, obtained by following one site along its
    characteristic from the upper edge downwards (one pass over the cells instead of time marching: the steady
    state of the scheme is the fixed point of `step_shortening`, i.e. every cell holds the state of a site that
    entered unattached at the top and received half a reaction step in each cell it left and in each cell it
    entered).  Returns the solver object holding that state."""
    x_lo = -max(20.0 * v / g2, 2.0 / nx) if x_lo is None else x_lo
    s = HuxleySolver(f1, g1, g2, nx=nx, x_lo=x_lo, x_hi=1.0 + 2.0 / nx)
    dt = s.dx / v
    k = s.f + s.g
    e = np.exp(-0.5 * k * dt)
    inf = np.where(k > 0, s.f / np.where(k > 0, k, 1.0), 0.0)
    keep = k > 0
    att, det = 0.0, 1.0
    n_cells = len(s.xc)
    A = np.empty(n_cells)
    D = np.empty(n_cells)
    # a site enters the top cell unattached at the moment of a shift and then receives the second half step there
    for i in range(n_cells - 1, -1, -1):
        tot = att + det
        if keep[i]:
            a_inf, d_inf = tot * inf[i], tot * (1.0 - inf[i])
            att, det = a_inf + (att - a_inf) * e[i], d_inf + (det - d_inf) * e[i]     # half step after arriving in cell i
        A[i], D[i] = att, det                                                           # state stored at the end of a step
        tot = att + det
        if keep[i]:
            a_inf, d_inf = tot * inf[i], tot * (1.0 - inf[i])
            att, det = a_inf + (att - a_inf) * e[i], d_inf + (det - d_inf) * e[i]     # half step before leaving cell i
    s.att, s.det, s.v = A, D, float(v)
    s._check()
    return s


def numeric_force_velocity(v, f1, g1, g2, nx=400):
    """P / P0 of the numerical scheme at steady shortening (lower edge of the grid where n < exp(-20))."""
    s = steady_shortening_sweep(v, f1, g1, g2, nx=nx)
    return s.force() / isometric_force(f1, g1), s


def periodic_force_bruteforce(f1, g1, T_on, T_off, m=400, n_doublings=60):
    """Cycle-averaged force WITHOUT the closed-form periodic state: the one-cycle map of every strain bin is built
    by time stepping (m sub-steps per phase) from n = 0 and n = 1 (the map is affine, n -> c + q n), composed with
    itself n_doublings times (2^n_doublings cycles), and the cycle mean is integrated by stepping from that state."""
    x, w = _QX, _QW
    lam = f1 + g1
    F1 = f1 / lam
    phases = ((T_on, lam * x, F1), (T_off, g1 * x, 0.0))

    def cycle(n, accumulate=False):
        acc = np.zeros_like(x)
        for T, rate, target in phases:
            dt = T / m
            e = np.exp(-rate * dt)
            for _ in range(m):
                acc += target * dt + (n - target) * (-np.expm1(-rate * dt)) / rate
                n = target + (n - target) * e
        return (n, acc) if accumulate else n

    c = cycle(np.zeros_like(x))
    q = cycle(np.ones_like(x)) - c
    for _ in range(n_doublings):
        c, q = c * (1.0 + q), q * q
    _, acc = cycle(c, accumulate=True)
    return float(np.sum(w * x * acc / (T_on + T_off)))


# ---------------------------------------------------------------------------------------------------
# Parameter solution: measured ratios -> (f1m, g1m) in units of lambda_w = 1
# ---------------------------------------------------------------------------------------------------


class Infeasible(ValueError):
    """The measured ratios are incompatible with the scheme at this wild-type duty ratio."""


def wild_type(F1w):
    if not 0.0 < F1w < 1.0:
        raise ValueError("F1w must lie in (0, 1)")
    return float(F1w), float(1.0 - F1w)


def solve_case_A(phi_g, phi_J, F1w):
    """Detachment ratio and cycle-flux ratio given.  g1m = phi_g g1w; f1m from J_m = phi_J J_w."""
    f1w, g1w = wild_type(F1w)
    g1m = phi_g * g1w
    Jm2 = phi_J * f1w * g1w                    # 2 J_m (lambda_w = 1)
    if not g1m > Jm2:
        raise Infeasible(f"phi_J F1w = {phi_J * F1w:.4g} >= phi_g = {phi_g:.4g}: flux exceeds the detachment rate")
    return Jm2 * g1m / (g1m - Jm2), g1m


def solve_case_B(phi_g, phi_lambda, F1w):
    """Detachment ratio and rate-of-force-development ratio given.  f1m = phi_lambda - g1m."""
    f1w, g1w = wild_type(F1w)
    g1m = phi_g * g1w
    f1m = phi_lambda - g1m
    if not f1m > 0:
        raise Infeasible(f"phi_lambda = {phi_lambda:.4g} <= g1m = {g1m:.4g}")
    return f1m, g1m


def solve_case_D(phi_g, F1w):
    """Only a detachment ratio: attachment unchanged (flagged by the caller)."""
    f1w, g1w = wild_type(F1w)
    return f1w, phi_g * g1w


def solve_case_J_only(phi_J, F1w):
    """Only a flux ratio: the two bounding hypotheses {only f1 changes, only g1 changes}.

    Returns {"f_only": (f1m, g1m) or None, "g_only": (f1m, g1m) or None} (None = infeasible)."""
    f1w, g1w = wild_type(F1w)
    Jm2 = phi_J * f1w * g1w
    out = {"f_only": None, "g_only": None}
    if g1w > Jm2:
        out["f_only"] = (Jm2 * g1w / (g1w - Jm2), g1w)
    if f1w > Jm2:
        out["g_only"] = (f1w, Jm2 * f1w / (f1w - Jm2))
    return out


def ratios_from_parameters(f1m, g1m, F1w):
    """Inverse map (round trip): (phi_g, phi_J, phi_lambda, phi_F)."""
    f1w, g1w = wild_type(F1w)
    return {"phi_g": g1m / g1w, "phi_J": isometric_turnover(f1m, g1m) / isometric_turnover(f1w, g1w),
            "phi_lambda": f1m + g1m, "phi_F": duty(f1m, g1m) / F1w}
