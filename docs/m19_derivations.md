# M19 derivations: amplitude equations, rate-induced tipping, Pontryagin conditions, stochastic rod

All quantities are dimensionless as in M4 (length / L, stiffness / EI_WT, load number Pi = P / pi^2).
**Every parameter is a modelling assumption of M4 (`configs/m4_rod_params.yaml`), not fitted to data; every
result below is a statement about that model.** Symbols: E stiffness relative to the age-matched wild type;
kbar foundation number; s0 force-length parameter; h moment arm; Pi_delta asymmetry; Pi(t) = Pi_pass + Pi_F k(t)
axial load with onset ramp k(t) = 1 - exp(-(t - t0)/tau_k); M = Hill(Pi_M_WT Pi_F k / Pi_F_WT, n_P)
mechanotransduction; H, V Hif3a and Vegf; a0 intrinsic-curvature amplitude; phi fusion indicator.

## 1. Amplitude equation of the rod (level L1)

Planar inextensible rod, tangent angle theta(s), pinned ends, chord-directed load P ell(Delta) with the
force-length factor ell = 1 - Delta/s0 and shortening Delta = int (1 - cos theta) ds, Winkler foundation
k = pi^4 kbar E_f, intrinsic curvature theta0', muscle couple c(s) = h(s) P Pi_delta acting in parallel with the
elastic moment (m = E (theta' - theta0') + ell c). The load is conservative (work P (Delta - Delta^2/(2 s0))).
One Ritz mode theta = a cos(pi s), theta0 = a0 cos(pi s), lateral deflection w = int sin(theta):

    V(a) = (pi^2/4) { E_b (a - a0)^2 + kbar E_f (a^2 - a^4/4) - Pi [a^2 - a^4 (1/16 + 1/(8 s0))] } - 2 pi^2 h Pi Pi_delta a + O(a^6)

with E_b = 2 int E sin^2(pi s) ds (bending weight of the mode; exact for this ansatz because the bending energy
is quadratic in the curvature) and E_f = mean E (the M4 foundation follows the mean stiffness). dV/da = 0 gives

    [E_b + kbar E_f - Pi] a + [Pi (1/8 + 1/(4 s0)) - kbar E_f / 2] a^3 = E_b a0 + q,      q = 4 h Pi Pi_delta.     (A)

Approximations: (i) one mode; (ii) truncation at a^3; (iii) the cranio-caudal gradient of h is odd about s = 1/2
and has no projection on mode 1; (iv) the attenuation of q is of higher order and dropped; (v) the static
response of the higher odd modes to the couple (about 0.1 degree of Cobb angle) is dropped.
Checks: for a0 = 0, E = 1, (A) gives Pi = (1 + kbar) + C a^2 with C = (1 - 3 kbar)/8 + (1 + kbar)/(4 s0), the
post-buckling coefficient derived and verified numerically in M4. Against the full rod at frozen stiffness the
Cobb angle 2a agrees within 2 % from 8 to 50 degrees and within 0.2 degree below 8 degrees (test
`test_amplitude_equation_matches_full_rod_statics`).
Readouts used by the kinetics: curvature pi a sin(pi s); elastic moment E pi |a - a0| sin(pi s); axial force
pi^2 Pi (1 - a^2/(4 s0)); Cobb = 2 |a|.

Hueter-Volkmann law (M4): tau_HV dkappa0/dt = eta kappa - (eta + gamma_0) kappa0, pointwise and linear, so the
sine shape is preserved exactly:

    da0/dt = r_HV (f_r a - a0),     r_HV = (eta + gamma_0)/tau_HV,   f_r = eta/(eta + gamma_0).                (B)

Linearizing (A) with (B): da0/dt = sigma(t) a0 + forcing, sigma = r_HV (Pi - c_g E)/(E (1 + kbar) - Pi),
c_g = gamma_0/(gamma_0 + eta) + kbar. This is the growth instability of M4 (threshold c_g E, below the Euler
value (1 + kbar) E).

## 2. Lumped amplitude equations (level L1')

The M4 kinetics are kept as they are, with one closure: Hif3a and Vegf are **well mixed** along the rod. Reason:
their diffusion length in units of the current rod length is ell_H L(T)/L(t), which exceeds 0.16 before week 24,
so the first non-uniform symmetric mode of the Hif3a field is damped by a factor 1/(1 + (2 pi ell)^2) < 0.5
during the weeks in which the outcome is decided. Then V and E are uniform, E_b = E_f = E, and

    dE/dt   = k_ecm M V/(K_V + V) (E_max - E) - gamma_deg (1 - M)(E - E_min)
    da0/dt  = r_HV (f_r a - a0)
    dH/dt   = gamma_H [ < Hill(sigma(s)/K_sigma, m_H) >_s + H_basal - H ],   sigma(s) = Pi ell + c_bend E pi |a - a0| sin(pi s)
    dV/dt   = gamma_V [ 1/(1 + (H/K_H)^m_V) - V ]
    dphi/dt = k_fuse S(pi|a|) S(V) (1 - phi)                (midspan curvature, lumped V)
    a from (A) with E_b = E_f = E.                                                                              (C)

Two other closures (sin^2-weighted and midspan Hif3a source) were tried against L1 at the M4 baseline and
rejected: they overestimate Hif3a and tip at Pi_F = 1.70, where L0 and L1 recover (CHANGELOG_m19, section 1.1).
Late in gestation the diffusion length falls to 0.05 and the closure degrades; the thresholds are decided earlier.

## 3. Rate-induced tipping

Mechanism (seen in L0, reproduced by L1 and L1'). Inside the steady-state corridor the straight column is
stable once the stiffness has adapted (Pi_pass + Pi_F < c_g E_ss(Pi_F)). The stiffness starts at E = 1 and adapts
in tau_E = 1/(a + b), a = k_ecm M/(K_V + 1), b = gamma_deg (1 - M) (about 8 weeks), while the load arrives in
tau_k. If the load is above c_g E(t) for long enough, the amplitude grows, the bending stress induces Hif3a,
Vegf falls, the synthesis term of the stiffness law falls, and the column settles in a bent state with low Vegf:
a second attractor of the same equations at the same final load. The upper edge of the corridor is the boundary
between the basins, reached or not during the transient. This is rate-induced tipping: the final parameters
are those of a stable straight state.

Slow-adaptation limit (level L2). Let epsilon = tau_fast/tau_E with tau_fast = max(1/r_HV, 1/gamma_H, 1/gamma_V).
For epsilon -> 0 the three fast variables are slaved:

    a0 = f_r a,   so (A) becomes [E c_g - Pi] a + A3 a^3 = q                       (imperfect pitchfork at Pi = c_g E)
    H = < Hill(sigma/K_sigma) >,  sigma = Pi ell + c_bend E pi a (1 - f_r) sin(pi s),     V = 1/(1 + (H/K_H)^m_V)

and one equation remains,

    dE/dt = F(E; k(t)) = k_ecm M(k) V(E, k)/(K_V + V(E, k)) (E_max - E) - gamma_deg (1 - M(k))(E - E_min).      (D)

At a frozen final load F(E; 1) has, for Pi_F between about 1.60 and 2.02 with the M4 values, three zeros: the
bent state, the straight state and between them the separatrix E_u(Pi_F) (unstable). In the rescaled time
theta = t/tau_E equation (D) depends on the onset only through rho = tau_k/tau_E, so the critical curve
Pi_c(rho), equivalently the critical ratio rho_c(Pi_F) and the critical onset rate 1/(rho_c tau_E), is a property
of the scalar equation alone and does not depend on epsilon. **Asymptotic prediction: the column tips iff the
solution of (D) started at E = 1 ends on the bent side of the separatrix.** It is evaluated by integrating (D)
(one scalar ODE; `rod_tipping.simulate_slow`) with the same criterion as the full model.

Explicit small-ratio expansion. For rho << 1 the ramp is an inner layer of width tau_k in which the stiffness
changes by O(tau_k); matching to the frozen-load problem gives the effective initial stiffness
E_0 + tau_k I(Pi_F), I = int_0^inf [F(E_0; k(x)) - F(E_0; 1)] dx with k(x) = 1 - e^-x, and the edge is the root of

    E_u(Pi_F) = E_0 + tau_k I(Pi_F),      Pi_c(0) = root of E_u(Pi_F) = E_0  (= 1.606 for the M4 values).         (E)

With the M4 values I < 0: during the ramp mechanotransduction is still low and the stiffness loses more by
disuse than it gains, so to first order a slower onset *lowers* the edge slightly. The protective effect of a
slow onset found in M4 is not a first-order effect: it appears for rho of order one, when the stiffness has
time to rise while the load is still below the moving separatrix. Formula (E) is therefore valid only for
rho below about 0.15 (reported in the result table as `value_small_ratio_formula`, not gated). Two consequences
of (D): the edge is not monotone in the rise time (minimum near tau_k of 2 weeks), and for tau_k -> infinity
every force fails, because the stiffness decays towards E_min before mechanotransduction is established.

Order of the error. The slaved variables lag by O(epsilon), and near Pi = c_g E the amplitude relaxes at the rate
r_HV (1 - f_r E/(A1 + 3 A3 a^2)) -> 0 (critical slowing down), so the convergence to (D) is slower than first
order at moderate epsilon; measured ratios of successive errors under halving of epsilon are 1.6, 1.7, 1.8, 1.9
in the lumped model (s = 1 ... 16). Stated regime of validity: epsilon <= 0.07. The M4 baseline has
epsilon about 0.25 and lies outside; there the lag gives the stiffness a head start and the true edge is higher
than (D) predicts.

## 4. Pontryagin necessary conditions for the inhibitor schedule (M4 benchmark (a))

State x = (E, a0, H, V, phi), dx/dt = f(x, u, t) given by (C) with delivered force beta (1 - u) k(t) in both the
load and M; control 0 <= u <= u_b. Cost J = w1 max(0, Cobb(T) - 10)^2 + w2 phi(T) + (w3/T_gest) int u^2 dt.

    Hamiltonian          H(x, u, lambda, t) = (w3/T_gest) u^2 + lambda . f(x, u, t)
    costate              dlambda/dt = - f_x^T lambda
    transversality       lambda(T) = dPhi/dx(T),  Phi = w1 max(0, Cobb - 10)^2 + w2 phi
    minimum condition    u*(t) = argmin over [0, u_b] of H;  where H is locally quadratic in u,
                         u* = clip( - T_gest lambda . f_u / (2 w3), 0, u_b ).

Consequences.
1. **No singular arc.** A singular arc needs H linear in u on an interval; H contains u^2 and a nonlinear
   lambda . f(u).
2. **Not bang-bang.** A bang-bang control needs the minimizer of H on the upper bound; the dose that returns the
   force to the corridor is far below u_b = 0.815, and the minimizer is interior on the treated arc.
   H is *not* convex in u on the whole interval (lambda_E < 0 multiplies a stiffness drift that collapses beyond
   the separatrix force), but the global minimizer is interior and unique at the sampled times.
3. **Terminal condition is a constraint in effect.** The uncontrolled column tips, and Cobb(T) rises from below
   10 degrees to several tens of degrees across the basin boundary. The penalty is zero below 10 degrees and
   steep above, so the optimum sits at Cobb(T) = 10 + excess with a tiny excess: the multiplier
   nu = 2 w1 excess of the equivalent constraint Cobb(T) <= 10 is finite while excess -> 0. Numerically nu is
   taken from the stationarity condition (least squares over the free nodes) and lambda = nu lambda_cobb +
   lambda_fusion; the residual is reported.
4. **Front loading.** u*(t) is proportional to -lambda . f_u, the sensitivity of the terminal curve to the force at
   time t. The costate of the stiffness is negative and largest in magnitude in the first weeks and decays towards
   term (a unit of stiffness gained early protects for the rest of gestation), and f_u acts through the load
   only when k(t) > 0. Hence: no dose at onset (u = 0 while the load is still below the tipping load, a bound
   arc), a peak when the ramp completes, then a monotone taper as the stiffness matures.
5. **Dose at week 8 is wasted or harmful.** f depends on u only through beta (1 - u) k(t) and k(t0) = 0, so the
   dose at t0 has no effect; in the first week it lowers M and with it the stiffness. The M4 parametrization
   (5 knots, first knot at week 8) cannot represent this arc.
6. **Terminal spike (ill-posedness of the literal cost).** Cobb(T) is evaluated under the load delivered at T, and
   the elastic part of the amplitude follows the load instantaneously. A dose pulse at T therefore lowers the
   terminal curve at a cost proportional to its duration. In the scalar slow problem, where a0 is slaved, the
   optimum of the literal cost is "no treatment, pulse at T" with J -> 0 as the step -> 0
   (`literal_cost_slow_problem_terminal_spike`). In L1' and L0 the fusion term and the intrinsic curvature limit
   this, and a piecewise-linear schedule with 8-week knots cannot form a pulse. The cost as written is not well
   posed in continuous time; a curve judged under the undosed load removes the degeneracy.

Slow-limit schedules. (i) The pre-stated law u = max(0, 1 - F_sep(E)/(Pi_F_WT beta k)) keeps the column on the
separatrix, where F = 0 by definition: the stiffness never matures and the dose never tapers. It is feasible
but not optimal (reported as pre-stated). (ii) The optimum of the scalar problem (D) with the undosed-terminal
convention, by dynamic programming on a stiffness grid, keeps the force slightly below the separatrix force so
that the stiffness grows, and tapers as E approaches E_u(Pi_F,nominal).

Discretization. RK4 with step 0.1 week; costates = exact discrete adjoint of the scheme with central-difference
Jacobians; nodal gradient of J verified against central finite differences.

## 5. Stochastic rod

Noise is a stationary Ornstein-Uhlenbeck process xi(t), unit variance, correlation time tau_c (exact AR(1) update
on the time grid; coloured noise, so no Ito/Stratonovich ambiguity). A: delivered force multiplied by
max(0, 1 + sigma_F xi); B: Pi_delta -> Pi_delta_WT + sigma_delta xi. Penetrance = P(Cobb(T) >= 10 degrees).

(i) Frozen limit tau_c -> infinity (exact). Each column has a constant factor, i.e. another nominal force, so
penetrance = P(Pi_F max(0, 1 + sigma_F xi) outside [Pi_lo, Pi_hi]) = Phi((Pi_lo/Pi_F - 1)/sigma_F) +
1 - Phi((Pi_hi/Pi_F - 1)/sigma_F) with the deterministic corridor edges of L1'.

(ii) Gaussian (linear-response) approximation for B. Linearize (A) about the straight column and let the
stiffness follow its deterministic path with V = 1: a = (E a0 + q)/A1, A1 = E (1 + kbar) - Pi, and
da0/dt = -alpha a0 + b (Pi_delta + sigma xi), alpha = r_HV (1 - f_r E/A1), b = r_HV f_r 4 h Pi/A1. With
C = Cov(a0, xi), P = Var(a0): dm/dt = -alpha m + b Pi_delta, dC/dt = -(alpha + 1/tau_c) C + b sigma,
dP/dt = -2 alpha P + 2 b sigma C. a(T) is Gaussian and the penetrance is the two-sided tail beyond 5 degrees.
Stated range: A1 > 0 and alpha > 0 throughout (the column never enters the growth-unstable window).

(iii) Time-averaging heuristic for A: frozen-limit formula with sigma_eff = sigma_F sqrt(v(T_w/tau_c)),
v(x) = (2/x)(1 - (1 - e^-x)/x), window T_w = tau_E at the edge. A heuristic; its error is reported.

(iv) Kramers-type escape. In the scalar slow model with the force noise treated as fast,
dE = Fbar(E) dt + sqrt(2 D(E)) dW, Fbar = E_xi F, D = tau_c Var_xi F, and the escape rate from the straight state
over the separatrix is 1/(2 tau), tau being the exact one-dimensional mean first-passage time to the separatrix
(a path that reaches it crosses with probability 1/2; Kramers' formula is the saddle-point limit). The estimate
exists only if the noise-averaged drift is still bistable.
