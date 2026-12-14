# CHANGELOG_m19 — Step M19: mathematics of the rod (rate-induced tipping, Pontryagin, stochastic rod)

**This is a modelling step.** Every parameter is a dimensionless modelling assumption of M4
(`configs/m4_rod_params.yaml`); nothing is fitted to data; every output is a prediction conditional on those
assumptions, not a measurement. No p-value is produced. No empirical primary test exists:
`results/m19/m19_primary_test.json` records outcome "not assessable", reason "modelling step: verification gates only".

No gene-level table is used: no predictor or outcome table is merged (rule R1 has no object here), AMC-only genes are
not used as negatives, and no cell-type specificity score is touched (rule R2 not engaged).
Raw caches extracted: **none** (parts 1-3 not extracted; the step uses no downloaded data). Packages added: none.
Environment: conda env `amcsc` unchanged.

## 1. DESIGN (fixed before any full-model threshold on the grid of 1.4 was computed)

design_logged_utc: **2026-11-30T14:09:15Z**

### 1.1 What had been seen when this design was written (full disclosure)

- `CHANGELOG_m4.md` and `results/m4/` as delivered, including the wild-type upper edge of the corridor for three
  onset time constants (tau_kick = 1, 8, 16 weeks: Pi_max = 1.706, 1.853, 2.155 under the M4 homeostatic rule) and
  the M4 optimized inhibitor schedule (knots 0.150, 0.196, 0.075, 0.054, 0.014).
- Three full-model (L0) runs at the M4 baseline (tau_kick = 1 week, unchanged parameters) at Pi_F = 1.70, 1.72, 2.00,
  to see the mechanism: time series of Cobb angle, stiffness, Hif3a, Vegf.
- A static building-block check of the cubic amplitude equation against the full rod at frozen stiffness (Cobb angle
  against load, 11 loads; agreement within 1 % from 4 to 50 degrees). This is not a threshold.
- Trajectories of the reduced models L1 and L1' against the three L0 runs above at Pi_F = 1.70 and 1.72. The choice
  of the lumping closure for Hif3a (well-mixed spatial mean instead of a sin^2-weighted or midspan value) was made
  from this comparison and from the diffusion length (>= 0.16 L before week 24).
- Thresholds of the REDUCED models only (L1' for s = 1, 2, 4, 8, 16 and the slow equation L2, tau_kick = 0.25 ... 16).
  At s = 1 the lumped model gave 1.707, 1.857, 2.162 for tau_kick = 1, 8, 16, i.e. close to the three M4 values above.
  The L2 - L1' differences seen: about 0.15 (s = 1), 0.095 (s = 2), 0.055 (s = 4), 0.03 (s = 8), 0.016 (s = 16) in
  Pi_F for tau_kick <= 4 weeks, smaller at 16 weeks. The tolerance in 1.5 is set from these numbers.
- NOT computed before this design: any full-model (L0) or L1 threshold at s > 1 or at tau_kick other than 1, 8, 16;
  any critical rise time; any optimal-control result on a reduced model; any stochastic penetrance beyond two timing
  calls (4000 paths at Pi_F = 1.0 and 1.6, force noise 0.1).

### 1.2 Question

(1) Can the upper edge of the stability corridor, which M4 found to be set by the force-onset transient, be derived
from amplitude equations, and how does the critical onset rate depend on the ratio of the force rise time to the
stiffness adaptation time? (2) What structure do Pontryagin's necessary conditions impose on the inhibitor schedule
of M4 benchmark (a), and does the M4 numerical schedule have it? (3) With noise, what penetrance curve (probability of
a curve at term as a function of muscle force) does the model predict?

### 1.3 Model hierarchy and approximations (definitions; derivation in docs/m19_derivations.md)

- **L0** full model of M4: `rod_kinetics.simulate`, unchanged.
- **L1** "A-field": the Kirchhoff rod solve is replaced by the single-mode cubic amplitude equation
  [E_b + kbar E_f - Pi] a + [Pi (1/8 + 1/(4 s0)) - kbar E_f / 2] a^3 = E_b a0 + 4 h Pi Pi_delta,
  theta(s) = a cos(pi s), Cobb = 2a, E_b = 2 int E sin^2, E_f = mean E; the M4 kinetics code runs unchanged on fields.
  Approximations: one Ritz mode; expansion to a^3; couple gradient dropped (no mode-1 projection); axial force
  -N_3 = pi^2 Pi (1 - a^2/(4 s0)) uniform; elastic moment E pi |a - a0| sin(pi s).
- **L1'** "A-ODE" (the lowest-order amplitude equations): five ODEs for E, a0, H, V, phi plus the algebraic amplitude
  equation; closure: Hif3a source = spatial mean of the Hill function of the stress profile (well-mixed), E, V
  uniform, fusion indicator evaluated with the midspan curvature pi |a| and the lumped V.
- **L2** slow-adaptation asymptotics: a0, H, V slaved (epsilon = tau_fast / tau_E -> 0); one scalar equation
  dE/dt = F(E; k(t)), k = 1 - exp(-(t - t0)/tau_k). Prediction = threshold of this scalar equation (integrated to
  term, same criterion). Its explicit small-ratio expansion Pi_c = Pi_c0 + tau_k I / (dE_u/dPi_F) is reported as a
  secondary formula with its own (narrow) range.
- Definitions: tau_E(Pi_F) = 1 / (a + b) of the stiffness law at full activation and V = 1; tau_fast = max(tau_HV /
  (eta + gamma_0), 1/gamma_H, 1/gamma_V); epsilon = tau_fast / tau_E; rho = tau_k / tau_E.
- **Tipping criterion (all levels, parts 1 and 3): Cobb(T_gest) >= 10 degrees** (the curve threshold of the M4 regime
  rules). The fusion indicator is recorded but not part of the criterion (M4's homeostatic rule also requires max
  fusion < 0.05; a grid point at which the two rules give different brackets is flagged).

### 1.4 Grid for part 1 (fixed)

- Scale-separation factor s in {1, 2, 4, 8}: the three fast processes are accelerated by s (tau_HV / s, gamma_H * s,
  gamma_V * s; diffusion lengths unchanged), all other parameters as in M4; time step 0.25 / s weeks, N_s = 60.
  s = 1 is the M4 model itself.
- Force rise time tau_k in {0.5, 1, 2, 4, 8, 16} weeks. 24 grid points.
- Quantity A (threshold): Pi_c(s, tau_k) = upper edge in Pi_F of the interval with Cobb(T) < 10 deg: scan
  Pi_F = 1.0, 1.1, ..., 3.0, first scan point with a curve after one without, bisection to 0.002. Computed for L0,
  L1, L1' and L2 (L2 does not depend on s).
- Quantity B (critical rise time and rate): for Pi_F in {1.8, 1.9, 2.0, 2.1} and s in {1, 4, 8}: tau_c = the rise time
  below which the column tips, by bisection in tau_k on [2, 20] weeks to 0.05 week (requires a curve at 2 and none at
  20 weeks; otherwise "not bracketed"). Critical rate = 1 / tau_c; critical ratio rho_c = tau_c / tau_E(Pi_F).
  Computed for L0, L1' and L2.
- Time-step check of the numerical thresholds: L0 at (s = 1, tau_k = 1) and (s = 4, tau_k = 4) with the time step
  halved; reported.

### 1.5 GATE tolerances and regime of validity (fixed here; not to be widened)

- **Regime of validity of the asymptotic prediction L2: epsilon <= 0.07** (with tau_fast = 2 / s weeks and
  tau_E about 8 weeks this is s in {4, 8}; s in {1, 2} are outside, including the M4 baseline, epsilon about 0.25).
- **G1 (asymptotic vs full numerical, quantity A):** |Pi_c(L2) - Pi_c(L0)| / Pi_c(L0) <= **0.05** at every grid point
  inside the regime (12 points). Budget: 3.4 % asymptotic truncation seen inside the reduced model at s = 4 plus an
  allowance of 1.6 % for the reduction L1' -> L0, which had not been seen at s > 1.
- **G2 (asymptotic vs full numerical, quantity B):** |tau_c(L2) - tau_c(L0)| / tau_c(L0) <= **0.15** for the bracketed
  cases inside the regime (s in {4, 8}; up to 8 cases).
- **G3 (reduction vs full numerical):** |Pi_c(L1') - Pi_c(L0)| / Pi_c(L0) <= **0.02** at all 24 grid points (the
  amplitude equations themselves, no asymptotics; valid at the M4 baseline too).
- Outside the regime (s = 1, 2) the L2 discrepancy is reported, not gated. Expected from the reduced model: about 9 %
  (s = 1) and 6 % (s = 2), L2 below L0.
- Grid points whose L0 value was known beforehand (s = 1; tau_k = 1, 8, 16) are flagged `seen_before_design`; G3 is
  reported with and without them.
- If G1, G2 or G3 fails, the failure is reported and the gate test fails; tolerances and regime stay as written.

### 1.6 Part 2, optimal control (definitions fixed)

- Problem: M4 benchmark (a) exactly: genotype beta = 2 (MYH3-type), control u(t) in [0, u_b], u_b = min(u_max,
  1 - Pi_min / (Pi_F_WT beta)) with Pi_min = 0.370 read from results/m4; cost
  J = w1 max(0, Cobb(T) - 10)^2 + w2 int phi(s, T) ds + w3 int u^2 d(t / T_gest), weights from the configuration.
- Analysis on L1' (M4 baseline parameters): Pontryagin conditions (Hamiltonian, costate equations, transversality,
  minimum condition); costates by backward integration of the adjoint of the discrete scheme.
  Mathematical check (gate): adjoint gradient of J against central finite differences at a fixed non-optimal schedule
  (u = 0.3 at all nodes), relative error <= 1e-3 on the nodes with a non-negligible gradient.
- Semi-analytic schedules: (S-slow) the slow-limit law u(t) = max(0, 1 - F_sep(E(t)) / (Pi_F_WT beta k(t))), F_sep =
  inverse of the separatrix E_u; (S-pmp) minimizer of J on L1' over piecewise-linear schedules with 33 weekly nodes
  (start points: zero, S-slow, the M4 schedule; SLSQP on the equivalent constrained form and L-BFGS-B on J, best J
  kept); (S-5) minimizer on L1' with the M4 parametrization (5 knots, same optimizer as M4, same 5 starts).
- Comparison metrics for every schedule and for the M4 numerical schedule: knot values at weeks 8, 16, 24, 32, 40;
  peak dose and its week; int u^2 d(t/T_gest); share of int u^2 before week 16 and before week 24; time centroid of
  u^2; fraction of the time at a bound (0 or u_b); Cobb(T), fusion and J when the schedule is run in **L0**.
  Labels: "front-loaded" = more than half of int u^2 before week 24 (midpoint); "bang-bang" = more than 90 % of the
  time at u_b or 0 with at least 5 % at u_b; "singular arc" = an interval on which dH/du vanishes identically in u
  (H linear in u). No acceptance threshold: agreement and differences are reported.

### 1.7 Part 3, stochastic rod (definitions fixed)

- Model: L1' at the M4 baseline, wild-type genotype with nominal force Pi_F (beta = Pi_F / Pi_F_WT); the M4 time
  stepping (Heun with exponential updates), time step 0.25 week.
- Noise A (primary), **multiplicative on the delivered active force**: f_act(t) -> f_act(t) max(0, 1 + sigma_F xi(t)),
  xi = stationary Ornstein-Uhlenbeck process, unit variance, correlation time tau_c = 1 week (exact AR(1) update);
  it enters load and mechanotransduction together, as a dose does. sigma_F in {0.05, 0.1, 0.2, 0.3}.
- Noise B, **additive on the asymmetry**: Pi_delta(t) = Pi_delta_WT + sigma_delta xi(t), same process;
  sigma_delta in {0.01, 0.02, 0.05, 0.1}.
- Penetrance(Pi_F) = P(Cobb(T) >= 10 deg); also P(max_t Cobb >= 10 deg) as a secondary column. Force grid
  Pi_F = 0.10, 0.15, ..., 2.40 (47 values); 4000 paths per point; seed 42 (numpy SeedSequence children per noise
  type, intensity and force index); Wilson 95 % intervals. The curve is a prediction, not an estimate from patients.
- Convergence (reported; criterion |difference| <= 0.03 or within 3 Monte Carlo standard errors): paths 500, 1000,
  2000, 4000 (nested) and time steps 0.25, 0.125, 0.0625 week (independent draws) at Pi_F in {0.4, 1.0, 1.6, 1.7, 1.8}
  for noise A sigma_F = 0.1 and noise B sigma_delta = 0.05.
- Analytic comparisons: (i) frozen-noise limit (xi constant per path, tau_c -> infinity): for noise A the penetrance is
  1 - [Phi(z_max) - Phi(z_min)], z = (Pi_edge / Pi_F - 1) / sigma_F, from the deterministic L1' corridor edges; a
  simulation with frozen noise (4000 paths, sigma_F = 0.1, all 47 forces) must agree within 3 Monte Carlo standard
  errors plus the effect of the edge tolerance (gate: simulator check). (ii) First-passage / Gaussian approximation
  for noise B: the amplitude equation linearized about the straight column with the deterministic stiffness path
  E(t) (V = 1) is a linear system driven by the OU process; mean and variance of a(T) from the moment equations give
  P(|a(T)| >= 10 deg / 2). Stated range: forces at which the deterministic column is straight and the linear growth
  exponent stays negative; compared with simulation everywhere and the discrepancy reported. (iii) Time-averaging
  approximation for noise A at the upper edge: P ~ Phi((Pi_F - Pi_c) / (sigma_eff Pi_F)), sigma_eff = sigma_F
  sqrt(v(T_w / tau_c)), v(x) = (2/x)(1 - (1 - e^-x)/x), window T_w = tau_E(Pi_c) fixed a priori; reported as a
  heuristic with its discrepancy. A Kramers escape rate from the straight state is not computed unless the lumped
  model shows noise-induced escape after the onset transient; if not computed this is stated.
- Secondary: correlation time tau_c in {4, 16} weeks for noise A sigma_F = 0.1.
- Full-rod spot check (L0, unchanged M4 code; force noise injected through the dose channel u = -sigma_F xi):
  200 paths at Pi_F in {1.5, 1.6, 1.7, 1.8}, sigma_F = 0.1, time step 0.25 week, the same noise paths as the first 200
  of L1'; reported: penetrance of both and path-wise agreement. **Scope statement: the penetrance curve itself is
  computed on the lumped model L1', not on the full rod; the full rod is used for this spot check only.**

### 1.8 Outputs

`results/m19/critical_rate_asymptotic_vs_numeric.csv`, `pontryagin_vs_numeric.json`, `penetrance_curve.csv`,
`predictions.csv`, `m19_primary_test.json`, plus supporting tables (convergence, schedules, spot check, gate
summary). Seed 42. `amc_sc.m19.run()` regenerates all of them offline.


## 2. Execution notes and deviations from the design (all logged; "seen" = results had been seen when the change was made)

- **[DEVIATION, session]** The roadmap file could not be read at first: a shell command that only printed its sections was held by a
  platform safety check that could not run. It was not retried or routed around; the user was asked once and approved reading the
  file with the file reader. The roadmap sections (Update 2026-11-30, Rules, Additional rules for Tier 3, M19) were then read in full.
- **[DEVIATION, session]** The step was stopped and resumed once by the lead (no progress for more than 35 minutes after a tool
  result). Kernel state was lost, files were intact. Nothing was carried over from memory: every result file was regenerated by
  the runner after the restart.
- **[FAILURE, infrastructure]** `concurrent.futures.ProcessPoolExecutor` (M4's `rod_phase.pmap`) hangs in this sandbox. The runner
  is serial. During development the part-1 grid was first computed by four independent background processes; the runner
  reproduced those values exactly.
- **[DEVIATION, part 1, not seen]** The explicit small-ratio formula is implemented as the root of E_u(Pi_F) = E_0 + tau_k I(Pi_F)
  (equal to the form in 1.3 to first order). With the M4 values I < 0, and for tau_k >= 0.5 week the root sits at the force at which
  the bent state first exists (1.5985); for tau_k >= 8 weeks it has no root. It is reported, not gated (as designed).
- **[CORRECTION of 1.1]** The static check quoted in 1.1 ("within 1 % from 4 to 50 degrees") was misquoted: the cubic amplitude
  equation is within 2 % from 8 to 50 degrees and within 0.2 degree below 8 degrees (2.6 % at 4.4 degrees). The test asserts the
  corrected statement.
- **[DEVIATION, numerics, seen]** After the design an early exit was added to the Newton iteration of the amplitude equation
  (stop when the update is below 1e-15 relative). The reduced-model thresholds quoted in 1.1 were recomputed and are unchanged.
- **[ADDITION, part 2, seen]** The adjoint check named in the design (u = 0.3 at all nodes) is uninformative: the column is straight
  there, the terminal cost is zero and only the exact dose gradient is compared (error 6.0e-11).
  A second check with the terminal cost active (u = 0.05, tipped column) was added: error 1.5e-08.
- **[DEVIATION, part 2, seen]** The slow-limit law fixed in 1.6 is degenerate: it holds the column on the separatrix, where the
  stiffness drift is zero by definition, so the dose stays at 0.20 until term. It is reported as pre-stated. The optimum of
  the scalar slow problem by dynamic programming was added as a further semi-analytic schedule, and used as a fourth start of the
  33-node optimization.
- **[DEVIATION, part 2, seen]** The Pontryagin conditions are evaluated in the constrained form (multiplier nu of Cobb(T) <= 10 degrees
  taken from the stationarity condition). With the costate taken through the penalty term the multiplier 2 w1 (Cobb - 10) is not
  resolved on the cliff of the cost (excess 1.8e-05 degrees), and the first evaluation gave a mean
  |u - argmin H| of 0.036; in the constrained form it is 0.0011.
- **[DECISION, part 2]** Budgets not fixed in the design: RK4 step 0.1 week; L-BFGS-B at most 200 iterations; SLSQP at most 60
  iterations with the constraint gradient from the adjoint. A first attempt with finite-difference constraint gradients was
  stopped for run time. The lumped fusion indicator phi(T) (midspan) stands for int phi ds in the cost.
- **[ADDITION, part 3, seen]** The lumped model shows curves that arise after week 24, so the conditional clause of 1.7 applies and a
  Kramers-type rate was computed, for Pi_F in {1.6, 1.8, 1.9, 2.0} and sigma_F in {0.1, 0.2, 0.3} (grid chosen after the late events
  had been seen), against simulated escape of the mature column.
- **[CORRECTION, part 3, before reporting]** The Kramers-type rate was first coded as 1 / tau (tau = mean first-passage time to the
  separatrix); the synthetic double-well test showed a factor of two against Kramers' formula, and the rate is now 1 / (2 tau).
- **[DEVIATION, session]** A second platform safety hold (on the command that records the SHA-256 of the result files of the two
  runs) was not retried; the user was asked once and approved it.
- **[SCOPE, as designed]** The penetrance curve is computed on the lumped amplitude model L1', not on the full rod; the full rod is
  used for a spot check of 200 paths at four forces, force noise only. Asymmetry noise was not run in the full rod (the M4 code has
  no time-dependent asymmetry). Noise on the stiffness was not studied.
- No tolerance, grid, regime or definition of 1.4, 1.5 and 1.7 was changed.

## 3. Part 1 — rate-induced tipping (`critical_rate_asymptotic_vs_numeric.csv`, `tipping_gate_summary.json`)

Derivation: `docs/m19_derivations.md`, sections 1-3. Reduction chain: L0 full rod -> L1 cubic amplitude equation with the M4 field
kinetics -> L1' five lumped ODEs -> L2 one scalar equation for the stiffness (slaved curvature, Hif3a, Vegf).

**Verification gate (tolerances and regime fixed in 1.5 before the comparison): passed.**

| criterion | tolerance | points | largest error | outcome |
|---|---|---|---|---|
| G1 critical force, L2 against L0, epsilon <= 0.07 | 5 % | 12 | 3.78 % | met |
| G2 critical rise time, L2 against L0, epsilon <= 0.07 | 15 % | 8 | 9.70 % | met |
| G3 critical force, L1' against L0, all grid points | 2 % | 24 | 0.39 % | met |

Critical force Pi_c (upper edge, Cobb(T) >= 10 degrees); error = (L2 - L0) / L0:

| tau_k (weeks) | L0 s=1 (M4) | L0 s=2 | L0 s=4 | L0 s=8 | L2 asymptotic | error s=1 | s=2 | s=4 | s=8 |
|---|---|---|---|---|---|---|---|---|---|
| 0.5 | 1.707 | 1.663 | 1.629 | 1.607 | 1.574 | -7.8 % | -5.4 % | -3.4 % | -2.0 % |
| 1 | 1.707 | 1.655 | 1.620 | 1.596 | 1.560 | -8.6 % | -5.8 % | -3.7 % | -2.3 % |
| 2 | 1.705 | 1.651 | 1.610 | 1.585 | 1.549 | -9.2 % | -6.2 % | -3.8 % | -2.3 % |
| 4 | 1.734 | 1.676 | 1.635 | 1.610 | 1.579 | -8.9 % | -5.8 % | -3.4 % | -1.9 % |
| 8 | 1.852 | 1.805 | 1.771 | 1.751 | 1.730 | -6.6 % | -4.2 % | -2.3 % | -1.2 % |
| 16 | 2.155 | 2.137 | 2.126 | 2.120 | 2.115 | -1.9 % | -1.0 % | -0.5 % | -0.2 % |

Critical rise time tau_c in weeks (the column tips iff the force rises faster); rho_c = tau_c / tau_E:

| Pi_F | tau_c L0 s=1 (M4) | s=4 | s=8 | L2 asymptotic | error s=1 | s=4 | s=8 | critical rate 1/tau_c, M4 (per week) | rho_c, M4 | rho_c, L2 |
|---|---|---|---|---|---|---|---|---|---|---|
| 1.8 | 6.45 | 8.70 | 9.12 | 9.54 | 48.0 % | 9.7 % | 4.6 % | 0.155 | 0.79 | 1.17 |
| 1.9 | 9.33 | 10.98 | 11.33 | 11.65 | 24.9 % | 6.1 % | 2.8 % | 0.107 | 1.13 | 1.41 |
| 2 | 12.04 | 13.16 | 13.44 | 13.69 | 13.7 % | 4.0 % | 1.8 % | 0.083 | 1.45 | 1.65 |
| 2.1 | 14.60 | 15.41 | 15.59 | 15.69 | 7.5 % | 1.8 % | 0.7 % | 0.068 | 1.75 | 1.88 |

- **Outside the regime of validity (reported, not gated).** At the M4 baseline (s = 1, epsilon 0.24-0.25) the asymptotic prediction
  underestimates the critical force by up to 9.2 % and overestimates the critical rise time by up to 48.0 %
  (at Pi_F = 1.8); at s = 2 (epsilon about 0.12) the force error is up to 6.2 %. The sign is the expected one: the slaved
  variables lag, which gives the stiffness a head start. **The scalar slow equation is therefore not a quantitative description
  of the M4 baseline; the lumped amplitude equations L1' are** (G3, largest error 0.39 %; L1 against L0 0.10 %).
- The three L0 values known before the design (s = 1; tau_k = 1, 8, 16) are flagged; G3 without them: 0.39 %.
- Halving the time step leaves both checked L0 thresholds unchanged (s = 1, tau_k = 1: 1.7070 / 1.7070, s = 4, tau_k = 4: 1.6352 / 1.6352).
  All upper edges are contiguous on the scan.
- M4's homeostatic rule (which also requires max fusion < 0.05) would give a different bracket at 2 of 24 grid points
  (s = 8, tau_k = 0.5: fusion 0.057, s = 8, tau_k = 1: fusion 0.061); at the M4 baseline the two rules agree.
- **Findings (model statements).** (a) The edge is a basin boundary between the straight state and a bent, low-Vegf state of the
  same column at the same final force. (b) The edge is not monotone in the rise time: lowest near tau_k = 2 weeks
  (1.705 in the M4 model), 1.852 at 8 weeks, 2.155 at 16 weeks. (c) In the slow limit the step-onset threshold
  is Pi_c0 = 1.6056, and to first order in the rise time a slower onset lowers the edge (disuse softening during the ramp);
  the protection by a slow onset is an effect of order-one rho. (d) Below the force at which the bent state first exists a curve
  at term in the slow equation is a slow transient, not a second steady state; the criterion "Cobb(T) >= 10 degrees" does not
  distinguish the two.

## 4. Part 2 — Pontryagin conditions against the M4 schedule (`pontryagin_vs_numeric.json`, `control_schedules.csv`, `pontryagin_costates.csv`)

Derivation: `docs/m19_derivations.md`, section 4. Problem: beta = 2, dose bound u_b = 0.8152, weights w1, w2, w3 = 1, 100, 1.

| schedule | dose at weeks 8 / 16 / 24 / 32 / 40 | peak (week) | int u^2 d(t/T) | share before week 16 / 24 | lumped: Cobb(T), J | full rod: Cobb(T), J |
|---|---|---|---|---|---|---|
| M4 numerical optimum (5 knots, full rod) | 0.150 / 0.196 / 0.075 / 0.054 / 0.014 | 0.196 (16) | 0.01102 | 0.55 / 0.90 | 8.97 deg, 0.01105 | 9.87 deg, 0.01113 |
| same parametrization and optimizer on the lumped model | 0.152 / 0.195 / 0.072 / 0.045 / 0.020 | 0.195 (16) | 0.01081 | 0.56 / 0.92 | 10.00 deg, 0.01089 | 11.48 deg, 2.19682 |
| Pontryagin schedule (33 weekly nodes, lumped model) | 0.000 / 0.146 / 0.077 / 0.039 / 0.026 | 0.188 (12) | 0.00771 | 0.59 / 0.90 | 10.00 deg, 0.00779 | 11.82 deg, 3.32410 |
| slow-limit optimum by dynamic programming (added) | 0.000 / 0.185 / 0.095 / 0.050 / 0.000 | 0.245 (11.25) | 0.01289 | 0.61 / 0.90 | 6.69 deg, 0.01289 | 6.92 deg, 0.01289 |
| slow-limit law as pre-stated (separatrix-riding) | 0.000 / 0.200 / 0.200 / 0.200 / 0.200 | 0.200 (40) | 0.02898 | 0.17 / 0.45 | 1.31 deg, 0.02900 | 1.43 deg, 0.02899 |

- **Agreement.** The M4 parametrization and optimizer on the lumped model give almost the M4 knots (first table rows; all five
  starts within J = 0.01089-0.01109). The Pontryagin schedule is front-loaded like the M4 schedule (90 % against
  90 % of the squared dose before week 24), has a similar peak height (0.188 against 0.196), tapers to almost nothing, and never
  reaches the dose bound: no bang-bang arc (nodes at u_b: 0), no singular arc.
- **Differences.** (i) The Pontryagin schedule gives **no dose at onset** (week 8: 0.000; 2 nodes on the lower bound, with the correct
  sign of the multiplier) and peaks at week 12; the M4 schedule gives 0.150 at week 8 and peaks at its week-16 knot. The dose at
  week 8 is wasted (the load is zero at onset) and in the first week counter-productive (it lowers mechanotransduction).
  (ii) It needs 29 % less squared dose than the 5-knot optimum of the same (lumped) model (0.00771 against 0.01081;
  the M4 schedule itself: 0.01102).
  (iii) **It has no margin.** The optimum sits on the tipping boundary (Cobb(T) = 10 degrees + 1.8e-05). Run in the full rod, whose
  edge differs by a fraction of a per cent, it ends at 11.82 degrees (J = 3.32), and the 5-knot lumped optimum at 11.48 degrees;
  the M4 schedule, optimized on the full rod, ends at 9.87 degrees. A lumped-model optimum is not transferable to the full rod without a margin.
- **Necessary conditions at the Pontryagin schedule.** Multiplier nu = 5.552e-06 per degree; stationarity residual on the 31 free
  nodes 1.20 % of the dose gradient; pointwise minimizer of H against the schedule: mean |difference| 0.0011, largest 0.0257
  (weeks 9-39), 0.0197 at T. The costate of the stiffness is negative and decays towards term
  (-0.0511, -0.0535, -0.0375, -0.0176, -0.0062, -0.0003 at weeks 8, 12, 16, 24, 32, 40): this is the analytic reason for front loading.
  **H is not convex in u** on the whole admissible interval (smallest second derivative -0.391 against 0.050 from the running cost),
  so the statement "H strictly convex, hence interior" would be wrong; the minimizer is nevertheless interior and unique at the sampled times.
- **Optimizer record (33 nodes).** zero / L-BFGS-B: J = 0.00779; zero / SLSQP: J = 93.03335; S_slow_prestated_law / L-BFGS-B: J = 0.00779; S_slow_prestated_law / SLSQP: J = 93.03369; M4_schedule / L-BFGS-B: J = 0.00780; M4_schedule / SLSQP: J = 93.03115; S_slow_dp (added start) / L-BFGS-B: J = 0.00782; S_slow_dp (added start) / SLSQP: J = 0.14318. SLSQP on the constrained form
  stopped at poor points from three of four starts (the constraint function is a cliff); the best schedule is from L-BFGS-B,
  start "S_slow_prestated_law". The penalty-form projected gradient at the optimum is 0.0180: the optimizer stops on the cliff, and
  optimality is supported by the constrained-form residual above, not by this number.
- **Ill-posedness of the literal cost.** Cobb(T) is evaluated under the load delivered at T, so a dose pulse at T lowers the terminal
  curve at a cost proportional to its duration. In the scalar slow problem the optimum of the literal cost is "no treatment, pulse
  at T": J = 4.18e-04 (step 0.25), 2.00e-04 (step 0.125), 9.78e-05 (step 0.0625), dose at T 0.25, stiffness at T 1.021 (tipped).
  The M4 result is not affected (8-week knots cannot form a pulse, and the fusion term penalizes a tipped column), but the cost
  as written is not well posed in continuous time. The added slow-limit schedule judges the curve under the undosed load.

## 5. Part 3 — stochastic rod and penetrance (`penetrance_curve.csv`, `stochastic_summary.json`, `stochastic_convergence.csv`, `stochastic_full_rod_spot_check.csv`, `kramers_escape.csv`)

Derivation: `docs/m19_derivations.md`, section 5. Lumped model L1' at the M4 baseline; deterministic corridor of L1':
0.3687 - 1.7076 (M4, full rod: 0.370 - 1.706). 4000 paths per point, step 0.25 week, correlation time 1 week, seed 42.
**Noise type, intensity and correlation time are assumptions; the curve is a prediction, not an estimate from patients.**

Predicted penetrance P(Cobb(T) >= 10 degrees) (columns: noise type and intensity; 13 of 47 forces shown):

| Pi_F | force 0.05 | force 0.1 | force 0.2 | force 0.3 | asym. 0.01 | asym. 0.02 | asym. 0.05 | asym. 0.1 |
|---|---|---|---|---|---|---|---|---|
| 0.25 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 | 1.000 |
| 0.35 | 0.998 | 0.964 | 0.911 | 0.896 | 0.996 | 0.912 | 0.815 | 0.855 |
| 0.40 | 0.002 | 0.134 | 0.523 | 0.680 | 0.000 | 0.035 | 0.305 | 0.573 |
| 0.50 | 0.000 | 0.000 | 0.062 | 0.280 | 0.000 | 0.000 | 0.015 | 0.219 |
| 0.70 | 0.000 | 0.000 | 0.005 | 0.089 | 0.000 | 0.000 | 0.000 | 0.050 |
| 1.00 | 0.000 | 0.000 | 0.003 | 0.093 | 0.000 | 0.000 | 0.000 | 0.041 |
| 1.30 | 0.000 | 0.000 | 0.024 | 0.281 | 0.000 | 0.000 | 0.001 | 0.117 |
| 1.50 | 0.000 | 0.000 | 0.174 | 0.571 | 0.000 | 0.000 | 0.013 | 0.237 |
| 1.60 | 0.000 | 0.023 | 0.422 | 0.706 | 0.000 | 0.000 | 0.048 | 0.366 |
| 1.70 | 0.366 | 0.464 | 0.721 | 0.822 | 0.233 | 0.287 | 0.321 | 0.671 |
| 1.80 | 0.999 | 0.966 | 0.891 | 0.883 | 1.000 | 0.999 | 0.973 | 0.980 |
| 2.00 | 1.000 | 1.000 | 0.985 | 0.941 | 1.000 | 1.000 | 1.000 | 1.000 |
| 2.40 | 1.000 | 1.000 | 0.999 | 0.985 | 1.000 | 1.000 | 1.000 | 1.000 |

- **Shape.** U-shaped in the force: complete below the lower edge and above the upper edge, near zero between them for weak noise;
  the protected window narrows with the noise intensity and closes for strong noise (lowest penetrance at sigma_F = 0.3: 0.066; at sigma_delta = 0.1: 0.035).
- **Correlation time (secondary, sigma_F = 0.1).** At Pi_F = 1.60: 0.023 (1 week), 0.059 (4 weeks), 0.153 (16 weeks), 0.255 (frozen).
  Slow, individual-level variability broadens the curve much more than fast fluctuation of the same variance.
- **Convergence.** 69 of 70 checks meet the criterion of 1.7 (largest difference: paths 0.032, time step 0.038).
  Not met: A_force_multiplicative, sigma 0.1, Pi_F 1.7, time_step (dt 0.25, 4000 paths): 0.464 against 0.501.
  **[CAVEAT]** On the steep part of the upper edge the penetrance carries a time-step error of up to about 0.04; values there are provisional to that extent.
- **Analytic limits.** (i) Frozen noise: simulation against the exact formula, largest difference 0.0084 over 47 forces
  (within 3 Monte Carlo standard errors plus the edge tolerance). (ii) Gaussian linear response for asymmetry noise: largest difference
  0.029 over the 92 points of its stated range; up to 0.581 at forces where it can be evaluated but which lie
  outside that range (the column enters the growth-unstable window there). (iii) Time-averaging heuristic for force noise: largest
  difference 0.419; it is not a usable approximation and is reported only because it was pre-stated.
- **Kramers-type escape.** Simulated escape of the mature straight column occurs in 12 of 12 cases (rates 3.9e-05 to 7.1e-02 per week),
  but the noise-averaged slow drift is still bistable in only 1 of them (Pi_F = 1.8, sigma_F = 0.3: Kramers-type rate 1.49e-01 against simulated 4.54e-02 per week, barrier/noise 0.004).
  **A Kramers approximation is not applicable to this model in the range studied**: averaging the stiffness drift over the force
  noise removes the barrier in 11 of 12 cases. A likely reason, not tested: the noise correlation time (1 week) is not short
  compared with the relaxation of curvature, Hif3a and Vegf (1-2 weeks), so the noise is not fast for the slaved variables.
  The quadrature itself is verified on a synthetic double well.
- **Late onset.** Share of the curves at term that were straight at week 24: sigma 0.05 (force): 0.05, sigma 0.1 (force): 0.05, sigma 0.2 (force): 0.11, sigma 0.3 (force): 0.20, sigma 0.01 (asymmetry): 0.05, sigma 0.02 (asymmetry): 0.05, sigma 0.05 (asymmetry): 0.06, sigma 0.1 (asymmetry): 0.13.
  Part of this is slow deterministic drift at the lower edge, not noise-induced escape.
- **Full-rod spot check** (200 paths, sigma_F = 0.1, same noise paths): Pi_F 1.5: full rod 0.000, lumped 0.000, path-wise agreement 1.000; Pi_F 1.6: full rod 0.025, lumped 0.025, path-wise agreement 1.000; Pi_F 1.7: full rod 0.440, lumped 0.415, path-wise agreement 0.975; Pi_F 1.8: full rod 0.980, lumped 0.980, path-wise agreement 1.000.

## 6. Predictions (`predictions.csv`)

Ten rows (prediction, value read from the result files, model level, assumptions, measurement that would test it). All are
conditional on the M4 assumptions; none has been compared with a measurement.

## 7. Caveats

- **[CAVEAT]** Parameters are dimensionless modelling assumptions, not fitted to data; one value (week 33) comes from the
  literature and is not used here. Outputs cannot be converted to forces, times in a real fetus, or doses.
- **[CAVEAT]** The asymptotic law (critical onset set by rho alone) holds for slow stiffness adaptation; the M4 baseline is outside
  that regime by a factor of about four in epsilon. Statements about the baseline rest on L0 and L1', not on L2.
- **[CAVEAT]** The bistability behind the tipping rests on the assumed Hif3a -> Vegf -> ossification coupling of the blueprint.
  M4's sensitivity analysis applies unchanged; it was not repeated here.
- **[CAVEAT]** "Tipping" is defined at term (Cobb(T) >= 10 degrees). Near the edge a column can be bent for weeks and recover
  (27 degrees at week 14 and 4 degrees at term at Pi_F = 1.70), and a slow transient counts as a curve.
- **[CAVEAT]** The optimal schedule has no robustness term; its position on the cliff is a property of the cost, not a recommendation.
- **[CAVEAT]** Penetrance here is a property of an assumed noise model. It is not comparable with clinical penetrance, and the
  step makes no statement about which genes cause scoliosis. No gene-level data were used.
- **[CAVEAT]** Planar response, pinned ends, no postnatal period (as M4). The well-mixed closure of L1' degrades late in gestation.

## 8. Reproducibility

- `python scripts/run_milestone.py m19` (or `amc_sc.m19.run()`): serial. Measured stage times with three stages running as
  parallel processes on a shared machine: tipping 25-27 minutes, control 13-15, stochastic 16-20, summary under one second;
  a serial run was not timed (expected about one hour). Stages can be given as arguments to `amc_sc.m19.run`.
- The runner was executed twice from scratch (stage by stage, three stages in parallel processes); the SHA-256 of all 15 files
  under `results/m19/` are identical between the two runs: True (`data/processed/m19_run_hashes.json`).
- New files: `src/amc_sc/rod_reduced.py`, `rod_tipping.py`, `rod_pontryagin.py`, `rod_stochastic.py`, `m19.py`, `m19_text.py`;
  `tests/test_m19.py`; `docs/m19_derivations.md`; `results/m19/`; `data/processed/m19_run_hashes.json`;
  `figures/fig_m19_rod_mathematics.png` / `.pdf` (made in the kernel from the result files, not by the runner). No existing file was
  modified; `data/raw/MANIFEST.json` is unchanged (`data/raw/MANIFEST_m19_entries.json` is an empty list); no raw cache.

## 9. Gate

`python scripts/gate.py m19`: **55 tests, 0 failures, 0 errors, 0 skipped -> gate passed** (2026-11-30T17:54:54+00:00).
The suite covers: post-buckling coefficient of M4 recovered by the cubic; cubic solver against numpy roots and branch memory;
amplitude equation against the Kirchhoff rod; Hueter-Volkmann growth rate of M4; wild-type steady state; L1 against L0
trajectories; bounds and monotonicity of the lumped fields; time-step refinement; separatrix as unstable root; slaved variables
as fixed points; ramp integral against brute-force quadrature; fast-ramp and long-horizon limit of the slow equation; convergence
of the lumped model to the slow limit; bisection on a synthetic function; the scaling touches only the three fast processes;
schema and internal consistency of the comparison table; tolerances equal to the design; **the pre-registered criteria G1-G3**;
discrepancy outside the regime reported; stored thresholds against fresh runs; consistency with the M4 corridor; dose integral
and its gradient; RK4 order; adjoint against finite differences; schedule metrics on synthetic schedules; the pre-stated law on
the separatrix; stored control results recomputed; Pontryagin conditions recomputed; terminal spike; OU statistics; Wilson
interval against statsmodels; frozen-limit formula against brute force; variance reduction against a double integral; Gaussian
approximation against simulation; zero noise equals the deterministic model; penetrance table invariants; stored penetrance
points against fresh runs; frozen-noise simulation against the exact formula; convergence and spot-check tables; Kramers
quadrature on a synthetic double well; design section byte-identical to the pre-registered artifact; primary-test record;
predictions table regenerated from results; every output carries the "not fitted to data" statement and no p-value; two
identical runs; determinism of small stages; no gene table and no download is read. No test asserts an empirical outcome.
