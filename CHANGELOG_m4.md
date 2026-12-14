# CHANGELOG_m4 — Track M4: growing Kirchhoff rod with mechanochemical kinetics (blueprint section 5)

Tags: **[DECISION]** a choice made; **[CAVEAT]** a limitation on interpretation; **[FAILURE]** something that did not
work or a defect found and fixed; **[TARGET]** a pre-stated target with its outcome. Numbers below were read back
from `results/m4/` by a script when this file was written (final pipeline run, seed 42).

Three kinds of statement are kept apart throughout (result files carry the same labels):

1. **Verified mathematics** — analytical limits recovered and numerical convergence. No biology.
2. **Calibration** — parameter values chosen so that a behaviour occurs. Not validation.
3. **Model predictions** — behaviours that were not targeted when the parameters were set. They are predictions of an
   uncalibrated-to-data, dimensionless model and are **not** measurements; agreement with clinical phenotypes is
   qualitative and partly by construction.

No zebrafish or mouse experiment is reproduced quantitatively. The blueprint's phrases "reproducing Whittle et al. 2020
quantitatively" and "reproducing Zhu et al. 2014" are **not** claimed.

## 0. Scope, inputs, data sources

- This track uses **no genomic data and no external download**. `data/raw/MANIFEST.json` and
  `data/raw/fetch_failures.jsonl` are unchanged; there is no M4 raw cache.
- Inputs: `data/raw/amc_sc_agent_blueprint.md` section 5 (the specification); `configs/m4_rod_params.yaml` (every
  parameter, copied to `results/m4/m4_rod_params.yaml`); `data/processed/table1_categories.parquet` (M0 output, used
  only to annotate genotype classes with their Latypova Table 1 category, joined on the HGNC approved symbol of the
  harmonized table); `data/raw/latypova_2021_fulltext_pmc.txt` (source of the biological rationales).
- One literature value: the fetal-to-adult acetylcholine-receptor switch at gestational week 33. Source of the week
  number: Latypova et al. 2021 (Discussion, verified verbatim in the local full text) and OMIM *100730.
  (Correction at integration, M6: this entry first cited Hoffmann et al. 2006, PMID 16826520, for the week number;
  only that paper's abstract was read, and it says "late fetal development" without a week.) It is the
  only parameter flagged `cited_measurement`. **Every other biological parameter is a modelling assumption** (flag
  `modelling_assumption` or `calibration` in the configuration); none is fitted to data.
- Environment: conda env `amcsc` unchanged (numpy 2.4.6, scipy 1.17.1, pandas 2.3.3, pyarrow 26.0.1, pyyaml 6.0.3).
  **No package was installed.**
- Code: `src/amc_sc/rod_model.py` (mechanics), `rod_kinetics.py` (coupled model), `rod_phase.py` (sweep, corridor,
  genotypes, sensitivity), `rod_control.py` (control benchmarks), `rod_verify.py` (analytical checks), `m4.py` (runner).
  `python -m amc_sc.m4` with `PYTHONPATH=src` regenerates every file in `results/m4/` (20 to 30 min on 8-10 processes;
  `AMC_SC_JOBS` sets the process count; results do not depend on it). Stage names may be given as arguments
  (`verify genotypes phase control sensitivity`) to regenerate only some stages; skipped stages are read from disk.

## 1. Decisions (departures from the blueprint are marked DEPARTURE)

### Mechanics
- **[DECISION]** Dimensionless form (blueprint 5.4): length / L, stiffness / EI_WT, force / (EI_WT / L^2), so that
  Pi_F = P / pi^2 and the foundation is k = pi^4 kbar Pi_E.
- **[DECISION]** Discretization: staggered Kirchhoff rod, node positions r_i, one unit quaternion and one internal force
  per segment, discrete Darboux vector kappa_i = (2/h) vec(q_(i-1)^* q_i), nodal moment transported by the mean of the
  two adjacent frames. Inextensibility and unshearability are exact constraints with the internal force as multiplier.
  Unknowns 9 N_s + 4; analytic Jacobian in band storage (half bandwidth 11) checked against finite differences; damped
  Newton on the rotation manifold (rotations updated by exact exponentials, so directors stay orthonormal to round-off).
  N_s = 60 as in the blueprint.
- **[DECISION]** Boundary conditions: s = 0 pinned (position fixed, bending-moment free, twist prevented by
  d_1(0) . e_x = 0 with a reaction torque about e_z); s = 1 roller on the e_z axis, moment free. These are the simply
  supported ends of the blueprint's analytical thresholds.
- **[DECISION] DEPARTURE (interpretation of "follower loads").** A purely tangential (follower) compression with its
  distributed sheath reaction gives n = -P d_3, hence m' + d_3 x n = m' = 0: an unshearable rod cannot buckle under it at
  any load (verified: no loss of stability up to Pi_F = 50). The blueprint's own thresholds Pi_E (n^2 + kbar/n^2) are the
  Euler/Winkler loads of a **chord-directed** resultant. The axial muscle resultant therefore acts along the chord
  joining the end vertebrae (follower fraction `chi` = 0; the code supports 0 <= chi <= 1), and the "follower" character
  is kept for the asymmetry: a couple h(s) P Pi_delta about the material axis d_1, acting in parallel with the elastic
  moment.
- **[DECISION]** Moment arm h(s) = h_arm (1 - h_gradient (s - 1/2)). The cranio-caudal gradient breaks the s <-> 1 - s
  symmetry so that even modes are also reached by an imperfect bifurcation. Without it a uniform couple has no projection
  on mode 2 and Newton continuation would stay on an unstable symmetric branch.
- **[DECISION] DEPARTURE (addition): muscle force-length attenuation.** Axial resultant and muscle couples are multiplied
  by max(0, 1 - shortening / s0), shortening = 1 - end-to-end distance, s0 = 0.4 (assumption). It leaves every linear
  threshold unchanged (tested). Reason, found analytically and confirmed numerically (section 2): under the blueprint's
  dead load the pitchfork on a Winkler foundation is **subcritical** for kbar > 1/3 — at the wild-type kbar = 1 the
  imperfect column has a limit point below the threshold and snaps — and even where it is supercritical the elastica
  exceeds 100 degrees at 10 % overload. With s0 = 0.4 the bifurcation is supercritical for every kbar and the
  post-buckled states are graded. The dead-load model (s0 -> infinity) is run as a structural variant in the sensitivity
  analysis.
- **[DECISION]** Foundation follows the blueprint's definition kbar = k L^4 / (pi^4 EI_eff): k(t) = pi^4 kbar <Pi_E>(t),
  i.e. tissue confinement matures or atrophies with the column. The alternative (fixed tissue stiffness) is a structural
  variant. Sagittal bending stiffness EI_2 = 2 EI_1 and GJ = 0.75 EI_1 (assumptions).
- **[DECISION]** Cobb angle: max - min of the coronal tangent angle atan2(dx, dz) over the rod, with linear extrapolation
  to the two end nodes. It equals the blueprint's arctan(dx/dz) expression while dz > 0 and stays continuous beyond 90
  degrees; it is exact for circular arcs.
- **[DECISION]** Branch following (`rod_model.track`): each change of the problem is a homotopy with step halving when
  Newton fails, when the sign of det(Jacobian) differs from that of the initial stable state, or when a segment turns by
  more than 0.25 rad in a sub-step; sub-steps are limited to a change of 0.02 in the load ratio P / P_crit (see the
  defect in section 5). Pseudo-arclength continuation (`arclength_continuation`) is used for folds and unstable branches
  in the verification studies.
- **[DECISION]** A run is stopped and frozen when Cobb > 150 degrees (`cobb_cap_deg`) or when the equilibrium path is
  lost at a limit point; such runs are labelled `out_of_range`, not classified.

### Kinetics
- **[DECISION] (interpretation) Quantities are relative to the age-matched wild type.** Pi_E = 1 is the wild-type steady
  state by normalization of k_ecm (= 0.16875 per week, derived, not free). **Isometric scaling**: with muscle
  force ~ L^2, EI ~ L^4 and a constant foundation modulus, the growth law L(t) = L_0 exp(g t) drops out of Pi_F, Pi_E and
  kbar; it enters through the diffusion scale D ~ (L(T)/L(t))^2 and through the relative length of growth mutants
  (Pi ~ lambda^2, kbar ~ lambda^4, h/L ~ 1/lambda). g_axial is constant (0.0720 per week, tenfold growth from
  week 8 to 40, assumption).
- **[DECISION] DEPARTURE.** Cyclic movement strain is taken proportional to the *delivered* active force,
  eps_cyc ~ a_NMJ beta (1 - u_bleb) freq_kick(t) (the blueprint has a_NMJ freq_kick only). Without this a myosin
  inhibitor could not cause the "drug-induced hypotonic collapse" that the blueprint's control constraint presupposes.
  Consequences: Pi_M = Pi_M_WT Pi_F,active / Pi_F_WT, so the phase diagram's Pi_F axis also moves Pi_M; and neuromuscular
  loss (a_NMJ) and sarcomere loss (beta < 1) are indistinguishable in the model.
- **[DECISION]** A passive axial load Pi_pass (crowding, passive tension), independent of activation, is added to the
  active load; the blueprint's Regime I needs "minimal passive load" to exceed the softened threshold.
- **[DECISION]** freq_kick(t) = 1 - exp(-(t - 8)/1 week); simulation from week 8 (assumed movement onset) to week 40,
  dt = 0.25 week. Hueter-Volkmann law, Hif3a/Vegf pair, stiffness law and fusion indicator exactly as in blueprint 5.2.3
  and 5.3, with k_H = gamma_H and k_V = gamma_V (H and V normalized), zero-flux ends, and the two sigmoids applied to
  the normalized arguments (|kappa| - kappa_kink)/kappa_kink and (V_crit - V)/V_crit so that one beta serves both.
  Compressive stress in units of P_E / A: sigma = max(0, -N_3/pi^2 + 4 |m| / (pi^2 rho)), rho = radius / length.
- **[DECISION] DEPARTURE (method only).** Time integration is a Heun predictor-corrector with two quasi-static rod
  solves per step in which every linear stiff part is integrated exactly (exponential updates for E, kappa0, phi; matrix
  exponential of the no-flux reaction-diffusion operator for H and V) instead of Crank-Nicolson / BDF. Bounds, positivity
  and monotonicity then hold for any step size; observed order about 2 or better.
- **[DECISION]** The gamma-to-epsilon receptor switch is a step at week 33 (the literature describes a gradual
  replacement).

### Analyses
- **[DECISION]** Regime rules, fixed in the configuration before the sweep and applied in this order to the state at T:
  homeostatic (Cobb < 10 deg and max fusion < 0.05); hypotonic_collapse (else, Pi_M(T) < 1); hypercontractile_fusion
  (else, max fusion >= 0.05); double_curve (else, >= 2 half waves); single_curve (else). A shape label `curve_pattern`
  (none / C / S / multi) is stored separately. The label `out_of_range` for stopped runs was added after the first sweep
  (section 5).
- **[DECISION]** Sweep grid 4680 points: 39 Pi_F values in [0, 13], Pi_E in {0.5, 0.75, 1, 1.25, 1.5} (a stiffness
  scale applied at every maturation state), Pi_delta in {0.0025, 0.01, 0.04, 0.1}, kbar in {0, 1, 2, 6, 9, 16}.
  Pi_delta = 0 is excluded because the perfect column has no imperfection to select a branch.
- **[DECISION]** Corridor = interval of Pi_F in which the end state is homeostatic; edges by bisection to 0.002.
- **[DECISION]** Genotype classes are parameter modifiers listed in the configuration with rationale and source.
  **Each map is a modelling assumption**; positions in the diagram are consequences of those assumptions.
- **[DECISION]** Control: schedule = piecewise-linear through 5 knots (weeks 8, 16, 24, 32, 40); cost exactly as in the
  blueprint with w1 = 1 per deg^2, w2 = 100, w3 = 1 (time in units of T_gest); bound u <= min(0.9, 1 - Pi_min / Pi_F);
  five starts (zero, half the bound, three random with seed 42); L-BFGS-B followed by a bounded Nelder-Mead polish.
  Benchmark (c): full rescue of the fetal receptor from week t_on to term, t_on = 8 ... 39.
- **[DECISION]** Sensitivity: one-at-a-time x and / 1.5 for 24 parameters; 200-sample Latin hypercube with log-uniform
  multipliers in [1/1.5, 1.5] (seed 42); scans of the four calibrated values; structural variants (dead load, fixed
  tissue stiffness, no moment-arm gradient, and — added later — slow onset).

## 2. Verified mathematics

- **[TARGET] Buckling loads** (planar finite-difference eigenproblem): largest |relative error| against
  Pi_E (n^2 + kbar/n^2) for modes 1-3, kbar in {0, 1, 2, 3.5, 4.5, 9, 16, 25}, Pi_E in {0.5, 1, 1.5} at N_s = 60:
  **2.05e-03** (< 1 %: met). Over N_s = 30/60/120: 8.20e-03.
  Euler limit kbar = 0 recovered; errors fall as h^2 (orders 1.99, 2, 2, 2 for mode 2).
- **[TARGET] Mode switch** n = 1 -> 2 at kbar = 3.9818 / **3.9954** / 3.9989 for N_s = 30 / 60 / 120
  (analytic 4; within 4 +- 0.1: met).
- **Bifurcation threshold of the 3D rod** (first sign change of det(Jacobian) on the straight branch): relative error
  2.28e-04 (kbar = 0) and 2.55e-04 (kbar = 9) at N_s = 60, orders
  2, 2, 2; it coincides with the planar eigenvalue to
  3.4e-10. Largest error of the 3D threshold in the validation table: 1.02e-03.
- **Post-buckling against the exact pinned elastica** (P/P_E = (2K(k)/pi)^2, k = sin(alpha/2); deflection k/K(k)):
  at N_s = 60 the end slope is off by 1.89e-03 (load ratio 1.2) and 1.42e-03 (1.5), the midspan
  deflection by 8.11e-04 and 3.95e-04; orders under refinement 30/60/120/240:
  2, 1.99, 1.96.
- **Imperfect bifurcation.** With an asymmetry couple the connected branch is smooth and stable (determinant sign
  constant, Cobb monotone in the load); the disconnected branch ends in a fold whose distance to the critical load scales
  as couple^p with p = 0.67, 0.671, 0.674 (cusp theory: 2/3). On the perfect rod the straight state
  remains an exact solution above the threshold and is unstable.
- **Analytical result derived for this track and confirmed numerically (no novelty claimed): post-buckling coefficient
  on a Winkler foundation.** One-mode
  expansion of the inextensible rod, theta = a cos(n pi s): energy
  V = a^2 [EI n^2 pi^2/4 + k/(4 n^2 pi^2) - P/4] + a^4 [P/64 - k/(16 n^2 pi^2)] + O(a^6), hence
  Pi = Pi_c + C a^2 with **C = (n^2 - 3 kbar/n^2)/8** for a dead load, plus (n^2 + kbar/n^2)/(4 s0) with force-length
  attenuation. The dead-load pitchfork is supercritical only for kbar < n^4/3 (mode 1: kbar < 1/3; the same expansion
  gives kbar < 16/3 for mode 2, which was not checked numerically). **The blueprint's statement that
  Pi_F > Pi_F,crit "triggers a supercritical pitchfork" is therefore false for its own dead-load model at any kbar
  between 1/3 and 4.** Arclength continuation of the perfect rod, mode 1 (N_s = 60):

  | kbar | load | C analytic | C numeric | branch |
  |---|---|---|---|---|
  | 0 | dead load | 0.1250 | 0.1246 | supercritical (stable) |
  | 0.2 | dead load | 0.0500 | 0.0498 | supercritical (stable) |
  | 1 | dead load | -0.2500 | -0.2497 | subcritical (unstable) |
  | 2 | dead load | -0.6250 | -0.6239 | subcritical (unstable) |
  | 1 | s0 = 0.4 | 1.0000 | 0.9945 | supercritical (stable) |
  | 2 | s0 = 0.4 | 1.2500 | 1.2437 | supercritical (stable) |
- **Follower load:** determinant sign unchanged for a pure tangential load up to Pi_F = 50
  (never_loses_stability = True).
- **3D checks:** intrinsic helix (kappa0 = (1.2, 0.5, 0.8)) reproduced with elastic strain 2.8e-14
  and end-to-end distance equal to the discrete helix to 0.0e+00
  (continuum helix: 1.4e-05); pure twist kappa_3 = T/GJ to 2.4e-14;
  small lateral load against 5q/384 with order 2, 2; mirror symmetry
  (delta -> -delta) |x + x'| = 0.0e+00 on a rod deflected by 0.158.
- **Analytical result derived for this track and confirmed numerically (no novelty claimed): growth instability of
  the Hueter-Volkmann law.** For a mode-n
  intrinsic shape W0 at fixed stiffness the law gives dW0/dt = (W0/tau)[eta (Pi - Pi_E kbar/n^2)/(Pi_n - Pi) - gamma_0],
  so intrinsic curvature grows without bound above
  **Pi_grow(n) = Pi_E (n^2 gamma_0/(gamma_0 + eta) + kbar/n^2)**, which is *below* the Euler/Winkler threshold: only the
  bending part of the threshold is reduced, by gamma_0/(gamma_0 + eta) (= 0.8 here; 1.8 against 2.0 for the wild type).
  Rates (per week) for a mode-1 perturbation, kbar = 1:

  | load Pi | analytic | numeric |
  |---|---|---|
  | 1.6 | -0.3125 | -0.3107 |
  | 1.7 | -0.2083 | -0.2073 |
  | 1.85 | 0.2083 | 0.2059 |
  | 1.9 | 0.6250 | 0.6127 |
- **Coupled model, refinement** (Cobb(T) in degrees; time steps 1, 0.5, 0.25, 0.125 week at N_s = 60; meshes 30, 60, 120
  at 0.25 week):

  | case | Cobb vs dt | order in dt | Cobb vs N_s | order in h | relative change 60 -> 120 |
  |---|---|---|---|---|---|
  | WT | 0.698671, 0.698107, 0.698036, 0.698024 | 2.98, 2.89 | 0.69848, 0.698036, 0.697909 | 2.18 | 1.81e-04 |
  | MYH3_gain | 68.5292, 67.3681, 67.255, 67.264 | 3.6, 3.52 | 66.6607, 67.255, 67.5986 | 1.45 | 5.08e-03 |
  | CHRNA1_loss | 91.7671, 91.7765, 91.7792, 91.78 | 1.89, 2.22 | 92.0448, 91.7792, 91.7185 | 2.43 | 6.62e-04 |
- **Invariants at the baseline resolution:** largest Newton residual 9.0e-11 (tolerance 1e-10), director
  orthonormality error 6.7e-16, inextensibility error 1.4e-11; in the whole
  sweep the largest residual is 1.00e-10, 0 points carry a branch flag and
  0 show a supercritical load on a straight column.
- **Determinism:** four complete pipeline runs were made during development (the last with the final code); every
  result file whose generating code did not change between two runs was byte-identical, and the numerical columns of
  the sweep were identical in all runs.
- **[CAVEAT]** With in-plane loads the equilibria stay planar (sagittal displacement and twist at round-off). The 3D
  machinery is exercised by the Jacobian, helix, twist and symmetry checks, not by the biological runs; rho2 has no
  effect on any reported outcome.
- **[CAVEAT]** The mesh order of the hypercontractile case is below 2 (table above); Cobb(T) changes by
  0.5% between N_s = 60 and 120.

## 3. Calibration (not validation)

- **[TARGET]** The blueprint's behavioural targets are calibration targets. **Four values were set with them in mind, by
  hand calculation before any coupled run:** Pi_F_WT = 1.0 and Pi_pass = 0.3 (wild type at 65 % of its threshold;
  passive load above the akinetic threshold E_min (1 + kbar) = 0.2), the MYH3-type gain beta = 2.0 (load 2.3 above the
  wild-type threshold 2.0) and the CHRNA1-type residual activation 0.2. **No parameter was changed after the first
  run.** Outcomes (table in section 7): wild type Cobb(T) = 0.70 deg, fusion 2.4e-10;
  MYH3-type 67.3 deg with fusion 0.97 and Pi_E(T) = 1.08 (load raised, stiffness kept);
  CHRNA1-type 91.8 deg with fusion 0.003 and Pi_E(T) = 0.19 (load lowered, threshold collapsed).
- **Width of the region in which the three uncontrolled targets hold** (`sensitivity.json`, `calibration_region`):
  Pi_F_WT in [0.9, 1.3] (scanned 0.4-1.6); Pi_pass in [0.2, 0.6] (scanned 0.05-0.7);
  MYH3 gain >= 1.8 (scanned 1.2-3.0); CHRNA1 activation <= 0.3 (scanned 0-0.7);
  30.1% of the 13 x 12 (Pi_F_WT, Pi_pass) grid; 53.0% of the 200 global samples
  (wild type 95.5%, MYH3-type 71.5%, CHRNA1-type 78.0%). One-at-a-time, the targets fail only for: kbar x 1.5; n_P x 0.667.
- **[TARGET] Controlled MYH3-type case:** optimized schedule gives Cobb(T) = 9.87 deg and fusion
  4.7e-06 (targets < 10 deg and < 0.10: met). **[CAVEAT]** This follows from the structure of the model, not
  from data: any dose that returns beta (1 - u) into the wild-type corridor restores wild-type behaviour (u = 1 - 1/beta
  reproduces the wild-type run exactly, Cobb 0.70 deg), and the optimum sits just inside the 10-degree
  dead zone of the blueprint's cost, which penalizes only the excess above 10 degrees.
- **Benchmark (b) needed a second calibration.** The a-priori TNNI2-type map (beta = 1.5, H_basal = 0.3) is homeostatic
  (Cobb 1.95 deg), so there is nothing to control. By a rule fixed before scanning (first grid point with
  uncontrolled Cobb >= 20 deg and fusion >= 0.05; H_basal outer, beta inner) the benchmark case is
  beta = 1.6, H_basal = 0.3.
- **By construction:** benchmark (c). u_gamma multiplies only the fetal-receptor term, which the model switches off at
  week 33; an intervention started at or after week 33 changes nothing (difference exactly 0.0).

## 4. Model predictions (conditional on the assumed parameters; not measurements)

### Genotype classes (`genotype_mapping.csv`; every map is an assumption)

| class | modifiers | Pi_F | Pi_E(T) | Pi_M(T) | Cobb(T) deg | max fusion | shape | regime |
|---|---|---|---|---|---|---|---|---|
| WT | `{}` | 1.00 | 0.998 | 2.00 | 0.70 | 0.000 | none | homeostatic |
| CHRNA1_loss | `{"a_nmj": 0.2}` | 0.20 | 0.190 | 0.40 | 91.78 | 0.003 | C | hypotonic_collapse |
| CHRNG_loss | `{"a_gamma": 0.2}` | 1.00 | 0.576 | 2.00 | 79.27 | 0.892 | C | hypercontractile_fusion |
| ZC4H2_loss | `{"a_nmj": 0.4}` | 0.40 | 0.414 | 0.80 | 3.53 | 0.000 | none | homeostatic |
| PIEZO2_loss | `{"K_piezo_factor": 4.0}` | 1.00 | 0.209 | 0.50 | 130.22 | 1.000 | C | hypotonic_collapse |
| PIEZO2_gain | `{"K_piezo_factor": 0.5}` | 1.00 | 1.320 | 4.00 | 0.35 | 0.000 | none | homeostatic |
| MYH3_gain | `{"beta": 2.0}` | 2.00 | 1.079 | 4.00 | 67.25 | 0.967 | C | hypercontractile_fusion |
| TNNI2_gain | `{"H_basal": 0.3, "beta": 1.5}` | 1.50 | 1.131 | 3.00 | 1.95 | 0.000 | none | homeostatic |
| FBN2_haploinsufficiency | `{"theta_ecm": 0.5}` | 1.00 | 0.767 | 2.00 | 3.67 | 0.000 | none | homeostatic |
| COL6A1_loss | `{"beta": 0.7, "theta_ecm": 0.7}` | 0.70 | 0.637 | 1.40 | 1.67 | 0.000 | none | homeostatic |
| FGFR3_gain | `{"growth_factor": 0.85, "theta_ecm": 0.8}` | 1.00 | 0.924 | 2.00 | 0.75 | 0.000 | none | homeostatic |

- Not targeted when parameters were set: the CHRNG-type column collapses hypotonically by week 20 and is then
  overloaded when full force returns at week 33 onto a softened column, ending with fusion; PIEZO2-type loss gives the
  most severe curve (full force on a column that does not stiffen); the PIEZO2-type gain, ZC4H2-type, FBN2-type,
  COL6A1-type, FGFR3-type and a-priori TNNI2-type maps stay homeostatic.
- **[CAVEAT] Discrepancies with the clinical picture the blueprint wants to capture:** under these a-priori maps the
  model does **not** produce scoliosis for ZC4H2 loss, FBN2 haploinsufficiency, COL6A1 loss, FGFR3 gain or PIEZO2 gain;
  PIEZO2 loss and CHRNG loss end with fusion although the blueprint associates hypotonic states with flexible curves.
  The maps were not adjusted.

### Phase diagram (`mechanobiological_phase_diagram.parquet`, 4680 points)

- Regimes: homeostatic 1965, hypercontractile_fusion 2294, hypotonic_collapse 284,
  single_curve 24, double_curve 0, out_of_range 113
  (stopped: {"Cobb angle above cobb_cap_deg": 110, "equilibrium path lost (predictor)": 3}).
- **The "idiopathic-like double curve" does not appear as a regime of its own.** S-shaped (two half waves) end states
  occur only for kbar > 4, as the linear theory says (classified, non-stopped buckled states with S shape per kbar:
  {"0.0": 0, "1.0": 0, "2.0": 0, "6.0": 245, "9.0": 271, "16.0": 175}; with C shape: {"0.0": 780, "1.0": 629, "2.0": 474, "6.0": 0, "9.0": 0, "16.0": 0}), but by T they carry fusion or sit below the
  mechanotransduction threshold: S-shaped states by regime {"hypercontractile_fusion": 670, "hypotonic_collapse": 21}. No point satisfies the pre-set rule
  "double curve without fusion".
- kbar = 0: no homeostatic point on the grid. kbar >= 6: the lower edge of the corridor is 0 for Pi_E >= 0.75 (strong
  confinement prevents hypotonic collapse).
- **[CAVEAT]** Pi_F = 0.5 lies exactly on the rule boundary Pi_M = 1 (Pi_M(T) = 1 - 1.3e-14 because of the onset ramp);
  its non-homeostatic points are labelled hypotonic.

### Stability corridor Pi_min < Pi_F < Pi_max (`stability_corridor.csv`; grid version for all 120 combinations in `stability_corridor_grid.csv`)

| varied | Pi_E | Pi_delta | kbar | Pi_min | Pi_max | analytic, growth instability | analytic, Euler |
|---|---|---|---|---|---|---|---|
| wild_type | 1 | 0.01 | 1 | 0.370 | 1.706 | 0.363 – 2.124 | 0.308 – 2.466 |
| Pi_E | 0.5 | 0.01 | 1 | no corridor | – | – | – |
| Pi_E | 0.75 | 0.01 | 1 | 0.690 | 0.979 | 0.647 – 1.197 | 0.498 – 1.559 |
| Pi_E | 1.25 | 0.01 | 1 | 0.259 | 2.339 | 0.255 – 2.877 | 0.212 – 3.278 |
| Pi_E | 1.5 | 0.01 | 1 | 0.185 | 2.956 | 0.181 – 3.594 | 0.000 – 4.063 |
| Pi_delta | 1 | 0.0025 | 1 | 0.354 | 1.739 | 0.363 – 2.124 | 0.308 – 2.466 |
| Pi_delta | 1 | 0.04 | 1 | 0.418 | 1.606 | 0.363 – 2.124 | 0.308 – 2.466 |
| Pi_delta | 1 | 0.1 | 1 | 0.545 | 1.353 | 0.363 – 2.124 | 0.308 – 2.466 |
| kbar | 1 | 0.01 | 0 | no corridor | – | – | – |
| kbar | 1 | 0.01 | 2 | 0.171 | 3.124 | 0.167 – 3.751 | 0.000 – 4.063 |
| kbar | 1 | 0.01 | 6 | 0.000 | 5.655 | 0.000 – 6.669 | 0.000 – 7.882 |
| kbar | 1 | 0.01 | 9 | 0.000 | 6.546 | 0.000 – 7.806 | 0.000 – 9.015 |
| kbar | 1 | 0.01 | 16 | 0.000 | 8.595 | 0.000 – 10.449 | 0.000 – 11.654 |

- "Analytic" = steady-state thresholds of the perfect column, Pi_pass + Pi_F < Pi_E E_ss(Pi_F) c(kbar). The numerical
  lower edge agrees with the growth-instability estimate (0.370 against 0.363 for the wild type). **The numerical upper
  edge (1.706) lies well below both analytic values (2.124, 2.466): it is set by the onset transient** — the
  load rises within about one week while the stiffness adapts over about eight, so the column meets the load before it
  has stiffened (see the slow-onset variants below).
- **Sensitivity bands** (200 Latin-hypercube samples, +-1.5x on 24 parameters): a corridor exists in 98.5% of
  samples; Pi_min 5/25/50/75/95 % = 0.000, 0.193, 0.355, 0.505, 0.652; Pi_max = 1.172, 1.431, 1.687, 2.034, 2.405;
  width = 0.657, 1.008, 1.377, 1.752, 2.207. Strongest rank correlations with Pi_min: n_P +0.70, kbar -0.40, Pi_pass +0.29, Pi_delta_WT +0.21;
  with Pi_max: kbar +0.91, K_sigma +0.21, Pi_M_WT -0.19, Pi_pass -0.17. The wild-type Pi_F lies inside the corridor in 98.5% of samples.
- **Structural variants** (wild-type corridor; MYH3-type and CHRNA1-type Cobb):
  baseline 0.370-1.706;
  dead load (blueprint, no force-length factor) 0.371-1.646, MYH3-type run `out_of_range`
  (path lost at a limit point = snap; the recorded 8.6 deg is the pre-snap value, so the ">= 20 deg" entry reads
  false for this variant), CHRNA1-type `out_of_range`;
  fixed tissue stiffness 0.000-1.604 with **CHRNA1-type Cobb 0.38 deg: hypotonic collapse
  disappears** — it requires the blueprint's assumption that tissue confinement degrades with the column;
  no moment-arm gradient 0.370-1.706;
  slow onset, tau_kick = 8 weeks: 0.440-1.853; tau_kick = 16 weeks: 0.637-2.155
  (the upper edge moves up to the steady-state growth-instability value when the load rises slowly, which supports the
  onset-transient reading above; these two variants were added after that reading had been proposed). With
  tau_kick = 16 weeks the MYH3-type gain of 2.0 no longer buckles (Cobb 3.67 deg, `homeostatic`): **the
  hypercontractile calibration target depends on the assumed fast onset of force.**

### Control benchmarks (`control_summary.json`, `optimal_control_trajectories.parquet`)

- **(a) MYH3-type + myosin inhibitor.** Uncontrolled Cobb 67.3 deg, fusion 0.97. Optimum J = 0.01113
  (dose term 0.01102); knot doses at weeks 8/16/24/32/40 = 0.150, 0.196, 0.075, 0.054, 0.014; Cobb(T) 9.87 deg.
  All 5 of 5 starts reach the same optimum (J within 0.1 %, schedules within 0.0010).
  The constraint is inactive (smallest Pi_F is 4.35 x Pi_min; dose bound 0.815). The constant normalizing
  dose u = 0.5 costs J = 0.200. *Prediction:* the cheapest schedule is front-loaded and tapers to almost nothing,
  because the column is most vulnerable during the onset transient and stiffens afterwards.
- **(b) TNNI2-type (calibrated case) + Hif3a-axis inhibition.** Uncontrolled Cobb 68.7 deg, fusion 0.79.
  Optimum J = 0.07727; knot doses = 0.577, 0.422, 0.060, 0.066, 0.007; Cobb(T) 2.30 deg, fusion 2.0e-04.
  All 5 of 5 starts agree (schedules within 0.0003). Maximal dose 0.9: Cobb 1.43 deg.
  *Prediction:* in this case the curve itself, not only the fusion, depends on the Hif3a axis (Vegf loss lowers the
  stiffness and with it the threshold).
- **(c) CHRNG-type window.** Untreated Cobb 79.3 deg, fusion 0.89. Rescue from week 8: 0.70 deg; 12: 0.77;
  16: 7.48; 20: 37.1; 24: 52.3; 28: 63.4; 32: 75.5; 33 and later: 79.3 (identical to
  untreated, **by construction**). *Prediction (not by construction):* the latest start that keeps Cobb(T) below 10
  degrees is week 16, long before the switch; later rescue reloads a column that has already softened
  (fusion 0.41 for a start at week 14, 0.91 at week 20).

## 5. Failures and defects found and fixed

> Integration note (M6): the before/after values quoted in this section describe earlier, superseded runs. They are recorded as written at the time and are not present in the current result files, so the statement in the header (numbers read back from `results/m4/`) does not apply to them.

- **[FAILURE] Unstable branch followed after a load jump (found by inspecting the CHRNG rescue runs).** A rescue at week
  16 raised the load ratio from 0.73 to 1.99 in one step; Newton converged to the unstable, almost straight state and
  the determinant-sign test did not object because two critical loads (coronal 2.0 and sagittal 3.0 in units of Pi_E,
  i.e. ratios 1.0 and 1.5) had been crossed, leaving the parity unchanged. Symptom: Cobb(T) not monotone in the start
  week, 222,194 Newton iterations, 28 branch flags. Fix: sub-steps limited to a change of 0.02 in the load ratio, and a
  persistent sign mismatch is reported as a lost path instead of being accepted. **Before: rescue at week 16 -> 0.76
  deg, fusion 0.00; rescue at week 18 -> run aborted. After: 7.48 deg, fusion 0.73; 24.5 deg.** Wild-type, MYH3-type and
  CHRNA1-type results were unchanged. A regression test and a diagnostic counter (supercritical load on a straight
  column: 0 points in the final sweep) were added. **[CAVEAT]** the stability test sees only the parity of the number
  of unstable directions; two critical loads closer than 0.02 in load ratio (for example exactly at kbar = 4) could
  still be crossed unnoticed.
- **[FAILURE] Stopped runs were classified from their frozen state.** In the first sweep 113 runs stopped early (110 at
  the Cobb cap within the first weeks, 3 with a lost path) kept the labels of their partial state. Before: double_curve
  28, single_curve 96, hypercontractile_fusion 2307. After adding the label `out_of_range`: double_curve 0,
  single_curve 24, hypercontractile_fusion 2294, out_of_range 113; homeostatic (1965) and hypotonic
  (284) unchanged. All 28 "double curves" of the first sweep were stopped runs. The same defect made the
  dead-load variant look as if it had no upper corridor edge (before: Pi_max = infinity, MYH3-type "homeostatic" at
  8.6 deg; after: Pi_max = 1.646, MYH3-type `out_of_range`).
- **[FAILURE] Invalid sensitivity variation of E_max.** E_max / 1.5 = 1.0 makes the normalization of k_ecm divide by
  zero (first run: infinite k_ecm, a meaningless row with Cobb 0.06 deg for all three cases, and global samples near
  E_max = 1 distorted). E_max is now varied through its excess over the wild-type level, E_max -> 1 + f (E_max - 1).
  Before / after, global fraction with all targets: 45.5 % / 53.0%; Pi_min median 0.307 / 0.355.
- **[FAILURE] First optimizer did not finish.** L-BFGS-B alone with finite-difference gradients stalled on the cliff of
  the cost where the column buckles (one start used more than 300 evaluations without converging; a five-start trial
  was interrupted after 20 minutes). Replaced by 120 L-BFGS-B evaluations followed by a bounded Nelder-Mead polish (300
  evaluations); all starts now agree.
- **[FAILURE] Infrastructure, no effect on results.** One source-file write failed when the machine's disk was full; it
  was repeated after space was freed. `python -m amc_sc.m4` cannot be launched with a `PYTHONPATH=` prefix inside this
  sandbox, so the runner was started through a three-line launcher that inserts `src` into `sys.path`; `scripts/gate.py`
  sets PYTHONPATH itself. `git_commit` in `results/gates/m4.json` is empty because the track bundle is not a git checkout.

## 6. Caveats

- **[CAVEAT]** Parameters are not fitted to any measurement; only one (week 33) comes from the literature. Dimensionless
  outputs cannot be converted to forces, lengths or doses.
- **[CAVEAT]** Genotype positions are consequences of assumed parameter maps. a_NMJ and beta < 1 are interchangeable in
  the model, so neurogenic and myopathic weakness cannot be told apart.
- **[CAVEAT]** The blueprint asks for all 12 Latypova Table 1 categories to be mapped. 10 non-wild-type classes
  (9 genes) were mapped; they fall into 5 Table 1 categories (Cytoskeleton; Membrane Receptor/Ion Channel; Signal Transduction; Structural; Transcription Factor/regulation). The other categories have no
  mechanical reading in this model and were not mapped: **reduced scope**.
- **[CAVEAT]** Pinned/roller ends, a uniform Winkler foundation, no self-contact, no gravity, no postnatal period, and a
  planar response. Cobb angles above about 90 degrees are outside any reasonable range of validity; runs above 150
  degrees are stopped.
- **[CAVEAT]** The force-length factor and the delivered-force mechanotransduction are additions to the blueprint.
  Without the first the model's hypercontractile states are a snap, not a graded curve; without the second the
  drug-induced hypotonia constraint is empty.
- **[CAVEAT]** In benchmark (a) the constraint is inactive, so the benchmark does not test the constraint handling
  beyond the bound on u.
- **[CAVEAT]** Sensitivity ranges (+-1.5x) are arbitrary "plausible" ranges; there is no data-based prior.

## 7. Targets (`results/m4/m4_targets.json`)

| target | kind | threshold | observed | outcome |
|---|---|---|---|---|
| buckling_load_within_1pct_modes_1_to_3_N60 | verified mathematics | max abs(relative error) < 0.01 | 0.00205448 | met |
| chrna1_uncontrolled_cobb_ge_20deg | calibration | Cobb(T) >= 20.0 deg | 91.7792 | met |
| mode_switch_at_kbar_4_pm_0.1_N60 | verified mathematics | abs(kbar_switch - 4) <= 0.1 | 3.99543 | met |
| myh3_chrna1_distinct_mechanisms | calibration | MYH3: Pi_ax above wild type with Pi_E(T) >= 0.9; CHRNA1: Pi_ax below wild type with Pi_E(T) < 0.5 | {"chrna1_Pi_E": 0.189809, "chrna1_Pi_ax": 0.5, "chrna1_fusion": 0.00308611, "myh3_Pi_E": 1.07889, "myh3_Pi_ax": 2.3, "myh3_fusion": 0.966507, "wt_Pi_ax": 1.3} | met |
| myh3_optimized_cobb_lt_10deg | calibration | Cobb(T) < 10.0 deg under the optimized inhibitor schedule | 9.86626 | met |
| myh3_optimized_fusion_lt_0.10 | calibration | max fusion < 0.1 under the optimized inhibitor schedule | 4.68626e-06 | met |
| myh3_uncontrolled_cobb_ge_20deg | calibration | Cobb(T) >= 20.0 deg | 67.255 | met |
| wt_cobb_lt_5deg | calibration | Cobb(T) < 5.0 deg | 0.698036 | met |
| wt_fusion_lt_0.05 | calibration | max fusion < 0.05 | 2.40222e-10 | met |

Calibration bookkeeping: parameters set with the targets in mind: 4; parameters changed after the first run: 0.

## 8. Gate

`python scripts/gate.py m4`: **62 tests, 0 failures, 0 errors, 0 skipped -> gate passed**.
The suite covers: buckling loads within 1 % (modes 1-3, eight kbar, three Pi_E), Euler limit, exact discrete spectrum,
mode switch at 4 +- 0.1, sine mode shapes, mesh convergence of critical loads; Jacobian against finite differences;
straight rod exact at zero load and asymmetry; Newton residual, director orthonormality and inextensibility; mirror
symmetry; planarity; helix, twist and beam solutions; follower load; bifurcation-threshold convergence; exact elastica
and its convergence; imperfect bifurcation and cusp exponent; post-buckling coefficient; the branch-jump regression;
Cobb angle of arcs and sinusoids; conservation, positivity and boundedness of the kinetic fields; wild-type
normalization; time-step refinement; Hueter-Volkmann growth rate; determinism; model identities (normalizing dose,
week-33 window); regime rules and cost helpers; optimizer wrapper; corridor bisection; configuration flags; schemas of
every result file; agreement of stored tables with fresh runs. No test asserts a calibration or empirical outcome.
