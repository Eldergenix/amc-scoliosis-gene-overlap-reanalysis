# CHANGELOG_m20 — M20: three-dimensional, postnatal and closed-loop rod (modelling step, Tier 3)

Tags as in the other step logs: **[DECISION]**, **[CAVEAT]**, **[FAILURE]**, **[DEVIATION]**.
**Parameters are not fitted to data.** Every output of this step is a prediction of a dimensionless model,
conditional on the assumptions listed here; none is a measurement. The step reports no p-value.

## 1. Design (pre-registration) — logged 2026-11-30T13:49:15+00:00 UTC

Written after reading `CHANGELOG_m4.md`, `configs/m4_rod_params.yaml`, `src/amc_sc/rod_*.py`, the roadmap section M20
and the stored M4 results (prior, known results), and after retrieving the growth-chart files (model input; section 1.2).
**No line of M20 model code existed and no M20 simulation had been run when this section was written.**

### 1.1 Question
Pre-registered question: **does a double curve without fusion appear in the 3D, postnatal, closed-loop rod?**
(M4: 0 of 4,680 sweep points.) Reported whichever way it comes out, with the fraction of the sweep in each regime.
Second item: re-examination of the CHRNG-type two-phase course of M4 in the extended model.

### 1.2 Data sources
- No genomic data and no outcome data. Cache parts 1-3 are **not** extracted (not needed).
- Growth curve (model input, cited): CDC 2000 growth charts, LMS tables, median (M) column.
  `https://www.cdc.gov/growthcharts/data/zscore/lenageinf.csv` (length-for-age, 0-35.5 months) and
  `https://www.cdc.gov/growthcharts/data/zscore/statage.csv` (stature-for-age, 24-240 months); cached through the fetch
  adapter as `data/raw/external/m20/cdc_lenageinf.csv` and `m20/cdc_statage.csv` (SHA-256 in the manifest).
  Probe log: first probe 2026-11-30T11:10Z blocked by the proxy (logged in `data/raw/fetch_failures.jsonl`);
  `request_network_access('www.cdc.gov')` granted by the user; both files then retrieved (HTTP 200).
  Sex code 2 (the table with the lower adult median, 163.3 cm) is the primary curve; sex code 1 is a secondary variant.
- One literature value inherited from M4: the receptor switch at gestational week 33 (Latypova 2021; OMIM *100730).
- Every other number is a modelling assumption (flag `modelling_assumption`), a value inherited from the M4
  configuration with its M4 flag, or a numerical setting. The configuration file `configs/m20_rod3d_params.yaml`
  carries the flag of every parameter.

### 1.3 Model (extension of the M4 model as delivered; M4 files are not modified)
Mechanics: the M4 staggered Kirchhoff rod (`rod_model.py`), unchanged: pinned base (twist prevented), roller top on the
e_z axis, moment-free ends, chord-directed muscle resultant with force-length attenuation, asymmetry couple, Winkler
foundation. New ingredients, all through fields the M4 solver already has:

1. **Three dimensions, torsion and twist-bend coupling.** A programmed sagittal curvature kappa_prog,2(s, t) is added
   (intrinsic curvature about d_2). Prenatal: uniform C curve (primary kyphosis) with total angle `sag_pre_deg` = 30 deg.
   Postnatal: profile -cos(2 pi s) (lordosis - kyphosis - lordosis) with thoracic kyphosis `sag_post_deg` = 30 deg
   (amplitude K = sag_post_deg * pi, in rad per L); the two profiles are blended by the upright ramp u(age) below.
   Coupling is geometric (Kirchhoff): with EI_2 = 2 EI_1 and GJ = 0.75 EI_1 (M4 values) a coronal bend of a sagittally
   curved rod produces twist, m_3' = kappa_2 m_1 - kappa_1 m_2. No constitutive coupling term is added (B is diagonal).
   Growth law of the intrinsic Darboux vector (generalizes M4, identical for kappa_prog = 0):
   d kappa0/dt = [eta (kappa - kappa0) - gamma_0 (kappa0 - kappa_prog)] / tau_HV. kappa0(t_start) = kappa_prog.
   The fusion indicator uses |kappa - kappa_prog| in place of |kappa| (identical to M4 for kappa_prog = 0).
2. **Gravity (upright loading after birth).** Dead load along -e_z: supra-pelvic weight W = pi^2 Pi_G (units EI_WT/L^2,
   so Pi_G is the weight in Euler-load units, comparable with Pi_F). A fraction `f_top` = 0.3 (head, upper limbs) acts
   at the uppermost interior node, the rest uniformly per unit length. Isometric scaling (W ~ L^3, Euler load ~ L^2):
   Pi_G(age) = Pi_G_adult * L(age)/L(20 y) * u(age), with the upright ramp
   u(age) = 1 / (1 + exp(-(age - a_up)/w_up)), a_up = 1.0 y, w_up = 0.15 y (assumptions). Before birth Pi_G = 0.
3. **Growth through adolescence; developmental clock.** L(age) = CDC median length (0-24 months) joined to median stature
   (24-240 months); the fractional growth rate g(age) = d ln L/d age is computed within each table (so the
   length/stature offset at 24 months does not enter) and integrated to a continuous L(age)/L(0). All kinetic rates of
   the M4 model (stiffness remodelling, Hueter-Volkmann law, Hif3a/Vegf, fusion) are specified per unit of developmental
   time theta, with d theta/dt = 1 before birth (gestational weeks, as M4) and d theta/d age = g(age)/g_fetal after birth,
   g_fetal = ln(10)/32 per week (M4). **Assumption A-clock:** remodelling is growth-coupled; chronological time enters
   only through the growth-velocity curve. Consequence by construction: curve progression per year is proportional to
   growth velocity. The run ends at age 20 y (end of the CDC table). Postnatal step: `dtheta` = 0.25 developmental
   weeks (number of steps = ceil(Theta_post/0.25), equal steps). Muscle and passive loads keep their M4 isometric scaling
   (Pi_F, Pi_pass constant after birth); mechanotransduction as in M4.
4. **Proprioceptive feedback (stretch reflex) with gain and delay.** Sensor: local strain deviation from the set point
   (kappa_set = (0, kappa_prog,2, 0): straight in the coronal plane, programmed sagittal profile, no twist). Actuator:
   corrective muscle couple proportional to the local passive stiffness, equal gain on the three strain components:
   m_fb(s, t) = -G(t) B(s) [kappa(s, t - tau) - kappa_set(s)], G(t) = G * fb_factor * u(age) (zero before birth).
   Tissue viscoelasticity (Kelvin-Voigt, relaxation time t_v) supplies the fast dynamics, inertia neglected:
   m = B (kappa - kappa0) + t_v B d kappa/dt + m_fb + muscle couple. **Two-time-scale closure (documented
   approximation):** tau and t_v are of the order of seconds or less, growth of the order of years. (i) On the slow
   scale the loop acts without delay: it is exactly equivalent to the M4 rod with stiffness (1 + G) B and intrinsic
   strain (kappa0 + G kappa_set)/(1 + G); stress, Hif3a and the Hueter-Volkmann law use the passive elastic moment
   B (kappa - kappa0) and the total curvature kappa. The foundation tracks the passive stiffness. (ii) On the fast scale
   the linearisation about the slow state is, mode by mode, the scalar delay equation
   t_v da/dt = -k a(t) - G a(t - tau), where k runs over the generalized eigenvalues of the passive tangent stiffness
   relative to the bending-twist stiffness operator. With D = tau/t_v the loop is stable iff G + k_min > 0 (static) and
   [G <= k_min or D < D_c(k_min, G) = arccos(-k_min/G)/sqrt(G^2 - k_min^2)] (Hopf). k_min(t) is computed along every run
   (largest stiffness reduction factor alpha at which det of the Newton matrix changes sign; k_min = 1 - (1 + G) alpha),
   and a run is labelled `feedback_instability` for a delay D if D >= min over ages of D_c.
   (iii) The delay-differential formulation itself is integrated for the full nonlinear rod (BDF2 in fast time, delayed
   couple from the stored history) for verification and for an example beyond onset; it is not run inside the sweep.
5. Genotype maps: the eleven M4 classes with their M4 modifiers. One new modifier `fb_factor` (default 1); the secondary
   variant "PIEZO2 loss with loss of proprioceptive feedback" sets it to 0 (assumption).

Defaults for the non-swept postnatal parameters (central grid values, chosen a priori, not by any run):
Pi_G_adult = 1.0, G = 1.0, sagittal profile on, sex code 2. N_s = 60 (as M4), dt = 0.25 week prenatal (as M4).

### 1.4 Definitions fixed in advance
- Coronal tangent angle of each segment as in M4 (`atan2(d3_x, d3_z)`, unwrapped, linear extrapolation to the end nodes).
  **Total Cobb** = max - min (M4 definition).
- **Curves**: the extended angle sequence is cut at its turning points, found by a peak-valley pass with a reversal
  threshold of 1 deg (smaller reversals are ignored). Each monotone stretch is one curve with Cobb-like angle
  |delta theta| and the sign of delta theta.
- **Double curve** = at least one curve of each sign with angle >= 10 deg (the 10-deg threshold of M4 / Latypova).
- **Fusion** = max over s of the fusion indicator >= 0.05 (M4 threshold).
- **Double curve without fusion (primary indicator)**: run reached age 20 y (not stopped), not `feedback_instability`
  at the delay considered, double curve at age 20 y, max fusion < 0.05.
  Secondary descriptors, reported next to it: the same with a 20-deg threshold; balance ratio = smaller / larger of the
  two largest opposite-sign curves (balanced if >= 0.5); hypotonic flag (Pi_M < 1).
- **Regimes** at age 20 y, applied in this order: `out_of_range` (stopped: Cobb above 150 deg or equilibrium path lost);
  `feedback_instability` (D >= min_t D_c; takes precedence over `out_of_range` when the instability occurs before the
  stop); `homeostatic` (total Cobb < 10 deg and fusion < 0.05); `fusion` (fusion >= 0.05);
  `double_curve_no_fusion`; `single_curve_no_fusion`. The M4 rule order is stored in a second column for comparison.
- 3D descriptors stored per run: axial rotation (angle of the horizontal projection of d_2 from e_x, maximum over s),
  sagittal tangent-angle range, maximum |kappa_3|.

### 1.5 Parameter sweep (fixed before any run)
Main sweep, sagittal profile on, 13 x 4 x 4 x 4 x 2 = 1,664 runs, each evaluated at 5 delays (8,320 regime rows):
- Pi_F (active contractility number at full activation; mechanotransduction tied to it as in M4):
  0.2, 0.4, 0.6, 0.8, 1.0, 1.25, 1.5, 1.75, 2.0, 2.5, 3.0, 4.0, 6.0
- kbar: 1, 2, 6, 9
- Pi_G_adult: 0, 0.5, 1.0, 2.0
- G: 0, 0.5, 1.0, 2.0
- Pi_delta: 0.01, 0.04
- D = tau/t_v (overlay, no extra runs): 0, 0.25, 0.5, 1.0, 2.0
Planar control sub-sweep (sagittal profile off, Pi_delta = 0.01, same other axes): 832 runs.
**The answer to the question is the count of main-sweep rows with the primary indicator**, reported as a fraction of
8,320 rows and of 1,664 runs (any delay), with the regime fractions; the control sub-sweep is reported separately.
Budget rule (fixed now): if the wild-type run takes more than 20 s of wall time, the planar control sub-sweep is
dropped first and Pi_delta = 0.04 second; any such reduction is reported as a deviation.

### 1.6 CHRNG-type course (fixed before any run)
Operational statements, evaluated on the M4 trajectory first (they hold there: 49.2 deg at week 20; +41.9 deg from
week 32 to 33; latest rescue start 16) and then in the extended model:
- C1 collapse by week 20: coronal Cobb(week 20) >= 10 deg with Pi_M(week 20) < 1.
- C2 overload at week 33: Cobb(week 33) - Cobb(week 32) >= 10 deg.
- C3 rescue window: latest start week in {8, 12, 14, 16, 18, 20, 24, 28, 32} of a full rescue of the fetal receptor for
  which Cobb at term is < 10 deg; and, separately, for which total Cobb at age 20 y is < 10 deg with fusion < 0.05.
Variants: (i) M4 as delivered; (ii) 3D prenatal (sagittal on); (iii) extended to age 20 y with the defaults;
(iv) as (iii) with G = 0.

### 1.7 Verification gates and tolerances (fixed before any benchmark is run with M20 code)
- V1 helix (M4 benchmark): elastic strain < 1e-10; end-to-end distance equal to the discrete helix within 1e-10.
- V2 twist (M4 benchmark): |kappa_3 - T/GJ| < 1e-10.
- V3 planar elastica (M4 benchmark), N = 60: relative error of the end slope < 5e-3 at load ratios 1.2 and 1.5;
  observed order >= 1.8 over N = 30, 60, 120.
- V4 M4 regression: with every extension switched off the new integrator reproduces `rod_kinetics.simulate` for WT,
  MYH3_gain, CHRNA1_loss and CHRNG_loss: |delta Cobb(t)| < 1e-6 deg at every stored time.
- V5 gravity statics: axial force of the straight rod under self-weight equals -(P + W_top + w (1 - s)) within 1e-9.
- V6 self-weight buckling: an independent reference solver (continuous eigenproblem, not the rod code) reproduces
  Greenhill's clamped-free value w L^3/EI = (9/4) j^2, j the first zero of J_{-1/3}, within 1e-6 (relative); the
  bifurcation load of the 3D rod under self-weight with the M4 end conditions agrees with that solver within 0.5 % at
  N = 60 and converges with observed order >= 1.8.
- V7 independent 3D solution: for a rod with sagittal intrinsic curvature, coronal couple, axial load and gravity the
  discrete rod agrees with a collocation solution of the continuous Kirchhoff equations (`scipy.integrate.solve_bvp`):
  largest position difference < 2e-3 L at N = 60, order >= 1.8; twist angle likewise.
- V8 twist-bend identity m_3' = kappa_2 m_1 - kappa_1 m_2 on the discrete solution: residual decreasing with order
  >= 1.8, below 1 % of the largest right-hand side at N = 120.
- V9 extended coupled model, mesh and time step: total Cobb at age 20 y for WT, MYH3_gain and CHRNA1_loss changes by
  less than 2 % (or 0.2 deg, whichever is larger) between N = 60 and 120 and between the step pair (0.25, 0.125).
- V10 feedback loop: (a) characteristic roots from the Lambert-W formula agree with an independent root finder within
  1e-8; (b) k_min from the determinant search agrees with the dense generalized eigenproblem within 1e-5 and, for the
  uniform straight rod, with the closed form of the discrete operator within 1e-6; (c) static margin: the closed-loop
  bifurcation load equals (1 + G) n^2 + kbar/n^2 within 0.5 %; (d) **simulated onset**: for the nonlinear rod integrated
  as a delay-differential system, the critical delay found by bisection on the sign of the measured growth rate agrees
  with D_c within 2 %, and frequency and growth rate at +-10 % of D_c agree with the rightmost characteristic root
  within 5 % (of |lambda|); (e) the simulated critical delay converges under time-step refinement with order >= 1.5.
- Determinism: seed 42 (no random number is drawn in the model); `amc_sc.m20.run()` regenerates `results/m20/`
  byte-identically; process count does not affect results.
If a tolerance is not met, the numerical method is corrected (logged as a failure with before/after values); tolerances
are not relaxed without a logged deviation.

### 1.8 Primary test and secondary analyses
- Primary test: none (modelling step). `results/m20/m20_primary_test.json` carries outcome 'not assessable', reason
  'modelling step: verification gates only'.
- Secondary (all model outputs, no p-values): S1 planar control sub-sweep; S2 regime fractions by axis; S3 age at which
  total Cobb first exceeds 10 deg and share of the final angle acquired after age 10 y; S4 feedback corridor
  (min_t D_c per run; fraction unstable per delay); S5 sex-code-1 growth curve for the genotype table;
  S6 axial rotation against Cobb; S7 PIEZO2-loss variant without feedback; S8 extended genotype table (eleven M4 classes).
- No gene-level label, annotation or specificity score is used in this step (rule R2 is not touched).

## 2. Deviations from the design, and when they were made

No sweep had been run when D1-D5 were decided. What had been seen is stated for each. "Design" = section 1 as logged
(design-only snapshot saved as an artifact before any M20 code existed).

- **[DEVIATION] D1 — weight distribution.** Design: a fraction f_top "at the uppermost interior node". A first
  implementation (f_top spread over the top fifth) gave a first-order error in the self-weight buckling load (-1.45 % at
  N = 60) and a non-smooth reference problem. Changed to the smooth density W [(1 - f_top) + f_top 3 s^2]
  (second order, section 3). Seen: verification numbers only. The cell that made this edit was held by the platform
  safety check; the user was asked once (`ask_user`) and approved one resubmission.
- **[DEVIATION] D2 — foundation anchored to the programmed centreline.** Not stated in the design. The first wild-type
  run showed the Winkler foundation (anchored to the straight axis in M4) flattening the programmed sagittal curve at
  the start of the run (sagittal range 23.3 deg instead of 29.5 deg). The foundation force is now -k (r - r_prog).
  Seen: one wild-type run.
- **[DEVIATION] D3 — sagittal balance of the axial resultant (`sag_balanced` = 1).** Not in the design. With D2 but
  without balance, the second wild-type run was not in equilibrium in its programmed shape: the chord-directed
  resultant has a lever arm about a curved centreline, the sagittal curve grew from 32.2 to 68.6 deg before term,
  Pi_E fell to 0.709 and the fusion indicator reached 0.067 at term and 0.118 at age 20 y (wild type labelled `fusion`).
  A couple P y_prog(s) about d_2 (muscle and passive resultant passing through the programmed centreline) is now part
  of the muscle couple; the programmed shape is then an exact equilibrium of the loaded column without asymmetry
  (tested). **This changes a wild-type outcome and was decided after seeing it**; the reason is a modelling
  inconsistency (a reference shape that is not an equilibrium), not the question of this step. The model without the
  balance is kept as a structural variant and was swept in full (section 5).
- **[DEVIATION] D4 — sagittal profiles.** Design: uniform prenatal C curve and postnatal -cos(2 pi s). Against the
  independent collocation solution the 3D rod was accurate (1.6e-4 L at N = 60) but only first-order (observed orders
  0.75 and 0.89): the M4 discretization places the twist constraint on the first segment (s = h/2), which costs one order
  when the intrinsic curvature is non-zero at the pinned end. Profiles that vanish at the ends restore order 2:
  prenatal K (pi/2) sin(pi s), postnatal -K (3 pi/2) sin(3 pi s) (three curves of 30 deg: lordosis, kyphosis, lordosis;
  the design had lordoses of 15 deg). Seen: verification numbers and the wild-type runs above.
  **[CAVEAT]** The M4 rod code is therefore first-order accurate for intrinsic curvature at the pinned end; this did
  not matter in M4 (planar runs).
- **[DEVIATION] D5 — k_min by shift-invert Arnoldi instead of the determinant search.** The determinant search named in
  the design sees only the parity of the number of unstable directions. In verification it returned k_min = 1.000 where
  the dense eigenproblem and the closed form give 0.656 (two eigenvalues crossing within one scan cell, kbar = 4.5); the
  same near-degeneracy occurs at the wild-type load (kbar = 1, total load near 1.25). Runs now use a shift-invert
  Arnoldi iteration with banded solves (agrees with the dense generalized eigenproblem to 1e-13 in the checks;
  deterministic). The determinant search is kept as a cross-check for non-degenerate states. Seen: verification only.
- **[DEVIATION] D6 — analyses added after results had been seen (all labelled in the files).**
  (a) `unbalanced_variant` sweep (1,664 runs; follows from D3). (b) `fusion_locks` variant for the genotype and CHRNG
  tables (growth modulation multiplied by 1 - fusion), added after the first genotype table showed prenatal curves
  regressing after birth. (c) Rescue start weeks 9, 10, 11 (`rescue_grid = added_after_first_look`), added after the
  pre-specified grid placed the window between weeks 8 and 12. (d) Refinement of the runs carrying the primary
  indicator (N = 120; halved step), added after the sweep as a numerical-robustness check. (e) The split of the answer
  by G = 0 / G > 0. (f) Prediction P5 uses runs with total Cobb below 90 deg only (the axial-rotation read-out is
  invalid beyond, see caveats). None of these changes the primary indicator, the grid or the definitions.
- **[DEVIATION] D7 — wording of tolerance V5.** The identity "axial force = -(P + weight above)" holds to 4.4e-15
  against the nodal sums. Against the continuous profile at segment midpoints all segments but the last agree to second
  order; the last segment lacks the half-cell weight of the top node (the M4 discretization has no force row for the top
  node, so that weight sits on the uppermost interior node). The buckling loads converge with order 2.
- **[DEVIATION] D8 — V9 for CHRNA1_loss.** That run loses its equilibrium path after birth (theta = 52.09 developmental
  weeks at N = 60 and 120; 52.18 with the halved step), so there is no state at age 20 y. The refinement comparison uses
  Cobb at term (90.32 / 90.22 / 90.32 deg) and the frozen angle at the stop (146.5 / 146.4 / 148.5 deg; 1.4 %).
- **[DEVIATION] D9 — small items.** The upright ramp is 0.0013 at birth, not exactly 0 (a step of that size in gravity
  and gain). `newton_tol` was written as a string in the M20 configuration file; corrected after the first two
  complete runs (the runs take that value from the M4 configuration; only the copied configuration file changed).
  The publication reference of the CDC growth charts was not retrieved; the data files are cited by URL and hash. The
  sex coding of the CDC files was not read from documentation; code 2 is the table with the lower adult median.
- **[DEVIATION] D10 — session restart.** The lead stopped and resumed this step once (no progress for more than 35
  minutes; kernel state lost, files intact). Nothing was lost: the first complete run had finished in the background.
  A second cell (the one writing this log) was also held by the platform safety check; the user approved one resubmission.
- Budget rule of section 1.5: not triggered (wild-type run 1.3 to 2.4 s). No grid reduction; nothing subsampled.

## 3. Verified mathematics (`results/m20/verification.json`; tolerances of section 1.7)

| gate | observed | tolerance | met |
|---|---|---|---|
| V1 helix (M4 benchmark) | elastic strain 2.8e-14; end-to-end vs discrete helix 0.0e+00 | 1e-10 | yes |
| V2 twist (M4 benchmark) | 2.4e-14 | 1e-10 | yes |
| V3 planar elastica, N = 60 | end-slope error 1.89e-03 (load ratio 1.2), 1.42e-03 (1.5); orders 2.00, 1.98, 2.00, 1.99 | 5e-3; order >= 1.8 | yes |
| V4 M4 regression (extensions off) | max abs difference of Cobb(t): 0.0e+00 deg for WT, MYH3_gain, CHRNA1_loss, CHRNG_loss | 1e-6 deg | yes |
| V5 gravity statics | 4.4e-15 against nodal sums (see D7) | 1e-9 | yes |
| V6 self-weight buckling | Greenhill (9/4) j^2 = 7.837347; collocation solver 4.9e-08; 3D rod at N = 60: 1.05e-04, 1.76e-04, 1.54e-04; orders 1.99, 2.00, 1.99, 2.00, 1.98, 2.00 | 1e-6; 0.5 %; order >= 1.8 | yes |
| V7 independent 3D collocation solution | position error at N = 60: 2.21e-05, 4.28e-05, 7.78e-05 L (u = 0, 0.5, 1); orders 1.99, 1.99, 2.00, 2.00, 2.00, 2.00; frame orders 1.96, 1.98, 1.98, 1.99, 1.99, 2.00 | 2e-3 L; order >= 1.8 | yes |
| V8 twist-bend identity | residual / largest right-hand side at N = 120: 1.91e-03; orders 1.94, 1.93; discrete torsional balance 7.5e-14 | 1 %; order >= 1.8 | yes |
| V9 extended model, N 60 -> 120 and step 0.25 -> 0.125 | WT: 3.0e-05 / 5.4e-04 (age 20 y); MYH3_gain: 0.019 / 0.0055 (i.e. 0.029 / 0.008 deg), at term 0.0048 / 0.00005; CHRNA1_loss: at term 0.0011 / 0.00000, frozen state 0.0007 / 0.0137 (D8) | 2 % or 0.2 deg | yes |
| V10a Lambert-W roots vs collocation of the delay operator | 8.6e-13 over 80 cases | 1e-8 | yes |
| V10b k_min: Arnoldi vs dense vs closed form | <= 1e-12 in the gate tests; determinant search fails in the degenerate case (D5) | 1e-5; 1e-6 | yes (method changed, D5) |
| V10c static margin (1 + G) n^2 + kbar / n^2 | largest relative error 5.1e-04 | 0.5 % | yes |
| V10d simulated onset, straight uniform rod (N = 20, G = 1.5, k_min = -0.500) | D_c linear 0.8704; simulated 0.8716 at 20 steps per delay (0.13 %); roots at 0.9 and 1.1 D_c within 0.10 % of abs(lambda) | 2 %; 5 % | yes |
| V10d simulated onset, curved 3D rod under gravity (N = 20, G = 1.5, k_min = -0.331) | D_c linear 0.9215; simulated 0.9229 (0.15 %); roots within 0.11 % | 2 %; 5 % | yes |
| V10e time-step refinement of the simulated onset (10, 20, 40 steps per delay) | errors 5.22e-03, 1.32e-03, 3.42e-04 (uniform), 6.40e-03, 1.51e-03, 3.42e-04 (curved); orders 1.99, 1.95, 2.08, 2.15 | order >= 1.5 | yes |
| Determinism | three complete runs of `amc_sc.m20.run()`: runs 1 and 2 byte-identical in all 15 files; after the two last edits (D9 configuration typo, P5 range) run 3 byte-identical to the regenerated state in all 15 files; 6 worker processes | byte-identical | yes |

- In the simulated-onset cases the passive column is unstable (k_min < 0) and is held by the reflex; the rod is integrated
  as a delay-differential system (BDF2; each step one M4 equilibrium solve). Growth rate and frequency of the measured
  deviation: uniform case at 0.9 D_c -0.1113 + 1.5163 i against -0.1101 + 1.5170 i; at 1.1 D_c
  0.0817 + 1.3210 i against 0.0829 + 1.3212 i (per t_v).
- Closed-form statements used by the model and tested: D_c(k, G) = arccos(-k/G)/sqrt(G^2 - k^2) increases with k (the
  smallest k is the critical mode); D_c -> 1/G as k -> -G; a passively unstable mode (k < 0) can be stabilized by some
  gain iff D < 1/|k|. No novelty is claimed for these.
- The 3D check cases carry real coupling: total Cobb 15.2 to 15.5 deg with axial rotation 0.5 to 2.6 deg.
- **[CAVEAT]** The bisection that locates the simulated onset has a resolution of 1e-4 D_c, so the finest errors (3.4e-4)
  are close to it and the last order estimate is approximate.

## 4. The answer to the pre-registered question (`results/m20/double_curve_answer.json`, `sweep_regimes.parquet`)

**Main sweep (3D, postnatal): 5 of 8320 run-delay rows (0.06 %) and 1 of 1664 runs (0.06 %) end as a double curve without fusion; 0 of 1248 runs with the reflex loop closed (G > 0) and 1 of 416 runs without it (G = 0).**

- The one run: Pi_F = 0.2, kbar = 9, Pi_G = 1.0, G = 0, Pi_delta = 0.04. It is hypotonic (Pi_M = 0.4, Pi_E = 0.19),
  has strong lateral support, carries gravity and has **no reflex loop**. Curves at age 20 y: 51.6 deg and 25.0 deg of
  opposite sign (balance ratio 0.48, i.e. not "balanced" by the 0.5 rule), fusion indicator 0.011, axial rotation
  14.2 deg, total Cobb above 10 deg from age 11.4 y. The 20-deg version of the indicator holds for it as well.
- Its neighbours on the grid: Pi_delta = 0.01 gives 17.0 and 8.5 deg (second curve below 10 deg); G = 0.5, Pi_F = 0.4 and
  Pi_G = 0.5 are homeostatic; Pi_G = 2 and kbar = 6 are S-shaped but lose their equilibrium path before age 20 y
  (`out_of_range`, not classified). So the double curve occupies a thin band between homeostasis and runaway.
- Refinement of the indicator runs (added, D6d):

| sweep | resolution | curve + (deg) | curve - (deg) | fusion | indicator |
|---|---|---|---|---|---|
| main | N=60, step 0.25 (sweep) | 51.64 | 25.04 | 0.011 | True |
| main | N=120, step 0.25 | 51.13 | 24.91 | 0.010 | True |
| main | N=60, step 0.125 | 52.30 | 25.35 | 0.011 | True |
| planar_control | N=60, step 0.25 (sweep) | 28.86 | 16.74 | 0.000 | True |
| planar_control | N=120, step 0.25 | 28.49 | 16.57 | 0.000 | True |
| planar_control | N=60, step 0.125 | 29.41 | 17.06 | 0.000 | True |

- Planar control (sagittal profile off, 832 runs): 1 run, the same point with Pi_delta = 0.01
  (28.9 and 16.7 deg, balance ratio 0.58, no rotation). Unbalanced-sagittal variant (1,664 runs): 0.
- Double curves **with** fusion at age 20 y: 6 main-sweep runs. Runs that stopped before age 20 y with a double shape
  at the stop (not classified): 8.
- Reading: in this model the reflex loop removes the double curve rather than producing it; the one occurrence is an
  open-loop, gravity-loaded, hypotonic column on a stiff lateral support, where the second buckling mode is the
  preferred one (kbar > 4, as in M4) and growth ends before the curve reaches the fusion criterion. **One grid point
  of 1,664 is not evidence that the model explains idiopathic-like double curves.**

Regimes of the main sweep (1,664 runs; delay overlay 8,320 rows):

| | homeostatic | fusion | single curve, no fusion | double curve, no fusion | feedback instability | stopped (out of range) |
|---|---|---|---|---|---|---|
| runs, D = 0 | 1100 (66.1 %) | 455 (27.3 %) | 29 (1.7 %) | 1 (0.1 %) | 0 | 79 (4.7 %) |
| run-delay rows | 5058 (60.79 %) | 1959 (23.55 %) | 133 (1.60 %) | 5 (0.06 %) | 796 (9.57 %) | 369 (4.44 %) |
| planar control, rows (4,160) | 2848 (68.46 %) | 664 (15.96 %) | 76 (1.83 %) | 5 (0.12 %) | 395 (9.50 %) | 172 (4.13 %) |
| unbalanced variant, rows (8,320) | 4479 (53.83 %) | 2479 (29.80 %) | 37 (0.44 %) | 0 (0.00 %) | 834 (10.02 %) | 491 (5.90 %) |

Fraction of closed-loop runs (G > 0) whose reflex loop becomes unstable at some age, by gain and delay D = tau / t_v:

| G | D = 0.25 | D = 0.5 | D = 1 | D = 2 |
|---|---|---|---|---|
| 0.5 | 0.0 % | 0.0 % | 0.0 % | 0.0 % |
| 1 | 0.0 % | 0.0 % | 0.0 % | 36.5 % |
| 2 | 0.0 % | 0.0 % | 54.8 % | 100.0 % |

- Main sweep by M4 rule order (for comparison with M4): {'homeostatic': np.int64(1100), 'hypercontractile_fusion': np.int64(443), 'out_of_range': np.int64(79), 'hypotonic_collapse': np.int64(30), 'single_curve': np.int64(12)}.
- Curved end states (total Cobb >= 10 deg, run completed): 260 of 1,664 runs; 234 passed 10 deg before birth,
  26 after birth (ages 1.4 to 14.0 y, median 9.0 y).
- Stops in the main sweep: 79 runs (75 equilibrium path lost, 4 Cobb above 150 deg). Largest Newton residual
  1.00e-10; 0 runs with a branch flag.

## 5. Other model outputs (predictions conditional on the assumptions; not measurements)

### Genotype classes in the extended model (`genotype_mapping_extended.csv`; every map is an assumption inherited from M4)

Total Cobb in degrees; "term" = gestational week 40, "20 y" = end of run; variants in the last five columns give
Cobb at 20 y (or at the stop).

| class | M4 term | term | fusion term | 20 y | fusion 20 y | axial rot. | min D_c | regime (D = 0) | planar | G = 0 | fusion locks | unbalanced | sex code 1 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| WT | 0.7 | 0.8 | 0.00 | 0.4 | 0.00 | 0.1 | 1.69 | homeostatic | 0.4 | 8.2 | 0.4 | 0.7 | 0.4 |
| CHRNA1_loss | 91.8 | 90.3 | 0.01 | 146.5 | 0.84 | 106.7 | 1.68 | out_of_range | 148.9 | 145.7 | 148.4 | 146.1 | 146.8 |
| CHRNG_loss | 79.3 | 81.3 | 0.91 | 1.1 | 0.99 | 0.1 | 1.17 | fusion | 0.7 | 136.2 | 55.2 | 1.4 | 0.8 |
| ZC4H2_loss | 3.5 | 11.0 | 0.00 | 51.3 | 0.00 | 8.0 | 1.05 | single_curve_no_fusion | 54.7 | 148.1 | 51.3 | 131.8 | 50.3 |
| PIEZO2_loss | 130.2 | 129.2 | 1.00 | 145.5 | 1.00 | 108.7 | 1.69 | out_of_range | 146.0 | 145.8 | 144.4 | 145.1 | 145.5 |
| PIEZO2_loss_no_feedback | – | 129.2 | 1.00 | 145.8 | 1.00 | 103.9 | inf | out_of_range | 146.1 | 145.8 | 147.0 | 144.1 | 146.5 |
| PIEZO2_gain | 0.3 | 0.4 | 0.00 | 0.2 | 0.00 | 0.0 | 2.63 | homeostatic | 0.2 | 0.6 | 0.2 | 0.2 | 0.2 |
| MYH3_gain | 67.3 | 71.2 | 1.00 | 1.5 | 1.00 | 0.2 | 1.22 | fusion | 1.2 | 110.4 | 33.2 | 1.7 | 1.3 |
| TNNI2_gain | 1.9 | 72.0 | 0.98 | 9.1 | 1.00 | 1.3 | 1.12 | fusion | 0.5 | 126.7 | 58.9 | 32.5 | 4.3 |
| FBN2_haploinsufficiency | 3.7 | 13.5 | 0.00 | 1.2 | 0.00 | 0.2 | 1.23 | homeostatic | 1.1 | 130.2 | 1.2 | 103.1 | 1.2 |
| COL6A1_loss | 1.7 | 2.6 | 0.00 | 1.1 | 0.00 | 0.2 | 1.22 | homeostatic | 1.1 | 149.0 | 1.1 | 106.2 | 1.1 |
| FGFR3_gain | 0.7 | 0.7 | 0.00 | 0.2 | 0.00 | 0.0 | 2.22 | homeostatic | 0.2 | 0.9 | 0.2 | 0.2 | 0.2 |

- Wild type: homeostatic; the passive column at age 20 y is close to static instability (k_min = 0.112) and the reflex
  loop tolerates delays up to D = 1.69 t_v.
- In three dimensions the prenatal picture changes for two classes that were homeostatic in M4: TNNI2_gain
  (72.0 deg at term, fusion 0.98; M4 1.95 deg) and FBN2 haploinsufficiency (13.5 deg at term; M4 3.67 deg).
- ZC4H2-type loss of drive: 11.0 deg at term, 51.3 deg at 20 y without fusion, axial rotation 8.0 deg (a progressive
  postnatal single curve; M4: homeostatic).
- **[CAVEAT] Prenatal curves regress after birth in the primary model** (CHRNG-type 81.3 -> 1.1 deg, MYH3-type
  71.2 -> 1.5 deg, TNNI2-type 72.0 -> 9.1 deg) although their fusion indicator is near 1: the fusion indicator has no
  mechanical effect (as in M4), the reflex holds the column straight and the growth law relaxes the intrinsic curvature.
  With fused levels keeping their shape (`fusion_locks`) the curves persist (55.2, 33.2, 58.9 deg). Neither variant is
  fitted; the clinical persistence of congenital curves is reproduced only by the variant.
- CHRNA1-type and PIEZO2-type loss: equilibrium path lost in childhood (`out_of_range`), with or without the reflex.
- Without the reflex (G = 0) every class that was curved at term, and the FBN2, COL6A1 and ZC4H2 classes, end with large
  curves under gravity (110 to 149 deg at age 20 y or at the stop); the wild type stays at 8.2 deg.
- Rescue of the CHRNG-type class from weeks 8 to 11 also gives an acceptable state at age 20 y (Cobb 0.4 deg, fusion
  at most 0.025); from week 12 the fusion indicator exceeds 0.05 (0.51).

### CHRNG-type course (`chrng_course.csv`, `chrng_summary.csv`)

| variant | Cobb week 20 | week 32 → 33 | term: Cobb / fusion | 20 y: Cobb / fusion | latest rescue start, pre-specified grid | with added weeks 9-11 |
|---|---|---|---|---|---|---|
| m4_as_delivered | 49.2 | 89.8 → 131.8 | 79.3 / 0.89 | – | 16 | 16 |
| prenatal_3d | 54.2 | 88.5 → 130.4 | 81.3 / 0.91 | – | 8 | 11 |
| extended_default | 54.2 | 88.5 → 130.4 | 81.3 / 0.91 | 1.1 / 0.99 | 8 | 11 |
| extended_no_feedback | 54.2 | 88.5 → 130.4 | 81.3 / 0.91 | 136.2 / 1.00 | 8 | 11 |
| extended_fusion_locks | 54.2 | 88.5 → 130.4 | 82.0 / 0.91 | 55.2 / 1.00 | 8 | 11 |

- C1 (collapse by week 20) and C2 (overload at the receptor switch) hold in every variant.
- C3: Cobb at term by rescue start week in the 3D model (M4 in brackets): 8: 0.8 (0.7); 9: 0.8 (0.7); 10: 0.8 (0.7); 11: 0.9 (0.7); 12: 36.9 (0.8); 14: 54.2 (1.5); 16: 58.4 (7.5); 18: 60.8 (24.5); 20: 62.8 (37.1); 24: 67.3 (52.3); 28: 71.9 (63.4); 32: 78.7 (75.5); 33: 81.3 (79.3).
  **The rescue window closes at week 11 in the 3D model (week 16 in M4).** A rescue from week 12 on reloads a softened
  column as in M4, but the buckled 3D state does not recover before term (36.9 deg, fusion 0.48, axial rotation 14 deg).
  The end state at age 20 y is acceptable (Cobb < 10 deg, fusion < 0.05) for the same start weeks (latest 8 on the
  pre-specified grid).
- After birth the untreated CHRNG-type curve regresses in the primary model, persists with `fusion_locks` (55.2 deg) and
  collapses without the reflex (136.2 deg): see the caveat above.

### Predictions (`predictions.csv`: prediction, assumptions, measurement that would test it)

| id | prediction | model value | kind |
|---|---|---|---|
| P1 | A double curve (two opposite-sign coronal curves, each >= 10 deg) without fusion at skeletal maturity occurs in a small part of the swept parameter space of the 3D, postnatal rod | 5 of 8320 run-delay rows; 1 of 1664 runs (0 of 1248 with reflex gain G > 0, 1 of 416 with G = 0); planar control 1 of 832 runs; unbalanced-sagittal variant 0 of 1664 runs | pre-registered question |
| P2 | The reflex loop can hold a passively unstable column only if the delay is shorter than the e-folding time of the passive instability: |k_min| tau / t_v < 1; for a given gain the largest stable delay is arccos(-k_min/G)/sqrt(G^2 - k_min^2) t_v | exact for the linearized loop; nonlinear rod integration agrees within 0.15 % (20 steps per delay) | verified mathematics |
| P3 | Fraction of closed-loop runs in which the reflex loop becomes unstable at some age, by delay D = tau/t_v | D=0: 0.0 %; D=0.25: 0.0 %; D=0.5: 0.0 %; D=1: 18.3 %; D=2: 45.5 % | sweep result |
| P4 | Among runs that pass 10 deg after the first year of life, the median share of the final angle acquired after age 10 y | 62.8 % of the final angle (26 runs) | by construction |
| P5 | Coronal curves in the 3D model carry axial rotation through geometric twist-bend coupling with the sagittal profile | 0.150 deg of axial rotation per deg of total Cobb angle (least-squares slope over 132 runs with 10 deg <= total Cobb < 90 deg at age 20 y) | sweep result |
| P6 | CHRNG-type course in the extended model: hypotonic collapse by week 20 and overload at the receptor switch persist in 3D; the rescue window closes earlier than in M4 | Cobb(week 20) 54.2 deg (M4 49.2); week 32 -> 33: 88.5 -> 130.4 deg; latest rescue start with Cobb(term) < 10 deg on the pre-specified grid: week 8 (M4: week 16); with the added weeks 9-11: week 11 | re-examination of an M4 prediction |
| P7 | After birth, with the default reflex gain, prenatal curves of the CHRNG-, MYH3- and TNNI2-type classes regress in the primary model, because the fusion indicator has no mechanical effect; with fused levels keeping their shape they persist | CHRNG-type total Cobb at age 20 y: 1.1 deg (primary), 55.2 deg (fusion-locks variant), 136.2 deg (no reflex) | model limitation made explicit |
| P8 | Class maps that were homeostatic at term can progress after birth: ZC4H2-type loss of drive | total Cobb 11.0 deg at term, 51.3 deg at age 20 y, fusion 0.000, axial rotation 8.0 deg | genotype map (assumption) |

### Growth curve (`growth_curve.csv`, `data/processed/m20_growth_curve.parquet`)
CDC median, sex code 2: velocity 14.6 cm/y at 1 y, 7.1 at 5 y, 5.4 at 10 y, 7.2 at 12 y, 1.0 at 15 y. The whole postnatal period
is 16.78 developmental weeks (68 steps); the first year of life takes 5.6 of them and ages 10 to 15 y 2.2.
**[CAVEAT]** Cross-sectional medians flatten the individual pubertal spurt; stature stands in for spine length.

## 6. Caveats

- **[CAVEAT]** Parameters are not fitted to data. Two inputs are cited (CDC growth medians; receptor switch at week
  33); everything else is an assumption or a numerical setting. Outputs are dimensionless and cannot be converted to
  forces, delays in seconds or doses.
- **[CAVEAT]** Assumption A-clock makes progression follow growth velocity by construction (prediction P4 is not an
  emergent result).
- **[CAVEAT]** The reflex model is the simplest one with a gain and a delay: local, proportional, equal gain on
  bending and twist, no saturation, no adaptation of the set point, one delay for all levels. The delay acts only
  through the stability of the fast loop; a run flagged `feedback_instability` says that the quasi-static closure
  fails, not what the column does afterwards.
- **[CAVEAT]** k_min counts real eigenvalues; the dense eigenproblem showed no complex ones in the states checked.
- **[CAVEAT]** End conditions are those of M4 (pinned pelvis, head on the gravity line, moment-free ends). A clamped
  pelvis or a free head was not modelled; compensatory curves forced by a level head are therefore absent.
- **[CAVEAT]** The axial-rotation and sagittal-range read-outs are meaningless once a tangent passes the horizontal
  (total Cobb above about 90 deg; e.g. the 107 deg "rotation" of CHRNA1_loss); kappa_3 is the twist measure there.
- **[CAVEAT]** The fusion indicator has no mechanical effect in the primary model (see section 5).
- **[CAVEAT]** D3 was decided after a wild-type outcome had been seen.
- **[CAVEAT]** Sweep axes not varied: Pi_E scale, sagittal angle, f_top, upright age, growth curve (sex code 1 only in
  the genotype table). The answer holds for the grid of section 1.5, not for the whole parameter space.
- No gene-level label was used; rule R2 (skeletal-lineage stopping rule) is not touched. AMC-only genes are not used
  as negatives anywhere in this step.

## 7. Files

- Code: `src/amc_sc/rod3d.py`, `rod_feedback.py`, `rod_postnatal.py`, `rod_postnatal_phase.py`, `rod3d_verify.py`,
  `m20.py`; `scripts/run_m20.py` (launcher with stage selection; `scripts/run_milestone.py m20` also works);
  `configs/m20_rod3d_params.yaml`; `tests/test_m20.py`. No existing file was modified except `data/raw/MANIFEST.json`
  and `data/raw/fetch_failures.jsonl` (both through the fetch adapter).
- Results: `results/m20/` (15 files); `data/processed/m20_growth_curve.parquet`; `results/gates/m20.json`.
- Raw: `data/raw/external/m20/cdc_lenageinf.csv` (11,232 bytes), `cdc_statage.csv` (66,087 bytes); manifest entries in
  `data/raw/MANIFEST_m20_entries.json`; the two failure-log lines of the blocked first probe in
  `data/raw/fetch_failures_m20.jsonl`. Cache parts 1-3 were not extracted.
- Environment: conda env `amcsc` unchanged; **no package added** (no `requirements_m20.txt`).
- Run: `AMC_SC_JOBS=6 python scripts/run_m20.py` takes about 13 minutes. Worker processes start from the shell
  launcher; inside a notebook kernel the process pool does not start (set `AMC_SC_JOBS=1` there).

## 8. Gate

`python scripts/gate.py m20`: **45 tests, 0 failures, 0 errors, 0 skipped -> gate passed** (about 40 s).
The suite covers: configuration flags and identity of inherited values; CDC cache against the manifest; growth table;
curve decomposition, double-curve definition and regime rules on synthetic input; helix, twist and elastica
benchmarks; M4 regression; gravity statics; Greenhill and Euler references; self-weight buckling convergence;
independent 3D collocation solution; twist-bend identity; programmed shape as unloaded shape and as loaded
equilibrium; closed-loop equivalence; stiffness scaling; Lambert-W roots; critical-delay properties; k_min three ways;
static margin; simulated onset against the linear margin (straight and curved rod) with time-step order; invariants,
symmetry, planarity and determinism of the coupled model; refinement; the pre-registered grid; schemas of every result
file; agreement of stored rows with fresh runs. No test asserts a model outcome.
