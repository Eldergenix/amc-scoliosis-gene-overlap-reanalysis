# CHANGELOG_m22 — Step M22: cross-bridge model and the variant-to-spine chain (modelling step, Tier 3)

**This is a modelling step.** It produces predictions conditional on stated assumptions and passes on verification
gates only. No p-value is produced. `results/m22/m22_primary_test.json` records outcome "not assessable", reason
"modelling step: verification gates only". Every rod parameter is a dimensionless modelling assumption of M4
(`configs/m4_rod_params.yaml`); nothing is fitted to data. Research hypotheses only.

## 1. DESIGN (pre-registration)

design_logged_utc: **2026-11-30T18:09:19Z**

This section was written before any kinetic measurement, any genotype-phenotype pair and any chain output existed in
this step. Section 1.11 (addendum) is reserved for the assignment of the retrieved measurements to the measurement
types of 1.4; it is written and saved after the kinetic sources are retrieved and BEFORE any phenotype source is
searched and before the M21 table is used together with any label (rule R1).

### 1.1 What had been seen when this design was written (disclosure)

- `CHANGELOG_m4.md`, `CHANGELOG_m19.md`, parts of `CHANGELOG_m20.md` (genotype table, CHRNG course, predictions),
  `configs/m4_rod_params.yaml`: the M4 corridor 0.370 < Pi_F < 1.706, the M4 class maps (MYH3_gain: beta = 2.0,
  a calibration value; TNNI2_gain: beta = 1.5, H_basal = 0.3), their regimes in M4 and M20.
- Summaries of M12 and M21 in the task text and the project notes: M12 primary not supported (MYH3 vertebral-fusion
  versus distal-arthrogryposis positions); M21 primary carried by RYR1; "MYH3 alone" ddG contrast about -0.08 kcal/mol.
  So any comparison of a monotone function of the M21 ddG with the M12 MYH3 labels is NOT an unseen test.
- Schemas (column names) of `data/processed/m21_variant_stability.parquet` and `m12_allele_labels.parquet`, each read
  separately; two FBN2 rows of the M21 table were printed (they carry label columns; no MYH3 or TNNI2 row was read).
  `results/m21/benchmark_s669.csv` (ThermoMPNN RMSE 1.5167 kcal/mol on S669; a property of the predictor).
- Unverified prior expectation of the agent (from general knowledge, NOT used as a value anywhere): published work on
  distal-arthrogryposis MYH3 variants reports changed ATPase and relaxation; scoliosis is described in
  Freeman-Sheldon syndrome. Whether these statements hold, and for which variants, is established only from sources
  retrieved in this step.

### 1.2 Question

Given measured cross-bridge kinetics of specific variants of embryonic myosin (MYH3) and of TNNI2, which value of the
rod force parameter (M4 `beta`, the sarcomere gain) and which curve regime does the M4 / M19 / M20 rod model predict,
how uncertain is that prediction, and which link of the chain
(M21 stability -> kinetics -> cross-bridge force -> rod force parameter -> regime) carries the uncertainty?

### 1.3 Cross-bridge model (scheme fixed here)

**Scheme: two-state, strain-dependent model of A. F. Huxley (1957).** n(x, t) = fraction of cross-bridges attached at
strain x; 1 - n detached. With shortening velocity v >= 0 and activation a(t) in [0, 1]:

    dn/dt - v dn/dx = a(t) f(x) (1 - n) - g(x) n
    f(x) = f1 x / h on 0 <= x <= h, 0 elsewhere;   g(x) = g1 x / h for x >= 0,   g(x) = g2 for x < 0
    force per cross-bridge site  F = kappa * integral x n dx / h   (unitary force kappa h at x = h)

Parameters: attachment f1, detachment g1 (working range) and g2 (negative strain), stroke h, stiffness kappa.
Derived: lambda = f1 + g1; isometric attached fraction ("duty ratio in the working range") F1 = f1 / lambda.
The rate constants of the scheme are derived in the code documentation from the equations above (no constant is
taken from the 1957 paper or from memory). Closed forms used as analytic limits (derived in `src/amc_sc/xbridge.py`):

- isometric steady state n = F1 on [0, h]; F0 = kappa h F1 / 2;
- isometric rise from rest: F(t)/F0 = 1 - R(lambda t), R(z) = 2 [1 - exp(-z)(1 + z)] / z^2;
- relaxation after activation is switched off: F(t)/F0 = R(g1 t); half-times t_half = c / lambda and c / g1 with R(c) = 1/2;
- isometric turnover per site in the working range J = f1 g1 / (2 lambda) (in units of sites of width h);
- steady shortening (force-velocity relation of the scheme), phi = lambda h / 2:
  P/P0 = 1 - (v/phi)(1 - exp(-phi/v)) [1 + (1/2)(lambda/g2)^2 (v/phi)];
- periodic rectangular activation (on for T_on, off for T_off): periodic state of every strain bin in closed form,
  cycle-averaged force by Gauss-Legendre quadrature in x.

Numerical solver (for verification and for protocols without closed form): two populations (attached, detached) per
strain bin; Strang splitting with exact two-state relaxation and exact advection (shift by one cell per step, dx = v dt;
unattached sites enter at the upper edge).

### 1.4 Mapping of published measurements to model parameters (fixed here, by measurement type)

Every measurement is used as a ratio mutant / wild type from the SAME source and preparation. Dimensionless WT
reference: lambda_w = 1, f1w = F1w, g1w = 1 - F1w. F1w is not measured for fetal human muscle: **assumption grid
F1w in {0.1, 0.25, 0.5, 0.8}, central value 0.5**; all grid values are reported. A verified solution duty ratio of
wild-type embryonic myosin, if retrieved, is added as one more labelled grid value (it is an unloaded value and does
not replace the grid). g2w = 4 lambda_w (assumption; enters the force-velocity relation only); g2 of a mutant is
scaled like g1.

Measurement types and their use (phi = mutant / WT ratio):
- **D (detachment), phi_g = g1m / g1w.** Accepted proxies, in this order of preference: D1 relaxation rate (or inverse
  relaxation time) of activated myofibrils, fibres or muscle; D2 ADP-release rate constant of actomyosin;
  D3 ATP-induced dissociation of actomyosin (second-order constant or maximum rate); D4 actin sliding velocity
  (assumption: detachment-limited sliding). The most preferred available proxy is the central choice; all available
  proxies enter the uncertainty propagation as a discrete choice.
- **J (cycle flux), phi_J.** J1 actin-activated ATPase (kcat or Vmax); J2 basal or other ATPase only if J1 is absent
  (flagged). Assumption: the isometric turnover of the scheme scales like the solution ATPase.
- **R (rate of force development), phi_lambda** = ratio of k_act or k_tr.
- **S (maximal specific isometric force), phi_S**: a direct measurement of the model output.
- **C (calcium sensitivity; thin-filament variants, TNNI2)**: shift of pCa50 and Hill coefficient from the same source;
  activation ratio at the operating point where the WT is half activated (assumption grid of WT activation
  {0.2, 0.5, 0.8}, central 0.5); activation multiplies f1. Without a reported Hill coefficient: not modelled.
- Parameter solution in units of lambda_w: case A (D and J): g1m = phi_g g1w; f1m = Jm g1m / (g1m - Jm) with
  Jm = phi_J F1w (1 - F1w); **infeasible when phi_J F1w >= phi_g (reported as infeasible, never clipped)**.
  Case B (D and R, no J): f1m = phi_lambda - g1m (> 0 required). Case C (only J): under-determined; two bounding
  hypotheses are both reported (only f1 changes; only g1 changes), no central value. Case D-only: f1 unchanged
  (flagged). Unitary force and site number are unchanged (ratio 1) unless measured.
- Model force ratio phi_F = [f1m / (f1m + g1m)] / F1w. Where S exists, phi_S is reported next to phi_F as an internal
  consistency check of the kinetics -> force link, and a chain variant "S" uses phi_S directly.
- A variant is modelled only if at least one of D, J, R, S (or C for thin-filament variants) is verified against the
  retrieved source text (verbatim sentence or table cell stored). Values that could not be verified are not used.
- **Species and preparation.** Primary chain: human MYH3 / TNNI2 protein or human muscle preparations. Measurements
  on orthologous or model-organism myosin carrying the corresponding substitution are recorded and modelled as
  separate rows flagged `orthologous_model`; they are not pooled with the human rows.

### 1.5 From cross-bridge force to the rod force parameter (assumptions, fixed here)

- **Mixing (A-mix).** For measurements on pure mutant protein and a dominant variant, the fraction of mutant heads is
  m = 0.5 (central; range 0.25-0.75 in the uncertainty propagation); recessive / homozygous: m = 1. Mutant and
  wild-type heads are independent force generators: force = (1 - m) F_w + m F_m. For patient-derived preparations
  (already a mixture) the measured ratio is used as it is (m = 1 on the mixture).
- **Activation pattern.** A-tet (central): sustained activation; beta = isometric force ratio of the mixture.
  A-int: periodic rectangular activation with (T_on, T_off) lambda_w in {(2, 2), (2, 20), (20, 2), (20, 20)};
  beta = ratio of cycle-averaged forces. The fetal activation pattern is unknown: all five are reported.
- **Rod force parameter.** beta enters the M4 model as the class modifier `beta` (all other modifiers wild type; for
  TNNI2 a second row with the M4 assumption H_basal = 0.3 is added). As in M4, mechanotransduction follows the
  delivered force (Pi_M = Pi_M_WT x beta), so beta < 1 lowers load and stiffening together.
- **Force rise time.** The cross-bridge half-rise and half-relaxation times are reported in units of 1 / lambda_w
  (and in seconds only where the source gives an absolute wild-type rate). The rod's force-onset time `tau_kick`
  (M4: 1 week) is a developmental time; it is NOT derived from the cross-bridge rise time. It stays at the M4 value in
  point predictions and is varied over the M19 range (0.5-16 weeks) in the uncertainty propagation. The ratio of the
  two time scales is reported where an absolute rate is available.
- **Regime.** M4 rules unchanged (`regime_rules` of the M4 configuration, state at term). Model levels: L1' (M19
  lumped amplitude model; used for the Monte Carlo), L0 (full M4 rod; every point prediction), M20 (3D, postnatal,
  reflex; central point predictions, primary model and `fusion_locks` variant; regime at age 20 y by the M20 rules).

### 1.6 Chain entry from M21 stability (assumption, fixed here)

Applies to MYH3 and TNNI2 missense substitutions in `data/processed/m21_variant_stability.parquet` (ThermoMPNN ddG,
status ok). Only predictor columns of that table are read until 1.11 is saved. Two mapping assumptions, both reported:
- **M-A (loss by instability).** Functional fraction of mutant heads q = 1 / (1 + exp((ddG - m_s) / RT)), T = 310.15 K,
  R from scipy.constants; stability margin m_s in {2, 4, 6} kcal/mol (assumption grid, not literature values; central 4);
  kinetics of the folded fraction unchanged. Then phi_F = q (beta <= 1 by construction).
- **M-B (empirical link, assessed here).** For the variants that have both a verified measurement and an M21 ddG:
  least-squares line through the origin of ln(phi) on ddG, separately for phi_g, phi_J and phi_S; slope, residual SD,
  leave-one-out prediction error. Used for other variants (with its prediction interval) only if at least 3 measured
  variants exist for that quantity; otherwise "M-B not assessable" for that quantity. This is a description of how
  much of the measured kinetic change the predicted stability explains; it is not a test.
- ddG uncertainty: Normal(0, 1.5167 kcal/mol) (S669 RMSE of ThermoMPNN from `results/m21/benchmark_s669.csv`).

### 1.7 Uncertainty propagation and link attribution (fixed here)

Links (input groups): (1) `measurement` (log-normal error of each ratio from the reported SD/SEM; if no error is
reported, an assumed coefficient of variation of 0.2, flagged); (2) `xbridge_form` (F1w grid; choice among available
detachment proxies); (3) `mixing` (m uniform on 0.25-0.75; fixed for m = 1 cases); (4) `activation` (five patterns,
equal weight); (5) `rod` (the 24 parameters of the M4 sensitivity list, log-uniform within a factor 1.5, plus tau_kick
log-uniform on 0.5-16 weeks); for the M21 entry also (6) `ddG_error` and (7) `stability_mapping` (m_s grid or M-B
prediction error). Outputs: Y1 = ln(beta); Y2 = Cobb angle at term (L1'); Y3 = indicator "not homeostatic".
Variance-based first-order and total-order indices per link by the pick-freeze (Saltelli / Jansen) estimators with
grouped inputs, N = 1024 base samples, seed 42; bootstrap 95 % intervals (1,000 resamples) for the indices.
**The dominant link is the one with the largest total-order index for Y3; for Y1 it is reported separately** (the rod
link cannot enter Y1). If Y3 has zero variance for a variant, the dominant link for the regime is "none (regime
certain under the stated ranges)". Reported per variant: median and 5-95 % range of beta; probability of each regime.
The ranges are assumption ranges, not data-based priors; the probabilities are properties of those ranges.

### 1.8 Validation attempt (fixed here; outcome sources not yet searched)

- **Pairs.** A pair = one amino-acid substitution with (i) a modelled prediction from verified human measurements
  (1.4, primary chain) and (ii) a retrieved source that states, per variant, how many carriers had scoliosis among
  those examined (verbatim sentence or table cell stored). Variant label: "scoliosis reported" (>= 1 carrier) or
  "explicitly absent" (>= 3 examined carriers, none with scoliosis). A missing statement is NOT "no scoliosis".
- **V1 (the validation attempt).** Predicted class = "curve" if the central point prediction (L0, A-tet, F1w = 0.5,
  m as in 1.5) is not homeostatic, else "no curve". Statistic: concordance (share of pairs with matching class) with
  exact (Clopper-Pearson) 95 % interval and Cohen's kappa. **Minimum: 8 pairs with at least 3 in each reported class;
  otherwise "not assessable".** No p-value.
- **V1s (severity).** If at least 6 variants have >= 5 examined carriers each: Spearman correlation of the predicted
  Cobb angle at term with the per-variant scoliosis frequency, bootstrap interval; otherwise not assessable.
- **V2 (secondary, flagged "not unseen").** M21-entry chain (M-A, central) for MYH3 positions against the M12 entity
  classes vertebral_fusion versus distal_arthrogryposis ("both" and unlabelled excluded): AUROC of the predicted beta
  with a bootstrap interval, minimum 5 positions per class, no p-value. Under M-A it is a monotone function of the
  M21 ddG, whose MYH3 contrast with these labels has been seen (1.1); it is reported as a description only.
- Dimensional calibration is out of scope (parked item P1). AMC-only genes are not used as negatives in this step.
  No cell-type specificity score is used (rule R2 not engaged).

### 1.9 Literature retrieval (fixed here)

- Source: Europe PMC REST (`www.ebi.ac.uk/europepmc`), through `amc_sc.fetch` (cached, SHA-256 in the manifest).
  Kinetic queries (run first): K1 `(MYH3 OR "embryonic myosin") AND (ATPase OR kinetics OR "cross-bridge" OR relaxation
  OR "force") AND (mutation OR variant OR "Freeman-Sheldon" OR arthrogryposis)`; K2 `TNNI2 AND (arthrogryposis OR
  mutation) AND ("calcium sensitivity" OR ATPase OR force OR contractility)`. Screening on title and abstract:
  include a record if it reports a quantitative kinetic or mechanical measurement of a specific MYH3 / TNNI2
  substitution against a wild-type control. Reference lists of included papers may add records (logged).
- Full text: Europe PMC open-access XML; if a paper is not in the open-access subset, the platform's article tool
  (publisher APIs) is tried once and the retrieved file is registered in the manifest; if neither works, only numbers
  stated verbatim in the abstract are used and the paper is flagged `abstract_only`.
- Phenotype queries (run only after 1.11 is saved): P1 `MYH3 AND scoliosis AND (genotype OR phenotype OR cohort OR
  "natural history" OR "case series")`; P2 `TNNI2 AND scoliosis AND (genotype OR phenotype OR cohort OR family)`;
  plus the PMIDs attached to MYH3 / TNNI2 alleles in `data/processed/m12_allele_labels.parquet` for the modelled
  variants. Screening: per-variant spine status as defined in 1.8.

### 1.10 Verification gates and tolerances (fixed here; not to be widened)

- X1 isometric steady state, rise and relaxation of the numerical solver against the closed forms: relative error
  <= 1e-8 (exact two-state updates).
- X2 force-velocity relation: numerical steady shortening against the closed form at v / v_max in
  {0.1, 0.25, 0.5, 0.75, 0.9} for F1w in {0.25, 0.5, 0.8}: |P_num - P_exact| / P0 <= 2e-3 at 2,000 cells per h, and the
  error decreases under refinement (400, 1,000, 2,000 cells) with observed order >= 0.9. P(v_max) = 0 to 1e-10 for the
  root of the closed form; P -> P0 as v -> 0.
- X3 conservation: attached + detached = 1 in every strain bin at every step to 1e-12; 0 <= n <= 1.
- X4 periodic activation: closed form against brute-force time stepping to the periodic state, relative error <= 1e-8;
  limits T_on -> infinity (F0) and T_off -> infinity (0).
- X5 parameter solution: round trip (f1m, g1m) -> (phi_g, phi_J, phi_lambda) to 1e-12; infeasible cases raise.
- X6 variance decomposition: estimator against the analytic indices of a linear-additive test function and of the
  Ishigami function, |error| <= 0.05 at N = 8,192 (seed 42).
- X7 rod link: the L1' regime equals the L0 regime at every point prediction that is further than 2 % (in beta) from a
  corridor edge; disagreements nearer to an edge are listed, not hidden.
- X8 reproducibility: `amc_sc.m22.run()` regenerates every file under `results/m22/` offline, byte-identically.
- X9 source verification: every verbatim quote in `variant_kinetics_sources.csv` occurs in the cached source file
  (whitespace-normalized) and contains the stored value.
If a gate fails the failure is reported and the gate test fails; tolerances stay as written.

### 1.11 Addendum (assignment of retrieved measurements) — see below, with its own time stamp

### 1.12 Outputs

`results/m22/variant_kinetics_sources.csv`, `chain_predictions.csv`, `predictions.csv`, `m22_primary_test.json`,
plus `xbridge_verification.json`, `uncertainty_by_link.csv`, `stability_entry_predictions.csv`,
`stability_kinetics_link.csv`, `validation_pairs.csv`, `validation_summary.json`, `literature_screening.csv`.
Seed 42. `amc_sc.m22.run()` regenerates all of them offline from the cache.

## 1.11 ADDENDUM — assignment of the retrieved kinetic measurements (written before any phenotype source was searched)

addendum_logged_utc: **2026-11-30T18:50:22Z**

State when written: kinetic sources retrieved and read; no cross-bridge code run; no chain output; no phenotype query
run; the M21 table not read beyond its schema. Two hand calculations had been made while reading (disclosed): the
case-B solution for the Racca values at F1w = 0.5 (model force ratio about 1.4) and the feasibility condition of case A
for the Liu values (infeasible for R672H at F1w >= 0.26, for R672C at F1w >= 0.67). The design of 1.3-1.10 is unchanged.

**Retrieval.** K1: 755 records, K2: 223 records (Europe PMC, 2026-11-30); 909 unique. A regular-expression pre-filter
on title + abstract (gene or disease term AND kinetic term AND variant term) left 43 records, which were read
(title, abstract); the other 866 unique records were NOT read individually (declared reduction of the screening).
Full texts requested: 9 papers. Reference lists added one record (Robinson et al. 2007, PMID 17194691).

**Deviations from 1.9 made during retrieval (no outcome seen):**
- D-a. For Racca et al. 2015 and Bell et al. 2021 Europe PMC returned HTTP 500 for the full-text XML (not in the
  open-access subset), and the platform article tool returned a file that holds only the abstract. NCBI efetch
  (db=pmc) also returned no body. The article pages at `pmc.ncbi.nlm.nih.gov` (PubMed Central, the repository of
  record for both papers) were then fetched through the adapter and are the verified sources. Not in 1.9.
- D-b. Table 1 of Walklate et al. 2016 exists only as an image (`cdn.ncbi.nlm.nih.gov`, cached and hashed). Its cells
  were read from the image. Gate X9 (verbatim quote in the cached text) cannot apply to these cells; for each a
  corroborating text sentence of the same paper is stored and X9 is applied to that sentence. The text gives the same
  ATPase Vmax values as the table; for ADP release the text gives the WT value (22 s-1) and "reduced to one-third" for
  R672H; the R672C and T178I ADP-release cells are corroborated only by "little changed" and by the duty ratios quoted
  in the text (0.18, 0.008), which reproduce them within 10 %.
- D-c. Measurement type **U (unitary displacement)** added: single-molecule step size ratio (Liu et al. 2024).
  Use: phi_u multiplies the unitary force (stroke h scaled, stiffness unchanged: assumption). Central predictions
  include U where it was measured; the prediction without U is reported next to it.

**Assignments (primary chain: human MYH3).** Ratios are mutant / WT of the same source.
| row | variant | source, preparation | types used | central case |
|---|---|---|---|---|
| H1 | R672C | Walklate 2016, recombinant human embryonic S1 (pure mutant), 20 C | J1 Vmax; D2 ADP release k'+5; D3 K'1k'+2 | A (D2, J1), m = 0.5 |
| H2 | R672H | same | J1; D2; D3 | A, m = 0.5 |
| H3 | T178I | same | J1; D2; D3 | A, m = 0.5 |
| H4 | R672C | Liu 2024, recombinant human embryonic S1 (pure mutant) | J1 kcat (30 C); D2 single-molecule detachment rate k0 (23 C; the source equates it with ADP release); D4 sliding velocity (23 C); U step size | A (D2, J1) with U, m = 0.5 |
| H5 | R672H | same | J1; D2; D4; U | A with U, m = 0.5 |
| H6 | R672C | Racca 2015, myofibrils of adult muscle from two affected individuals (a mixture; embryonic myosin is a minor component of adult muscle) | D1 kREL,slow (central: the source relates it to cross-bridge detachment) and kREL,fast (alternative); R kACT (individual DA2A-1 only); S myofibril specific force (n-weighted mean of the two individuals) | B (D1, R), m = 1 on the mixture |
- Two sources report R672C and R672H; rows are kept per source and are not pooled.
- Verified solution duty ratios of the wild type, added as labelled grid values for the rows of the same source:
  Walklate 2016: 0.33 (Vmax / k'+5); Liu 2024: 0.028 (kcat / k0 at 30 C). The central value stays F1w = 0.5.
- Relaxation of patient muscle cells (4-fold longer t50) is recorded in the sources table but not used (the source
  states that bath-exchange relaxation is diffusion-limited).

**Orthologous-model rows (Drosophila myosin carrying the substitution; flagged, not pooled, not in V1):**
O1 T178I, O2 R672C, O3 Y583S (Rao 2019: J1 actin-stimulated Vmax, D4 motility; purified myosin; m = 0.5);
O4 F437I (Guo 2020: J1, D4; m = 0.5); O5 T178I/+ (Bell 2021, heterozygous fibres, mixture: D1 jump-muscle relaxation
rate, central the value of the results text, alternative the value of the abstract; S net active isometric tension);
O6 Y583S/+ (Bell 2021: S only). The apparent rate 2 pi b of sinusoidal analysis is recorded but is not one of the
measurement types of 1.4 and is not used.

**Not modelled (no verified numeric measurement):** TNNI2 (Robinson et al. 2007 is closed access: Europe PMC has no
full text, the article tool found none; the abstract states increased calcium sensitivity without a number);
Das et al. 2019, Whittle et al. 2020 and Vogel et al. 2024 (values only in figures; no numeric sentence or table cell
for a specific substitution in the retrieved text).

**Consequence for 1.8, stated before the phenotype search.** The primary chain holds three distinct substitutions
(R672C, R672H, T178I). V1 needs 8 pairs and V1s needs 6 variants: both are **not assessable whatever the phenotype
literature contains**. The phenotype queries P1 and P2 are still run, to record the per-variant spine status of the
modelled variants as a descriptive table.

## 2. Execution notes and deviations ("seen" = results had been seen when the change was made)

- **[DEVIATION, session]** The session was interrupted once by a connection failure of the model service and resumed by the lead.
  Kernel state was lost; files were intact. Nothing was carried over from memory: the curated tables were re-read and every
  result file was produced by the runner afterwards. No design decision was changed because of the interruption.
- **[DEVIATION, session]** Two commands were held because the platform safety check could not run: the cell that writes
  sections 2-11 of this file from the result files, and a re-run of the gate after a formatting-only correction of the table in
  section 8. Neither was resubmitted or routed around; the user was asked once for each and approved both.
- **[DEVIATION D-a, D-b, D-c]** See the addendum 1.11 (PubMed Central article pages for two papers; Table 1 of Walklate 2016 read
  from the cached image; measurement type U added). All made before any chain output and before the phenotype search.
- **[REDUCTION, screening]** Kinetic queries: 755 + 223 records, 909 unique; only the 43 records passing a regular-expression pre-filter were
  read. Phenotype queries: 179 + 90 records; the 17 passing the pre-filter were read (title, abstract). Records outside the
  pre-filter were not read individually; a relevant paper whose abstract lacks the gene, kinetic or variant terms would be missed.
- **[REDUCTION, phenotype sources, seen (V1 already known to be not assessable)]** The PMIDs attached to the modelled alleles in the M12
  table were NOT followed (named in 1.9). Read instead: the abstract of the Freeman-Sheldon genotype-phenotype study
  (PMID 25256237; full text closed: article tool found none), the cached kinetic papers, and two open-access MYH3 phenotype papers
  (PMC8847563, PMC13408948), neither of which mentions R672C, R672H or T178I. The per-variant spine table (section 8) is therefore
  possibly incomplete; it cannot change the V1 outcome, which is fixed by the number of modelled substitutions (three).
- **[CORRECTION, gate X1, before reporting]** The first reference for the isometric steady state used a finite time (the approach
  to the steady state of this scheme is algebraic, 2 / (lambda t)^2); it now uses t = 1e12. With 20,000 cells per stroke the
  relaxation error at t = 40 / lambda was 9.4e-08 (midpoint quadrature of the force integral, order
  2.00); the gate is evaluated at 100,000 cells. The tolerance 1e-8 was not changed.
- **[DEVIATION, numerics]** The steady shortening state of the numerical scheme is computed by one sweep along the characteristic
  instead of time marching: the first verification run with time marching at 2,000 cells per stroke was interrupted after ten
  minutes. A test shows that sweep and time marching give the same state (difference below 1e-14). Lower grid edge where
  n < exp(-20).
- **[DEVIATION, numerics, after the first test run]** Small-argument series of R(z) extended (to z^6, used for |z| < 0.01); the closed
  form lost digits near z = 0.001 (error 2e-10). No result file changed (the light stages regenerate byte-identically; tested).
- **[ADDITION, uncertainty, seen]** A wild-type reference row (beta = 1) and two paired read-outs (share of non-homeostatic wild-type
  columns at the same rod samples; share of samples whose regime differs from the wild type at the same rod parameters) were
  added after the first propagation showed that the wild type itself leaves the homeostatic regime in part of the rod samples.
  The ranges of 1.7 were not changed.
- **[DECISION, uncertainty]** Samples for which the scheme has no solution are dropped (complete case over the base points of the
  variance decomposition); the dropped share is reported per row. Not stated in 1.7. The chain variant in the propagation is K
  (with the step size where measured); rows with a measured force only use that force.
- **[DECISION]** M-B is calibrated on the only source with three measured substitutions (Walklate 2016) and applied to MYH3 only.
  For V2, substitutions at one position and of one class are averaged.
- **[SCOPE]** Full-rod (L0) runs: all 241 distinct force parameters of the feasible point predictions. M20 runs: central rows and
  measured-force rows, primary model and `fusion_locks` variant. Seconds are given only where a source reports an absolute rate
  used here (kACT, section 5). The second TNNI2 row of 1.5 (H_basal = 0.3) does not exist because TNNI2 is not modelled.
- **[FILES]** `data/raw/MANIFEST.json` gained 32 entries through the fetch adapter (copy: `data/raw/MANIFEST_m22_entries.json`);
  the adapter also appended two lines to `data/raw/fetch_failures.jsonl` (copy: `data/raw/fetch_failures_m22.jsonl`). Two abstract-only
  files returned by the platform article tool were registered with `fetch.register_local`. No other existing file was modified.
  No cache part was extracted. No package was installed; conda env `amcsc` unchanged.
- Probes (`data/processed/m22_source_probes.json`): www.ebi.ac.uk (Europe PMC), eutils.ncbi.nlm.nih.gov, pmc.ncbi.nlm.nih.gov,
  cdn.ncbi.nlm.nih.gov: all reachable; no host was blocked and none was requested.

## 3. Verified mathematics (`results/m22/xbridge_verification.json`; tolerances of 1.10)

| gate | statement | tolerance | observed | outcome |
|---|---|---|---|---|
| X1 | isometric steady state, rise and relaxation of the solver against the closed forms (F1w 0.25, 0.5, 0.8; seven times) | 1e-8 | 3.7e-09 | met |
| X2 | force-velocity relation: solver against closed form at 5 velocities x 3 duty ratios, 2,000 cells per stroke | 2e-3 | 4.5e-08 | met |
| X2 | observed order under refinement 400 -> 2,000 cells | >= 0.9 | 1.76 (smallest) | met |
| X2 | P(v_max) = 0 | 1e-10 | 0.0e+00 | met |
| X3 | attached + detached = 1 in every strain bin at every step | 1e-12 | 1.3e-14; attached fraction within [0, 0.8] | met |
| X4 | periodic activation: closed form against stepping (12 cases) | 1e-8 | 1.2e-15 | met |
| X5 | parameter solution round trip | 1e-12 | 2.2e-16 | met |
| X6 | variance decomposition against analytic indices (additive function, Ishigami function; N = 8,192) | 0.05 | asserted in the gate | met |
| X7 | lumped (L1') regime equals full-rod (L0) regime at point predictions further than 2 % from a corridor edge | equality | 290 of 290 point predictions agree (all distances) | met |
| X8 | two complete runs byte-identical | equality | 13 of 13 files (`data/processed/m22_run_hashes.json`) | met |
| X9 | every quote in the cached source and containing the value | all | 38 of 38 measurements (table-image cells through their corroborating sentence) | met |

Scheme constants derived here: R(c) = 1/2 at c = 1.091579; unloaded shortening velocity v_max / (h lambda) =
2.040 (F1w 0.25), 2.040 (F1w 0.5), 2.040 (F1w 0.8) with g2 = 4 lambda.

## 4. Verified measurements (`results/m22/variant_kinetics_sources.csv`, 38 rows; `sources_not_modelled.csv`)

Used rows (ratio = mutant / wild type of the same source; CV by the delta method):

| row | variant | source | type and quantity | mutant | wild type | units | ratio | CV | use | form |
|---|---|---|---|---|---|---|---|---|---|---|
| H1 | p.R672C | Walklate2016 (PMID 26945064) | J1 actin-activated ATPase Vmax | 3.5 ± 0.05 | 7 ± 0.15 | s-1 | 0.500 | 0.03 | central | table_image |
| H1 | p.R672C | Walklate2016 (PMID 26945064) | D2 ADP release from acto-S1, k'+5 | 18.6 ± 1.1 | 22 ± 1.8 | s-1 | 0.845 | 0.10 | central | table_image |
| H1 | p.R672C | Walklate2016 (PMID 26945064) | D3 ATP-induced dissociation of acto-S1, K'1k'+2 | 2.2 ± 0.5 | 9.4 ± 1 | uM-1 s-1 | 0.234 | 0.25 | alternative | table_image |
| H2 | p.R672H | Walklate2016 (PMID 26945064) | J1 actin-activated ATPase Vmax | 1.3 ± 0.05 | 7 ± 0.15 | s-1 | 0.186 | 0.04 | central | table_image |
| H2 | p.R672H | Walklate2016 (PMID 26945064) | D2 ADP release from acto-S1, k'+5 | 7.4 ± 0.2 | 22 ± 1.8 | s-1 | 0.336 | 0.09 | central | table_image |
| H2 | p.R672H | Walklate2016 (PMID 26945064) | D3 ATP-induced dissociation of acto-S1, K'1k'+2 | 4.5 ± 0.3 | 9.4 ± 1 | uM-1 s-1 | 0.479 | 0.13 | alternative | table_image |
| H3 | p.T178I | Walklate2016 (PMID 26945064) | J1 actin-activated ATPase Vmax | 0.2 ± 0.008 | 7 ± 0.15 | s-1 | 0.029 | 0.05 | central | table_image |
| H3 | p.T178I | Walklate2016 (PMID 26945064) | D2 ADP release from acto-S1, k'+5 | 25.7 ± 0.5 | 22 ± 1.8 | s-1 | 1.168 | 0.08 | central | table_image |
| H3 | p.T178I | Walklate2016 (PMID 26945064) | D3 ATP-induced dissociation of acto-S1, K'1k'+2 | 3.3 ± 0.2 | 9.4 ± 1 | uM-1 s-1 | 0.351 | 0.12 | alternative | table_image |
| H4 | p.R672C | Liu2024 (PMID 38377203) | J1 actin-activated ATPase kcat | 6.5 ± 0.4 | 8.8 ± 0.6 | s-1 | 0.739 | 0.09 | central | text |
| H4 | p.R672C | Liu2024 (PMID 38377203) | D2 single-molecule actin-detachment rate at zero load, k0 (the source equates it with ADP release) | 74 ± 5 | 150 ± 14 | s-1 | 0.493 | 0.12 | central | text |
| H4 | p.R672C | Liu2024 (PMID 38377203) | D4 actin sliding velocity (in vitro motility) | 337 ± 5 | 1473 ± 28 | nm/s | 0.229 | 0.02 | alternative | text |
| H4 | p.R672C | Liu2024 (PMID 38377203) | U single-molecule step size d | 2.1 ± 0.3 | 5.5 ± 0.3 | nm | 0.382 | 0.15 | central | text |
| H5 | p.R672H | Liu2024 (PMID 38377203) | J1 actin-activated ATPase kcat | 4.3 ± 0.3 | 8.8 ± 0.6 | s-1 | 0.489 | 0.10 | central | text |
| H5 | p.R672H | Liu2024 (PMID 38377203) | D2 single-molecule actin-detachment rate at zero load, k0 (the source equates it with ADP release) | 19 ± 2 | 150 ± 14 | s-1 | 0.127 | 0.14 | central | text |
| H5 | p.R672H | Liu2024 (PMID 38377203) | D4 actin sliding velocity (in vitro motility) | 170 ± 2 | 1473 ± 28 | nm/s | 0.115 | 0.02 | alternative | text |
| H5 | p.R672H | Liu2024 (PMID 38377203) | U single-molecule step size d | 0.7 ± 0.3 | 5.5 ± 0.3 | nm | 0.127 | 0.43 | central | text |
| H6 | p.R672C | Racca2015 (PMID 25740846) | D1 slow-phase relaxation rate kREL,slow | 0.14 ± 0.02 | 0.47 ± 0.09 | s-1 | 0.298 | 0.24 | central | text |
| H6 | p.R672C | Racca2015 (PMID 25740846) | D1 fast-phase relaxation rate kREL,fast (from time to 50 % relaxation) | 0.49 ± 0.05 | 1.08 ± 0.18 | s-1 | 0.454 | 0.20 | alternative | text |
| H6 | p.R672C | Racca2015 (PMID 25740846) | R rate of force generation kACT (individual DA2A-1) | 0.21 ± 0.02 | 0.41 ± 0.07 | s-1 | 0.512 | 0.20 | central | text |
| H6 | p.R672C | Racca2015 (PMID 25740846) | S maximum specific force of myofibrils, individual DA2A-1 | 14.8 ± 4.6 | 12.7 ± 2.7 | mN/mm2 | 1.165 | 0.38 | central | text |
| H6 | p.R672C | Racca2015 (PMID 25740846) | S maximum specific force of myofibrils, individual DA2A-2 | 8.5 ± 1.6 | 12.7 ± 2.7 | mN/mm2 | 0.669 | 0.28 | central | text |
| O1 | p.T178I | Rao2019 (PMID 30379605) | J1 actin-stimulated Mg-ATPase Vmax | 0.63 ± 0.17 | 1.74 ± 0.37 | s-1 | 0.362 | 0.12 | central | xml_table |
| O1 | p.T178I | Rao2019 (PMID 30379605) | D4 in vitro actin sliding velocity | 2.53 ± 0.22 | 5.08 ± 0.73 | um/s | 0.498 | 0.06 | central | xml_table |
| O2 | p.R672C | Rao2019 (PMID 30379605) | J1 actin-stimulated Mg-ATPase Vmax | 2.22 ± 0.61 | 1.74 ± 0.37 | s-1 | 1.276 | 0.14 | central | xml_table |
| O2 | p.R672C | Rao2019 (PMID 30379605) | D4 in vitro actin sliding velocity | 2.67 ± 0.16 | 5.08 ± 0.73 | um/s | 0.526 | 0.05 | central | xml_table |
| O3 | p.Y583S | Rao2019 (PMID 30379605) | J1 actin-stimulated Mg-ATPase Vmax | 1.14 ± 0.26 | 1.74 ± 0.37 | s-1 | 0.655 | 0.11 | central | xml_table |
| O3 | p.Y583S | Rao2019 (PMID 30379605) | D4 in vitro actin sliding velocity | 3.25 ± 0.41 | 5.08 ± 0.73 | um/s | 0.640 | 0.07 | central | xml_table |
| O4 | p.F437I | Guo2020 (PMID 32799913) | J1 actin-stimulated Mg-ATPase Vmax | 0.19 ± 0.054 | 1.682 ± 0.365 | s-1 | 0.113 | 0.15 | central | xml_table |
| O4 | p.F437I | Guo2020 (PMID 32799913) | D4 in vitro actin sliding velocity | 3.19 ± 0.48 | 7.11 ± 0.72 | um/s | 0.449 | 0.07 | central | xml_table |
| O5 | p.T178I | Bell2021 (PMID 33524372) | D1 jump-muscle relaxation rate kRel, relative to control (results text) | 0.91  | 1  | ratio | 0.910 | 0.20 (assumed) | central | text |
| O5 | p.T178I | Bell2021 (PMID 33524372) | D1 jump-muscle relaxation rate, relative to control (abstract) | 0.84  | 1  | ratio | 0.840 | 0.20 (assumed) | alternative | text |
| O5 | p.T178I | Bell2021 (PMID 33524372) | S net active isometric tension (IFM fibres) | 0.9 ± 0.27 | 0.77 ± 0.21 | mN/mm2 | 1.169 | 0.41 | central | text |
| O6 | p.Y583S | Bell2021 (PMID 33524372) | S net active isometric tension (IFM fibres) | 0.9 ± 0.36 | 0.77 ± 0.21 | mN/mm2 | 1.169 | 0.48 | central | text |

- Human sources: Walklate et al. 2016 (doi:10.1074/jbc.m115.707489), Liu et al. 2024 (doi:10.1073/pnas.2315472121), Racca et al. 2015
  (doi:10.1093/hmg/ddv084). Drosophila sources (orthologous model): Rao et al. 2019, Guo et al. 2020, Bell et al. 2021.
- Wild-type solution duty ratios used as extra grid values: 0.33 (Walklate 2016), 0.028 (Liu 2024).
- **Not modelled:** TNNI2 (no number retrievable), and three MYH3-related papers without numeric values in the text
  (`sources_not_modelled.csv`). MYH3 is therefore the only gene in the chain.

## 5. Chain: point predictions (`results/m22/chain_predictions.csv`, 342 rows; conditional on the assumptions of 1.4-1.5)

M4 corridor of the wild-type column: 0.370 < Pi_F < 1.706 (Pi_F = beta x 1). M4 calibration value of the MYH3-type class: beta = 2.0.

**Central predictions** (F1w = 0.5, sustained activation, preferred detachment proxy, 50 % mutant heads for recombinant protein,
step size included where measured):

| row | variant | source | case | duty ratio of mutant | isometric force ratio (pure mutant) | half-rise time ratio | half-relaxation time ratio | beta | full rod: Cobb at term (deg) / regime | M20: Cobb term → 20 y (deg) / regime | measured force ratio |
|---|---|---|---|---|---|---|---|---|---|---|---|
| H1 | p.R672C | Walklate2016 | A | 0.296 | 0.591 | 1.67 | 1.18 | 0.796 | 0.69 / homeostatic | 0.76 → 0.42 / homeostatic | n/a |
| H2 | p.R672H | Walklate2016 | A | 0.276 | 0.552 | 4.30 | 2.97 | 0.776 | 0.69 / homeostatic | 0.77 → 0.42 / homeostatic | n/a |
| H3 | p.T178I | Walklate2016 | A | 0.012 | 0.024 | 1.69 | 0.86 | 0.512 | 1.16 / homeostatic | 1.47 → 1.12 / homeostatic | n/a |
| H4 | p.R672C | Liu2024 | A | 0.749 | 0.572 | 1.02 | 2.03 | 0.786 | 0.69 / homeostatic | 0.76 → 0.42 / homeostatic | n/a |
| H5 | p.R672H | Liu2024 | A | no solution at F1w = 0.5 (phi_J F1w = 0.2443 >= phi_g = 0.1267: flux exceeds the detachment rate) | – | – | – | – | – | – | – |
| H6 | p.R672C | Racca2015 | B | 0.709 | 1.418 | 1.95 | 3.36 | 1.418 | 1.04 / homeostatic | 1.28 → 0.43 / homeostatic | 0.927 |
| O1 | p.T178I | Rao2019 | A | 0.364 | 0.727 | 2.56 | 2.01 | 0.864 | 0.68 / homeostatic | 0.75 → 0.39 / homeostatic | n/a |
| O2 | p.R672C | Rao2019 | A | no solution at F1w = 0.5 (phi_J F1w = 0.6379 >= phi_g = 0.5256: flux exceeds the detachment rate) | – | – | – | – | – | – | – |
| O3 | p.Y583S | Rao2019 | A | 0.512 | 1.024 | 1.53 | 1.56 | 1.012 | 0.70 / homeostatic | 0.78 → 0.38 / homeostatic | n/a |
| O4 | p.F437I | Guo2020 | A | 0.126 | 0.252 | 3.90 | 2.23 | 0.626 | 0.82 / homeostatic | 0.93 → 0.58 / homeostatic | n/a |
| O5 | p.T178I | Bell2021 | D_only | 0.524 | 1.047 | 1.05 | 1.10 | 1.047 | 0.71 / homeostatic | 0.80 → 0.38 / homeostatic | 1.169 |
| O6 | p.Y583S | Bell2021 | S_only | n/a | n/a | n/a | n/a | 1.169 | 0.78 / homeostatic | 0.89 → 0.38 / homeostatic | 1.169 |

- **No central prediction leaves the corridor.** The central force parameters lie between 0.512 and 1.418; the full rod and
  the 3D postnatal rod stay homeostatic in every case (also with the `fusion_locks` variant). The M4 class value beta = 2.0, which
  was a calibration, is not supported by the kinetics measured for these substitutions under the central assumptions.
- For recombinant protein (rows H1-H4) the scheme gives a force **loss** (beta 0.51-0.80): the measured ATPase falls more than the
  detachment rate, so the attachment rate and with it the attached fraction fall. For patient myofibrils (H6) it gives a force
  **gain** (beta 1.42): detachment slows more (3.4-fold) than force development.
  The two kinds of preparation therefore point in opposite directions inside the same scheme.

**Dependence on the assumption grid** (kinetics-derived chain; feasible assumption sets):

| row | variant | source | chain variant | feasible sets | beta range | not homeostatic (full rod) | regimes |
|---|---|---|---|---|---|---|---|
| H1 | p.R672C | Walklate2016 | K | 28 | 0.66 – 1.57 | 0 | – |
| H2 | p.R672H | Walklate2016 | K | 30 | 0.65 – 0.78 | 0 | – |
| H3 | p.T178I | Walklate2016 | K | 30 | 0.50 – 0.54 | 0 | – |
| H4 | p.R672C | Liu2024 | K | 23 | 0.79 – 1.12 | 0 | – |
| H4 | p.R672C | Liu2024 | K_without_U | 23 | 1.25 – 2.11 | 4 | hypercontractile_fusion |
| H5 | p.R672H | Liu2024 | K | 17 | 0.75 – 1.82 | 1 | hypercontractile_fusion |
| H5 | p.R672H | Liu2024 | K_without_U | 17 | 2.43 – 10.83 | 17 | hypercontractile_fusion |
| H6 | p.R672C | Racca2015 | K | 24 | 1.03 – 7.39 | 14 | hypercontractile_fusion, single_curve |
| O1 | p.T178I | Rao2019 | K | 20 | 0.74 – 0.87 | 0 | – |
| O2 | p.R672C | Rao2019 | K | 10 | 1.71 – 2.40 | 10 | hypercontractile_fusion, single_curve |
| O3 | p.Y583S | Rao2019 | K | 20 | 1.01 – 1.09 | 0 | – |
| O4 | p.F437I | Guo2020 | K | 20 | 0.55 – 0.63 | 0 | – |
| O5 | p.T178I | Bell2021 | K | 24 | 1.02 – 1.17 | 0 | – |

- Feasibility: the scheme has no solution where the measured flux ratio times F1w exceeds the detachment ratio
  (H1: 28 of 30 sets feasible; H4: 46 of 60 sets feasible; H5: 34 of 60 sets feasible; O2: 10 of 20 sets feasible). Solution ATPase and single-molecule detachment of
  R672H (Liu 2024) are incompatible with a wild-type attached fraction of 0.5 or more in this scheme.
- A curve is predicted for H6 (patient myofibrils) at F1w <= 0.25 under every activation pattern, and at F1w = 0.5 or 0.8 only under
  intermittent patterns with long pauses (`int_2_20`; at 0.5 also `int_20_20`). For the Liu rows a curve is predicted when the
  measured step-size reduction is left out; with it, in one assumption set only (R672H, F1w = 0.25, `int_2_20`, beta 1.82).
  Which of these holds in fetal muscle has not been measured.
- Internal consistency where force was measured in the same preparation: H6 model force ratio 1.42 against measured
  0.93 (CV 0.30); O5 1.05 against 1.17 (CV 0.41). The measured-force chain variant gives beta
  0.93 for H6 (homeostatic). Unloaded velocity, not used in the central solution: model 0.19 against measured
  0.23 for R672C (Liu 2024).
- **Force rise time.** Half-time of force development from the measured kACT (single exponential): control 1.69 s, R672C
  3.30 s. The rod's onset time constant is 1 week = 604,800 s, 3.6e+05 times longer. The cross-bridge rise time
  cannot inform the rod's `tau_kick`; the M4 / M19 statement about the rate of force onset concerns developmental time.
- **[CAVEAT]** Orthologous rows (Drosophila myosin) are shown for comparison only. O2 (R672C in Drosophila myosin: ATPase not
  reduced, velocity halved) has no solution at F1w >= 0.5 and gives beta 1.7-2.4 at lower F1w, unlike the human-protein rows
  for the same substitution.

## 6. Uncertainty by link (`uncertainty_summary.csv`, `uncertainty_by_link.csv`; N = 1,024 base points, lumped rod model)

**Probabilities are properties of the assumption ranges of 1.7, not data-based.**

| row | variant | source | infeasible share | beta 5 % / median / 95 % | P(not homeostatic) | same, wild type at the same rod samples | regime differs from wild type | dominant link, ln beta | dominant link, regime |
|---|---|---|---|---|---|---|---|---|---|
| WT | wild type | definition | 0.00 | 1.00 / 1.00 / 1.00 | 0.130 | 0.130 | 0.000 | none | rod |
| H1 | p.R672C | Walklate2016 | 0.20 | 0.67 / 0.85 / 2.25 | 0.275 | 0.128 | 0.184 | xbridge_form | rod |
| H2 | p.R672H | Walklate2016 | 0.00 | 0.54 / 0.73 / 0.86 | 0.181 | 0.130 | 0.095 | mixing | rod |
| H3 | p.T178I | Walklate2016 | 0.00 | 0.31 / 0.51 / 0.74 | 0.372 | 0.130 | 0.320 | mixing | rod |
| H4 | p.R672C | Liu2024 | 0.36 | 0.67 / 0.90 / 1.61 | 0.193 | 0.133 | 0.089 | xbridge_form | rod |
| H5 | p.R672H | Liu2024 | 0.65 | 0.58 / 0.83 / 1.38 | 0.172 | 0.129 | 0.083 | measurement | rod |
| H6 | p.R672C | Racca2015 | 0.03 | 0.73 / 1.49 / 6.13 | 0.515 | 0.131 | 0.407 | xbridge_form | xbridge_form |
| O1 | p.T178I | Rao2019 | 0.00 | 0.72 / 0.86 / 0.96 | 0.132 | 0.130 | 0.036 | measurement | rod |
| O2 | p.R672C | Rao2019 | 0.47 | 1.37 / 1.79 / 2.79 | 0.570 | 0.138 | 0.470 | mixing | rod |
| O3 | p.Y583S | Rao2019 | 0.01 | 0.91 / 1.02 / 1.19 | 0.139 | 0.131 | 0.023 | measurement | rod |
| O4 | p.F437I | Guo2020 | 0.00 | 0.43 / 0.61 / 0.79 | 0.256 | 0.130 | 0.185 | mixing | rod |
| O5 | p.T178I | Bell2021 | 0.00 | 0.88 / 1.08 / 1.44 | 0.169 | 0.130 | 0.062 | measurement | rod |
| O6 | p.Y583S | Bell2021 | 0.00 | 0.55 / 1.17 / 2.49 | 0.346 | 0.130 | 0.251 | measurement | rod |

Total-order indices with bootstrap 95 % intervals (first four columns: ln beta; last five: regime indicator):

| row | measurement | cross-bridge form | mixing | activation | measurement | cross-bridge form | mixing | activation | rod |
|---|---|---|---|---|---|---|---|---|---|
| H1 | 0.10 (0.08–0.12) | 0.98 (0.86–1.12) | 0.06 (0.05–0.07) | 0.04 (0.03–0.06) | 0.21 (0.16–0.27) | 0.47 (0.40–0.54) | 0.17 (0.12–0.21) | 0.11 (0.07–0.15) | 0.80 (0.72–0.89) |
| H2 | 0.08 (0.07–0.08) | 0.30 (0.26–0.34) | 0.64 (0.58–0.71) | 0.08 (0.07–0.10) | 0.06 (0.04–0.09) | 0.12 (0.08–0.16) | 0.19 (0.15–0.24) | 0.04 (0.02–0.06) | 1.04 (0.97–1.11) |
| H3 | 0.00 (0.00–0.00) | 0.02 (0.01–0.02) | 0.99 (0.93–1.06) | 0.00 (0.00–0.00) | 0.01 (0.00–0.01) | 0.03 (0.02–0.05) | 0.42 (0.37–0.47) | 0.01 (0.00–0.01) | 0.92 (0.86–0.98) |
| H4 | 0.16 (0.12–0.20) | 0.82 (0.69–0.97) | 0.07 (0.06–0.09) | 0.20 (0.15–0.27) | 0.14 (0.08–0.21) | 0.32 (0.23–0.41) | 0.12 (0.07–0.18) | 0.17 (0.10–0.25) | 0.88 (0.76–1.01) |
| H5 | 0.55 (0.31–1.00) | 0.12 (0.03–0.26) | 0.10 (0.06–0.16) | 0.24 (0.10–0.47) | 0.17 (0.04–0.40) | 0.13 (0.00–0.29) | 0.13 (0.00–0.30) | 0.21 (0.07–0.46) | 1.01 (0.75–1.25) |
| H6 | 0.48 (0.39–0.58) | 0.85 (0.75–0.96) | 0.00 (0.00–0.00) | 0.05 (0.04–0.06) | 0.32 (0.28–0.37) | 0.63 (0.57–0.69) | 0.00 (0.00–0.00) | 0.16 (0.13–0.20) | 0.53 (0.47–0.59) |
| O1 | 0.53 (0.47–0.58) | 0.10 (0.08–0.13) | 0.37 (0.32–0.42) | 0.14 (0.11–0.17) | 0.05 (0.02–0.08) | 0.00 (0.00–0.01) | 0.03 (0.01–0.05) | 0.02 (0.00–0.04) | 1.06 (1.00–1.12) |
| O2 | 0.42 (0.32–0.54) | 0.10 (0.07–0.15) | 0.45 (0.37–0.54) | 0.29 (0.22–0.37) | 0.31 (0.23–0.40) | 0.09 (0.05–0.15) | 0.36 (0.28–0.46) | 0.23 (0.16–0.31) | 0.89 (0.77–1.02) |
| O3 | 0.87 (0.76–1.00) | 0.13 (0.08–0.19) | 0.07 (0.06–0.10) | 0.15 (0.10–0.19) | 0.11 (0.07–0.15) | 0.01 (0.00–0.02) | 0.01 (0.00–0.03) | 0.02 (0.00–0.04) | 1.04 (0.97–1.11) |
| O4 | 0.04 (0.03–0.04) | 0.02 (0.02–0.03) | 0.92 (0.86–1.00) | 0.03 (0.03–0.04) | 0.07 (0.04–0.09) | 0.03 (0.02–0.05) | 0.30 (0.25–0.35) | 0.04 (0.02–0.05) | 0.98 (0.92–1.05) |
| O5 | 0.86 (0.78–0.94) | 0.53 (0.47–0.61) | 0.00 (0.00–0.00) | 0.06 (0.05–0.07) | 0.18 (0.13–0.23) | 0.17 (0.12–0.21) | 0.00 (0.00–0.00) | 0.06 (0.04–0.09) | 1.00 (0.93–1.07) |
| O6 | 1.04 (0.98–1.11) | 0.00 (0.00–0.00) | 0.00 (0.00–0.00) | 0.00 (0.00–0.00) | 0.59 (0.53–0.65) | 0.00 (0.00–0.00) | 0.00 (0.00–0.00) | 0.00 (0.00–0.00) | 0.76 (0.70–0.82) |

- **Which link dominates.** For the force parameter: the cross-bridge model form (unmeasured wild-type attached fraction, choice of
  detachment proxy) for R672C in all three human sources; the mutant-head fraction for R672H and T178I (Walklate); measurement
  error for R672H (Liu), where two thirds of the samples have no solution. For the curve regime: the rod link in
  11 of 12 rows; the exception is H6, where the cross-bridge form dominates.
- The wild type itself is not homeostatic in 0.130 of the rod samples. An interactive inspection of 200 rod samples (not stored
  in a result file) showed that this happens at slow force onset: none of the samples with an onset time below 1 week, 41 % of
  those above 8 weeks. A slow developmental onset lets the column soften before it is loaded (the effect M19 described to first
  order). This is why the rod link dominates the regime.
- Indices above 1 are Monte Carlo noise of a binary output at N = 1,024 (see the intervals).

## 7. Chain entry from M21 stability (`stability_entry_predictions.csv`, `stability_kinetics_link.csv`)

- 60 substitutions (MYH3 52, TNNI2 8); ThermoMPNN ddG -0.70 to 2.85 kcal/mol; error model Normal(0, 1.5167).
- **M-A (loss by instability).** beta at the central assumptions 0.933-1.000; every substitution homeostatic in the full rod, and
  also with all heads mutant (lumped model: 0 not homeostatic). Under the ranges of 1.7: P(regime differs from the wild type at the
  same rod parameters) 0.005-0.083; dominant link for ln beta: ddG error in 39, stability margin in
  21 substitutions; for the regime: the rod link in all 60. beta <= 1 by construction: M-A cannot produce a gain.
- **The stability entry does not reproduce the measured kinetics.** For the three substitutions with human measurements the
  predicted ddG is -0.70 (p.T178I), -0.70 (p.R672C), -0.17 (p.R672H) kcal/mol, i.e. no destabilisation, and M-A gives beta
  0.999-1.000, whereas the measured ATPase ratios are 0.500 (p.R672C), 0.186 (p.R672H), 0.029 (p.T178I).
- **M-B (empirical line through the origin, three substitutions, Walklate 2016).** ln(detachment ratio) = +0.19 x ddG (residual SD
  0.78, share of sum of squares explained 0.03, leave-one-out RMSE 0.71); ln(ATPase ratio) = +3.25 x ddG (residual SD
  1.63, explained 0.67, leave-one-out RMSE 2.35). The ATPase slope has the sign opposite to M-A (lower ATPase with more
  negative predicted ddG) and rests on three points with a ddG range of 0.53 kcal/mol, smaller than the predictor's error.
  Applied to the other MYH3 substitutions it gives a central solution for 11 of 52 and a median infeasible share of 0.88:
  **M-B is not usable outside its three calibration points.** The Liu 2024 set has two substitutions: not assessable.
- Reading: of the chain "M21 stability -> kinetics -> force -> curve", the first link is unsupported by the available
  measurements; with it, the chain predicts wild-type behaviour for all 60 substitutions.

## 8. Validation attempt (`validation_pairs.csv`, `validation_summary.json`)

| variant | organism | spine status | source | form | central full-rod predictions | counted in V1 |
|---|---|---|---|---|---|---|
| p.T178I | Homo sapiens | scoliosis reported | Beck2014 (PMID 25256237) | abstract_only (Europe PMC record; full text closed) | Walklate2016: homeostatic (beta 0.512, Cobb 1.16 deg) | yes |
| p.R672C | Homo sapiens | scoliosis reported | Racca2015 (PMID 25740846) | text | Walklate2016: homeostatic (beta 0.796, Cobb 0.69 deg); Liu2024: homeostatic (beta 0.786, Cobb 0.69 deg); Racca2015: homeostatic (beta 1.418, Cobb 1.04 deg) | yes |
| p.R672H | Homo sapiens | not stated (no per-variant statement retrieved) | none | none | Walklate2016: homeostatic (beta 0.776, Cobb 0.69 deg); Liu2024: no central prediction (infeasible at F1w = 0.5) | no |
| p.R672H | Danio rerio (smyhc1 R673H/+) | model organism: scoliosis with vertebral fusions | Whittle2020 (PMID 33016623) | text | Walklate2016: homeostatic (beta 0.776, Cobb 0.69 deg); Liu2024: no central prediction (infeasible at F1w = 0.5) | no |
| p.T178I > p.R672H > p.R672C | Homo sapiens | severity order (secondary citation) | Walklate2016 citing Beck2014 (PMID 26945064) | text (secondary citation) |  | no |

- **V1: not assessable.** 2 pairs (2 with scoliosis reported, 0 explicitly absent); the pre-set minimum is 8 pairs with at least 3 per class. Only three MYH3 substitutions have verified human kinetic measurements. Description only: for both counted substitutions the central prediction is
  "no curve" while scoliosis is reported in carriers (0 of 2 concordant). This is below the pre-set minimum and is not a validation
  or a refutation: one statement has no counts (T178I), the other concerns one relative (R672C), and the central prediction
  depends on unmeasured quantities (section 5).
- **V1s: not assessable** (no per-variant counts retrieved).
- **V2 (description, NOT an unseen test):** AUROC 0.544 (bootstrap 0.324-0.765) for M-A beta of 8 vertebral-fusion against
  17 distal-arthrogryposis MYH3 positions; medians 0.9949 and 0.9974. No p-value.
- A missing statement about the spine is not "no scoliosis". AMC-only genes are not used. End-to-end validation remains parked (P2).

## 9. Predictions (`results/m22/predictions.csv`)

Fourteen rows (prediction, model value read from the result files, kind, assumptions, measurement that would test it). All are
research hypotheses conditional on the stated assumptions; none is a measurement.

## 10. Caveats

- **[CAVEAT]** Rod parameters are dimensionless modelling assumptions of M4, not fitted to data; the corridor edges are model
  quantities. "Homeostatic" means inside that model corridor, not "no scoliosis in patients".
- **[CAVEAT]** The mapping from measured ratios to scheme parameters is an assumption: solution ATPase is taken to scale like
  isometric turnover; ADP release or myofibril relaxation rate stands for the detachment rate g1; cross-bridge stiffness is
  unchanged. Huxley's 1957 scheme has one attached state and no cooperative thin-filament activation, so it cannot represent the
  "small subpopulation of long-lived cross-bridges" that Racca et al. propose, nor a raised passive tension.
- **[CAVEAT]** Recombinant S1 kinetics were measured at 20-30 C in solution; patient myofibrils were adult muscle in which
  embryonic myosin is a minor component. None is fetal muscle.
- **[CAVEAT]** Two substitutions have two human sources that disagree in magnitude (ATPase ratio of R672H 0.19 against 0.49);
  rows are kept apart.
- **[CAVEAT]** Mixing of mutant and wild-type heads as independent force generators ignores the drag that slowly detaching
  heads impose on normal heads during shortening.
- **[CAVEAT]** The uncertainty ranges are assumption ranges; the variance shares depend on them (a wider range for one link
  raises its share).
- **[CAVEAT]** Only MYH3 is modelled; three human substitutions. Nothing here bears on which genes cause scoliosis, and no
  gene-level contrast is made.

## 11. Reproducibility, files, gate

- `python scripts/run_m22.py` (or `amc_sc.m22.run()`): serial, about 20 minutes (uncertainty stage 15). Offline: reads the cached
  sources, the curated tables, `results/m4/stability_corridor.csv`, `results/m21/benchmark_s669.csv` and
  `data/processed/m21_variant_stability.parquet`.
- Two complete runs (the second into a separate directory, `scripts/run_m22.py --out`): SHA-256 of all 13 files identical.
- New files: `src/amc_sc/xbridge.py`, `xb_sources.py`, `xb_chain.py`, `m22.py`; `scripts/run_m22.py`; `tests/test_m22.py`;
  `data/processed/m22_variant_kinetics_curated.csv` and `m22_variant_phenotype_curated.csv` (typed by hand from the cached sources;
  quotes machine-verified), `m22_source_probes.json`, `m22_run_hashes.json`; `data/raw/MANIFEST_m22_entries.json`,
  `data/raw/fetch_failures_m22.jsonl`; `data/raw/external/m22/` (32 files, 12.8 MB); `results/m22/` (13 files).

### Gate

`python scripts/gate.py m22`: **56 tests, 0 failures, 0 errors, 0 skipped -> gate passed** (2026-11-30T21:54:29+00:00; first passed at 2026-11-30T21:12:21+00:00, and in a fresh extract of the start state after `scripts/merge_track.py`: 27 files added, 32 cache files, no conflict). After the last gate run only this paragraph and the note on the two held commands were edited.
The suite covers: R(z) against quadrature and its series; isometric steady state equal to the duty ratio; rise and relaxation
against the closed forms (X1); half-time scaling; force-velocity relation against the closed form with convergence, P(v_max) = 0
and monotonicity (X2); closed-form force-velocity against the integral of the closed-form distribution; sweep equal to time
marching; conservation of attached + detached and bounds (X3); periodic activation against stepping and its limits (X4);
vectorized against scalar forms; parameter solution round trip and infeasible cases (X5); stored verification file against the
pre-registered tolerances; every quote in the cached source (X9) and the checker on SYNTHETIC corruptions; curated-table schema
and HGNC identifiers; cached files against the manifest; delta-method ratios on SYNTHETIC numbers; assignment rules; screening
table regenerated from the cache; force-ratio and mixing limits; point solution and sampling on a SYNTHETIC row; stability
mapping limits; lumped classification against the M4 rules; M4 classes reproduced by the rod link; rod parameters from the unit
cube; lumped against full rod (X7); variance decomposition against analytic indices (X6) and with missing rows; origin fit and
AUROC against reference implementations; schemas; primary-test record; absence of p-values; internal consistency of the chain
table; stored point predictions against fresh runs (cross-bridge, full rod, lumped rod, M20); invariants of the uncertainty
tables; determinism of the propagation and equality of the constants with the design; stability table; validation rules equal
to the pre-registered minima; predictions table regenerated from the result files; design and addendum byte-identical to the
saved artifacts; runner offline and scope rules; two identical runs (X8); light stages regenerated byte-identically.
No test asserts an empirical outcome.
