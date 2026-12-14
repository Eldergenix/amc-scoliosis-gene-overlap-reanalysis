# CHANGELOG_m18 - M18 Bounded nulls and evidence integration (Tier 3, re-expression step)

Step log of roadmap step M18 (`NEXT_STEPS_POST_M6.md`, Tier 3, Class A). M18 adds no new hypothesis test. It has no primary
test: `results/m18/m18_primary_test.json` records outcome 'not assessable', reason 'no new test by design'.
Sections are written in the order in which the work was done.

## 1. Design (logged 2026-11-30T11:12:16Z; before any M18 quantity was computed and before any predictor table was merged with the outcome)

### 1.0 State of knowledge when this design was written (disclosure)

- M18 re-expresses results that already exist. The estimates, intervals and p-values of M0-M13 were known to me when the
  margins below were fixed: they are in the task text, in `README.md`, in `paper/manuscript.md` and in the result files.
  Before this time stamp I read: the roadmap; `README.md`; manuscript Sections 3.2-3.4 and 4; all `results/m*/m*_targets.json`
  and `m*_primary_test.json` of M0-M13; the column names and shapes of every table under `results/m0` ... `results/m13`;
  and the full content of `results/m0/contrast_*.csv`, `results/m1/cv_significance.json`, `results/m7/m7_models.csv`,
  `results/m8/omnibus_tests.csv`, `window_tests.csv`, `fetal_restricted_tests.csv`, `results/m9/secondary_tests.csv`.
  Margins are therefore fixed per EFFECT TYPE from general conventions (the examples named in the task), identically for
  every row of that type; no margin is set per result.
- For Part 2 I inspected each predictor table SEPARATELY (column names, missing-value counts, carrier counts among the 441
  AMC genes; label columns `partition`, `in_S`, `y` were not read). No predictor table has been merged with the outcome
  or with another predictor table. Known from earlier steps (their published results): publication count, 'mechanism
  unknown', 'inheritance unknown', gain-of-function evidence and myocyte / tenocyte specificity are associated with the
  label; this is the reason the model has an explicit study-bias term and an annotation-completeness layer.
- Nothing has been fitted, sampled or tabulated for M18.

### 1.1 Question

Part 1: for every null or unmet result of M0-M13, how large an effect do the data still allow, and how large an effect
could the design have detected? Part 2: what does one model that combines the gene-level layers say, per AMC gene, about
membership of the scoliosis-annotated class, once study intensity is modelled explicitly?

### 1.2 Data sources

Only files already in the repository (archive after M17). No download; no raw-cache part is needed for the runner.
Part 1: `results/m0` ... `results/m13` (tables and JSON), `results/m14/primary_tests_m7_m13.csv`, `CHANGELOG_RESEARCH.md`,
`paper/manuscript.md`, and - where a stored model is re-run to obtain a standard error - the stored inputs of that
model under `data/processed/` or `results/`. Part 2: `data/processed/harmonized_gene_sets.parquet`,
`gene_covariates.parquet`, `results/m1/cv_task2_heldout_scores.parquet`, `data/processed/m11_module_membership.parquet`,
`m7_gene_mechanism_inheritance.parquet`, `results/m8/gene_specificity_scores.csv`, `results/m8/evodevo_window_per_gene.csv`,
`results/m8/fetal_restricted_genes.csv`, `results/m9/gene_level_table.parquet`, `data/processed/m11_fetal_protein_detection.parquet`,
`m13_gene_annotations.parquet`. All joins by HGNC ID.

### 1.3 Part 1 - inventory: what counts as a null (fixed inclusion rules)

- I1. Every pre-stated target of M0-M5 (manuscript Section 4; `results/m*/m*_targets.json`) recorded as unmet,
  not assessed or not assessable.
- I2. Every primary test of M7-M13 with outcome 'not supported' or 'not assessable' (`results/m14/primary_tests_m7_m13.csv`).
- I3. Every secondary, sensitivity or exploratory test stored in a result table or JSON of M0-M13 that reports a p-value
  with p >= 0.05, or - where the source applied a multiplicity correction to the family the row belongs to - q >= 0.05
  (column `null_basis` records which). Rows the source marks 'not assessable' / 'not assessed' are included.
  Both the unadjusted and the covariate-adjusted version of a contrast are rows of their own.
- I4. Null statements of `CHANGELOG_RESEARCH.md` and the manuscript are located by a keyword search ('unmet',
  'not supported', 'not assessable', 'not assessed', 'not significant', 'not recovered', 'no evidence', 'null') and each is
  traced to its result file; a statement without a stored number is listed with the log line as source and
  `bound_status` = 'no stored estimate'.
- The large scan families (866 GO sets of M0, complex scans of M11) enter with one row per scan member, tier 'scan'.
- Out of scope: M4 verification and calibration targets that were met; M6; M14-M17; the follow-up session's tests.
- Every inventory row names its source file and locator (row key or JSON path). The inventory is built by code.
  A coverage table lists every file under `results/m0` ... `results/m13` with the number of rows it contributed, so that
  files with p-value columns that contributed nothing are visible with the reason.

### 1.4 Part 1 - quantities per row

For each row: estimate; standard error and its provenance; 95% and 90% two-sided intervals; minimum detectable effect
(MDE: 80% power, alpha 0.05, sidedness of the ORIGINAL test); two-one-sided-tests (TOST) p-values against the narrow and
the wide margin of the row's effect type; `bound` = the end of the 90% interval farthest from the null value (for a test with a
pre-stated direction additionally the one-sided 95% upper bound in that direction); and one sentence:
'equivalent within the narrow margin: any effect is smaller than <bound>' (TOST narrow p < 0.05), 'effects beyond the wide
margin are excluded; effects up to <bound> are not' (only the wide TOST p < 0.05), or 'the design cannot exclude effects
up to <bound>' (neither). TOST alpha is 0.05 per row, uncorrected; these are re-expressions, not new findings.

Estimate classes:
- E1 Wald. Estimate and SE on the analysis scale (log odds for odds ratios). CI = estimate +/- z SE;
  MDE = (z_(1-alpha/s) + z_0.80) SE with s = 2 (two-sided original test) or 1 (one-sided);
  TOST p = max(1 - Phi((est + D)/SE), Phi((est - D)/SE)).
  SE provenance in this order: (a) stored SE; (b) the stored model re-run from its stored inputs, accepted only if the
  re-run reproduces the stored estimate to 1e-6 relative; (c) derived from the stored 95% interval,
  (hi - lo) / (2 x 1.959964) on the analysis scale (an approximation for profile-likelihood, bootstrap or exact intervals);
  (d) SD of the stored permutation / matched-null distribution of a set-level statistic (assumes the sampling SD under the
  alternative equals the null SD); (e) derived from estimate and stored p-value, only if |z| >= 0.5. The provenance is a column.
- E2 Exact 2x2. Where the design is a 2x2 table with stored counts and the source used an exact test or the table is
  sparse (any cell < 5): conditional maximum-likelihood odds ratio, exact conditional intervals (95%, 90%), MDE by exact
  power of the Fisher test conditional on the margins (Fisher non-central hypergeometric), TOST by exact one-sided
  conditional tests at the margins. If no odds ratio reaches 80% power the MDE is 'unattainable'.
- E3 Omnibus chi-square (df > 1). Interval for the non-centrality by inversion of the non-central chi-square CDF;
  MDE as non-centrality at 80% power, expressed as Cohen f2 = lambda / n; equivalence p = P(chi2(df, n f2_margin) <= observed).
- E4 AUROC. SE from the stored per-gene held-out values (mean per gene over repeats, SD / sqrt(n genes); background treated
  as fixed) or, for differences, from the stored interval (rule c).
- E5 Criteria without a sampling model (ranks, counts, model properties, analyses not run): no interval;
  `bound_status` = 'not applicable' or 'not assessable' with the reason; where the design had no informative units the
  sentence is 'the design cannot exclude any effect'.
- E6 Statistics known only through a permutation null (M2 loop persistence, M11 participation, M12 3D separation,
  M1 / M10 leave-locus-out z-scores): E1 with SE rule (d) or the stored jackknife SE.

### 1.5 Part 1 - margins (fixed now; identical for every row of a type)

| Effect type | Scale | Narrow margin | Wide margin | Basis |
|---|---|---|---|---|
| odds ratio, binary predictor or binary set membership | log OR | OR 1.5 (1/1.5) | OR 2.0 (1/2.0) | task example; OR 1.5 and 2.0 correspond to d of 0.22 and 0.38 (logit conversion d = ln(OR) sqrt(3)/pi) |
| odds ratio per SD of a continuous predictor | log OR per SD | 0.2 (OR 1.22) | 0.5 (OR 1.65) | a log OR per SD equals the standardised group difference in the equal-variance normal model |
| standardised mean difference, regression coefficient in SD units | SD | 0.2 | 0.5 | Cohen small / medium |
| AUROC difference (to chance, to a comparator or to a stated target) | AUROC | 0.05 | 0.10 | task example |
| omnibus chi-square, df > 1 | Cohen f2 | 0.02 | 0.15 | Cohen small / medium |
| relative difference of a statistic without natural unit (M2 loop persistence) | fraction of the mean of the two sets | 0.20 | 0.50 | bioequivalence convention 0.80-1.25 |
| 3D separation of allele classes | angstrom | 5 | 10 | scale of a residue contact (C-alpha contact threshold about 8 angstrom); a convention, not derived |
| z-score against a matched null (leave-locus-out network proximity) | z | none | none | no effect-size margin exists on this scale: interval only, sentence 'cannot exclude z up to <bound>' |

The M11 difference in mean participation coefficient is converted to the standardised scale by dividing by the SD of the
participation coefficient over all network nodes (computed from the predictor table alone).
Where a stored p-value is one-sided in a pre-stated direction the TOST is still two-sided symmetric; the one-sided 95% upper
bound is reported in addition.

### 1.6 Part 1 - stopping rule R2

Rows that are stored M8 coefficients of chondrocyte or osteoblast specificity against the catalogue label (the label M8
itself used) are listed and bounded like every other stored coefficient, flagged `r2_skeletal_lineage_row` = True.
This is arithmetic on stored estimates against the same label, no new label and no re-fit. The scores are NOT used in
Part 2 and are not related to any other label anywhere in M18.

### 1.7 Part 2 - model (fixed now)

Unit and analysis set. AMC genes (`in_A`) with complete M0 covariates under `amc_sc.m0.design` (same transformation and
complete-case rule as M0; expected 437 of 441 from the covariate table alone). Genes outside the set get no posterior
('not assessed: incomplete M0 covariates').
Outcome. y = 1 for the intersection partition (on the scoliosis list), 0 for AMC-only. 'Not on the scoliosis list' is
not 'no scoliosis': a missing annotation is predictable from a gene's earlier phenotype profile (follow-up session), so the
AMC-only genes are unlabelled rather than negative.

Covariate block c (independent priors, no pooling; M0 z-scores): `z_log_pubmed` (the STUDY-BIAS term), `z_log_cds`,
`z_tau`, `z_loeuf`.

Layers (every feature is standardised to mean 0, SD 1 within the analysis set after imputation; missing values are set to
the feature mean and the missingness goes to layer L0):
- L0 annotation completeness: `mechanism_unknown` (M7), inheritance class 'unknown' (M7), `not_in_network` (no node in the
  primary interactome), `no_proteome_row` (not `has_row_in_map`, M11), `no_truncating_share` (ClinVar truncating share
  missing, M7), `limb_undetected` (M8).
- L1 network (M1, M11; label-free or cross-fitted): (i) held-out signed-RWR contrast score from
  `results/m1/cv_task2_heldout_scores.parquet` (method `signed_rwr`): each score was computed with the gene's own label
  hidden (test fold of the nested cross-validation); scores are z-scored within each (repeat, fold) test fold and averaged
  over the 5 repeats; (ii) log10 degree; (iii) participation coefficient (median of 25 runs).
- L2 mechanism and inheritance (M7): `any_gof_or_dn`, `has_lof_evidence`, inheritance class dummies AD, AD_AR, XL
  (reference AR), ClinVar truncating share.
- L3 fetal expression (M8): limb-atlas specificity z of skeletal myocyte, tenocyte / fibroblast and Schwann cell;
  Evo-Devo `prenatal_bias`; `fetal_restricted_any`. Chondrocyte and osteoblast scores are EXCLUDED (stopping rule R2).
- L4 regulatory (M9): linked to an AIS genome-wide-significant element (`y_GCST008789`); suggestive-threshold link.
- L5 protein (M11): `n_fetal_tissues_detected`.
- L6 epigenetic (M13): `imprinted`, `chromatin_regulator`, `episignature_levy2022`.
- Not in the model: M10 (locus-level tables) and M12 (allele-level labels of five genes) have no gene-level value across
  the AMC genes. M15-M17 outputs are not layers of this model (the task names M0, M1 and M7-M13).
Feature rules, applied to the predictor tables only: a binary feature with fewer than 10 carriers or fewer than 10
non-carriers in the analysis set is dropped; a feature with |Pearson r| > 0.9 to an earlier-listed feature is dropped;
a layer left without features is reported as 'not assessed in the model'.

Likelihood and priors.
  y_i ~ Bernoulli(logit^-1(eta_i)),  eta_i = alpha + c_i' gamma + sum_l sum_j beta_lj x_ilj
  alpha ~ Normal(0, 1.5);  gamma_k ~ Normal(0, 1)
  beta_lj = tau_l b_lj,  b_lj ~ Normal(0, 1) (non-centred);  tau_l = tau_0 lambda_l;
  lambda_l ~ HalfNormal(1);  tau_0 ~ HalfNormal(0.5).
Coefficients are partially pooled within a layer (common scale tau_l) and the layer scales are partially pooled across
layers (common tau_0). Comparison model 'covariates only': eta_i = alpha + c_i' gamma with the same priors.

Sampler. NumPyro NUTS (JAX, CPU, float64) in a separate conda environment `amcsc-bayes`; 4 chains, 1,000 warm-up and
1,000 kept draws per chain, target acceptance 0.90, seed 42, chains run sequentially. If divergences occur the target
acceptance is raised to 0.95, then 0.99 (logged; the model is not changed). Versions are recorded. The draws are written
to `data/processed/m18_*`; `amc_sc.m18.run()` (environment `amcsc`) regenerates `results/m18/` from the stored draws.

Checks and outputs.
- Prior predictive (2,000 prior draws): distribution of the prior prevalence, of the per-gene prior probability and of the
  prior AUROC. If more than 20% of the per-gene prior probabilities lie outside [0.01, 0.99] the prior scales are halved
  once BEFORE fitting and this is logged as a deviation.
- Convergence (gate tests): rank-normalised split R-hat < 1.01 and bulk and tail effective sample size >= 400 for every
  parameter; zero divergences, or each divergence explained; E-BFMI > 0.3 per chain.
- Posterior predictive: replicated versus observed number of intersection genes overall, in deciles of the posterior mean
  probability, and among carriers of each binary feature (posterior predictive p-values, descriptive).
- Leave-one-out: PSIS-LOO expected log predictive density of the full model against the covariates-only model
  (difference and its SE; Pareto k). The cross-fitted M1 score of gene j used the labels of other genes, so leave-one-out
  is not fully clean for layer L1; stated wherever the comparison is reported.
- Per gene: posterior mean, SD and 5% / 95% quantiles of p_i; `p_refbias` = the same with `z_log_pubmed` set to 0 and the
  L0 features set to 'annotation present'; PSIS leave-one-out predictive probability; rank.
- The posterior re-describes the labels it was fitted to. It is not a validation; the time-split validation is M15.
  Layer scales, coefficients and the LOO difference are descriptive; no p-value is attached to them.

### 1.8 Not done by design

No new hypothesis test, no new label, no download. No tuning of margins, priors or feature lists after results are seen;
any change is logged under deviations with the reason and whether results had been seen.

## 2. Network probes and downloads

None. M18 reads only files of the repository (archive after M17). No raw-cache part was extracted (parts 1-3 not needed);
`data/raw/MANIFEST.json` is unchanged and `data/raw/MANIFEST_m18_entries.json` is an empty object. PyPI / conda were used
to create the environment `amcsc-bayes` (versions in `requirements_m18.txt`).

## 3. Execution log (UTC, 2026-11-30)

- 11:12:16 design (section 1) written; saved as artifact (CHANGELOG_m18.md, version 15d7baec-89c4-4404-b9f5-eb53da008efe,
  SHA-256 f2bd1a0f...) before any M18 quantity was computed and before any predictor table was merged with the outcome.
- Part 1: `src/amc_sc/bounds.py` (intervals, MDE, TOST, exact 2x2, omnibus) and `src/amc_sc/nullinv.py` (inventory built by
  code; one extractor per result file, plus two fall-back scanners for p-value columns and JSON keys no extractor uses).
- Part 2: `src/amc_sc/evidence.py` builds the design matrix (first merge of predictors and outcome, after the design);
  `scripts/m18_sample.py` (environment `amcsc-bayes`) samples; `src/amc_sc/bayesdiag.py` (R-hat, ESS, E-BFMI, PSIS-LOO in
  numpy); `src/amc_sc/m18.py` regenerates `results/m18/` from the stored draws.
- Build-stage reproducibility: the sampler was run twice (second run with `--tag rep`); the three draw files had identical
  SHA-256 in both runs (full 187128cf..., covariates-only a932d774..., prior 8eb50f32...). The second set was removed.
- Platform hold: one command (two corrections of test code, one `np.errstate` wrapper in `bayesdiag.py`, and
  `python scripts/gate.py m18`) was held because the platform safety check could not run. It was not resubmitted and no
  other route was tried; the user was informed, asked once, and approved it; it was then run as described.
- Gate: `python scripts/gate.py m18` -> 76 tests, 0 failures, 0 errors, 0 skipped (2026-11-30T13:45:03Z).
- Clean-merge check: the bundle was unpacked over a fresh extract of the repository archive (no raw cache); the gate
  passed there as well (76 / 0 / 0 / 0, 13:49:52Z) and all 22 M18 result and intermediate files had the same SHA-256 as in
  the working copy. No pre-existing file of the repository differs from the archive.

## 4. Results, part 1 - bounded nulls

Files: `results/m18/null_inventory.csv` (2,566 rows, each with source file and locator), `bounded_nulls.csv` (same rows
with intervals, MDE, TOST p-values, class and sentence), `bounded_nulls_targets_and_primaries.csv` (39 rows),
`bounded_nulls_summary.csv`, `inventory_coverage.csv` (171 result files of M0-M13; 54 contributed rows; the others are
listed with the reason).

### 4.1 Inventory

| Rule | Rows | Content |
|---|---|---|
| I1 targets of M0-M5 unmet / not assessed | 30 | incl. 20 protein x analysis rows of the M3 spatial test (not assessable) |
| I2 primary tests M7-M13 not supported / not assessable | 9 | M7, M9, M10, M11, M12, M13, and the three M8 panel entries not assessed |
| I3 secondary, sensitivity, exploratory and scan results | 2,515 | 1,882 of them scan members (1,731 GO-set contrasts of M0; chr5 / chrX locus genes; complex scans) |
| I4 statements of the research log without a table row | 12 | coverage gaps ('not assessed') |

Bound status: 2,415 rows bounded; 73 'no stored estimate' (only a p-value is stored); 17 'se not derivable' (rule e not
applicable, |z| < 0.5); 50 'not assessable'; 11 'not applicable' (ranks, counts, model properties, aggregate rows).
Standard-error provenance of the bounded rows: stored SE 1,903 (rule a), re-computation from stored inputs 6 (rule b),
stored 95% interval 93 (rule c), permutation / matched-null SD 274 (rule d; 261 of them z-scores), estimate and p-value 18
of 35 attempted (rule e), analytic Mann-Whitney null SD 36 (rule f, deviation D1; also used for 5 of the rule-b rows),
exact 2x2 77, omnibus 8.

### 4.2 Classes (rows outside the scan families; n = 684)

| Class | Rows | Reading |
|---|---|---|
| equivalent within the narrow margin | 73 | 'any effect is smaller than X' with X at or below the narrow margin |
| only beyond the wide margin excluded | 150 | effects between the narrow and the wide margin are not excluded |
| not bounded by either margin | 180 | 'the design cannot exclude effects up to X' |
| interval only (z-scale, no margin) | 136 | no effect-size statement possible |
| none (no estimate, not assessable, not applicable) | 145 | |

Scan families: of 1,731 GO-set contrasts of M0, 30 are equivalent within OR 1.5, 274 only within OR 2.0 and 1,427 are not
bounded by either margin (median set size is small; the scan could detect only large odds ratios).

### 4.3 Targets and primary tests (natural scale; 90% interval = two one-sided 95% bounds)

| Result | Estimate | 95% interval (Wald / exact, this step) | 90% interval | MDE (80% power) | Sentence |
|---|---|---|---|---|---|
| M1 AUROC target 0.78 (AUROC - 0.78; AUROC 0.749) | -0.031 | -0.064 to 0.003 | -0.059 to -0.002 | 0.042 | within 0.10 of the target, not within 0.05; one-sided 95% bound: AUROC < 0.778 |
| M2 loop persistence, intersection minus AMC-only (fraction of the mean of the two sets) | 0.01 | -1.15 to 1.17 | -0.96 to 0.98 | 1.47 | cannot exclude differences up to 98% of the mean; the design could only have detected a difference of about 1.5 times the mean |
| M3 AIS association, intersection vs AMC-only (SD of the gene score) | 0.002 | -0.199 to 0.202 | -0.167 to 0.170 | 0.25 | equivalent within 0.2 SD: any difference is smaller than 0.17 SD (statistic not LD-aware) |
| M3 AIS association, top-200 diffusion candidates vs background (SD) | 0.050 | -0.094 to 0.194 | -0.071 to 0.171 | 0.18 | equivalent within 0.2 SD: any difference is smaller than 0.17 SD (not LD-aware) |
| M7 gain-of-function / dominant-negative evidence (adjusted OR) | 1.53 | 0.78 to 2.98 | 0.87 to 2.67 | 2.60 | cannot exclude odds ratios up to 2.67 |
| M9 AMC genes at AIS-variant elements (adjusted OR) | 1.42 | 0.28 to 7.15 | 0.37 to 5.52 | 10.0 | cannot exclude odds ratios up to 5.5; only a ten-fold enrichment was detectable |
| M10 co-deletion and scoliosis (exact, 0/2 vs 1/6) | 0 | 0 to 117 | 0 to 57 | unattainable | not assessable; no odds ratio reaches 80% power; cannot exclude any effect |
| M11 participation coefficient (SD of the node-level coefficient) | 0.074 | -0.042 to 0.190 | -0.024 to 0.171 | 0.15 | equivalent within 0.2 SD: any bridging excess is smaller than 0.17 SD |
| M12 MYH3 3D separation (angstrom) | 0.19 | -11.8 to 12.2 | -9.8 to 10.2 | 15.2 | cannot exclude separations up to 10.2 angstrom (wide-margin TOST p = 0.054) |
| M13 imprinted genes (exact, 3/229 vs 2/212) | 1.39 | 0.16 to 16.8 | 0.21 to 11.3 | unattainable | not assessable; cannot exclude odds ratios up to 11.3 |

Not assessable (the design cannot exclude any effect): M0 three-source capture-recapture; M3 spatial separation in all
five hubs (20 rows); M3 heritability enrichment; M8 notochord / sclerotome, motor neuron and proprioceptive neuron.
Not applicable (no sampling model): FBN2 rank 4 of 65; DECIPHER gene count; M4 double-curve regime; M5 MYH3 reversal score.
The Wald 95% intervals of this step differ slightly from the profile-likelihood intervals stored by the source steps
(M7 primary: 0.78-2.98 here, 0.80-3.01 stored); the stored intervals remain the reference for the primary tests.

### 4.4 Selected secondary results

- M0, covariate-adjusted category contrasts (11): Enzyme is equivalent within OR 1.5 (90% interval 0.68-1.37); Homeostasis,
  Extracellular matrix, Signal transduction, Transcription and Membrane receptor / ion channel are bounded only by OR 2.0;
  Cytoskeleton, Mitochondria, Kinase, Intracellular transport and Structural are not bounded (upper or lower 90% limits
  beyond 2.0 or 0.5; MDE between OR 1.8 and 2.9). The M0 covariates CDS length, tau and LOEUF are bounded by OR 1.65 per
  SD but not by 1.22 (90% limits 0.81-1.15, 0.80-1.11, 0.71-1.02).
- M3 AIS gene-set comparisons: 60 of 133 rows equivalent within the narrow margin (0.2 SD or AUROC 0.05) and 31 more
  within the wide margin. These are the tightest nulls of the project, with the caveat that the gene statistic is not
  LD-aware and that gene scores of neighbouring genes are not independent, so the standard errors are too small.
- M7: no secondary null is equivalent within OR 1.5; 8 of 37 bounded secondary rows are bounded by OR 2.0.
  Database-only predictor (S4): adjusted OR 1.31, upper 90% limit 2.33, MDE 2.66.
- M8 single cell-type coefficients that were null (60 rows): all bounded by OR 1.65 per SD, three also by 1.22.
  Rows of chondrocyte and osteoblast specificity (33 rows flagged `r2_skeletal_lineage_row`) are arithmetic on stored M8
  coefficients against the catalogue label; no new label was used (stopping rule R2).
- M9 secondaries: 29 of 32 bounded rows are not bounded by OR 2.0 and 3 are z-scale rows (few linked AMC genes;
  MDE odds ratios from 6 to 77, median 10).
- M11: participation contrast intersection vs AMC-only, adjusted OR per SD 0.88, 90% interval 0.73-1.06 (bounded by 1.65);
  CORUM complex membership, adjusted OR 0.96, equivalent within OR 1.5 (0.67-1.36).
- M13: 64 of 71 bounded rows are not bounded by OR 2.0 (few carriers per flag among the AMC genes).

### 4.5 How to read part 1

- Every bound is conditional on the source analysis being valid. A bound does not remove ascertainment: the outcome of
  most contrasts is membership of a curated list, and AMC-only genes are unlabelled rather than negative ('not annotated'
  is not 'no scoliosis'), which biases contrasts toward zero. A tight interval around zero is therefore an upper bound on the
  association with the ANNOTATION, not on the biological effect.
- TOST p-values are per row at alpha 0.05, uncorrected, on results already known; they are re-expressions, not findings.
- z-scale rows (permutation z-scores) carry no effect-size statement.

## 5. Results, part 2 - hierarchical evidence model

Files: `results/m18/gene_posteriors.csv` (441 AMC genes: 437 assessed, 4 'not assessed: incomplete M0 covariates'),
`model_diagnostics.json`, `coefficient_summary.csv`, `layer_summary.csv`, `feature_table.csv`, `prior_predictive.csv`,
`posterior_predictive_checks.csv`, `loo_comparison.csv`. Intermediates: `data/processed/m18_design_matrix.parquet`,
`m18_feature_table.csv`, `m18_design_meta.json`, `m18_posterior_draws_full.parquet`, `m18_posterior_draws_cov.parquet`,
`m18_prior_draws_full.parquet`, `m18_sampler_build.json`.

**This posterior re-describes the same labels it was fitted to. It is not a validation; the time-split validation is M15
(AUROC 0.503, not supported).** AMC-only genes are unlabelled, not negative.

### 5.1 Data and features

437 genes (228 intersection, 209 AMC-only). 26 candidate features; 21 kept in 6 layers. Dropped by the pre-set rules
(predictor tables only): `limb_undetected` (7 carriers), `ais_gws_element_link` (1), `ais_suggestive_element_link` (8),
`imprinted` (5), `episignature_levy2022` (5). Layer L4 (regulatory DNA at AIS loci, M9) is therefore **not assessed in the
model**. No feature was dropped by the correlation rule. Chondrocyte and osteoblast specificity are excluded (R2).

### 5.2 Prior predictive check

2,000 prior draws: 14.1% of the per-gene prior probabilities lie outside [0.01, 0.99] (rule threshold 20%: priors kept
as designed). Prior prevalence: mean 0.505 (2.5-97.5%: 0.16-0.85). Prior AUROC against the labels: median 0.498
(0.39-0.61). The prior is broad on the probability scale (quartiles of the per-gene probability 0.13 and 0.88).

### 5.3 Sampler and convergence (gate criteria)

NumPyro 0.22.0, JAX 0.10.2 (CPU, float64), ArviZ 0.23.4, Python 3.11.18, environment `amcsc-bayes`; 4 chains x (1,000
warm-up + 1,000 draws), seed 42, target acceptance 0.90 (no escalation needed).

| Model | Parameters checked | max R-hat | min bulk ESS | min tail ESS | Divergences | E-BFMI (min over chains) |
|---|---|---|---|---|---|---|
| full | 60 (33 sampled, 27 derived) | 1.0030 | 1,307 | 1,070 | 0 | 0.73 |
| covariates only | 5 | 1.0041 | 4,809 | 2,659 | 0 | 0.98 |

R-hat and ESS computed in numpy agree with ArviZ to 1e-9 (test).

### 5.4 Posterior

| Term | Posterior mean | 5%-95% |
|---|---|---|
| study-bias term, log publication count (per SD) | 0.19 | -0.02 to 0.40 |
| L0 inheritance unknown | -0.51 | -0.89 to -0.21 |
| L0 no ClinVar truncating share | -0.37 | -0.62 to -0.14 |
| L1 cross-fitted signed network score | 0.61 | 0.34 to 0.91 |
| L3 skeletal-myocyte specificity | 0.24 | 0.03 to 0.46 |
| L3 tenocyte / fibroblast specificity | 0.22 | 0.03 to 0.42 |
| L3 Evo-Devo prenatal bias | 0.18 | -0.01 to 0.38 |
| L2 any gain-of-function / dominant-negative evidence | -0.01 | -0.13 to 0.10 |
| L5 number of fetal tissues with protein detected | 0.14 | -0.03 to 0.36 |
| L6 chromatin regulator | -0.06 | -0.23 to 0.06 |

Layer scales tau_l (posterior mean; 5%-95%): L1 network 0.38 (0.19-0.70), L0 annotation completeness 0.34 (0.17-0.59),
L3 fetal expression 0.24 (0.09-0.45), L5 proteome 0.25 (0.02-0.63), L6 epigenetic 0.19 (0.01-0.57), L2 mechanism and
inheritance 0.08 (0.006-0.21). tau_0: 0.34 (0.17-0.62). The mechanism layer is shrunk almost to zero, the network and
fetal-expression layers are not: this repeats M1 (signed contrast AUROC 0.646), M7 (not supported) and M8 (supported)
in one model and adds no evidence. The study-bias coefficient keeps the size it has in M0 (0.23 there, 0.19 here).

### 5.5 Posterior predictive checks

27 checks (total; deciles of the posterior mean; carriers of each of the 12 binary features; publication-count
quartiles): the observed count lies inside the central 95% of the replicated counts in all 27; posterior predictive
p-values 0.19 to 0.98. Total: 228 observed, replicated mean 228 (202-254). The model reproduces the marginal counts it
was fitted to; this checks fit, not truth.

### 5.6 Leave-one-out comparison

| Model | elpd_loo | SE | p_loo | max Pareto k | in-sample AUROC | LOO-predictive AUROC |
|---|---|---|---|---|---|---|
| full | -268.3 | 7.9 | 19.1 | 0.54 | 0.761 | 0.694 |
| covariates only | -302.0 | 3.5 | 5.1 | 0.26 | 0.583 | 0.547 |

Difference full minus covariates-only: 33.7 (SE 7.2); no Pareto k above 0.7; values equal ArviZ's to 1e-6 (test).
The full model describes the catalogue labels better than the covariates alone. Limits: (i) leave-one-out is within
the catalogue, on the labels used for fitting, and is not clean for layer L1, whose cross-fitted score for gene j used
the labels of the other genes; (ii) the L0 layer (annotation completeness) is a second ascertainment channel, so part
of the gain is 'how completely a gene is annotated'; (iii) M15's time split found no predictive value for later
annotations among AMC-only genes. No p-value is attached.

### 5.7 Per-gene posteriors

Posterior mean probability: intersection genes median 0.60 (quartiles 0.50-0.72), AMC-only genes median 0.45
(0.33-0.56); 79 of 209 AMC-only genes have a posterior mean of 0.5 or more and 59 of 228 intersection genes below 0.5.
The 90% posterior intervals are wide (median width 0.30). `p_refbias` (publication count at the set mean, L0 indicators at
'annotation present') has Spearman correlation 0.77 with `p_mean`; for sparsely annotated genes it is an extrapolation
(for example FBLN1: 0.15 fitted, 0.83 at reference annotation) and must not be read as a prediction.
Highest posterior means: COL3A1, MUSK, CHRND, CHRNA1, COL1A2, COL1A1, DOK7, CHRNB1, COL6A1, CHRNE (all intersection).
The table is a description of the catalogue; it is not a ranked list of predicted scoliosis genes (that is M15's output,
with its own limits).

## 6. Deviations

| # | Deviation | When / results seen? | Effect |
|---|---|---|---|
| D1 | SE provenance rule f added (analytic null SD of the Mann-Whitney statistic) for stored AUROC / Mann-Whitney results that have no stored SE (M3 gene-set tests, M11 hub-variant comparison): 41 rows | after the design, before any bound was computed; the source p-values were known | these rows would otherwise be 'no stored estimate' |
| D2 | Per-gene score tables are one aggregate row per p-value column instead of one row per gene (`results/m1/genome_wide_amc_sc_diffusion_ranks.parquet`: 6 columns, 16,908 genes) | at inventory build | 6 rows 'not applicable'; per-gene values are not bounded |
| D3 | Rule b (re-run of a stored model) was used for 6 rows only (M1 AUROC from held-out percentiles; M11 hub-variant Mann-Whitney and Fisher tests, stored p reproduced). All other rows use stored SE, stored interval or stored null SD; Firth rows therefore have Wald, not profile-likelihood, intervals | by design choice during coding | Wald and profile intervals differ in the second decimal |
| D4 | For M12 / M3 allele-class tables only the residual 3D statistic (and, in M3's exploratory table, the statistics with a stored null SD) is bounded; the other stored statistics of the same row (raw 3D, sequence, nearest-neighbour, domain chi-square) are 'no stored estimate' rows (50 rows) | at inventory build | no bound for these statistics |
| D5 | I4 (statements of the research log): keyword search over the M0-M13 part of `CHANGELOG_RESEARCH.md` (163 matching lines, all read); 9 coverage-gap statements entered as rows; the manuscript was read for Sections 3.2-3.4 and 4 only. Not a line-by-line audit of the 408 kB log | at inventory build | a null stated only in prose, without one of the keywords, would be missing |
| D6 | Chondrocyte and osteoblast specificity scores are not in the evidence model (stopping rule R2), so the M8 layer enters with 3 of its 5 limb-atlas scores | fixed in the design | the model uses less than the full M8 layer |
| D7 | Layer L4 (M9) has no feature in the model (1 and 8 carriers; sparsity rule); M10 and M12 have no gene-level table; M15-M17 outputs are not layers (as named by the task) | fixed in the design | 'all gene-level layers' = 6 of 7 defined layers |
| D8 | L4 link indicators were coded 0 for the 48 AMC genes outside the M9 universe instead of mean-imputed with a missingness indicator | coding choice, before sampling; both features are dropped by the sparsity rule either way | none on the model |
| D9 | The sampler runs in a build stage (`scripts/m18_sample.py`, environment `amcsc-bayes`); `amc_sc.m18.run()` regenerates `results/m18/` from the stored draws and does not re-sample. Re-sampling was checked once to give byte-identical draw files; this is not a gate test | by design (section 1.7) | byte-identical regeneration of `results/m18/` is tested; re-sampling on another machine or JAX version may differ in the last digits |
| D10 | A platform safety hold on one command (test corrections and the gate run): not resubmitted, user asked once, approved | during testing; all results existed | none on results |
| D11 | Posterior predictive checks include publication-count quartiles (4 checks) in addition to the three kinds named in the design | added when the runner was written, before any PPC output was seen | 4 more descriptive rows |

No margin, prior, feature list or model term was changed after results were seen.

## 7. Files

New code: `src/amc_sc/bounds.py`, `nullinv.py`, `evidence.py`, `bayesdiag.py`, `m18.py`; `scripts/m18_sample.py`;
`tests/test_m18.py` (76 tests). Results: `results/m18/` (15 files), `results/gates/m18.json`. Intermediates:
`data/processed/m18_*` (7 files, 2.4 MB). `requirements_m18.txt`; `data/raw/MANIFEST_m18_entries.json` (empty).
No existing file of the repository was modified. No raw cache (no download).
