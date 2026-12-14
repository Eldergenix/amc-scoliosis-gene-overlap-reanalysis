# CHANGELOG_m16 — M16 Onset-rate proxy (Tier 3, empirical step)

Step log of milestone M16 of the approved extension roadmap (NEXT_STEPS_POST_M6.md, Tier 3). Runner
`src/amc_sc/m16.py`, steepness module `src/amc_sc/onset.py`, tests `tests/test_m16.py`, results `results/m16/`.

## 0. Design (pre-registration) — logged 2026-11-30T08:07:02+00:00 (UTC), before the outcome was joined

**Status of the data when this section was written.** The predictor table (Evo-Devo expression) had been read and
summarised for the 441 AMC genes, selected with the flag `in_A` only. The outcome (column `in_S` / `partition`,
intersection vs AMC-only) had not been merged with the predictor, not even to count missing values (project rule R1,
lead message of 2026-11-30). Completeness was checked on each table separately: predictor, 441 of 441 AMC genes
present in the Evo-Devo table; covariate table (`gene_covariates.parquet`, rows with `in_A`), 437 of 441 genes with
the four M0 covariates complete. Disclosure: the covariate file was loaded once in full to list its column names; it
contains `in_S` and `partition`, which were neither displayed, selected nor merged, and the object was deleted.
Prior knowledge from the step log of M8 (read before this design): among AMC genes the peak expression window is
more often prenatal in intersection genes (odds ratio 2.05, uncorrected p 0.017) and the prenatal-bias index is
higher (odds ratio 1.24 per SD, uncorrected p 0.041). Those results concern expression level before vs after birth;
the present predictor concerns the shape of the rise inside the prenatal window, but it is not independent of them.
Sensitivity analysis 7l adjusts for the M8 prenatal-bias index.

### 0.1 Question
Are genes whose fetal expression switches on abruptly over-represented among scoliosis-associated AMC genes
(intersection genes) compared with AMC-only genes? Origin: in the M4 rod model the upper edge of the stability
corridor is set by the rate of force onset (load rises within about one week, stiffness adapts over about eight;
slow-onset variants with tau_kick 8 and 16 weeks move the edge up; CHANGELOG_m4.md).

### 0.2 Data sources (all already in the cache; no new download)
* Evo-Devo human organ development series, E-MTAB-6814 (Cardoso-Moreira et al. 2019, Nature 571:505), Expression
  Atlas processing (Ensembl 107, median TPM per assay group = organ x stage): `data/processed/
  m8_evodevo_timeseries.parquet` (tidy table of M8, 19,199 genes x 119 assay groups), built from
  `data/raw/external/evodevo/E-MTAB-6814-tpms_all_genes.tsv.gz`.
* Stage and age of every sample: `E-MTAB-6814-configuration.xml.gz` (assay groups) and
  `E-MTAB-6814.condensed-sdrf.tsv.gz` (characteristic `age`), both cached by M5.
* Outcome and covariates: `data/processed/harmonized_gene_sets.parquet`, `data/processed/gene_covariates.parquet`
  (M0: publication count, CDS length, GTEx tau, LOEUF from gnomAD v2.1.1).
* Categories: M0 mapping of the Table 1 categories to GO terms (`amc_sc.m0.TABLE1_TO_GO`; 'Structural' =
  GO:0043292 contractile fiber, 'Extra Cellular Matrix' = GO:0031012), GO annotations as loaded by M0. Table 1 of
  Latypova et al. lists intersection genes only, so the paper's own category labels cannot define a subset that
  contains AMC-only genes.
* Secondary adjustments: `results/m8/evodevo_window_per_gene.csv` (prenatal-bias index),
  `results/m8/gene_specificity_scores.csv` (limb-atlas skeletal-myocyte and tenocyte scores).
Joins use Ensembl gene IDs and HGNC IDs only.

### 0.3 Coverage found (checked before the design, outcome not involved)
* Organs: forebrain, hindbrain, heart, kidney, liver, ovary, testis. **No skeletal muscle, bone, cartilage, tendon,
  spinal cord or nerve.**
* Prenatal stages: 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 16, 18, 19 weeks post conception (wpc). Number of prenatal
  stages per organ: forebrain 12 (no 6 wpc), heart 13, hindbrain 11 (ends at 16 wpc), kidney 13, liver 13,
  ovary 12 (ends at 18 wpc), testis 13. Nothing is sampled between 20 and 38 wpc. Postnatal stages (neonate to
  elderly) exist for forebrain (8), liver (8), heart (6), testis (6), kidney (4); none for hindbrain and ovary.
* Replication: 1 to 5 samples per assay group; among prenatal groups, those with a single sample: forebrain 3,
  heart 1, hindbrain 0, kidney 1, liver 2, ovary 6, testis 3. The value used is the Expression Atlas median.
* All 441 AMC genes are in the table.

### 0.4 Organs and stage axis
* **Organs: all seven**, combined by the pre-stated gene-level rule of 0.6. Skeletal muscle is not an Evo-Devo
  organ and no organ is a validated stand-in for it across a catalogue that mixes muscle, nerve, connective-tissue
  and central nervous system genes. Heart is the only striated-muscle organ and is reported as the pre-named
  single-organ proxy among the per-organ secondaries; it is not the primary because sarcomeric genes of the fast
  skeletal programme (for example MYH3, TNNI2) and the fetal acetylcholine receptor are not cardiac genes.
* **Window: the prenatal stages (4 to 19 wpc).** This is the period in which fetal movement starts (M4 assumes
  week 8) and the only part of the series with weekly sampling. Postnatal stages are used in sensitivity 7f only.
* **Stage axis: post-conception time in weeks, linear** (t = the week of the stage label). M4 states the onset in
  weeks (tau_kick), so a rise time in weeks is the comparable quantity.

### 0.5 Onset steepness per gene and organ (profile = the prenatal stages of one organ)
1. x_s = log2(1 + median TPM) at stage s.
2. Robust pre-smoothing: running median of three with Tukey's end-point rule (y_1 = median(x_1, y_2, 3 y_2 - 2 y_3),
   symmetric at the other end). It removes single-stage spikes (several groups have one sample) and leaves steps
   and monotone ramps unchanged.
3. Monotone fit: least-squares non-decreasing (isotonic) fit m of y over all prenatal stages of the organ.
   Rise amplitude A_up = m(last stage) - m(first stage).
4. Rise time: on the piecewise-linear interpolant of m against t, t10 = last time at or below the 10% level
   (m_first + 0.1 A_up), t90 = first time at or above the 90% level, t50 = first time at or above the 50% level.
5. **Onset steepness S = 0.8 / (t90 - t10)**, in fractions of the rise per week (a linear ramp over T weeks has
   S = 1/T). Because stages are at least one week apart, S <= 1 per week; a step between two stages k weeks apart
   gives S = 1/k. **Onset timing = t50** (wpc).
6. Fit quality: R^2 = 1 - sum (x - m)^2 / sum (x - mean x)^2, computed against the raw (unsmoothed) profile.
7. A least-squares unimodal fit u of y (non-decreasing up to a mode, non-increasing after it; exact, best split of an
   isotonic prefix and an antitonic suffix; ties: earliest split) classifies the profiles without a sustained rise.
8. **Category per organ** (thresholds fixed here: expressed = maximum prenatal median TPM >= 1, as in M5 and M8;
   amplitude threshold 1 log2 unit, a twofold rise of 1 + TPM; R^2 threshold 0.5):
   * `not_expressed`: maximum prenatal median TPM < 1. S = 0.
   * `onset`: A_up >= 1 and R^2 >= 0.5. S as in step 5.
   * `unresolved`: A_up >= 1 and R^2 < 0.5 (a rise that the monotone model does not describe). S undetermined.
   * `transient`: A_up < 1 and the rising limb of u is >= 1 (rise, then fall back). S = 0.
   * `decreasing`: A_up < 1, rising limb of u < 1, falling limb of u >= 1. S = 0.
   * `flat`: none of the above. S = 0.
   S = 0 means "no sustained onset inside the window" (infinite rise time). Flat, decreasing, transient and
   not-expressed genes therefore stay in the analysis with the value 0 and a category label; they are not dropped.

### 0.6 Gene-level value (pre-stated summary over the seven organs)
* If at least one organ is `onset`: the **onset organ** is the organ with the largest A_up among them (ties:
  alphabetical). Gene steepness S_g, timing t50_g and amplitude are those of the onset organ. Category `onset`.
* Otherwise, if at least one organ is `unresolved`: category `unresolved`, S_g undetermined. **These genes are
  excluded from the primary test (fit-quality filter); their number is reported**, and sensitivity 7a sets them to 0.
* Otherwise S_g = 0 with category `not_expressed` (all organs), else `transient` (any organ), else `decreasing`
  (any organ), else `flat`.

### 0.7 PRIMARY TEST (one; fixed by the roadmap)
* Population: AMC genes (`in_A`) with complete M0 covariates and a determined S_g (category not `unresolved`).
* Outcome y: 1 = intersection (AMC and scoliosis), 0 = AMC-only.
* Model: Firth-penalized logistic regression y ~ z(S_g) + z(log10 CDS length) + z(log10(1 + publication count))
  + z(GTEx tau) + z(LOEUF), covariates transformed exactly as `amc_sc.m0.design` (complete cases, z-scores within
  the analysed set, SD with ddof 0); z(S_g) likewise.
* Statistic: odds ratio per SD of S_g, 95% profile-penalized-likelihood interval, 1-df penalized likelihood-ratio
  p-value, **two-sided**. The same model without covariates is reported next to it (naive).
* Pre-stated direction for the label 'supported': odds ratio > 1 (abrupt-onset genes over-represented among
  intersection genes) and raw p < 0.05. The p-value is not corrected here (Tier 3 family, corrected by the lead).
* Not assessable if fewer than 100 genes are analysed, or fewer than 30 in either outcome group, or fewer than 50
  genes have S_g > 0.
* Sensitivity anticipated from the sample size alone (no outcome used): with about 400 genes and an outcome share
  near one half, SE(log OR per SD) is about 1/sqrt(n/4) = 0.10, so the test has about 80% power for an odds ratio
  of about 1.32 (or 0.76) per SD and little power below 1.2. The realised value (2.80 x SE) is reported.

### 0.8 Secondary analyses (p-values uncorrected and labelled secondary; none changes the primary outcome)
1. Naive (unadjusted) version of the primary model.
2. Steepness by organ: for each of the seven organs the same Firth model with the organ's own S (0 for its
   zero categories, organ-level `unresolved` excluded), naive and adjusted. Heart is the pre-named muscle proxy.
3. Timing of onset: among `onset` genes, odds ratio per SD of t50_g (naive, adjusted), and the model with S_g and
   t50_g together. Category table (onset / unresolved / transient / decreasing / flat / not_expressed by outcome)
   with a chi-square test of independence (categories with fewer than 5 genes merged into `flat`).
4. Two-part model: indicator of an onset plus S_g centred among onset genes (0 otherwise); 2-df joint penalized
   likelihood-ratio test and the two coefficients.
5. Primary model restricted to (a) contractile-fibre genes (GO:0043292, M0 mapping of 'Structural'), (b)
   extracellular-matrix genes (GO:0031012), (c) their union. Each is 'not assessable' below 40 genes, 10 per outcome
   group or 10 genes with S_g > 0.
6. Hub genes MYH3, TNNI2, CHRNG, PIEZO2, RYR1, FBN2: descriptive table per organ (category, S, t50, amplitude, R^2,
   maximum TPM) and gene-level values. No test.
7. Sensitivity of the primary model (same covariates): (a) unresolved genes set to S = 0; (b) onset genes only;
   (c) rank-based normal scores of S_g; (d) ordinal stage axis (S in fractions of the rise per stage: 'fewest
   stages from 10% to 90%'); (e) linear TPM scale for fit and rise time (amplitude rule still twofold in 1 + TPM);
   (f) whole series including postnatal stages on a log2 post-conception-age axis, five organs with postnatal
   samples (postnatal age = 38 weeks + median age of the group's samples; 38 wpc is the end of the sampling gap
   stated by Cardoso-Moreira et al. 2019); (g) somatic organs only (ovary and testis left out); (h) alternative
   summaries over onset organs: maximum S, median S; (i) 'rise to peak' model: rising limb of the unimodal fit,
   so that transient profiles count as onsets; (j) no pre-smoothing; (k) threshold grid amplitude in (0.5, 1, 2)
   x R^2 in (0.25, 0.5, 0.75); (l) additional covariate: M8 prenatal-bias index; (m) additional covariates: M8
   limb-atlas skeletal-myocyte and tenocyte specificity scores. Chondrocyte and osteoblast scores are not used
   anywhere (stopping rule R2).
8. Descriptive: genome-wide category shares (all genes of the M8 tidy table) next to those of the AMC genes; the
   steepness values that correspond to the M4 onset constants under an exponential approach (10-90% rise time =
   tau ln 9: tau_kick 1, 8, 16 weeks give S = 0.364, 0.0455, 0.0228 per week) and the
   share of onset genes above each.
9. Fetal skeletal muscle itself: checked for a stage-resolved series in the cache; reported as not assessable if
   none exists.

### 0.9 Blinded development of the definition (outcome never involved)
The definition was fixed after looking at the predictor only (441 AMC genes, flag `in_A`). A first draft measured the
rise up to the peak of a unimodal fit. In that draft 232 genes had an onset and 56 of them fell back by at least half
of the rise before 19 wpc; these transient profiles (often two elevated stages at 6-7 wpc at a few TPM) made up most
of the upper tail of S. A transient bump is not a switch-on, so the primary definition became the monotone
('sustained') fit of 0.5, which is also the first form named in the task; the draft is kept as sensitivity 7i.
Category counts of the final definition among the 441 AMC genes (outcome-blind): onset 181, decreasing 119, flat 58,
transient 47, unresolved 34, not expressed 2; onset organs: testis 40, ovary 40, forebrain 35, hindbrain 30,
kidney 17, heart 13, liver 6. The share of gonadal onset organs is noted as a limitation and motivates 7g; the
seven-organ rule was not changed after this look.

### 0.10 Caveats fixed in advance
* Expression steepness in bulk organ samples is a proxy for the rate of force onset in M4, not a measurement of it.
  Bulk steepness also reflects changes in cell-type composition, and the organs are not muscle, tendon or spine.
* Resolution: sampling is weekly up to 13 wpc and then 16, 18, 19 wpc; a rise between 13 and 16 wpc cannot score
  above 1/3 per week. Steepness and timing are therefore partly confounded (addressed by 3 and 7d).
* AMC-only genes are 'not annotated with scoliosis', which is not 'no scoliosis': a missing HPO scoliosis annotation
  is predictable from a gene's earlier phenotype profile (follow-up item D, lead message 2026-11-30).
* The M0 covariates enter as in M0; the result is an association inside a curated catalogue.

### 0.11 Outputs
`results/m16/`: `m16_primary_test.json`, `onset_steepness_per_gene.csv`, `onset_steepness_per_organ.csv`,
`steepness_tests.csv`, `organ_tests.csv`, `category_counts.csv`, `hub_genes.csv`, `sensitivity_grid.csv`,
`coverage.csv`, `genome_wide_categories.csv`, `m4_bridge.csv`, `run_summary.json`. Reusable:
`data/processed/m16_onset_steepness.parquet` (gene x organ, all genes of the M8 tidy table),
`data/processed/m16_onset_gene_level.parquet`.


## 1. Execution log (after the design was logged)

* 2026-11-30, before 08:07 UTC (before the design). Repository and the two caches restored; README, roadmap, step logs
  of M4, M5 and M8, and the modules `m0`, `stats`, `firthx`, `devwindow`, `mechanism` read. Coverage of the Evo-Devo
  series checked (0.3). `src/amc_sc/onset.py` written and run on the 441 AMC genes selected by `in_A`; the outcome
  column was not read into any merged table (0, 0.9). No network request was made in this step: every input is in
  the cache. One web search confirmed the sampling gap "between 20 and 38 weeks post-conception" in the legend of
  Cardoso-Moreira et al. 2019 (PubMed 31243369), the source of the constant 38 wpc used only in sensitivity 7f.
* About 07:47 UTC. Message from the lead (frame c41fa6ba) with the handoff note FOLLOWUP_HANDOFF_TO_PIPELINE.md and two
  project rules; see section 4.
* 08:07:02 UTC. Design section written and saved as the artifact `CHANGELOG_m16_design_preregistration.md`
  (version 9ae6231c-ea02-4725-861d-6516e0055941, SHA-256
  4415889a0cdb97feb09f7c1a6b5f9a7540b09167d63ccb1c5e063cd34844625a, 14,953 bytes) before any merge of predictor and
  outcome. Section 0 of this file is that artifact, byte for byte (tested).
* After 08:07 UTC. The cell that writes `src/amc_sc/m16.py` and runs it was not executed: the platform safety check
  could not run and asked for the user's approval. It was not resubmitted and no other route was used. The onset
  tests (15) were written and passed meanwhile. The user was asked, approved, and the identical cell was submitted
  once. First run of `amc_sc.m16.run()`: 13 s.
* The primary result was verified independently with the M0 implementation `stats.firth_logistic` (same odds ratio
  and p to 7 digits) and with an ordinary maximum-likelihood logistic regression (odds ratio 0.844, likelihood-ratio
  p 0.124; not a reported result, a cross-check of the fit).
* After the results had been seen: two post hoc rows added to the runner (deviation 3); runner tests written; gate
  run. Log closed 2026-11-30T08:50+00:00 UTC.

## 2. Results

All numbers are read from `results/m16/`. p-values other than the primary are uncorrected.

### 2.1 Coverage and the predictor
* 441 of 441 AMC genes are in the Evo-Devo table. Seven organs, none of them muscle, tendon, cartilage, bone,
  spinal cord or nerve. 13 prenatal time points (4 to 19 wpc); 11 to 13 per organ.
* Gene-level categories of the 441 AMC genes: decreasing 119, flat 58, not_expressed 2, onset 181, transient 47, unresolved 34.
  Onset organs of the 181 onset genes: forebrain 35, heart 13, hindbrain 30, kidney 17, liver 6, ovary 40, testis 40
  (80 of 181 are gonads).
* **34 genes (7.7%) are `unresolved` and are excluded from the primary test** by the
  pre-stated fit-quality filter; 3 further genes lack an M0 covariate.
  Among the six hub genes, MYH3, TNNI2, CHRNG, FBN2 are unresolved (table 2.6).

| Category | intersection | AMC-only | share of intersection | share of AMC-only | all genes of the tidy table (share) |
|---|---|---|---|---|---|
| onset | 87 | 94 | 0.380 | 0.443 | 7680 (0.400) |
| unresolved | 20 | 14 | 0.087 | 0.066 | 1151 (0.060) |
| transient | 26 | 21 | 0.114 | 0.099 | 1330 (0.069) |
| decreasing | 61 | 58 | 0.266 | 0.274 | 4469 (0.233) |
| flat | 33 | 25 | 0.144 | 0.118 | 2881 (0.150) |
| not_expressed | 2 | 0 | 0.009 | 0.000 | 1688 (0.088) |

Category by outcome (secondary, uncorrected; not_expressed merged into flat):
chi-square 2.95, df 4, p 0.57.

### 2.2 PRIMARY TEST
Firth logistic regression of intersection membership on onset steepness with the four M0 covariates,
n = 404 (208 intersection, 196 AMC-only;
179 genes with S > 0; SD of S 0.167 per week):

* **Odds ratio per SD of steepness 0.852, 95% interval 0.679 to 1.051
  (profile penalized likelihood), penalized likelihood-ratio p = 0.136, two-sided, raw.**
* Without covariates: odds ratio 0.854 (0.694 to
  1.038), p = 0.114.
* **Outcome: not supported.** The pre-stated direction was an odds ratio above 1; the estimate lies below 1 and the
  interval includes 1. Abrupt-onset genes are not over-represented among intersection genes.
* Sensitivity of the test: the realised standard error (0.112) gives about 80% power for an odds ratio of
  1.37 (or 0.73) per SD.
  The upper interval limit (1.05) bounds any over-representation in the hypothesised direction.

### 2.3 Secondary, sensitivity and post hoc models (gene level)

| Analysis | Term | Model | n (int / AMC-only) | genes with predictor > 0 | OR per SD (95% CI) | p | Label |
|---|---|---|---|---|---|---|---|
| primary: gene-level steepness, monotone fit, seven organs | onset steepness S (per week) | naive | 404 (208 / 196) | 179 | 0.85 (0.69-1.04) | 0.114 | naive version of the primary, uncorrected |
| primary: gene-level steepness, monotone fit, seven organs | onset steepness S (per week) | adjusted | 404 (208 / 196) | 179 | 0.85 (0.68-1.05) | 0.136 | primary, raw |
| 3 timing: t50 among onset genes | onset timing t50 (wpc) | naive | 179 (87 / 92) | 179 | 1.15 (0.86-1.55) | 0.332 | secondary, uncorrected |
| 3 timing: t50 among onset genes | onset timing t50 (wpc) | adjusted | 179 (87 / 92) | 179 | 1.11 (0.83-1.50) | 0.481 | secondary, uncorrected |
| 3 timing: S and t50 together, onset genes | onset steepness S (per week) | naive | 179 (87 / 92) | 179 | 0.86 (0.62-1.16) | 0.331 | secondary, uncorrected |
| 3 timing: S and t50 together, onset genes | onset timing t50 (wpc) | naive | 179 (87 / 92) | 179 | 1.11 (0.82-1.51) | 0.494 | secondary, uncorrected |
| 3 timing: S and t50 together, onset genes | joint test: onset steepness S (per week); onset timing t50 (wpc) | naive | 179 (87 / 92) | 179 | LR 1.88, df 2 | 0.390 | secondary, uncorrected |
| 3 timing: S and t50 together, onset genes | onset steepness S (per week) | adjusted | 179 (87 / 92) | 179 | 0.92 (0.66-1.27) | 0.632 | secondary, uncorrected |
| 3 timing: S and t50 together, onset genes | onset timing t50 (wpc) | adjusted | 179 (87 / 92) | 179 | 1.09 (0.80-1.49) | 0.578 | secondary, uncorrected |
| 3 timing: S and t50 together, onset genes | joint test: onset steepness S (per week); onset timing t50 (wpc) | adjusted | 179 (87 / 92) | 179 | LR 0.72, df 2 | 0.698 | secondary, uncorrected |
| 4 two-part model: onset indicator and steepness among onset genes | sustained onset present (indicator) | naive | 404 (208 / 196) | 179 | 0.90 (0.74-1.10) | 0.303 | secondary, uncorrected |
| 4 two-part model: onset indicator and steepness among onset genes | S centred among onset genes (0 otherwise) | naive | 404 (208 / 196) | 179 | 0.89 (0.72-1.08) | 0.234 | secondary, uncorrected |
| 4 two-part model: onset indicator and steepness among onset genes | joint test: sustained onset present (indicator); S centred among onset genes (0 otherwise) | naive | 404 (208 / 196) | 179 | LR 2.48, df 2 | 0.289 | secondary, uncorrected |
| 4 two-part model: onset indicator and steepness among onset genes | sustained onset present (indicator) | adjusted | 404 (208 / 196) | 179 | 0.85 (0.69-1.05) | 0.141 | secondary, uncorrected |
| 4 two-part model: onset indicator and steepness among onset genes | S centred among onset genes (0 otherwise) | adjusted | 404 (208 / 196) | 179 | 0.93 (0.75-1.13) | 0.453 | secondary, uncorrected |
| 4 two-part model: onset indicator and steepness among onset genes | joint test: sustained onset present (indicator); S centred among onset genes (0 otherwise) | adjusted | 404 (208 / 196) | 179 | LR 2.66, df 2 | 0.264 | secondary, uncorrected |
| 5 restricted to contractile fibre (GO:0043292; M0 mapping of 'Structural') | onset steepness S (per week) | naive | 37 (24 / 13) | 22 | not assessable: fewer than 40 genes (37) | - | secondary, uncorrected |
| 5 restricted to contractile fibre (GO:0043292; M0 mapping of 'Structural') | onset steepness S (per week) | adjusted | 37 (24 / 13) | 22 | not assessable: fewer than 40 genes (37) | - | secondary, uncorrected |
| 5 restricted to extracellular matrix (GO:0031012; M0 mapping of 'Extra Cellular Matrix') | onset steepness S (per week) | naive | 38 (19 / 19) | 31 | not assessable: fewer than 40 genes (38) | - | secondary, uncorrected |
| 5 restricted to extracellular matrix (GO:0031012; M0 mapping of 'Extra Cellular Matrix') | onset steepness S (per week) | adjusted | 38 (19 / 19) | 31 | not assessable: fewer than 40 genes (38) | - | secondary, uncorrected |
| 5 restricted to contractile fibre or extracellular matrix (GO:0043292, GO:0031012) | onset steepness S (per week) | naive | 72 (41 / 31) | 50 | 0.46 (0.21-0.83) | 0.007 | secondary, uncorrected |
| 5 restricted to contractile fibre or extracellular matrix (GO:0043292, GO:0031012) | onset steepness S (per week) | adjusted | 72 (41 / 31) | 50 | 0.35 (0.13-0.73) | 0.003 | secondary, uncorrected |
| post hoc: contractile fibre or extracellular matrix, rank-based normal scores | normal scores of S | naive | 72 (41 / 31) | 50 | 0.51 (0.28-0.86) | 0.011 | post hoc, uncorrected |
| post hoc: contractile fibre or extracellular matrix, rank-based normal scores | normal scores of S | adjusted | 72 (41 / 31) | 50 | 0.37 (0.18-0.70) | 0.001 | post hoc, uncorrected |
| post hoc: contractile fibre or extracellular matrix, onset indicator only | sustained onset present (indicator) | naive | 72 (41 / 31) | 50 | 0.74 (0.45-1.18) | 0.211 | post hoc, uncorrected |
| post hoc: contractile fibre or extracellular matrix, onset indicator only | sustained onset present (indicator) | adjusted | 72 (41 / 31) | 50 | 0.55 (0.30-0.94) | 0.027 | post hoc, uncorrected |
| 7a unresolved genes set to S = 0 | onset steepness S | naive | 437 (228 / 209) | 179 | 0.85 (0.69-1.02) | 0.085 | sensitivity, uncorrected |
| 7a unresolved genes set to S = 0 | onset steepness S | adjusted | 437 (228 / 209) | 179 | 0.84 (0.68-1.03) | 0.088 | sensitivity, uncorrected |
| 7b onset genes only | onset steepness S | naive | 179 (87 / 92) | 179 | 0.84 (0.61-1.12) | 0.234 | sensitivity, uncorrected |
| 7b onset genes only | onset steepness S | adjusted | 179 (87 / 92) | 179 | 0.90 (0.65-1.23) | 0.523 | sensitivity, uncorrected |
| 7c rank-based normal scores of S | normal scores of S | naive | 404 (208 / 196) | 179 | 0.83 (0.66-1.05) | 0.126 | sensitivity, uncorrected |
| 7c rank-based normal scores of S | normal scores of S | adjusted | 404 (208 / 196) | 179 | 0.80 (0.61-1.03) | 0.082 | sensitivity, uncorrected |
| 7d ordinal stage axis (S per stage) | onset steepness S | naive | 404 (208 / 196) | 179 | 0.89 (0.72-1.07) | 0.219 | sensitivity, uncorrected |
| 7d ordinal stage axis (S per stage) | onset steepness S | adjusted | 404 (208 / 196) | 179 | 0.87 (0.71-1.08) | 0.207 | sensitivity, uncorrected |
| 7e linear TPM scale | onset steepness S | naive | 393 (204 / 189) | 166 | 0.84 (0.68-1.03) | 0.089 | sensitivity, uncorrected |
| 7e linear TPM scale | onset steepness S | adjusted | 393 (204 / 189) | 166 | 0.81 (0.65-1.00) | 0.054 | sensitivity, uncorrected |
| 7f whole series incl. postnatal stages, log2 post-conception age, five organs | onset steepness S | naive | 389 (201 / 188) | 108 | 0.76 (0.58-0.95) | 0.012 | sensitivity, uncorrected |
| 7f whole series incl. postnatal stages, log2 post-conception age, five organs | onset steepness S | adjusted | 389 (201 / 188) | 108 | 0.75 (0.56-0.94) | 0.013 | sensitivity, uncorrected |
| 7g somatic organs only (ovary and testis left out) | onset steepness S | naive | 409 (213 / 196) | 119 | 0.84 (0.68-1.02) | 0.083 | sensitivity, uncorrected |
| 7g somatic organs only (ovary and testis left out) | onset steepness S | adjusted | 409 (213 / 196) | 119 | 0.84 (0.66-1.03) | 0.096 | sensitivity, uncorrected |
| 7i rise-to-peak (unimodal) model, transient profiles count as onsets | onset steepness S | naive | 409 (214 / 195) | 230 | 1.05 (0.87-1.28) | 0.599 | sensitivity, uncorrected |
| 7i rise-to-peak (unimodal) model, transient profiles count as onsets | onset steepness S | adjusted | 409 (214 / 195) | 230 | 1.09 (0.88-1.35) | 0.443 | sensitivity, uncorrected |
| 7j no pre-smoothing | onset steepness S | naive | 398 (205 / 193) | 216 | 0.84 (0.68-1.02) | 0.080 | sensitivity, uncorrected |
| 7j no pre-smoothing | onset steepness S | adjusted | 398 (205 / 193) | 216 | 0.85 (0.67-1.05) | 0.144 | sensitivity, uncorrected |
| 7h summary: maximum S over onset organs | maximum S over onset organs | naive | 404 (208 / 196) | 179 | 0.79 (0.64-0.97) | 0.023 | sensitivity, uncorrected |
| 7h summary: maximum S over onset organs | maximum S over onset organs | adjusted | 404 (208 / 196) | 179 | 0.77 (0.62-0.96) | 0.017 | sensitivity, uncorrected |
| 7h summary: median S over onset organs | median S over onset organs | naive | 404 (208 / 196) | 179 | 0.82 (0.67-1.00) | 0.053 | sensitivity, uncorrected |
| 7h summary: median S over onset organs | median S over onset organs | adjusted | 404 (208 / 196) | 179 | 0.81 (0.64-1.00) | 0.051 | sensitivity, uncorrected |
| 7l additionally adjusted for the M8 prenatal-bias index | onset steepness S | naive | 404 (208 / 196) | 179 | 0.85 (0.69-1.04) | 0.114 | sensitivity, uncorrected |
| 7l additionally adjusted for the M8 prenatal-bias index | onset steepness S | adjusted | 404 (208 / 196) | 179 | 0.87 (0.70-1.08) | 0.215 | sensitivity, uncorrected |
| 7m additionally adjusted for M8 limb skeletal-myocyte and tenocyte scores | onset steepness S | naive | 404 (208 / 196) | 179 | 0.85 (0.69-1.04) | 0.114 | sensitivity, uncorrected |
| 7m additionally adjusted for M8 limb skeletal-myocyte and tenocyte scores | onset steepness S | adjusted | 404 (208 / 196) | 179 | 0.84 (0.67-1.04) | 0.110 | sensitivity, uncorrected |

Reading:
* Timing of onset (t50 among onset genes): adjusted odds ratio per SD 1.11
  (0.83-1.50), p 0.48. Two-part model: joint 2-df test p
  0.26; onset indicator 0.85 (0.69-1.05),
  steepness among onset genes 0.93 (0.75-1.13).
* Sensitivity analyses 7a to 7m: adjusted odds ratios from 0.75 to 1.09; 12 of 13 are
  below 1. The only one above 1 is the rise-to-peak model 7i (1.09,
  0.88-1.35), in which transient profiles count as onsets. Two variants have an
  uncorrected p below 0.05, both **against** the hypothesised direction: the whole series on a log2 age axis (7f,
  0.75, 0.56-0.94, p 0.013) and the maximum S over
  onset organs (7h, 0.77, 0.62-0.96, p 0.017).
  Adjusting for the M8 prenatal-bias index (7l) gives 0.87 (p 0.22); adjusting for
  the M8 myocyte and tenocyte scores (7m) gives 0.84 (p 0.11).
* Category-restricted models (item 5). Contractile-fibre genes alone
  (43 AMC genes annotated, 37 analysable)
  and extracellular-matrix genes alone
  (43 annotated, 38
  analysable) are **not assessable** (fewer than 40 genes). Their union (n = 72: 41
  intersection, 31 AMC-only) gives an adjusted odds ratio of 0.35
  (0.13-0.73), p 0.0026 (naive 0.46, p
  0.0067), again **against** the hypothesised direction: among structural and matrix genes, steeper
  onsets are found in AMC-only genes. Post hoc checks (added after this was seen): rank-based normal scores
  0.37 (0.18-0.70), p 0.0013; onset indicator
  alone 0.55 (0.30-0.94), p 0.027. This is
  one of 35 adjusted secondary, sensitivity and post hoc p-values in this step, on 72 genes, with onset organs
  that are mostly not muscle or connective tissue (the steepest: MYH7B in testis, MYH8 in kidney, RELN and COL11A2 in
  forebrain). It is recorded as an exploratory observation, not as a finding.

### 2.4 Steepness by organ (secondary)

| Organ | prenatal stages | onset / unresolved / transient / decreasing / flat / not expressed (441 AMC genes) | Model | n | OR per SD (95% CI) | p (secondary, uncorrected) |
|---|---|---|---|---|---|---|
| forebrain | 12 | 57 / 12 / 20 / 117 / 200 / 35 | naive | 425 | 0.90 (0.74-1.09) | 0.272 |
| forebrain | 12 | 57 / 12 / 20 / 117 / 200 / 35 | adjusted | 425 | 0.87 (0.71-1.06) | 0.168 |
| heart (pre-named muscle proxy) | 13 | 23 / 12 / 12 / 147 / 210 / 37 | naive | 425 | not assessable: fewer than 50 genes with a positive predictor (22) | - |
| heart (pre-named muscle proxy) | 13 | 23 / 12 / 12 / 147 / 210 / 37 | adjusted | 425 | not assessable: fewer than 50 genes with a positive predictor (22) | - |
| hindbrain | 11 | 66 / 14 / 21 / 108 / 214 / 18 | naive | 424 | 0.95 (0.78-1.14) | 0.568 |
| hindbrain | 11 | 66 / 14 / 21 / 108 / 214 / 18 | adjusted | 424 | 0.92 (0.76-1.11) | 0.390 |
| kidney | 13 | 35 / 13 / 26 / 77 / 273 / 17 | naive | 424 | not assessable: fewer than 50 genes with a positive predictor (34) | - |
| kidney | 13 | 35 / 13 / 26 / 77 / 273 / 17 | adjusted | 424 | not assessable: fewer than 50 genes with a positive predictor (34) | - |
| liver | 13 | 11 / 14 / 6 / 121 / 217 / 72 | naive | 423 | not assessable: fewer than 50 genes with a positive predictor (11) | - |
| liver | 13 | 11 / 14 / 6 / 121 / 217 / 72 | adjusted | 423 | not assessable: fewer than 50 genes with a positive predictor (11) | - |
| ovary | 12 | 76 / 14 / 30 / 63 / 238 / 20 | naive | 423 | 0.86 (0.69-1.04) | 0.110 |
| ovary | 12 | 76 / 14 / 30 / 63 / 238 / 20 | adjusted | 423 | 0.85 (0.68-1.03) | 0.107 |
| testis | 13 | 61 / 31 / 12 / 70 / 249 / 18 | naive | 409 | 1.03 (0.85-1.25) | 0.764 |
| testis | 13 | 61 / 31 / 12 / 70 / 249 / 18 | adjusted | 409 | 1.01 (0.83-1.23) | 0.910 |

Heart, the pre-named muscle proxy, is not assessable: too few AMC genes have a sustained onset there. No organ
shows an association.

### 2.5 Threshold grid (sensitivity 7k)

| amplitude threshold (log2) | R2 threshold | onset genes | unresolved genes | n | OR per SD (95% CI), adjusted | p (sensitivity, uncorrected) |
|---|---|---|---|---|---|---|
| 0.5 | 0.25 | 288 | 43 | 395 | 0.93 (0.76-1.14) | 0.477 |
| 0.5 | 0.5 | 239 | 92 | 346 | 0.84 (0.66-1.04) | 0.115 |
| 0.5 | 0.75 | 150 | 181 | 259 | 0.76 (0.57-0.99) | 0.042 |
| 1 | 0.25 | 200 | 15 | 423 | 0.87 (0.70-1.06) | 0.173 |
| 1 | 0.5 (primary setting) | 181 | 34 | 404 | 0.85 (0.68-1.05) | 0.136 |
| 1 | 0.75 | 130 | 85 | 355 | 0.89 (0.70-1.10) | 0.276 |
| 2 | 0.25 | 93 | 2 | 435 | 0.93 (0.75-1.12) | 0.439 |
| 2 | 0.5 | 90 | 5 | 433 | 0.94 (0.76-1.13) | 0.502 |
| 2 | 0.75 | 76 | 19 | 419 | 0.86 (0.68-1.05) | 0.146 |

One cell of the grid (amplitude 0.5, R2 0.75; 181 of 441 genes unresolved) has an uncorrected p below 0.05, against
the hypothesised direction; the other eight do not.

### 2.6 Hub genes (descriptive)

| Gene | gene-level category | onset organ | S (per week) | t50 (wpc) | per organ: category (maximum prenatal TPM) |
|---|---|---|---|---|---|
| MYH3 | unresolved | - | NA | NA | forebrain decreasing (5); heart transient (12); hindbrain decreasing (23); kidney transient (51); liver flat (5); ovary unresolved (19); testis decreasing (11) |
| TNNI2 | unresolved | - | NA | NA | forebrain not_expressed (0.8); heart flat (12); hindbrain flat (1); kidney transient (12); liver flat (5); ovary transient (15); testis unresolved (26) |
| CHRNG | unresolved | - | NA | NA | forebrain not_expressed (0.7); heart decreasing (1); hindbrain decreasing (2); kidney unresolved (9); liver not_expressed (0.4); ovary decreasing (2); testis decreasing (3) |
| PIEZO2 | onset | testis | 0.320 | 14.565 | forebrain decreasing (7); heart decreasing (12); hindbrain decreasing (12); kidney decreasing (36); liver flat (6); ovary decreasing (24); testis onset (33) |
| RYR1 | decreasing | - | 0 | NA | forebrain flat (3); heart decreasing (4); hindbrain flat (7); kidney decreasing (8); liver flat (1); ovary flat (11); testis flat (8) |
| FBN2 | unresolved | - | NA | NA | forebrain decreasing (226); heart decreasing (451); hindbrain decreasing (228); kidney flat (186); liver flat (20); ovary decreasing (144); testis unresolved (200) |

The proxy does not measure the genes on which the M4 scenario rests: for MYH3, TNNI2 and CHRNG the profiles in
these organs are transient, decreasing, flat or irregular and no organ gives a resolved onset; FBN2 is decreasing in
four organs and unresolved in testis; RYR1 has no sustained rise of twofold or more in any organ; the only resolved
onset (PIEZO2) is in testis.

### 2.7 Relation to the M4 onset constants (descriptive)

| M4 tau_kick (weeks) | 10-90% rise time (weeks) | equivalent S (per week) | onset genes at or above (of 181) |
|---|---|---|---|
| 1 | 2.20 | 0.3641 | 21 (0.116) |
| 8 | 17.58 | 0.0455 | 181 (1.000) |
| 16 | 35.16 | 0.0228 | 181 (1.000) |

A 15-week window cannot give S below 0.8/15 = 0.053 per week, so every measured onset is "faster" than the
two slow-onset variants of M4 (tau_kick 8 and 16 weeks); the series cannot separate those regimes.

### 2.8 Fetal skeletal muscle
Not assessable: the cell-atlas table of M8 (columns: atlas, ensembl_gene_id, hgnc_id, cell_type, expr, frac_expressing, expr_unit, n_cells) holds one value per gene and cell type; neither the limb atlas summary nor the Cao 2020 aggregate in the cache is resolved by developmental stage, so onset steepness in fetal skeletal myocytes cannot be computed from cached data.

## 3. Deviations and declarations

1. **Window (design choice, before the outcome).** The primary steepness uses the 13 prenatal time points (4 to 19
   wpc) only. The postnatal stages of the series (neonate to elderly) enter sensitivity 7f only.
2. **Fit-quality filter (pre-stated).** 34 of 441 AMC genes (7.7%) are `unresolved` and are
   not in the primary test; with the 3 genes lacking a covariate, the primary
   test uses 404 of 441 genes. Sensitivity 7a (unresolved set to 0, n = 437): odds ratio
   0.84 (0.68-1.03), p 0.088.
3. **Post hoc (after results were seen).** Two robustness rows for the category-restricted union model (rank-based
   normal scores; onset indicator alone) were added to the runner and are labelled `post hoc` in
   `steepness_tests.csv`. Nothing else was added, removed or changed after the outcome was joined; the primary
   test, its inclusion rule and all thresholds are as logged.
4. **Definition developed on the predictor (before the outcome).** The steepness definition was changed once after
   a blinded look at the predictor distribution (0.9); the earlier draft is sensitivity 7i.
5. **Covariate file.** `gene_covariates.parquet` was loaded once in full before the design to list its columns; the
   outcome columns in it were not displayed, selected or merged (0).
6. **Substituted source: organ.** Skeletal muscle is not in Evo-Devo. All seven organs are used with the pre-stated
   rule; the per-organ test for heart (pre-named proxy), kidney and liver is not assessable.
7. **Substituted definition: categories.** 'Structural' and 'Extra Cellular Matrix' are defined by the GO terms of
   the M0 mapping, because the paper's Table 1 labels exist for intersection genes only.
8. **Platform hold.** One cell was held by the platform safety check; it was run after the user's approval (1).
9. **No new download.** `data/raw/MANIFEST_m16_entries.json` is empty and no `m16_raw_cache.tar` is delivered.
   `data/raw/MANIFEST.json` and every other existing file are unchanged (checked by hash against the start archive).
10. **Heavier use of M8 output than of the raw table.** The runner reads `data/processed/m8_evodevo_timeseries.parquet`
    (M8) rather than re-parsing the 90 MB raw table; a test checks it against the raw M5 extract for the hub genes,
    and M8's own tests check all AMC genes.
11. **Restart.** After the gate had passed (08:51 UTC), the cell that packed the bundle did not return for 45
    minutes; the lead stopped and resumed this step. Kernel state was lost, files were intact. Nothing was
    recomputed differently: the gate was re-run on the unchanged files (10:19 UTC, 36 tests, 0 failures, 0 errors,
    0 skipped) and the bundle was packed in small steps. A second stall followed (a command that copied result
    tables into the workspace root did not return for 25 minutes) and the step was resumed again; no copies are
    made, artifacts are saved from their repository paths. Only this log changed after the last gate run.

## 4. Message from the lead (2026-11-30) and what changed because of it

Received from frame c41fa6ba while the coverage check was running: handoff note FOLLOWUP_HANDOFF_TO_PIPELINE.md
(sections 2 and 3) and two rules. R1: the design is saved, time-stamped and as an artifact, before predictor and
outcome tables are merged at all, including merges made only to count missing values. R2: chondrocyte and
osteoblast specificity scores are not tested against any further existing label.
Changes made: (a) the design was saved as an artifact before any merge, and completeness was counted on the
predictor table and on the covariate table separately (0); (b) sensitivity 7m uses the skeletal-myocyte and tenocyte
scores only, read with an explicit column list, and a test asserts that the chondrocyte and osteoblast columns are
never read; (c) the caveat "not annotated is not no scoliosis" is in the design (0.10) and in the primary JSON;
(d) the M8 result is treated as a property of the curated AMC gene set: 7m is an adjustment, not a test of M8.

## 5. Reproduction and files

* `python scripts/run_milestone.py m16` (13 s, offline) regenerates the 12 files in `results/m16/` and the two
  `data/processed/m16_*` tables byte-identically (tested). No stochastic step; seed 42 is set.
* `python scripts/gate.py m16` runs `tests/test_m16.py`.
* No package was added; `requirements_m16.txt` is not needed. Environment `amcsc`.
* New files: `src/amc_sc/onset.py`, `src/amc_sc/m16.py`, `tests/test_m16.py`, `CHANGELOG_m16.md`,
  `data/raw/MANIFEST_m16_entries.json`, `results/m16/*`, `results/gates/m16.json`,
  `data/processed/m16_onset_steepness.parquet` (gene x organ, 19199 genes x 7
  organs), `data/processed/m16_onset_gene_level.parquet`.

## 6. Limits of what this step shows

* The test is of a proxy. Bulk-organ expression steepness in brain, heart, kidney, liver and gonads is not the rate
  of force onset in fetal muscle; the hub genes of the M4 scenario are not measurable with it (2.6).
* The M4 hypothesis ("rate of force onset sets the upper stability limit") is therefore **not tested** by this
  result in either direction. What is shown: within the curated AMC catalogue, a sustained, abrupt prenatal rise of
  expression in the Evo-Devo organs does not mark the genes that carry a scoliosis annotation.
* AMC-only is 'not annotated', not 'no scoliosis'.
* The direction of most estimates (odds ratio below 1) and the nominal results in 2.3 and 2.5 are uncorrected and
  exploratory. No explanation for that direction was tested here; the category shares do not differ between the
  groups (2.1).
