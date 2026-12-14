# Track D — results: time-split prediction of genes that gain an HPO scoliosis annotation

This track executes roadmap step **M15** (scoliosis-annotation model with HPO time-split validation) early.
Design saved before any outcome was joined to a predictor: **2026-11-30T04:49:05Z** (`gp_preregistration.md`). Analysis completed
2026-11-30T05:10:17Z. All numbers below are read from `gp_results.json` / `gp_results.csv` written by `gp_analysis.py`.
These are research findings about database curation; they are not validated for clinical use and imply no clinical
recommendation.

**Terms.** *HPO* (Human Phenotype Ontology) is the standard vocabulary used to annotate genes and diseases with clinical
features; a gene "gains a scoliosis annotation" when a disease linked to it is newly annotated with scoliosis
(HP:0002650 or a more specific term). *AUROC* (area under the ROC curve) is the probability that a gene that gained the
annotation is ranked above one that did not (0.5 = chance). *AUPRC* (area under the precision–recall curve, estimated as
average precision) measures how concentrated the true gains are at the top of the ranking; its chance level equals the
share of genes that gained. *Out-of-fold* predictions are made for each gene by a model that never saw that gene.
*Nested cross-validation* chooses the amount of regularisation (shrinkage of coefficients) using only the training part
of each split. *Calibration slope* compares predicted with observed risk: 1 is ideal, above 1 means predictions are too
compressed toward the average. *C* is the inverse regularisation strength of the logistic regression (smaller C =
stronger shrinkage).

## Result
- **Universe:** 4,713 protein-coding genes are annotated in HPO v2022-02-14
  (5 annotated Entrez IDs with no current HGNC entry, all non-coding,
  dropped); 1,036 already carry a scoliosis-branch annotation, leaving 3,677 genes;
  **129** (3.5%) gained a retained scoliosis-branch annotation by v2026-09-01
  (46 universe genes are absent from the 2026 file and count as non-events).
- **Primary test (pre-registered, one-sided, α = 0.05):** the full model on time-safe features (56
  features) against a baseline of log publication count plus baseline annotation depth. AUROC
  **0.753** vs **0.649**; ΔAUROC **+0.104** (95% CI +0.071 to
  +0.139); one-sided bootstrap p = 0.0005 (B = 2,000; this is the smallest value
  the bootstrap can return, 0.0005: no resample had Δ ≤ 0). **Verdict: supported.**
- AUPRC 0.118 (full) vs 0.070 (baseline); chance level 0.035.
- Genes that gained the annotation among the top-ranked genes — full model: 10 of the top 50
  (recall 0.078), 23 of the top 100 (0.178), 32 of the top 200
  (0.248); baseline model: 3, 9, 25
  (recall 0.023, 0.070, 0.194). Precision in the top 50:
  0.20 vs 0.06 (chance 0.035).
- Calibration: intercept -0.001 (full) and -0.001 (baseline); slope
  1.33 and 1.11; Brier score 0.0327 and 0.0335. The full model's
  slope above 1 reflects the strong shrinkage chosen by nested CV (median C = 0.0032); its predicted
  probabilities are too compressed, its ranking is unaffected. Decile tables: `gp_calibration_full.csv`,
  `gp_calibration_baseline.csv`.
- Stability over the 10 cross-validation repeats: per-repeat AUROC 0.750 ± 0.005
  (full) and 0.645 ± 0.007 (baseline), mean ± SD.

## Controls
### Leak audit (every feature must be knowable on 2022-02-14)
- **Publication counts.** PMID cut-off 35,158,250, calibrated with NCBI E-utilities: on the fine grid the
  first PMID entered after 2022-02-14 is 35,158,500; the coarse grid (79 dated
  PMIDs) is monotone in entry date; in the seeded random sample (385 dated PMIDs)
  0 PMIDs at or below the cut-off were entered after the baseline and
  1 above it was entered on the baseline day (a conservative error). The
  cut-off removes 15.9% of human gene2pubmed rows (2,821,969 of
  3,354,998 kept).
- **Mouse labels.** MGI rows with a PubMed ID: 209,378 of 219,588 are at
  or below the cut-off; rows without a PubMed ID cannot be dated and are never used. In the universe, mouse spine curvature
  is set for 85 genes with the cut-off and 89 without; any dated
  mouse phenotype for 2,713 and 2,800.
- **HPO profile.** All HPO features come from the v2022-02-14 file and the v2022-02-14 ontology; HP:0034392 ("Joint
  contracture") did not yet exist and is not used at baseline.
- **Time-invariant block** (CDS length, LOEUF, GTEx tau, fetal limb and Cao 2020 specificity): computed from post-2022
  resources and assumed stable gene properties (stated assumption, not testable here).
- **Kept out of the primary model:** the M1 diffusion scores (2021 lists, current network) and the 2021 list flags; both
  appear only as labelled secondary ablations (S3, S4).
- **Single-feature screen:** largest single-feature AUROC 0.733 (`hpo_sys_HP0033127` (Abnormality of the musculoskeletal system)),
  smallest 0.375; 0 features crossed the 0.90 / 0.10 review threshold for a possible leak
  (`gp_single_feature_auroc.csv`).
- **C3 leakage sensitivity** (current publication counts and all dated MGI rows in place of the time-restricted versions):
  ΔAUROC vs the time-safe full model +0.000 (95% CI -0.003 to +0.004; one-sided p = 0.4708). The time-restricted and current log publication
  counts correlate at r = 0.9973 in the universe, so these two leakage routes are small in
  this design.

### Pipeline control
- **C1 permutation null** (20 label permutations, full nested pipeline, one repeat of 5-fold CV): mean AUROC
  0.499 (SD 0.024, maximum 0.559); the pre-stated leakage alarm (mean > 0.55)
  did not fire.

## Secondary (pre-registered, descriptive, no multiplicity correction)
- **S1 AMC-list genes** without scoliosis at baseline: 181 genes, 17 events (threshold 10:
  assessable). AUROC full 0.577 vs baseline 0.435; ΔAUROC +0.142 (95% CI +0.043 to +0.250; one-sided p = 0.0040). Few events; wide
  interval. Within AMC genes the full model ranks only modestly (0.577); part of the difference comes from
  the baseline model ranking below chance there (0.435).
- **S2 block ablation** (B = publication count + depth; H = baseline HPO profile; M = mouse; T = time-invariant gene
  properties including fetal specificity):
  - full without H: -0.061 (95% CI -0.093 to -0.030; one-sided p = 0.9995)
  - full without M: -0.007 (95% CI -0.020 to +0.004; one-sided p = 0.8751)
  - full without T: +0.001 (95% CI -0.009 to +0.011; one-sided p = 0.4548)
  - baseline + H: +0.098 (95% CI +0.066 to +0.131; one-sided p = 0.0005)
  - baseline + M: +0.028 (95% CI -0.002 to +0.060; one-sided p = 0.0360)
  - baseline + T: +0.029 (95% CI -0.011 to +0.070; one-sided p = 0.0795)
- **S3 diffusion block** (M1 network diffusion scores; leakage-prone because they come from the 2021 gene lists and a
  current network): full + diffusion vs full -0.002 (95% CI -0.006 to +0.003; one-sided p = 0.7731).
- **S4 Latypova list flags** (in_A, in_S): full + flags vs full +0.001 (95% CI -0.002 to +0.005; one-sided p = 0.2124).
- Coefficients of the full model refitted on the whole 2022 universe (per SD of the feature; C = 0.0032): largest
  positive `hpo_sys_HP0033127` (Abnormality of the musculoskeletal system) +0.095, `hpo_skeletal` +0.087, `m_spine` +0.085, `hpo_joint_hypermobility` +0.083, `hpo_sys_HP0045027` (Abnormality of the thoracic cavity) +0.081, `hpo_vertebral` +0.079, `hpo_musculature` +0.073, `log_cds` +0.068; most negative `hpo_sys_HP0001871` (Abnormality of blood and blood-forming tissues) -0.067, `LOEUF` -0.059, `gtex_tau` -0.058, `hpo_sys_HP0001939` (Abnormality of metabolism/homeostasis) -0.055, `hpo_sys_HP0001608` (Abnormality of the voice) -0.047 (`gp_full_model_coefficients.csv`).

## Post hoc (exploratory; added after the primary result was seen)
- Gain mechanism: for 58 of the 129 genes that gained, a disease already linked to the gene at baseline
  was newly annotated with scoliosis (re-annotation); for 71 every scoliosis-annotated disease is a gene–disease
  link that did not exist at baseline (new link).
- With events restricted to each mechanism (all non-events kept): re-annotation — AUROC full
  0.796 vs baseline 0.690, ΔAUROC +0.105 (95% CI +0.060 to +0.154; one-sided p = 0.0005);
  new link — AUROC full 0.718 vs baseline 0.615, ΔAUROC
  +0.103 (95% CI +0.058 to +0.151; one-sided p = 0.0005).

## Forward predictions (for checking against future HPO releases)
`gp_forward_predictions_2026.csv` (generated 2026-11-30T05:10:17Z) ranks 4,047 protein-coding genes annotated in
v2026-09-01 without a retained scoliosis annotation (9 of them carry only
scoliosis rows that state absence, flagged), using the full model trained on 2022→2026 gains and applied to 2026 features.
3,502 of them were in the 2022 training universe and did not gain by 2026. Top ten:

| rank | symbol | HGNC | Entrez | score | main contributing features (coefficient × standardised value) |
|---|---|---|---|---|---|
| 1 | GLI3 | HGNC:4319 | 2737 | 0.467 | m_spine (+0.55), hpo_joint_hypermobility (+0.50), hpo_skeletal (+0.34) |
| 2 | VCP | HGNC:12666 | 7415 | 0.414 | m_spine (+0.55), hpo_vertebral (+0.40), hpo_musculature (+0.31) |
| 3 | COL11A1 | HGNC:2186 | 1301 | 0.391 | hpo_joint_hypermobility (+0.50), hpo_vertebral (+0.45), hpo_skeletal (+0.33) |
| 4 | SATB2 | HGNC:21637 | 23314 | 0.378 | hpo_joint_hypermobility (+0.80), hpo_vertebral (+0.26), hpo_skeletal (+0.24) |
| 5 | PLAA | HGNC:9043 | 9373 | 0.368 | hpo_joint_hypermobility (+0.80), m_spine (+0.55), hpo_sys_HP0033127 (+0.18) |
| 6 | MAN2B1 | HGNC:6826 | 4125 | 0.271 | hpo_joint_hypermobility (+0.50), hpo_vertebral (+0.45), hpo_skeletal (+0.25) |
| 7 | NOG | HGNC:7866 | 9241 | 0.263 | m_spine (+0.55), hpo_vertebral (+0.34), hpo_skeletal (+0.32) |
| 8 | IFT140 | HGNC:29077 | 9742 | 0.258 | hpo_joint_hypermobility (+0.80), hpo_skeletal (+0.30), hpo_sys_HP0033127 (+0.27) |
| 9 | BGN | HGNC:1044 | 633 | 0.252 | hpo_vertebral (+0.52), hpo_joint_hypermobility (+0.50), hpo_skeletal (+0.29) |
| 10 | ENPP1 | HGNC:3356 | 5167 | 0.250 | m_spine (+0.55), hpo_joint_hypermobility (+0.50), hpo_vertebral (+0.40) |

## Figure
`gp_fig_prediction.png` / `.pdf`. (a) ROC curves of the out-of-fold scores for the full time-safe model and the baseline
model (publication count + annotation depth), 3,677 genes, 129 gains. (b) Precision–recall curves; dotted line = chance
(0.035). (c) Number of gains captured among the top k ranked genes; dots at k = 50, 100, 200; dotted line =
random ranking. (d) ΔAUROC with 95% paired-bootstrap intervals (B = 2,000, genes resampled) for the primary
comparison (blue), the block ablations, the diffusion and list-flag additions, the leakage check and the AMC subgroup.

## Reading
Information available in February 2022 ranks the genes that gained a scoliosis annotation over the next four and a half
years clearly better than publication count and annotation depth alone. The gain comes almost entirely from the
baseline HPO phenotype profile: removing it costs most of the advantage, and adding it alone to the baseline recovers most
of it. Genes whose known diseases already carried musculoskeletal, skeletal, vertebral, joint-hypermobility or
musculature features were the ones that later gained scoliosis. Mouse spine-curvature and muscle labels add little on top,
and the time-invariant block (constraint, length, tissue and fetal limb specificity) adds nothing once the phenotype
profile is in the model. Neither the M1 diffusion scores nor the 2021 Latypova list flags improve the ranking. The
advantage is of the same size for re-annotation of known diseases and for new gene–disease links (post hoc). The
absolute performance is moderate: AUROC about 0.75, and one in five of the top 50 genes gained the annotation.
Two consequences for the project:
1. HPO scoliosis labels are incomplete in a predictable way. Missing labels concentrate in genes with a
   musculoskeletal phenotype profile, which matters for any analysis, such as M8-C1, that treats a missing HPO scoliosis
   annotation as a negative.
2. The forward list is a ranked set of candidates for future curation, not a claim that these genes cause scoliosis.

## Deviations
- No deviation from the pre-registered primary test, controls or secondary analyses.
- The v2022-02-14 release has no `hp.obo` asset; the ontology was taken from the same git tag of the official repository
  (stated in the pre-registration).
- The post hoc gain-mechanism analysis was added after the result and is labelled exploratory.
- The figure (`gp_fig_prediction.png/.pdf`) was drawn in the session from the saved result files; the standalone script
  reproduces every number but not the figure.

## Limits
- The outcome is a curation event, not biology: it reflects new publications, new disease–gene links and curator effort.
- Residual leakage: gene2pubmed links are restricted by PMID, not by the date the link was made; MGI rows are dated by
  their paper, and the 219,588-row dated subset excludes undated high-throughput rows;
  constraint, tissue and fetal specificity scores come from post-2022 resources and are assumed time-invariant.
- One time split (2022-02-14 → 2026-09-01). The bootstrap resamples genes and ignores variability from model training. The
  p-value sits at the bootstrap floor.
- The full model's probabilities are under-dispersed (calibration slope 1.33); use the ranks, not the
  probabilities.
- Forward scores assume that the 2022→2026 relationship carries over to 2026 features. Those features are richer: more
  annotations, and the new contracture root HP:0034392 is included in the 2026 contracture branch.
- The AMC subgroup (S1) has 17 events; its interval is wide.
- No contrast between intersection and AMC-only genes on any animal label was computed (rule R5).
- Research finding only; not validated for clinical use.
