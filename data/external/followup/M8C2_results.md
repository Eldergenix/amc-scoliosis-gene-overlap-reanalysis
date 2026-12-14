# M8-C2 — within-AMC confirmation of the M8 cell-type signal with a mouse label: results

Design: `M8C2_preregistration.md`, saved 2026-11-30T02:52:08Z before any mouse phenotype was joined to a human gene.
Code: `m8c2_analysis.py` (all values below come from a clean run of that script). Full table: `m8c2_results.csv`.

## Result: primary test supported at the pre-registered threshold, but marginal

Among 411 AMC genes with a one-to-one mouse orthologue and a characterised mouse mutant (66 with spine curvature
in the mouse), fetal muscle and tendon specificity predicts mouse spine curvature:
**OR 1.30 per SD (95% CI 0.97–1.75), one-sided p = 0.040** (two-sided p = 0.080).
The pre-registered criterion (one-sided p < 0.05) is met. The interval includes 1, the test had 80% power only for an
odds ratio of 1.45 or more, and several sensitivity analyses below fall on the other side of 0.05. This is weak
corroboration, not a confirmation. The effect is smaller than with the human labels (1.53 and 1.59 in M8-C1).

## Controls

| Analysis | Genes | Outcome = 1 | OR per SD (95% CI) | Two-sided p | One-sided p |
|---|---|---|---|---|---|
| Positive control: mouse skeletal muscle morphology, myocyte score | 411 | 76 | 1.83 (1.41–2.36) | 2.2e-06 | 1.1e-06 |
| Negative control: mouse hearing physiology | 411 | 37 | 0.87 (0.59–1.29) | 0.49 | 0.76 |
| Negative control: mouse eye morphology | 411 | 118 | 0.95 (0.73–1.23) | 0.69 | 0.65 |

## Pre-registered secondary analyses (uncorrected)

| Analysis | Genes | Curvature = 1 | OR per SD (95% CI) | Two-sided p | One-sided p |
|---|---|---|---|---|---|
| S1: myocyte entry alone | 411 | 66 | 1.20 (0.90–1.61) | 0.21 | 0.11 |
| S1: tenocyte/fibroblast entry alone | 411 | 66 | 1.19 (0.90–1.56) | 0.23 | 0.11 |
| S2: adjusted for any mouse muscle phenotype | 411 | 66 | 1.23 (0.91–1.67) | 0.18 | 0.091 |
| S3: lateral curvature only (scoliosis, kyphoscoliosis) | 411 | 17 | 1.28 (0.78–2.11) | 0.35 | 0.18 |
| S4: IMPC-only label (systematic screen) | 158 | 4 | not assessable | – | – |
| S5: any-orthologue mapping | 417 | 69 | 1.28 (0.96–1.70) | 0.091 | 0.045 |
| S7: disease genes outside both Latypova lists | 3,572 | 99 | 1.04 (0.84–1.30) | 0.71 | 0.36 |
| S8: without mouse-depth covariate | 411 | 66 | 1.20 (0.92–1.58) | 0.18 | 0.092 |

- S6, five-entry omnibus: chi-square 7.3, 5 df, p = 0.2 (not significant).
- Every within-AMC estimate points the same way (odds ratios 1.19 to 1.30), but only the primary and S5 are below 0.05
  one-sided.
- S4: only 4 of 158 AMC genes screened by X-ray in IMPC have a spine-curvature call, so the
  literature-independent version of the test could not be run.
- S7 agrees with M8-C1: outside the Latypova lists there is no association.

## Post hoc (defined after the primary result; exploratory; not the M17 contrast)

- **AMC genes and mouse spine curvature.** Among disease genes with a characterised mouse mutant, the orthologues of
  AMC genes show spine curvature far more often than those of other disease genes: 66 of 413 (16.0%)
  against 142 of 4223 (3.4%). Odds ratio for AMC membership 4.57 (95% CI 3.25–6.44, p = 3.8e-16)
  after adjustment for the four M0 covariates and mouse annotation depth (model on 4,582 of the 4,636 genes,
  those with complete covariates; 206 events); 5.52 unadjusted. The comparison group
  includes the Latypova scoliosis-only genes.
- **Same question in the systematic IMPC screen.** 4 of 159 AMC genes (2.5%) against 58 of 5213 other genes
  (1.1%); sample odds ratio 2.29, Fisher exact p = 0.11. Same direction, not significant, four events.
  The four genes are in `m8c2_impc_spine_amc_genes.csv`.

## Reading
1. The M8 association within the AMC genes is reproduced in direction by a label from another species, with a smaller
   effect and borderline significance. Combined with M8-C1, the supportable statement is: within the AMC gene set,
   muscle- and tendon-specific genes are somewhat more likely to be linked to spinal curvature, in human annotations and
   probably in mouse mutants. It is not a general principle (M8-C1, S7).
2. The stronger observation here is the post hoc one: the link between AMC genes and spinal curvature is itself
   conserved in mouse mutants (adjusted odds ratio 4.57). This supports the premise of the source paper with a
   non-human label, where M0 had shown the human overlap to be inflated by ascertainment. It needs a pre-registered
   test before it is claimed, and it is not free of bias (below).

## Deviations from the pre-registration
- For the two negative controls the depth covariate excludes the outcome's own branch, as specified for the positive
  control; the pre-registration did not state this for the negative controls.
- PH1 and PH2 were not pre-registered.
- Not computed, as pre-registered: intersection vs AMC-only genes on the mouse label (reserved for roadmap step M17).
  M17's designer should note that the overall count (66 of 411 AMC genes) is already known.

## Limits
- MGI annotations are curated from the literature. Mouse models are made preferentially for human disease genes and
  examined for the human phenotype, so both the primary result and PH1 can be inflated by study bias that the
  publication and depth covariates absorb only partly. The IMPC checks are unbiased but too small.
- Mouse curvature is mostly kyphosis, which often follows muscle weakness; with adjustment for a mouse muscle
  phenotype the primary estimate falls to 1.23 (S2).
- 26 AMC genes were not assessed (no one-to-one orthologue or no characterised mouse mutant).
- Counts at each filter: `m8c2_counts.json`.
