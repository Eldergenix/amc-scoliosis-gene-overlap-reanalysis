# M8-C1 — wide-universe confirmation of the M8 cell-type signal: results

Design: `M8C1_preregistration.md`, saved 2026-11-30T02:25:46Z before any outcome was computed. Code:
`m8c1_analysis.py` (re-run from scratch; all values below reproduced). Full table: `m8c1_results.csv`.

## Result: primary test NOT supported

Among 4,039 Mendelian disease genes outside both Latypova lists (316 with an HPO scoliosis annotation),
specificity for fetal skeletal myocytes and tenocytes/fibroblasts does not predict scoliosis:
**OR 0.94 per SD (95% CI 0.81–1.09), one-sided p = 0.81** (two-sided p = 0.39).
The test had 80% power (one-sided alpha 0.05) for an odds ratio of 1.21 per SD; the interval excludes odds ratios
above 1.09. On the same scale, M8's own genes give 1.53.

## Controls

| Analysis | Genes | Outcome = 1 | OR per SD (95% CI) | Two-sided p |
|---|---|---|---|---|
| Positive control: myopathy, myocyte score | 4,039 | 186 | 1.59 (1.44–1.76) | 8.1e-16 |
| Negative control: hearing impairment | 4,039 | 1,107 | 1.02 (0.95–1.10) | 0.52 |
| Negative control: intellectual disability | 4,039 | 1,283 | 0.97 (0.89–1.05) | 0.39 |

The myocyte score behaves as a muscle score in this universe, and neither negative control is positive, so the null
primary result is not explained by a broken predictor or by obvious residual ascertainment.

## Pre-registered secondary analyses (uncorrected)

| Analysis | Genes | Scoliosis = 1 | OR per SD (95% CI) | Two-sided p |
|---|---|---|---|---|
| S1: myocyte entry alone | 4,039 | 316 | 0.85 (0.72–1.01) | 0.048 |
| S1: tenocyte/fibroblast entry alone | 4,039 | 316 | 1.08 (0.95–1.22) | 0.26 |
| S3: Cao 2020 atlas composite | 4,039 | 316 | 1.09 (0.95–1.24) | 0.25 |
| S4: Latypova genes included, list indicators as covariates | 5,103 | 1,145 | 0.98 (0.87–1.11) | 0.75 |
| S5: genes without any contracture annotation | 3,647 | 214 | 0.92 (0.77–1.11) | 0.38 |
| S6: without annotation-depth covariate | 4,039 | 316 | 0.95 (0.83–1.08) | 0.43 |
| S7: myocytes pooled with myoblasts | 4,039 | 316 | 0.95 (0.81–1.11) | 0.54 |

- S2, M8's five-entry omnibus: chi-square 15.5, 5 df, p = 0.0086. The pattern differs from M8: myocyte
  specificity points the other way (coefficient -0.148 per z), and the positive coefficients are chondrocyte (+0.182) and
  Schwann cell (+0.179). Uncorrected; a hypothesis for a separate test, not a finding.

## Post hoc checks (defined after the primary result; exploratory)

| Analysis | Genes | Scoliosis = 1 | OR (95% CI) | Two-sided p |
|---|---|---|---|---|
| PH1: M8 genes, Latypova label (M8 design, same score) | 437 | 228 | 1.53 (1.22–1.91) | 1.0e-04 |
| PH2: M8 genes, HPO scoliosis label instead | 414 | 239 | 1.59 (1.23–2.04) | 1.8e-04 |
| PH5: non-Latypova genes with an HPO contracture annotation | 392 | 102 | 1.04 (0.80–1.35) | 0.79 |
| PH6: M8 genes, adjusted for a myopathy annotation | 414 | 239 | 1.45 (1.12–1.89) | 0.0039 |
| PH6b: M8 genes without a myopathy annotation | 338 | 178 | 1.28 (1.00–1.64) | 0.046 |

- PH4 (all genes, HPO label): the score's association differs between AMC genes and other genes (interaction OR
  1.48, p = 0.013). This restates PH2 against the primary; it uses the M8 genes.
- Label agreement within the M8 genes: the Latypova scoliosis list and the HPO scoliosis annotation agree for 381 of
  414 genes (`m8c1_label_agreement.csv`).
- Myopathic AMC genes carry a scoliosis annotation more often (61 of 76, 80%) than other AMC genes (178 of 338, 53%).

## Reading
1. The M8 association does **not generalize** to Mendelian disease genes as a class, nor to other genes that HPO
   annotates with contractures (PH5: the interval excludes an effect the size of M8's).
2. Within the AMC genes it is **not an artefact of how the Latypova scoliosis list was built**: an independent label (HPO)
   gives the same estimate (PH2).
3. It is **partly but not wholly** explained by myopathic AMC genes carrying scoliosis more often (PH6, PH6b).
4. The claim that survives is therefore narrow: within the curated AMC gene set, genes specific to fetal muscle and
   tendon cells more often also cause scoliosis. It rests on one set of about 440 genes and has not replicated in any
   independent gene set. It should not be presented as a general cell-type principle.

## Deviations from the pre-registration
- 8 genes with no retained phenotype term under HP:0000118 were dropped: the pre-registered log of annotation depth is
  undefined at 0. Universe counts: {"genes in genes_to_phenotype": 5283, "protein-coding HGNC match": 5210, "in limb atlas": 5206, "complete covariates": 5111, "depth > 0 (deviation: log of depth undefined at 0)": 5103, "primary universe (Latypova excluded)": 4039, "primary y=1": 316}.
- The post hoc analyses PH1–PH6 were not pre-registered and decide nothing.

## Limits
- HPO gene annotations are curated from the literature; publication count and annotation depth absorb this only partly.
- The atlas is of the embryonic limb (post-conception weeks 5–9), not the spine or trunk; spine-relevant cell types
  were not assessable (see M8).
- PH5 is partly constrained by results already seen (the primary and S5 together cover the same genes), so it is not a
  clean confirmation either way.
