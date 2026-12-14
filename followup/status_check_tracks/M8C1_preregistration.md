# M8-C1 — wide-universe confirmation of the M8 cell-type signal: pre-registration

Written 2026-11-30T02:25:46Z, before any phenotype term of the outcome source was parsed and before any outcome was joined to a
predictor. Done before this point: genes_to_phenotype.txt downloaded and its gene count read (5,283 genes); the
predictor and covariate tables built and checked against M8 and M0 (below); limb cell-type names listed.

## 1. Question
M8 found that, among AMC genes, genes that also cause scoliosis are more specific to fetal skeletal myocytes and
tenocytes/fibroblasts (embryonic limb atlas) than AMC-only genes. If this reflects biology and not the way the two
Latypova lists were assembled, the same association should appear in Mendelian disease genes that are on neither list,
using a scoliosis label from a different source (HPO gene annotations).

## 2. Sources (sha256)
- Outcome: HPO release v2026-09-01, `genes_to_phenotype.txt` (507a17bff9c49e6329fbd88b1f91734fa7e9fdea5c06304044c0892eb6ab248c),
  ontology `hp.obo` data-version hp/releases/2026-09-01 (93dace952fcb3ec4728818857f6ba76bc2d5312f4d83266519b8694b8e798f22).
- Predictor: M8's cached limb-atlas table `m8_celltype_expression.parquet` (atlas `limb_cellxgene`, Zhang et al. 2024,
  CELLxGENE dataset e595c979-c2de-4dad-8c02-8334a8e56de6), 19,219 genes x 27 cell types. Cao 2020 for a
  secondary replication.
- Covariates: the M0 sources and functions (`amc_sc.covariates`): NCBI gene2pubmed (papers linked to > 100 genes
  excluded), gnomAD v2.1.1 CDS length and LOEUF, GTEx v8 tau. HGNC approved set from the M0 cache.
- Checks done: specificity recomputed genome-wide with M8's formula reproduces M8's stored scores for all 441 AMC genes
  (largest absolute difference 5.0e-10, CSV rounding); covariates reproduce M0's stored values for all 1,116
  harmonized genes.

## 3. Universe (primary)
HGNC approved protein-coding genes with at least one retained annotation in genes_to_phenotype; present in the limb
atlas table (undetected genes keep z = 0, as in M8); complete M0 covariates; **excluding all 1,116 harmonized Latypova
genes** (AMC or scoliosis list), so that no gene of M8 or of either list enters the primary test.
Retained annotation: rows whose frequency field does not state absence (a fraction with numerator 0, or
HP:0040285 "Excluded").

## 4. Variables
- Outcome y = 1 if any retained annotation of the gene is HP:0002650 (Scoliosis) or a descendant in hp.obo.
- Predictor K (primary) = mean of the limb-atlas specificity z-scores for `skeletal myocyte` and `tenocyte/fibroblast`
  (M8 panel map), then standardized within the analysed set. These are the two entries that carried the M8 signal;
  the direction tested is the direction M8 found.
- Covariates: the four M0 covariates (z_log_cds, z_log_pubmed, z_tau, z_loeuf) z-scored within the analysed set, plus
  annotation depth z_log_depth = z(log10(number of distinct retained terms under HP:0000118 Phenotypic abnormality,
  excluding the scoliosis branch)). Depth is added because the chance that any gene carries a scoliosis term rises
  with how richly its diseases are annotated.

## 5. PRIMARY TEST (one)
Firth-penalized logistic regression (`amc_sc.stats.firth_logistic`, penalized likelihood-ratio test with the full-design
penalty) of y on intercept + 5 covariates + K. **One-sided test of OR > 1, alpha 0.05** (p_one = p_two / 2 if the
coefficient is positive, else 1 - p_two / 2); the two-sided p is reported alongside. Effect: odds ratio per SD of K with
95% Wald interval. 'Supported' = p_one < 0.05. 'Not assessable' if fewer than 500 genes or fewer than 50 with y = 1.
This test is a confirmation of M8 and is reported on its own; it is not added to the M7–M13 correction family.

## 6. Controls (do not decide the result)
- Positive control: outcome Myopathy HP:0003198 (and descendants), predictor limb z_skeletal_myocyte alone, same
  covariates. Expected OR > 1. If it fails, the score is not behaving as a muscle score in this universe and the primary
  result is flagged as uninterpretable.
- Negative controls: outcomes Hearing impairment HP:0000365 and Intellectual disability HP:0001249 (and descendants),
  predictor K, same model. Expected: not OR > 1 (one-sided p >= 0.05). A positive negative control flags the primary as
  possibly driven by residual ascertainment.

## 7. Secondary analyses (uncorrected, labelled secondary)
- S1: each of the two entries alone (same model).
- S2: M8's omnibus with the 5 assessed limb entries (df = 5), same covariates.
- S3: Cao 2020 composite (Muscle-Skeletal muscle cells + Muscle-Stromal cells), same model.
- S4: universe including the Latypova genes, with indicators in_A and in_S added as covariates.
- S5: universe restricted to genes without any contracture annotation (descendants of HP:0034392, HP:0001371,
  HP:0002803, HP:0002804, HP:0002828, HP:0005684), to ask whether K predicts scoliosis apart from contractures.
- S6: without the depth covariate.
- S7: myocyte score with myoblasts pooled in (skeletal myocyte + skeletal muscle myoblast [CL:0000515] + myoblast
  [CL:0000056], cell-count-weighted mean, z recomputed over the reduced cell-type set); composite with
  tenocyte/fibroblast. An approximation of M8's alternative map (M8 found its result weakened under that pooling).

## 8. Interpretation limits fixed now
- HPO gene annotations are themselves curated from the literature; the publication and depth covariates absorb this
  only partly.
- The atlas is of the embryonic limb (post-conception weeks 5-9), not the spine or trunk.
- A supported result shows that the M8 association generalizes beyond the Latypova lists; it does not show causation.
