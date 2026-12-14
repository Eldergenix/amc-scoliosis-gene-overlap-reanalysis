# Track D — pre-registration: time-split prediction of genes that gain an HPO scoliosis annotation

**Design saved (UTC): 2026-11-30T04:49:05Z**. Written before any outcome was joined to a predictor or to the AMC list.
This track executes roadmap step **M15** (positive-unlabelled scoliosis-annotation model with HPO time-split
validation) early, in a delegated session; the pipeline's later M15 should cite or supersede it, not duplicate it.

## 1. Question
Among protein-coding genes that had human phenotype annotations but no scoliosis annotation in the Human Phenotype
Ontology (HPO) release of 2022-02-14, can information available at that date rank the genes that gained a scoliosis
annotation by release 2026-09-01 better than a model that knows only how well studied each gene is?

## 2. Sources (sha256)
Baseline release: **HPO v2022-02-14**. The HPO GitHub release list (65 releases, queried through the GitHub API) shows
v2022-02-14 as the first release with a `genes_to_phenotype.txt` asset; all 29 earlier releases (v2017-03-09 to
v2021-10-10) have no assets. The repository tree at tag v2021-10-10 contains no genes_to_phenotype file, and no
separate `hpo-annotation-data` repository exists under obophenotype or monarch-initiative. The v2022-02-14 release has no
`hp.obo` asset, so the baseline ontology is `hp.obo` from the same git tag (`data-version: hp/releases/2022-02-14`).
Target release: **HPO v2026-09-01** (kit).

| source | sha256 |
|---|---|
| `kit tarball (artifact 0ace81e7)` | `ccb529096fb85354956621fce03b91cb13496c86680ac5c77404e6b826b68d35` |
| `pipeline raw cache tar (artifact 3a6983e0)` | `34ab3f746d1ca9884933b0551277deb8afe3c9b9f3c1374bc38744bbe4a21373` |
| `kit/hpo/genes_to_phenotype.txt` | `507a17bff9c49e6329fbd88b1f91734fa7e9fdea5c06304044c0892eb6ab248c` |
| `kit/hpo/hp.obo` | `93dace952fcb3ec4728818857f6ba76bc2d5312f4d83266519b8694b8e798f22` |
| `kit/hpo/phenotype.hpoa` | `e89aa39c8f97bf5a52c5d160f9250a603681d630ade8ec2679d84ac5aece1f72` |
| `kit/hpo/genes_to_disease.txt` | `7937a1b92779dc8614e39ace623b443c7c71dd15e4de11d5e52b14e331ab5978` |
| `kit/mouse/MGI_GenePheno.rpt` | `4110aea768a59530fc37c7fc2175e7cfec59871f4d9c9ba294443f8db865c56d` |
| `kit/mouse/HMD_HumanPhenotype.rpt` | `d6841bfaba0c09340d6ed651c2f0ead136fb067eb5b42aff10ab8ef0840c1226` |
| `kit/mouse/mp.obo` | `0ddebb807d9a030de7dea8f366c977faf1e92148aae59f318b51262368e67740` |
| `kit/tables/genomewide_covariates.parquet` | `4256891164136fbe86017e2b8aebceafb18f4c9c3d988de216aace1e9c55cb4f` |
| `kit/tables/genomewide_specificity.parquet` | `1f7ea2088d87d919c98543d7dead949ecad8a7d047ac946f80431708d0912fbc` |
| `kit/tables/harmonized_gene_sets.parquet` | `259d8fbaa967934778fb5b5a377d06a2d36f5ac849b3d19c862f9a33c427735a` |
| `kit/hgnc/hgnc_complete_set.txt` | `46b83736ec351f15e22331575dce2f08416c5233765b26a08c65e6b42e56b651` |
| `kit/amc_kit.py` | `09e363a620df83728fbaa6e5d1f8881dcddf7282cf8db4e978035b488252825d` |
| `data/raw/external/ncbi/gene2pubmed.gz` | `5adce9903b3940f4f49c111414cc2040ff3cf225099bb7c9a83801d17c0c27d8` |
| `inputs/genome_wide_amc_sc_diffusion_ranks.parquet` | `4f0b8b04728aa006bef9e5c11a6c88ea0950b07cb40fd0978b0b999cb0a2c6a5` |
| `raw/hpo_v2022-02-14/genes_to_phenotype.txt` | `3bbf42b5a39f44bfe47991b9cc783ed73e603ee6117770e98cfd7d337f56358c` |
| `raw/hpo_v2022-02-14/hp.obo` | `142a967826e4252b11524b5b4dccccba55ec31d3754cfd1a9298536e89111ed6` |
| `raw/hpo_v2022-02-14/phenotype.hpoa` | `ac2146fc00fe78c5a1645ac1de0b2b13c82d30c8c1b4f35cabe976f0816aae49` |
| `raw/hpo_v2022-02-14/phenotype_annotation.tab` | `fe7a63d651af888e9d39d3abfbfb751b2928049f41a84745bbee03cdb891b2fb` |
| `raw/hpo_v2022-02-14/phenotype_annotation_negated.tab` | `63e1ba10326826f3f8a33888efc08341d968b8b9626fa5a1bd207219a55a6d0b` |
| `raw/hpo_v2022-02-14/phenotype_to_genes.txt` | `5487dc832c01936be00196235540c76d0175718086406f06755c729eb29d6c8a` |
| `raw/eutils/esummary_coarse.json` | `e0f8a41fa00565a93b90db2fee9b5bd7d6de16c0a4f1c1129c8bae09e7bbb645` |
| `raw/eutils/esummary_fine.json` | `13a8a0ae9467b8ae5ddf14f5cf973397636cb149743a26b762a33f3d9c546ace` |
| `raw/eutils/esummary_random_0.json` | `5e9a3163a4f2b79e4c3824660ec5492ff7e6a51d286e93af0ff44b4cad68f44b` |
| `raw/eutils/esummary_random_1.json` | `bbc045d8cc67c5eb8def89f2ca34f4d30d8f3ff2f094946043a3a4e6f411f083` |

NCBI E-utilities `esummary` (PubMed) was queried for 81 + 41 + 400 PMIDs for the cut-off calibration (raw JSON cached
under `raw/eutils/`).

## 3. Universe and outcome
- **Gene identity.** All joins use NCBI Entrez Gene IDs mapped to current HGNC IDs through the kit's HGNC table
  (release last modified 2026-11-20); never symbols. Baseline Entrez IDs that do not map to a current HGNC entry
  (5: 3653, 10108, 105259599, 109580095, 111365204 — all non-coding loci or regulatory regions) are dropped.
- **Term identity.** Baseline terms are mapped through the baseline ontology's alt_ids, current terms through the
  current ontology's alt_ids. The scoliosis branch (HP:0002650 and descendants) has the same 11 terms in both
  ontologies; the union of both is used as a guard.
- **Format change.** Baseline columns: entrez-gene-id, symbol, HPO-Term-ID, name, Frequency-Raw, Frequency-HPO, info,
  G-D source, disease-ID. Current columns: ncbi_gene_id, gene_symbol, hpo_id, hpo_name, frequency, disease_id. Neither
  file is propagated to ancestor terms. The baseline has no absent-frequency rows (Frequency-Raw is always "-", no
  HP:0040285); the current file does, and the kit rule drops rows whose frequency states absence (0/n or HP:0040285).
- **Universe** = protein-coding genes (current HGNC locus group) with >= 1 row in baseline genes_to_phenotype and no
  scoliosis-branch row at baseline. Counts read before writing: 4,713 protein-coding annotated genes, 1,036 with a
  scoliosis-branch row, **universe 3,677**.
- **Outcome** y = 1 if the gene has a retained scoliosis-branch annotation in v2026-09-01 (kit rule), else 0. Genes
  absent from the 2026 file count as y = 0. Marginal count read before writing: **129 events (3.5%)**; 46 universe
  genes are absent from the 2026 file.

## 4. Variables (all knowable at 2022-02-14 unless stated time-invariant)
PMID cut-off: **35,158,250** = the largest PMID on a 250-step grid (35,150,000–35,160,000) whose PubMed entry
date (EDAT) is <= 2022-02-14. The coarse grid (34.8–35.6 M, step 10,000; 79 dated) is monotone in EDAT. In a seeded
random sample of 400 PMIDs in 35,105,000–35,205,000 (385 dated), 0 PMIDs <= cut-off have EDAT after the baseline and 1
PMID > cut-off has EDAT on the baseline day.

- **Block B, bias (2; the baseline model):** `log_pub` = log10(1 + human gene2pubmed papers with PMID <= cut-off,
  excluding papers linked to > 100 human genes within that set); `log_depth` = log10(1 + distinct baseline
  phenotypic-abnormality terms, HP:0000118 descendants, direct annotations).
- **Block H, baseline HPO profile (36; baseline release and baseline ontology only):** `log_ndis` (distinct
  diseases); log10(1 + terms) in each of the 23 top-level organ-system branches of the baseline ontology
  (HP:0000119 (Abnormality of the genitourinary system), HP:0000152 (Abnormality of head or neck), HP:0000478 (Abnormality of the eye), HP:0000598 (Abnormality of the ear), HP:0000707 (Abnormality of the nervous system), HP:0000769 (Abnormality of the breast), HP:0000818 (Abnormality of the endocrine system), HP:0001197 (Abnormality of prenatal development or birth), HP:0001507 (Growth abnormality), HP:0001574 (Abnormality of the integument), HP:0001608 (Abnormality of the voice), HP:0001626 (Abnormality of the cardiovascular system), HP:0001871 (Abnormality of blood and blood-forming tissues), HP:0001939 (Abnormality of metabolism/homeostasis), HP:0002086 (Abnormality of the respiratory system), HP:0002664 (Neoplasm), HP:0002715 (Abnormality of the immune system), HP:0025031 (Abnormality of the digestive system), HP:0025142 (Constitutional symptom), HP:0025354 (Abnormal cellular phenotype), HP:0033127 (Abnormality of the musculoskeletal system), HP:0040064 (Abnormality of limbs), HP:0045027 (Abnormality of the thoracic cavity)); log10(1 + terms) in targeted branches: contracture (kit roots that exist at baseline:
  HP:0001371, HP:0002803, HP:0002804, HP:0002828, HP:0005684; HP:0034392 did not exist in 2022), myopathy HP:0003198, musculature
  HP:0003011, skeletal HP:0000924, vertebral column HP:0000925, joint hypermobility HP:0001382, hypotonia HP:0001252,
  connective tissue HP:0003549, and abnormal vertebral curvature excluding the scoliosis branch (HP:0010674 minus
  HP:0002650 branch); inheritance flags AD/AR/XL (HP:0000006/HP:0000007/HP:0001417 and descendants) from aspect-I,
  non-NOT rows of the baseline phenotype.hpoa for the gene's baseline diseases (OMIM only in practice).
- **Block M, mouse (6):** one-to-one human–mouse orthologue (current HMD report; orthology treated as
  time-invariant) `m_one2one`; from MGI_GenePheno single-marker genotype rows **with a PubMed ID whose smallest PMID is
  <= cut-off**: `m_any` (any phenotype row), `m_spine` (MP:0004174 branch), `m_muscle` (MP:0005369 branch),
  `m_skeleton` (MP:0005390 branch), `m_log_depth` = log10(1 + distinct MP terms except MP:0002169). Rows without a
  PubMed ID (64,233 in the file, mostly high-throughput) cannot be dated and are not used. Genes without a one-to-one
  orthologue get 0 for all mouse features.
- **Block T, time-invariant gene properties (12):** log10 CDS length, LOEUF (gnomAD v2.1.1), GTEx tau, the five
  embryonic-limb specificity z-scores, `limb_undetected`, the three Cao 2020 fetal z-scores. **Assumption:** these are
  properties of the gene that did not change materially between 2022 and 2026; the versions used were released or
  computed after 2022, which is a stated residual leak risk (see section 8).
- **Excluded from the primary model:** M1 diffusion scores (block D: rwr_z, heat_z, contrast_z, is_seed, log10(1 + degree),
  log10(1 + seed neighbours); they derive from the 2021 Latypova lists and a current network) and the Latypova list
  flags in_A/in_S (block L). Both are secondary, labelled ablations only.

Missing values: median imputation with missing-indicator columns, fitted inside each training fold; then
standardisation fitted inside each training fold.

## 5. Primary test (exactly one)
- **Full model:** L2-regularised logistic regression (scikit-learn, lbfgs, no class weights) on blocks B + H + M + T
  (56 features plus missing indicators). **Baseline model:** the same pipeline on block B only
  (log publication count + baseline annotation depth).
- **Hyperparameter:** C chosen from 13 values, logspace(-4, 2), by inner stratified 5-fold CV (shuffle, seed 42) maximising
  AUROC, inside each outer training fold (nested CV), separately for each model.
- **Out-of-fold predictions:** outer repeated stratified 5-fold CV, 10 repeats, `RepeatedStratifiedKFold(random_state=42)`;
  each gene's score = mean of its 10 out-of-fold predicted probabilities. Both models use identical splits.
- **Statistic:** ΔAUROC = AUROC(full) − AUROC(baseline) on the mean out-of-fold scores. AUROC = probability that a gene
  that gained the annotation is ranked above one that did not.
- **Inference:** paired bootstrap over genes, B = 2,000, `numpy.random.default_rng(42)`; one-sided p =
  (1 + #{Δ* <= 0}) / (B + 1); two-sided 95% percentile interval reported.
- **Sidedness and alpha:** one-sided (full > baseline), α = 0.05.
- **Verdict:** *supported* if p < 0.05; *not supported* otherwise; **not assessable** if the universe has < 20 events or
  < 20 non-events, or the pipeline cannot produce an out-of-fold prediction for every gene.
- **Also reported (not tested):** AUROC of each model; AUPRC with its chance level (= prevalence); recall and precision in
  the top 50, 100 and 200 genes; calibration intercept and slope (logistic recalibration on logit p), Brier score and a
  decile table of predicted vs observed rates; per-repeat AUROC mean and SD.

## 6. Controls
- **C1 permutation null:** 20 permutations of y (rng seed 42), full-model nested pipeline, one repeat of outer 5-fold.
  Expected AUROC near 0.5; a mean above 0.55 would indicate pipeline leakage and would be reported as such.
- **C2 leak audit:** PMID cut-off calibration (above); share of gene2pubmed rows and MGI rows removed by the cut-off;
  confirmation that every feature comes from the baseline release or the time-invariant block; single-feature AUROC
  screen over all features — any single feature with AUROC > 0.90 is flagged for review as a potential leak.
- **C3 leakage sensitivity:** the full model refitted with the *current* publication count (all PMIDs) and *all* MGI rows
  with a PubMed ID (no cut-off) in place of the time-restricted versions; ΔAUROC vs the time-safe full model reported to
  show how much a naive design would change the estimate.

## 7. Secondary analyses (descriptive; no multiplicity correction; same outer splits; paired bootstrap B = 2,000, seed 42)
- **S1 AMC genes:** universe genes on the Latypova AMC list (in_A): AUROC of full and baseline out-of-fold scores
  restricted to them, ΔAUROC with 95% CI and one-sided p. **Not assessable below 10 events.** No contrast of
  intersection vs AMC-only genes on any animal label is computed anywhere in this track.
- **S2 block ablation:** full minus H, full minus M, full minus T (Δ vs full); baseline + H, baseline + M, baseline + T
  (Δ vs baseline).
- **S3 diffusion block (leakage-prone, labelled):** full + D vs full.
- **S4 Latypova list block (labelled):** full + L (in_A, in_S; 2021 lists, harmonised with a current HGNC table) vs full.

## 8. Forward predictions
The full model's pipeline is refitted on the whole 2022 universe (C chosen by stratified 5-fold CV, seed 42) and applied
to features recomputed at v2026-09-01 (current HPO profile with the baseline list of organ systems and the kit's six
contracture roots, all PMIDs, all dated MGI rows). Scored set: protein-coding genes annotated in v2026-09-01 with no
retained scoliosis-branch annotation; genes whose only scoliosis rows state absence are kept and flagged. Saved as
`gp_forward_predictions_2026.csv` with hgnc_id, entrez_id, ensembl_gene_id, score, rank and the three largest positive
feature contributions (coefficient × standardised value), with the UTC time. This assumes the 2022→2026 relationship
transports to 2026→future.

## 9. Interpretation limits
- HPO annotation is a curation outcome, not biology: a gain reflects new publications, new disease–gene links and curation
  effort, so a positive result means the features anticipate curation, not that the genes cause scoliosis.
- gene2pubmed links are restricted by PMID, but an old paper can be linked to a gene after 2022 (e.g. a later GeneRIF);
  MGI rows are dated by their paper, not by their entry date; both leave residual leakage.
- Time-invariant features were computed from post-2022 resources (gnomAD v2.1.1 is 2020; GTEx v8 2019; limb atlas 2024;
  Cao 2020); their gene rankings are assumed stable.
- One time split only; results may not transport to other intervals. Bootstrap over genes ignores training variability.
- Research finding only; not validated for clinical use; no clinical recommendation is made.

## 10. What I had looked at before writing this
1. Kit README, amc_kit.py docstring and its self-test output (M8-C1 and M8-C2 estimates reproduced).
2. The lead's summary of earlier results in the task text (M0, M8, M8-C1, M8-C2, literature check), and project memory
   notes surfaced by the platform (e.g. the count of genes with scoliosis frequencies in v2026-09-01, mouse label counts
   within AMC genes). I did not open the kit `prior/` files.
3. HPO GitHub release list and asset names; the v2021-10-10 and v2022-02-14 git trees.
4. Format of both genes_to_phenotype files: row and gene counts, sources, frequency fields, propagation check, disease
   prefixes; the baseline phenotype.hpoa header and aspect-I counts.
5. Entrez→HGNC mapping counts (4,764 of 4,769 baseline, 5,276 of 5,283 current) and the 5 unmapped baseline IDs.
6. PubMed entry dates for the calibration PMIDs; gene2pubmed totals (3,354,998 human rows; 2,821,969 <= cut-off) and
   exact reproduction of the kit's pubmed_count.
7. MGI_GenePheno PubMed field format; term names of all branch roots in both ontologies; the 23 top-level systems.
8. Column names of the M1 diffusion file and its first three rows (three background genes).
9. Universe size and feature missingness counts; the marginal outcome count (129 of 3,677; 46 absent from the 2026 file).
Not looked at: any association between the outcome and any feature, the AMC-list membership of events, or the outcome
among AMC genes.
