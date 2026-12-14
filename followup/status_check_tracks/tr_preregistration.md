# Track B — two-route model of scoliosis: pre-registration

**Written 2026-11-30T04:38:56Z (UTC)**, before any outcome (mouse, IMPC, HPO or GWAS) was joined to a predictor or to the AMC list
in this track. Saved as an artifact immediately after writing.

## 0. What had been looked at before this file was written (complete list)
1. Kit (`amc_sc_analysis_kit.tar.gz`): README_KIT.md, the amc_kit.py docstring and code, the interface of
   `stats.firth_logistic`. The kit self-test was run; it reproduces the M8-C1 and M8-C2 primary estimates (previously
   seen results: n 4,039 / 316 events / OR 0.937; n 411 / 66 events / OR 1.301).
2. Prior designs and results in kit/prior: M8C2_preregistration.md, M8C2_results.md, m8c2_results.csv,
   m8c2_analysis.py, M8C1_results.md, m8c1_results.csv. Results from them that bear on this design and are therefore
   ALREADY SEEN (they cannot serve as confirmation):
   - HPO scoliosis label, outside both lists (n 4,039, 316 events): K OR 0.94; five-score omnibus p = 0.0086 with
     coefficients per z myocyte -0.148, tenocyte +0.053, chondrocyte +0.182, osteoblast -0.031, Schwann +0.179.
   - HPO label, all genes: K x in_A interaction OR 1.48 (M8-C1 PH4).
   - Mouse spine curvature, within AMC genes (n 411, 66 events): K OR 1.30; five-score omnibus p = 0.20 with
     chondrocyte coefficient +0.278.
   - Mouse spine curvature, outside both lists (M8-C2 S7, n 3,572, 99 events): K OR 1.04. This is the same universe and
     outcome as the primary test below, with a different predictor. Its counts are therefore already known.
   - AMC membership and mouse spine curvature (M8-C2 PH1): adjusted OR 4.57. IMPC X-ray screen (M8-C2 PH2): 4 of 159
     AMC genes and 58 of 5,213 other protein-coding genes have a significant spine-curvature call.
3. M3 bundle (`m3_track_bundle.tar.gz`): CHANGELOG_m3.md sections 1.5, 4.5 and 4.6 (M3's gene-set results concern the
   Latypova lists and diffusion candidates, not cell-type specificity); src/amc_sc/gwas.py; the schema (columns, dtypes,
   17,360 rows) of data/processed/gwas_gene_level_<study>.parquet. No GWAS gene statistic was joined to any
   specificity score.
4. Predictor table: column names; summary statistics of the five limb scores over all genes (19,219 genes in the atlas);
   no outcome attached.
5. mp.obo: names and branch sizes of the MP terms named below; a name search for "cartilage morphology".
6. IMPC files: column headers only.
7. Approximate power (Hsieh formula) from the already-known marginal counts (section 5).

NOT looked at: any mouse, IMPC or HPO label in relation to the chondrocyte, Schwann or osteoblast score outside the
lists; the cartilage, hearing or eye label in the primary universe; any GWAS-specificity join.

## 1. Question
Two-route hypothesis: scoliosis arises (a) within contracture (AMC) genes through genes specific to fetal skeletal
muscle and tendon cells, and (b) among other disease genes through genes specific to cartilage cells (chondrocytes).
The muscle/tendon side has been examined (M8, M8-C1, M8-C2). The cartilage side rests only on an uncorrected
hypothesis-generating coefficient on the HPO label (M8-C1 S2). This track tests the cartilage side with a label from
another species that nobody has inspected for this predictor: mouse spine curvature among disease genes outside the
two Latypova lists.

## 2. Sources (sha256)
- Kit archive `amc_sc_analysis_kit.tar.gz` (artifact 0ace81e7): ccb529096fb85354956621fce03b91cb13496c86680ac5c77404e6b826b68d35
  - kit/amc_kit.py 09e363a620df83728fbaa6e5d1f8881dcddf7282cf8db4e978035b488252825d; kit/stats.py 2814961544f180acddf3564caaf96c65df8f68a3d694f8097bba04d247205a80
  - tables/genomewide_covariates.parquet 4256891164136fbe86017e2b8aebceafb18f4c9c3d988de216aace1e9c55cb4f
  - tables/genomewide_specificity.parquet 1f7ea2088d87d919c98543d7dead949ecad8a7d047ac946f80431708d0912fbc (limb atlas, Zhang et al. 2024, PCW 5-9)
  - tables/harmonized_gene_sets.parquet 259d8fbaa967934778fb5b5a377d06a2d36f5ac849b3d19c862f9a33c427735a
  - hgnc/hgnc_complete_set.txt 46b83736ec351f15e22331575dce2f08416c5233765b26a08c65e6b42e56b651
  - hpo/genes_to_phenotype.txt (v2026-09-01) 507a17bff9c49e6329fbd88b1f91734fa7e9fdea5c06304044c0892eb6ab248c; hpo/hp.obo 93dace952fcb3ec4728818857f6ba76bc2d5312f4d83266519b8694b8e798f22
  - mouse/MGI_GenePheno.rpt 4110aea768a59530fc37c7fc2175e7cfec59871f4d9c9ba294443f8db865c56d
  - mouse/HMD_HumanPhenotype.rpt d6841bfaba0c09340d6ed651c2f0ead136fb067eb5b42aff10ab8ef0840c1226
  - mouse/mp.obo (releases/2026-11-18) 0ddebb807d9a030de7dea8f366c977faf1e92148aae59f318b51262368e67740
  - mouse/impc_gp_ALL.csv.gz (IMPC 25.0) bcdcfe21f380dfa09a30b6b93c1b1d68a9ed1e8b4dd687d4bc7e991e507edce3
  - mouse/impc_procedureCompleteness.csv.gz f38d63c3fa631315ccb6d71a31ac1f9d46b7d41507af9ae6109b66d48c6dcb54
- M3 bundle `m3_track_bundle.tar.gz` (artifact 7b270a2c): 2b64a517805bacf6a9654ebf239cc51698f369de03a584e93e3a68014a6db449
  - gwas_gene_level_GCST008789.parquet (primary AIS GWAS, Japanese, 5,327 cases) a680f66e4dd6a599d69d95fa6a3c274397bac04af8c6ccad6fc24d6c392d8cb6
  - gwas_gene_level_GCST006902.parquet (multi-ancestry) 7d290772fab9a68c535397ea41fc49f8457ee734359c8eac87e8321c139406f9
  - gwas_gene_level_GCST90179478.parquet (European, 1,358 cases) d62c432f0d712097c1639a917214062f1f746b7f2667d9f1bcaad6ce09e14449
- No new download is planned. Joins use HGNC, Entrez, Ensembl and MGI IDs only, never symbols.

## 3. Universes
- **U1 (primary)**: HGNC-approved genes with locus_group "protein-coding gene"; Entrez ID present in HPO
  genes_to_phenotype.txt v2026-09-01 (at least one row; the M8-C2 S7 definition); in_A false and in_S false; in the limb
  atlas (limb_z_skeletal_myocyte not missing; the kit's rule); complete M0 covariates (cds_length, LOEUF, pubmed_count,
  gtex_tau); Entrez ID in a one-to-one human-mouse pair of the HMD report (each ID on exactly one pair); that MGI ID has
  at least one single-marker row in MGI_GenePheno (a characterised mutant). Expected about 3,572 genes and 99 events
  (known from M8-C2 S7); the counts are confirmed and reported at each filter.
- **UA**: as U1 but in_A true and no HPO requirement (the M8-C2 primary universe; 411 genes, 66 events known).
- **UP (pooled)**: UA together with U1. Scoliosis-only genes (in_S true, in_A false) are not in UP.
- **UI (IMPC)**: protein-coding, in the limb atlas, complete M0 covariates, in_A and in_S false, one-to-one orthologue
  whose MGI ID has "X-ray" among "Procedure Name: Successful" in at least one IMPC colony. No HPO requirement, because
  this label does not come from the literature. Sensitivity UI-b: additionally HPO-annotated as in U1.
- **UG (AIS GWAS)**: per study, genes of the M3 gene-level table with scored = True (at least 5 SNPs in gene +/- 10 kb;
  protein-coding, autosomal, extended MHC excluded), joined by hgnc_id to the kit gene table (Ensembl ID must agree),
  with limb scores present. Sensitivity UG-b: Latypova genes (in_A or in_S) removed.

## 4. Variables
- **y_spine**: 1 if any single-marker MGI_GenePheno annotation of the orthologue (alt IDs mapped to primary IDs) is
  MP:0004174 "abnormal spine curvature" or a descendant (6 terms: includes kyphosis, scoliosis, lordosis,
  kyphoscoliosis).
- **C**: limb_z_chondrocyte, z-scored within the analysed set. **K**: mean of limb_z_skeletal_myocyte and
  limb_z_tenocyte_fibroblast, z-scored within the analysed set (the M8 composite). Schwann: limb_z_Schwann_cell, z-scored.
- **Covariates**: z_log_cds, z_log_pubmed, z_tau, z_loeuf (kit `design()`, z-scored within the analysed set) and
  z_depth = z(log10(1 + number of distinct MP terms of the orthologue, excluding the outcome branch and MP:0002169 "no
  abnormal phenotype detected")).

## 5. PRIMARY TEST (exactly one)
Firth-penalized logistic regression (kit `firth_logistic`) of y_spine on intercept + 4 M0 covariates + z_depth + C in
U1. **One-sided test of OR > 1, alpha 0.05.** p_one = p_PLRT/2 if beta > 0, else 1 - p_PLRT/2 (p_PLRT = penalized
likelihood-ratio p, two-sided, also reported). Effect: odds ratio per SD of C with 95% Wald interval.
- 'supported' if p_one < 0.05; 'not supported' otherwise.
- 'not assessable' if U1 has fewer than 500 genes or fewer than 50 events.
- Approximate power (Hsieh formula, 3,572 genes, 2.8% events, one-sided alpha 0.05): 80% for OR >= 1.29 per SD
  (1.31 if the covariates explain 10% of the variance of C). Smaller true effects would likely be missed.
- Not added to any correction family.

## 6. Controls (do not decide the result; all in U1, predictor C, same covariates; depth excludes each outcome's own branch)
- Positive: mouse abnormal cartilage morphology, **MP:0000163** "abnormal cartilage morphology" (found by name in
  mp.obo; 95 terms in its branch) and descendants. Expected OR > 1 (one-sided p < 0.05).
- Negative: abnormal hearing physiology (MP:0001963 and descendants) and abnormal eye morphology (MP:0002092 and
  descendants). Expected: not OR > 1 at one-sided p < 0.05.
- If the positive control fails, a null primary result is read as uninformative about the hypothesis, not as evidence
  against it. If a negative control is positive, residual ascertainment is suspected and the primary is read with that
  caveat.

## 7. Pre-registered secondary analyses (uncorrected; Benjamini-Hochberg q over this family reported for information)
- **S1 Schwann**: primary model with the Schwann score in place of C (U1). One-sided OR > 1 (direction of the M8-C1 hint).
- **S2 five scores jointly** (U1): myocyte, tenocyte, chondrocyte, osteoblast, Schwann (each z-scored) in one model;
  5-df penalized LRT; coefficients reported.
- **S3 pooled two-route model** (UP; the formal two-route test): y_spine ~ intercept + 4 M0 covariates + z_depth + in_A
  + C + K + C x in_A + K x in_A, with C, K and covariates z-scored within UP and in_A a 0/1 indicator. The coefficient of
  C is the chondrocyte slope outside the lists; C + C x in_A is the slope within AMC genes (same for K). Predictions of
  the two-route model: C x in_A < 0 and K x in_A > 0. Tests: joint 2-df penalized LRT of both interaction terms
  (two-sided), and each term one-sided in its predicted direction. Within-stratum slopes are reported with Wald
  intervals. in_A pools intersection and AMC-only genes; no term distinguishes them.
- **S4 split outcome** (U1, and UA for completeness): y_spine_musc = curvature and any mouse muscle phenotype
  (MP:0000759 abnormal skeletal muscle morphology or MP:0002106 abnormal muscle physiology, and descendants);
  y_spine_nomusc = curvature without such a phenotype. Each is fitted against genes without curvature (genes in the
  other curvature class are left out). Depth excludes the spine branch, both muscle branches and MP:0002169. Predictors
  C and K, each in its own model. Prediction of the two-route model in U1: C > 0 for y_spine_nomusc (one-sided).
  Others two-sided. Not assessable if fewer than 20 events. Within-AMC mouse-label analyses were partly seen in M8-C2
  (K adjusted for muscle phenotype OR 1.23); UA rows are labelled accordingly.
- **S5 IMPC systematic screen** (UI): outcome = a significant IMPC call (any row of genotype-phenotype-assertions) in
  the MP:0004174 branch for the gene's MGI ID; predictor C; covariates the 4 M0 covariates (no depth covariate: the
  screen is systematic). One-sided OR > 1. Not assessable if fewer than 500 genes or fewer than 20 events; counts
  reported either way. Sensitivity UI-b (HPO-annotated only), same thresholds.
- **S6 AIS GWAS, NOT LD-aware** (UG, each study; GCST008789 leads, the other two are replication): OLS of the rank-based
  inverse-normal transform of mean_chi2 (recomputed within the analysed set) on intercept + z(C) + z(limb myocyte score)
  + log10(gene length) + log10(SNP count), HC3 standard errors. Chondrocyte one-sided (> 0); myocyte two-sided.
  Sensitivities: (a) cluster-robust standard errors with clusters = chromosome x 3-Mb block of gene start (neighbouring
  genes share SNPs and LD); (b) UG-b; (c) the M3 secondary statistic minp_adj (inverse-normal transformed).
  These gene statistics ignore LD and are not heritability enrichment.
- **S7 sensitivities of the primary** (U1): (a) without z_depth; (b) lateral curvature only (MP:0000161 scoliosis,
  MP:0000069 kyphoscoliosis and descendants; not assessable if fewer than 20 events).
- **S8 single-predictor estimates for the figure**: C and K each alone (same covariate scheme) in U1 and UA on y_spine,
  and on the HPO scoliosis label (HP:0002650 and descendants, retained annotations; M8-C1 universe outside the lists
  and the within-AMC HPO universe of M8-C1 PH2, HPO depth covariate as in M8-C1). Every HPO-label estimate and every
  within-AMC mouse estimate is PREVIOUSLY SEEN or partly seen (hypothesis-generating) and is marked so in the figure.

## 8. Deliberately not computed (R5)
No contrast between intersection genes and AMC-only genes (`partition`, or in_S within in_A) on any mouse, zebrafish or
IMPC label. in_S is used only to exclude genes from U1, UI and UG-b.

## 9. Interpretation limits fixed now
1. U1 is the universe of M8-C2 S7 and overlaps heavily with the M8-C1 universe whose HPO label generated the chondrocyte
   hint. A supported primary replicates the hint across species on largely the same genes, not on new genes.
2. Mouse spine curvature is mostly kyphosis and often follows muscle weakness; it is a proxy for, not the same trait
   as, human scoliosis (S4 and S7b address this partly).
3. MGI annotations are curated from the literature and mouse models are made preferentially for disease genes; the
   publication and depth covariates absorb this only partly. IMPC is unbiased but may be small.
4. The limb atlas measures embryonic limb chondrocytes (PCW 5-9), not vertebral or intervertebral-disc cartilage.
5. One primary test. Secondary results are uncorrected and hypothesis-generating; S3 is the formal two-route test but is
   secondary, and the interaction test has lower power than the primary.
6. The GWAS gene statistics are not LD-aware; gene windows overlap; with ~200-gene effects M3 showed SE ~0.07-0.10.
   A null result there is weak evidence. Common-variant AIS genetics may differ from Mendelian scoliosis.
7. These are research findings, not validated for clinical use; no clinical recommendation follows.

## 10. Reproducibility
Standalone script tr_analysis.py reads only the kit and the M3 gene-level tables; no random draws are planned; the seed
is fixed at 42 wherever randomness is used. Pytest file tr_test_invariants.py checks schemas, counts and reproducibility
without asserting any empirical outcome.
