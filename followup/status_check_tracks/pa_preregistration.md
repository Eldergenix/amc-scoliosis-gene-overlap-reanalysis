# Track A — scoliosis penetrance atlas: pre-registration

Written 2026-11-30T04:39:58Z (UTC), before any scoliosis outcome was joined to a predictor (GO categories, limb
specificity, covariates, publication counts) or to the AMC list. File prefix `pa_`.

## 0. What had been looked at before this file was written
- Kit README and `amc_kit.py`; kit self-test output (M8-C1 n = 4,039, OR 0.937; M8-C2 n = 411, OR 1.301).
- Prior results summarised in the task (M0, M8, M8-C1, M8-C2), including the hypothesis-generating M8-C1 hint that
  chondrocyte specificity has a positive coefficient for HPO scoliosis outside both lists.
- Project memory notes: Phenopacket scoliosis fractions for 13 AMC genes (e.g. NF1 0.16 of 354, FBN1 0.29 of 93,
  TGFB3 0.22, LMNA 0.15, TGFBR2 0.61, ROR2 0.71, TGFBR1 0.86, FBN2 0.71, PIEZO2 0.91); the lead's outcome-only counts
  (2,041 scoliosis-branch rows over 1,190 genes; 730 k/n rows over 612 genes; 364 genes with n >= 5; 16 rows with
  k = 0; 125 AMC-list genes with a k/n row).
- Outcome-only marginals computed in this session (no predictor, no gene list): scoliosis branch = HP:0002650 and 10
  descendants; branch rows by frequency form: HPO frequency class 1,054 (Occasional 629, Frequent 331, Very frequent
  75, Very rare 19; no Obligate, no Excluded), k/n 730, none 256, percentage 1. All 730 k/n rows are OMIM diseases;
  677 gene-disease pairs; 48 pairs carry more than one k/n row (different branch terms, 45 of them including the root
  term); 9 k/n diseases are attached to more than one gene; n ranges 1-467, median 5; 406 rows with n >= 5.
  Ten such pairs were printed with gene IDs and counts (including Entrez 2200, FBN1: 16/53 scoliosis, 37/146
  kyphoscoliosis; Entrez 2201, FBN2: 11/15 and 48/105).
- phenotype.hpoa column layout; scoliosis-branch hpoa rows (1,810) have references PMID 777, ORPHA 726, OMIM 302.
- Phenopacket Store structure: 10,377 JSON files, 10,308 with exactly one HGNC-coded gene (699 genes), 69 with none,
  one PMID per phenopacket. No per-gene scoliosis counts from phenopackets were computed in this session.
- GO M0 rule read from the pipeline source (`annotations.py`): is_a + part_of propagation, NOT rows dropped, all
  evidence codes, UniProt accession then symbol fallback.

## 1. Question
Scoliosis is recorded as present/absent per gene in earlier steps. Here it is measured as a fraction: among reported
patients with a given gene-disease, what fraction has scoliosis (as curated in HPO k/n frequency annotations)?
Primary question: **does scoliosis penetrance differ across the 11 molecular-mechanism categories fixed in M0?**
"Penetrance" here always means the curated fraction k/n of reported patients, conditional on scoliosis having been
recorded for that disease, in selectively reported cohorts; it is not population penetrance.

## 2. Sources (sha256)
- Analysis kit tar.gz (artifact 0ace81e7): ccb529096fb85354956621fce03b91cb13496c86680ac5c77404e6b826b68d35
- HPO v2026-09-01 `genes_to_phenotype.txt`: 507a17bff9c49e6329fbd88b1f91734fa7e9fdea5c06304044c0892eb6ab248c
- HPO `genes_to_disease.txt`: 7937a1b92779dc8614e39ace623b443c7c71dd15e4de11d5e52b14e331ab5978
- HPO `hp.obo` (hp/releases/2026-09-01): 93dace952fcb3ec4728818857f6ba76bc2d5312f4d83266519b8694b8e798f22
- HPO `phenotype.hpoa` (version 2026-09-02): e89aa39c8f97bf5a52c5d160f9250a603681d630ade8ec2679d84ac5aece1f72
- Phenopacket Store 0.1.27 `all_phenopackets.zip`: d0c70005bb09b87035087516252b6b539fbc0415be7c664b73c9cde7eedf205a
- HGNC complete set (kit): 46b83736ec351f15e22331575dce2f08416c5233765b26a08c65e6b42e56b651
- Kit tables: genomewide_covariates.parquet 4256891164136fbe86017e2b8aebceafb18f4c9c3d988de216aace1e9c55cb4f;
  genomewide_specificity.parquet 1f7ea2088d87d919c98543d7dead949ecad8a7d047ac946f80431708d0912fbc;
  harmonized_gene_sets.parquet 259d8fbaa967934778fb5b5a377d06a2d36f5ac849b3d19c862f9a33c427735a
- `prior/m0_reference_TABLE1_TO_GO.py` (TABLE1_TO_GO): 524337fdf71442df916f05fccb2dd5823647a3528d31e7a0cc73917098c20de8
- GO `go-basic.obo` (current.geneontology.org, data-version releases/2026-07-26):
  b08d45b268b8c24ccb2513dbbbc7d4df9f6521c099b413f79eb31e06e0fa3bcc
- GO `goa_human.gaf.gz` (current.geneontology.org, date-generated 2026-05-21T08:10):
  db472faff1785878521693af62646546cea6af4a386609dd01c72c0554a46a30

## 3. Outcome construction (fixed)
- Scoliosis branch: HP:0002650 and all is_a descendants in hp.obo; alt IDs mapped to primary IDs.
- Frequency forms are kept apart: `k/n` (counts), HPO frequency class (HP:0040280 Obligate ... HP:0040285 Excluded;
  ordinal column), percentage (separate column), none (presence without frequency).
- One k/n value per gene-disease (Entrez gene x disease ID): the HP:0002650 row if it has k/n; otherwise the
  descendant k/n row with the largest n (ties: larger k, then lowest HPO ID). Descendant terms are subtypes of
  scoliosis, so a descendant row is a lower bound for "any scoliosis" in that cohort.
- Gene level: k_g = sum of k, n_g = sum of n over the gene's included gene-disease rows.
- Genes and diseases with no scoliosis-branch row are "not recorded", never "zero". Only explicit 0/n rows (and the
  Excluded class, of which there are none) are zeros.
- Phenopacket columns (all genes): per gene (HGNC ID) and per gene-disease (HGNC ID x OMIM ID from the diagnosis),
  number of individuals with scoliosis observed (any branch term present, not excluded), explicitly excluded (a branch
  term marked excluded and none present), not recorded; distinct PMIDs. Individuals with no gene are dropped.
- Same-publication flag per gene-disease: `pmid_shared` if any PMID in the phenotype.hpoa reference field of that
  disease's scoliosis-branch rows is the PMID of a phenopacket for that gene; else `probable_same_curation` if the
  hpoa scoliosis row's biocuration ORCID equals the creator ORCID of a phenopacket for the same gene-disease; else
  `disease_in_both` if the disease occurs in both sources; else `hpo_only` / `phenopacket_only`. Not used in any test.
- Empirical-Bayes atlas estimate: a beta prior Beta(a, b) fitted by maximum likelihood (beta-binomial marginal) to
  all gene-level pooled counts (n >= 1); separately, a prior fitted to all gene-disease rows for the gene-disease
  table. Posterior Beta(a + k, b + n - k): posterior mean and 2.5/97.5% quantiles.

## 4. Universe (primary)
Protein-coding HGNC genes (kit covariates, joined via Entrez ID, R6) with at least one included gene-disease k/n row
where (i) row n >= 5 and (ii) the disease is attached to exactly one gene in genes_to_phenotype; and with at least
one propagated GO annotation. Genes without GO annotation are excluded and counted.

## 5. Predictors (primary)
11 binary indicators, one per TABLE1_TO_GO category (gene annotated to any of the category's GO terms or their
descendants). GO rule: is_a and part_of edges of go-basic.obo; obsolete terms dropped; GAF rows with a NOT
qualifier dropped; all evidence codes; GAF gene products mapped to HGNC IDs by UniProtKB accession through the HGNC
`uniprot_ids` column only (the M0 symbol fallback is not used, R6; declared deviation from M0).
Categories with fewer than 5 member genes or fewer than 5 non-member genes in the universe are dropped; categories
with identical indicator vectors are merged. df = number of retained indicators.

## 6. PRIMARY TEST (exactly one)
Beta-binomial regression at gene level: k_g ~ BetaBinomial(n_g, mu_g, rho), logit(mu_g) = b0 + sum_c b_c x_gc,
one common overdispersion (intra-class correlation rho, fitted on the logit scale). The beta-distributed gene-level
mean is the gene-level random effect. Maximum likelihood (scipy L-BFGS-B, several deterministic starts, best kept).
**Omnibus likelihood-ratio test of all b_c = 0 against the intercept-only beta-binomial; chi-square with df as
above; two-sided (non-directional) by construction; alpha 0.05.**
- 'supported' = p < 0.05 (penetrance differs across categories); 'not supported' = p >= 0.05.
- 'not assessable' if the universe has fewer than 100 genes, fewer than 6 categories are retained, or either model
  fails to converge (optimizer failure or full log-likelihood below null log-likelihood).
- Reported per category: (a) odds ratio exp(b_c) with 95% Wald interval from the observed information (conditional on
  the other categories); (b) marginal mean penetrance of member genes from an intercept-only beta-binomial fitted to
  them, with 95% Wald interval on the logit scale, plus pooled k/n and gene count.
Not part of any correction family; reported on its own.

## 7. Controls (do not decide the result)
- Calibration (negative) control: the omnibus LRT repeated 1,000 times with the category-indicator matrix rows
  permuted across genes (rows kept intact, seed 42). Expected: about 5% of permuted p < 0.05.
- Positive control: penetrance of muscle weakness (HP:0001324 and descendants; same outcome rules, n >= 5,
  single-gene diseases) regressed on the "Structural" indicator (GO:0043292 contractile muscle fiber). Expected OR > 1;
  one-sided p reported. Also the same 11-category omnibus for muscle weakness (expected heterogeneity).

## 8. Bias diagnostics (A2; descriptive)
- D1 small-study effect: Spearman correlation of n with k/n (gene-disease, n >= 1); frequency by n stratum
  (1, 2-4, 5-9, 10-19, >= 20); beta-binomial regression of gene-disease frequency on z(log10 n).
- D2 zeros: observed number of 0/n rows vs the number expected under the fitted gene-disease beta prior given each
  row's n; count of Excluded-class rows.
- D3 not recorded: HPO disease genes (genes_to_disease, protein-coding) with no scoliosis-branch row; with branch rows
  but no k/n; diseases with any k/n row for any term but no scoliosis row.
- D4 publication count: logistic regression of "any scoliosis-branch row" on z(log10(1 + pubmed)) and z(log10 number
  of HPO phenotype terms) among HPO-annotated protein-coding genes; beta-binomial regression of gene-level penetrance
  (primary universe without the GO requirement) on z(log10(1 + pubmed)); Spearman correlations.

## 9. Secondary analyses (pre-registered, uncorrected, labelled secondary)
- S1 AMC-list genes (in_A) vs other genes: beta-binomial, indicator in_A, primary outcome rules without the GO
  requirement; two-sided LRT (df 1); unadjusted and adjusted for z(log10(1 + pubmed)).
- S2 composite K (mean of limb skeletal-myocyte and tenocyte/fibroblast z, z-scored within the analysed set) as
  predictor of penetrance, genes in the limb atlas; unadjusted and adjusted for the four M0 covariates (kit
  `design`). Two-sided LRT. Labelled "feeds the two-route model; secondary".
- S3 limb chondrocyte z (z-scored within set), same models. Same label.
- S4 n-threshold sensitivity of the primary omnibus: row n >= 1, >= 10, >= 20.
- S5 ordinal classes included: every gene-disease scoliosis value placed on the HPO class scale (k/n and percentage
  converted with the HPO boundaries 0% Excluded, 1-4% Very rare, 5-29% Occasional, 30-79% Frequent, 80-99% Very
  frequent, 100% Obligate; class rows as given; root term preferred, else the highest class); gene value = lower median
  over its gene-disease values; proportional-odds logistic regression on the retained category indicators; LRT.
  Classes and k/n are not merged in the atlas itself.
- S6 primary including diseases attached to more than one gene.
- S7 binomial mixed model on gene-disease rows with a normal gene random intercept (adaptive Gauss-Hermite
  quadrature, 25 nodes), omnibus LRT.
- S8 primary plus covariates z(log10(1 + pubmed)) and z(log10 n_g).
- S9 primary with GO annotations restricted to non-electronic evidence (IEA rows dropped).
- S10 primary with the alternative row rule: largest-n k/n row in the branch regardless of term.

## 10. Deliberately not computed
- No contrast between intersection genes and AMC-only genes (partition, or in_S within in_A) on any mouse, zebrafish
  or IMPC label (R5). No animal labels are used in this track.
- in_S is not used as a predictor: the Latypova scoliosis list was built partly from HPO scoliosis annotations, so it
  is circular with this outcome.

## 11. Interpretation limits fixed now
- Frequencies are conditional on scoliosis having been recorded for the disease; diseases where scoliosis was never
  examined or never written down are absent, not zero.
- k/n values come from selectively reported cohorts and case series; small n rows (case reports) over-represent
  positive findings. HPO frequency classes and k/n come from different curation practices.
- The same patients can underlie HPO k/n rows and Phenopacket records (shared publications); the two sources are not
  independent replications.
- GO categories overlap and are broad; a category effect is an association with annotation, not a mechanism.
- Results are research findings, not validated for clinical use; no clinical recommendation is made.
