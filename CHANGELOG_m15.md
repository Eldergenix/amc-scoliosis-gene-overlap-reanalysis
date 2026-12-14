# CHANGELOG_m15 — M15: positive-unlabelled model of the scoliosis annotation

Step log of roadmap step M15 (Tier 3, class A). Written by the M15 track agent in its own working copy; the lead
merges it. All times are UTC.

## 0. Design (pre-registration)

**Design logged (UTC): 2026-11-30T07:55:33Z.**
State of the work at this time stamp: the repository, the roadmap, the lead's update (section 0.1) and the follow-up
session's design file `gp_preregistration.md` had been read. Predictor tables had been opened one at a time to read
their schema and missing-value counts. Three reachability probes had been made (GitHub release list of the HPO
repository; HEAD requests for STRING v11.0 / v11.0b files; one E-utilities `esummary` call). **No HPO
gene-to-phenotype file of any release had been downloaded or opened, no outcome variable existed, and no predictor
table had been merged with an outcome table.** `gp_results.md` and the frozen forward ranking of the follow-up session
had not been opened.

### 0.1 This is not an unseen test (lead update received before the design was fixed)

A separate session of this project ("Track D", files `gp_*`, design saved 2026-11-30T04:49:05Z) ran a time-split
prediction of new HPO scoliosis annotations (HPO v2022-02-14 to v2026-09-01) on all 3,677 disease genes without a
scoliosis annotation at baseline (129 gains). The lead told this track, before this design was fixed, the following
results of that session: all-disease-gene AUROC 0.753 against 0.649 for publication count plus annotation depth
(p 0.0005); and, as a secondary of that session, the AMC-list subset: 181 genes, 17 gains, AUROC 0.577 against 0.435
for the baseline, difference +0.142 (0.043 to 0.250), p 0.004. It also reported that the gain came from the baseline
HPO phenotype profile and that M1 diffusion scores and the 2021 list flags added nothing there.

Consequences, fixed here:
* **The M15 primary test is not an unseen test: the outcome on a closely related model and on a closely related gene
  subset was known to the project, and to this track, before this design was written.** This label is attached to the
  primary test in every output. `results/m15/m15_primary_test.json` carries `previously_seen_in_project: true` and a
  `seen_note`.
* In particular the approximate number of events (17 gains among 181 AMC-list genes) was known when the
  minimum-event rule below was fixed. The rule was derived from a power argument (0.4), not from that count, but it
  cannot be claimed to have been set blind.
* Whether this test, the follow-up session's primary test, or neither enters the Tier 3 correction family is the
  user's decision, taken later by the lead. Nothing in this step presents that choice as made.
* The follow-up session's all-disease-gene validation is cited, not rerun. Its files are copied to
  `data/external/followup/` with SHA-256 in the manifest, and the agreement of this step's ranking with its frozen
  forward ranking is reported as a comparison of two predictors (0.6, S7), not as an outcome test.
* Project rule R1 (design saved before predictor and outcome tables are merged at all, completeness checked per table)
  is followed: see the state description above. This file is saved as an artifact at this point.
* Project rule R2 (stopping rule of the skeletal-lineage lead): **limb chondrocyte and osteoblast specificity scores
  are not used as features in any model of this step and are not tested against any label**, neither as primary,
  secondary nor exploratory.
* A missing HPO scoliosis annotation is predictable from a gene's earlier phenotype profile (follow-up session), so
  "not annotated" is not "no scoliosis". AMC-only genes are treated as unlabelled throughout, and genes without a gain
  by 2026 are "not annotated by 2026", not negatives.

### 0.2 Question

Are some AMC-only genes of Latypova et al. 2021 scoliosis genes that had not been annotated yet? Operationally: does a
positive-unlabelled model trained on information dated at or before the paper's cut-off rank the AMC-only genes that
gained an HPO scoliosis annotation later above those that did not, and does it do so better than publication count
alone?

### 0.3 Cut-off, releases and data sources

* **Cut-off date: 2021-04-13.** Source: `data/raw/latypova_2021_genes_raw.json`, metadata: the paper's gene lists
  were taken from the HPO web application (`hpo-web@1.7.9-hpo-obo@2021-02-08`), accessed 2021-04-13 (HP:0002804 and
  HP:0002650); the paper was published 2021-07-08. So the paper's lists are an HPO snapshot of data version
  2021-02-08, and "AMC-only" means "listed under HP:0002804 and not under HP:0002650 in that snapshot".
* **Baseline HPO release: v2022-02-14.** Probe of the GitHub release list (65 releases, this step, 2026-11-30): the
  six 2021 releases (v2021-02-08 to v2021-10-10) have no release assets; v2022-02-14 is the earliest release with a
  `genes_to_phenotype.txt` asset. It has no `hp.obo` asset; the ontology is taken from the same git tag. The baseline
  therefore lies 12 months after the data version the paper used. Consequence: an AMC-only gene that is
  scoliosis-annotated at baseline either gained the annotation between the two dates or differs because of how the web
  application built its list; the two cannot be told apart. Such genes are counted and reported, and are not part of
  the primary evaluation set.
* **Endpoint HPO release: v2026-09-01** (latest release in the probe; `hp.obo` of this release is in the M3 cache).
* Other sources: see the feature table (0.5). New downloads: `genes_to_phenotype.txt` of both releases and `hp.obo`
  at tag v2022-02-14 (GitHub); STRING v11.0 human `protein.links.detailed` and `protein.aliases`
  (stringdb-downloads.org; server Last-Modified 2018-12-18 and 2019-01-17); PubMed `esummary` records for the PMID
  calibration (NCBI E-utilities). Everything else is already in the repository cache.

### 0.4 Outcome, evaluation set, minimum sample size

* **Scoliosis annotation** (same closure rule as M3, `amc_sc.clinvar`): a row of `genes_to_phenotype.txt` whose term
  is HP:0002650 or one of its `is_a` descendants among non-obsolete terms (`parse_hp_obo`, `descendants`), after
  dropping rows whose frequency field states absence (`_excluded_frequency`: HP:0040285 or 0/n), applied to every
  frequency column the file has. Term IDs are first mapped through the `alt_id` lines of the release's own ontology.
  The closure used for both releases is the union of the closures of the two ontologies (guard against a term moving).
  Neither file is expected to be propagated to ancestors, which the closure handles.
* **Gene identity:** NCBI Gene ID of the HPO file = `entrez_id` of `harmonized_gene_sets.parquet`. No symbol joins.
* **Evaluation set ("at risk"):** the AMC-only genes (partition `amc_only`, 212 genes) without a retained scoliosis
  annotation in the baseline release. Genes with no row at all in the baseline file stay in the set (flagged).
* **Event (y = 1):** a retained scoliosis annotation in the endpoint release. A gene absent from the endpoint file
  counts as y = 0.
* **Minimum sample size:** at least **10** genes with y = 1 and at least 10 with y = 0 in the evaluation set;
  otherwise the primary test is "not assessable". Reason: under the null the standard deviation of the AUROC is
  sqrt((n1 + n0 + 1) / (12 n1 n0)); with n1 = 10 and n0 = 150 this is 0.095, so a true AUROC of about 0.74 is needed
  for 80% power at one-sided 0.05; with fewer events not even an AUROC of 0.75 would be detectable. (See 0.1: an event
  count of the order of 17 in a related subset was known when this was written.)

### 0.5 Features and their date basis

Rule applied: a feature enters the primary model only if **its data release is dated on or before 2021-04-13** and it
is not derived from HPO scoliosis annotations of any release other than the paper's own lists. Labels used for
training are the paper's lists only.

**Primary model P (13 columns).** Transformations of the four M0 covariates are those of `amc_sc.m0.design`
(log10 CDS length, log10(1 + publications), tau, LOEUF); standardisation is done inside each training fold instead of
once over all genes (0.6).

| # | Feature | Definition | Source and date basis |
|---|---|---|---|
| 1 | `log_pub_cut` | log10(1 + publications), M0 rule (human rows of gene2pubmed, duplicates dropped, papers linked to more than 100 human genes excluded), **restricted to PMID <= PMID cut-off** | gene2pubmed (cache, file of 2026-11-28) filtered to PubMed entry date <= 2021-04-13 through the PMID cut-off below |
| 2 | `log_cds` | log10 CDS length | gnomAD v2.1.1 constraint table (release of 2019) |
| 3 | `loeuf` | LOEUF | gnomAD v2.1.1 (2019) |
| 4 | `tau` | tissue-specificity index tau | GTEx v8 median TPM (analysis freeze 2017-06-05, released 2019) |
| 5 | `net_rwr_int` | log10 of the mean of K[i, j] over intersection genes j in the training fold, j != i | network: M1 construction on **STRING v11.0** (files of 2018-12/2019-01) with GTEx v8 tissue weights; seeds: the paper's intersection list |
| 6 | `net_rwr_sonly` | log10 of the mean of K[i, j] over the scoliosis-only genes j of the paper | same network; seeds: the paper's scoliosis-only list (no AMC gene is a seed) |
| 7 | `net_log_strength` | log10 of the node strength | same network |
| 8 | `net_absent` | 1 if the gene is not a node of the network | same network |
| 9 | `cao_z_myocyte` | `cao_z_skeletal_myocyte` of `results/m8/gene_specificity_scores.csv` (z across cell types, label-free) | Cao et al. 2020 fetal atlas, GEO GSE156793 (2020) |
| 10 | `cao_z_tenocyte` | `cao_z_tenocyte_fibroblast`, same file | Cao et al. 2020 |
| 11 | `cao_z_schwann` | `cao_z_schwann_cell`, same file | Cao et al. 2020 |
| 12 | `hpm_n_fetal` | number of fetal tissues with protein detection (0 if the gene has no row in the map) | M11 table from the Human Proteome Map, Expression Atlas E-PROT-1 (Kim et al. 2014) |
| 13 | `hpm_no_row` | 1 if the gene has no row in that map | same |

K = (1 - alpha)(I - alpha W~)^-1 is the operator of `amc_sc.diffusion.rwr_sym` with alpha = 0.7, the modal M1
selection (`results/m1/m1_params.json`); it is not re-tuned. The network is built with `amc_sc.network.build_edges`
/ `assemble` exactly as in `amc_sc.m1.build_networks` (no-text-mining score >= 0.40, tissue reweighting, largest
component), with STRING v11.0 files instead of v12.0. STRING proteins are mapped to HGNC IDs through STRING's own alias
file: aliases that are HGNC IDs first, then aliases that are Ensembl gene IDs present in the HGNC table (the alias
source names of v11.0 may differ from v12.0, so aliases are recognised by their value, "HGNC:..." or "ENSG..."). The
mapping yield is reported. The M1 hyper-parameter alpha was selected in M1 on the v12.0 network with the paper's
labels only. **Fallback fixed now:** if STRING v11.0 cannot be downloaded or mapped, the network features are computed
on the M1 network (STRING v12.0, 2023) and this is declared as a deviation from the date rule.

**No label leakage.** A gene never seeds its own feature (j != i), and inside cross-validation the seeds of
`net_rwr_int` are the intersection genes of the training fold only, for training and held-out genes alike. The
signed-contrast diffusion of M1 is not used because it enters AMC-only genes as negatives. The M1 files
`cv_task1_heldout_percentiles` / `cv_task2_heldout_scores` are not used because they exist for the v12.0 network
only and, for task 2, use the signed seeds.

**PMID cut-off.** The largest PMID p on a fine grid such that p and every dated grid PMID below it have a PubMed
entry date (history status "entrez" of E-utilities `esummary`) on or before 2021-04-13. Procedure: coarse grid
33,500,000 to 34,200,000 in steps of 10,000 to find the bracket; fine grid inside the bracket in steps of 250. Check:
a seeded (42) random sample of 400 PMIDs within +-50,000 of the cut-off; the share of PMIDs on the wrong side is
reported. If E-utilities cannot be reached, `log_pub_cut` cannot be built; the model is then run without a
publication feature, the comparison uses the M0 publication count and is declared as a deviation.

**Features excluded from the primary model, with reason**

| Layer | Reason |
|---|---|
| M0 publication count (current gene2pubmed) | postdates the cut-off; used only as an extra comparator, flagged |
| M1 scores on the STRING v12.0 network, M11 participation coefficient and modules (same network) | STRING v12.0 is dated 2023; used in the secondary model E |
| M7 mechanism and inheritance flags, ClinVar truncating share | built from ClinVar, GenCC, ClinGen, G2P and UniProt files of 2026; model E only |
| M8 limb atlas scores for myocyte and tenocyte | atlas published 2024; model E only |
| M8 limb atlas scores for chondrocyte and osteoblast | rule R2: not used anywhere |
| M8 Evo-Devo developmental windows | organs are brain, heart, kidney, liver, gonads; no muscle, bone or cartilage; not used |
| M9 AIS-locus regulatory links | one of three GWAS and the rE2G links postdate the cut-off; not LD-aware; model E only |
| M10 structural-variant tables, M12 allele labels, M11 hub-variant table | not gene-level features for the 441 AMC genes; not used |
| M13 imprinting, chromatin-regulator and episignature flags | source files of 2022 to 2026; imprinted and chromatin-regulator in model E only |
| HPO phenotype profile of the baseline release (non-scoliosis terms) | dated 2022-02-14, after the cut-off, so not admissible under the task's date rule; it precedes the outcome window, so it is used in the secondary model H |
| Any feature from HPO scoliosis annotations of a release | forbidden; not used |

### 0.6 Model (positive-unlabelled)

* **Labels.** s = 1: the 229 intersection genes (AMC and scoliosis in the paper). s = 0: the 212 AMC-only genes,
  treated as **unlabelled**. Training universe: the 441 AMC genes. Scoliosis-only genes enter only as network seeds.
* **Method.** Non-traditional classifier with class-prior correction (Elkan and Noto 2008, KDD, "Learning classifiers
  from only positive and unlabeled data"): g(x) = P(s = 1 | x) is fitted by L2-penalised logistic regression
  (scikit-learn `LogisticRegression`, C = 1.0, lbfgs, no class weights) on median-imputed, standardised features;
  imputation and standardisation parameters come from the training fold.
* **Out-of-fold scores.** Stratified 5-fold cross-validation over the 441 genes, repeated 20 times (seeds 42 + r).
  In each split the network feature 5 is recomputed with training-fold seeds. A gene's score is the mean over the 20
  repeats of its out-of-fold g. A gene's own label therefore never enters its own score. **The score used in the
  primary test is this out-of-fold g of model P.**
* **Class prior and probability.** c = P(s = 1 | y = 1) is estimated as the mean out-of-fold g over the labelled
  genes (estimator e1 of Elkan and Noto). For an unlabelled gene the reported probability is
  p = min(1, ((1 - c)/c) * g/(1 - g)), the estimate of P(scoliosis gene | x, unlabelled). The implied share of
  scoliosis genes among AMC-only genes is the mean of p. A bootstrap interval (2,000 resamples of genes, seed 42) is
  given for c and for that share.
* **Limits stated in advance.** The correction assumes that labelled positives are a random sample of all positives
  given nothing (SCAR). M0 showed that publication count is associated with the label, so the assumption is violated:
  better-studied genes are more likely to be labelled, the model will partly learn "well studied", and the
  probabilities are calibrated only under an assumption known to be false. e1 is biased downward when the classes
  overlap, which inflates p. The probabilities are therefore reported with an empirical check (S5) and must be read as
  model output, not as frequencies.
* **Top features per gene.** From the fit on all 441 genes (network features with j != i), the three features with
  the largest positive contribution (coefficient times standardised value) to the gene's logit.

### 0.7 The one primary test

**Statistic:** AUROC of the model P score for y within the evaluation set of 0.4 (ties by mid-rank).
**Hypothesis and sidedness:** AUROC > 0.5, one-sided.
**p-value:** Monte Carlo permutation of y within the evaluation set, 100,000 permutations, seed 42,
p = (1 + number of permuted AUROC >= observed) / 100,001. It is not corrected here.
**Effect and interval:** AUROC with a 95% DeLong interval (DeLong et al. 1988; normal approximation, truncated to
[0, 1]).
**Inclusion:** all genes of the evaluation set; features missing for a gene are imputed as in 0.6, no gene is dropped.
**Not assessable** if the minimum of 0.4 is not met or one of the two HPO releases cannot be retrieved.
**Outcome rule:** "supported" if p < 0.05 and AUROC > 0.5; otherwise "not supported".
**Reported next to it (roadmap wording "and better than publication count alone"):** paired DeLong test of the model
P score against `log_pub_cut` alone on the same genes: difference in AUROC, 95% interval, two-sided p and one-sided p
(model above publication count). It is stated plainly whatever its sign. The primary p-value is the one for the model's
AUROC against 0.5.
**Covariates.** The primary test is a ranking of AMC-only genes, not an intersection versus AMC-only contrast. The
four M0 covariates are features of the model. The covariate-adjusted counterpart is S2.

### 0.8 Secondary analyses (all p-values uncorrected and labelled)

* S1. Paired comparison with publication count (above); the same against the M0 publication count (current
  gene2pubmed, postdates the cut-off, flagged).
* S2. Firth logistic regression (`amc_sc.stats.firth_logistic`) of y on the standardised model P score in the
  evaluation set, without covariates and with the four M0 covariates (`m0.design` transformation and complete-case
  rule, publication count at the cut-off): odds ratio per SD, 95% interval, penalised likelihood-ratio p.
* S3. Outcome variants with the model P score: (a) all 212 AMC-only genes, y = scoliosis annotation in the endpoint
  release (includes genes already annotated at baseline); (b) all 212, y = annotated at baseline; (c) evaluation set
  restricted to genes with at least one row in the baseline file; (d) evaluation set restricted to M0 complete cases.
* S4. Model variants, same evaluation: P without network features; P without `log_pub_cut`; P with network features
  from the M1 network (STRING v12.0); model E = P with v12.0 network features plus M7 `any_gof_or_dn`, `inh_ad`,
  `inh_ar`, `inh_xl`, M8 limb `limb_z_skeletal_myocyte` and `limb_z_tenocyte_fibroblast`, M11
  `participation_coefficient`, M13 `imprinted` and `chromatin_regulator`, and M9 "gene linked to an element at a
  genome-wide significant AIS locus" (date rule relaxed, declared); model H = P plus the baseline-release HPO profile:
  log10(1 + distinct non-scoliosis terms), log10(1 + distinct diseases), log10(1 + distinct non-scoliosis terms under
  HP:0000924 skeletal system, under HP:0003011 musculature and under HP:0000707 nervous system), and an indicator
  for no row at baseline (direct annotations, baseline ontology). AUROC of each single feature of P (exploratory).
* S5. Positive-unlabelled quantities: c, implied share of scoliosis genes among AMC-only genes, probability per gene,
  observed share of later-annotated genes by tertile of p (a lower bound on the truth), top-decile list.
* S6. Rule 6: for each feature of P other than the four covariates, the intersection versus AMC-only Firth log-odds,
  naive and adjusted for the M0 covariates exactly as in `m0.contrast_one` (M0 complete cases, current M0
  publication count).
* S7. Agreement with the follow-up session's frozen forward ranking: Spearman correlation on shared genes. A
  comparison of two predictors, not an outcome test.
* Exploratory. Background genes: a reduced model B (features 1 to 11, which exist genome-wide; Cao z-scores recomputed
  genome-wide with `celltype_atlas.specificity`) is trained on the 441 AMC genes and applied to protein-coding genes
  outside both lists that have no scoliosis annotation in the endpoint release. Scores and ranks only; the
  probabilities are not valid outside the AMC universe. Done if feasible.

### 0.9 Determinism, outputs

Seed 42. Build stage (network, once): `amc_sc.m15.build()` writes `data/processed/m15_*`. `amc_sc.m15.run()`
regenerates `results/m15/` offline. Main outputs: `m15_primary_test.json`, `predicted_scoliosis_genes.csv`,
`model_comparison.csv`, `pu_summary.json`, `hpo_release_annotation_status.csv`, `feature_date_basis.csv`.

---

## 1. Record of the lead's update and what changed because of it

Received 2026-11-30 about 07:46 UTC, before the design was fixed (text summarised in 0.1). Changes made because of it:
(1) the primary test is labelled "not an unseen test" in the design, in `m15_primary_test.json`
(`previously_seen_in_project: true`, `seen_note`, `family_note`), in `model_comparison.csv` (role column) and here;
(2) the minimum-event rule is declared as not set blind; (3) baseline-release HPO profile features were judged
inadmissible for the primary model under the task's date rule and placed in the pre-declared secondary model H, with
model P (without them) as the reference; (4) limb chondrocyte and osteoblast scores were removed from every model
(rule R2) and a test enforces it; (5) the design was saved as an artifact before any outcome file was opened (rule R1);
(6) "not annotated" is described as "not annotated by 2026" throughout. **Not done:** copying the follow-up session's
files to `data/external/followup/` and the rank comparison S7 (see section 4, item D1).

## 2. Work log (UTC, 2026-11-30)

* 07:40–07:50. Repository, roadmap, step logs, modules read. Probes (one per source, record in
  `data/processed/m15_source_probes.json`): GitHub API release list of obophenotype/human-phenotype-ontology
  (HTTP 200, 65 releases); HEAD on stringdb-downloads.org for STRING v11.0 (200; links 110,085,813 bytes,
  Last-Modified 2018-12-18; aliases 13,253,303 bytes, 2019-01-17) and v11.0b (404 for both files, so v11.0 is the
  release used); E-utilities esummary (200). No host was blocked; no network-access request was needed.
* 07:55:33. Design logged; saved as artifact `CHANGELOG_m15_design_preregistration.md`.
* 07:58–08:05. Downloads through `amc_sc.fetch` (SHA-256 in `data/raw/MANIFEST.json`; copies of the new entries in
  `data/raw/MANIFEST_m15_entries.json`). Free disk space before: 34 GiB.

| File under `data/raw/external/` | Source | Bytes | SHA-256 |
|---|---|---|---|
| `hpo/v2022-02-14/genes_to_phenotype.txt` | GitHub release asset, tag v2022-02-14 | 19,482,239 | `3bbf42b5a39f44bfe47991b9cc783ed73e603ee6117770e98cfd7d337f56358c` |
| `hpo/v2022-02-14/hp.obo` | raw.githubusercontent.com, tag v2022-02-14 | 7,755,369 | `142a967826e4252b11524b5b4dccccba55ec31d3754cfd1a9298536e89111ed6` |
| `hpo/v2026-09-01/genes_to_phenotype.txt` | GitHub release asset, tag v2026-09-01 | 20,821,704 | `507a17bff9c49e6329fbd88b1f91734fa7e9fdea5c06304044c0892eb6ab248c` |
| `string/9606.protein.links.detailed.v11.0.txt.gz` | stringdb-downloads.org | 110,085,813 | `13fd0e6d9b256fe2eee7122d0202dd46d9bf28b1d4331c18b2860b57f0dc8584` |
| `string/9606.protein.aliases.v11.0.txt.gz` | stringdb-downloads.org | 13,253,303 | `933f9be94487bbcea46d81dcb190edad7c43072541b79e96f4209967b43dcf02` |
| `eutils/m15_esummary_coarse.json` | E-utilities esummary (POST) | 133,499 | `cacf3d42aa1bd6e4a113e603889012c02de5993a4c9906ec7939492e91b790d1` |
| `eutils/m15_esummary_fine.json` | same | 80,136 | `fee729ba5a9e8e76a1e13561f6afc0fa371c62ac31fc0c1243894f4985347b5e` |
| `eutils/m15_esummary_random_0.json` | same | 393,021 | `c158b5f081b96f9cbbb8f5583ddb18dacfaad7b5848dbbbb0886e903646e7599` |
| `eutils/m15_esummary_random_1.json` | same | 393,316 | `80d65bef1492664e85b5effdcf7f6848f9a05a59ec32f11376a2cfcabd2dffb3` |

  Total 172,398,400 bytes; all nine files are in `m15_raw_cache.tar`. In `MANIFEST_m15_entries.json` the two GitHub
  release-asset entries carry the redirect URL without its temporary signed query string, plus a `requested_url`
  field with the stable release URL; hashes and sizes are those of `MANIFEST.json`. The three HPO hashes equal those recorded by the
  follow-up session for the same files. The endpoint `hp.obo` (v2026-09-01) and `gene2pubmed.gz` come from the
  existing cache.
* 08:05. **PMID cut-off 33,849,000** for 2021-04-13 (coarse grid: 68 dated PMIDs, monotone in entry date; bracket
  33,840,000–33,850,000; fine grid 40 dated). Check sample of 400 random PMIDs within ±50,000 (396 dated): 0 of 207
  at or below the cut-off have an entry date after 2021-04-13; 0 of 189 above it have a date on or before it.
* 08:10–08:26. Modules written; build stage run. STRING v11.0 network with the M1 construction: 19,205 proteins
  mapped to HGNC (of 19,566 in the alias file), 472,244 gene edges with a no-text-mining score >= 0.40, largest
  component 15,573 nodes and 472,060 edges (83 components before). 417 of 441 AMC genes are nodes (422 on the M1
  network); seeds in the network: 218 intersection, 626 scoliosis-only. Check of the re-implemented edge builder:
  applied to the STRING v12.0 files it reproduces `data/processed/string_notm_edges_040.parquet` of M1 exactly, and
  the alias map by value equals the M1 map on v12.0 (`m15_build_report.json`).
* 08:28. First run of the runner; outcome data read for the first time.
* 08:30–08:40. Post hoc additions (section 4, D4–D6), tests, gate, reproducibility checks.

## 3. Results

Everything below is from `results/m15/`. p-values are raw. **The primary test is not an unseen test** (0.1).

### 3.1 HPO releases and the evaluation set

* Scoliosis closure: 11 terms, identical in the two ontologies. Rows: 256,738 (baseline, none with an absence
  frequency) and 333,983 (endpoint, 3,083 dropped for an absence frequency). Genes with a retained scoliosis
  annotation: 1,048 of 4,769 at baseline, 1,181 of 5,283 at endpoint.
* **AMC-only genes (212):** 184 have a row in the baseline file; **5 were already scoliosis-annotated at baseline**
  (MYL11, ERGIC1, ADAMTSL2, SIM1, AK9; AK9 is no longer annotated at the endpoint). Evaluation set: **207** genes
  (28 of them without any baseline row). **18 gained a scoliosis annotation by v2026-09-01** (8.7%); 189 did not.
  At the endpoint 22 of the 212 are annotated in total.
* Intersection genes (229): 227 annotated at baseline, 218 at the endpoint. Scoliosis-only genes (675): 659 and 608.
  So the paper's lists agree closely with HPO v2022-02-14, and **annotations are also withdrawn**: over all genes,
  101 annotated at baseline are not annotated at the endpoint (12 absent from the endpoint file, 1 with only
  absence-frequency rows, 88 through other curation changes). A gain or a non-gain is therefore a noisy label.

### 3.2 Primary test (roadmap wording; not an unseen test)

| Quantity | Value |
|---|---|
| Genes / annotated later / not annotated by 2026 | 207 / 18 / 189 (minimum of 10 per group met) |
| AUROC of model P (out-of-fold score) | **0.503** (95% DeLong interval 0.361 to 0.646) |
| One-sided permutation p (AUROC > 0.5), raw | **0.483** |
| Outcome under the pre-stated rule | **not supported** |
| AUROC of publication count at the cut-off alone | 0.565 (0.430 to 0.700) |
| Model P minus publication count (paired DeLong) | **−0.062** (−0.196 to 0.073); two-sided p 0.368; one-sided p (model above) 0.816 |

Plain statement: model P does not rank later-annotated AMC-only genes above the others, and it is **not better than
publication count alone**; its point estimate is lower. Publication count alone is not distinguishable from chance
either (one-sided permutation p 0.181, uncorrected). With 18 events the test could only have detected an AUROC of
about 0.68 or more with 80% power.

### 3.3 Secondary results (all uncorrected)

Model variants on the same 207 genes (`model_comparison.csv`):

| Model | AUROC (95% interval) | one-sided p | minus publication count (95% interval) |
|---|---|---|---|
| P (primary) | 0.503 (0.361–0.646) | 0.483 | −0.062 (−0.196 to 0.073) |
| P without network features | 0.551 (0.403–0.699) | 0.241 | −0.014 (−0.152 to 0.123) |
| P without publication count | 0.471 (0.336–0.607) | 0.655 | −0.094 (−0.253 to 0.065) |
| P with network features from STRING v12.0 (postdates cut-off) | 0.528 (0.382–0.674) | 0.350 | −0.037 (−0.169 to 0.094) |
| E, all layers, date rule relaxed | 0.537 (0.395–0.680) | 0.303 | −0.028 (−0.154 to 0.098) |
| H, P plus baseline HPO profile (2022-02-14) | 0.640 (0.506–0.774) | 0.025 | +0.075 (−0.103 to 0.252) |
| B, reduced genome-wide model | 0.550 (0.401–0.699) | 0.243 | −0.015 (−0.144 to 0.114) |
| publication count at cut-off alone | 0.565 (0.430–0.700) | 0.181 | — |
| current publication count alone (postdates cut-off) | 0.574 (0.443–0.706) | 0.148 | — |

* Model H is the only variant with an interval above 0.5. It agrees in direction with the follow-up session's finding
  that the baseline phenotype profile carries the signal; it is one of seven uncorrected secondary comparisons on 18
  events, its features postdate the paper's cut-off, it is not significantly better than model P (+0.137, −0.061 to
  0.335, p 0.176) or than publication count, and it is not an independent confirmation (same releases, same genes).
* The network features did not help: removing them raises the point estimate (0.551 against 0.503; difference
  0.048, −0.037 to 0.133). Single-feature AUROCs (`single_feature_auroc_exploratory.csv`, exploratory) lie between
  0.37 and 0.63; no interval excludes 0.5 except the degenerate indicator `net_absent`.
* S1, against the current publication count: −0.071 (−0.206 to 0.064), p 0.303.
* S2, Firth regression of later annotation on the model P score: odds ratio per SD 1.02 (0.63–1.64), p 0.94,
  unadjusted (207 genes); 0.75 (0.41–1.37), p 0.36, adjusted for the four M0 covariates with publication count at
  the cut-off (204 complete cases).
* S3, outcome variants with model P: (a) all 212, annotated at endpoint: 22 events, AUROC 0.520 (0.392–0.647),
  p 0.383; (b) all 212, annotated at baseline: 5 events, 0.471 (0.166–0.775), too few events to read; (c) genes with
  a baseline row: 179 genes, 17 events, 0.473 (0.322–0.623), p 0.643; (d) M0 complete cases: 204 genes, 18 events,
  0.504 (0.362–0.647), p 0.476.
* S5, positive-unlabelled quantities (`pu_summary.json`): label frequency c = 0.556 (bootstrap interval 0.535–0.576);
  implied share of scoliosis genes among AMC-only genes 0.70 (0.65–0.75); 68 of 212 probabilities are capped at 1.
  **These probabilities are not usable as frequencies.** The out-of-fold separation of intersection from AMC-only
  genes is weak (AUROC 0.634; publication count alone 0.579; post hoc diagnostic), and with a weak classifier the e1
  estimator returns a c close to the raw label share (229/441 = 0.52), which pushes every probability towards 1. The
  empirical check shows no gradient: later annotation in 7 of 69, 5 of 69 and 6 of 69 genes in the low, middle and
  high tertile of the probability (mean probability 0.37, 0.75, 1.00). Top decile (22 genes): 2 annotated later, 1
  annotated at baseline, 19 not annotated by 2026.
* S6, rule 6 (`feature_contrasts_intersection_vs_amc_only.csv`; intersection versus AMC-only, odds ratio per SD,
  naive / adjusted for the M0 covariates): `net_rwr_int` 1.60 / 1.58 (adjusted p 9e-6), `net_rwr_sonly` 1.45 / 1.36
  (p 0.004), `net_log_strength` 1.22 / 1.13 (p 0.25), `cao_z_myocyte` 1.24 / 1.45 (p 0.001), `cao_z_tenocyte`
  1.37 / 1.42 (p 0.001), `cao_z_schwann` 1.19 / 1.21 (p 0.047), `hpm_n_fetal` 1.37 / 1.37 (p 0.004), `net_absent`
  0.94 / 0.99, `hpm_no_row` 0.93 / 0.95. These are associations with the paper's label (they restate M1 and M8 on
  the STRING v11.0 network); none of them carried over to later annotation.
* S7, agreement with the follow-up session's frozen forward ranking: **not assessed** (section 4, D1).
* Exploratory, background genes (`exploratory_background_gene_scores.csv`): 17,869 protein-coding genes outside both
  lists without a scoliosis annotation at the endpoint (323 annotated genes excluded) scored with the reduced model
  B. Given that model B does not predict later annotation within the AMC list (AUROC 0.550, 0.401–0.699), this list
  has no demonstrated predictive value; genes with missing features (column `n_features_missing`) rank high through
  imputation alone (rank 1 has 6 of 11 features missing). It is delivered for completeness, not as a set of
  candidates.

### 3.4 Answer to the question

Not shown. With features dated at the paper's cut-off, the positive-unlabelled model does not identify which AMC-only
genes were annotated with scoliosis later (AUROC 0.50), and does not beat publication count. What separates
intersection from AMC-only genes in the paper's list (network proximity to scoliosis genes, fetal myocyte and stromal
specificity) did not predict the 18 later annotations. The ranked list is delivered with that caveat: its order and
its probabilities have no demonstrated validity.

## 4. Deviations and post hoc changes

* **D1. Follow-up files not copied, S7 not computed.** The command that copies `gp_preregistration.md`,
  `gp_results.md` and `gp_forward_predictions_2026.csv` into `data/external/followup/` and reads them was held by a
  platform safety check that needs the user's approval. It was not resubmitted and no other route was tried.
  `gp_results.md` and the forward ranking were therefore never opened by this track; `gp_preregistration.md` and the
  lead's handoff note had been read earlier. `followup_rank_agreement.json` records "not assessed". The lead asked
  for the files under `data/external/followup/` with SHA-256 in the manifest: not done.
* **D2. Baseline release is 12 months after the paper's HPO data version** (v2022-02-14 against 2021-02-08): no
  earlier release has a gene-to-phenotype file. Declared in the design; consequence in 3.1.
* **D3. Network release.** The primary model uses the M1 construction on STRING v11.0, not the M1 score files, because
  STRING v12.0 postdates the cut-off and the M1 held-out score files use signed seeds. Declared in the design before
  outcomes. The v12.0 variant is reported (P_net_v12).
* **D4. Post hoc column** `p_annotated_by_2026_given_score_posthoc` in `predicted_scoliosis_genes.csv`: fitted
  probability of the pre-declared unadjusted S2 model (in-sample). Added after results were seen, because the
  positive-unlabelled probabilities turned out to be uninformative. It ranges from 0.087 to 0.095, i.e. the base rate.
* **D5. Post hoc diagnostic** in `pu_summary.json`: out-of-fold AUROC of intersection versus AMC-only genes for model
  P and for publication count. Added after results were seen, to explain the class-prior estimate. Not a test.
* **D6. Post hoc columns and counts:** `rank_among_genes_with_all_features` in the background table; counts of
  withdrawn annotations in `m15_build_report.json`. Added after results were seen; no model or test changed.
* **D7. Result file name.** The primary record is `results/m15/m15_primary_test.json` (task rule 12); the lead's
  message names `results/m15/primary_test.json`. One file was written, under the task's name, with the extra fields.
* **D8. Roadmap layers not used in the primary model** because of the date rule or rule R2 (table in 0.5): M7, M8
  limb atlas, M9, M11 participation, M13 enter only the secondary model E; M10, M12, the M11 hub-variant table and
  the Evo-Devo windows are not used at all. Limb chondrocyte and osteoblast scores are used nowhere.
* **D9. Imputation instead of complete cases.** So that all 212 AMC-only genes are ranked, missing features are
  median-imputed inside training folds (declared in the design); the complete-case variant is S3d.
* No existing file of the repository was modified except `data/raw/MANIFEST.json` through the fetch adapter. No
  package was added (no `requirements_m15.txt`). No input was subsampled or capped.

## 5. Reproducibility and gate

* `python scripts/run_milestone.py m15`: with `results/m15/` and all `data/processed/m15_*` removed, the build stage
  and the runner regenerate 13 intermediates and 16 result files byte-identically (44 s); a second run of the runner
  alone (6 s) is byte-identical, also across processes. `data/processed/m15_source_probes.json` is a static record
  and is not regenerated.
* `python scripts/gate.py m15`: 40 tests, 0 failures, 0 errors, 0 skipped (`results/gates/m15.json`). The tests need
  the raw cache (HPO files, E-utilities records, `gene2pubmed.gz`) and the M15 intermediates.
* New modules: `amc_sc.hpo_history`, `amc_sc.pubdate`, `amc_sc.pulearn`, runner `amc_sc.m15` (`build()`, `run()`).

Log closed 2026-11-30T08:40:34Z.
