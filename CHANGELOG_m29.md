# CHANGELOG_m29 - M29 Registration package of the project's frozen predictions (registration step, no test)

## 0. Design (logged 2026-12-01T05:10:53Z; written before any release listing was probed and before any frozen file was hashed into the manifest; no outcome data exist for any registered item)

### 0.1 Question
Which predictions of this project were frozen before their outcome data exist, and exactly how and when will each be
scored, so that the user can register them with an external, time-stamped registry (OSF or a public repository
release)? This step makes no new analysis and tests no hypothesis. Nothing is uploaded, registered or submitted
(rule R3): the package is prepared for the user, who decides the destination.

### 0.2 What had been read when this design was written
- Task text, `README.md` (Tier 3 section), `CHANGELOG_RESEARCH.md` section M28 and the section headings, the design
  sections of `CHANGELOG_m17.md` (1.2-1.8) and `CHANGELOG_m26.md` (1, 2), parts of `CHANGELOG_m15.md` (0.x, 0.9).
- Every row of `results/m19/predictions.csv`, `results/m20/predictions.csv`, `results/m22/predictions.csv`; the primary
  records `results/m15|m17|m26/*_primary_test.json`; column names and first row of `results/m15/predicted_scoliosis_genes.csv`.
- Follow-up inputs: `CG_preregistration.md` (v2), `CG_results.md` (v3), `gp_preregistration.md`, the forward-prediction
  section of `gp_results.md`, column names and first rows of `gp_forward_predictions_2026.csv` and
  `cg_impc_r25_xray_genes.csv`; version histories of the seven follow-up artifacts (project database).
- Column names (schemas only) of `harmonized_gene_sets.parquet`, `gene_covariates.parquet`, the kit's
  `genomewide_covariates.parquet` and `genomewide_specificity.parquet`. No value of the chondrocyte or osteoblast
  columns was read (rule R2).
- Code: `amc_sc.fetch`, `amc_sc.firthx`, `amc_sc.burden`, `amc_sc.m0.design`, `amc_sc.modelorg` (IMPC and orthology
  parsers), the kit's `amc_kit.py` loaders.
- Not opened by anyone in the project: any IMPC release after 25.0, any HPO release after v2026-09-01, any gene-level
  burden statistic of a cohort without UK Biobank participants.

### 0.3 Inputs (read-only; never edited)
- Follow-up session, test D: `gp_forward_predictions_2026.csv` (artifact version 6182ecc0), `gp_preregistration.md`
  (b63c2f5e), `gp_results.md` (f096bb9c).
- Follow-up session, test CG: `CG_preregistration.md` v1 (130c273a, the design as frozen) and v2 (62687d77, with the
  correction appended after the results), `cg_impc_r25_xray_genes.csv` (eb9920cd), `CG_results.md` v3 (0d592409).
- Index: `HIGH_NOVELTY_TRACKS_SUMMARY.md` v2 (16bf311f).
- Frozen predictor and covariate tables that scoring rules name: `genomewide_specificity.parquet` (65ce2548, named by
  the CG design), the kit's `genomewide_covariates.parquet` (kit 0ace81e7), `data/processed/harmonized_gene_sets.parquet`,
  `data/processed/gene_covariates.parquet`.
- Repository: `results/m19|m20|m22/predictions.csv`.
- Plain byte copies go to `data/external/registration/` with `SOURCES.csv` (artifact id, version id, created UTC,
  SHA-256, bytes). The package carries the same copies.
- Probes after this design (listing only, one request each, through `amc_sc.fetch`, cached under
  `data/raw/external/m29/`): IMPC `all-data-releases/` directory listing; HPO GitHub releases API
  (`repos/obophenotype/human-phenotype-ontology/releases`). Their only use: name the reference releases R0 that exist at
  the freeze. No release file is downloaded.

### 0.4 Definitions
- **Frozen prediction**: a file whose content fixed a claim before its outcome data existed.
- **frozen_utc**: creation time of the earliest project artifact version holding byte-identical content (SHA-256). For the
  repository prediction tables, the earliest version of the step's track bundle whose member has the same SHA-256 (all
  bundle versions searched); if none matches, the post-M28 repository archive time is given as an upper bound and the
  design time of the step log is reported next to it. New M29 items are frozen at this design's timestamp.
- **Registration freeze**: 2026-12-01 (UTC calendar date of this design). A release or publication counts as new from
  2026-12-02; items can be scored until 2031-12-31; afterwards they are 'not assessable'.
- **External timestamp rule**: If the package is uploaded to an external registry after a qualifying release or report has appeared, the reference state moves to the latest release (or the publication date) existing at the external timestamp, so that every scored outcome postdates the external timestamp; the score relative to the internal freeze is reported next to it, labelled 'internally registered only'.
- **Model rows**: the 32 rows of the three model prediction tables are predictions of a DIMENSIONLESS rod model whose
  parameters are assumptions (M22 adds a cross-bridge model fed with measured kinetics). Only their qualitative or
  ordinal content is scored; 11 rows are not empirical predictions (verified mathematics, true by construction,
  sensitivity or scope statements, checks on existing data) and get no scoring rule, with the reason recorded.
- **Not registered**: M15 has no frozen forward prediction (`predicted_scoliosis_genes.csv` holds out-of-fold scores
  whose outcome is in the same file; its exploratory background scores carry no stated claim); the other files of
  `results/m15`, `results/m17` and `results/m26` are results on existing data. M17 and M26 enter only through the two
  new forward items that their designs imply (M17-IMPC, M26-REPL). No other new prediction is added.

### 0.5 Primary test
None by design. `results/m29/m29_primary_test.json`: outcome 'not assessable', reason 'no test by design
(registration step)', p_value null, covariate_adjusted false. M29 is not in the correction family M31/M33/M34/M35.

### 0.6 Secondary analyses
None. Descriptive checks only, none of which reads outcome data: (i) byte identity of every copy with its artifact
version (SHA-256); (ii) completeness of every scoring rule; (iii) the scorer on SYNTHETIC fixtures (never written to
`results/`); (iv) consistency of definitions on frozen inputs: the scorer's X-ray-done rule applied to the release-25.0
procedure-completeness file of the M17 cache (columns `Gene Accession Id` and `Procedure Name: Successful` only) should
reproduce the frozen 5,846-ID list, and the kit's gnomAD v2.1.1 `cds_length` / `LOEUF` should equal the M0 values for
the AMC genes. A failure of (iv) is reported and the rule text is kept; it is not tuned.

### 0.7 Project rules
R1: no predictor table is merged with an outcome table in this step (no outcome exists; reference releases are named,
not opened). R2: the chondrocyte and osteoblast scores are copied as bytes and hashed, never read; CG-IMPC, frozen by the
follow-up session, is the only item that uses one, on future data only. R3: nothing is published. R4: no
controlled-access data. R5: clinical items are research information only, not treatment guidance. 'Not annotated' is
not 'no scoliosis' wherever AMC-only genes are a reference group.

### 0.8 Planned outputs
`results/m29/`: `registration_manifest.csv` (item, file, sha256, bytes, frozen_utc, scoring_source,
earliest_scoring_date), `frozen_prediction_inventory.csv`, `scoring_rules.csv`, `release_status_at_registration.json`,
`definition_checks.json`, `m29_primary_test.json`, `REGISTRATION.md`, `m29_registration_package.tar.gz`
(deterministic tar: prediction copies, manifest, REGISTRATION.md, scorer, rules). Code: `src/amc_sc/registration_items.py`
(this specification), `src/amc_sc/registration.py`, `src/amc_sc/m29.py`, `scripts/score_registered.py` (standalone:
numpy, scipy, pandas), `tests/test_m29.py`.

### 0.9 Item specifications (rendered from `src/amc_sc/registration_items.py`, SHA-256 1227a68440530c4223984ac097a1a2c5b2f588515219f65855284d65b793a809 at this time)

#### D-HPO-FWD (registered)
- **Source.** frozen by the follow-up session (test D, design 2026-11-30T04:49:05Z); row whole file (4,047 ranked genes); files: gp_forward_predictions_2026.csv
- **Claim.** Among the 4,047 protein-coding genes annotated in HPO v2026-09-01 without a retained scoliosis annotation, genes with a higher frozen `score` are more likely to gain a retained scoliosis-branch annotation (HP:0002650 or a descendant) in a later HPO release.
- **Predicted direction.** AUROC of `score` > 0.5 (gainers ranked above non-gainers)
- **Model level.** empirical gene-level prediction (L2 logistic model trained on HPO 2022->2026 gains)
- **Data that will score it.** HPO release files genes_to_phenotype.txt and hp.obo of a GitHub release of obophenotype/human-phenotype-ontology (tag vYYYY-MM-DD).
- **How a new release or report is recognised.** A release is new if its GitHub published_at date is on or after 2026-12-02 and its tag date is later than that of the reference release R0; hp.obo must carry data-version hp/releases/<tag date>.
- **Reference state.** R0 = the latest HPO release published before the freeze (recorded in results/m29/release_status_at_registration.json). If R0 is later than v2026-09-01, genes with a retained scoliosis-branch annotation in R0 are removed from the scored set (their outcome existed before the freeze).
- **Unit / analysis set.** gene (hgnc_id; joined to HPO by NCBI Gene ID = entrez_id of the frozen file, never by symbol)
- **Statistic.** Outcome y = 1 if the gene has >= 1 retained scoliosis-branch row in the scoring release S (branch = HP:0002650 and its is_a descendants in the hp.obo of S, alt_ids mapped; rows whose frequency is 0/n or HP:0040285 are dropped, the kit rule); genes absent from S count as y = 0. AUROC of the frozen `score` (mid-ranks for ties). One-sided p from the Mann-Whitney U test (normal approximation with tie correction, H1: gainers higher). 95% interval: bootstrap percentile, 2,000 resamples within outcome classes, seed 42.
- **Scorer rule type and fixed parameters.** `release_auroc_hpo` {"absent_frequency_rule": "frequency matches ^0/\\d+$ or equals HP:0040285", "min_events": 20, "min_nonevents": 20, "n_boot": 2000, "scoliosis_root": "HP:0002650", "seed": 42}
- **Sidedness, alpha.** one-sided (AUROC > 0.5), 0.05
- **Minimum counts.** >= 20 genes with y = 1 and >= 20 with y = 0 in the scored set
- **Look schedule.** Event-driven, counts only: at each HPO release with tag date on or after 2027-12-01, the number of scored-set genes with y = 1 is counted from hgnc_id alone (scores not read). The first release with >= 20 events is the scoring release S and is scored once. About 28 gains per year were seen in the 2022->2026 window (129 over 4.5 years), which set the 12-month start.
- **Confirmed.** assessable and one-sided p < 0.05 (AUROC > 0.5)
- **Refuted.** assessable and one-sided p >= 0.05 (the prediction failed at the registered threshold)
- **Not assessable.** no HPO release with tag date in 2027-12-01 .. 2031-12-31 reaches 20 events; or the release files cannot be parsed into gene-level rows by NCBI Gene ID
- **Secondary (not deciding).** Reported, not deciding: AUROC with the 9 genes whose only 2026 scoliosis rows state absence removed; AUROC within genes of the 2022 training universe and outside it; AUPRC against prevalence; events in the top 50 / 100 / 200; comparison with annotation depth alone (log10(1 + distinct HP:0000118-descendant terms in v2026-09-01), paired bootstrap of the AUROC difference, seed 42) because the frozen file carries no baseline score.
- **Scoring window.** 2027-12-01 to 2031-12-31
- **Outcome data at the freeze.** not released at the freeze: scoring releases must postdate 2026-12-01; releases between v2026-09-01 and R0 (if any) are reference only and were not opened
- **Caveats.** HPO annotation is a curation outcome: a gain means a later curated link, not causation. 'Not annotated' is not 'no scoliosis'. The model was trained on 2022->2026 gains; transport to later intervals is assumed. The frozen file has no baseline score, so 'better than annotation depth' is a secondary comparison only.

#### CG-IMPC (registered)
- **Source.** frozen by the follow-up session (CG Part 2, design 2026-11-30T06:23:41Z); row Part 2; files: CG_preregistration_v1.md, CG_preregistration.md, cg_impc_r25_xray_genes.csv, genomewide_specificity.parquet, genomewide_covariates.parquet, harmonized_gene_sets.parquet
- **Claim.** Among mouse genes first X-rayed by IMPC after release 25.0, the limb chondrocyte specificity score of the human orthologue predicts a significant IMPC call in the abnormal-spine-curvature branch (MP:0004174).
- **Predicted direction.** odds ratio per SD of limb_z_chondrocyte > 1
- **Model level.** empirical gene-level prediction (frozen predictor values)
- **Data that will score it.** IMPC data release > 25.0 at https://ftp.ebi.ac.uk/pub/databases/impc/all-data-releases/release-<N>/results/: procedureCompletenessAndPhenotypeHits.csv.gz and genotype-phenotype-assertions-ALL.csv.gz; orthology from MGI HMD_HumanPhenotype.rpt current on the scoring day.
- **How a new release or report is recognised.** Directory release-<N> with N numerically greater than 25.0 whose results/README.md is dated on or after 2026-12-02; release 25.0 files are dated 2026-11-13.
- **Reference state.** Frozen: the 5,846 MGI gene IDs with a successful X-ray procedure in release 25.0 (cg_impc_r25_xray_genes.csv).
- **Unit / analysis set.** human gene with a one-to-one mouse orthologue (HMD_HumanPhenotype.rpt; Entrez and MGI IDs each with exactly one partner, the kit rule) whose MGI ID is NOT in the frozen list and has a successful procedure whose name starts with 'X-ray' (case-insensitive) in the new release; protein-coding (locus_group 'protein-coding gene'), on neither Latypova list (in_A and in_S false), with a non-missing limb_z_chondrocyte and complete M0 covariates
- **Statistic.** y = 1 if the MGI gene has a row in genotype-phenotype-assertions with an MP term in the frozen MP:0004174 set (6 terms, MP releases/2026-11-18), any procedure (CG text). Firth logistic regression y ~ z(limb_z_chondrocyte) + z(log10 cds_length) + z(log10(1 + pubmed_count)) + z(gtex_tau) + z(LOEUF) (z within the analysis set; kit/M0 design). Odds ratio per SD with profile-penalized 95% interval; penalized likelihood-ratio test; one-sided p = p_two/2 if OR > 1 else 1 - p_two/2.
- **Scorer rule type and fixed parameters.** `release_firth_cg` {"min_events": 20, "mp_terms": ["MP:0000069", "MP:0000160", "MP:0000161", "MP:0000162", "MP:0004174", "MP:0031253"]}
- **Sidedness, alpha.** one-sided (OR > 1), 0.05
- **Minimum counts.** >= 20 events (CG text); no minimum on non-events beyond the model being estimable
- **Look schedule.** As frozen: scored once on the first IMPC release after 25.0. M29 ADDENDUM (not in the CG text, declared as a deviation): if that release gives < 20 events, the cumulative set of genes newly X-rayed after 25.0 is re-counted (events only, no predictor read) at each later release, and the first release with >= 20 events is scored once.
- **Confirmed.** assessable and one-sided p < 0.05 with OR > 1
- **Refuted.** assessable and one-sided p >= 0.05
- **Not assessable.** fewer than 20 events in every IMPC release up to 2031-12-31; or the files lack the columns Gene Accession Id / Procedure Name: Successful / marker_accession_id / mp_term_id
- **Secondary (not deciding).** Reported, not deciding: calls restricted to X-ray procedures (M17 definition); MP:0004174 closure in the MP release current at scoring if it differs from the frozen 6 terms; the result on the first release alone when the cumulative rule is used.
- **Scoring window.** 2026-12-02 to 2031-12-31
- **Outcome data at the freeze.** not released at the freeze (release 25.0 is the latest; see release_status json)
- **Caveats.** Stopping rule R2: this is the only remaining test of the skeletal-lineage lead and the only place where the chondrocyte score meets an outcome. Its design breached the letter of the design-before-merge rule (score merged to count missing values before saving; disclosed in the v2 correction). The chondrocyte and osteoblast scores are correlated (0.62); a positive result speaks for skeletal-lineage specificity, not chondrocytes alone.

#### M17-IMPC (registered)
- **Source.** new forward prediction written by M29 (implied by the M17 design, secondary S3); row S3 (IMPC X-ray label; not assessable in release 25.0: 2/90 vs 3/80); files: harmonized_gene_sets.parquet, gene_covariates.parquet, cg_impc_r25_xray_genes.csv
- **Claim.** Among AMC genes whose mouse orthologues are X-rayed by IMPC for the first time after release 25.0, intersection (AMC and scoliosis) genes receive an X-ray spine-curvature call more often than AMC-only genes.
- **Predicted direction.** odds ratio of intersection membership for the IMPC X-ray spine label > 1 (intersection higher)
- **Model level.** empirical gene-level prediction (frozen partition and M0 covariates)
- **Data that will score it.** IMPC data release > 25.0 (same files as CG-IMPC); mouse orthology from MGI HGNC_AllianceHomology.rpt current on the scoring day (M17 rule: all orthologues, logical OR).
- **How a new release or report is recognised.** as CG-IMPC
- **Reference state.** Frozen r25 X-ray list (5,846 MGI IDs). A human gene counts as newly X-rayed if at least one orthologue has a successful X-ray procedure in the scoring release and no orthologue is in the frozen list.
- **Unit / analysis set.** AMC gene (in_A of the frozen harmonized_gene_sets.parquet, M0 primary partition: amc_sc_intersection vs amc_only) that is newly X-rayed, with complete M0 covariates (amc_sc.m0.design on the frozen gene_covariates.parquet, z-scored within the analysis set)
- **Statistic.** x = 1 if any orthologue has a genotype-phenotype-assertions row with a procedure name starting with 'X-ray' and an MP term in the frozen 6-term MP:0004174 set (M17 section 1.5). Firth logistic regression of intersection membership (1) vs AMC-only (0) on x + the four M0 covariates (M17 primary model); odds ratio with profile-penalized 95% interval; one-sided p = p_two/2 if OR > 1 else 1 - p_two/2. Reported with and without the covariates (rule 6).
- **Scorer rule type and fixed parameters.** `release_firth_m17` {"min_per_partition": 15, "min_x0": 10, "min_x1": 5, "mp_terms": ["MP:0000069", "MP:0000160", "MP:0000161", "MP:0000162", "MP:0004174", "MP:0031253"]}
- **Sidedness, alpha.** one-sided (OR > 1), 0.05
- **Minimum counts.** >= 5 genes with x = 1, >= 10 with x = 0, >= 15 genes in each partition (lower than M17's 10/10/30 because the forward set is bounded by the at most 270 AMC genes (441 - 171) not X-rayed in 25.0)
- **Look schedule.** Event-driven, cumulative over releases after 25.0. At each release the numbers of x = 1 genes (without partition) and of genes per partition (without x) are counted; the first release meeting all three minima is scored once.
- **Confirmed.** assessable and one-sided p < 0.05 with OR > 1 (covariate-adjusted model)
- **Refuted.** assessable and one-sided p >= 0.05
- **Not assessable.** minima not met at any IMPC release up to 2031-12-31
- **Secondary (not deciding).** Reported, not deciding: unadjusted Firth model; one-sided Fisher exact test of the 2 x 2 table.
- **Scoring window.** 2026-12-02 to 2031-12-31
- **Outcome data at the freeze.** not released at the freeze
- **Caveats.** Expected to remain not assessable for several releases: in release 25.0, 5 of 171 X-rayed AMC genes had a call (2.9%), so >= 5 calls need roughly 170 newly X-rayed AMC genes. AMC-only means 'not on the 2021 scoliosis list'; a missing scoliosis annotation is predictable from a gene's phenotype profile, so AMC-only genes are not known negatives.

#### M26-REPL (registered)
- **Source.** new forward prediction written by M29 (implied by the M26 design and its post hoc calibration); row primary test and post hoc phenotype calibration; files: harmonized_gene_sets.parquet, genomewide_covariates.parquet
- **Claim.** In an exome or genome sequencing cohort without UK Biobank participants, AMC genes have higher signed pLoF burden z-scores for scoliosis than genes of no Latypova list matched on CDS length and LOEUF, beyond the shift seen for unrelated diagnoses in the same resource.
- **Predicted direction.** theta > 0.5 and above the calibration distribution
- **Model level.** empirical gene-set prediction
- **Data that will score it.** Gene-level burden summary statistics (per gene: Ensembl ID, burden p-value, signed burden effect) for a pLoF-only mask and a scoliosis phenotype (ICD-10 M41 or clinically ascertained idiopathic scoliosis case-control) from a sequencing cohort without UK Biobank participants; candidate controlled-access cohorts are listed by step M30 (not verified here). Excluded: Genebass, AstraZeneca PheWAS and any other UK Biobank-derived resource; FinnGen R12 and earlier (array-imputed, thresholded, and partly looked up in M26).
- **How a new release or report is recognised.** Gene-level statistics first computed or released on or after 2026-12-02 (date of the summary release, or of the analysis in an approved environment).
- **Reference state.** none (no scoliosis burden statistics of a non-UK-Biobank cohort were seen by the project)
- **Unit / analysis set.** gene with a statistic, joined by unversioned Ensembl ID to gnomAD v2.1.1 cds_length and LOEUF (frozen genomewide_covariates.parquet); AMC = in_A; comparison = genes on no Latypova list (scoliosis-only genes excluded)
- **Statistic.** Signed burden z = sign(beta) * Phi^-1(1 - p/2) (p clipped to [1e-300, 1 - 1e-16]). Nested cells on the analysis set: 10 rank bins of log10 CDS length, 5 of LOEUF within each (ties by Ensembl ID); cells without both groups dropped. Van Elteren stratified Wilcoxon test, one-sided (AMC higher), normal approximation with tie correction; theta = stratified probability of superiority; 95% stratified bootstrap interval (2,000, seed 42). Calibration (C-a) if the resource holds >= 20 other phenotypes: the identical statistic for the 40 phenotypes nearest in log case count (all if 20-39), excluding ICD-10 M40, M41, M43, Q67.5, Q76 and self-reported spine curvature, ties by record ID; empirical p = (1 + #{theta_ctrl >= theta}) / (n_ctrl + 1). (C-b) otherwise, with individual-level data under approved access: 1,000 case-control label permutations within the cohort's strata, gene-level burden recomputed with the cohort's own test; empirical p = (1 + #{theta_perm >= theta}) / 1,001.
- **Scorer rule type and fixed parameters.** `van_elteren_calibrated` {"max_ctrl": 40, "min_amc": 200, "min_cases": 1000, "min_ctrl": 20, "min_universe": 5000, "n_boot": 2000, "n_len_bins": 10, "n_loeuf_bins": 5, "seed": 42}
- **Sidedness, alpha.** one-sided (theta > 0.5), 0.05
- **Minimum counts.** >= 1,000 scoliosis cases, >= 5,000 genes in the analysis set, >= 200 AMC genes, >= 20 calibration records or 1,000 permutations
- **Look schedule.** first qualifying dataset is scored once; later qualifying datasets are reported as additional
- **Confirmed.** raw one-sided p < 0.05 and theta > 0.5 and calibrated empirical p < 0.05
- **Refuted.** assessable and not confirmed
- **Not assessable.** no qualifying dataset by 2031-12-31; minima not met; or no calibration (C-a or C-b) possible. Cohorts with 300-999 cases may be reported as labelled low-powered context, never as the scored test.
- **Secondary (not deciding).** Reported, not deciding: intersection vs AMC-only (Firth, four M0 covariates, with and without), missense mask, synonymous negative-control mask, scoliosis-only genes kept among comparison genes.
- **Scoring window.** 2026-12-02 to 2031-12-31
- **Outcome data at the freeze.** no qualifying gene-level statistics exist publicly at the freeze; candidate cohorts exist under controlled access (rule R4: not requested, downloaded or processed here)
- **Caveats.** M26's raw p was anti-conservative (37 of 40 unrelated diagnoses had theta > 0.5), hence the calibration requirement. Burden signs depend on carrier counts; a cohort with few cases has mostly negative estimates for rare genes.

#### M19-P1 (registered)
- **Source.** frozen in results/m19/predictions.csv (step M19); row P1; files: m19_predictions.csv
- **Claim.** At equal final muscle force inside the corridor, a faster force onset gives more spinal curves (critical rise time).
- **Predicted direction.** curve incidence decreases with longer force rise time
- **Model level.** dimensionless model prediction; rod parameters are assumptions, not fitted to data
- **Data that will score it.** First peer-reviewed article or public dataset with a publication date of record on or after 2026-12-02 that reports the named measurement with the per-unit values or counts the statistic needs. If several qualify, the earliest by publication date is the scored report; later reports are listed as additional and do not change the verdict.
- **How a new release or report is recognised.** Publication date of record (journal online date, or repository deposit date for datasets) on or after 2026-12-02; reports citing data collected and published earlier are not new.
- **Reference state.** none (post-freeze reports only)
- **Unit / analysis set.** animal (zebrafish or mouse line of the named class) with a hypercontractile allele, >= 2 onset-rate arms whose final force differs by <= 10%
- **Statistic.** Firth logistic regression of the curve call at a fixed stage on log(rise time); one-sided penalized LRT of the slope (H1: slope < 0)
- **Scorer rule type and fixed parameters.** `trend_logistic` {"direction": "negative", "min_events": 5, "min_groups": 2, "min_nonevents": 5, "min_per_group": 20}
- **Sidedness, alpha.** one-sided, 0.05
- **Minimum counts.** >= 2 arms, >= 20 animals per arm, >= 5 curved and >= 5 straight animals
- **Look schedule.** first qualifying report scored once
- **Confirmed.** confirmed if one-sided p < 0.05 in the predicted direction
- **Refuted.** assessable and one-sided p >= 0.05 (the prediction failed at the registered threshold)
- **Not assessable.** no qualifying report by 2031-12-31, or the minimum counts are not met
- **Secondary (not deciding).** none
- **Scoring window.** 2026-12-02 to 2031-12-31
- **Outcome data at the freeze.** no measurement of this design is known to the project (not searched systematically); post-freeze only
- **Caveats.** Model value reported next to the measurement for comparison only.

#### M19-P2 (registered)
- **Source.** frozen in results/m19/predictions.csv (step M19); row P2; files: m19_predictions.csv
- **Claim.** Curve incidence at fixed final force is non-monotone in onset time: lowest at intermediate rise times, higher for fast and for very slow onsets.
- **Predicted direction.** U-shape of curve incidence in log(rise time)
- **Model level.** dimensionless model prediction; rod parameters are assumptions, not fitted to data
- **Data that will score it.** First peer-reviewed article or public dataset with a publication date of record on or after 2026-12-02 that reports the named measurement with the per-unit values or counts the statistic needs. If several qualify, the earliest by publication date is the scored report; later reports are listed as additional and do not change the verdict.
- **How a new release or report is recognised.** Publication date of record (journal online date, or repository deposit date for datasets) on or after 2026-12-02; reports citing data collected and published earlier are not new.
- **Reference state.** none (post-freeze reports only)
- **Unit / analysis set.** animal (zebrafish or mouse line of the named class) as M19-P1 with >= 4 onset rates spanning a factor >= 30
- **Statistic.** Firth logistic regression on x = log(rise time) and x^2; two-slopes U test (Lind-Mehlum): slope at min(x) < 0 and slope at max(x) > 0, each one-sided Wald; p_U = larger of the two
- **Scorer rule type and fixed parameters.** `u_shape` {"min_events": 10, "min_groups": 4, "min_nonevents": 10, "min_per_group": 20, "min_span_factor": 30.0}
- **Sidedness, alpha.** one-sided, 0.05
- **Minimum counts.** >= 4 arms spanning a factor >= 30, >= 20 per arm, >= 10 curved and >= 10 straight
- **Look schedule.** first qualifying report scored once
- **Confirmed.** confirmed if p_U < 0.05
- **Refuted.** assessable and p_U >= 0.05
- **Not assessable.** no qualifying report by 2031-12-31, or the minimum counts are not met
- **Secondary (not deciding).** none
- **Scoring window.** 2026-12-02 to 2031-12-31
- **Outcome data at the freeze.** no measurement of this design is known to the project (not searched systematically); post-freeze only
- **Caveats.** Model value reported next to the measurement for comparison only. The model's 2-week optimum is on its own gestational clock; only the shape is scored.

#### M19-P3 (registered)
- **Source.** frozen in results/m19/predictions.csv (step M19); row P3; files: m19_predictions.csv
- **Claim.** Slowing matrix (stiffness) maturation independently of force lengthens the onset time that is tolerated, so at the same onset rate more curves form.
- **Predicted direction.** odds of a curve higher with delayed matrix maturation than without, at the same onset rate
- **Model level.** dimensionless model prediction; rod parameters are assumptions, not fitted to data
- **Data that will score it.** First peer-reviewed article or public dataset with a publication date of record on or after 2026-12-02 that reports the named measurement with the per-unit values or counts the statistic needs. If several qualify, the earliest by publication date is the scored report; later reports are listed as additional and do not change the verdict.
- **How a new release or report is recognised.** Publication date of record (journal online date, or repository deposit date for datasets) on or after 2026-12-02; reports citing data collected and published earlier are not new.
- **Reference state.** none (post-freeze reports only)
- **Unit / analysis set.** animal (zebrafish or mouse line of the named class) in a factorial of matrix-maturation delay (e.g. lysyl-oxidase inhibition or ossification delay) x onset-rate arms
- **Statistic.** Cochran-Mantel-Haenszel test over onset-rate strata, one-sided (H1: common OR > 1), Mantel-Haenszel common odds ratio
- **Scorer rule type and fixed parameters.** `mh_stratified` {"min_events": 5, "min_per_group_in_stratum": 10}
- **Sidedness, alpha.** one-sided, 0.05
- **Minimum counts.** >= 1 stratum with >= 10 animals per group, >= 5 curved animals in total
- **Look schedule.** first qualifying report scored once
- **Confirmed.** confirmed if one-sided p < 0.05 in the predicted direction
- **Refuted.** assessable and one-sided p >= 0.05 (the prediction failed at the registered threshold)
- **Not assessable.** no qualifying report by 2031-12-31, or the minimum counts are not met
- **Secondary (not deciding).** ratio of fitted critical rise times against the ratio of maturation times (proportionality), reported only
- **Scoring window.** 2026-12-02 to 2031-12-31
- **Outcome data at the freeze.** no measurement of this design is known to the project (not searched systematically); post-freeze only
- **Caveats.** Model value reported next to the measurement for comparison only.

#### M19-P4 (registered)
- **Source.** frozen in results/m19/predictions.csv (step M19); row P4; files: m19_predictions.csv
- **Claim.** A curve that has tipped is a second stable state: normalising contractility late does not straighten the column.
- **Predicted direction.** most curves persist after late normalisation
- **Model level.** dimensionless model prediction; rod parameters are assumptions, not fitted to data
- **Data that will score it.** First peer-reviewed article or public dataset with a publication date of record on or after 2026-12-02 that reports the named measurement with the per-unit values or counts the statistic needs. If several qualify, the earliest by publication date is the scored report; later reports are listed as additional and do not change the verdict.
- **How a new release or report is recognised.** Publication date of record (journal online date, or repository deposit date for datasets) on or after 2026-12-02; reports citing data collected and published earlier are not new.
- **Reference state.** none (post-freeze reports only)
- **Unit / analysis set.** animal (zebrafish or mouse line of the named class) with a hypercontractile allele and a curve, treated by late normalisation of contractility
- **Statistic.** exact one-sided binomial test that the share of animals still curved at the study's last observation exceeds 0.5
- **Scorer rule type and fixed parameters.** `binomial_proportion` {"alternative": "greater", "min_n": 10, "p0": 0.5}
- **Sidedness, alpha.** one-sided, 0.05
- **Minimum counts.** >= 10 curved animals normalised
- **Look schedule.** first qualifying report scored once
- **Confirmed.** confirmed if one-sided p < 0.05 in the predicted direction
- **Refuted.** assessable and one-sided p >= 0.05 (the prediction failed at the registered threshold)
- **Not assessable.** no qualifying report by 2031-12-31, or the minimum counts are not met
- **Secondary (not deciding).** Vegf / Hif3a in vertebral tissue, reported only
- **Scoring window.** 2026-12-02 to 2031-12-31
- **Outcome data at the freeze.** no measurement of this design is known to the project (not searched systematically); post-freeze only
- **Caveats.** Model value reported next to the measurement for comparison only.

#### M19-P5 (registered)
- **Source.** frozen in results/m19/predictions.csv (step M19); row P5; files: m19_predictions.csv
- **Claim.** For the same total inhibitor dose, an early-window (front-loaded, tapering) schedule prevents curves better than constant dosing.
- **Predicted direction.** curve incidence lower with the early-window schedule than with constant dosing
- **Model level.** dimensionless model prediction; rod parameters are assumptions, not fitted to data
- **Data that will score it.** First peer-reviewed article or public dataset with a publication date of record on or after 2026-12-02 that reports the named measurement with the per-unit values or counts the statistic needs. If several qualify, the earliest by publication date is the scored report; later reports are listed as additional and do not change the verdict.
- **How a new release or report is recognised.** Publication date of record (journal online date, or repository deposit date for datasets) on or after 2026-12-02; reports citing data collected and published earlier are not new.
- **Reference state.** none (post-freeze reports only)
- **Unit / analysis set.** animal (zebrafish or mouse line of the named class) (MYH3-type) given a myosin inhibitor; total dose equal within 10% between arms
- **Statistic.** one-sided Fisher exact test (H1: incidence early < constant)
- **Scorer rule type and fixed parameters.** `two_group_fisher` {"higher_group": "constant", "lower_group": "early", "min_events": 5, "min_per_group": 20}
- **Sidedness, alpha.** one-sided, 0.05
- **Minimum counts.** >= 20 animals per arm, >= 5 curved in total
- **Look schedule.** first qualifying report scored once
- **Confirmed.** confirmed if one-sided p < 0.05 in the predicted direction
- **Refuted.** assessable and one-sided p >= 0.05 (the prediction failed at the registered threshold)
- **Not assessable.** no qualifying report by 2031-12-31, or the minimum counts are not met
- **Secondary (not deciding).** early vs late schedule with the same test; no-dose-in-week-1 detail not scored
- **Scoring window.** 2026-12-02 to 2031-12-31
- **Outcome data at the freeze.** no measurement of this design is known to the project (not searched systematically); post-freeze only
- **Caveats.** Model value reported next to the measurement for comparison only. Research hypothesis about an animal model; not treatment guidance.

#### M19-P6 (registered)
- **Source.** frozen in results/m19/predictions.csv (step M19); row P6; files: m19_predictions.csv
- **Claim.** Curve incidence around the minimal early dose is switch-like, not graded.
- **Predicted direction.** dose ratio between 90% and 10% incidence (D90/D10) below 4
- **Model level.** dimensionless model prediction; rod parameters are assumptions, not fitted to data
- **Data that will score it.** First peer-reviewed article or public dataset with a publication date of record on or after 2026-12-02 that reports the named measurement with the per-unit values or counts the statistic needs. If several qualify, the earliest by publication date is the scored report; later reports are listed as additional and do not change the verdict.
- **How a new release or report is recognised.** Publication date of record (journal online date, or repository deposit date for datasets) on or after 2026-12-02; reports citing data collected and published earlier are not new.
- **Reference state.** none (post-freeze reports only)
- **Unit / analysis set.** animal (zebrafish or mouse line of the named class) (MYH3-type), >= 4 dose levels of the early schedule
- **Statistic.** Firth logistic regression of the curve call on ln(dose); D90/D10 = exp(2 ln 9 / |b|); one-sided Wald test of H1: b < -2 ln 9 / ln 4 = -3.170
- **Scorer rule type and fixed parameters.** `logistic_slope_threshold` {"min_events": 10, "min_groups": 4, "min_nonevents": 10, "min_per_group": 20, "slope_threshold": -3.1699250014423126}
- **Sidedness, alpha.** one-sided, 0.05
- **Minimum counts.** >= 4 dose levels, >= 20 per level, >= 10 curved and >= 10 straight
- **Look schedule.** first qualifying report scored once
- **Confirmed.** confirmed if one-sided p < 0.05 in the predicted direction
- **Refuted.** assessable and one-sided p >= 0.05 (the prediction failed at the registered threshold)
- **Not assessable.** no qualifying report by 2031-12-31, or the minimum counts are not met
- **Secondary (not deciding).** none
- **Scoring window.** 2026-12-02 to 2031-12-31
- **Outcome data at the freeze.** no measurement of this design is known to the project (not searched systematically); post-freeze only
- **Caveats.** Model value reported next to the measurement for comparison only.

#### M19-P7 (registered)
- **Source.** frozen in results/m19/predictions.csv (step M19); row P7; files: m19_predictions.csv
- **Claim.** Within one gene's allelic series, scoliosis penetrance is U-shaped in contractile force: high for strong loss and strong gain, low near wild type.
- **Predicted direction.** U-shape of penetrance in log(force ratio to wild type)
- **Model level.** dimensionless model prediction; rod parameters are assumptions, not fitted to data (lumped amplitude model)
- **Data that will score it.** First peer-reviewed article or public dataset with a publication date of record on or after 2026-12-02 that reports the named measurement with the per-unit values or counts the statistic needs. If several qualify, the earliest by publication date is the scored report; later reports are listed as additional and do not change the verdict.
- **How a new release or report is recognised.** Publication date of record (journal online date, or repository deposit date for datasets) on or after 2026-12-02; reports citing data collected and published earlier are not new.
- **Reference state.** none (post-freeze reports only)
- **Unit / analysis set.** individual carrier with a per-allele measured contractile force (or residual neuromuscular activity) ratio to wild type and scoliosis status
- **Statistic.** Firth logistic regression on x = log(force ratio) and x^2; two-slopes U test as M19-P2
- **Scorer rule type and fixed parameters.** `u_shape` {"min_above": 2, "min_below": 2, "min_events": 10, "min_groups": 5, "min_n": 100, "min_nonevents": 10}
- **Sidedness, alpha.** one-sided, 0.05
- **Minimum counts.** >= 5 alleles (>= 2 below and >= 2 above wild-type force), >= 100 carriers, >= 10 with and >= 10 without scoliosis
- **Look schedule.** first qualifying report scored once
- **Confirmed.** confirmed if p_U < 0.05
- **Refuted.** assessable and p_U >= 0.05
- **Not assessable.** no qualifying report by 2031-12-31, or the minimum counts are not met
- **Secondary (not deciding).** none
- **Scoring window.** 2026-12-02 to 2031-12-31
- **Outcome data at the freeze.** measurements of this type may already exist in the published literature; they were not consulted to make the prediction and do not count (post-freeze reports only)
- **Caveats.** Model value reported next to the measurement for comparison only.

#### M19-P8 (registered)
- **Source.** frozen in results/m19/predictions.csv (step M19); row P8; files: m19_predictions.csv
- **Claim.** Slow, individual-level variability of force broadens penetrance more than fast fluctuations of the same variance.
- **Predicted direction.** curve status depends more on the slow component than on the fast component
- **Model level.** dimensionless model prediction; rod parameters are assumptions, not fitted to data
- **Data that will score it.** First peer-reviewed article or public dataset with a publication date of record on or after 2026-12-02 that reports the named measurement with the per-unit values or counts the statistic needs. If several qualify, the earliest by publication date is the scored report; later reports are listed as additional and do not change the verdict.
- **How a new release or report is recognised.** Publication date of record (journal online date, or repository deposit date for datasets) on or after 2026-12-02; reports citing data collected and published earlier are not new.
- **Reference state.** none (post-freeze reports only)
- **Unit / analysis set.** animal (zebrafish or mouse line of the named class) near the edge of its tolerated force range, >= 3 repeated force or movement measures per animal
- **Statistic.** Firth logistic regression of the curve call on z(|individual mean - group mean|) and z(within-individual SD); one-sided Wald test of H1: b_slow - b_fast > 0
- **Scorer rule type and fixed parameters.** `logistic_coef_difference` {"min_events": 10, "min_n": 50, "min_nonevents": 10}
- **Sidedness, alpha.** one-sided, 0.05
- **Minimum counts.** >= 50 animals with >= 3 measures, >= 10 curved and >= 10 straight
- **Look schedule.** first qualifying report scored once
- **Confirmed.** confirmed if one-sided p < 0.05 in the predicted direction
- **Refuted.** assessable and one-sided p >= 0.05 (the prediction failed at the registered threshold)
- **Not assessable.** no qualifying report by 2031-12-31, or the minimum counts are not met
- **Secondary (not deciding).** none
- **Scoring window.** 2026-12-02 to 2031-12-31
- **Outcome data at the freeze.** no measurement of this design is known to the project (not searched systematically); post-freeze only
- **Caveats.** Model value reported next to the measurement for comparison only.

#### M19-P9 (registered)
- **Source.** frozen in results/m19/predictions.csv (step M19); row P9; files: m19_predictions.csv
- **Claim.** Fluctuating left-right asymmetry produces curves only above a threshold: small unilateral perturbations at normal force give no excess, larger ones a rising incidence.
- **Predicted direction.** rising incidence with perturbation size, none at the smallest size
- **Model level.** dimensionless model prediction; rod parameters are assumptions, not fitted to data
- **Data that will score it.** First peer-reviewed article or public dataset with a publication date of record on or after 2026-12-02 that reports the named measurement with the per-unit values or counts the statistic needs. If several qualify, the earliest by publication date is the scored report; later reports are listed as additional and do not change the verdict.
- **How a new release or report is recognised.** Publication date of record (journal online date, or repository deposit date for datasets) on or after 2026-12-02; reports citing data collected and published earlier are not new.
- **Reference state.** none (post-freeze reports only)
- **Unit / analysis set.** animal (zebrafish or mouse line of the named class) with graded unilateral perturbation of paraspinal muscle activity at normal force (>= 3 sizes plus control)
- **Statistic.** (a) Firth logistic regression of the curve call on the size rank (control = 0), one-sided slope > 0; (b) smallest size vs control, one-sided Fisher exact test for excess
- **Scorer rule type and fixed parameters.** `threshold_response` {"min_events": 5, "min_levels": 3, "min_per_group": 20}
- **Sidedness, alpha.** one-sided, 0.05
- **Minimum counts.** >= 3 perturbation sizes plus control, >= 20 per group, >= 5 curved in total
- **Look schedule.** first qualifying report scored once
- **Confirmed.** confirmed if (a) p < 0.05 and (b) p >= 0.05
- **Refuted.** assessable and not confirmed
- **Not assessable.** no qualifying report by 2031-12-31, or the minimum counts are not met
- **Secondary (not deciding).** none
- **Scoring window.** 2026-12-02 to 2031-12-31
- **Outcome data at the freeze.** no measurement of this design is known to the project (not searched systematically); post-freeze only
- **Caveats.** Model value reported next to the measurement for comparison only.

#### M19-P10 (registered)
- **Source.** frozen in results/m19/predictions.csv (step M19); row P10; files: m19_predictions.csv
- **Claim.** Under force noise some columns straight at mid-development acquire a curve later (late onset).
- **Predicted direction.** late-onset curves exist among curved animals
- **Model level.** dimensionless model prediction; rod parameters are assumptions, not fitted to data
- **Data that will score it.** First peer-reviewed article or public dataset with a publication date of record on or after 2026-12-02 that reports the named measurement with the per-unit values or counts the statistic needs. If several qualify, the earliest by publication date is the scored report; later reports are listed as additional and do not change the verdict.
- **How a new release or report is recognised.** Publication date of record (journal online date, or repository deposit date for datasets) on or after 2026-12-02; reports citing data collected and published earlier are not new.
- **Reference state.** none (post-freeze reports only)
- **Unit / analysis set.** animal (zebrafish or mouse line of the named class) near the edge of its force range, spine imaged at a mid stage and a final stage
- **Statistic.** count of animals curved at the final stage that were straight at the mid stage
- **Scorer rule type and fixed parameters.** `existence_count` {"min_n": 30}
- **Sidedness, alpha.** one-sided, 0.05
- **Minimum counts.** >= 30 animals curved at the final stage with both images
- **Look schedule.** first qualifying report scored once
- **Confirmed.** confirmed if >= 1 late-onset animal among >= 30 curved animals
- **Refuted.** assessable and 0 late-onset animals
- **Not assessable.** no qualifying report by 2031-12-31, or the minimum counts are not met
- **Secondary (not deciding).** none
- **Scoring window.** 2026-12-02 to 2031-12-31
- **Outcome data at the freeze.** no measurement of this design is known to the project (not searched systematically); post-freeze only
- **Caveats.** Model value reported next to the measurement for comparison only.

#### M20-P1 (registered)
- **Source.** frozen in results/m20/predictions.csv (step M20); row P1; files: m20_predictions.csv
- **Claim.** Double curves without vertebral fusion are confined to hypotonic, low-support columns in the 3D postnatal rod.
- **Predicted direction.** double curves without fusion more frequent in hypotonic than in other patients with scoliosis
- **Model level.** dimensionless model prediction; rod parameters are assumptions, not fitted to data
- **Data that will score it.** First peer-reviewed article or public dataset with a publication date of record on or after 2026-12-02 that reports the named measurement with the per-unit values or counts the statistic needs. If several qualify, the earliest by publication date is the scored report; later reports are listed as additional and do not change the verdict.
- **How a new release or report is recognised.** Publication date of record (journal online date, or repository deposit date for datasets) on or after 2026-12-02; reports citing data collected and published earlier are not new.
- **Reference state.** none (post-freeze reports only)
- **Unit / analysis set.** patient with scoliosis at skeletal maturity in a genotyped AMC cohort, curve pattern, vertebral fusion and trunk tone recorded
- **Statistic.** one-sided Fisher exact test of the share of double curves (two opposite-sign coronal curves each >= 10 deg) without fusion, hypotonic vs normal or high tone
- **Scorer rule type and fixed parameters.** `two_group_fisher` {"higher_group": "hypotonic", "lower_group": "other", "min_events": 5, "min_per_group": 30}
- **Sidedness, alpha.** one-sided, 0.05
- **Minimum counts.** >= 30 patients per tone group, >= 5 double curves without fusion
- **Look schedule.** first qualifying report scored once
- **Confirmed.** confirmed if one-sided p < 0.05 in the predicted direction
- **Refuted.** assessable and one-sided p >= 0.05 (the prediction failed at the registered threshold)
- **Not assessable.** no qualifying report by 2031-12-31, or the minimum counts are not met
- **Secondary (not deciding).** none
- **Scoring window.** 2026-12-02 to 2031-12-31
- **Outcome data at the freeze.** measurements of this type may already exist in the published literature; they were not consulted to make the prediction and do not count (post-freeze reports only)
- **Caveats.** Model value reported next to the measurement for comparison only. The model value is a fraction of parameter space, not a population frequency; only the tone contrast is scored. Research information only.

#### M20-P2 (inventoried, not registrable)
- Source: frozen in results/m20/predictions.csv (step M20); row P2; files: m20_predictions.csv
- Model level: dimensionless model prediction; rod parameters are assumptions, not fitted to data
- Reason not registrable: verified mathematics of the linearised reflex loop; its measurable consequence needs k_min, a model quantity without a measurement protocol
- Verdict at any time: not assessable (not an empirical prediction)

#### M20-P3 (registered)
- **Source.** frozen in results/m20/predictions.csv (step M20); row P3; files: m20_predictions.csv
- **Claim.** The reflex loop becomes unstable more often the longer the proprioceptive delay relative to tissue relaxation.
- **Predicted direction.** postural instability more frequent with longer conduction delay
- **Model level.** dimensionless model prediction; rod parameters are assumptions, not fitted to data
- **Data that will score it.** First peer-reviewed article or public dataset with a publication date of record on or after 2026-12-02 that reports the named measurement with the per-unit values or counts the statistic needs. If several qualify, the earliest by publication date is the scored report; later reports are listed as additional and do not change the verdict.
- **How a new release or report is recognised.** Publication date of record (journal online date, or repository deposit date for datasets) on or after 2026-12-02; reports citing data collected and published earlier are not new.
- **Reference state.** none (post-freeze reports only)
- **Unit / analysis set.** individual with measured proprioceptive conduction latency (e.g. somatosensory evoked potential, z-scored for age and height) and assessed postural instability
- **Statistic.** Firth logistic regression of instability on latency z; one-sided penalized LRT (H1: slope > 0)
- **Scorer rule type and fixed parameters.** `trend_logistic` {"direction": "positive", "min_events": 10, "min_groups": 1, "min_nonevents": 10, "min_per_group": 50}
- **Sidedness, alpha.** one-sided, 0.05
- **Minimum counts.** >= 50 individuals, >= 10 with and >= 10 without instability
- **Look schedule.** first qualifying report scored once
- **Confirmed.** confirmed if one-sided p < 0.05 in the predicted direction
- **Refuted.** assessable and one-sided p >= 0.05 (the prediction failed at the registered threshold)
- **Not assessable.** no qualifying report by 2031-12-31, or the minimum counts are not met
- **Secondary (not deciding).** none
- **Scoring window.** 2026-12-02 to 2031-12-31
- **Outcome data at the freeze.** measurements of this type may already exist in the published literature; they were not consulted to make the prediction and do not count (post-freeze reports only)
- **Caveats.** Model value reported next to the measurement for comparison only.

#### M20-P4 (inventoried, not registrable)
- Source: frozen in results/m20/predictions.csv (step M20); row P4; files: m20_predictions.csv
- Model level: dimensionless model prediction; rod parameters are assumptions, not fitted to data
- Reason not registrable: true by construction of assumption A-clock (remodelling rates proportional to growth rate); a measurement would test the assumption, and progression during growth is established clinical knowledge
- Verdict at any time: not assessable (not an empirical prediction)

#### M20-P5 (registered)
- **Source.** frozen in results/m20/predictions.csv (step M20); row P5; files: m20_predictions.csv
- **Claim.** Axial rotation of coronal curves comes from geometric twist-bend coupling with the sagittal profile, so rotation per Cobb degree rises with sagittal curvature.
- **Predicted direction.** positive interaction of Cobb angle and sagittal curvature on apical vertebral rotation
- **Model level.** dimensionless model prediction; rod parameters are assumptions, not fitted to data (3D rod, geometric coupling only)
- **Data that will score it.** First peer-reviewed article or public dataset with a publication date of record on or after 2026-12-02 that reports the named measurement with the per-unit values or counts the statistic needs. If several qualify, the earliest by publication date is the scored report; later reports are listed as additional and do not change the verdict.
- **How a new release or report is recognised.** Publication date of record (journal online date, or repository deposit date for datasets) on or after 2026-12-02; reports citing data collected and published earlier are not new.
- **Reference state.** none (post-freeze reports only)
- **Unit / analysis set.** patient of a genotyped AMC cohort (Latypova AMC gene) with a 3D reconstruction, 10 <= Cobb < 90 deg
- **Statistic.** OLS of apical rotation (deg) on Cobb (deg), sagittal curvature (deg) and their product, HC3 errors; one-sided t test of the product term (H1: > 0)
- **Scorer rule type and fixed parameters.** `ols_interaction` {"min_n": 40}
- **Sidedness, alpha.** one-sided, 0.05
- **Minimum counts.** >= 40 patients
- **Look schedule.** first qualifying report scored once
- **Confirmed.** confirmed if one-sided p < 0.05 in the predicted direction
- **Refuted.** assessable and one-sided p >= 0.05 (the prediction failed at the registered threshold)
- **Not assessable.** no qualifying report by 2031-12-31, or the minimum counts are not met
- **Secondary (not deciding).** slope of rotation on Cobb with 95% interval, against the model value 0.150 deg/deg, described only
- **Scoring window.** 2026-12-02 to 2031-12-31
- **Outcome data at the freeze.** rotation-Cobb data exist for idiopathic scoliosis; for genotyped AMC cohorts none is known to the project; post-freeze AMC reports only
- **Caveats.** Model value reported next to the measurement for comparison only.

#### M20-P6 (registered)
- **Source.** frozen in results/m20/predictions.csv (step M20); row P6; files: m20_predictions.csv
- **Claim.** In the CHRNG-type course the column collapses (hypotonic curve) by mid-gestation.
- **Predicted direction.** most CHRNG-related fetuses show spinal curvature on ultrasound at 18-23 weeks
- **Model level.** dimensionless model prediction; rod parameters are assumptions, not fitted to data
- **Data that will score it.** First peer-reviewed article or public dataset with a publication date of record on or after 2026-12-02 that reports the named measurement with the per-unit values or counts the statistic needs. If several qualify, the earliest by publication date is the scored report; later reports are listed as additional and do not change the verdict.
- **How a new release or report is recognised.** Publication date of record (journal online date, or repository deposit date for datasets) on or after 2026-12-02; reports citing data collected and published earlier are not new.
- **Reference state.** none (post-freeze reports only)
- **Unit / analysis set.** fetus with biallelic pathogenic CHRNG variants and a spine assessment on ultrasound at 18+0 to 23+6 weeks
- **Statistic.** exact one-sided binomial test that the share with spinal curvature exceeds 0.5
- **Scorer rule type and fixed parameters.** `binomial_proportion` {"alternative": "greater", "min_n": 10, "p0": 0.5}
- **Sidedness, alpha.** one-sided, 0.05
- **Minimum counts.** >= 10 fetuses
- **Look schedule.** first qualifying report scored once
- **Confirmed.** confirmed if one-sided p < 0.05 in the predicted direction
- **Refuted.** assessable and one-sided p >= 0.05 (the prediction failed at the registered threshold)
- **Not assessable.** no qualifying report by 2031-12-31, or the minimum counts are not met
- **Secondary (not deciding).** none
- **Scoring window.** 2026-12-02 to 2031-12-31
- **Outcome data at the freeze.** measurements of this type may already exist in the published literature; they were not consulted to make the prediction and do not count (post-freeze reports only)
- **Caveats.** Model value reported next to the measurement for comparison only. The CHRNG class map (a_gamma = 0.2 before week 33) is an assumption; lethal and non-lethal forms are not separated by the model. Research information only.

#### M20-P7 (inventoried, not registrable)
- Source: frozen in results/m20/predictions.csv (step M20); row P7; files: m20_predictions.csv
- Model level: dimensionless model prediction; rod parameters are assumptions, not fitted to data
- Reason not registrable: model limitation made explicit: primary and fusion-locks variants are assumptions; a measurement would choose between assumptions, and the postnatal course of congenital curves with fusion is documented in existing literature
- Verdict at any time: not assessable (not an empirical prediction)

#### M20-P8 (registered)
- **Source.** frozen in results/m20/predictions.csv (step M20); row P8; files: m20_predictions.csv
- **Claim.** A ZC4H2-type loss of drive is homeostatic at term and progresses after birth.
- **Predicted direction.** scoliosis in ZC4H2-associated disease mostly of postnatal onset
- **Model level.** dimensionless model prediction; rod parameters are assumptions, not fitted to data
- **Data that will score it.** First peer-reviewed article or public dataset with a publication date of record on or after 2026-12-02 that reports the named measurement with the per-unit values or counts the statistic needs. If several qualify, the earliest by publication date is the scored report; later reports are listed as additional and do not change the verdict.
- **How a new release or report is recognised.** Publication date of record (journal online date, or repository deposit date for datasets) on or after 2026-12-02; reports citing data collected and published earlier are not new.
- **Reference state.** none (post-freeze reports only)
- **Unit / analysis set.** individual with ZC4H2-associated disease, scoliosis at last follow-up (age >= 10 y) and a documented spine status in the first year of life
- **Statistic.** exact one-sided binomial test that the share without scoliosis in the first year exceeds 0.5
- **Scorer rule type and fixed parameters.** `binomial_proportion` {"alternative": "greater", "min_n": 10, "p0": 0.5}
- **Sidedness, alpha.** one-sided, 0.05
- **Minimum counts.** >= 10 individuals
- **Look schedule.** first qualifying report scored once
- **Confirmed.** confirmed if one-sided p < 0.05 in the predicted direction
- **Refuted.** assessable and one-sided p >= 0.05 (the prediction failed at the registered threshold)
- **Not assessable.** no qualifying report by 2031-12-31, or the minimum counts are not met
- **Secondary (not deciding).** none
- **Scoring window.** 2026-12-02 to 2031-12-31
- **Outcome data at the freeze.** measurements of this type may already exist in the published literature; they were not consulted to make the prediction and do not count (post-freeze reports only)
- **Caveats.** Model value reported next to the measurement for comparison only. The ZC4H2 map (a_nmj = 0.4) is an assumption. Research information only.

#### M22-P1 (registered)
- **Source.** frozen in results/m22/predictions.csv (step M22); row P1; files: m22_predictions.csv
- **Claim.** At the central assumptions the measured kinetics of MYH3 p.R672C, p.R672H and p.T178I keep the column straight at term.
- **Predicted direction.** most carriers have no spinal curvature in the first year of life
- **Model level.** chain of a cross-bridge model fed with measured MYH3 kinetics and the dimensionless M4 rod model; rod parameters are assumptions, not fitted to data
- **Data that will score it.** First peer-reviewed article or public dataset with a publication date of record on or after 2026-12-02 that reports the named measurement with the per-unit values or counts the statistic needs. If several qualify, the earliest by publication date is the scored report; later reports are listed as additional and do not change the verdict.
- **How a new release or report is recognised.** Publication date of record (journal online date, or repository deposit date for datasets) on or after 2026-12-02; reports citing data collected and published earlier are not new.
- **Reference state.** none (post-freeze reports only)
- **Unit / analysis set.** carrier of MYH3 p.R672C, p.R672H or p.T178I with spinal imaging or a documented spine examination before age 1 year
- **Statistic.** exact one-sided binomial test that the share with spinal curvature is below 0.5
- **Scorer rule type and fixed parameters.** `binomial_proportion` {"alternative": "less", "min_n": 10, "p0": 0.5}
- **Sidedness, alpha.** one-sided, 0.05
- **Minimum counts.** >= 10 carriers
- **Look schedule.** first qualifying report scored once
- **Confirmed.** confirmed if one-sided p < 0.05 in the predicted direction
- **Refuted.** assessable and one-sided p >= 0.05 (the prediction failed at the registered threshold)
- **Not assessable.** no qualifying report by 2031-12-31, or the minimum counts are not met
- **Secondary (not deciding).** none
- **Scoring window.** 2026-12-02 to 2031-12-31
- **Outcome data at the freeze.** measurements of this type may already exist in the published literature; they were not consulted to make the prediction and do not count (post-freeze reports only) (e.g. the closed-access genotype-phenotype study PMID 25256237, never seen)
- **Caveats.** Model value reported next to the measurement for comparison only.

#### M22-P2 (registered)
- **Source.** frozen in results/m22/predictions.csv (step M22); row P2; files: m22_predictions.csv
- **Claim.** The M4 calibration value beta = 2 for the MYH3-type class is not reached: measured force of the substitutions stays below twice wild type.
- **Predicted direction.** isometric force ratio mutant / wild type < 2.0, per substitution
- **Model level.** chain of a cross-bridge model fed with measured MYH3 kinetics and the dimensionless M4 rod model; rod parameters are assumptions, not fitted to data
- **Data that will score it.** First peer-reviewed article or public dataset with a publication date of record on or after 2026-12-02 that reports the named measurement with the per-unit values or counts the statistic needs. If several qualify, the earliest by publication date is the scored report; later reports are listed as additional and do not change the verdict.
- **How a new release or report is recognised.** Publication date of record (journal online date, or repository deposit date for datasets) on or after 2026-12-02; reports citing data collected and published earlier are not new.
- **Reference state.** none (post-freeze reports only)
- **Unit / analysis set.** fetal-type (embryonic myosin) human myofibrils or myotubes carrying R672C, R672H or T178I; >= 3 independent preparations per genotype or a reported 95% interval
- **Statistic.** per substitution: reported isometric force (or specific force) ratio and its 95% interval against 2.0; item verdict = confirmed if every measured substitution is confirmed, refuted if any is refuted, else not assessable (inconclusive)
- **Scorer rule type and fixed parameters.** `interval_vs_threshold` {"labels": ["p.R672C", "p.R672H", "p.T178I"], "side": "below", "threshold": 2.0}
- **Sidedness, alpha.** interval rule, 0.05
- **Minimum counts.** >= 1 substitution measured with a 95% interval
- **Look schedule.** first qualifying report scored once
- **Confirmed.** the reported 95% interval lies entirely on the predicted side of the threshold
- **Refuted.** the reported 95% interval lies entirely on the other side of the threshold; an interval containing the threshold gives 'not assessable (inconclusive)'
- **Not assessable.** no qualifying report by 2031-12-31, or the minimum counts are not met
- **Secondary (not deciding).** none
- **Scoring window.** 2026-12-02 to 2031-12-31
- **Outcome data at the freeze.** adult-myofibril specific force exists for R672C (Racca 2015) and T178I (Bell 2021); excluded (pre-freeze, used by M22); fetal-type preparations post-freeze only
- **Caveats.** Model value reported next to the measurement for comparison only.

#### M22-P3 (inventoried, not registrable)
- Source: frozen in results/m22/predictions.csv (step M22); row P3; files: m22_predictions.csv
- Model level: chain of a cross-bridge model fed with measured MYH3 kinetics and the dimensionless M4 rod model; rod parameters are assumptions, not fitted to data
- Reason not registrable: sensitivity statement: a measurement of the attached fraction (F1w) or activation pattern provides a model input, not a test
- Verdict at any time: not assessable (not an empirical prediction)

#### M22-P4 (registered)
- **Source.** frozen in results/m22/predictions.csv (step M22); row P4; files: m22_predictions.csv
- **Claim.** Relaxation is slower for R672H and slightly faster for T178I than wild type (predicted half-relaxation time ratios x2.97 and x0.86).
- **Predicted direction.** half-relaxation time ratio mutant / wild type > 1 for R672H and < 1 for T178I
- **Model level.** chain of a cross-bridge model fed with measured MYH3 kinetics and the dimensionless M4 rod model; rod parameters are assumptions, not fitted to data
- **Data that will score it.** First peer-reviewed article or public dataset with a publication date of record on or after 2026-12-02 that reports the named measurement with the per-unit values or counts the statistic needs. If several qualify, the earliest by publication date is the scored report; later reports are listed as additional and do not change the verdict.
- **How a new release or report is recognised.** Publication date of record (journal online date, or repository deposit date for datasets) on or after 2026-12-02; reports citing data collected and published earlier are not new.
- **Reference state.** none (post-freeze reports only)
- **Unit / analysis set.** fetal-type myofibrils carrying R672H or T178I (R672C already measured; excluded)
- **Statistic.** per substitution: reported ratio and 95% interval against 1 (R672H above, T178I below); item verdict as M22-P2
- **Scorer rule type and fixed parameters.** `interval_vs_threshold` {"labels": ["p.R672H", "p.T178I"], "side_by_label": {"p.R672H": "above", "p.T178I": "below"}, "threshold": 1.0}
- **Sidedness, alpha.** interval rule, 0.05
- **Minimum counts.** >= 1 substitution measured with a 95% interval
- **Look schedule.** first qualifying report scored once
- **Confirmed.** the reported 95% interval lies entirely on the predicted side of the threshold
- **Refuted.** the reported 95% interval lies entirely on the other side of the threshold; an interval containing the threshold gives 'not assessable (inconclusive)'
- **Not assessable.** no qualifying report by 2031-12-31, or the minimum counts are not met
- **Secondary (not deciding).** none
- **Scoring window.** 2026-12-02 to 2031-12-31
- **Outcome data at the freeze.** no measurement of this design is known to the project (not searched systematically); post-freeze only
- **Caveats.** Model value reported next to the measurement for comparison only.

#### M22-P5 (inventoried, not registrable)
- Source: frozen in results/m22/predictions.csv (step M22); row P5; files: m22_predictions.csv
- Model level: chain of a cross-bridge model fed with measured MYH3 kinetics and the dimensionless M4 rod model; rod parameters are assumptions, not fitted to data
- Reason not registrable: consistency check on measurements that already exist (Racca 2015, Bell 2021), not a prediction
- Verdict at any time: not assessable (not an empirical prediction)

#### M22-P6 (registered)
- **Source.** frozen in results/m22/predictions.csv (step M22); row P6; files: m22_predictions.csv
- **Claim.** With the measured step-size reduction the force parameter of the Arg672 substitutions stays near or below wild type (beta 0.75-1.82), not a large gain.
- **Predicted direction.** isometric ensemble (or unitary) force ratio mutant / wild type < 1.82 for R672C and R672H
- **Model level.** chain of a cross-bridge model fed with measured MYH3 kinetics and the dimensionless M4 rod model; rod parameters are assumptions, not fitted to data
- **Data that will score it.** First peer-reviewed article or public dataset with a publication date of record on or after 2026-12-02 that reports the named measurement with the per-unit values or counts the statistic needs. If several qualify, the earliest by publication date is the scored report; later reports are listed as additional and do not change the verdict.
- **How a new release or report is recognised.** Publication date of record (journal online date, or repository deposit date for datasets) on or after 2026-12-02; reports citing data collected and published earlier are not new.
- **Reference state.** none (post-freeze reports only)
- **Unit / analysis set.** embryonic myosin carrying R672C or R672H: unitary force or isometric ensemble force with a 95% interval
- **Statistic.** per substitution: ratio and 95% interval against 1.82; item verdict as M22-P2
- **Scorer rule type and fixed parameters.** `interval_vs_threshold` {"labels": ["p.R672C", "p.R672H"], "side": "below", "threshold": 1.82}
- **Sidedness, alpha.** interval rule, 0.05
- **Minimum counts.** >= 1 substitution measured with a 95% interval
- **Look schedule.** first qualifying report scored once
- **Confirmed.** the reported 95% interval lies entirely on the predicted side of the threshold
- **Refuted.** the reported 95% interval lies entirely on the other side of the threshold; an interval containing the threshold gives 'not assessable (inconclusive)'
- **Not assessable.** no qualifying report by 2031-12-31, or the minimum counts are not met
- **Secondary (not deciding).** none
- **Scoring window.** 2026-12-02 to 2031-12-31
- **Outcome data at the freeze.** no measurement of this design is known to the project (not searched systematically); post-freeze only
- **Caveats.** Model value reported next to the measurement for comparison only.

#### M22-P7 (inventoried, not registrable)
- Source: frozen in results/m22/predictions.csv (step M22); row P7; files: m22_predictions.csv
- Model level: chain of a cross-bridge model fed with measured MYH3 kinetics and the dimensionless M4 rod model; rod parameters are assumptions, not fitted to data
- Reason not registrable: variance decomposition over assumed parameter ranges (a property of the assumptions)
- Verdict at any time: not assessable (not an empirical prediction)

#### M22-P8 (inventoried, not registrable)
- Source: frozen in results/m22/predictions.csv (step M22); row P8; files: m22_predictions.csv
- Model level: chain of a cross-bridge model fed with measured MYH3 kinetics and the dimensionless M4 rod model; rod parameters are assumptions, not fitted to data
- Reason not registrable: probabilities over assumed parameter ranges (a property of the assumptions)
- Verdict at any time: not assessable (not an empirical prediction)

#### M22-P9 (registered)
- **Source.** frozen in results/m22/predictions.csv (step M22); row P9; files: m22_predictions.csv
- **Claim.** ThermoMPNN predicts no destabilisation for R672C, R672H and T178I, so their reduced ATPase is not a folding defect.
- **Predicted direction.** thermal stability change (Tm mutant - wild type) above -2 deg C, per substitution
- **Model level.** chain of a cross-bridge model fed with measured MYH3 kinetics and the dimensionless M4 rod model; rod parameters are assumptions, not fitted to data
- **Data that will score it.** First peer-reviewed article or public dataset with a publication date of record on or after 2026-12-02 that reports the named measurement with the per-unit values or counts the statistic needs. If several qualify, the earliest by publication date is the scored report; later reports are listed as additional and do not change the verdict.
- **How a new release or report is recognised.** Publication date of record (journal online date, or repository deposit date for datasets) on or after 2026-12-02; reports citing data collected and published earlier are not new.
- **Reference state.** none (post-freeze reports only)
- **Unit / analysis set.** purified motor domains (or full heads) of embryonic myosin carrying R672C, R672H or T178I, Tm with a 95% interval
- **Statistic.** per substitution: delta Tm and 95% interval against -2 deg C (equivalence margin fixed here); item verdict as M22-P2
- **Scorer rule type and fixed parameters.** `interval_vs_threshold` {"labels": ["p.R672C", "p.R672H", "p.T178I"], "side": "above", "threshold": -2.0}
- **Sidedness, alpha.** interval rule, 0.05
- **Minimum counts.** >= 1 substitution measured with a 95% interval
- **Look schedule.** first qualifying report scored once
- **Confirmed.** the reported 95% interval lies entirely on the predicted side of the threshold
- **Refuted.** the reported 95% interval lies entirely on the other side of the threshold; an interval containing the threshold gives 'not assessable (inconclusive)'
- **Not assessable.** no qualifying report by 2031-12-31, or the minimum counts are not met
- **Secondary (not deciding).** none
- **Scoring window.** 2026-12-02 to 2031-12-31
- **Outcome data at the freeze.** no measurement of this design is known to the project (not searched systematically); post-freeze only
- **Caveats.** Model value reported next to the measurement for comparison only.

#### M22-P10 (inventoried, not registrable)
- Source: frozen in results/m22/predictions.csv (step M22); row P10; files: m22_predictions.csv
- Model level: chain of a cross-bridge model fed with measured MYH3 kinetics and the dimensionless M4 rod model; rod parameters are assumptions, not fitted to data
- Reason not registrable: beta <= 1 by construction of assumption M-A (loss by instability only)
- Verdict at any time: not assessable (not an empirical prediction)

#### M22-P11 (inventoried, not registrable)
- Source: frozen in results/m22/predictions.csv (step M22); row P11; files: m22_predictions.csv
- Model level: chain of a cross-bridge model fed with measured MYH3 kinetics and the dimensionless M4 rod model; rod parameters are assumptions, not fitted to data
- Reason not registrable: scale comparison (seconds against weeks); its premise, a developmental onset over weeks, is established knowledge
- Verdict at any time: not assessable (not an empirical prediction)

#### M22-P12 (registered)
- **Source.** frozen in results/m22/predictions.csv (step M22); row P12; files: m22_predictions.csv
- **Claim.** In the 3D postnatal reflex-controlled rod the central predictions for the modelled MYH3 substitutions stay straight to age 20 years.
- **Predicted direction.** most adult carriers have no scoliosis
- **Model level.** chain of a cross-bridge model fed with measured MYH3 kinetics and the dimensionless M4 rod model; rod parameters are assumptions, not fitted to data
- **Data that will score it.** First peer-reviewed article or public dataset with a publication date of record on or after 2026-12-02 that reports the named measurement with the per-unit values or counts the statistic needs. If several qualify, the earliest by publication date is the scored report; later reports are listed as additional and do not change the verdict.
- **How a new release or report is recognised.** Publication date of record (journal online date, or repository deposit date for datasets) on or after 2026-12-02; reports citing data collected and published earlier are not new.
- **Reference state.** none (post-freeze reports only)
- **Unit / analysis set.** carrier of MYH3 p.R672C, p.R672H, p.T178I, p.Y583S or p.F437I with spinal imaging or clinical spine examination at age >= 18 years
- **Statistic.** exact one-sided binomial test that the share with scoliosis (Cobb >= 10 deg or clinical diagnosis) is below 0.5
- **Scorer rule type and fixed parameters.** `binomial_proportion` {"alternative": "less", "min_n": 10, "p0": 0.5}
- **Sidedness, alpha.** one-sided, 0.05
- **Minimum counts.** >= 10 carriers
- **Look schedule.** first qualifying report scored once
- **Confirmed.** confirmed if one-sided p < 0.05 in the predicted direction
- **Refuted.** assessable and one-sided p >= 0.05 (the prediction failed at the registered threshold)
- **Not assessable.** no qualifying report by 2031-12-31, or the minimum counts are not met
- **Secondary (not deciding).** none
- **Scoring window.** 2026-12-02 to 2031-12-31
- **Outcome data at the freeze.** measurements of this type may already exist in the published literature; they were not consulted to make the prediction and do not count (post-freeze reports only)
- **Caveats.** Model value reported next to the measurement for comparison only.

#### M22-P13 (inventoried, not registrable)
- Source: frozen in results/m22/predictions.csv (step M22); row P13; files: m22_predictions.csv
- Model level: chain of a cross-bridge model fed with measured MYH3 kinetics and the dimensionless M4 rod model; rod parameters are assumptions, not fitted to data
- Reason not registrable: validation attempt whose named source (PMID 25256237) already exists; not prospective
- Verdict at any time: not assessable (not an empirical prediction)

#### M22-P14 (inventoried, not registrable)
- Source: frozen in results/m22/predictions.csv (step M22); row P14; files: m22_predictions.csv
- Model level: chain of a cross-bridge model fed with measured MYH3 kinetics and the dimensionless M4 rod model; rod parameters are assumptions, not fitted to data
- Reason not registrable: scope statement (TNNI2 and other hubs not modelled)
- Verdict at any time: not assessable (not an empirical prediction)


---

## 1. Execution log (UTC, 2026-12-01; everything below was written after section 0 was saved)

- Before 05:04 Post-M28 repository archive (artifact version dfdd6a92) extracted to my working folder `m29w/amc-sc-mechanogenomics/`
  (201 MB). Free disk 10.1 GB at the start.
- Kit members needed for the frozen covariate table and the kit's loader rules: the extraction command was held by the
  platform safety check; I asked the user once (ask_user), the user approved, and the command ran unchanged. Extracted
  to `m29w/kit_extract/` (outside the repository): `kit/amc_kit.py`, `kit/README_KIT.md`,
  `kit/tables/genomewide_covariates.parquet`.
- 05:10:53 Design (section 0) time-stamped and saved as an artifact (CHANGELOG_m29.md, version 2292384d) before any
  probe, copy or hash.
- 05:11:58 and 05:12:14 Listing probes (section 2), cached through `amc_sc.fetch`.
- Byte copies of 10 artifact-sourced files to `data/external/registration/` with `SOURCES.csv`; every SHA-256 equals
  the artifact store's checksum of that version.
- Provenance (project artifact store): version histories of the follow-up artifacts; SHA-256 of `results/m*/predictions.csv`
  in every version of the M19, M20 and M22 track bundles and of the repository archive; SHA-256 of the two gene tables in
  the repository-archive versions. Written to `data/processed/m29_artifact_provenance.json`.
- Cache part 3: only the member `data/raw/external/impc/procedureCompletenessAndPhenotypeHits.csv.gz` (26,038,347 bytes,
  SHA-256 equal to its MANIFEST entry) was extracted, for the definition check; free disk 6.68 GB at that time (above the
  6 GB line; nothing was downloaded afterwards).
- Definition check (iv) did not reproduce the frozen list with the M17 rule (section 3.4); resolved by deviation D2.
- Scorer and tests written. A command that edited the SYNTHETIC test fixture and ran the gate was held by the safety
  check; asked once, approved, run unchanged: 35 tests, 1 failure (a defect of the test: it banned the word 'osteoblast'
  in the runner, whose REGISTRATION text names the score; rewritten to check that the runner never loads the
  specificity table or a `limb_z_*` column). Registered secondary analyses that the first scorer did not compute were
  then implemented (D7); the edit that extended the tests for them was held, asked once, approved, run unchanged.
- Gate: 35 tests, 0 failures, 0 errors, 0 skipped (2026-12-01T07:06:25+00:00).

## 2. Network probes (each source once; listing only; no release file downloaded)

| UTC | URL | Result | Bytes | SHA-256 |
|---|---|---|---|---|
| 2026-12-01T05:11:58+00:00 | https://ftp.ebi.ac.uk/pub/databases/impc/all-data-releases/ | ok | 9,781 | `f91db506a999d6a5008721f5f1c61fd371230a381efdffcef4c33434fa001ef8` |
| 2026-12-01T05:12:14+00:00 | https://api.github.com/repos/obophenotype/human-phenotype-ontology/releases?per_page=20 | ok | 1,208,630 | `11ae1f227e2ac728e93e3400a232dbd675af44b28706d9a49647da3d46192e79` |

Readings (from `results/m29/release_status_at_registration.json`): IMPC latest = release-25.0 (directory listing
2026-11-27 16:56; `latest` points to the same date); HPO latest = v2026-09-01 (published 2026-09-03T06:08:39Z); no HPO release after
v2026-09-01. Reference releases R0: HPO v2026-09-01, IMPC release-25.0.

## 3. Results (read back from `results/m29/`)

### 3.1 Inventory
36 items, 25 registered: 4 scored on releases or new cohorts (D-HPO-FWD, CG-IMPC, M17-IMPC, M26-REPL) and
21 model rows (M19 10, M20 5, M22 6); 11 model rows inventoried as not registrable: M20-P2, M20-P4, M20-P7, M22-P3, M22-P5, M22-P7, M22-P8, M22-P10, M22-P11, M22-P13, M22-P14.
M15: no registrable prediction (section 0.4).

### 3.2 Frozen times (file level; `registration_manifest.csv`, 51 rows)
| File | Frozen (UTC) | Basis |
|---|---|---|
| gp_forward_predictions_2026.csv | 2026-11-30T05:11:47.091Z | creation of artifact version 6182ecc0-d854-40b6-a980-d5b6ee6c2ff8 (gp_forward_predictions_2026.csv v1) |
| CG_preregistration_v1.md | 2026-11-30T06:23:45.972Z | creation of artifact version 130c273a-a0b5-4c0f-9fe1-7929ce051d73 (CG_preregistration.md v1) |
| CG_preregistration.md | 2026-11-30T06:36:34.276Z | creation of artifact version 62687d77-626a-48be-8689-555a11dda4d1 (CG_preregistration.md v2) |
| cg_impc_r25_xray_genes.csv | 2026-11-30T06:23:45.958Z | creation of artifact version eb9920cd-ab17-4628-b1f6-7e2f23ab97be (cg_impc_r25_xray_genes.csv v1) |
| r25_xray_done_case_insensitive.csv | 2026-12-01T05:34:59Z | derived by M29 build() from the release-25.0 procedure-completeness file (M17 cache); content fixed by release 25.0 |
| genomewide_specificity.parquet | 2026-11-30T02:32:08.513Z | creation of artifact version 65ce2548-8ac6-4e0c-80d9-d746cf0088f2 (genomewide_specificity.parquet v1) |
| genomewide_covariates.parquet | 2026-11-30T04:30:15.535Z | creation of artifact version 0ace81e7-6ecb-4abd-84fa-4c19aab939d8 (amc_sc_analysis_kit.tar.gz::kit/tables/genomewide_covariates.parquet v1); upper bound (the kit was built from earlier pipeline tables) |
| harmonized_gene_sets.parquet | 2026-11-29T15:08:41.777Z | earliest byte-identical member: repository archive version 102b61fa-39d4-4f59-984b-b79bab356135 (v1) |
| gene_covariates.parquet | 2026-11-29T15:08:41.777Z | earliest byte-identical member: repository archive version 102b61fa-39d4-4f59-984b-b79bab356135 (v1) |
| m19_predictions.csv | 2026-11-30T17:55:27.405Z | earliest byte-identical member: m19_track_bundle.tar.gz version 75315c4e-1b7d-4430-9a94-40b41ddac963 (v1); step design 2026-11-30T14:09:15Z |
| m20_predictions.csv | 2026-11-30T16:53:31.855Z | earliest byte-identical member: m20_track_bundle.tar.gz version 3ab3792b-12d3-40b1-99ab-bf51d97073cc (v1); step design 2026-11-30T13:49:15Z |
| m22_predictions.csv | 2026-11-30T21:17:35.003Z | earliest byte-identical member: m22_track_bundle.tar.gz version fe909782-1d41-4a40-858b-7c0b3c6a1a07 (v1); step design 2026-11-30T18:09:19Z |
| gp_preregistration.md | 2026-11-30T04:49:11.426Z | creation of artifact version b63c2f5e-fcb3-45fb-ae83-c3c30923b19e (gp_preregistration.md v1) |
| gp_results.md | 2026-11-30T05:11:47.202Z | creation of artifact version f096bb9c-7b43-4b2b-98b2-a191c66d93f1 (gp_results.md v1) |
| CG_results.md | 2026-11-30T07:18:27.125Z | creation of artifact version 0d592409-dc5b-43eb-a57b-ab63b266c772 (CG_results.md v3) |
| HIGH_NOVELTY_TRACKS_SUMMARY.md | 2026-11-30T06:36:34.270Z | creation of artifact version 16bf311f-0d01-4425-9f6b-a650443cecfe (HIGH_NOVELTY_TRACKS_SUMMARY.md v2) |
| SOURCES.csv | 2026-12-01T05:10:53Z | written by M29 |

### 3.3 Definition checks (`results/m29/definition_checks.json`)
- 10 of 10 copies byte-identical to their artifact versions.
- Kit `genomewide_covariates.parquet` against the M0 table for the 441 AMC genes: cds_length, LOEUF, pubmed_count and
  gtex_tau equal (or both missing) for 441 of 441 each.
- Release-25.0 X-ray list: the M17 rule (procedure name starting with 'X-ray' in any spelling) gives 6,012 MGI genes;
  the frozen CG list holds 5,846, all contained; the exact-name rule ('X-ray') gives 5,846 and reproduces the
  frozen list exactly. The 166 further genes have only 'X-Ray' or 'X-Ray (GMC)'. Resolution: deviation D2.

### 3.4 Package
`results/m29/m29_registration_package.tar.gz`: 3,405,729 bytes, SHA-256 `b1cf1d1a0e9c4cfcb1984bcbc39b3e8d8ddbefb1bf8c9f393f28978211aaf2f2`, 23 members
(`package_contents.csv`): REGISTRATION.md, registration_manifest.csv, scoring_rules.csv, release_status and
definition-check records, `scripts/score_registered.py`, `predictions/` (7 files), `frozen_inputs/` (5 tables),
`supporting/` (5 documents). Deterministic archive (mtime 0, sorted names, gzip mtime 0); a second `run()` reproduces all
9 files of `results/m29/` byte-identically (test). The scorer runs from an extracted package without the repository
(checked once in a scratch folder: `--list` shows 36 items; a SYNTHETIC M19-P5 input returns a verdict).

## 4. Deviations (declared)

- D1. Post-design parameter clarifications, before any data existed: `min_measures = 3` (M19-P8) and
  `x1_range = [10, 90]` (M20-P5) added to the parameter dictionaries; both values are in the logged rule text.
- D2. Release-25.0 exclusion list (post-design change of a rule, before any outcome data exist). Section 0.6 said a
  failed definition check would leave the rule text unchanged. It was changed because the logged CG-IMPC and M17-IMPC
  rules ('not in the frozen list') would have admitted 166 genes whose release-25.0 X-ray data exist into prospective
  universes. Now a gene is 'new' only if it is in neither release-25.0 list (the frozen 5,846 exact-name list and the
  6,012 any-spelling list, `data/processed/m29_r25_xray_done_case_insensitive.csv`). The change removes genes only; the
  CG-literal exact-name universe (with the same exclusions) is a registered secondary.
- D3. CG Part 2 is frozen text of the follow-up session; M29 adds, as declared addenda: cumulative re-counting at later
  IMPC releases when the first release after 25.0 has fewer than 20 events; one-to-one orthology by the kit rule
  (HMD_HumanPhenotype.rpt, the CG text names no source); 'in the limb atlas' read as a non-missing chondrocyte score;
  outcome calls from any procedure (CG text), X-ray only as a secondary.
- D4. M17-IMPC minimum counts (5 labelled, 10 unlabelled, 15 per partition) are lower than M17's (10/10/30), because at
  most 270 AMC genes can be newly X-rayed; it is still expected to stay not assessable for several releases.
- D5. M26-REPL: M26's phenotype calibration was post hoc in M26 and is now part of the registered rule; the excluded
  spine codes are extended beyond M26's four fields (Q67.5, self-reported spine curvature); a permutation calibration
  (C-b) is newly defined for case-control cohorts with individual-level data under approved access (not used here, R4).
- D6. D-HPO-FWD: the follow-up design defined the forward ranking but no scoring rule; M29 fixes it (AUROC, Mann-Whitney
  without continuity correction, 20/20 minimum as in test D, event-driven looks from 2027-12-01). The frozen file has no
  baseline score, so 'better than annotation depth' is a secondary only.
- D7. Registered secondary analyses first missing from the scorer were implemented after the first gate run (AUPRC,
  training-universe split, annotation-depth comparison for D; MP-closure variant for CG; other masks, scoliosis-only
  genes kept, intersection vs AMC-only for M26) and tested on SYNTHETIC fixtures. No rule changed.
- D8. frozen_utc is an artifact-version creation time, i.e. the earliest time the project can prove the bytes existed;
  for `genomewide_covariates.parquet` it is the kit's creation time (an upper bound); for the repository prediction
  tables it is the earliest byte-identical track-bundle version (16:53Z, 17:55Z, 21:17Z on 2026-11-30), later than the
  steps' design times.
- D9. Group B measurement rules take standardised CSV inputs; turning a future publication into that format is an
  analyst step that the tests do not cover.
- D10. Scope: no upload, registration or submission (R3); the HPO probe read the first page (20 releases) of the GitHub
  list, which holds the latest release; `package_contents.csv` is an output not named in section 0.8.
- D11. Platform events: three commands were held by the platform safety check (kit extraction; fixture edit + gate;
  test extension); each was reported to the user once with ask_user, approved, and run unchanged. No other route was
  tried.
- Existing repository files changed: only `data/raw/MANIFEST.json`, through the fetch adapter (two entries, delivered as
  `data/raw/MANIFEST_m29_entries.json`). `data/raw/fetch_failures.jsonl` is unchanged. No new package; no
  `requirements_m29.txt`.

## 5. Files

- Code: `src/amc_sc/registration_items.py` (the specification), `src/amc_sc/registration.py`, `src/amc_sc/m29.py`
  (`build()`, `run()`), `scripts/score_registered.py` (standalone scorer), `tests/test_m29.py`.
- Inputs added: `data/external/registration/` (10 byte copies + `SOURCES.csv`).
- Intermediates: `data/processed/m29_artifact_provenance.json`, `m29_probe_log.jsonl`, `m29_r25_xray_reproduction.json`,
  `m29_r25_xray_done_case_insensitive.csv`.
- Results: `results/m29/REGISTRATION.md`, `registration_manifest.csv`, `frozen_prediction_inventory.csv`,
  `scoring_rules.csv`, `release_status_at_registration.json`, `definition_checks.json`, `m29_primary_test.json`,
  `m29_registration_package.tar.gz`, `package_contents.csv`; gate record `results/gates/m29.json`.

## 6. Raw cache and extraction record

- New raw files (deliverable `m29_raw_cache.tar`): `data/raw/external/m29/impc_all_data_releases_index.html`
  (9,781 bytes), `data/raw/external/m29/hpo_github_releases_page1.json` (1,208,630 bytes). `run()` reads both.
- Not new, needed only by `build()`: `data/raw/external/impc/procedureCompletenessAndPhenotypeHits.csv.gz` (cache part 3,
  M17). `run()` and the tests read the stored result `data/processed/m29_r25_xray_reproduction.json` instead.
- Extracted from caches: one member of part 3 (above). Parts 1, 2 and M26 were not extracted. From the kit: three members.

## 7. Gate

`python scripts/gate.py m29`: 35 tests, 0 failures, 0 errors, 0 skipped. Tests: complete scoring rule for every item;
bijection of model items with the frozen table rows; dimensionless labels; no item scored on existing data (release
status, scoring sources, only listings fetched); release-25.0 definition check; kit covariates equal M0; copies equal
SOURCES and artifact checksums; manifest hashes equal repository files and package members; package contents and
determinism; frozen times and CG design-before-report order; primary record schema; design section present; OSF
structure of REGISTRATION.md; rules CSV round trip; R2 (runner never loads lineage scores); byte-identical rerun; CLI; and
the scorer on SYNTHETIC fixtures against the repository's Firth, van Elteren, cell and M0 code, scipy, statsmodels,
scikit-learn and brute force, including every release rule and every measurement rule type.
