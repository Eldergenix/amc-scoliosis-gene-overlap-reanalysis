# CHANGELOG_m26 - M26 Rare-variant burden for scoliosis (Tier 3, empirical step)

Step log of roadmap step M26 (`NEXT_STEPS_POST_M6.md`, Tier 3, class B). Sections are written in the order in which the work
was done. Section 0 was written before any burden file or API response with gene-level content was retrieved; section 1 (the
binding design) was written after the sources' METADATA (phenotype lists, case counts, field names, mask names) had been read
and before any gene-level burden statistic of a scoliosis phenotype was downloaded or any burden table was merged with the
Latypova gene lists, the M0 partition or the constraint table in any way (rule R1).

## 0. Design draft (logged 2026-11-30T17:51:02Z, before any download of burden data)

State of knowledge when this draft was written (disclosure):
- Nothing has been downloaded or computed in this step. Three reachability probes were made (section 2): the FinnGen R12
  PheWeb phenotype-list endpoint answered (HTTP 200, JSON; only its first 300 bytes were looked at), `app.genebass.org` and
  `azphewas.com` were blocked by the sandbox proxy and were then granted by the user on request.
- I have not seen any gene-based burden result for a scoliosis phenotype for any gene of the lists in this project (project
  memory and the step logs M0-M24 contain none). General background, not a result: biobank exome studies of single ICD-10
  musculoskeletal codes are known to have few exome-wide significant genes, so a null is plausible a priori.
- Indirect information: M3/M9 found no enrichment of common-variant AIS GWAS signal in the lists; the follow-up session
  showed that a missing HPO scoliosis annotation is predictable ('not annotated' is not 'no scoliosis').

Question. Do AMC genes (the 441 genes of the Latypova AMC list after M0 harmonisation: intersection 229 + AMC-only 212)
carry more rare-variant burden signal for scoliosis phenotypes in population biobank exomes than genes matched on coding
length and constraint?

Primary test (fixed by the roadmap; operationalised here, details bound in section 1):
- Unit: gene tested in the burden analysis (the universe), identified by Ensembl gene ID; joined to the lists by Ensembl
  gene ID / HGNC ID (never by symbol alone).
- Outcome per gene: the gene-based burden association statistic of ONE scoliosis phenotype (ICD-10 M41 as defined by the
  source), ONE mask (pLoF), from ONE source. Source, phenotype record and statistic are chosen in section 1 from metadata
  only, by rules stated here: (i) a source qualifies only if it serves statistics for ALL tested genes (not only genes
  below a p-value threshold; a thresholded table is partial input and is 'not assessed' for a competitive test);
  (ii) among qualifying sources the one with the largest number of scoliosis cases in the M41 record is primary, the others
  are secondary replications; (iii) if a source has several M41 records, the one with the most cases is used.
- Exposure: AMC membership (1 = any of the 441 AMC genes, 0 = every other gene of the universe). Scoliosis-only list genes
  (675) are EXCLUDED from the comparison group in the primary analysis, because they are known scoliosis genes and would bias
  the reference upwards (a sensitivity analysis keeps them in).
- Matching: CDS length and LOEUF from gnomAD v2.1.1 (same file and columns as M0). Exact stratification of the universe into
  cells of quantile bins of log10 CDS length x quantile bins of LOEUF (grid fixed in section 1), bins computed on the
  universe; cells without an AMC gene or without a comparison gene are dropped and counted.
- Test: stratified Wilcoxon rank-sum (van Elteren) test of the burden statistic, AMC genes versus matched genes within cells;
  ONE-SIDED (AMC genes have the stronger burden signal). Effect: stratified probability of superiority (probability that an
  AMC gene has a stronger burden statistic than a matched gene of its cell, ties counted one half; 0.5 = no difference),
  with a 95% interval. A within-cell permutation p-value (seed 42) is reported as a check of the normal approximation.
- 'supported' = one-sided p < 0.05 and effect > 0.5. No multiplicity correction here (the lead corrects across Tier 3).
- 'not assessable' if no source qualifies under (i), or if the analysis set has fewer than 5,000 universe genes or fewer
  than 200 AMC genes with a burden statistic and both matching covariates (441 x about 0.45: below that the list is not
  represented), or if the M41 record has fewer than 1,000 cases.

Secondary analyses (uncorrected, labelled secondary): mask pLoF + deleterious missense; other scoliosis-related records
(named in section 1); each further source; intersection versus AMC-only (covariate-adjusted as in M0 and unadjusted);
scoliosis-only and intersection genes versus matched genes as context; sensitivity to the matching grid, to keeping
scoliosis-only genes among the controls, to matching additionally on the number of carriers / cumulative allele frequency of
the mask if the source reports it; regression version (statistic on membership + covariates). Exploratory: the single list
genes with the strongest burden evidence, with the number of tests stated.

Rules: design saved as artifact before any merge (R1). No chondrocyte / osteoblast specificity score is used (R2).
AMC-only genes are 'not annotated with scoliosis', not 'no scoliosis'.

## 1. Binding design (logged 2026-11-30T18:28:08Z; after reading source METADATA only, before any gene-level scoliosis statistic was downloaded and before any merge)

What had been read when this section was written: the Genebass phenotype list (4,529 records; metadata only), the Genebass
gene-level response for an UNRELATED phenotype (standing height, `continuous-50-both_sexes--irnt`, mask pLoF; only its field
names, record count 18,227 and null counts were looked at), the Genebass per-gene QC table of the pLoF mask (field names,
record count 18,358), the FinnGen R12 phenotype list and the FinnGen `/api/lof` response (record count, number of phenotypes,
largest p-value, and the COUNT of rows of scoliosis endpoints: 20 for M13_SCOLIOSIS; no row was printed), the AstraZeneca
portal's dataset list and front-end text. No gene-level statistic of any scoliosis phenotype has been printed, tabulated or
merged with anything. The Latypova lists, the M0 covariate table and the gnomAD constraint table have not been opened in
this step.

Sources against rule (i) of section 0 (statistics for all tested genes):
- Genebass (Karczewski et al. 2022; UK Biobank exomes, SAIGE-GENE; API `https://main.genebass.org/api`): QUALIFIES. The
  endpoint `/analysis/<analysis_id>/gene-manhattan?burdenSet=<mask>` returns every tested gene (18,227 for the probe) with
  `gene_id` (Ensembl), `Pvalue` (SKAT-O), `Pvalue_Burden`, `Pvalue_SKAT`, `BETA_Burden`. Masks served: `pLoF`,
  `missense|LC` (missense including low-confidence pLoF), `synonymous`.
- AstraZeneca PheWAS portal: does NOT qualify. Its own text states that it holds only 'the subset of gene-level associations
  for which p <= 0.1'. Same cohort as Genebass (UK Biobank), so it would not be an independent replication either.
- FinnGen R12 `/api/lof` (LoF burden from imputed array genotypes, not exomes): does NOT qualify. 28,648 rows, largest
  p-value 0.00099991, i.e. thresholded at p < 0.001; genes are given by symbol only.
- Open Targets Platform (gene burden evidence): holds only associations that passed the source studies' significance
  thresholds; does NOT qualify for a competitive test. Used as an exploratory look-up only.
Primary source therefore: Genebass (the only qualifying source; rule (ii) is moot).

Phenotype records (Genebass; chosen from metadata):
- PRIMARY: ICD-10 M41 'scoliosis', UK Biobank first-occurrence field 131906, analysis_id
  `icd_first_occurrence-131906-both_sexes--`, 2,323 cases / 392,518 controls (the only M41 record; above the 1,000-case rule).
- Secondary, related codes: M40 'kyphosis and lordosis' (field 131904, `icd_first_occurrence-131904-both_sexes--`, 451
  cases); Q76 'congenital malformations of spine and bony thorax' (field 132562, `icd_first_occurrence-132562-both_sexes--`,
  582 cases; contains Q76.3 congenital scoliosis); self-reported scoliosis (field 20002 code 1535,
  `categorical-20002-both_sexes-1535-`, 260 cases). All three are below 1,000 cases and are reported as low-powered context.
- NOT used: M43 'other deforming dorsopathies' (field 131910; spondylolysis, spondylolisthesis, torticollis - not
  scoliosis). No other record of the phenotype list matches scoliosis, kyphosis, lordosis, M40, M41, Q67.5 or Q76.

Masks: PRIMARY `pLoF`. Secondary `missense|LC`. Genebass serves no combined 'pLoF + deleterious missense' mask; the
roadmap's second mask is approximated by (a) `missense|LC` alone and (b) a Stouffer combination per gene of the signed z of
`pLoF` and `missense|LC` ((z1 + z2)/sqrt(2)), labelled a derived composite, not a mask. `synonymous` is run as a NEGATIVE
CONTROL mask (no enrichment expected).

Per-gene statistic (PRIMARY): signed burden z-score, z = sign(BETA_Burden) * Phi^-1(1 - Pvalue_Burden/2); positive =
carriers have MORE scoliosis. Rationale: the hypothesis is directional (damaging variants in AMC genes raise scoliosis
risk). Genes with a missing `Pvalue_Burden` or `BETA_Burden` are not in the analysis set (counted). Pvalue_Burden equal to 0
or 1 is clipped to [1e-300, 1 - 1e-16] before the transform (counted). Secondary statistics: unsigned -log10(Pvalue_Burden);
-log10(Pvalue) (SKAT-O).

Universe and groups:
- Universe = genes returned by Genebass for the record and mask, with the statistic, joined by Ensembl gene ID (unversioned)
  to gnomAD v2.1.1 constraint (the M0 loader `amc_sc.connectors.gnomad_constraint_v2`: canonical transcript per gene,
  `cds_length`, `LOEUF` = oe_lof_upper), both non-missing.
- AMC genes = `in_A` of `data/processed/harmonized_gene_sets.parquet` (441), joined by `ensembl_gene_id`.
- Matched comparison genes = universe genes in NONE of the Latypova lists. Scoliosis-only genes (675) are excluded from the
  comparison group (sensitivity: kept in).
- Genebass QC flags (`keep_gene_coverage`, `keep_gene_n_var`, `keep_gene_burden` of `/gene-qc/burden-set/<mask>`) are NOT
  applied in the primary analysis (the universe is 'genes tested'); applying all three is a sensitivity analysis.

Matching (PRIMARY grid): nested quantile cells computed on the analysis set (AMC + comparison genes): 10 bins of log10 CDS
length (deciles), and within each length bin 5 bins of LOEUF (quintiles) = 50 cells. Bin edges by rank (ties broken by
Ensembl ID, so the cells are deterministic and balanced). Cells with no AMC gene or no comparison gene are dropped and
counted. Sensitivity grids: 5 x 5, 10 x 10, 20 x 5; and a three-way grid 10 x 5 x 3 that adds tertiles of the mask's
cumulative allele frequency (`CAF` of the Genebass QC table) within each cell.

PRIMARY TEST: van Elteren stratified Wilcoxon rank-sum test over the cells, AMC genes versus matched genes, statistic =
signed burden z (pLoF, M41). T = sum_s W_s/(N_s + 1) with W_s the midrank sum of AMC genes in cell s; normal approximation
with tie-corrected variance; ONE-SIDED p (AMC genes higher). Effect = stratified probability of superiority
theta = sum_s w_s theta_s / sum_s w_s, theta_s = U_s/(n_s m_s), w_s = n_s m_s/(N_s + 1) (so theta - 0.5 is proportional to
T - E[T]); 0.5 = no difference. 95% interval: stratified bootstrap (genes resampled with replacement within cell and group),
2,000 replicates, percentile, seed 42. Check: within-cell label permutation, 10,000 permutations, seed 42, one-sided
p = (1 + #(T_perm >= T_obs))/(10,001). Reported: theta, interval, raw one-sided p (normal approximation = THE primary
p-value), permutation p, n by group, number of cells used and dropped.
Outcome: 'supported' if one-sided p < 0.05 and theta > 0.5; 'not assessable' if the analysis set has fewer than 5,000
universe genes or fewer than 200 AMC genes, or the record has fewer than 1,000 cases (it has 2,323); else 'not supported'.
`covariate_adjusted` = true in the sense of exact stratification on CDS length and LOEUF (the roadmap's matching); the four
M0 covariates enter the intersection versus AMC-only contrast below.

Secondary analyses (all p-values uncorrected and labelled secondary):
1. Same test with: mask `missense|LC`; the Stouffer composite; `synonymous` (negative control); unsigned -log10 burden p;
   SKAT-O -log10 p; the three related records (M40, Q76, self-reported) with mask pLoF.
2. Sensitivity of the primary: grids 5 x 5, 10 x 10, 20 x 5; CAF-augmented grid; QC-flag filter; scoliosis-only genes kept
   among the comparison genes.
3. Regression version: OLS of signed z on AMC membership + log10 CDS length + LOEUF (z-scored on the analysis set), HC3
   standard errors; coefficient of membership, 95% interval, one-sided p.
4. Context groups versus matched genes (same test): intersection genes (229), AMC-only genes (212), scoliosis-only genes
   (675), all scoliosis-list genes (in_S, 904).
5. Intersection versus AMC-only (within AMC genes): Firth-penalized logistic regression of intersection membership on the
   signed burden z (per SD), with the four M0 covariates exactly as in `amc_sc.m0.design` / `contrast_one` (z-scored
   log10 CDS, log10(1 + publication count), tau, LOEUF; complete cases) and without them; two-sided penalized
   likelihood-ratio p. AMC-only means 'no scoliosis annotation in the Latypova catalogue', not 'no scoliosis'.
6. Tail version: proportion of genes with one-sided burden p < 0.05 and < 0.01 (risk-increasing), AMC versus matched genes,
   Cochran-Mantel-Haenszel common odds ratio over the cells.
7. Power: detectable theta of the primary design at 80% power (from the null variance), and the observed interval.
Exploratory (labelled; number of tests stated): the list genes with the smallest pLoF and missense|LC burden p-values for
M41, with Bonferroni and BH thresholds over the AMC genes tested and over all genes tested; Open Targets gene-burden
evidence for scoliosis disease terms as a look-up (which significant gene-burden associations exist in any biobank, and
whether any is a list gene); FinnGen LoF rows for M13_SCOLIOSIS (p < 0.001 subset) as a look-up, joined through
HGNC-approved symbols to HGNC IDs.

Not planned / exclusions: no chondrocyte or osteoblast specificity score (R2); no LD panel; no individual-level data.

## 2. Post hoc additions, logged 2026-11-30T18:43:20Z AFTER the primary result and all pre-registered secondaries had been seen

Reason. The primary test came out 'supported' (theta 0.549, one-sided p 0.00036), but three pre-registered secondaries do
not agree with a scoliosis-specific burden signal: the unsigned -log10 burden p is not higher in AMC genes (theta 0.477),
the tail proportion of genes with one-sided p < 0.05 is not higher (4.4% versus 5.7%), and no gene is individually
significant. A look at the distribution (post hoc) shows that the SIGN of the burden estimate depends strongly on the
mask's cumulative allele frequency (5% of genes with a positive estimate in the lowest CAF decile, about 45% above the
median: with 2,323 cases a gene with few carriers usually has no case carrier and then a negative estimate), and that AMC
genes have a positive estimate more often than matched genes (38.8% versus 32.1%). The signed z is therefore sensitive to
any difference in carrier counts and to any non-specific excess of diagnoses among carriers. Two checks are added. Both are
POST HOC, labelled so in every output, and do not change the primary test, its statistic or its outcome rule.
(a) Finer matching on carrier frequency: cells of CAF alone (20, 50, 100 quantile bins) and of CAF x LOEUF (25 x 4),
    CAF x CDS x LOEUF (20 x 3 x 3) and CAF x LOEUF x CDS (40 x 2 x 2). (These six grids were run once, at the time of
    writing; all six are reported, none is dropped.)
(b) Phenotype calibration ('negative-control phenotypes'): the identical primary test (pLoF, signed z, 10 x 5 grid, AMC
    versus genes of no list) is run on OTHER Genebass first-occurrence ICD-10 records of similar size. Selection rule,
    fixed here before any of these records is downloaded: trait_type `icd_first_occurrence`, both sexes; excluded are the
    records used in this step and their neighbours (fields 131904 M40, 131906 M41, 131910 M43, 132562 Q76); the 40 records
    whose case count is nearest to 2,323 on the log scale (ties by analysis_id) are taken, whatever their ICD chapter. For
    each: theta, interval, one-sided p. Reported: the distribution of theta over the 40 records, the number with
    theta >= theta(M41), the empirical one-sided p = (1 + that number)/41, and the same after excluding ICD chapters M
    (musculoskeletal), Q (congenital) and G (nervous system), which may share biology with AMC genes. Reading rule stated
    now: if the control records centre clearly above 0.5, the primary effect is not specific to scoliosis and must not be
    read as scoliosis burden; if M41 lies in the upper tail of a distribution centred at 0.5, the primary reading stands.

## 3. Access log (every source probed; also `results/m26/access_log.csv`, raw probe records `data/processed/m26_probe_log.jsonl`)

| Source | Host | First response | Access | Serves all tested genes | Use |
|---|---|---|---|---|---|
| Genebass front end | app.genebass.org | blocked by proxy (17:06:59Z) | requested once, granted | n/a | endpoint discovery |
| Genebass API | main.genebass.org | blocked by proxy (17:53:29Z) | requested once, granted | yes | PRIMARY and secondary records |
| AstraZeneca PheWAS portal | azphewas.com | blocked by proxy (17:06:59Z) | requested once, granted | no: gene-level associations only for p <= 0.1 (portal text) | not assessed |
| FinnGen R12 PheWeb | r12.finngen.fi | HTTP 200 | none needed | no: `/api/lof` holds 28,648 rows with p < 0.001 only; imputed array data | look-up only |
| Open Targets Platform | MCP connector | answered | none needed | no: significant associations only | look-up only (0 rows) |
| GWAS Catalog legacy REST | www.ebi.ac.uk | HTTP 410 (API retired) | none needed | not established | not assessed |
| Genebass bulk files | storage.googleapis.com | not probed | must not be requested | n/a | not used |

No mirror, cache or alternate host was used. No host was denied. The one platform safety hold in this step (a read-only
shell command printing three repository files) was reported to the user once, approved and re-run unchanged.
A request to `https://azphewas.com/api/datasets` returned the portal's HTML page (not an API); the dataset list was then
read from `/api/phenotypes/v1/catalog/list` (cached). The AstraZeneca phenotype catalogue and gene-level associations were
not downloaded (the source does not qualify, and it is the same cohort as Genebass).

## 4. Data retrieved and disk

- Extracted from the cache archives (explicit members only, 21.6 MB): `data/raw/external/gnomad/gnomad.v2.1.1.lof_metrics.by_gene.txt.bgz`
  and `data/raw/external/hgnc/hgnc_complete_set.txt` from part 1. No other cache part was extracted.
- New raw files (all through `amc_sc.fetch`, SHA-256 in `data/raw/MANIFEST.json`; copies of the entries in
  `data/raw/MANIFEST_m26_entries.json`): 53 files, 206.1 MB in `data/raw/external/m26/`:
  Genebass phenotype list; Genebass per-gene QC table (pLoF); six gene-level tables (M41 x pLoF, missense|LC, synonymous;
  M40, Q76, self-reported scoliosis x pLoF); 40 gene-level tables of the calibration records (pLoF; post hoc);
  FinnGen R12 phenotype list and LoF rows; AstraZeneca dataset list; the schema-probe table (standing height, pLoF);
  the Open Targets extract (written by this step from the connector's GraphQL answers, registered with `register_local`).
- No file exceeded 300 MB; nothing was stream-filtered; the complete raw cache of this step is delivered.
- Free disk space was checked before each download (between 6.3 and 25 GB during the step; it never fell below the 6 GB
  rule at a time of download). No conda environment was created; no package was added (`requirements_m26.txt`).

## 5. Results (all numbers read back from `results/m26/`)

Analysis set of the primary test. Genebass returned 17,986 genes for M41 x pLoF, 17,502 with a burden
p-value and estimate, 16,910 of them with gnomAD v2.1.1 CDS length and LOEUF (592 lost for missing constraint).
Of the 441 AMC genes, 414 were returned and 407 are in the analysis set (210 intersection, 197 AMC-only); 15,903
genes of no list are comparison genes; 600 scoliosis-only genes are excluded. 70 burden p-values equal to 1 were
clipped (z = 0). 48 of 50 cells were used (2 had no AMC gene). Balance: standardised mean difference of log10 CDS
length +0.61 before and +0.068 after stratification; LOEUF -0.52 and -0.041; log10 CAF (not matched) +0.054 and +0.008.

PRIMARY TEST. theta 0.549 (0.524 to 0.576), one-sided p 0.000357, n 407 vs 15251; permutation p 0.0008
(7 of 10,000). By the pre-stated rule the outcome is **'supported'** (raw p < 0.05, theta > 0.5).
Detectable theta at 80% power: 0.536. READ WITH SECTION 5.3: the raw p-value is not calibrated.

### 5.1 Pre-registered secondary and sensitivity analyses (uncorrected p-values)

| Analysis | Role | Statistic | List group | Grid | n list / comparison | theta (95% interval) | one-sided p |
|---|---|---|---|---|---|---|---|
| primary | PRIMARY | signed burden z, pLoF | AMC | 10x5 | 407 / 15251 | 0.549 (0.524 to 0.576) | 0.000357 |
| mask_missense_LC | secondary | signed burden z, missense\|LC | AMC | 10x5 | 419 / 15757 | 0.514 (0.488 to 0.542) | 0.164 |
| mask_stouffer | secondary | signed burden z, pLoF+missense\|LC (Stouffer) | AMC | 10x5 | 407 / 15250 | 0.530 (0.504 to 0.558) | 0.0193 |
| mask_synonymous_negative_control | secondary (negative control) | signed burden z, synonymous | AMC | 10x5 | 417 / 15742 | 0.502 (0.477 to 0.527) | 0.439 |
| stat_unsigned_burden_p | secondary | -log10 burden p, pLoF | AMC | 10x5 | 407 / 15251 | 0.477 (0.449 to 0.504) | 0.944 |
| stat_skato_p | secondary | -log10 SKAT-O p, pLoF | AMC | 10x5 | 413 / 15593 | 0.488 (0.461 to 0.517) | 0.793 |
| record_M40 | secondary (451 cases) | signed burden z, pLoF | AMC | 10x5 | 407 / 15628 | 0.495 (0.470 to 0.524) | 0.621 |
| record_Q76 | secondary (582 cases) | signed burden z, pLoF | AMC | 10x5 | 410 / 15632 | 0.501 (0.473 to 0.527) | 0.482 |
| record_selfreport | secondary (260 cases) | signed burden z, pLoF | AMC | 10x5 | 410 / 15675 | 0.491 (0.465 to 0.517) | 0.725 |
| grid_5x5 | sensitivity | signed burden z, pLoF | AMC | 5x5 | 407 / 15903 | 0.549 (0.521 to 0.575) | 0.000417 |
| grid_10x10 | sensitivity | signed burden z, pLoF | AMC | 10x10 | 407 / 14110 | 0.547 (0.523 to 0.574) | 0.000604 |
| grid_20x5 | sensitivity | signed burden z, pLoF | AMC | 20x5 | 407 / 13947 | 0.552 (0.527 to 0.579) | 0.00018 |
| grid_10x5x3_with_CAF | sensitivity | signed burden z, pLoF | AMC | 10x5x3 | 405 / 13361 | 0.545 (0.521 to 0.570) | 0.00103 |
| qc_flag_filter | sensitivity | signed burden z, pLoF | AMC | 10x5 | 384 / 14122 | 0.553 (0.526 to 0.580) | 0.000206 |
| scoliosis_only_kept_in_comparison | sensitivity | signed burden z, pLoF | AMC | 10x5 | 407 / 16165 | 0.548 (0.521 to 0.574) | 0.000445 |
| group_intersection | secondary (context) | signed burden z, pLoF | intersection | 10x5 | 210 / 14615 | 0.547 (0.512 to 0.581) | 0.0104 |
| group_amc_only | secondary (context) | signed burden z, pLoF | AMC-only | 10x5 | 197 / 14615 | 0.553 (0.519 to 0.587) | 0.00577 |
| group_scoliosis_only | secondary (context) | signed burden z, pLoF | scoliosis-only | 10x5 | 600 / 15903 | 0.511 (0.487 to 0.533) | 0.189 |
| group_scoliosis_list | secondary (context) | signed burden z, pLoF | scoliosis list (in_S) | 10x5 | 810 / 15903 | 0.520 (0.499 to 0.539) | 0.0322 |

- Regression version (pLoF, signed z): AMC membership coefficient +0.093 z-units (+0.009 to +0.177), one-sided p 0.015, n 16,310.
- Tail version (pLoF): genes with one-sided burden p < 0.05: 18/407 AMC (4.4%) versus 874/15251 matched (5.7%),
  Mantel-Haenszel OR 0.76 (0.47 to 1.23); p < 0.01: 5 versus 213, OR 0.86 (0.35 to 2.09). No excess in the tail.
- Intersection versus AMC-only (Firth, per SD of signed pLoF z): adjusted for the four M0 covariates OR 0.97 (0.80 to 1.18),
  two-sided p 0.76, n 406 (210 vs 196); unadjusted OR 0.97 (0.79 to 1.17), p 0.72. The burden statistic
  does not separate intersection from AMC-only genes (AMC-only = not annotated with scoliosis, which is not 'no scoliosis').
  missense|LC and the Stouffer composite give the same picture (`intersection_vs_amc_only.csv`).
- What agrees and what does not. Stable across grids, the QC filter and the CAF-augmented grid (theta 0.546 to 0.553).
  The synonymous negative-control MASK is null (theta 0.502). missense|LC alone is not different from 0.5. The UNSIGNED
  statistics point the other way (-log10 burden p: theta 0.477; SKAT-O: 0.488): AMC genes do not have smaller burden
  p-values; they have a positive estimate more often. The three small related records (M40, Q76, self-report) are null.
  Scoliosis-only list genes (theta 0.511) show less than AMC-only genes (theta 0.553), which is not what a
  scoliosis-specific signal would predict.

### 5.2 Exploratory: single genes (many tests; labelled EXPLORATORY in `top_genes_exploratory.csv`)

No gene reaches any multiplicity threshold for M41. pLoF: smallest burden p among all 17,502 genes tested 3.16e-05
(Bonferroni threshold 2.86e-06); among the 407 AMC genes tested 0.0047 (threshold 1.23e-04);
0 AMC genes with BH q < 0.05. missense|LC: smallest p among AMC genes 0.0038; 0 with BH q < 0.05.
The AMC genes with the smallest pLoF burden p (EBP, COG7, WNT5A, GDAP1, VAMP1, DYNC1H1, LIFR, PIEZO2, ZIC2, NF1; all
with BH q 0.97) are a ranking of noise-level statistics and are not findings. Look-ups: Open Targets holds no gene-burden
evidence for scoliosis, idiopathic scoliosis, adolescent idiopathic scoliosis or kyphoscoliosis (0 targets with a
gene_burden score among 2,315 / 1,660 / 1,556 / 113 associated targets); FinnGen R12 lists 20 LoF rows with p < 0.001 for
M13_SCOLIOSIS, which are five genes under several alias symbols (MAP3K6, ENTREP3, TPT1, RPL29, CRYBG2 by approved symbol),
none of them a Latypova list gene.

### 5.3 POST HOC checks (section 2; added after the results above had been seen)

(a) Finer matching on the pLoF cumulative allele frequency (`posthoc_carrier_frequency_matching.csv`):

| Label | Matching | Grid | theta (95% interval) | one-sided p | log10 CAF SMD after matching | share with positive estimate, AMC vs matched | MH OR of a positive estimate |
|---|---|---|---|---|---|---|---|
| pre-registered (repeated for comparison) | log10_cds \| LOEUF | 10x5 | 0.549 (0.524 to 0.576) | 0.000357 | +0.008 | 0.388 vs 0.321 | 1.31 |
| pre-registered (repeated for comparison) | log10_cds \| LOEUF \| log10_caf | 10x5x3 | 0.545 (0.521 to 0.570) | 0.00103 | -0.024 | 0.385 vs 0.324 | 1.31 |
| POST HOC | log10_caf | 20 | 0.535 (0.508 to 0.562) | 0.00814 | -0.002 | 0.385 vs 0.320 | 1.27 |
| POST HOC | log10_caf | 50 | 0.540 (0.514 to 0.565) | 0.00331 | -0.004 | 0.385 vs 0.320 | 1.28 |
| POST HOC | log10_caf | 100 | 0.537 (0.513 to 0.562) | 0.00557 | -0.001 | 0.385 vs 0.321 | 1.29 |
| POST HOC | log10_caf \| LOEUF | 25x4 | 0.535 (0.510 to 0.560) | 0.00869 | -0.017 | 0.385 vs 0.327 | 1.29 |
| POST HOC | log10_caf \| log10_cds \| LOEUF | 20x3x3 | 0.532 (0.508 to 0.554) | 0.0143 | -0.001 | 0.385 vs 0.332 | 1.31 |
| POST HOC | log10_caf \| LOEUF \| log10_cds | 40x2x2 | 0.530 (0.506 to 0.553) | 0.0224 | -0.001 | 0.385 vs 0.331 | 1.27 |

Matching on carrier frequency lowers theta from 0.549 to 0.530-0.540 but does not remove it; AMC genes have a positive
burden estimate more often than matched genes under every grid (OR about 1.3).

(b) Phenotype calibration (`posthoc_phenotype_calibration.csv`): the identical primary test on 40 other first-occurrence
ICD-10 records with 1,995 to 2,692 cases. theta is above 0.5 in 37 of 40 records; mean 0.5163, SD 0.0133
(range 0.493 to 0.544); 11 of 40 have a one-sided p < 0.05 where 2 are expected. The largest control values:
K61 abscess of anal and rectal regions 0.544; N19 unspecified renal failure 0.538; G50 disorders of trigeminal nerve 0.535; K65 peritonitis 0.535; H68 eustachian salpingitis and obstruction 0.535. The SD of the control thetas (0.0133) is what sampling noise alone predicts (null SE of theta 0.0146), so the
control records behave like draws around a centre of about 0.516, not 0.5.
Scoliosis (theta 0.5494) is the largest of the 41 records: 0 control records reach it; empirical one-sided p
0.024 (the smallest value that 40 controls allow); tested against the control mean instead of 0.5: z 2.24, one-sided p 0.0124.
Without ICD chapters M, Q and G (34 records): mean 0.5163, empirical p 0.029, centre-shifted p 0.0125.

Reading (by the rule written in section 2 before the control records were downloaded). The control records centre clearly
above 0.5, so the primary effect is NOT specific to scoliosis in the sense the raw p-value suggests: about one third of
the distance from 0.5 (0.016 of 0.049) is found for unrelated diagnoses such as anal abscess or unspecified renal failure.
Either pLoF carriers of AMC genes receive slightly more diagnoses of every kind (a general-morbidity or ascertainment
effect of Mendelian disease genes), or the signed statistic retains a dependence on carrier counts that matching on CDS
length, LOEUF and CAF does not remove; the data here cannot tell these apart. Scoliosis is the largest of 41 records, and
the second largest (K61, 0.544) is close. Calibrated against the control records the evidence is p about 0.012 to 0.024,
not 0.00036.

## 6. Conclusion of the step

- Pre-registered primary test: 'supported' by its rule (theta 0.549, 0.524 to 0.576; raw one-sided p 0.00036; n 407 AMC
  genes versus 15,251 matched genes).
- Recommended reading for the family table: the raw p-value is anti-conservative. The post hoc calibrated values (0.024
  empirical; 0.012 against the control mean) are the defensible ones; both remain below 0.05, so the raw-level outcome does
  not change, but the family-corrected outcome may. The lead decides which value enters the correction; this log
  recommends reporting the raw p with the calibrated p next to it and not describing the result as a scoliosis-specific
  burden signal.
- What the result is NOT: no gene is individually associated; there is no excess of AMC genes in the tail; the unsigned
  burden evidence is not stronger in AMC genes; intersection and AMC-only genes do not differ; scoliosis-only list genes
  show less than AMC-only genes; missense variants show nothing. A diffuse, small, sign-level excess that is also seen
  for unrelated diagnoses is weak evidence for the roadmap's hypothesis.
- Limits: one biobank; 2,323 M41 cases, mostly adult diagnoses; heterozygous carriers only; no replication cohort with
  open genome-wide gene-level statistics could be reached (AstraZeneca thresholded and same cohort; FinnGen thresholded and
  not exome-based; All of Us and other bulk files sit on hosts that must not be requested).

## 7. Deviations (declared)

1. POST HOC analyses were added after the primary and secondary results had been seen (section 2, logged
   2026-11-30T18:43:20Z): six carrier-frequency grids and the 40-record phenotype calibration. They are labelled POST HOC
   in every table, do not alter the primary statistic, p-value or outcome rule, and add two derived values
   (`p_value_posthoc_calibrated`) and one caveat to `m26_primary_test.json`. The six grids were computed once before the
   plan text was written (results seen: yes); the calibration rule was written before its 40 files were downloaded.
2. The roadmap's second mask 'pLoF + deleterious missense' does not exist in Genebass. Substituted (declared in the
   design, before data): `missense|LC` and a Stouffer composite of the pLoF and missense|LC signed z.
3. Sources processed less than named in the task: AstraZeneca PheWAS portal (only the dataset list and the portal text
   were read; gene-level associations are served for p <= 0.1 only: not assessed); FinnGen (LoF rows with p < 0.001
   only, from imputed array data: look-up only); Open Targets (significant gene-burden evidence only: look-up, 0 rows).
   The primary test therefore rests on ONE source (Genebass, UK Biobank).
4. Related ICD-10 codes: only M41 (primary), M40, Q76 and self-reported scoliosis exist as Genebass records. Q67.5 and
   Q76.3 are not available as separate records; M43 was excluded by design.
5. Coverage: 34 of the 441 AMC genes are not in the primary analysis set (27 were not returned by Genebass for the
   pLoF mask, 7 were returned without a burden p-value or estimate; none was lost for missing gnomAD v2.1.1 constraint);
   2 of 50 matching cells contain no AMC gene and were dropped (652 comparison genes). The test is on 407 AMC genes.
6. Wording slip in section 1: the gnomAD loader is `amc_sc.covariates.gnomad_constraint_v2` (written there as
   `amc_sc.connectors`). No change of method.
7. The first reachability probes (17:06:59Z) preceded the design draft (17:51:02Z) by 44 minutes because the step waited
   for the user's answer on a platform safety hold; the probes returned no gene-level content (a proxy block twice, and the
   first 300 bytes of the FinnGen phenotype list).
8. Before the binding design, the FinnGen `/api/lof` response was read in memory to check its coverage (record count,
   largest p, count of rows of scoliosis endpoints: disclosed in section 1). The first bytes of that response (one row of
   an unrelated endpoint) were printed by the existence probe.
9. No existing repository file was modified except `data/raw/MANIFEST.json` (through the fetch adapter).
10. Not done: an LD-panel-based or individual-level analysis (not needed, not allowed); a larger calibration set (40
    records fix the smallest attainable empirical p at 0.024; not extended, to avoid a further post hoc choice).
11. Interruption: the session of this step ended once with a connection failure of the model service (after the
    results and this log had been written, before the gate was run) and was resumed by the lead. Kernel state was lost;
    all files were intact. No design decision, definition or result was changed on resumption; the runner was re-run by
    the gate and reproduced the result files.

## 8. Files

- Code: `src/amc_sc/burden_sources.py` (sources, fixed records, parsers), `src/amc_sc/burden.py` (cells, van Elteren,
  bootstrap, permutation, Mantel-Haenszel, HC3), `src/amc_sc/m26.py` (runner), `tests/test_m26.py`.
- Results `results/m26/`: `m26_primary_test.json`, `m26_summary.json`, `matched_tests.csv`, `regression.csv`,
  `tail_enrichment.csv`, `intersection_vs_amc_only.csv`, `covariate_balance.csv`, `analysis_set_counts.csv`,
  `phenotype_records.csv`, `list_gene_burden.csv`, `top_genes_exploratory.csv`, `external_lookups_exploratory.csv`,
  `posthoc_carrier_frequency_matching.csv`, `posthoc_phenotype_calibration.csv`, `access_log.csv`.
- Intermediates: `data/processed/m26_gene_burden.parquet` (every gene x record x mask of the six fixed pairs, with the
  signed z; regenerated by the runner), `data/processed/m26_access_log.csv` (curated access log, input of the runner),
  `data/processed/m26_probe_log.jsonl` (raw probe records).
- Reusable for later steps: `m26_gene_burden.parquet` and `results/m26/list_gene_burden.csv` (per-gene UK Biobank burden
  statistics for M41 by Ensembl ID); `amc_sc.burden.van_elteren` / `nested_cells` (matched competitive gene-set test);
  the calibration pattern (run the same test on unrelated records before reading a competitive burden p-value).

Changelog completed 2026-11-30T19:27:05Z.

## 9. Gate

`python scripts/gate.py m26` at 2026-11-30T20:12:15+00:00: 33 tests, 0 failures, 0 errors, 0 skipped; gate passed.
A first gate run had one failure caused by the test itself (an exact floating-point comparison of the permutation p-value
with a CSV value stored to 10 significant digits); the comparison was changed to a relative tolerance of 1e-9. No result
file and no runner code changed between the two gate runs.

_Formatting-only edit by the lead at integration (M28): the pipe character in the mask name `missense|LC` and between matching variables in the Matching column is escaped inside table rows so that the tables render; no word or number changed._
