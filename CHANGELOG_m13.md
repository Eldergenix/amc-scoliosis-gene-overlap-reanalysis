# CHANGELOG_m13 — Epigenetic regulation (imprinting, chromatin regulators, episignatures)

Step M13 of NEXT_STEPS_POST_M6.md. Written by the M13 track; the lead merges it into CHANGELOG_RESEARCH.md.

## 1. Design (pre-registration) — logged 2026-11-30T01:27:54+00:00 UTC

**State of knowledge when this section was written.** The three catalogues had been downloaded and only their
*own* structure had been inspected: column names, the list of `Status` values of Geneimprint and their counts
(Imprinted 131, Predicted 104, Not Imprinted 18, Unknown 11, Conflicting Data 10, Provisional Data 5, Tissue
Dependent 2), the column names and row counts of the EpiFactors v2.1 tables (main 801, lncRNAs 124, histones 101),
and the title and column header of Table 1 of Levy et al. 2022. **No catalogue had been mapped to HGNC or joined to
the Latypova gene sets, and no count of imprinted, chromatin-regulator or episignature genes in any set had been
computed.** The minimum-count rule below was derived from the set sizes (229, 212) alone. The task statement itself
names seven scoliosis-only entries at imprinted loci (H19, KCNQ1OT1, SNHG14, SNORD115-1, SNORD116-1, PWAR1, PWRN1);
the scoliosis-only set is not part of the primary contrast.

### 1.1 Question
Is imprinting or chromatin regulation over-represented among scoliosis-associated genes of the Latypova et al. 2021
catalogue? Unit of analysis: HGNC gene. Enrichment only; no patient methylation data are in scope, so nothing here
can show mechanism.

### 1.2 Data sources
| Source | URL | Release / date | Use |
|---|---|---|---|
| Geneimprint, human table | https://www.geneimprint.com/site/genes-by-species.Homo+sapiens | no release number; page retrieved 2026-11-30 (SHA-256 in MANIFEST) | imprinted-gene definition (primary) |
| EpiFactors | https://epifactors.autosome.org/public_data/v2.1/EpiGenes_main.csv, EpiGenes_histones.csv, EpiGenes_lncrnas.csv | v2.1, retrieved 2026-11-30 | chromatin-regulator catalogue (secondary) |
| Levy et al. 2022, HGG Advances 3:100075, doi 10.1016/j.xhgg.2021.100075, PMC8756545, Table 1 | Europe PMC REST `PMC8756545/fullTextXML` | article of 2022-01; XML retrieved 2026-11-30 | published episignature catalogue (secondary) |
| HGNC complete set | cached file of M0 (`data/raw/external/hgnc/hgnc_complete_set.txt`) | as in M0 | ID mapping, universes |
| Gene sets and covariates | `data/processed/gene_covariates.parquet` (M0) | M0 | sets, covariates |

Probes (all logged in `data/raw/m13_probe_log.json`): www.geneimprint.com and epifactors.autosome.org were blocked by
the allowlist, requested once each and granted by the user. igc.otago.ac.nz (Otago imprinted gene catalogue) was
blocked; it was **not** requested because the Geneimprint list was obtained and one curated list is sufficient for
the pre-specified definition. www.ebi.ac.uk (Europe PMC) was reachable.

### 1.3 Variables
- **Gene sets.** From `gene_covariates.parquet`, by `hgnc_id`: intersection = `partition == amc_sc_intersection`
  (229), AMC-only = `amc_only` (212), scoliosis-only = `scoliosis_only` (675). All locus groups are kept.
- **Imprinted (primary definition).** A gene is imprinted if at least one row of the Geneimprint human table with
  `Status` exactly equal to `Imprinted` maps to its HGNC ID. `Predicted` is kept as a separate flag and is not
  counted as imprinted. All other statuses (Not Imprinted, Unknown, Conflicting Data, Provisional Data, Tissue
  Dependent) are recorded and count as not imprinted.
- **Mapping Geneimprint -> HGNC.** Geneimprint gives a symbol, aliases and a cytoband, no database ID, so the
  mapping to HGNC uses the symbol once, with a chromosome check, and every later join is by HGNC ID. Rules, in
  order, against Approved HGNC records: (1) Gene symbol equals an approved symbol; (2) Gene symbol is a previous
  symbol of exactly one record; (3) Gene symbol is an alias symbol of exactly one record; (4) the Geneimprint
  aliases, taken together, hit exactly one HGNC record by approved symbol. At every rule the candidate is accepted
  only if the chromosome parsed from the Geneimprint `Location` equals the chromosome of the HGNC `location`
  (when the Geneimprint location cannot be parsed, the candidate is accepted and flagged). If a rule yields a
  candidate that fails the chromosome check, the next rule is tried. Entries with no accepted candidate are
  **unmapped**; they are listed with the reason and counted. No entry is mapped by hand.
- **Chromatin regulator (secondary, definition S1a).** HGNC ID present in EpiFactors v2.1 `EpiGenes_main.csv`
  (column `HGNC_ID`, prefixed `HGNC:`; if that ID is not an Approved HGNC record, fall back to `GeneID` = Entrez ID
  via the HGNC file; otherwise unmapped and counted). Sensitivity definitions: S1b = S1a without entries whose
  `Function` is only RNA modification (every comma-separated function term starts with "RNA modification");
  S1c = S1a plus `EpiGenes_histones.csv` plus `EpiGenes_lncrnas.csv`.
- **Episignature gene (secondary).** Gene named in the column "Underlying gene or region" of Table 1 of Levy et al.
  2022, parsed from the JATS XML. Cell text is split on comma, semicolon, slash and " and "; each token is mapped to
  HGNC by approved symbol, then unique previous symbol, then unique alias. Tokens that are chromosomal regions or
  do not map are kept as non-gene rows and counted. The number of table rows is checked against the XML itself.
- **M0 disease-gene universe.** Approved protein-coding HGNC records with a non-empty `gencc` field, exactly as in
  `amc_sc.m0.run` (N = 6,053 in `results/m0/overlap_enrichment.csv`; a test checks the recomputed N).
- **Covariates.** `amc_sc.m0.design` on the 441 AMC genes: complete cases for CDS length, LOEUF (gnomAD v2.1.1),
  publication count and GTEx tau; z-scores of log10 CDS, log10(1 + publications), tau and LOEUF computed within the
  complete-case set. Unchanged from M0.

### 1.4 Primary test (one)
- **Population.** All 441 AMC genes (229 intersection, 212 AMC-only), every locus group.
- **Table.** 2 x 2: set (intersection / AMC-only) by imprinted (primary definition, yes / no).
- **Test.** Fisher exact test, two-sided (`scipy.stats.fisher_exact`, alternative two-sided).
- **Effect.** Conditional maximum-likelihood odds ratio (imprinted odds in the intersection over AMC-only) with
  the exact conditional 95% interval (`scipy.stats.contingency.odds_ratio(kind="conditional")`).
- **Direction for 'supported'.** Odds ratio > 1 (imprinted genes more frequent in the intersection) and raw
  two-sided p < 0.05. A two-sided p < 0.05 with odds ratio < 1 is reported as 'not supported' with a note.
- **Covariates.** The roadmap fixes the primary test as an unadjusted Fisher test. The covariate-adjusted
  estimate (Firth logistic model of M0, `amc_sc.m0.contrast_one`, complete cases) is reported next to it as the
  pre-specified adjusted companion; it is not the primary p-value.
- **Minimum sample size.** Let m be the number of imprinted genes (primary definition) among the 441 AMC genes.
  The test is **not assessable if m < 6**. Reason, from the margins alone: with 229 and 212 genes, the most
  extreme table in the pre-stated direction (all m imprinted genes in the intersection) has two-sided
  p = 0.062 for m = 5 and p = 0.031 for m = 6, so below six imprinted genes no outcome could support the
  hypothesis. The code recomputes this threshold and a test checks that it equals 6.

### 1.5 Secondary and exploratory analyses (uncorrected p-values, labelled)
1. Adjusted companion of the primary test: Firth log-odds of the imprinted indicator, naive and adjusted for the
   four M0 covariates, on complete cases. Run only if the indicator is not constant in the complete-case set.
2. Second reference (fixed by the roadmap): imprinted-gene content of each set (intersection, AMC-only, all AMC,
   scoliosis-only, all scoliosis) against the M0 disease-gene universe: genes of the set inside the universe
   versus the rest of the universe, two-sided Fisher test, conditional odds ratio, exact 95% interval, fold
   enrichment. The same table against all approved HGNC protein-coding genes is given as context.
3. Sensitivity of the imprinting contrast to the definition: (a) Imprinted or Predicted; (b) Imprinted,
   protein-coding genes only. `Predicted` alone is also tabulated per set.
4. Chromatin regulators (S1a, S1b, S1c): intersection versus AMC-only, Firth model naive and covariate-adjusted
   as in M0 (run when the indicator is not constant among complete cases; flagged 'sparse' when fewer than 10
   genes carry it); two-sided Fisher test on all 441 genes; each set against the disease-gene universe as in 2.
5. Episignature table: every list gene (all three sets) named in Levy et al. 2022 Table 1, with syndrome,
   signature and OMIM number; counts per set; exploratory two-sided Fisher test intersection versus AMC-only.
6. Scoliosis-only context: counts of imprinted, predicted, chromatin-regulator and episignature genes in the
   scoliosis-only and all-scoliosis sets; a table of the seven named non-coding entries at imprinted loci (H19,
   KCNQ1OT1, SNHG14, SNORD115-1, SNORD116-1, PWAR1, PWRN1; looked up in HGNC by approved symbol, then handled by
   HGNC ID) with locus group, set and Geneimprint status; and the list of all list genes at Geneimprint
   'Imprinted' or 'Predicted' status.
7. Power: minimum detectable odds ratio of the primary test, conditional on the observed margins (229, 212, m):
   the smallest odds ratio > 1 at which the two-sided Fisher test at alpha = 0.05 has power >= 0.80 under Fisher's
   non-central hypergeometric distribution (bisection on log odds ratio in [0, ln 1e6]); 'not attainable' if the
   power stays below 0.80 at the upper bound. The mirror value for odds ratios < 1 is also given. Power at odds
   ratios 2, 3, 5 and 10 is tabulated.

### 1.6 Fixed constants
alpha = 0.05; power target 0.80; minimum m = 6; sparse flag < 10 genes; seed 42 (no random step is planned).

### 1.7 Limits stated in advance
- No patient methylation data: enrichment, not mechanism.
- Imprinted-gene lists are small (131 Geneimprint entries with status Imprinted before mapping), so the test has
  little power whatever the outcome.
- Geneimprint has no versioned release; the retrieved page is hashed. Its statuses are curator calls.
- Levy et al. 2022 describes the EpiSign v3 state (end of 2021); episignatures published later are not in the
  table, so absence from it is 'not assessed after 2021', not absence of an episignature.
- Imprinted non-coding genes have no CDS length or LOEUF and drop out of the covariate-adjusted model.

## 2. Deviations from the design

### D1 — lenient Geneimprint mapping added as a sensitivity analysis (logged 2026-11-30T01:33:30+00:00 UTC)
- **What was seen.** Only the mapping audit of the catalogues (Geneimprint rows to HGNC IDs; EpiFactors and
  episignature rows to HGNC IDs). **No join with the gene sets had been made and no count per set was known.**
- **Finding.** Under the pre-registered rules 8 of 281 Geneimprint rows are unmapped, 5 of them with status
  'Imprinted': `SLC22A2*` and `SLC22A3*` (the trailing asterisk is part of the cell text on the page),
  `SNORD115@` and `SNORD116` (cluster-level entries; HGNC has members SNORD115-1..48 and SNORD116-1..30, and no
  record for the cluster), and `PWCR1` (no HGNC record under that symbol).
- **Change.** The pre-registered mapping is kept unchanged for the primary test and for every pre-specified
  secondary analysis. One sensitivity definition is added and labelled post hoc: `imprinted_lenient` =
  the same rules after stripping trailing `*` / `@` from the Geneimprint symbol, plus expansion of a still
  unmapped entry whose stripped symbol S is the stem of approved HGNC symbols `S-<number>` on the same chromosome
  to all those members. It is used (i) in one extra row of `imprinting_contrast.csv` and of the per-set summary,
  and (ii) in the table of the seven named non-coding entries, which would otherwise show the snoRNA cluster
  members as absent from Geneimprint although the clusters are listed there as 'Imprinted'.
- **Results seen before the change?** No outcome results. The mapping audit had been seen.

### D2 — EpiFactors ID audit column (logged 2026-11-30T01:33:30+00:00 UTC, before any join)
- 123 EpiFactors rows carry a symbol that differs from the current approved symbol of their HGNC ID (renamed
  genes, and a few typographical differences in the symbol column). The pre-registered rule maps by HGNC ID and is
  unchanged. A column `id_discordant` was added to the mapping audit to flag rows whose HGNC ID and Entrez ID point
  to different genes (1 row, lncRNA table: SPAG5-AS1). 37 of 124 lncRNA rows have no HGNC or Entrez ID in
  EpiFactors and are unmapped; they affect definition S1c only.

### D3 — post hoc exploratory contrast inside the catalogue (logged 2026-11-30T01:37:31+00:00 UTC, AFTER results were seen)
- **What was seen.** All pre-specified results, including the set-versus-universe tables, in which chromatin
  regulators and episignature genes are over-represented in the scoliosis-only set relative to the M0
  disease-gene universe.
- **Why.** The universe comparison cannot be adjusted for the M0 covariates, because covariates exist only for the
  1,116 list genes. To see whether the scoliosis-only signal survives adjustment, one contrast was added:
  scoliosis-only genes versus all AMC genes inside the catalogue, Firth model naive and adjusted for the four M0
  covariates (`amc_sc.m0.design` on all list genes, complete cases), for the flags imprinted, imprinted or
  predicted, chromatin regulator (S1a, S1b) and episignature. Output: `results/m13/posthoc_scoliosis_only_vs_amc.csv`.
- **Status.** Post hoc, exploratory, uncorrected; it is not part of the primary or pre-specified secondary analyses
  and must not be reported as a confirmatory test.

### D4 — margin-only power table added (code added about 01:43 UTC, logged 2026-11-30T01:45:26+00:00 UTC, after results were seen)
- With m = 5 the pre-specified minimum detectable odds ratio is 'not attainable'. To make the limit usable for
  later steps, `results/m13/power_by_m.csv` tabulates the minimum detectable odds ratio and the power at odds
  ratios 2, 3, 5, 10 for m = 5, 6, 8, 10, 15, 20, 30 imprinted AMC genes. It depends on the set sizes (229, 212)
  only and uses no outcome data. Descriptive; no test.

## 3. Results (runner `amc_sc.m13.run`, written 2026-11-30T01:45:26+00:00 UTC)

The tables and most values below were written by code from the files under `results/m13/`; the few numbers typed in
the prose were checked against the same files. P-values other than the primary one are secondary or exploratory
and uncorrected.

### 3.1 Catalogues and mapping
- **Geneimprint** (retrieved 2026-11-30, SHA-256 `0a818ddabc54130f…`):
  281 rows; status Imprinted 131, Predicted 104.
  Mapped by rule: approved symbol 247, previous symbol 23,
  alias 3; **unmapped 8**
  (5 Imprinted: SLC22A2*, SLC22A3*, SNORD115@, SNORD116, PWCR1; 2 Predicted; 1 Unknown;
  listed in `geneimprint_unmapped.csv`). Imprinted HGNC genes: 126; Predicted (not Imprinted): 99.
  Under the lenient mapping of D1: 205 imprinted HGNC genes (the two SLC22A genes and 78 snoRNA cluster members added).
- **EpiFactors v2.1**: main 801 rows -> 796 HGNC genes (all mapped by HGNC ID);
  histones 101 rows, all mapped; lncRNAs 124 rows, 37 without any ID (unmapped).
- **Episignatures** (Levy et al. 2022, Table 1): 57 table rows, equal to the 57 episignatures
  stated in the abstract of the same XML (check in the gate). 71 tokens: 62 approved symbols,
  1 previous symbol (HIST1H1E -> H1-4), 8 chromosomal regions (not genes), 0 unmapped;
  53 distinct HGNC genes.
- **M0 disease-gene universe** recomputed: N = 6053 (equal to M0); HGNC protein-coding genes: 19299.

### 3.2 Primary test — outcome: **not assessable**
- Imprinted genes among the 441 AMC genes: **m = 5** (3 of 229 in the intersection:
  IGF2, MAGEL2, UBE3A; 2 of 212 AMC-only: GLI3, KCNK9).
- The design requires m >= 6. With m = 5 the test is **not assessable**: 5 imprinted gene(s) among the 441 AMC genes; the design requires at least 6 (below that, no allocation in the pre-stated direction reaches p < 0.05).
  No p-value is reported for the primary test (`p_value: null`).
- Descriptive only (not a test result): odds ratio 1.39, exact 95% interval 0.16 – 16.83,
  two-sided Fisher p = 1.00. Firth model on 437 complete cases (5 imprinted):
  naive odds ratio 1.29 [0.22, 7.70], p = 0.76;
  adjusted for the four M0 covariates 0.97 [0.16, 5.90], p = 0.97.
- **Minimum detectable odds ratio** (power 0.80, alpha 0.05, conditional on 229 / 212 / m = 5): **not attainable for
  odds ratios > 1**. The only table that rejects is k = 0 (all five imprinted genes AMC-only), so the test could
  only ever detect depletion in the intersection (odds ratio <= 0.041). Power at odds ratio 2, 3, 5, 10:
  0.0031, 0.0007, 0.00009, 0.000004.
- Margin-only table (D4), `power_by_m.csv`:

| m imprinted AMC genes | smallest k in intersection with p < 0.05 (OR > 1) | minimum detectable OR (> 1) | power at OR 2 | OR 3 | OR 5 | OR 10 |
|---|---|---|---|---|---|---|
| 5 | – | not attainable | 0.003 | 0.001 | 0.000 | 0.000 |
| 6 | 6 | 25.0 | 0.100 | 0.195 | 0.355 | 0.582 |
| 8 | 8 | 33.7 | 0.047 | 0.111 | 0.249 | 0.483 |
| 10 | 9 | 10.5 | 0.119 | 0.266 | 0.508 | 0.785 |
| 15 | 12 | 5.2 | 0.236 | 0.491 | 0.786 | 0.963 |
| 20 | 15 | 3.8 | 0.329 | 0.644 | 0.907 | 0.994 |
| 30 | 22 | 3.5 | 0.310 | 0.687 | 0.950 | 0.999 |

### 3.3 Imprinting: intersection versus AMC-only, all definitions (`imprinting_contrast.csv`)
| definition | intersection | AMC-only | Fisher OR [exact 95% CI] | p Fisher | Firth naive OR (p) | Firth adjusted OR [95% CI] | p adjusted |
|---|---|---|---|---|---|---|---|
| primary definition: Geneimprint 'Imprinted' (primary) | 3 / 229 | 2 / 212 | 1.39 [0.16, 16.83] | 1.000 | 1.29 (0.760) | 0.97 [0.16, 5.90] | 0.967 |
| sensitivity: 'Imprinted' or 'Predicted' (secondary) | 5 / 229 | 3 / 212 | 1.55 [0.30, 10.13] | 0.726 | 1.45 (0.585) | 1.25 [0.29, 5.34] | 0.747 |
| 'Predicted' only (secondary) | 2 / 229 | 1 / 212 | 1.86 [0.10, 110.19] | 1.000 | 1.53 (0.676) | 1.64 [0.16, 17.23] | 0.627 |
| sensitivity: 'Imprinted', protein-coding genes only (secondary) | 3 / 228 | 2 / 211 | 1.39 [0.16, 16.82] | 1.000 | not run | not run | – |
| post hoc (deviation D1): 'Imprinted' with lenient symbol mapping (post hoc) | 3 / 229 | 2 / 212 | 1.39 [0.16, 16.83] | 1.000 | 1.29 (0.760) | 0.97 [0.16, 5.90] | 0.967 |

No definition changes the picture; the lenient mapping (D1) adds no AMC gene. 'Predicted' genes among AMC genes:
FUCA1, LMX1B, PEX10.

### 3.4 Second reference: imprinted genes against the M0 disease-gene universe (`imprinting_vs_universe.csv`)
Universe N = 6053, flagged in universe K = 35.

| set | flagged / set genes in universe | expected | fold | OR | exact 95% CI | p (Fisher, two-sided) |
|---|---|---|---|---|---|---|
| intersection | 3 / 228 | 1.32 | 2.28 | 2.41 | 0.47 – 7.80 | 0.144 |
| amc_only | 2 / 194 | 1.12 | 1.78 | 1.84 | 0.21 – 7.28 | 0.310 |
| all_amc | 5 / 422 | 2.44 | 2.05 | 2.24 | 0.67 – 5.87 | 0.093 |
| scoliosis_only | 6 / 660 | 3.82 | 1.57 | 1.70 | 0.57 – 4.18 | 0.268 |
| all_scoliosis | 9 / 888 | 5.13 | 1.75 | 2.02 | 0.83 – 4.47 | 0.088 |

Context, all approved HGNC protein-coding genes. Universe N = 19299, flagged in universe K = 89.

| set | flagged / set genes in universe | expected | fold | OR | exact 95% CI | p (Fisher, two-sided) |
|---|---|---|---|---|---|---|
| intersection | 3 / 228 | 1.05 | 2.85 | 2.94 | 0.59 – 9.00 | 0.088 |
| amc_only | 2 / 211 | 0.97 | 2.06 | 2.09 | 0.25 – 7.87 | 0.254 |
| all_amc | 5 / 439 | 2.02 | 2.47 | 2.57 | 0.81 – 6.30 | 0.052 |
| scoliosis_only | 7 / 667 | 3.08 | 2.28 | 2.40 | 0.93 – 5.20 | 0.034 |
| all_scoliosis | 10 / 895 | 4.13 | 2.42 | 2.62 | 1.21 – 5.10 | 0.008 |

Reading: against the disease-gene universe no set shows an imprinted-gene excess whose interval excludes 1
(point estimates 1.7 to 2.4, counts of 2 to 9 genes). The larger odds ratios against all protein-coding genes
mix in the general excess of disease genes among list genes that M0 documented, and are not adjusted for it.

### 3.5 Chromatin regulators (EpiFactors)
Intersection versus AMC-only (`chromatin_regulator_contrast.csv`):

| definition | intersection | AMC-only | Fisher OR [exact 95% CI] | p Fisher | Firth naive OR (p) | Firth adjusted OR [95% CI] | p adjusted |
|---|---|---|---|---|---|---|---|
| S1a: EpiFactors v2.1 main table (secondary) | 12 / 229 | 12 / 212 | 0.92 [0.37, 2.30] | 1.000 | 0.91 (0.824) | 0.68 [0.28, 1.61] | 0.366 |
| S1b: main table without RNA-modification-only entries (secondary) | 11 / 229 | 12 / 212 | 0.84 [0.33, 2.14] | 0.831 | 0.84 (0.669) | 0.61 [0.25, 1.48] | 0.266 |
| S1c: main + histones + lncRNAs (secondary) | 13 / 229 | 12 / 212 | 1.00 [0.41, 2.47] | 1.000 | 0.91 (0.824) | 0.68 [0.28, 1.61] | 0.366 |

Against the M0 disease-gene universe (`chromatin_regulator_vs_universe.csv`), definition S1a.
Universe N = 6053, flagged in universe K = 336.

| set | flagged / set genes in universe | expected | fold | OR | exact 95% CI | p (Fisher, two-sided) |
|---|---|---|---|---|---|---|
| intersection | 12 / 228 | 12.66 | 0.95 | 0.94 | 0.47 – 1.71 | 1.000 |
| amc_only | 11 / 194 | 10.77 | 1.02 | 1.02 | 0.50 – 1.90 | 0.874 |
| all_amc | 23 / 422 | 23.43 | 0.98 | 0.98 | 0.60 – 1.52 | 1.000 |
| scoliosis_only | 64 / 660 | 36.64 | 1.75 | 2.02 | 1.49 – 2.70 | 5.23e-06 |
| all_scoliosis | 76 / 888 | 49.29 | 1.54 | 1.77 | 1.33 – 2.31 | 6.49e-05 |

Chromatin regulators are not more frequent in the intersection than in AMC-only genes (adjusted odds ratio below
1, interval wide), and neither AMC set differs from the disease-gene universe. The scoliosis-only set carries
64 chromatin regulators of 675 genes and is enriched against the disease-gene universe. That comparison cannot
be covariate-adjusted (D3 gives an adjusted within-catalogue contrast).

### 3.6 Episignatures (Levy et al. 2022, Table 1; `episignature_list_genes.csv`)
- Intersection (4): ATRX (ATRX), EZH2 (PRC2), NSD1 (Sotos), PQBP1 (RENS1).
- AMC-only (1): KAT6B (GTPTS/SBBYSS).
- Scoliosis-only (21): ARID1A (BAFopathy/CSS_c.6200a), ARID1B (BAFopathy/CSS_c.6200a), CHD7 (CHARGE), CREBBP (MKHK_ID4a/RSTS/RSTS1), DNMT3A (TBRS), EED (PRC2), EP300 (MKHK_ID4a/RSTS/RSTS2), H1-4 (RMNS), KANSL1 (KDVS), KDM6A (Kabuki), KMT2D (Kabuki), PHF6 (BFLS), SETD2 (LLS), SETD5 (MRD23), SMARCA2 (BAFopathy/BISS), SMARCA4 (BAFopathy/CSS4_c.2656a), SMARCB1 (BAFopathy), SMC1A (CdLS), SMS (MRXSSR), SOX11 (CSS9), YARS2 (MLASA2).
- Exploratory contrast intersection versus AMC-only (`episignature_contrast.csv`): 4 versus 1; Fisher odds ratio
  3.74 [0.37, 185.6], p = 0.37; Firth adjusted 1.87 [0.24, 14.66], p = 0.50.
- Against the disease-gene universe (`episignature_vs_universe.csv`). Universe N = 6053, flagged in universe K = 53.

| set | flagged / set genes in universe | expected | fold | OR | exact 95% CI | p (Fisher, two-sided) |
|---|---|---|---|---|---|---|
| intersection | 4 / 228 | 2.00 | 2.00 | 2.10 | 0.55 – 5.82 | 0.138 |
| amc_only | 1 / 194 | 1.70 | 0.59 | 0.58 | 0.01 – 3.41 | 1.000 |
| all_amc | 5 / 422 | 3.70 | 1.35 | 1.39 | 0.43 – 3.51 | 0.416 |
| scoliosis_only | 21 / 660 | 5.78 | 3.63 | 5.50 | 3.00 – 9.91 | 4.87e-08 |
| all_scoliosis | 25 / 888 | 7.78 | 3.22 | 5.31 | 2.96 – 9.50 | 1.56e-08 |
- The table is the EpiSign v3 state of 2021; a list gene absent from it is 'not assessed after 2021'.

### 3.7 Scoliosis-only context and the seven named non-coding entries
- Scoliosis-only (675 genes): imprinted 9 (GLIS3, GNAS, H19, KCNQ1OT1, MKRN3, NDN, NPAP1, SNRPN, WT1); predicted 7
  (DVL1, FGFRL1, FOXG1, NKX6-2, PRDM16, USB1, ZIC1); lenient mapping 11 (adds SNORD115-1 and SNORD116-1).
- `scoliosis_only_noncoding_imprinted_loci.csv`: all seven entries (H19, KCNQ1OT1, SNHG14, SNORD115-1, SNORD116-1,
  PWAR1, PWRN1) are approved HGNC non-coding RNA genes in the scoliosis-only set. Geneimprint lists H19 and KCNQ1OT1
  as 'Imprinted' under the pre-registered mapping; SNORD115-1 and SNORD116-1 are reached only through the cluster
  entries (D1); SNHG14, PWAR1 and PWRN1 (all at 15q11.2 in HGNC) have no Geneimprint row that maps to them
  (Geneimprint's `PWCR1` row could not be mapped to any HGNC record). So 2 of 7 are imprinted by the pre-registered
  definition, 4 of 7 with D1, and 3 of 7 are not in the catalogue although they lie in the Prader-Willi / Angelman
  imprinted domain. This is a limit of the catalogue, not evidence that they are not imprinted.
- 6 of the 9 scoliosis-only imprinted entries and 3 of the 5 AMC imprinted genes lie in two bands
  (11p15.5 and 15q11.2, HGNC locations); genes of one imprinted domain are not independent observations.

### 3.8 Post hoc exploratory (D3): scoliosis-only versus all AMC genes inside the catalogue
`posthoc_scoliosis_only_vs_amc.csv`; Firth model, complete cases of all list genes (n = 1093).

| flag | scoliosis-only | AMC | naive OR [95% CI] | p naive | adjusted OR [95% CI] | p adjusted |
|---|---|---|---|---|---|---|
| imprinted | 6 / 656 | 5 / 437 | 0.79 [0.24, 2.59] | 0.680 | 0.82 [0.25, 2.75] | 0.742 |
| imprinted_or_predicted | 13 / 656 | 8 / 437 | 1.06 [0.44, 2.57] | 0.895 | 1.11 [0.45, 2.72] | 0.815 |
| chromatin_regulator | 62 / 656 | 24 / 437 | 1.77 [1.09, 2.89] | 0.016 | 1.60 [0.96, 2.68] | 0.063 |
| chromatin_regulator_no_rna_mod | 59 / 656 | 23 / 437 | 1.76 [1.07, 2.89] | 0.021 | 1.61 [0.96, 2.72] | 0.064 |
| episignature_levy2022 | 21 / 656 | 5 / 437 | 2.66 [1.02, 6.96] | 0.028 | 2.42 [0.91, 6.44] | 0.054 |

After adjustment for publication count, CDS length, tau and LOEUF the chromatin-regulator and episignature excess
of the scoliosis-only set over AMC genes is attenuated and its interval includes 1. Post hoc; not confirmatory.

### 3.9 Gate
`python scripts/gate.py m13`: 35 tests, 0 failures, 0 errors, 0 skipped; gate passed = True.
Runner is offline (network calls are blocked in the test) and byte-identical on a second run (hashes of all files
under `results/m13/` and `data/processed/m13_*`; also checked in two fresh processes with `scripts/hash_results.py`).

## 4. Statistical caveats and limits
1. The primary test is not assessable; this is neither support nor evidence of absence. With five imprinted AMC
   genes no odds ratio above 1 is detectable at any power.
2. Enrichment only: no patient methylation data, no allele-of-origin data, no mechanism.
3. Geneimprint is unversioned and curator-based; 5 of 131 'Imprinted' rows could not be mapped under the
   pre-registered rules (2 because of a trailing asterisk, 2 cluster entries, 1 without an HGNC record). None of the
   recoverable ones is an AMC gene (D1 row of the contrast table is identical to the primary row).
4. The Otago imprinted-gene catalogue was not retrieved (host blocked, not requested), so the imprinted definition
   rests on one catalogue.
5. Set-versus-universe tests are unadjusted for the M0 covariates (covariates exist only for list genes). The
   scoliosis list of Latypova et al. draws on phenotype annotations of syndromes; scoliosis is annotated in many
   chromatin-regulator neurodevelopmental syndromes, so the enrichment may reflect how the list was built.
6. Episignature catalogue: one paper (EpiSign v3, 2021); later episignatures are not assessed.
7. All p-values in sections 3.3 to 3.8 are uncorrected secondary, exploratory or post hoc values.

## 5. Files
- Code: `src/amc_sc/epigenetics.py`, `src/amc_sc/m13.py`, `tests/test_m13.py`. No existing module was changed;
  `data/raw/MANIFEST.json` gained 9 entries through the fetch adapter (copy: `data/raw/MANIFEST_m13_entries.json`).
- Raw cache (1.4 MB): `data/raw/external/geneimprint/genes_by_species_Homo_sapiens.html`,
  `data/raw/external/epifactors/v2.1_EpiGenes_{main,histones,lncrnas}.csv`, `epifactors/{index,description,genes}.html`
  (provenance pages), `data/raw/external/europepmc/PMC8756545_levy2022_{fulltext.xml,meta.json}`.
- Probe log: `data/raw/m13_probe_log.json`. No new package was installed (no `requirements_m13.txt`).
- Intermediates: `data/processed/m13_geneimprint_hgnc.parquet`, `m13_geneimprint_hgnc_lenient.parquet`,
  `m13_epifactors_hgnc.parquet`, `m13_episignature_catalogue.parquet`, `m13_gene_annotations.parquet`
  (1,116 genes with all flags, keyed by HGNC ID).
- Results: `results/m13/` (17 files), gate record `results/gates/m13.json`.
