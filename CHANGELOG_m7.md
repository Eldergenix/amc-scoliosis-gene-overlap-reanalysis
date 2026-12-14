# CHANGELOG_m7 — M7 Allele-mechanism contrast

Track log for step M7 of NEXT_STEPS_POST_M6.md. Results are appended below the design; the design section is not
edited after its timestamp (later changes are listed under "Deviations").

## 1. Design (pre-registration)

**Design logged (UTC): 2026-11-29T22:50:54Z**

State of knowledge when this section was written. Read: `src/amc_sc/mechanism.py`, `causal.py` constants,
`m0.py`, `stats.py`, the column list and the *marginal* counts of `results/m5/mechanism_annotations.csv`
(calls 297 / 11 / 39 / 94; has_gof_evidence 31; has_dn_evidence 21; either 50), the vocabularies (mode-of-inheritance
terms, classification terms, submitters) of the complete GenCC, ClinGen and Gene2Phenotype files, and
`results/m0/m0_summary.json` (437 complete cases). **Not done before this timestamp:** no cross-tabulation of any
predictor with the partition (intersection vs AMC-only), no model fit, no join of inheritance data to the gene sets.

### 1.1 Question
Among the 441 AMC genes of the harmonized Latypova catalogue, does the way a gene breaks (loss of function, gain of
function, dominant-negative) or its inheritance mode predict whether the gene is also on the scoliosis list
(intersection, n = 229) or not (AMC-only, n = 212)?

### 1.2 Data sources
| Source | File (data/raw/external/) | Use |
|---|---|---|
| M5 mechanism table | `results/m5/mechanism_annotations.csv` (built by `amc_sc.mechanism.mechanism_table`) | mechanism flags, ClinVar counts |
| Gene2Phenotype, all panels (cached at M5) | `g2p/G2P_all_panels.csv.gz` | allelic requirement; which genes G2P has assessed |
| GenCC submissions export | `gencc/gencc_submissions.tsv.gz` (new) | mode of inheritance per gene-disease submission |
| ClinGen gene-disease validity | `clingen/clingen_gene_validity.csv.gz` (new) | mode of inheritance per curation |
| M0 covariates | `data/processed/gene_covariates.parquet` | publication count, CDS length, tau, LOEUF (gnomAD v2.1.1) |

How the M5 columns were derived (from `mechanism.py`, unchanged here):
- `has_gof_evidence` / `has_dn_evidence`: true if a Gene2Phenotype record of confidence definitive / strong / moderate has
  molecular mechanism "gain of function" / "dominant negative" (G2P's own mechanism field; most are flagged
  "inferred" by G2P), **or** if one of six hand-curated literature quotes assigns that class. The curated quotes cover
  only CHRNG (LoF), MYH3 (GoF, LoF), TNNI2 (GoF), PIEZO2 (GoF). ClinVar contributes to loss-of-function only.
- `has_lof_evidence`: G2P "loss of function", or the ClinVar rule (>= 10 P/LP records with >= 1 review star and
  truncating share >= 0.50), or a curated quote.
- `call`: "mixed" if DN or (LoF and GoF); "+1" if GoF only; "-1" if LoF only; "unknown" otherwise.
- `clinvar_truncating_share`: truncating (nonsense, frameshift, splice donor/acceptor) share of P/LP records
  (>= 1 star, GENEINFO naming exactly one gene) in the ClinVar GRCh38 VCF extract cached at M5.

All joins are by HGNC ID (GenCC `gene_curie`, ClinGen `GENE ID (HGNC)`, G2P `hgnc id`).

### 1.3 Variables
- **Outcome** y = 1 for partition `amc_sc_intersection`, 0 for `amc_only` (`in_S` among `in_A` genes).
- **Analysis set**: AMC genes with complete M0 covariates, built with `amc_sc.m0.design` (complete cases on CDS
  length, LOEUF, publication count, tau; covariates log10 CDS, log10(1 + publications), tau, LOEUF, each z-scored
  within the analysis set). Expected n = 437. A model fitted on a subset re-uses the z-scores of the 437-gene set
  (no re-standardization), so coefficients stay comparable.
- **Primary predictor** x = 1 if `has_gof_evidence` or `has_dn_evidence` is true in the M5 table, else 0.
  **Genes with unknown mechanism (call = "unknown", 94 genes) enter the primary model with x = 0**: the predictor is
  "evidence of a gain-of-function or dominant-negative mechanism was found in the sources" versus "none found", which
  is the yes/no definition of the roadmap. Their handling is varied in sensitivity analyses S1 and S2.
- **Inheritance mode** (gene level, over all curated disease entities of the gene, not only AMC or scoliosis
  entities). Qualifying records: GenCC classification Definitive / Strong / Moderate (any submitter); ClinGen
  classification Definitive / Strong / Moderate; G2P confidence definitive / strong / moderate. Mapping of terms:
  AR = GenCC HP:0000007, ClinGen "AR", G2P "biallelic_autosomal"; AD = GenCC HP:0000006, ClinGen "AD", G2P
  "monoallelic_autosomal"; XL = GenCC HP:0001417 / HP:0001419 / HP:0001423, ClinGen "XL", G2P "monoallelic_X*";
  semidominant (GenCC HP:0032113, ClinGen "SD") sets both AD and AR; mitochondrial, Y-linked, digenic,
  unknown / undetermined set nothing. A gene's flags are the union over the three sources. Class: `XL` if any XL
  flag; else `AD_AR` ("both") if AD and AR; else `AD`; else `AR`; else `unknown`. A second class,
  `inheritance_class_incl_supportive`, also admits GenCC "Supportive" records (Orphanet) and is used in one
  sensitivity fit. GenCC contains submissions from ClinGen and G2P, so the three sources are not independent; the
  per-source columns are kept so that later steps can separate them.
- **Truncating share**: `clinvar_truncating_share` for genes with `clinvar_n_plp` >= 10 (the M5 minimum), z-scored
  within the genes used.
- **Pure gain of function**: call = "+1" (11 genes).
- **G2P-assessed**: gene has >= 1 G2P record of confidence definitive / strong / moderate (any mechanism value,
  including "undetermined").
- **Database-only predictor**: x recomputed from Gene2Phenotype records alone (no curated literature quotes).

### 1.4 Primary test (one)
Firth-penalized logistic regression of y on [intercept, z_log_cds, z_log_pubmed, z_tau, z_loeuf, x] in the analysis
set. Reported: odds ratio exp(beta_x), 95% interval by profile penalized likelihood, penalized likelihood-ratio test
p-value (1 df, penalty from the full design for the constrained fit, Heinze & Schemper 2002), n. **Two-sided.**
"Supported" = raw p < 0.05 (either direction; the direction is reported). The p-value is not corrected here.
**Not assessable** if the analysis set has fewer than 100 genes, if fewer than 10 genes have x = 1 or fewer than 10
have x = 0 in the analysis set, or if the fit does not converge. The same model without covariates is reported next
to it (rule 6), labelled unadjusted.

### 1.5 Secondary analyses (all p-values uncorrected, labelled secondary)
- S1. Primary model with the genes of call "unknown" dropped.
- S2. Primary model with an extra indicator for call "unknown" (separate level; reference = known mechanism without
  GoF/DN evidence).
- S3. Primary model restricted to G2P-assessed genes.
- S4. Primary model with the database-only predictor (addresses that the curated literature quotes were collected
  for a few genes chosen for their role in the paper, i.e. not blind to the outcome).
- S5. Components: `has_gof_evidence` alone and `has_dn_evidence` alone as predictors (two models).
- S6. Pure gain of function (call "+1") versus all other genes; with exact power of the unadjusted Firth
  likelihood-ratio test at alpha 0.05 two-sided for true odds ratios 2, 3, 5, 8 and 1/2, 1/3, 1/5, 1/8, given the
  observed group sizes and the overall intersection share of the analysis set as the reference-group probability
  (complete enumeration of the two binomials, no simulation), and the smallest odds ratio > 1 with power >= 0.80 on
  the grid 1.0 to 50 in steps of 0.25 (the same power calculation is reported for the primary predictor).
- S7. Inheritance mode: (a) Firth model with indicators AD, XL, AD_AR (reference AR) plus covariates among genes
  with a known class, per-level odds ratios with profile intervals and a joint 3-df penalized likelihood-ratio test;
  a level with fewer than 5 genes is not estimated and its genes are left out of that model; (b) the same with
  "unknown" as a fifth level (all genes); (c) binary "any dominant inheritance" (AD or AD_AR) versus AR or XL among
  genes with a known class; (d) model (a) with `inheritance_class_incl_supportive`.
- S8. Truncating share (per SD) among genes with >= 10 ClinVar P/LP records, with covariates; unadjusted alongside.
- S9. Primary model plus inheritance class (levels as in S7b) as additional adjustment, because dominant-negative and
  gain-of-function mechanisms are tied to dominant inheritance.
- S10. Primary model without the publication covariate.

### 1.6 Required caveat analysis (ascertainment)
Association between the primary predictor and publication count in the analysis set: medians by group, Mann-Whitney
U test, Firth logistic regression of x on z_log_pubmed (alone, and with the other three covariates), share of x = 1
by publication-count quartile; the same for "any mechanism evidence" (call != "unknown"). Together with S3, S4, S10
and the unadjusted estimate these decide the plain-language statement on whether the primary estimate could be an
ascertainment effect.

### 1.7 Fixed constants
alpha 0.05; seed 42 (no stochastic step is planned); classification and confidence sets as in 1.3; minimum counts
as in 1.4 and S7; ClinVar minimum 10 P/LP records (M5 constant); power grid as in S6. Nothing is tuned.

### 1.8 Reusable output
`data/processed/m7_gene_mechanism_inheritance.parquet`, one row per AMC gene keyed by `hgnc_id`, with mechanism
flags, inheritance flags per source, inheritance classes and source columns; `data/processed/m7_inheritance_records.parquet`
(long form, one row per qualifying source record of an AMC gene).

### 1.9 Network probes before the design (all logged; no outcome data involved)
| UTC | Host | Result |
|---|---|---|
| 2026-11-29T22:43:00Z | search.thegencc.org | blocked by the allowlist (proxy 403); access requested and granted by the user |
| 2026-11-29T22:46:21Z | search.thegencc.org | redirects to thegencc.org, blocked (proxy 403); access requested and granted |
| 2026-11-29T22:47:34Z | search.thegencc.org -> thegencc.org | HTTP 200, text/tab-separated-values, 27,536,251 bytes |
| 2026-11-29T22:43:00Z | search.clinicalgenome.org | tunnel opened, TLS verification failed against the sandbox CA bundle ("unable to get local issuer certificate") |
| 2026-11-29T22:46:22Z | search.clinicalgenome.org | HTTP 200 with certificate verification against the certifi root store shipped in the conda environment (verification stays on; it was never disabled) |
| 2026-11-29T22:45Z | clinicalgenome.org | one diagnostic request, blocked (proxy 403); not needed, not requested |
| — | www.ebi.ac.uk (Gene2Phenotype) | not probed: the M5 cache file is used as instructed |

## 2. Execution log

- 2026-11-29T22:43-22:48Z: probes and downloads (table 1.9; machine-readable copy `data/raw/m7_network_probes.json`).
  GenCC export: 27,536,251 bytes, upstream SHA-256 `21367bbba6500e0910bd76330fd479a3d77a4ba965de959029c3669d3b152830`
  (31,856 submissions, latest run date 2026-11-29).
  ClinGen gene-validity export: 1,142,445 bytes, upstream SHA-256 `c223acfd441e126dd7eb2cd58368a0d3513f88d60b4a38eaa39b31cdcc39141e`
  (3,741 curations, file created 2026-11-29).
  Gene2Phenotype: M5 cache file, upstream SHA-256 `c2669a4bcf17256400390925d64f5a1ae5386b35776843ed35c95f6097bfee18` (3,860 records).
  All three are complete files; nothing was filtered or subsampled. Every source gene ID is an approved HGNC ID.
- 22:50:54Z: design logged (section 1; snapshot saved as artifact version 8d271321 before any model was fitted).
- 22:51-23:12Z: `firthx.py` and `inheritance.py` written and checked on SYNTHETIC data and on predictor-side data only.
  The first attempt to write `m7.py` was held by the platform's safety check ("could not run"); the identical write
  was re-submitted later and went through. No alternative route was used.
- 23:12:50Z: first run of `amc_sc.m7.run()` — the first time any predictor was joined to the outcome.
- After the first run: exploratory models E1-E3 added (see Deviations); gate run 23:17Z onwards.

## 3. Results

### 3.1 Primary test
Analysis set: 437 of 441 AMC genes with complete M0 covariates (228 intersection, 209 AMC-only;
without covariates and left out: ACTG1P10, CD24, RMRP, SOX10). Genes with any gain-of-function or dominant-negative evidence: 49
(33 intersection, 16 AMC-only); without: 388 (195 intersection, 193 AMC-only).

| Model | Odds ratio | 95% CI (profile penalized likelihood) | Penalized LR p (two-sided, raw) | n |
|---|---|---|---|---|
| **Primary: Firth, adjusted for the four M0 covariates** | **1.527** | **0.797 - 3.008** | **0.2038** | 437 |
| Unadjusted (reported alongside, rule 6) | 2.010 | 1.094 - 3.826 | 0.0241 | 437 |

**Outcome: not supported** (raw p >= 0.05; point estimate: more often in the intersection). The interval excludes neither no effect
nor a threefold difference. With 49 genes carrying the evidence the unadjusted test has 80% power only for odds ratios of
2.50 or more (power 0.59 at OR 2), so this null is weak evidence against a moderate effect.

### 3.2 Ascertainment (required caveat analysis)
- Publication count by predictor: median 416 (evidence) vs 75 (none); Mann-Whitney p = 1.4e-11;
  publication count alone separates the two groups with AUC 0.80. Firth OR of *having* the evidence per SD of
  log10(1 + publications): 2.84 (2.08-3.98) alone, 2.70 (1.93-3.84) with the other three covariates.
- Having any mechanism call at all (call != unknown): median 92 vs 60 publications, p = 0.0025; being G2P-assessed:
  94.5 vs 67, p = 0.0013.

| Publication quartile | Publications | Genes | With GoF/DN evidence | In intersection |
|---|---|---|---|---|
| Q1 | 1-38 | 111 | 3 (2.7%) | 48 (43.2%) |
| Q2 | 39-84 | 109 | 2 (1.8%) | 52 (47.7%) |
| Q3 | 87-240 | 108 | 12 (11.1%) | 64 (59.3%) |
| Q4 | 243-7293 | 109 | 32 (29.4%) | 64 (58.7%) |

- Path of the primary estimate: unadjusted 2.01 -> three covariates without publications (S10) 1.82 -> all four covariates 1.53
  -> restricted to G2P-assessed genes (S3) 1.01 -> unknown-mechanism genes as their own level (S2) 1.30.
- **Plain statement.** Yes: the unadjusted association (OR 2.01, p = 0.024) is to a large part an ascertainment effect.
  Mechanism evidence is concentrated in heavily studied genes (32 of the 49 genes with evidence are in the top publication quartile,
  5 in the lower half), heavily studied genes are more often on the scoliosis list, and each step that removes
  study-depth differences moves the odds ratio toward 1. The adjusted estimate (1.53) is compatible with no effect; because
  publication count is only a proxy for curation depth, residual ascertainment in that estimate cannot be excluded either.
- A second ascertainment signature: genes without any curated record are almost all AMC-only. Unknown mechanism:
  0.45 (0.27-0.73), p = 0.001 (adjusted). No qualifying inheritance record: 1 of 31 genes in the intersection
  (1 of 29 in the analysis set), 0.06 (0.01-0.22), p = 7.6e-07 (adjusted). The scoliosis label tracks whether a gene
  has a curated disease record at all, which is what a list built from curated phenotype annotations would produce;
  it argues for treating AMC-only genes without a curated record as unlabelled, not as negatives (relevant to M15).

### 3.3 All models (secondary and exploratory p-values are uncorrected)
Odds ratios are for intersection membership; "x1 in intersection" = genes with the term present that are in the
intersection / genes with the term present. S7 reference level: AR. E1-E3 are POST HOC.

| ID | Analysis | Term | n | x1 in intersection | Adjusted OR (95% CI); p | Unadjusted OR (95% CI); p |
|---|---|---|---|---|---|---|
| P | primary: any GoF or DN evidence | `any_gof_or_dn` | 437 | 33/49 | 1.53 (0.80-3.01); p = 0.204 | 2.01 (1.09-3.83); p = 0.024 |
| S1 | unknown-mechanism genes dropped | `any_gof_or_dn` | 345 | 33/49 | 1.33 (0.68-2.68); p = 0.404 | 1.66 (0.89-3.19); p = 0.111 |
| S2 | unknown mechanism as separate level | `any_gof_or_dn` | 437 | 33/49 | 1.30 (0.67-2.57); p = 0.444 | 1.66 (0.89-3.19); p = 0.111 |
| S2 | unknown mechanism as separate level | `mechanism_unknown` | 437 | 32/92 | 0.45 (0.27-0.73); p = 0.001 | 0.44 (0.27-0.71); p = 0.00066 |
| S3 | restricted to G2P-assessed genes | `any_gof_or_dn` | 326 | 32/48 | 1.01 (0.51-2.06); p = 0.968 | 1.43 (0.77-2.77); p = 0.263 |
| S4 | database-only predictor (G2P, no curated literature) | `any_gof_or_dn_g2p_only` | 437 | 30/46 | 1.31 (0.67-2.62); p = 0.427 | 1.80 (0.97-3.46); p = 0.062 |
| S5a | gain-of-function evidence alone | `has_gof_evidence` | 437 | 26/31 | 3.86 (1.58-11.19); p = 0.002 | 4.87 (2.05-13.86); p = 0.00017 |
| S5b | dominant-negative evidence alone | `has_dn_evidence` | 437 | 9/20 | 0.52 (0.20-1.30); p = 0.161 | 0.75 (0.30-1.80); p = 0.515 |
| S6 | pure gain of function (call +1) vs all other genes | `pure_gof` | 437 | 10/11 | 5.46 (1.24-51.29); p = 0.022 | 6.68 (1.55-62.28); p = 0.008 |
| S7a | inheritance class (reference AR), known class only | `inh_AD` | 408 | 43/74 | 1.19 (0.61-2.32); p = 0.611 | 1.42 (0.84-2.44); p = 0.195 |
| S7a | inheritance class (reference AR), known class only | `inh_AD_AR` | 408 | 61/97 | 1.54 (0.88-2.72); p = 0.129 | 1.74 (1.06-2.86); p = 0.027 |
| S7a | inheritance class (reference AR), known class only | `inh_XL` | 408 | 24/36 | 1.72 (0.75-4.07); p = 0.202 | 2.02 (0.98-4.33); p = 0.055 |
| S7a | inheritance class (reference AR), known class only | `inheritance_joint` | 408 | - | joint 3 df: p = 0.352 | joint 3 df: p = 0.065 |
| S7b | inheritance class (reference AR), unknown as a level | `inh_AD` | 437 | 43/74 | 1.19 (0.61-2.33); p = 0.600 | 1.42 (0.84-2.44); p = 0.195 |
| S7b | inheritance class (reference AR), unknown as a level | `inh_AD_AR` | 437 | 61/97 | 1.54 (0.88-2.71); p = 0.128 | 1.74 (1.06-2.86); p = 0.027 |
| S7b | inheritance class (reference AR), unknown as a level | `inh_XL` | 437 | 24/36 | 1.73 (0.76-4.10); p = 0.195 | 2.02 (0.98-4.33); p = 0.055 |
| S7b | inheritance class (reference AR), unknown as a level | `inh_unknown` | 437 | 1/29 | 0.06 (0.01-0.22); p = 7.6e-07 | 0.05 (0.01-0.21); p = 3.7e-07 |
| S7b | inheritance class (reference AR), unknown as a level | `inheritance_joint` | 437 | - | joint 4 df: p = 1.7e-06 | joint 4 df: p = 2.4e-08 |
| S7c | any dominant inheritance (AD or AD_AR) vs AR or XL | `any_dominant` | 408 | 104/171 | 1.21 (0.76-1.94); p = 0.421 | 1.44 (0.97-2.14); p = 0.074 |
| S7d | inheritance class incl. GenCC Supportive records (reference AR), known class only | `inh_AD` | 414 | 40/68 | 1.32 (0.68-2.56); p = 0.408 | 1.60 (0.91-2.82); p = 0.103 |
| S7d | inheritance class incl. GenCC Supportive records (reference AR), known class only | `inh_AD_AR` | 414 | 82/138 | 1.47 (0.90-2.43); p = 0.125 | 1.64 (1.05-2.58); p = 0.031 |
| S7d | inheritance class incl. GenCC Supportive records (reference AR), known class only | `inh_XL` | 414 | 24/36 | 1.85 (0.82-4.35); p = 0.142 | 2.20 (1.06-4.76); p = 0.033 |
| S7d | inheritance class incl. GenCC Supportive records (reference AR), known class only | `inheritance_joint` | 414 | - | joint 3 df: p = 0.332 | joint 3 df: p = 0.053 |
| S8 | ClinVar truncating share of P/LP variants, per SD (genes with >= 10 P/LP) | `z_truncating_share` | 324 | - | 0.92 (0.71-1.18); p = 0.529 | 0.84 (0.66-1.05); p = 0.126 |
| S9 | primary predictor additionally adjusted for inheritance class | `any_gof_or_dn` | 437 | 33/49 | 1.34 (0.67-2.74); p = 0.408 | - |
| S10 | primary model without the publication covariate | `any_gof_or_dn` | 437 | 33/49 | 1.82 (0.98-3.50); p = 0.058 (three covariates) | - |
| E1 | POST HOC: gain-of-function evidence from G2P only (no curated literature) | `has_gof_g2p` | 437 | 23/28 | 3.24 (1.30-9.51); p = 0.011 | 4.25 (1.76-12.20); p = 0.00081 |
| E2 | POST HOC: G2P gain-of-function evidence, restricted to G2P-assessed genes | `has_gof_g2p` | 326 | 23/28 | 2.48 (0.97-7.37); p = 0.057 | 3.22 (1.32-9.30); p = 0.009 |
| E3 | POST HOC: gain-of-function and dominant-negative evidence in one model | `has_gof_evidence` | 437 | 26/31 | 3.79 (1.55-10.98); p = 0.003 | 4.89 (2.06-13.92); p = 0.00016 |
| E3 | POST HOC: gain-of-function and dominant-negative evidence in one model | `has_dn_evidence` | 437 | 9/20 | 0.54 (0.21-1.37); p = 0.195 | 0.71 (0.28-1.74); p = 0.451 |
| E3 | POST HOC: ratio of the two odds ratios (test of equal effects) | `gof_minus_dn_effect` | 437 | 26/31 | 6.99 (1.94-28.62); p = 0.003 | 6.91 (1.93-28.10); p = 0.003 |

25 pre-registered covariate-adjusted secondary tests were run; 5 have raw p < 0.05
(two "unknown" levels and their joint test, gain-of-function evidence alone, pure gain of function).

### 3.4 Reading of the secondary results
- **Unknown-mechanism handling (S1, S2).** Dropping the 92 unknown-mechanism genes of the analysis set or giving them their own level
  lowers the primary odds ratio (1.33 and 1.30); the conclusion does not change.
- **Components (S5a, S5b; post hoc E3).** The pooled predictor hides two components that point in opposite directions:
  gain-of-function evidence 3.86 (1.58-11.19), p = 0.002; dominant-negative evidence 0.52 (0.20-1.30), p = 0.161.
  Post hoc, in one model, the ratio of the two odds ratios is 6.99 (1.94-28.62), p = 0.003.
  The gain-of-function signal weakens under the two ascertainment controls: G2P-only evidence (E1, without MYH3, TNNI2,
  PIEZO2 whose evidence comes from quotes curated non-blind) 3.24 (1.30-9.51), p = 0.011; G2P-only evidence among
  G2P-assessed genes (E2) 2.48 (0.97-7.37), p = 0.057. These are secondary or post hoc, uncorrected, and the pooling
  into one predictor was the pre-registered choice; the component result is a hypothesis for a later step, not a finding.
  Gain-of-function genes outside the intersection: ATP1A2, CACNA1E, KCNJ11, MECOM, PTH1R.
- **Pure gain of function (S6).** 10 of 11 genes are in the intersection: 5.46 (1.24-51.29), p = 0.022.
  Genes: ACTG1, AKT1, CACNA1E (AMC-only), CBL, FGFR2, HRAS, IFIH1, KCNH1, PTDSS1, TNNI2, TRPV4. Power of this contrast is low (0.17 at OR 2, 0.59 at OR 5; 80% only from OR 9), the interval spans
  a factor of 40, and an estimate that reaches p < 0.05 at this power is expected to overstate the effect. TNNI2 owes its
  call to a non-blind literature quote. Not to be read as an established effect.
- **Inheritance mode (S7).** No class differs from AR after adjustment (joint 3-df test p = 0.352; unadjusted 0.065).
  Point estimates for AD, AD+AR and XL are all above 1 (1.19, 1.54, 1.72) with intervals including 1; any dominant
  inheritance vs AR or XL: 1.21 (0.76-1.94), p = 0.421. Including GenCC "Supportive" records (S7d) changes nothing material.
  Classes over the 441 genes: AR 202, AD+AR 97, AD 75, XL 36, unknown 31; genes with an informative record per source:
  GenCC 410, G2P 328, ClinGen 280. Structural note: none of the 202 AR-only genes has gain-of-function or
  dominant-negative evidence (24 AD, 25 AD+AR, 1 XL), so the primary predictor lives entirely inside the genes with
  a dominant or X-linked record; adjusted for inheritance class (S9) it is 1.34 (0.67-2.74), p = 0.408.
- **Truncating share (S8).** Among 324 genes with >= 10 ClinVar P/LP records: 0.92 (0.71-1.18), p = 0.529 per SD
  (unadjusted 0.84 (0.66-1.05), p = 0.126; Mann-Whitney p = 0.153). No association.

### 3.5 Power (exact, unadjusted Firth likelihood-ratio test, alpha 0.05 two-sided, reference probability 0.522)
| Predictor | Genes with term | OR 2 | OR 3 | OR 5 | OR 8 | OR 1/2 | OR 1/3 | OR 1/5 | OR 1/8 | Smallest OR with power >= 0.80 |
|---|---|---|---|---|---|---|---|---|---|---|
| any_gof_or_dn | 49 | 0.59 | 0.92 | 1.00 | 1.00 | 0.61 | 0.94 | 1.00 | 1.00 | 2.50 |
| pure_gof | 11 | 0.17 | 0.34 | 0.59 | 0.77 | 0.19 | 0.39 | 0.67 | 0.85 | 9.00 |

### 3.6 Counts over all 441 AMC genes
| Variable | Level | Genes | Intersection | AMC-only | Share in intersection |
|---|---|---|---|---|---|
| mechanism_call | +1 | 11 | 10 | 1 | 90.9% |
| mechanism_call | -1 | 297 | 164 | 133 | 55.2% |
| mechanism_call | mixed | 39 | 23 | 16 | 59.0% |
| mechanism_call | unknown | 94 | 32 | 62 | 34.0% |
| any_gof_or_dn | False | 391 | 196 | 195 | 50.1% |
| any_gof_or_dn | True | 50 | 33 | 17 | 66.0% |
| has_gof_evidence | False | 410 | 203 | 207 | 49.5% |
| has_gof_evidence | True | 31 | 26 | 5 | 83.9% |
| has_dn_evidence | False | 420 | 220 | 200 | 52.4% |
| has_dn_evidence | True | 21 | 9 | 12 | 42.9% |
| g2p_assessed | False | 113 | 35 | 78 | 31.0% |
| g2p_assessed | True | 328 | 194 | 134 | 59.1% |
| inheritance_class | AD | 75 | 43 | 32 | 57.3% |
| inheritance_class | AD_AR | 97 | 61 | 36 | 62.9% |
| inheritance_class | AR | 202 | 100 | 102 | 49.5% |
| inheritance_class | XL | 36 | 24 | 12 | 66.7% |
| inheritance_class | unknown | 31 | 1 | 30 | 3.2% |

## 4. Deviations and declarations
1. **Post hoc analyses (results had been seen).** E1, E2, E3 were added after the first run because S5a and S5b pointed
   in opposite directions. They are labelled `exploratory_post_hoc` / "POST HOC" in `m7_models.csv` and here. The
   primary test and S1-S10 were run exactly as registered.
2. **Post hoc descriptive rows (results had been seen).** `has_gof_g2p`, `has_dn_g2p` and `mechanism_unknown` were added
   to `m7_contingency.csv` (counts only).
3. **Inspection before the design timestamp.** The GenCC and ClinGen files were downloaded (22:48Z) and their
   vocabularies inspected before the design was logged (22:50:54Z), as stated in section 1; the inheritance class
   counts of the 441 AMC genes (predictor side only) were printed once while checking `inheritance.py`. No
   predictor was cross-tabulated with the partition before 23:12:50Z.
4. **ClinGen TLS.** `search.clinicalgenome.org` does not verify against the sandbox CA bundle. The download verified
   the certificate against the certifi root store of the conda environment (`REQUESTS_CA_BUNDLE` set for that one
   call). Verification was never disabled.
5. **Probe logging.** Probes were made with plain HTTP requests, not through the fetch adapter, so the failed probes
   are not in `data/raw/fetch_failures.jsonl`; they are in section 1.9 and `data/raw/m7_network_probes.json`.
   Hosts requested and granted by the user: `search.thegencc.org`, `thegencc.org`. One diagnostic request to
   `clinicalgenome.org` was blocked and not pursued.
6. **Gene2Phenotype** was not re-downloaded; the M5 cache file (retrieved 2026-11-29T04:44Z) was used as instructed.
7. **Existing files.** Only `data/raw/MANIFEST.json` changed (two entries added by the fetch adapter; copy in
   `data/raw/MANIFEST_m7_entries.json`). No requirement was added (`certifi` is already installed with `requests`
   and is imported only if ClinGen has to be downloaded again).
8. **Scope actually analysed.** 437 of 441 AMC genes enter every model (complete M0 covariates; four genes left out:
   ACTG1P10, CD24, RMRP, SOX10). Subset models: S1 345, S3 326, S7a 408, S7d 414, S8 324 genes, as defined in the design.

## 5. Not assessed, and limits
- Mechanism at the level of the AMC or scoliosis disease entity: not assessed. Mechanism flags and inheritance mode
  are gene-level summaries over all curated diseases of a gene.
- A database-only version of the pure gain-of-function call (S6 without the literature quotes): not computed.
- Three-way source agreement on inheritance mode: not analysed; GenCC contains the ClinGen and G2P submissions, so
  the sources are not independent. Per-source columns are kept in the reusable table.
- Gain-of-function and dominant-negative evidence comes almost entirely from Gene2Phenotype's mechanism field
  (47 of 50 genes; the other three, MYH3, PIEZO2, TNNI2, from curated quotes), which G2P flags as "inferred" for most
  records. Absence of the flag is absence of a record, not evidence of loss of function.
- The outcome is membership of a literature- and HPO-derived scoliosis list, not a patient-level phenotype.

## 6. Gate
`python scripts/gate.py m7`: 22 tests, 0 failures, 0 errors, 0 skipped (gate passed = true).
Tests cover: agreement of the new Firth code with the M0 implementation, zero modified score at the solution, profile
interval against a brute-force grid, grouped vs individual-level fits, the 2 x 2 closed form, exact power against an
explicit double loop, reparametrization invariance, separation, inheritance mapping on SYNTHETIC records, cache
hashes, schemas of all outputs, re-computation of the primary model with the M0 code and the 2 x 2 closed form,
and an offline second run that reproduces all 9 output files byte for byte (7 under `results/m7/`, 2 under `data/processed/`).

## 7. Outputs
`results/m7/`: `m7_primary_test.json`, `m7_models.csv`, `m7_contingency.csv`, `m7_power.csv`, `m7_ascertainment.json`,
`m7_predictor_by_publication_quartile.csv`, `m7_summary.json`.
`data/processed/m7_gene_mechanism_inheritance.parquet` (441 rows, key `hgnc_id`; for M12, M15, M21) and
`data/processed/m7_inheritance_records.parquet` (4,461 source records of the AMC genes).
New code: `src/amc_sc/firthx.py`, `src/amc_sc/inheritance.py`, `src/amc_sc/m7.py`, `tests/test_m7.py`.
