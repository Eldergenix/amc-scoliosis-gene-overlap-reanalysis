# CHANGELOG_m8 — M8: cell type and developmental window (RNA)

Track log of one step of the post-M6 extension (roadmap NEXT_STEPS_POST_M6.md, section M8).
Working copy: own directory; the lead merges the bundle. Seed 42. Environment `amcsc`.

## 0. Design (pre-registration)

**Logged: 2026-11-29T23:33:00+00:00 (UTC).** At this time no expression value had been joined to, tabulated by, or inspected
against the outcome (intersection vs AMC-only). What had been inspected: host reachability, file listings, column
headers and cell-type labels of the atlases, cell counts per cell type, column sums of the Cao table (unit check),
the Evo-Devo stage and organ labels, and API responses for GAPDH and for the first 100 Ensembl gene IDs in the
API's own gene list (used only to learn the response layout and to validate the un-rolling of ontology roll-ups;
not selected by catalogue membership, no values tabulated by gene).

### 0.1 Question
Are intersection genes (AMC and scoliosis, n = 229) expressed in different fetal cell types or gestational windows
than AMC-only genes (n = 212)? Outcome y = 1 for `partition == amc_sc_intersection`, y = 0 for `amc_only`
(`data/processed/harmonized_gene_sets.parquet`, rows with `in_A`).

### 0.2 Source probes (one probe per host; full log in `data/processed/m8_source_probes.jsonl`)
| Source | Host | Result |
|---|---|---|
| Cao et al. 2020 fetal atlas, author aggregates (GEO GSE156793 suppl.) | ftp.ncbi.nlm.nih.gov | reachable; S2, S6, S7 downloaded |
| Descartes portal / file host (same atlas) | descartes.brotmanbaty.org, atlas.fredhutch.org | blocked by proxy; not requested, the same author tables are the GEO deposit |
| CZ CELLxGENE Discover summary API | api.cellxgene.cziscience.com | blocked, access requested, **granted** |
| EBI Single Cell Expression Atlas FTP | ftp.ebi.ac.uk | reachable; offers per-cell matrices and marker lists, no cell-type aggregate tables: not used |
| EBI SCXA web API | www.ebi.ac.uk | HTTP 403 from the server (not a sandbox block): not used |
| Human Developmental Cell Atlas portal and its file store | developmental.cellatlas.io, cellgeni.cog.sanger.ac.uk | blocked by proxy; not requested: they serve multi-GB per-cell matrices, and the limb dataset is available as a cell-type summary through CELLxGENE |
| Ensembl REST (paralogues, release 116) | rest.ensembl.org | reachable |
| Evo-Devo E-MTAB-6814 (Expression Atlas FTP) | ftp.ebi.ac.uk | reachable; AMC-gene extract cached by M5, full table requested for paralogues |

CELLxGENE API behaviour (probed): only the default query (no secondary filter, ontology roll-up on) is answered;
every query with a dataset, publication or sex filter, with `compare`, or with `is_rollup=false` returned HTTP 500.
Development-stage filters are empty in this snapshot. A fetal-only aggregate is therefore obtainable only for
tissues whose cells come from a single fetal dataset. The `/filters` endpoint shows that tissues `forelimb`
(UBERON:0002102) and `hindlimb` (UBERON:0002103) contain exactly one dataset. Tissue `embryo` mixes nine datasets
(including organoids and embryoid bodies) and `spinal cord` mixes adult and fetal data: not usable.

### 0.3 Atlases, releases, ages, labels
**Atlas L (limb).** "A human embryonic limb cell atlas resolved in space and time" (Zhang et al. 2024, Nature;
CELLxGENE collection 4fefa187-5d14-4f1e-915b-c892ed320aab, dataset e595c979-c2de-4dad-8c02-8334a8e56de6,
`human_limb_scRNAseq`), as summarized by CZ CELLxGENE Discover, summary-cube snapshot_id 1762972271.
Gestational ages: post-conception weeks 5 to 9 as stated by the dataset publication (not verifiable through the
summary API, which exposes no development-stage dimension in this snapshot; recorded as a caveat).
Cells: hindlimb 85,565 and forelimb 38,746 (124,311). Aggregates per (tissue, Cell Ontology term): `n` = number of
cells with non-zero expression, `me` = mean of the CELLxGENE-normalized expression ln(CPTT+1) over those `n`
cells (checked: me x n is additive over child terms), `pc` = n / cells of that term.
The API rolls every term up over its ontology descendants. Un-rolling: annotated terms are those listed by
`/filters` for the tissue (41 hindlimb, 39 forelimb); own value = rolled value minus the own values of annotated
strict descendants, using the ancestor table of Cell Ontology release v2024-04-05 (from cellxgene-ontology-guide
1.2.0). Check made before fixing this: the own cell counts sum exactly to the tissue totals in both tissues with
CL v2024-01-04 and v2024-04-05, and do not with v2024-08-16, v2025-02-13, v2025-04-10, v2025-07-30 or v2026-03-26
(endothelial cells are no longer classed under epithelial cell there). The runner re-checks this closure per gene.
Fore- and hindlimb are pooled (sums of cells, of expressing cells and of expression).
Atlas cell types of L = annotated terms with at least 50 own cells after pooling; the panel groups below replace
their constituent terms (one cell type each).

**Atlas C (Cao).** Cao et al. 2020, Science 370:eaba7721, "A human cell atlas of fetal gene expression"; GEO
GSE156793 supplementary tables S6 (`gene_expression_celltype`, values sum to 10^6 per column: TPM-like) and S7
(`gene_fraction_celltype`), file date 2020-08-24; 63,561 genes x 172 organ-specific cell types (77 main cell types,
15 organs); gestational age 72 to 129 days post conception as stated by the publication. Gene IDs are versioned
Ensembl IDs; the version suffix is stripped for joining. Atlas cell types of C = all 172 columns.

### 0.4 Panel map (fixed here; written to `data/processed/m8_celltype_panel_map.csv`)
| Panel entry (roadmap) | Atlas L: own Cell Ontology terms pooled | Atlas C: column | Status |
|---|---|---|---|
| skeletal myocyte | muscle cell CL:0000187 (own cells, i.e. without smooth muscle cell) | Muscle-Skeletal muscle cells | assessed (L, C) |
| tenocyte/fibroblast | tendon cell CL:0000388 + fibroblast CL:0000057 (own) + muscle fibroblast CL:1001609 (fibroblast of dermis CL:0002551 is skin and is a separate atlas cell type) | Muscle-Stromal cells | assessed (L, C) |
| chondrocyte | chondrocyte CL:0000138 (own) + articular chondrocyte CL:1001607 + hypertrophic chondrocyte CL:0000743 (chondroblast CL:0000058 separate) | none | assessed (L); not assessed (C) |
| osteoblast | osteoblast CL:0000062 | none | assessed (L); not assessed (C) |
| notochord/sclerotome | none | none | **not assessed** (no such label in either atlas) |
| motor neuron | none (limb contains no motor-neuron somata; the 28 'neuron' cells are not typed) | none (no spinal cord sampled) | **not assessed** |
| proprioceptive sensory neuron | none | none | **not assessed** |
| Schwann cell | Schwann cell CL:0002573 (Schwann cell precursor CL:0002375 separate) | Muscle-Schwann cells | assessed (L, C) |

Mapping rationale for 'skeletal myocyte' in L: in a limb, cells annotated 'muscle cell' and not 'smooth muscle cell'
are skeletal; 'skeletal muscle myoblast' and 'myoblast' are precursors and stay separate atlas cell types.
Label QC (does not use the outcome and cannot change the map): for pre-listed marker genes the panel cell type is
expected to have a positive specificity score: myocyte MYOG, ACTC1, MYH3; tenocyte/fibroblast SCX, TNMD, COL1A1;
chondrocyte SOX9, ACAN, COL2A1; osteoblast RUNX2, SP7; Schwann SOX10, MPZ. Failures are reported as caveats.

### 0.5 Variables
* Expression level e(g,c). Atlas L: e = (sum over tissues of me x n) / (sum over tissues of own cells of c), the
  mean ln(CPTT+1) over all cells of type c. Atlas C: e = log2(1 + TPM).
* Specificity score z(g,c) = (e(g,c) - mean_c' e(g,c')) / sd_c' e(g,c'), mean and population SD (ddof = 0) over all
  atlas cell types c' of that atlas (0.3). If the SD is 0 (gene not detected in any cell type) z = 0 for every c
  and the gene is flagged `undetected`.
* Fraction-based score (sensitivity): the same z computed from the fraction of cells expressing.
* M0 covariates exactly as `amc_sc.m0.design`: z_log_cds = z(log10 CDS length, gnomAD v2.1.1), z_log_pubmed =
  z(log10(1 + publication count)), z_tau = z(GTEx tau), z_loeuf = z(LOEUF v2.1.1); z-scored within the analysed set;
  complete-case rule of M0 (all four present) plus presence of the gene (by Ensembl ID) in the atlas table.

### 0.6 PRIMARY TEST (one)
Firth-penalized logistic regression (`amc_sc.stats`) of y on intercept + 4 M0 covariates + the specificity scores
of all assessed panel entries of **atlas L** (five scores). Statistic: penalized likelihood-ratio chi-square for
setting the panel coefficients jointly to zero, with the Jeffreys penalty of the full design in the restricted fit
(Heinze & Schemper), df = number of assessed entries (5). **Two-sided (omnibus), alpha 0.05, raw p.**
'supported' = p < 0.05. Reported with and without covariates (the adjusted test is the primary).
Effect size: odds ratio per 1 SD of the fitted panel composite, exp(sqrt(b' S b)), b = panel coefficients,
S = sample covariance (ddof = 1) of the panel scores in the analysed set; 95% interval = percentile interval of a
bootstrap of genes stratified by y, B = 2,000, seed 42 (replicates that fail to converge are dropped and counted).
This effect is >= 1 by construction, so the interval cannot include the null; inference rests on the p-value.
The chi-square, df and a penalized-likelihood pseudo-R2 are reported alongside.
Inclusion: all `in_A` genes passing the complete-case rule. **Not assessable** if fewer than 100 genes, fewer than
30 in either group, or fewer than 2 assessed panel entries.
**Contingency fixed now (availability only, independent of any result):** the download of atlas L through the
CELLxGENE API is on hold (a platform safety check could not run on the command that creates the fetch module; the
user was notified). If atlas L has not been retrieved for the AMC genes when the step closes, the primary test is
the same model and statistic on **atlas C** with its three assessed entries (df = 3), and atlas L is reported as
not assessed. If atlas L is retrieved, atlas C is a secondary replication.

### 0.7 Secondary analyses (p-values uncorrected, labelled secondary/exploratory)
1. Per-entry coefficients: joint model (Wald 95% CI, 1-df penalized LR p) and single-entry models, naive and adjusted.
2. Replication of the omnibus test in the other atlas (C: 3 entries, 10 to 18 post-conception weeks).
3. Sensitivity of the primary: (a) fraction-based score; (b) undetected genes dropped; (c) alternative maps:
   myocyte = muscle cell (own) + skeletal muscle myoblast + myoblast (own); tenocyte/fibroblast = tendon cell only.
4. Label QC with the marker genes of 0.4.
5. **Peak gestational window (Evo-Devo, E-MTAB-6814, Expression Atlas median TPM per organ and stage).**
   M5's window call (postnatal median TPM >= 1 in any organ) saturated; M8 defines its own variable:
   x = log2(1 + median TPM). Windows: W1 embryonic 4-8 wpc; W2 early fetal 9-13 wpc; W3 mid fetal 16-19 wpc;
   W4 infancy/childhood (neonate, infant, toddler, school age child); W5 adolescent/adult (adolescent, young adult,
   middle adult, elderly). Organs: the five with pre- and postnatal samples (forebrain, heart, kidney, liver,
   testis); hindbrain and ovary have prenatal samples only and are excluded from window variables (kept in the
   tidy table). Per organ and window: mean of x over the stages present. Gene profile M(w) = mean over organs.
   Peak window = argmax_w M(w) (ties: earliest). Genes with median TPM < 1 in every group of the five organs are
   'not expressed' and excluded from window tests. Prenatal-bias index PB = mean over organs of (mean prenatal x -
   mean postnatal x). Tests: (i) peak window (categories with fewer than 5 genes merged into the neighbouring
   window) vs y: chi-square of independence, and multi-df penalized LR test in the Firth model with M0 covariates;
   (ii) PB: Firth coefficient per SD, naive and adjusted.
   Limit known in advance: Evo-Devo has no skeletal muscle, bone, cartilage, tendon, spinal cord or nerve.
6. **Fetal-restricted genes among the 441 AMC genes** (thresholds fixed here, before any list is inspected):
   * FR-A (Evo-Devo, per organ, five organs): maximum prenatal median TPM >= 5 and maximum postnatal median TPM < 1
     in the same organ. Gene-level: FR-A in at least one organ; 'strict' if in addition postnatal maximum < 1 in all
     five organs.
   * FR-B (skeletal muscle, fetal vs adult, cross-platform, exploratory): Cao 'Muscle-Skeletal muscle cells'
     TPM >= 5 and GTEx v8 'Muscle - Skeletal' median TPM < 1.
7. **Paralogue replacement of the CHRNG -> CHRNE type.** For an AMC gene g that is fetal-restricted in a context
   (an Evo-Devo organ under FR-A, or skeletal muscle under FR-B) and a within-species paralogue p of g (Ensembl
   Compara, release 116, any paralogue type, protein-coding HGNC gene): p is a replacement candidate if, in the
   same context, its postnatal/adult maximum TPM >= 1 and >= 2 x its prenatal/fetal maximum.
   **Positive control:** CHRNG must appear as fetal-restricted and CHRNG -> CHRNE as a replacement pair. Whether it
   does is reported either way; thresholds are not changed if it does not.
8. Descriptive: fetal-restricted status vs y (Firth, naive and adjusted) if at least 10 genes carry the call.

### 0.8 Outputs
`results/m8/` tables and `m8_primary_test.json`; reusable `data/processed/m8_celltype_expression.parquet`,
`m8_celltype_panel_map.csv`, `m8_evodevo_timeseries.parquet`. Tests in `tests/test_m8.py` assert invariants,
schemas, brute-force agreement and byte-identical reruns, never an empirical outcome.


## 1. Execution log (after the design was logged)

* 2026-11-29 22:44 UTC. Cao 2020 tables S2, S6, S7 downloaded from GEO (`fetch.fetch`); only headers, labels and
  column sums were read before the design was logged.
* 23:31-23:44 UTC. Complete Evo-Devo table (E-MTAB-6814-tpms.tsv, 89,757,820 bytes, 58,736 lines)
  fetched with `m5_fetch.fetch_filtered` (all lines kept). Its upstream SHA-256 equals the one M5 recorded for
  its AMC-gene extract, and the values for the 441 AMC genes are identical (tested).
* 23:42-23:54 UTC. Ensembl Compara paralogues (REST, release 116) for the 441 AMC genes, one cached response per
  gene, 0 failures.
* 23:49 UTC to 00:45 UTC (2026-11-30). The user approved the held fetch step (option "genome-wide").
  `src/amc_sc/m8_fetch.py` written; 193 default API queries of 100 genes (19,219 genes = 19,209 protein-coding HGNC genes known to the API plus the
  catalogue genes), 8.98 GB of responses hashed in full, 28.5 MB kept (two limb tissues), 0 failures,
  one snapshot (1762972271), no requested gene absent from a response.
* A second command (writing `src/amc_sc/m8.py`) was held by the same safety-check failure; the user approved it
  and, in the same answer, later code-writing commands of the same kind (tests, small fixes).
* Outcomes were first joined at about 00:16 UTC on 2026-11-30 (first call of `m8.run()`, 43 minutes after the
  design was logged), when the batches holding all catalogue genes and 75 of 193 batches in total were cached. The
  primary result of that run and of the final run on all 193 batches are the same apart from deviation 3 (the AMC
  genes' values do not depend on the other genes).
* Literature facts checked against the sources after the design: limb atlas, post-conception weeks 5 to 9,
  Nature 635:668-678 (2024), doi 10.1038/s41586-023-06806-x (the paper reports 125,955 cells; the CELLxGENE summary
  cube holds 124,311; the difference was not examined); Cao et al. 2020, 72 to 129 days,
  15 organs, 172 organ-level and 77 main cell types (Science 370:eaba7721).

## 2. Results

### 2.1 Data actually used
| Item | Value |
|---|---|
| Atlas L genes retrieved / closure-checked | 19,219 (own expressing cells sum to the tissue total for every gene, both tissues) |
| Atlas L cells, reference cell types | 38,746 forelimb + 85,565 hindlimb; 27 cell types (5 panel groups + 22 other own terms with >= 50 cells) |
| Panel groups in L (cells) | skeletal myocyte 1,656; tenocyte/fibroblast 13,288; chondrocyte 12,860; osteoblast 5,774; Schwann cell 1,072 |
| Atlas C | 63,561 genes x 172 cell types (complete author tables) |
| Panel entries assessed | 5 of 8 in L, 3 of 8 in C; notochord/sclerotome, motor neuron, proprioceptive sensory neuron: **not assessed** in either |
| AMC genes analysed | 437 of 441 (M0 complete-case rule; all 437 present in both atlases): 228 intersection, 209 AMC-only |
| Undetected in L / C among analysed genes | 7 / 0 (z = 0 by rule) |
| Label QC (marker z > 0 in its panel cell type) | L 13 of 13; C 7 of 8 (SCX is not detected in any Cao cell type, z = 0) |

### 2.2 PRIMARY TEST
Firth logistic regression of intersection vs AMC-only membership on the five atlas-L panel specificity scores with
the four M0 covariates; penalized likelihood-ratio test of the panel block.

| | n | chi-square (df) | raw p | composite OR per SD (95% bootstrap interval) | partial R2 |
|---|---|---|---|---|---|
| **Adjusted (primary)** | 437 | 18.21 (5) | **0.00269** | 1.59 (1.34-2.11) | 0.041 |
| Unadjusted | 437 | 12.15 (5) | 0.0328 | 1.41 (1.25-1.81) | |

**Outcome by the pre-stated rule (raw p < 0.05, two-sided omnibus): supported.** The lead applies the
family-wise correction across M7-M13. The interval of the composite odds ratio cannot include 1 by construction.

### 2.3 Secondary analyses (all p-values uncorrected)
Omnibus tests:

| Analysis | Model | n | df | chi-square | p | composite OR per SD (95%) | label |
|---|---|---|---|---|---|---|---|
| primary: atlas L, 5 panel entries | unadjusted | 437 | 5 | 12.15 | 0.0328 | 1.41 (1.25-1.81) | secondary, uncorrected |
| primary: atlas L, 5 panel entries | adjusted | 437 | 5 | 18.21 | 0.00269 | 1.59 (1.34-2.11) | primary, raw |
| replication: atlas C, 3 panel entries | unadjusted | 437 | 3 | 11.77 | 0.00821 | 1.40 (1.20-1.81) | secondary, uncorrected |
| replication: atlas C, 3 panel entries | adjusted | 437 | 3 | 17.90 | 0.000462 | 1.59 (1.33-2.08) | secondary, uncorrected |
| sensitivity a: fraction-based score, atlas L | unadjusted | 437 | 5 | 12.24 | 0.0316 | 1.41 (1.25-1.81) | secondary, uncorrected |
| sensitivity a: fraction-based score, atlas L | adjusted | 437 | 5 | 18.19 | 0.00272 | 1.59 (1.35-2.10) | secondary, uncorrected |
| sensitivity b: undetected genes dropped, atlas L | unadjusted | 430 | 5 | 12.25 | 0.0315 | 1.41 (1.26-1.83) | secondary, uncorrected |
| sensitivity b: undetected genes dropped, atlas L | adjusted | 430 | 5 | 18.82 | 0.00208 | 1.61 (1.39-2.15) | secondary, uncorrected |
| sensitivity c: alternative myocyte and tenocyte maps, atlas L | unadjusted | 437 | 5 | 5.59 | 0.349 | 1.26 (1.15-1.63) | secondary, uncorrected |
| sensitivity c: alternative myocyte and tenocyte maps, atlas L | adjusted | 437 | 5 | 12.84 | 0.0249 | 1.51 (1.28-2.06) | secondary, uncorrected |

Per-entry coefficients, joint adjusted model (odds ratio per unit of z; z > 0 = more specific to that cell type):

| Atlas | Panel entry | OR per z (95% Wald) | p (1-df penalized LR) |
|---|---|---|---|
| limb_cellxgene | skeletal myocyte | 1.29 (1.11-1.50) | 0.00059 |
| limb_cellxgene | tenocyte/fibroblast | 1.39 (1.07-1.81) | 0.01 |
| limb_cellxgene | chondrocyte | 1.08 (0.85-1.37) | 0.54 |
| limb_cellxgene | osteoblast | 1.15 (0.76-1.74) | 0.5 |
| limb_cellxgene | Schwann cell | 0.94 (0.76-1.15) | 0.52 |
| cao2020 | skeletal myocyte | 1.20 (1.03-1.41) | 0.018 |
| cao2020 | tenocyte/fibroblast | 1.40 (1.06-1.85) | 0.016 |
| cao2020 | Schwann cell | 1.02 (0.83-1.25) | 0.84 |

Reading: the block signal sits in the skeletal-myocyte and tenocyte/fibroblast scores, with the same sign in both
atlases (intersection genes are more specific to these cell types than AMC-only genes). Chondrocyte, osteoblast and
Schwann-cell scores carry no detectable contribution. The alternative map (myocyte pooled with 11,670 myoblasts,
tenocyte = tendon cells only) weakens the result (unadjusted p 0.35, adjusted p 0.025): the signal depends on
separating differentiated myocytes from myoblasts. Atlas C is not independent evidence: same genes, same outcome.

Developmental window (Evo-Devo, five organs, 436 expressed AMC genes with complete covariates):
peak-window counts intersection / AMC-only: W1 embryonic (4-8 wpc): 147 / 130; W2 early fetal (9-13 wpc): 19 / 13; W3 mid fetal (16-19 wpc): 39 / 30; W4 infancy/childhood: 9 / 18; W5 adolescent/adult: 13 / 18.

| Test | Model | n | Statistic | p |
|---|---|---|---|---|
| peak window (categories) vs partition, chi-square of independence | unadjusted | 436 | chi2 6.42, df 4 | 0.17 |
| peak window dummies (reference: W1 embryonic (4-8 wpc)), penalized LR in the Firth model | unadjusted | 436 | chi2 6.29, df 4 | 0.18 |
| peak window dummies (reference: W1 embryonic (4-8 wpc)), penalized LR in the Firth model | adjusted | 436 | chi2 7.87, df 4 | 0.096 |
| peak in a prenatal window (W1-W3) vs postnatal (W4-W5), odds ratio | unadjusted | 436 | OR 1.92 (1.09-3.39) | 0.021 |
| peak in a prenatal window (W1-W3) vs postnatal (W4-W5), odds ratio | adjusted | 436 | OR 2.05 (1.12-3.75) | 0.017 |
| prenatal-bias index, odds ratio per SD | unadjusted | 436 | OR 1.29 (1.06-1.57) | 0.0093 |
| prenatal-bias index, odds ratio per SD | adjusted | 436 | OR 1.24 (1.00-1.53) | 0.041 |

The five-category test is not significant; the collapsed prenatal-vs-postnatal contrast and the prenatal-bias index
point the same way (intersection genes more often peak prenatally) at uncorrected p between 0.01 and 0.04.
These are secondary, and Evo-Devo contains no musculoskeletal or spinal tissue.

Fetal-restricted AMC genes (fixed thresholds): FR-A (Evo-Devo, any of five organs) 63
genes (organ calls: kidney 31, heart 23, liver 14, forebrain 12, testis 5); FR-A strict 2
(CHRND, CHRNG); FR-B (skeletal muscle, Cao vs GTEx) 47 genes, 2 genes not
assessed (absent from Cao or GTEx); either rule 93 genes
(intersection 41, AMC-only 52).

| Test | Model | carriers | OR (95%) | p |
|---|---|---|---|---|
| fetal-restricted FR-A (Evo-Devo, any organ) vs partition, odds ratio | unadjusted | 61 | 0.75 (0.44-1.29) | 0.29 |
| fetal-restricted FR-A (Evo-Devo, any organ) vs partition, odds ratio | adjusted | 61 | 0.76 (0.40-1.43) | 0.38 |
| fetal-restricted FR-B (skeletal muscle) vs partition, odds ratio | unadjusted | 47 | 0.72 (0.39-1.32) | 0.28 |
| fetal-restricted FR-B (skeletal muscle) vs partition, odds ratio | adjusted | 47 | 0.68 (0.36-1.30) | 0.24 |
| fetal-restricted (FR-A or FR-B) vs partition, odds ratio | unadjusted | 91 | 0.70 (0.44-1.11) | 0.13 |
| fetal-restricted (FR-A or FR-B) vs partition, odds ratio | adjusted | 91 | 0.66 (0.38-1.14) | 0.13 |

Paralogue replacement: 5,888 paralogue links for 441 genes; 1,631
gene-paralogue-organ combinations and 832 skeletal-muscle pairs evaluated
(4 and 5 not assessed, no expression row);
123 candidate pairs for 39 genes
({'skeletal muscle (Cao 2020 fetal cells vs GTEx v8 adult tissue)': np.int64(30), 'Evo-Devo liver': np.int64(28), 'Evo-Devo forebrain': np.int64(25), 'Evo-Devo testis': np.int64(20), 'Evo-Devo kidney': np.int64(10), 'Evo-Devo heart': np.int64(10)}).

**Positive control.** CHRNG is recovered as fetal-restricted: True (FR-A, organ
kidney: prenatal maximum 9.0 TPM, postnatal
0.2 TPM; it is one of the two 'strict' genes). It is **not** recovered
in the tissue where the switch happens: FR-B is False because GTEx v8 reports
17.06 TPM for CHRNG in adult skeletal muscle (Cao fetal skeletal muscle cells:
31.2 TPM). **CHRNG -> CHRNE is not recovered as a replacement pair**
(False), although CHRNE is listed as an Ensembl paralogue of CHRNG: CHRNE has
0.80 TPM in adult muscle (below the 1 TPM rule) and 1.62
TPM in fetal muscle cells. The thresholds were not changed. Consequence: the fixed absolute-TPM rule on bulk adult
muscle does not detect the one replacement known in advance, so the 123 candidate pairs are a low-specificity
screen (for example KIF14 -> KIF1C, ASPM -> SMTNL1 are family-level paralogues, not isoform switches) and should not
be read as a list of CHRNG-type replacements. MYH3 (Cao 20,816 TPM, GTEx 6.2 TPM) also fails the '< 1 TPM' rule
despite a >3,000-fold fetal excess. Why GTEx shows 17 TPM for CHRNG in adult muscle was not investigated.

### 2.4 Interpretation limits
* Membership in the intersection is an annotation (scoliosis reported for the gene's disorder). Myopathies and
  connective-tissue disorders are examined for scoliosis as a matter of routine; a cell-type association can reflect
  ascertainment as well as biology. The test does not separate the two.
* Three of eight panel entries (notochord/sclerotome, motor neuron, proprioceptive sensory neuron) are not
  assessed; nothing can be said about them, including absence of an effect.
* Atlas L is embryonic (weeks 5-9), with 1,656 myocytes; atlas C is weeks 10-18 but has no cartilage or bone.
* Specificity scores are relative to the cell types present in each atlas.

## 3. Deviations and post hoc changes
| # | What | When (relative to results) | Effect |
|---|---|---|---|
| 1 | Cell totals of rolled-up Cell Ontology terms: the API's `pc` denominator counts only descendant cell types in which the gene is detected, so n/pc is not constant; the rolled-up total is taken as the maximum over genes and checked against the API label counts and the closure. Design text said 'pc = n / cells of that term'. | Before outcomes were joined (found on the 101 probe genes) | None on the design; parser only |
| 2 | Calibration check of the primary statistic (parametric bootstrap under the covariates-only null, B = 2,000, seed 42): p = 0.0035; null mean chi-square 4.99 (expected 5), null 95% quantile 11.27 (chi-square reference 11.07). | **Added after the primary result was seen** | Does not replace the pre-registered p; reported as a check |
| 3 | Float residue removed: un-rolled expression sums are set to exactly 0 where no cell expresses the gene (found by a gate test). | **After results were seen** | Primary p 0.002692023020 -> 0.002692023034; no other p changed by more than 4e-9 |
| 4 | Complete Evo-Devo table used instead of M5's 441-gene extract (needed for paralogues). | Before outcomes | Same upstream file (SHA-256 equal), identical values for the AMC genes |
| 5 | `m8_celltype_expression.parquet` holds protein-coding HGNC genes plus catalogue genes only (Cao: 18,884 of 63,561 rows; limb: 19,219), not every row of the source tables. | Fixed in the runner before results | Reusable table only |
| 6 | Paralogues restricted to protein-coding HGNC genes; 9 pair-contexts without an expression row are 'not assessed'. | Fixed in the runner before the list was inspected | Stated in summary |
| 7 | Hosts blocked and not requested: descartes.brotmanbaty.org, atlas.fredhutch.org (same Cao tables taken from the GEO deposit), developmental.cellatlas.io, cellgeni.cog.sanger.ac.uk (per-cell matrices only). EBI SCXA web API returned 403 from the server. | Before outcomes | Atlas L is a portal-computed summary, not an author-provided table |
| 8 | Two commands were held because the platform safety check could not run; both were approved by the user before execution. One read-only inspection cell (GTEx rows of CHRNG/CHRNE across tissues) was also not run and was not retried; the loader is instead verified line by line in the gate. | During the run | No analysis skipped; the tissue profile of CHRNG in GTEx was not inspected |
| 9 | `zstandard` was pip-installed into `amcsc` while exploring ontology files; runner and tests do not import it (no `requirements_m8.txt`). | Before outcomes | None |

## 4. Gate
`python scripts/gate.py m8`: 38 tests, 0 failures, 0 errors, 0 skipped; gate_passed = True
(record: `results/gates/m8.json`). The suite includes an offline, byte-identical rerun of `m8.run()`. `tests/test_m0.py`, `test_m5.py`
and `test_m6.py` (71 tests) still pass with the extended manifest. No existing repository file was changed except
`data/raw/MANIFEST.json` (642 entries added through the adapters, none modified; listed in
`data/raw/MANIFEST_m8_entries.json`).

## 5. Files
New code: `src/amc_sc/m8_fetch.py`, `celltype_atlas.py`, `devwindow.py`, `m8.py`; `tests/test_m8.py`.
Results: `results/m8/` (primary test JSON, omnibus and coefficient tables, per-gene scores, label QC, window tables,
fetal-restricted genes, paralogue pairs, positive control, probe log, summary). Reusable: `data/processed/
m8_celltype_expression.parquet` (3,766,961 rows), `m8_celltype_panel_map.csv`, `m8_evodevo_timeseries.parquet`
(19,199 genes x 119 organ-stage groups), `m8_source_probes.jsonl`.
New raw cache (about 107 MB): `cao2020/` (3 files), `cellxgene/` (ontology table, 3 metadata responses, 193 reduced
batches), `ensembl/paralogues/` (441), `evodevo/E-MTAB-6814-tpms_all_genes.tsv.gz`.
