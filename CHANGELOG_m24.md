# CHANGELOG_m24 — M24: RNA sequencing re-analysis and signature reversal

Step of the Tier 3 extension (empirical step; its primary test belongs to the Tier 3 Benjamini-Hochberg family, corrected by
the lead). Research hypotheses only; nothing here is treatment guidance.

## 0. Design, fixed before any expression value, perturbation profile or drug-class x score table was inspected

**Design logged (UTC): 2026-11-30T12:14:05+00:00.** At this time the following had been done and nothing else: (a) network probes
(`data/processed/m24_source_probes.jsonl`); (b) repository searches and download of *metadata* (GEO DataSets search and
summary records, GEO series / sample records, GEO directory listings, BioStudies study records, the five small GSE70138
metadata tables: column names only were printed); (c) the M5 result tables were read on their own (predictor side:
counts of drugs per filter status and gene). No expression matrix, no perturbation profile and no file joining M5 drugs to
LINCS identifiers had been opened or created. Rule R1 (design before the predictor and outcome tables are merged at all)
is followed: the M5 drug table has not been merged with any LINCS table, not even to count coverage.

### 0.1 Question
Do drugs that pass the M5 sign filter reverse disease expression signatures more than drugs the filter rejects?
'Pass' (`SAFE` in M5) means only that the drug's annotated action opposes the documented mechanism direction of an AMC gene
(CHANGELOG_m5.md section 7); it is not a statement about efficacy or safety.

### 0.2 Data sources and probes
- Disease / model expression data: NCBI GEO (`eutils.ncbi.nlm.nih.gov`, `www.ncbi.nlm.nih.gov`, `ftp.ncbi.nlm.nih.gov`) and
  ArrayExpress in BioStudies (`www.ebi.ac.uk`); all reachable.
- Drug-perturbation profiles, in this order of preference:
  1. **LINCS L1000 level-5 signatures, GEO GSE70138** (`GSE70138_Broad_LINCS_Level5_COMPZ_n118050x12328_2017-03-06.gctx.gz`,
     5,365,179,698 bytes, publisher SHA-512 in `GSE70138_SHA512SUMS.txt.gz`). Reachable host. The file is above 300 MB:
     it is downloaded to a scratch directory outside `data/raw/`, its SHA-256, SHA-512 and size are recorded, it is
     filtered to the 978 landmark genes x all compound signatures (`pert_type == trt_cp`), and the full file is deleted.
     GSE92742 (phase I, level 5 = 20 GB compressed, 23 GB uncompressed) is **not** retrieved: at the measured 1.2 MB/s it
     would take about 4.6 h and needs more free disk than is available next to the other running tracks (42 GB free).
     Consequence known in advance: only the compounds profiled in phase II (GSE70138) can be scored.
  2. Fallback if (1) cannot be retrieved: Enrichr library `LINCS_L1000_Chem_Pert_Consensus_Sigs` (up / down gene sets per
     compound; host `maayanlab.cloud`, blocked by the allowlist at design time, to be requested). The same host carries
     CREEDS and SigCom LINCS. `www.ilincs.org`, `lincs-dcic.s3.amazonaws.com` and `recount-opendata.s3.amazonaws.com` are
     blocked and are not requested (not needed if 1 or 2 is available); `s3.amazonaws.com` (clue.io) is denylisted.
  3. If neither is retrieved, the primary test is **not assessable** and the registry and signatures are still delivered.
- M5 outputs (`results/m5/all_pairs_scored.parquet`), ChEMBL molecule records already cached by M5 (structures),
  HGNC complete set, HGNC / Alliance homology table (mouse to human; cached by M17).
- **Held command (platform safety check could not run):** the cell that writes the background download script for
  source 1 was held before this design was written. It was not resubmitted; the user was notified. Source 1 is used only
  if the user approves. A second held command (a `pip install --dry-run pydeseq2` check) was not resubmitted either;
  consequently **no new package is installed** and count data are analysed with the voom / limma model implemented in this
  step (0.5).

### 0.3 Registry and inclusion rule (fixed before any expression value was read)
Searches (verbatim terms in `results/m24/registry_search_queries.csv`): GEO DataSets, 2 scoliosis queries, 1 paraspinal
muscle query, 7 hub-gene queries (MYH3, PIEZO2, RYR1, FBN2, TNNI2, CHRNG, ZC4H2 with perturbation words), 6 synonym
queries; BioStudies collection ArrayExpress, 10 queries. Every hit is listed in `results/m24/registry_search_hits.csv` with
a screening decision; candidates go to `results/m24/dataset_registry.csv`.

A dataset is **included** only if all of the following hold:
1. Scope: (i) human adolescent / juvenile idiopathic scoliosis, musculoskeletal tissue or primary cells from it
   (paraspinal muscle, bone, cartilage, osteoblasts, bone-marrow stromal cells), contrast = AIS versus a non-scoliotic
   reference, or convex versus concave side within AIS patients; or (ii) a genetic perturbation (germline or conditional
   mutation, knockout, knockdown, patient carriers) of exactly one of the seven hub genes versus matched controls, in
   skeletal muscle, bone, cartilage, tendon, or in the neural cell type in which the gene was perturbed. Congenital or
   degenerative scoliosis, blood, non-coding RNA only, and tissues outside this list (adipose, striatum, heart) are
   excluded.
2. Design: at least **3 independent biological units per group** (patients, animals or independent cultures; technical
   replicates are averaged first); for paired designs at least 3 complete pairs.
3. Metadata: the group of every sample (and the pairing identifier for paired designs) is unambiguous in the repository
   record (sample title, characteristics or description).
4. Data: a gene-level or probe-level table with per-sample values is retrievable from the repository without
   re-processing raw reads or raw array images: raw counts (author-supplied or NCBI-generated), normalised expression
   (TPM / FPKM table), or a GEO series matrix for arrays. Author tables with test results only, raw CEL / FASTQ only, and
   single-cell atlases stored as serialised R objects are excluded and recorded as "not processed in this step".
5. Gene identifiers: stable IDs (Entrez, Ensembl, platform annotation with Entrez IDs). A table that carries gene symbols
   only is mapped through the official nomenclature tables (HGNC approved symbol; MGI symbol in the homology table),
   flagged `id_source = symbol` in every output and declared as a deviation.

Contrasts fixed now, from the sample metadata (direction = first group minus second group):
| dataset | contrast | units | role |
|---|---|---|---|
| GSE110359 (bone-marrow stromal cells, array) | AIS (12) - healthy (5) | patients | **P** (AIS vs reference) |
| GSE311180 (paraspinal muscle, RNA-seq) | AIS (10 patients; mean of the available sides) - control (5) | patients | **P** |
| GSE324067 (facet osteoblasts, RNA-seq) | curve apex (mean of convex and concave) - non-curved region, paired in 6 patients | patients | **P** |
| GSE311180 | concave - convex, paired (6 complete pairs) | patients | A (asymmetry) |
| GSE324067 | concave - convex, paired (6) | patients | A |
| GSE254300 (paraspinal muscle, RNA-seq) | idiopathic: concave - convex, paired (5); congenital: concave - convex, paired (5) | patients | A; congenital = comparator only |
| GSE100331 (Myh3 knockout mouse, 4 neonatal muscles) | knockout - wild type, per muscle (6 vs 6) | animals | H (hub model) |
| GSE103853 (Ryr1 I4898T mouse, soleus, EDL; array) | mutant - wild type, per muscle (3 vs 3) | animals | H |
| GSE103854 (human RYR1 core myopathy muscle; array) | patients (5) - controls (3), technical replicates averaged | patients | H |
| GSE32401 (Tnni2 K175del mouse bone; array) | mutant - wild type (3 vs 3) | animals | H |
| GSE208171 (ZC4H2 knockdown, human neural stem cells) | knockdown - control (3 vs 3) | cultures | H |
| GSE256369 (Piezo2 conditional knockout in parvalbumin neurons; mouse soleus, gastrocnemius) | PVCre;Piezo2 fl/fl - Piezo2 fl/fl, per muscle; heterozygotes excluded | animals | H |
Each row is used only if the dataset passes rules 1-5 once its files are opened (headers first). P contrasts have a defined
disease direction. Asymmetry contrasts have no disease direction (which side is "disease" is a convention), so they are
never part of the primary test. The age difference between AIS patients and adult controls in GSE311180 is a known
confounder of that P contrast.

### 0.4 Quality control (fixed)
Per dataset, on the filtered log-expression matrix: Pearson correlation between samples, average-linkage clustering, and
an outlier flag for a sample whose median correlation with the other samples lies more than 3 scaled median absolute
deviations below the dataset median. **No sample is dropped.** If a sample is flagged, the signature is also computed
without it and both are reported; the primary analysis uses all samples.

### 0.5 Differential expression (fixed)
- Counts: genes kept if counts-per-million >= 1 in at least as many samples as the smallest group; TMM normalisation
  (Robinson and Oshlack 2010; trim 30 % of log ratios and 5 % of intensities, reference = sample whose upper quartile is
  closest to the mean upper quartile); voom precision weights (Law et al. 2014; log2 counts per million with offsets 0.5
  and 1, lowess span 0.5 of square-root residual standard deviation on mean log count); weighted least squares; empirical
  Bayes moderated t (Smyth 2004; no trend, not robust). This is a re-implementation in numpy / statsmodels, tested
  against brute-force weighted least squares and analytic identities, **not** validated against the R packages.
- Normalised RNA-seq without counts (TPM / FPKM): log2(x + 1), genes kept if x >= 1 in at least as many samples as the
  smallest group, ordinary least squares, moderated t.
- Arrays: values of the GEO series matrix; if the 99th percentile exceeds 30 the matrix is taken as linear and
  transformed with log2(max(x, 1)); probes with a missing value in any sample are dropped; least squares, moderated t.
  Probe to gene: platform annotation (Entrez Gene ID); probes annotated to more than one gene are dropped; for several
  probes per gene the probe with the highest mean over all samples is kept (chosen without group labels).
- Paired designs: patient as a blocking factor in the design matrix. Technical replicates: averaged per individual.
- Mouse genes are mapped to human HGNC IDs through the HGNC / Alliance homology table; only one-to-one pairs are kept.
- Output per gene: log2 fold change, moderated t (the `statistic`), two-sided p, Benjamini-Hochberg q within the signature.
- No threshold on p or fold change is used anywhere downstream: scores use the full vector of moderated t values.

### 0.6 Reversal score and aggregation (fixed)
- Genes: the L1000 landmark genes (`pr_is_lm == 1`, Entrez ID -> HGNC ID) present in the disease signature; a signature
  needs at least 300 landmark genes to be scored.
- Score of one L1000 signature against one disease signature: **reversal = -Spearman correlation** between the disease
  moderated t values and the level-5 z-scores over the common landmark genes. Positive = the drug moves expression
  opposite to the disease contrast.
- Aggregation to the drug: within a cell line, the mean reversal over the drug's signatures at the **highest dose tested
  in that cell line** (all time points); then the **median over cell lines**. Drug = LINCS `pert_id`.
- Standardisation: for each disease signature the drug scores are converted to z-scores using the mean and standard
  deviation over all compounds in the extract.
- Drug identity: ChEMBL parent structure (M5 `chembl_id`) to LINCS `pert_id` by the first block (14 characters) of the
  standard InChIKey, which ignores salt form and stereochemistry labels. If several `pert_id` match one ChEMBL drug, their
  drug scores are averaged. Drugs without a structure or without a match are "not scored" (reported, not counted as
  absent effects).
- Fallback resource 2 (gene sets only): reversal = -(mean rank-normal score of the disease t values over the compound's
  up set - the same over its down set), at least 10 genes per set; drug identity by exact, case-insensitive name match to
  the ChEMBL preferred name or synonym; flagged.

### 0.7 PRIMARY TEST (one)
- Unit of analysis: drug (ChEMBL ID), database rows of M5 only (`source_type == database`).
- Genes relevant to a signature: for an AIS signature (role P) the **scoliosis-annotated AMC genes** (partition
  `amc_sc_intersection`) of the M5 table; for a hub-model signature the perturbed hub gene only.
- Class of a drug for a signature: **passing** = at least one `SAFE` row and no `REJECTED` row among the relevant genes;
  **rejected** = at least one `REJECTED` row and no `SAFE` row. Drugs with both a `SAFE` and a `REJECTED` row
  (**both classes**) are excluded from the primary test and analysed in a sensitivity analysis. Rows `NEEDS_MANUAL_REVIEW`
  do not define a class.
- A signature qualifies for the primary test if it has role P and at least 10 scored drugs in each class. Known from the
  M5 table before any outcome: no hub gene has a passing drug (CHRNG 14 rejected, RYR1 1, TNNI2 2, MYH3 literature rows
  only), so hub-model signatures cannot qualify and are analysed descriptively.
- Outcome per drug: the mean, over the qualifying P signatures, of its standardised reversal score.
- Statistic and test: Mann-Whitney U of passing versus rejected drugs, **one-sided (passing drugs reverse more)**,
  p by permutation of the class labels over drugs (200,000 permutations, seed 42, p = (1 + #(U* >= U)) / (B + 1)).
- Effect: AUROC = U / (n_pass x n_rej) (probability that a passing drug has the higher reversal score); 95 % interval =
  percentile bootstrap, drugs resampled within class, 10,000 resamples, seed sequence [42, 24, 1].
- Minimum sample: at least one qualifying P signature and at least **10 scored drugs per class**; otherwise
  'not assessable', with no p-value.
- 'supported' = raw one-sided p < 0.05 and AUROC > 0.5. The p-value is not corrected here.
- Covariates: the M0 gene covariates (publication count, CDS length, tau, LOEUF) do not apply, because no intersection
  versus AMC-only gene contrast is made; the unit is the drug. `covariate_adjusted = false`.
- Caveats fixed in advance: (i) the two classes differ in target class (the passing class is dominated by kinase inhibitors
  for FGFR2 and AKT1 gain of function, the rejected class by ion-channel and receptor blockers), so a difference in
  reversal can reflect drug class or transcriptional potency instead of the sign filter; (ii) L1000 profiles come from
  cancer cell lines, not muscle or bone cells; (iii) the M5 classes refer to congenital single-gene mechanisms, the P
  signatures to idiopathic scoliosis tissue; (iv) only phase II compounds are scored.

### 0.8 Secondary and exploratory analyses (uncorrected p-values, labelled)
- S1 Relevant genes = all AMC genes in the M5 table (intersection and AMC-only). AMC-only genes are used here as part of
  the disease gene set, not as negatives; a missing scoliosis annotation is predictable from a gene's earlier phenotype
  profile, so "not annotated" is not "no scoliosis".
- S2 Drugs in both classes assigned to passing, and assigned to rejected.
- S3 The primary comparison per P signature separately; the same for the asymmetry signatures (convention: concave minus
  convex) and descriptive percentiles of the drugs rejected for a hub gene against that hub's model signatures (no test).
- S4 Robustness of the score: negative cosine instead of Spearman; median over all doses instead of the highest dose;
  only signatures meeting the Broad "gold" criteria (`distil_cc_q75 >= 0.2` and `pct_self_rank_q25 <= 0.05`).
- S5 Linear model of the drug outcome on class with the drug's median transcriptional activity score (`tas`) as covariate.
- S6 Each class against all other compounds of the extract (descriptive AUROC).
- S7 If `maayanlab.cloud` is granted: the primary comparison repeated on the consensus gene sets (resource 2).
- S8 Descriptive: Spearman correlation between all signatures on the landmark genes and on all shared genes (for M25).
- Rule R2: no chondrocyte or osteoblast *specificity score* is used in any analysis of this step. The osteoblast and
  stromal-cell datasets enter only as disease expression signatures.

### 0.9 Determinism and outputs
Seed 42. `amc_sc.m24.run()` regenerates `results/m24/` and `data/processed/m24_*` offline from the cache.
`data/processed/m24_signatures.parquet`: dataset, contrast, role, organism, source gene ID, hgnc_id, entrez_id,
ensembl_gene_id, log fold change, statistic, p, q, id_source.

## 1. Sources, probes, holds (log)

- Probes: `data/processed/m24_source_probes.jsonl` (53 records). Reachable: `eutils.ncbi.nlm.nih.gov`,
  `www.ncbi.nlm.nih.gov`, `ftp.ncbi.nlm.nih.gov`, `www.ebi.ac.uk`. Blocked by the allowlist: `maayanlab.cloud`
  (requested after the primary result, **granted by the user**), `www.ilincs.org`, `lincs-dcic.s3.amazonaws.com`,
  `recount-opendata.s3.amazonaws.com` (not requested: not needed once L1000 level 5 was available). Denylisted:
  `s3.amazonaws.com` (clue.io). NCBI-generated count tables: present for GSE254300 and GSE208171, HTTP 404 for
  GSE311180, GSE324067, GSE100331, GSE256369. Probes were plain requests that are logged but not cached; every file
  whose content is used was downloaded through `amc_sc.fetch` (95 manifest entries, 343 MB, listed in
  `data/raw/MANIFEST_m24_entries.json`). No fetch failure was logged.
- **L1000:** `GSE70138_Broad_LINCS_Level5_COMPZ_n118050x12328_2017-03-06.gctx.gz`, 5,365,179,698 bytes, SHA-256
  `74dc32fee1cb652331462dd269f3de604fff8b49e3ff21e42e31b07b2bd52d3c`, SHA-512 equal to the publisher's checksum. Downloaded with parallel range requests to a
  scratch directory (27 min), decompressed (5.8 GB), filtered to 978 landmark genes x 107,404 compound signatures
  (1,796 compounds, 30 cell lines), stored as float16 (`data/raw/external/m24/lincs/...float16.npz`, 196 MB; no value
  exceeded the float16 range; z-scores keep about three significant digits), then both full files were deleted.
  GSE92742 (phase I, 20 GB) was not retrieved (time and disk; section 0.2).
- **Held commands (platform safety check could not run).** (1) The cell writing the background download script: not
  resubmitted; the user was informed by message and asked with `ask_user`; answer "Approve the GEO download"; then run
  unchanged. (2) A shell command `pip install --dry-run pydeseq2` with import checks: not resubmitted and not replaced;
  DESeq2 is not used. `h5py` 3.16.0 was installed afterwards with the environment tool because the GCTX file is
  HDF5 (`requirements_m24.txt`; the runner and the tests do not import it). The design sentence "no new package is
  installed" is therefore wrong for h5py (deviation D6). `.xlsx` files are read with a standard-library reader
  (`m24_sources.read_xlsx`); `openpyxl` is not installed.
- Caches extracted for this step: part 1 only `data/raw/external/chembl/` and `data/raw/external/hgnc/`; part 3 only
  `data/raw/external/mgi/HGNC_AllianceHomology.rpt`. Part 2 not extracted. The runner needs these three plus the
  repository files `results/m5/all_pairs_scored.parquet` and `data/processed/harmonized_gene_sets.parquet`.
- Environment: conda `amcsc`; no separate environment.

## 2. Deviations from the design (each with the time relative to results)

- **D1 (data integrity; after the first QC pass, before any reversal score existed).** GSE311180: the eight
  convex-side columns of the deposited TPM table are not aligned with its gene names. Evidence: Spearman correlation
  with an external paraspinal-muscle profile (GSE254300) 0.43 to 0.46 for these columns against 0.86 to 0.91 for the
  concave and control columns; correlation between a convex and a concave column of one patient about 0 after
  filtering (`results/m24/gse311180_column_alignment.csv`). Rule added: a column is used only if that correlation is
  at least 0.7. Consequences: the P contrast uses the concave-side sample of 8 patients against 5 controls (design:
  10 patients, mean of both sides); the asymmetry contrast of this dataset is not computed.
- **D2 (data integrity; same time).** Rule added: a contrast is excluded when the median pairwise sample correlation
  of its filtered log matrix is below 0.5. It removes both GSE103853 contrasts (Ryr1 I4898T mouse): the deposited
  series matrix has number-format corruption (7.5 % of values above 10^6, sample correlations about 0.28). The raw
  Agilent files were not re-processed (rule 4). GSE103854 (same submitter) has 2 probes with such values and is kept.
- **D3 (metadata; before values were read).** GSE324067: for patients SC1 and SC3 the convex / concave label differs
  between sample title and file name. The P contrast (apex versus non-curved) is unaffected; the asymmetry contrast
  uses the 4 patients with consistent labels.
- **D4 (after the primary result and after the per-signature descriptive AUROCs had been seen).** The design tied the
  secondary analyses S1, S2, S4, S5, S6 to the "qualifying" signatures. No signature qualifies, so these analyses use
  all three scored AIS-versus-reference signatures; the minimum of 10 drugs per class is kept for every test, and S5
  (first coded without that minimum) was gated the same way.
- **D5 (after the primary result).** `maayanlab.cloud` was requested and granted after the primary test had come out
  not assessable; S7 was pre-registered as conditional on that grant, its exact sub-analyses (all AMC genes, the two
  rules for drugs in both classes, single signatures) were fixed when coding it, before its values were seen.
- **D6** h5py installed (section 1). **D7** While reading file headers, one data row was printed for GSE311180 (TPM of
  A1BG) and one row of author statistics for GSE256369 (gene Rp1); neither was used.
- **D8 (clarification before values were read).** NCBI-generated counts are used when present (GSE254300,
  GSE208171), otherwise author counts. GSE311180, GSE324067 and GSE256369 carry gene symbols only
  (`id_source = symbol`): 5 of the 15 signatures, including 2 of the 3 AIS-versus-reference signatures.
- **D9** The registry screening of the 288 non-candidate hits used GEO type and title only; summaries were read for
  candidates. ArrayExpress hits of the query "paraspinal muscle": the first 100 of 2,797 were screened.
- Not done: phase I L1000; CREEDS and SigCom LINCS (same granted host, not downloaded: one consensus resource was
  pre-registered); recount-type resources (host blocked, not requested); re-processing of raw arrays (E-MTAB-980,
  E-MTAB-5755, E-MTAB-3608, GSE103853) and of the zebrafish single-cell atlas (GSE202639).

## 3. Results

### 3.1 Registry (`results/m24/dataset_registry.csv`, `registry_search_hits.csv`, `registry_search_queries.csv`)
26 queries, 311 hits, 23 candidates, 9 datasets included
(GSE110359, GSE311180, GSE324067, GSE254300, GSE100331, GSE103854, GSE32401, GSE208171, GSE256369). No dataset with a CHRNG or FBN2 perturbation was found; MYH3,
PIEZO2, RYR1, TNNI2 and ZC4H2 have one usable dataset each. No human AIS dataset with a healthy age-matched muscle
control was found.

### 3.2 Signatures (`data/processed/m24_signatures.parquet`, 191,522 rows; `results/m24/signature_summary.csv`)
| signature | role | units | data / IDs | genes tested | with HGNC ID | q < 0.05 | median sample r | flagged | kept |
|---|---|---|---|---|---|---|---|---|---|
| GSE110359|AIS_vs_healthy | P | 12 vs 5 | array / entrez | 22203 | 21625 | 0 | 0.991 | 2 | yes |
| GSE311180|AIS_vs_control | P | 8 vs 5 | norm / symbol | 13350 | 12237 | 341 | 0.934 | 0 | yes |
| GSE324067|apex_vs_noncurve | P | 6 vs 6 | counts / symbol | 13837 | 12714 | 30 | 0.757 | 0 | yes |
| GSE324067|concave_vs_convex | A | 4 vs 4 | counts / symbol | 12933 | 11971 | 0 | 0.742 | 0 | yes |
| GSE254300|idiopathic_concave_vs_convex | A | 5 vs 5 | counts / entrez | 15438 | 14759 | 1 | 0.953 | 0 | yes |
| GSE254300|congenital_concave_vs_convex | C | 5 vs 5 | counts / entrez | 15852 | 15092 | 0 | 0.948 | 0 | yes |
| GSE100331|Myh3_KO_vs_WT_quadriceps | H | 6 vs 6 | counts / ensembl | 13756 | 12218 | 0 | 0.980 | 0 | yes |
| GSE100331|Myh3_KO_vs_WT_tibialis_anterior | H | 6 vs 6 | counts / ensembl | 13604 | 12111 | 12 | 0.980 | 0 | yes |
| GSE100331|Myh3_KO_vs_WT_gastrocnemius | H | 6 vs 6 | counts / ensembl | 13856 | 12311 | 16 | 0.980 | 0 | yes |
| GSE100331|Myh3_KO_vs_WT_diaphragm | H | 6 vs 6 | counts / ensembl | 14076 | 12485 | 1 | 0.966 | 0 | yes |
| GSE103853|Ryr1_I4898T_vs_WT_soleus | H | 3 vs 3 | array / entrez | 15712 | 12961 | 152 | 0.282 | 0 | no: integrity rule (a): median pairwise sample correlation 0.282 < 0.5 |
| GSE103853|Ryr1_I4898T_vs_WT_EDL | H | 3 vs 3 | array / entrez | 15712 | 12961 | 144 | 0.302 | 0 | no: integrity rule (a): median pairwise sample correlation 0.302 < 0.5 |
| GSE103854|RYR1_patients_vs_controls | H | 5 vs 3 | array / entrez | 11690 | 11459 | 0 | 0.954 | 0 | yes |
| GSE32401|Tnni2_K175del_vs_WT_bone | H | 3 vs 3 | array / entrez | 5889 | 5550 | 2 | 0.921 | 1 | yes |
| GSE208171|ZC4H2_knockdown_vs_control | H | 3 vs 3 | counts / entrez | 15910 | 14938 | 5792 | 0.985 | 2 | yes |
| GSE256369|Piezo2_cKO_vs_control_soleus | H | 5 vs 4 | counts / symbol | 12907 | 11080 | 7 | 0.975 | 0 | yes |
| GSE256369|Piezo2_cKO_vs_control_gastrocnemius | H | 5 vs 4 | counts / symbol | 12744 | 10972 | 9 | 0.982 | 0 | yes |

Roles: P = AIS versus reference, A = asymmetry (concave minus convex), C = comparator (congenital scoliosis),
H = hub-gene model. Flagged samples (median correlation rule, none dropped): 2 in GSE110359, 1 in GSE32401, 2 in
GSE208171; moderated t with and without them correlate 0.84, 0.89 and 0.95 (Spearman). The GSE208171 signature (5,792
genes at q < 0.05 with 3 vs 3 cultures) reflects very small between-replicate variance; independence of the cultures
is not stated.
- **The three AIS-versus-reference signatures do not agree with each other** (S8, Spearman of moderated t over shared
  genes): stromal cells vs muscle +0.016 (11381 genes); stromal cells vs osteoblasts +0.009 (11105 genes); muscle vs
  osteoblasts -0.017 (9915 genes). There is no common "AIS signature" across these tissues in these data. The four Myh3
  knockout muscles agree with each other (0.38 to 0.70) and the idiopathic and congenital asymmetry signatures of
  GSE254300 correlate (+0.406 (14664 genes)), which argues that the asymmetry signal is not specific
  to idiopathic scoliosis. Full table: `results/m24/signature_correlations.csv` (105 pairs; descriptive).

### 3.3 PRIMARY TEST: not assessable
- M5 database drugs: 410. With a structure in the ChEMBL record: 275. Matched to a GSE70138 compound by InChIKey
  block and scored: **104** (`results/m24/m5_drug_l1000_mapping.csv`). 171 structures are not in GSE70138; 135 drugs
  have no structure (biologics, peptides, polymers). These are "not scored", not absent effects.
- Classes on the scoliosis-annotated AMC genes before mapping: 27 passing, 127 rejected, 25 in both. Scored:
  **7 passing**, **44 rejected**, 10 in both (43 scored drugs have no class).
- The pre-set minimum is 10 scored drugs per class. **Outcome: not assessable; no p-value, no effect estimate.**
  Reason: fewer than 10 scored drugs in a class on every AIS-versus-reference signature (passing 7, rejected 44 scored drugs).
- The 7 passing drugs are 5 AKT inhibitors (MK-2206, ipatasertib, afuresertib, capivasertib, GSK-690693; AKT1 gain of
  function), salirasib (HRAS) and dalfampridine (KCNH1). The FGFR inhibitors that pass for FGFR2 gain of function are
  rejected for FGFR1 loss of function and fall into "both".

### 3.4 Secondary and exploratory analyses (`results/m24/secondary_tests.csv`)
**Denominator.** The table holds 24 class comparisons: 2 perturbation resources, 4 score variants on the first
resource, 2 definitions of the relevant genes, 3 rules for drugs in both classes, 6 signatures. Only **3** of them
reach 10 drugs per class and carry a p-value; all p-values are one-sided, uncorrected and secondary. The other
19 rows are descriptive AUROCs on 4 to 9 passing drugs and 2 rows are S6 descriptions.
- The three tested rows:
  - S2, drugs in both classes counted as passing (L1000 level 5): 17 vs 44 drugs, AUROC 0.345 (95 % interval 0.202 to 0.499), one-sided p = 0.9697.
  - S7, consensus gene sets, relevant genes = all AMC genes: 13 vs 93 drugs, AUROC 0.522 (95 % interval 0.369 to 0.672), one-sided p = 0.4035.
  - S7, consensus gene sets, drugs in both classes counted as passing: 18 vs 66 drugs, AUROC 0.529 (95 % interval 0.387 to 0.669), one-sided p = 0.3538.
  None is below 0.05; the first lies on the wrong side of 0.5. [Lead correction at merge, 2026-11-30: the track's text attributed this to
  FGFR and multi-kinase inhibitors entering the passing class; no per-drug breakdown was computed, so that attribution
  is unsupported and has been removed.]
- Not tested (below the minimum), descriptive only: S1 7 vs 67 drugs, descriptive AUROC 0.401, no test (below 10 per class); S2 both counted as rejected 7 vs 54 drugs, descriptive AUROC 0.418, no test (below 10 per class);
  S4 cosine 7 vs 44 drugs, descriptive AUROC 0.357, no test (below 10 per class); S4 all doses 7 vs 44 drugs, descriptive AUROC 0.357, no test (below 10 per class); S4 gold signatures 4 vs 17 drugs, descriptive AUROC 0.368, no test (below 10 per class);
  S7 primary definition 9 vs 66 drugs, descriptive AUROC 0.519, no test (below 10 per class); S7 both counted as rejected 9 vs 75 drugs, descriptive AUROC 0.510, no test (below 10 per class).
  S5 (linear model with transcriptional activity) was not run: fewer than 10 passing drugs.
- Single signatures, L1000 level 5 (7 vs 44 drugs, descriptive, no test):
  - GSE110359|AIS_vs_healthy (secondary): AUROC 0.185
  - GSE254300|congenital_concave_vs_convex (exploratory): AUROC 0.231
  - GSE254300|idiopathic_concave_vs_convex (exploratory): AUROC 0.341
  - GSE311180|AIS_vs_control (secondary): AUROC 0.669
  - GSE324067|apex_vs_noncurve (secondary): AUROC 0.623
  - GSE324067|concave_vs_convex (exploratory): AUROC 0.506
- Single signatures, consensus gene sets (9 vs 66 drugs, descriptive, no test):
  - GSE110359|AIS_vs_healthy (secondary): AUROC 0.205
  - GSE254300|congenital_concave_vs_convex (exploratory): AUROC 0.416
  - GSE254300|idiopathic_concave_vs_convex (exploratory): AUROC 0.391
  - GSE311180|AIS_vs_control (secondary): AUROC 0.758
  - GSE324067|apex_vs_noncurve (secondary): AUROC 0.630
  - GSE324067|concave_vs_convex (exploratory): AUROC 0.471
  The per-signature values disagree in direction between the stromal-cell signature and the muscle and osteoblast
  signatures in both resources. With 7 to 9 passing drugs, 5 of them inhibitors of one kinase, these values describe
  how AKT inhibitor profiles relate to three unrelated signatures (3.2); they are not evidence for or against the
  sign filter, and no single value should be quoted alone.
- S6 (descriptive, compound level; one passing drug maps to two LINCS compounds, one rejected drug shares its
  compound with another): passing compounds versus all other compounds AUROC 0.414; rejected compounds
  0.469.
- Hub-model signatures (`results/m24/hub_model_descriptive.csv`): no hub gene has a passing drug. Scored rejected
  drugs: dantrolene (RYR1, GSE103854): z = +0.12, percentile 53; tirasemtiv (TNNI2, GSE32401): z = -0.68, percentile 22. Two drugs; no inference.
  The curarizing agents rejected for CHRNG are not in GSE70138 and no CHRNG expression dataset exists, so the M5
  curarizing-agent rejection cannot be examined at the expression level.

### 3.5 Reading
The question of M24 cannot be answered with the retrievable data. The limiting factor is coverage: phase II of L1000
profiles 7 of the 27 passing drugs. Nothing in the secondary analyses supports the hypothesis and nothing refutes it.
Independent of the drug question, the step shows (i) that public AIS expression data are sparse and partly defective
as deposited (one table with misaligned columns, one corrupted matrix among the hub models), and (ii) that the three
usable AIS-versus-reference signatures share no common direction. What would make the test assessable: L1000 phase I
(GEO GSE92742 level 5, 20 GB) for the remaining approved drugs, and an AIS muscle or bone dataset with age-matched
healthy controls. Research hypotheses only; not treatment guidance.

## 4. Gate and bundle
- `python scripts/gate.py m24`: 45 tests, 0 failures, 0 errors, 0 skipped (`results/gates/m24.json`). The suite runs
  `amc_sc.m24.run()` twice and compares the SHA-256 of every file under `results/m24/` and of
  `data/processed/m24_signatures.parquet` (identical). One run takes about 110 s.
- New files: `src/amc_sc/dexpr.py`, `reversal.py`, `m24_sources.py`, `m24_signatures.py`, `m24_registry.py`, `m24.py`;
  `tests/test_m24.py`; `results/m24/**`; `results/gates/m24.json`; `data/processed/m24_signatures.parquet`,
  `m24_source_probes.jsonl`; `data/raw/MANIFEST_m24_entries.json`; `requirements_m24.txt`; this file. No existing
  file was modified except `data/raw/MANIFEST.json` (through the fetch adapter).
- Session note: after the results sections were written the session stalled for more than 35 minutes and was
  stopped and resumed by the lead. Kernel state was lost, files were intact. No analysis was changed afterwards; the
  gate was run again on the final files before the bundle was written.
- Raw cache `m24_raw_cache.tar`: all of `data/raw/external/m24/` (343 MB, nothing left out).
- For M25: `data/processed/m24_signatures.parquet` (15 signatures; `role` and `id_source` columns; moderated t in
  `statistic`). Use the hub-model and asymmetry signatures with the caveats of 3.2; the P signatures do not agree.
