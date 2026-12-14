# CHANGELOG_m31 — M31: the proprioceptive route (third family, one primary test)

Track log of one step of plan M29-M36 (specification artifact 785b8be8; group 'Proprioception'). Working copy: own
directory; the lead merges the bundle and re-runs the gate. Seed 42. Environment `amcsc`.

## 0. Design (pre-registration)

**Logged: 2026-12-01T04:20:45Z (UTC).** At this time NO atlas-derived value had been joined to, tabulated by, or
inspected against the gene partition (intersection vs AMC-only) or against the AMC gene list at all (rule R1: not even
to count missing values). What had been inspected: host reachability and file listings (GEO, ArrayExpress), the GEO
SOFT records, column headers, author cell-type labels and cell/replicate counts per label of the four datasets below,
the share of each dataset's gene identifiers that match current MGI / HGNC identifiers (predictor tables alone, no gene
list), and the column names of `data/processed/gene_covariates.parquet` and `harmonized_gene_sets.parquet`.
Rule R2 (skeletal-lineage stopping rule) applies: no chondrocyte or osteoblast score is computed or used anywhere.

### 0.1 Question and literature grounding (cited, not re-derived)
Do genes shared by AMC and scoliosis act more often through the proprioceptive arc than AMC-only genes? Operationally:
are intersection genes more specific to proprioceptive sensory neurons (relative to the other dorsal root ganglion
(DRG) neuron types) than AMC-only genes?
Grounding: loss of Runx3-dependent proprioceptive neurons causes peripubertal scoliosis in mice without vertebral
dysplasia (Blecher et al. 2017, Dev Cell, doi 10.1016/j.devcel.2017.07.022); loss of Piezo2 in proprioceptive neurons,
but not in chondrogenic or osteogenic lineages, causes scoliosis and hip dysplasia (Assaraf et al. 2020, Nat Commun,
doi 10.1038/s41467-020-16971-6); ASIC2 mediates proprioceptive sensing and spinal alignment (Experimental Physiology
2023, doi 10.1113/ep090776; title verified through Crossref, full text not read). PIEZO2 is a project hub gene; M8
could not assess proprioceptive neurons (no such label in its atlases).
Outcome y = 1 for `partition == amc_sc_intersection`, y = 0 for `amc_only` (`in_A` genes of
`data/processed/harmonized_gene_sets.parquet`, read through `gene_covariates.parquet`, which carries the same partition).
**Label caveats stated in advance.** The membership label is curated (the Latypova et al. 2021 lists) and may reflect
ascertainment (better-studied genes acquire more phenotype annotations). AMC-only genes are not confirmed negatives:
'not annotated with scoliosis' is not 'no scoliosis' (a missing HPO scoliosis annotation is predictable from a gene's
earlier phenotype profile, follow-up test D). M8 (shared genes more specific to fetal skeletal myocytes and tenocytes)
is a property of the curated AMC gene set and did not generalise to other disease genes.

### 0.2 Source probes (one per host; log `data/processed/m31_source_probes.jsonl`)
| Source | Host | Result |
|---|---|---|
| GEO series/sample files and SOFT records (GSE139088, GSE131230, GSE249746, GSE208147, GSE147127, GSE59739) | ftp.ncbi.nlm.nih.gov, www.ncbi.nlm.nih.gov | reachable; files below cached through `amc_sc.fetch` (SHA-256 in MANIFEST) |
| ArrayExpress E-MTAB-8623 (Kim et al. 2020, spindle myonuclei) | ftp.ebi.ac.uk | reachable; the Files folder holds only IDF and SDRF (reads in ENA), no processed matrix and no nucleus labels: **not usable** (labels would need re-clustering, which is not allowed) |
| GSE147127 (Petrany et al. 2020, Millay lab) | ftp.ncbi.nlm.nih.gov | six unlabelled h5 count matrices, no spindle sample: not usable |
| GSE59739 (Usoskin et al. 2015, mouse DRG, 622 neurons) | ftp.ncbi.nlm.nih.gov | listed (11 MB); not downloaded: D1 and D2 cover the same neuron classes with more cells and genetically defined labels |
| MGI reports (HGNC_AllianceHomology.rpt from cache part 3; MGI_EntrezGene.rpt for symbol synonyms) | www.informatics.jax.org (user-granted) | HEAD 200; the first full download broke mid-transfer (proxy 'broken pipe' after 237 s, logged in fetch_failures.jsonl); a single resumable retry is running at the time of logging |
| Crossref (citation checks) | api.crossref.org | reachable |

### 0.3 Datasets, labels, processing (verified from GEO and the papers)
**D1 — PRIMARY atlas. Sharma et al. 2020, Nature 577:392 (doi 10.1038/s41586-019-1900-1).** GEO GSE139088, sample
GSM4130750 ('WT_1st'), file `GSM4130750_WT_1.csv.gz` (41,036,830 bytes). Adult mouse DRG (P28-42, all axial levels,
n = 6 biologically independent samples pooled, as stated in the paper), 10x Chromium v2/v3, Cell Ranger, mm10. The
file holds raw UMI counts for 20,924 gene symbols x 11,139 cells with an author 'Cell identity' row ("csv files include
counts for each transcript with cell identity information overlaid", GEO). The per-label cell counts equal the adult
counts in the paper's Figure 1a legend (e.g. Proprioceptors 234, Mrgprd/Nonpeptidergic nociceptors 2,817, C-LTMR 1,554,
Abeta-RA-LTMR 273, Abeta-Field 257, Adelta-LTMR 182, Sst 761, TrpM8 488). Labels: 15 neuron identities + 'Unknown' (82).
Author labels are used as deposited; no clustering by the analyst.
**D2 — secondary replication, genetically labelled populations. Zheng et al. 2019, Neuron 103:598
(doi 10.1016/j.neuron.2019.05.039).** GEO GSE131230, `GSE131230_rpkm.csv.gz` (author RPKM; Ensembl mouse gene IDs) and
`GSE131230_project-summary.csv.gz` (author column `neurontype`). Eight DRG neuron subtypes purified by FACS from
genetically labelled mice (3-12 weeks), bulk RNA-seq, 3-5 replicates each (26 samples); proprioceptors (PV-IRES-Cre;
Ai14) were sorted from thoracic, non-limb ganglia only. NOT single-cell: labels are genetic, not clusters.
**D3 — secondary, human. Yu et al. 2024, Nat Neurosci (doi 10.1038/s41593-024-01794-1).** GEO GSE249746,
`GSE249746_Expression_matrix_raw_counts.csv.gz` (39,757 gene symbols x 1,136 somata; laser-capture single-soma
Smart-seq2, STAR GeneCounts, GRCh38/GENCODE annotation 104; three adult donors) and the series matrix, whose per-sample
characteristic 'cell identity' is the author label: 17 labels, incl. 'hPropr' (112 cells) and 'Glia.cont' (70).
**D4 — secondary, proprioceptive end organ (muscle spindle). Bornstein et al. 2023, eLife 12:e81843
(doi 10.7554/eLife.81843).** GEO GSE208147, `GSE208147_Deseq_all_results.xlsx`: bulk RNA-seq of 5 microdissected
spindle samples and 6 samples of adjacent extrafusal muscle (deep masseter), with the authors' DESeq2-normalised counts,
rlog values, log2FoldChange (spindle vs muscle), p and padj, keyed by mouse gene symbol (22,384). Spindle RNA contains
intrafusal-fibre, capsule and sensory/fusimotor-ending transcripts (per the paper). Tissue labels are by dissection.
**No single-nucleus dataset with author intrafusal-fibre labels could be retrieved** (E-MTAB-8623 has no processed data
or labels); D4 is bulk tissue and is declared as such.

### 0.4 Gene identity and orthology (IDs, not symbols, carry every join)
* Mouse gene -> MGI ID. D2: by Ensembl gene ID (column 'Ensembl Gene ID' of `HGNC_AllianceHomology.rpt`). D1 and D4
  (symbols only): (i) exact current MGI marker symbol ('Marker Symbol' of the same report); (ii) otherwise an MGI
  synonym from `MGI_EntrezGene.rpt` (current markers, status 'O') that names exactly one MGI ID; otherwise unmapped.
  Symbols duplicated within a dataset (D1: the Excel-corrupted '1-Mar', '2-Mar') are dropped; if two dataset rows map
  to the same MGI ID, both are dropped. **Availability contingency fixed now (independent of any result):** if
  `MGI_EntrezGene.rpt` cannot be retrieved, step (ii) is omitted and this is reported as a deviation.
* MGI ID -> HGNC ID: one-to-one orthologues only, from `HGNC_AllianceHomology.rpt` (`amc_sc.modelorg.load_mouse_orthology`
  pairs; one-to-one = the human gene has exactly one mouse orthologue and that mouse gene exactly one human orthologue,
  as in `modelorg.to_human`). Human genes without a one-to-one orthologue have no mouse score ('not measured').
* D3 human symbols -> HGNC ID with the cached HGNC complete set (M0 release): (i) approved symbol of an Approved entry;
  (ii) otherwise a previous symbol naming exactly one Approved entry; (iii) otherwise a unique alias; else unmapped;
  rows mapping to the same HGNC ID are dropped.
* The outcome table is joined by `hgnc_id` only.

### 0.5 Variables
* Single-cell atlases (D1, D3): x(g,c) = ln(1 + 10^4 u(g,c) / U(c)), u = count, U(c) = total count of cell c over all
  rows of the file (unmapped rows included); expression e(g,t) = mean of x over the cells of label t (the unit of M8
  atlas L, ln(CPTT+1)). Fraction f(g,t) = share of cells of label t with u > 0.
* D2: e(g,t) = mean over the replicates of label t of log2(1 + RPKM) (author RPKM; unit of M8 atlas C).
* Included cell types T. D1: all labels except 'Unknown' with >= 20 cells (15 types). D2: all 8 subtypes. D3: all
  labels except 'Glia.cont' with >= 20 cells (14 types; hC.LTMR (9) and hTRPM8 (8) fall below 20 and are excluded).
* **Specificity score = the M8 definition** (`amc_sc.celltype_atlas.specificity`): z(g,t) = (e(g,t) - mean over T) /
  population SD over T (ddof 0); SD 0 -> z = 0 for all t and the gene is flagged `undetected`.
  Primary predictor: z_prop = z(g, 'Proprioceptors') in D1.
* D4 spindle specificity: s(g) = mean over the 5 spindle samples of log2(1 + normalised count) minus the mean over the
  6 muscle samples of log2(1 + normalised count) (authors' DESeq2 size-factor-normalised counts); s = 0 and flagged
  `undetected` if all 11 normalised counts are 0. (A z-score over two tissue groups is degenerate, hence the difference.)
* Every score entering a model is re-standardised within the analysed set (mean 0, SD 1, ddof 0), so effects are per SD.
* M0 covariates exactly as `amc_sc.m0.design` (z_log_cds, z_log_pubmed, z_tau, z_loeuf; gnomAD v2.1.1 CDS length and
  LOEUF; complete cases; z-scores within the analysed set).

### 0.6 PRIMARY TEST (one)
Firth-penalised logistic regression (`amc_sc.firthx.firth_table`) of y on intercept + the 4 M0 covariates + z_prop
(per SD). Effect: odds ratio per SD of proprioceptor specificity, 95% profile-penalised-likelihood interval. Statistic:
1-df penalised likelihood-ratio test; **one-sided, H1: OR > 1** (p_one = p_two/2 if beta > 0, else 1 - p_two/2, as in
M17). 'supported' = p_one < 0.05 and OR > 1; the lead applies the family correction (third family, size 4).
Reported with and without the covariates (adjusted = primary).
Inclusion: `in_A` genes with (i) a one-to-one mouse orthologue, (ii) that orthologue present in D1 after mapping,
(iii) complete M0 covariates. Undetected genes stay in with z = 0 (M8 rule). Genes whose orthologue is absent from the
D1 file are 'not measured' and excluded (the authors' gene filter is not documented, so absence is not read as zero).
**Not assessable** if fewer than 100 genes in the analysed set, fewer than 30 in either group, fewer than 20 cells
labelled 'Proprioceptors', SD(z_prop) = 0, D1 not retrievable, or the model does not converge.
Context (not a test): minimal detectable OR per SD at 80% power, one-sided alpha 0.05,
exp((1.645 + 0.842) / sqrt(n p (1 - p) (1 - R2))), p = share of intersection genes, R2 = from the OLS of z_prop on the
covariates; reported with the result.

### 0.7 Secondary analyses (all p-values uncorrected and labelled secondary/exploratory)
1. **Muscle spindle (D4).** Same model with s(g) per SD; adjusted and unadjusted; one-sided, H1: OR > 1. Minimum sizes as
   the primary. 1b: the authors' DESeq2 log2FoldChange instead of s(g) (genes with a non-missing value).
2. **Unadjusted primary** (no covariates), one-sided.
3. **Negative control (fixed now): nonpeptidergic nociceptor specificity** (D1 'Nonpeptidergic nociceptors', Mrgprd+;
   a pain/itch class with no proposed role in posture), adjusted, two-sided; 'passes' if two-sided p >= 0.05.
   Known dependence: z-scores sum to zero over T, so this score is not independent of z_prop.
4. **Replication in D2** (Zheng 2019): z(g, 'Proprioceptor'), adjusted, one-sided OR > 1; D2 negative control
   z(g, 'Nonpeptidergic Nociceptor'), two-sided.
5. **Human (D3)**: z(g, 'hPropr'), adjusted, one-sided OR > 1; D3 negative control z(g, 'hNP1'), two-sided. No orthology
   step.
6. **Sensitivity of the primary**: (a) expressed genes only: u > 0 in >= 10% of the cells of at least one type of T in
   D1; (b) fraction-based score z of f(g,t); (c) genes with a one-to-one orthologue absent from the D1 file entered with
   z = 0 (treated as undetected).
7. **Exploratory joint model**: z_prop (D1) and s(g) (D4) together, adjusted; per-term ORs and the 2-df penalised LR
   test (two-sided).
8. **Label QC (no outcome)**: expected positive score in the labelled type — proprioceptor (D1, D2): Pvalb, Runx3, Etv1;
   nonpeptidergic nociceptor (D1, D2): Mrgprd; hPropr (D3): PVALB (the authors' marker); spindle s(g) (D4): Egr3, Myh7b,
   Piezo2. Failures are reported as caveats; nothing is changed if a check fails.
9. **Descriptive**: per-gene table of all scores for the AMC genes (with partition), incl. PIEZO2; no test.

### 0.8 Outputs
`results/m31/`: `m31_primary_test.json`, `model_results.csv` (every model row), `amc_gene_scores.csv`,
`marker_qc.csv`, `atlas_celltypes.csv`, `id_mapping_summary.csv`, `power_context.json`; reusable
`data/processed/m31_specificity_scores.parquet` (genome-wide, by hgnc_id). `amc_sc.m31.run()` regenerates all of them
offline from the cache; `tests/test_m31.py` asserts invariants, schemas, brute-force agreement and byte-identical reruns,
never an empirical outcome. Synthetic fixtures are labelled SYNTHETIC and never written to results/.

## 1. Execution log (after the design was logged)
* 2026-12-01T04:20:45Z: design section above logged and saved unchanged as artifact `m31_design_snapshot.md`
  (version 3486b346-935e-434a-bb02-d6f58d060698) before any atlas value was joined to the AMC gene list or partition.
* Clerical note: section 0.2 says the MGI_EntrezGene.rpt retry "is running at the time of logging". The retry
  (`amc_sc.remote.fetch_ranged`, same host and URL, 6 range workers) had in fact finished at 04:20:28Z, 17 s before the
  logging time; the availability contingency of 0.4 therefore did not apply. Nothing else changed.
* The first runner call (first join of scores to the partition) was held by the platform safety check; the user
  approved it; `amc_sc.m31.run()` then ran once (66 s), followed by the gate (which runs the runner twice offline).
* The fetch adapter appended the broken-pipe record to the existing `data/raw/fetch_failures.jsonl`; that line belongs
  in `data/raw/fetch_failures_m31.jsonl` (side file, as in earlier steps) and the original file is to be left unchanged.
* No package was installed. `openpyxl` 3.1.5 (already in env `amcsc`, not pinned before) reads the GSE208147 xlsx and
  is listed in `requirements_m31.txt`.

## 2. Results (all values read back from results/m31/)
### 2.1 Data actually used
* D1 Sharma 2020: 15 author neuron types, 11,057 cells (all labels except 'Unknown', 82 cells); 'Proprioceptors' 234
  cells. D2 Zheng 2019: 8 subtypes, 26 samples. D3 Yu 2024: 14 author types with >= 20 cells (hC.LTMR 9 and hTRPM8 8
  cells and 'Glia.cont' 70 excluded by the design rule). D4 Bornstein 2023: 5 spindle and 6 extrafusal-muscle samples.
* ID mapping (`id_mapping_summary.csv`): D1 rows 19,040 current MGI symbol + 1,389 MGI synonym (451 unmapped, 33
  duplicate targets, 7 ambiguous synonyms, 4 duplicate symbols); D2 34,015 by Ensembl ID (4,813 unmapped); D3 38,975
  approved + 552 previous HGNC symbols (191 rows dropped as duplicate targets, 39 unmapped); D4 19,957 current + 1,368
  synonym. Human genes scored: D1 15,509, D2 16,757, D3 39,527, D4 14,525 (`m31_specificity_scores.parquet`).
* AMC genes: 441; with a one-to-one mouse orthologue 432; orthologue present in D1 418; complete M0 covariates 416
  (= primary analysed set, 221 intersection / 195 AMC-only); 13 of them undetected in D1 (z = 0).
* Label QC (0.7 item 8): all 12 pre-declared marker checks pass (D1 proprioceptor z: Pvalb 3.70, Runx3 3.74, Etv1
  2.30; Mrgprd 3.74 in nonpeptidergic nociceptors; D2 Pvalb 1.93, Runx3 1.59, Etv1 2.00, Mrgprd 2.27; D3 PVALB 2.77
  in hPropr; D4 spindle s: Egr3 3.65, Myh7b 8.81, Piezo2 3.85).

### 2.2 PRIMARY TEST
Firth, M0 covariates, D1 proprioceptor specificity per SD, n = 416 (221 / 195):
**OR 0.928 per SD (95% profile CI 0.764-1.126), one-sided p = 0.777 (two-sided 0.447) -> NOT SUPPORTED.**
Unadjusted: OR 0.929 (0.766-1.125), one-sided p 0.775. Context: minimal detectable OR per SD at 80% power 1.277
(R2 of the score on the covariates 0.0024); the 95% interval excludes ORs per SD above 1.126, i.e. it excludes an
effect of the minimal detectable size.

### 2.3 Secondary analyses (uncorrected; adjusted model first, unadjusted in brackets)
| Analysis | n (int/AMC-only) | OR per SD (95% CI) | p |
|---|---|---|---|
| S1 spindle s(g), D4 | 410 (220/190) | 0.910 (0.735-1.119) [0.953 (0.785-1.155)] | one-sided 0.814 [0.690] |
| S1b spindle, author log2FC | 410 (220/190) | 0.917 (0.738-1.136) [0.962 (0.793-1.167)] | one-sided 0.786 [0.654] |
| S3 negative control, D1 nonpeptidergic nociceptor | 416 (221/195) | 0.838 (0.683-1.023) [0.843 (0.692-1.021)] | two-sided 0.083 [0.081] -> passes |
| S4 D2 proprioceptor (Zheng) | 425 (224/201) | 0.951 (0.775-1.166) [0.916 (0.757-1.107)] | one-sided 0.686 [0.819] |
| S4 D2 negative control (nonpeptidergic) | 425 (224/201) | 0.882 (0.720-1.080) [0.890 (0.735-1.076)] | two-sided 0.224 [0.230] -> passes |
| S5 D3 human hPropr | 437 (228/209) | 0.938 (0.775-1.135) [0.918 (0.760-1.106)] | one-sided 0.747 [0.817] |
| S5 D3 negative control hNP1 | 437 (228/209) | 1.005 (0.827-1.219) [1.041 (0.863-1.256)] | two-sided 0.963 [0.674] -> passes |
| S6a expressed genes only (D1) | 289 (157/132) | 0.854 (0.673-1.080) [0.847 (0.671-1.066)] | one-sided 0.906 [0.921] |
| S6b fraction-based score (D1) | 416 (221/195) | 0.957 (0.784-1.169) [0.970 (0.801-1.175)] | one-sided 0.667 [0.623] |
| S6c absent orthologues as 0 (D1) | 429 (226/203) | 0.930 (0.768-1.126) [0.933 (0.772-1.126)] | one-sided 0.771 [0.766] |
| S7 joint (adjusted): D1 proprioceptor / D4 spindle | 401 (216/185) | 0.946 (0.776-1.154) / 0.909 (0.733-1.121) | 2-df two-sided 0.572 |

Every proprioceptor and spindle estimate is below 1 with an interval including 1, in mouse single-cell, mouse sorted
populations and human single-soma data alike; the three negative controls behave as negative controls (p >= 0.05).

### 2.4 Interpretation limits
* The membership label is curated (Latypova et al. 2021) and may reflect ascertainment. AMC-only genes are not
  confirmed negatives: 'not annotated with scoliosis' is not 'no scoliosis'.
* The score measures specificity among adult DRG neuron types (or spindle vs extrafusal muscle), not involvement in
  proprioception. Genes used by all mechanoreceptor classes are not proprioceptor-specific under it. Descriptive
  example (0.7 item 9, no test): PIEZO2 (intersection gene) has proprioceptor z 0.34 in D1, -1.38 in D2 and -0.24 in
  D3, but spindle s(g) 3.85. A null here therefore does not exclude a proprioceptive route through genes shared with
  other mechanoreceptors; it excludes enrichment of proprioceptor-restricted expression among shared genes.
* Adult tissue (mouse P28-42, 3-12 weeks; adult human donors); AMC arises prenatally.
* Mouse scores rest on one-to-one orthologues (9 AMC genes without one; 14 with an orthologue absent from D1).
* No single-nucleus intrafusal-fibre dataset with author labels was retrievable; D4 is bulk microdissected tissue
  (includes capsule, sensory and fusimotor-ending transcripts) and is a tissue, not a cell-type, contrast.
* Like M8, the test is confined to the curated AMC gene set; rule R2 respected (no chondrocyte/osteoblast score).

## 3. Deviations and post hoc changes
1. Spindle secondary uses bulk microdissected spindle vs extrafusal muscle (D4), not a single-nucleus dataset with author
   intrafusal labels as the task names: none was retrievable (Kim et al. 2020, E-MTAB-8623: IDF/SDRF only; GSE147127
   is a different study without spindle samples). Declared in the design before any result.
2. D2 (Zheng 2019) is sorted-population bulk RNA-seq, not single-cell; used only as a secondary (declared in design).
3. Human D3: two author neuron types with fewer than 20 cells (hC.LTMR 9, hTRPM8 8) and 'Glia.cont' (70) are outside the
   specificity denominator (design rule). D1 'Unknown' (82 cells) likewise.
4. Reduced gene coverage by the fixed ID rules: primary n 416 of 441 AMC genes (9 without a one-to-one orthologue, 14
   orthologue absent from D1, 2 incomplete M0 covariates); S6c re-enters the 14 (n 429), with no change in conclusion.
   D3 drops 191 symbol rows whose approved and former symbols both occur in the file (design rule: both dropped).
5. MGI_EntrezGene.rpt: first download broke mid-transfer (proxy 'broken pipe'; the adapter logs any ProxyError as a
   block); one retry with the repository's resumable range downloader, same host and URL. Clerical inaccuracy in 0.2
   (retry already finished, see section 1).
6. The E-MTAB-8623 listing was probed with curl (listing only, nothing cached); its probe-log time is approximate.
7. GSE59739 (Usoskin 2015) was listed but not downloaded (reason in 0.2).
8. An extra output, `results/m31/sources_and_settings.json` (datasets, URLs, included types, thresholds), not in the
   0.8 list. No analysis, threshold or definition was changed after the design was logged.

## 4. Gate
`python scripts/gate.py m31`: 25 tests, 0 failures, 0 errors, 0 skipped (2026-12-01T05:03:28Z; rerun on the final
state of the working copy at 05:23:34Z with the same counts, recorded in results/gates/m31.json). The gate reruns
`amc_sc.m31.run()` twice with the network disabled and requires byte-identical outputs (8 result files + the scores
parquet); it refits the primary with the second Firth implementation (`amc_sc.stats`) from the saved tables and
recomputes three genes' D1 scores from the raw text lines.

## 5. Files
* New modules: `src/amc_sc/proprio.py` (loaders, aggregation, ID mapping), `src/amc_sc/m31.py` (runner); tests
  `tests/test_m31.py`; `requirements_m31.txt`.
* Results: `results/m31/` (m31_primary_test.json, model_results.csv, amc_gene_scores.csv, marker_qc.csv,
  atlas_celltypes.csv, id_mapping_summary.csv, power_context.json, sources_and_settings.json); `results/gates/m31.json`.
* Intermediates: `data/processed/m31_specificity_scores.parquet` (genome-wide, by hgnc_id; reusable),
  `data/processed/m31_source_probes.jsonl`.
* Provenance: `data/raw/MANIFEST_m31_entries.json` (8 entries), `data/raw/fetch_failures_m31.jsonl`.
* New raw files (`m31_raw_cache.tar`, 154,897,520 bytes in total, all under data/raw/external/m31/):
  GSM4130750_WT_1.csv.gz 41,036,830 (eaa5e36b...), GSE131230_rpkm.csv.gz 2,548,880, GSE131230_counts_official.csv.gz
  1,089,949, GSE131230_project-summary.csv.gz 1,318, GSE249746_Expression_matrix_raw_counts.csv.gz 11,830,344,
  GSE249746_series_matrix.txt.gz 52,412, GSE208147_Deseq_all_results.xlsx 9,884,919, MGI_EntrezGene.rpt 88,452,868
  (27e99215...). Full SHA-256 in MANIFEST_m31_entries.json.
* Reused cache files (not in m31_raw_cache.tar; extract from the existing caches): `data/raw/external/mgi/
  HGNC_AllianceHomology.rpt` (cache part 3, sha256 ed10deb6...) and `data/raw/external/hgnc/hgnc_complete_set.txt`
  (cache part 1, sha256 46b83736...).
