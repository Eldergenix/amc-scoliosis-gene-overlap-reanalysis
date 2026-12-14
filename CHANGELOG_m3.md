# CHANGELOG_m3 — Track M3: 3D structural variant pleiotropy and AIS GWAS convergence

Tags: **[DECISION]** a choice made; **[CAVEAT]** a limitation on interpretation; **[FAILURE]** something that did not
run or a source that was unreachable; **[TARGET]** a pre-stated empirical target with its outcome.
This file belongs to track M3 only; `CHANGELOG_RESEARCH.md` is not edited by this track.

## 1. Design fixed before any variant label, coordinate or GWAS statistic was inspected (2026-11-29, about 04:30 UTC)

At the time this section was written only the following had been looked at: directory listings of the ClinVar and
GWAS Catalog FTP sites, GWAS Catalog study metadata (accession, sample size, whether full summary statistics exist),
the AlphaFold DB API metadata for the five UniProt accessions, and the HPO release tag. No ClinVar row, HPO annotation,
coordinate or association statistic had been read.

### 1.1 ClinVar selection
- **[DECISION]** Source: `variant_summary.txt.gz` (NCBI ClinVar tab-delimited release). Rows are selected by Entrez
  `GeneID` (from the harmonized table: MYH3 4621, PIEZO2 63895, RYR1 6261, FBN2 2201, TNNI2 7136 — read from
  `harmonized_gene_sets.parquet`, never from symbols), `Assembly == GRCh38`.
- **[DECISION]** Clinical significance: the field is split on `;`; a record is kept if one component is exactly
  `Pathogenic`, `Likely pathogenic` or `Pathogenic/Likely pathogenic`. Conflicting classifications are excluded.
- **[DECISION]** Single amino-acid substitution: the `Name` field must end in `(p.Xxx<pos>Yyy)` with both three-letter
  codes among the 20 standard amino acids and Xxx != Yyy (no Ter, no `=`, no frameshift/indel notation). The
  nucleotide-level variant type is not restricted (a multi-nucleotide change giving one substitution is kept).
- **[DECISION]** Review status is kept as a column and is not a primary filter. Pre-specified sensitivity run:
  only records whose review status contains "criteria provided" (i.e. not "no assertion criteria provided"),
  "reviewed by expert panel" or "practice guideline".
- **[DECISION]** One row per ClinVar VariationID. Spatial tests work on unique residue positions per class.

### 1.2 Allele labels (disease-level annotation, NOT per-patient phenotype)
- **[DECISION]** Conditions are taken from `PhenotypeIDS` (split on `|` and `;`), each condition being a list of
  cross-references. OMIM and Orphanet identifiers are looked up in HPO `phenotype.hpoa` (`OMIM:<n>`, `ORPHA:<n>`).
  An HPO annotation counts unless its qualifier is `NOT` or its frequency is `0/n` or `HP:0040285` (Excluded).
- **[DECISION]** A condition is *scoliosis-positive* if any of its OMIM/Orphanet records is annotated with HP:0002650
  (Scoliosis) or a descendant (`is_a` closure in `hp.obo`); *contracture-only* if it is annotated with HP:0002804
  (Arthrogryposis multiplex congenita) or HP:0001371 (Flexion contracture) or a descendant of either, and not with a
  scoliosis term; *other* if it has HPO annotations of neither kind; *uninformative* if it has no OMIM/Orphanet
  identifier with HPO annotations (e.g. "not provided", MedGen-only or MONDO-only conditions).
- **[DECISION]** Allele label: `scoliosis_positive` = at least one scoliosis-positive condition and no contracture-only
  condition; `contracture_only` = at least one contracture-only condition and no scoliosis-positive condition;
  `mixed` = both; `unlabelled` = neither. Unlabelled alleles are never assigned to a class.
- **[CAVEAT]** The label says "this allele was submitted to ClinVar under a disease entity whose HPO annotation
  includes / does not include scoliosis". It is not the phenotype of the carrier. HPO annotates a feature if it is
  reported in the disease at any frequency.

### 1.3 Structures
- **[DECISION]** UniProt accessions from the HGNC table (`uniprot_ids`). AlphaFold DB (latest version served by the
  API at retrieval). Single-model proteins: MYH3, TNNI2. Proteins above the single-model length (PIEZO2, RYR1, FBN2):
  overlapping fragment models from the AlphaFold DB human proteome archive; fragment-to-UniProt offset is verified by
  exact sequence match against the UniProt canonical sequence. Distances are computed only within one fragment
  containing both residues; pairs sharing no fragment are "not assessed". If a pair shares several fragments, the
  fragment maximising the smaller of the two residues' distances to the fragment ends is used (most central).
  The per-variant table carries the coordinates of the fragment in which the residue is most central.
- **[DECISION]** A variant is retained only if the ClinVar reference amino acid equals the residue at that position in
  the model sequence; mismatches are reported and excluded.

### 1.4 Spatial test (per protein)
- **[DECISION]** Units: unique residue positions. A position carrying alleles of both classes is "both" and is excluded
  from the two-class test (counted). `mixed` alleles are excluded from the primary test.
- **[DECISION]** Assessability: at least 5 unique positions in each class; otherwise "not assessable" (counts only).
- **[DECISION]** Statistics, all with 10,000 label permutations (class sizes fixed, seed 42), one-sided upper tail,
  p = (1 + #{T_perm >= T_obs}) / (B + 1):
  - `T_sep_3d` (primary, decides the target): mean between-class C-alpha distance minus mean within-class distance
    (within-class pairs of both classes pooled), over assessable pairs.
  - `T_nn_3d`: fraction of positions whose nearest assessable neighbour has the same label.
  - `T_sep_seq`, `T_nn_seq`: the same with |i - j| sequence separation instead of 3D distance (linear-proximity control).
  - `T_sep_3d_resid`: `T_sep_3d` computed on the residuals of an ordinary least-squares regression of pair distance on
    log(1 + sequence separation) over the assessable pairs (partial-Mantel-type statistic: 3D beyond linear proximity).
  - Domain membership: chi-square statistic of the label x domain contingency table (UniProt features; category rule
    fixed in section 2 before any test is run), same permutation scheme.
- **[DECISION]** Sensitivity runs: (a) positions with pLDDT >= 70 only; (b) review-status filter of 1.1;
  (c) `mixed` alleles counted as scoliosis-positive. Sensitivity runs do not decide the target.
- **[DECISION]** Multiplicity: Holm correction of the primary `T_sep_3d` p-values across the assessable proteins
  (BH reported alongside).
- **[TARGET]** (fixed now) "Scoliosis-positive and contracture-only alleles are spatially separated (permutation
  p < 0.05 after Holm correction, `T_sep_3d`) in at least one hub": met / unmet / not assessable, per protein.

### 1.5 AIS GWAS
- **[DECISION]** Primary study: GCST008789 (PMID 31417091; 5,327 Japanese cases, 73,884 controls, sexes combined) — the
  largest AIS GWAS with public genome-wide summary statistics in the GWAS Catalog. Secondary (replication /
  sensitivity, never deciding a target): GCST90179478 (PMID 38277211; 1,358 European cases, 12,507 controls) and
  GCST006902 (PMID 30395268; multi-ancestry meta-analysis). GCST008788 is the female-only subset of the primary study
  and is not analysed.
- **[DECISION]** Gene model: GRCh37 gene coordinates of the canonical transcripts in gnomAD v2.1.1
  `lof_metrics.by_gene` (start/end), joined to HGNC by Ensembl gene ID; protein-coding, autosomal; the extended MHC
  (chr6:25,000,000-34,000,000) is excluded. Genome build of each summary-statistics file is verified, not assumed.
- **[DECISION]** SNP-to-gene: a SNP is assigned to every gene whose body +/- 10 kb contains it. Per-SNP statistic:
  chi-square(1 df) recovered from the reported p-value. Genes with fewer than 5 SNPs are not scored.
- **[DECISION]** Gene statistics (no LD reference is used, so these are NOT LD-aware gene tests):
  primary `mean_chi2` (mean chi-square over the window; null expectation 1 irrespective of LD, variance depends on LD
  and SNP count); secondary `minp_adj` = residual of -log10(min p) after OLS on log10(n_snps), log10(n_snps)^2 and
  log10(gene length) over all scored genes.
- **[DECISION]** Tests: (i) intersection vs AMC-only; (ii) intersection vs all other scored genes; (iii) top 200 novel
  diffusion candidates (background partition, non-seed, largest `rwr_z` in the M1 atlas; chosen before joining to the
  GWAS table) vs the other background-partition network genes. For each: one-sided Mann-Whitney (set greater) on the
  gene statistic; competitive OLS regression of the rank-based inverse-normal-transformed gene statistic (ranks over
  all scored genes) on the set indicator + log10(gene length) + log10(n_snps), HC3 standard errors, one-sided p for the
  indicator; and a matched label permutation (10,000 draws within quintiles of n_snps) as a cross-check.
  Comparison (iii) is repeated with log10(network degree) as an extra covariate.
- **[TARGET]** (fixed now) "AIS association is enriched in intersection genes vs AMC-only genes (p < 0.05)" and "... in
  the top-200 diffusion candidates vs background (p < 0.05)": decided by the one-sided competitive-regression p on
  `mean_chi2` in the primary study. Mann-Whitney, permutation, `minp_adj` and the secondary studies are reported
  next to it and do not change the outcome.
- **[DECISION]** Heritability enrichment (stratified LD-score regression) needs annotation-specific LD scores from a
  reference panel. If these cannot be obtained it is reported as NOT assessed; no gene-set test is relabelled.

## 2. Decisions taken during execution, each recorded before the result it affects was computed

### 2.1 Fixed after seeing file layouts and UniProt feature types, before any test (about 05:30 UTC)
- **[DECISION]** Domain category for the domain-membership test and the `domain` column: first UniProt feature
  containing the residue, by type priority Domain > Repeat > Zinc finger > Transmembrane > Intramembrane >
  Topological domain > Coiled coil > Region > Motif (then by start). `domain_class` strips repeat numbering
  ("EGF-like 12; calcium-binding" -> "EGF-like; calcium-binding"); the test uses `domain_class`. Residues in no
  feature are "unannotated".
- **[DECISION]** GCST008789 has two p-value columns; the fixed-effect column `P` is used (`P(R)`, random effects, is not).
- **[DECISION]** Added before any GWAS statistic existed: (a) an exploratory comparison "all scoliosis-list genes vs all
  other genes" (not a target); (b) a calibration check of the regression test with random gene sets (2,000 draws) of
  the same size as the tested sets; (c) genome-build verification by coordinate concordance between the three files.
- **[DECISION]** Multi-gene ClinVar records (bulk file: `GeneID = -1`; E-utilities: more than one gene in `genes`) are
  not selected, as implied by selecting on a single Entrez GeneID.

### 2.2 Post hoc exploratory analysis, defined at about 06:50 UTC after the allele LABEL COUNTS were seen and before any coordinate or spatial statistic was computed
- The pre-specified labelling produced no usable contracture-only class in any hub: at that point (E-utilities route) a single RYR1 allele
  was contracture-only and no other hub had any (see section 4). So that the spatial
  machinery is exercised on real data and the general allelic-pleiotropy question is not left empty, one exploratory
  analysis was added. It is labelled **post hoc / exploratory** in every output, it does not decide any target, and
  it does not test scoliosis-positive vs contracture-only.
- **[DECISION]** Exploratory disease-entity separation. Entity = OMIM identifier of a submitted condition (conditions
  without an OMIM number are ignored). An allele belongs to entity e if e is the only OMIM entity it was submitted
  under. For each protein and each pair of entities with at least 5 unique residue positions each (positions carrying
  alleles of both entities excluded), the same statistics as in 1.4 are computed with 10,000 label permutations.
  Holm correction over all entity pairs of all proteins. Output: `results/m3/exploratory_disease_entity_separation.csv`.
- **[DECISION]** A frequency-based split (scoliosis frequent vs infrequent within a disease) was considered and NOT run:
  HPO gives no frequency for scoliosis in several of the relevant entities (e.g. OMIM:618436, OMIM:601680,
  OMIM:272460), so such a split would rest on analyst judgement.

### 2.3 Added at about 07:50 UTC, after the gene-level table of the primary study was inspected for plausibility (top genes, SNP counts) and before any gene-set comparison was computed
- **[CAVEAT]** Circularity. The top gene-level signals of the primary study are LBX1, ADGRG6 and BNC2. The Latypova
  scoliosis list was compiled from the literature, which includes AIS GWAS loci (ADGRG6 = GPR126 and BNC2 are in the
  list). Enrichment of scoliosis-list or intersection genes can therefore partly restate how the list was built.
- **[DECISION]** Sensitivity run for every comparison: genes at genome-wide-significant loci of the same study
  (gene-level minimum p < 5e-8) are removed from both groups. This run does not decide a target.

## 3. Data sources actually used (all hashed in `data/raw/MANIFEST.json`)

- ClinVar `variant_summary.txt.gz`, NCBI FTP, last modified Mon, 23 Nov 2026 13:53:33 GMT, 458,570,768 bytes, 9,356,209 data rows, MD5 verified against the publisher's `.md5` file, SHA-256 `1d910abfb5b576d9...`. The rows of the five GeneIDs are kept as `clinvar/variant_summary.hub_genes_extract.tsv.gz` (the runner needs only this extract).
- ClinVar through NCBI E-utilities (esearch + esummary, db build Build261123-1425.2, retrieved 2026-11-29T06:17 UTC): cross-check only (see 4.1).
- HPO release v2026-09-01 from the HPO project's GitHub releases: `phenotype.hpoa` (header version 2026-09-02) and `hp.obo`. `purl.obolibrary.org` and `ontology.jax.org` are not on the allowlist and were not needed.
- UniProtKB REST entries (JSON) for P11055, Q9H5I5, P21817, P35556, P48788 (entry versions in `variant_filter_counts.json`; last annotation update 2026-11-04).
- AlphaFold DB version 6 (models created 2025-08-01): `AF-P11055-F1`, `AF-P48788-F1` from the API/files endpoint; fragment models `AF-Q9H5I5-F1..F8`, `AF-P21817-F1..F20`, `AF-P35556-F1..F9` extracted from `UP000005640_9606_HUMAN_v6.tar` (5,177,506,304 bytes, last modified Sun, 24 Aug 2025 10:51:42 GMT) on ftp.ebi.ac.uk.
- Ensembl REST (retrieved 2026-11-29): MANE Select protein sequences of the five transcripts; variation endpoint on GRCh37 and GRCh38 for the genome-build check.
- GWAS Catalog GCST006902 (secondary; PMID 30395268; 2,295 East Asian ancestry cases, 11,084 East Asian ancestry controls, 1,503 European ancestry cases, 18,594 European ancestry controls): `Genomewide_Summmary_Stats_TSRH.tsv.valid.gz`, 55,486,840 bytes, MD5 verified against the publisher's `md5sum.txt`; 3,483,880 rows, 3,414,850 autosomal SNPs used, lambda_GC 1.066, mean chi-square 1.095.
- GWAS Catalog GCST008789 (primary; PMID 31417091; 5,327 Japanese ancestry cases, 73,884 Japanese ancestry controls): `AIS_ImputationMETA.RSQR03_MAF005.txt.gz`, 217,991,744 bytes, MD5 verified against the publisher's `md5sum.txt`; 9,570,454 rows, 9,291,511 autosomal SNPs used, lambda_GC 1.161, mean chi-square 1.205.
- GWAS Catalog GCST90179478 (secondary; PMID 38277211; 1,358 European ancestry cases, 12,507 European ancestry controls): `GCST90179478_buildGRCh37.tsv.gz`, 122,437,859 bytes, MD5 verified against the publisher's `md5sum.txt`; 8,110,512 rows, 7,908,664 autosomal SNPs used, lambda_GC 1.043, mean chi-square 1.053.
- GWAS Catalog REST API v2 (study metadata; study list for the trait). The v1 API and the summary-statistics API answer HTTP 410 (retired).
- gnomAD v2.1.1 `lof_metrics.by_gene` (GRCh37 gene coordinates; already cached by M0) and the M1 atlas `genome_wide_amc_sc_diffusion_ranks.parquet`.

### Network and download notes
- **[FAILURE -> fixed]** Disk: the data volume ran full (0 bytes free) while the first ClinVar download was running; the partial file was removed. Nothing was recorded from a partial file. Space was freed later and every large file was then downloaded completely and verified.
- **[FAILURE -> fixed]** Throughput: for about three hours connections through the sandbox proxy stalled or broke at random (20-100 kB/s in total; single-request downloads of ClinVar broke after 1.9 MB; `ProxyError ... Broken pipe`). `src/amc_sc/remote.py` was written for this: parallel HTTP Range chunks that continue from the last byte after a stall, hedged small requests, resume files, length and MD5 verification. Entries in `data/raw/fetch_failures.jsonl` for ftp.ncbi.nlm.nih.gov, ftp.ebi.ac.uk and rest.ensembl.org are these transient failures (the Ensembl one is tagged "blocked by proxy" by `fetch.py` although the host is allowlisted; it succeeded on retry).
- **[DECISION]** The AlphaFold human proteome archive (4.8 GB) was not downloaded. Its members are sorted by name, so the fragment models were located by binary search over tar headers with Range requests and downloaded individually (37 files, 7.3 MB). There is therefore no hash of the whole archive; each member is hashed and its byte offset recorded (`alphafold/UP000005640_9606_HUMAN_v6.tar_index.json`).
- **[DECISION]** While the bulk ClinVar file could not be downloaded, the same selection was built from E-utilities so that work could continue. When the bulk file arrived it became the source of every reported number, as specified; the E-utilities extract is kept as a cross-check.
- **[FAILURE]** LD scores: the LDSC project's published location `data.broadinstitute.org/alkesgroup/LDSCORE/` (access granted) redirects to `alkesgroup.broadinstitute.org` (access granted), which answers HTTP 404 for `eas_ldscores.tar.bz2`; the page lists a bucket on `storage.googleapis.com`, which is on the sandbox denylist. No LD scores and no reference-panel genotypes were obtained.
- No package was installed. Biopython (already in `amcsc`) is used for one pairwise alignment.

## 4. Results

### 4.1 ClinVar selection and labels (counts at every filter)

| Gene | rows (both assemblies) | GRCh38 rows | P/LP | single amino-acid substitution | unique variation IDs | retained on model | unique positions | pLDDT < 70 |
|---|---|---|---|---|---|---|---|---|
| FBN2 | 8599 | 4288 | 138 | 90 | 90 | 90 | 61 | 3 |
| MYH3 | 4016 | 2004 | 140 | 43 | 43 | 43 | 40 | 7 |
| PIEZO2 | 3169 | 1579 | 151 | 26 | 26 | 26 | 21 | 3 |
| RYR1 | 22844 | 11401 | 816 | 280 | 280 | 280 | 199 | 16 |
| TNNI2 | 254 | 127 | 15 | 9 | 9 | 9 | 7 | 7 |

| Gene | scoliosis-positive | contracture-only | mixed | unlabelled |
|---|---|---|---|---|
| FBN2 | 76 | 0 | 0 | 14 |
| MYH3 | 23 | 0 | 0 | 20 |
| PIEZO2 | 18 | 0 | 0 | 8 |
| RYR1 | 113 | 0 | 1 | 166 |
| TNNI2 | 7 | 0 | 0 | 2 |

- Total retained: 448 variants (237 scoliosis-positive, 0 contracture-only, 1 mixed, 210 unlabelled).
- **[CAVEAT]** No hub has a contracture-only allele in the bulk-file selection (0 of 448; one RYR1 allele is `mixed`). Every OMIM/Orphanet arthrogryposis entity under which these alleles were submitted (Freeman-Sheldon 193700, DA2B3 618436, DA2B 601680, CPSFS1A/1B 178110/618469, DA5 108145, DA3 114300, DAIPT 617146, Marden-Walker 248700, CCA 121050) carries an HPO scoliosis annotation in at least one of its OMIM/Orphanet records. A disease-level annotation cannot express "this allele causes contractures without scoliosis". `results/m3/condition_classification.csv` lists every condition with its class.
- **[CAVEAT]** The single `mixed` allele (RYR1) owes its contracture-only condition to a submission under "Lynch syndrome 5" (OMIM:614350 / ORPHA:144), whose Orphanet record carries a flexion-contracture annotation. It is an artefact of submission-level condition data, not evidence about RYR1.
- **[CAVEAT]** Conditions named only by Orphanet group entries ("Distal arthrogryposis" ORPHA:97120, "Arthrogryposis multiplex congenita" ORPHA:1037), by MedGen identifiers, or as "not provided" / "<gene>-related disorder" have no HPO disease annotation and are uninformative under the rule; those alleles are unlabelled.
- **[CAVEAT]** `variant_summary` lists every condition asserted for a variant in any submission; the classification is the variant-level aggregate. A condition may therefore come from a submission whose own classification differs from the aggregate.
- Cross-check of the two ClinVar routes: 447 of 448 bulk-file variants are also selected from E-utilities (447 there); protein change identical for 447; label identical for 392. The esummary record lists fewer conditions per variant: 54 of the 55 label differences are alleles that are scoliosis-positive from the bulk file and unlabelled from E-utilities; the 55th is the RYR1 "Lynch syndrome 5" allele, `mixed` from the bulk file and contracture-only from E-utilities (crosstab bulk / E-utilities: {'mixed / contracture_only': 1, 'scoliosis_positive / scoliosis_positive': 182, 'scoliosis_positive / unlabelled': 54, 'unlabelled / unlabelled': 210}). Contracture-only alleles per route: bulk file 0 in every hub; E-utilities 1 in RYR1 and 0 elsewhere. Under either route every hub is far below the 5-position threshold, so the spatial test is not assessable.
- **[CAVEAT]** The label counts differ between routes (e.g. RYR1 scoliosis-positive 113 from the bulk file, 63 from E-utilities). The bulk file was adopted as primary after both sets of counts had been seen; it is the source the task names, and the outcome of the target is the same under both.

### 4.2 Structures and residue mapping

- **[FAILURE -> fixed]** Isoform numbering. ClinVar names PIEZO2 variants on the MANE Select transcript NM_001378183 / ENST00000674853 (2865 aa); the AlphaFold model is the UniProt canonical isoform (2752 aa). With direct numbering only 8 of 26 reference residues matched. **Departure from the task** (which says report and exclude): the MANE protein of each hub is fetched from Ensembl and aligned to the model sequence; only identically aligned residues are mapped (2751 of 2752 model residues for PIEZO2). After the fix 26 of 26 PIEZO2 variants are retained, 19 of them renumbered (`numbering = mane_alignment`; `clinvar_position` keeps the printed position). For the other four hubs the MANE protein equals the model sequence and nothing changes. No test outcome depends on this.
- Reference-residue check after mapping: 448 of 448 variants match the model residue; 0 excluded.
- Fragment models: residue numbering inside each fragment file is 1..n; fragment k starts at UniProt residue 200(k-1)+1. This offset is verified by exact sequence match for every fragment, and the fragments jointly cover every residue.
- **[CAVEAT]** A distance is defined only inside one fragment (window 1,400 residues); residue pairs more than about 1,200 positions apart are not assessed. AlphaFold models are single-chain predictions: no oligomer (RYR1 and PIEZO2 function as homo-oligomers), no ligands, no membrane.
- **[CAVEAT]** TNNI2: 7 of 9 variant residues have pLDDT < 70. For RYR1 the pre-specified domain priority assigns most residues to the UniProt "Topological domain: Cytoplasmic" class, which is coarse.

### 4.3 Spatial separation, pre-specified test

| Gene | unique positions scoliosis-positive | unique positions contracture-only | status |
|---|---|---|---|
| FBN2 | 54 | 0 | not assessable |
| MYH3 | 22 | 0 | not assessable |
| PIEZO2 | 13 | 0 | not assessable |
| RYR1 | 96 | 0 | not assessable |
| TNNI2 | 5 | 0 | not assessable |

- All 20 protein x analysis rows (primary, pLDDT >= 70, review-status filter, mixed counted as scoliosis-positive) are **not assessable**; no p-value was computed.
- **[TARGET]** "Scoliosis-positive and contracture-only alleles are spatially separated (Holm p < 0.05) in at least one hub": **not assessable** (0 of 5 proteins assessable). This is not evidence for or against spatial separation.

### 4.4 Post hoc exploratory: separation between OMIM disease entities (defined after label counts were seen; decides no target)

| Gene | entity A | entity B | positions A / B | pairs assessed / total | mean between / within (A) | p sep 3D (Holm) | p sep sequence | p 3D residual | p NN 3D | p domain |
|---|---|---|---|---|---|---|---|---|---|---|
| RYR1 | Central core disease (OMIM:117000) | Malignant hyperthermia, susceptibility to, 1 (OMIM:145600) | 36 / 43 | 1180 / 3081 | 60.2 / 50.1 | 0.0008 (0.0016) | 0.0001 | 0.0619 | 0.0033 | 0.0001 |
| RYR1 | Central core disease (OMIM:117000) | Minicore myopathy with external ophthalmoplegia (OMIM:255320) | 37 / 11 | 580 / 1128 | 69.1 / 54.2 | 0.0231 (0.0231) | 0.0001 | 0.2392 | 0.0774 | 0.0077 |
| RYR1 | Malignant hyperthermia, susceptibility to, 1 (OMIM:145600) | Minicore myopathy with external ophthalmoplegia (OMIM:255320) | 44 / 11 | 597 / 1485 | 68.8 / 46.6 | 0.0005 (0.0015) | 0.2008 | 0.0786 | 0.0025 | 0.0832 |

- Only RYR1 has entity pairs with at least 5 unique positions each (3 pairs). Alleles of different RYR1 disorders sit in different parts of the fragment models, but the residual statistic (3D distance beyond sequence separation) is not below 0.05 for any pair: the separation is explained by position along the sequence, consistent with the known regional hotspots, and is not shown to be a 3D effect.
- **[CAVEAT]** This analysis is exploratory, uses 3 tests, and compares disease entities, not scoliosis-positive vs contracture-only alleles. Only 38%-51% of the residue pairs lie in a common fragment.

### 4.5 AIS GWAS: what is public

- GWAS Catalog lists 12 studies under the trait "adolescent idiopathic scoliosis"; 4 have genome-wide SNP-level summary statistics (GCST006902, GCST008788, GCST008789, GCST90179478). GCST008788 (female-only subset of GCST008789) was not analysed.
- Genome build, verified:
  - GCST006902: 1.00 of 60 sentinel rsIDs at their Ensembl GRCh37 position, 0.00 at GRCh38; positions shared with GCST008789: 0.95 shared vs 0.0046 after a 1-kb shift; GCST90179478: 0.94 shared vs 0.0041 after a 1-kb shift; top SNP chr10:102979207 (p = 2.33e-55).
  - GCST008789: no rsIDs in the file; positions shared with GCST006902: 0.35 shared vs 0.0017 after a 1-kb shift; GCST90179478: 0.58 shared vs 0.0037 after a 1-kb shift; top SNP chr10:102979207 (p = 2.01e-82).
  - GCST90179478: 0.85 of 59 sentinel rsIDs at their Ensembl GRCh37 position, 0.00 at GRCh38; positions shared with GCST006902: 0.41 shared vs 0.0018 after a 1-kb shift; GCST008789: 0.69 shared vs 0.0043 after a 1-kb shift; top SNP chr21:38524887 (p = 2.39e-204).
  All three files are GRCh37. The top SNP of GCST008789 and GCST006902 is chr10:102,979,207, the GRCh37 position of the LBX1 locus.
- Gene model: 19,704 gnomAD rows -> 18,333 joined to HGNC protein-coding genes by Ensembl ID -> 17,590 autosomal -> 230 in the extended MHC removed -> 17,360 genes.
- **[CAVEAT]** Identifier and chromosome gaps: of the harmonized genes, 203 of 229 intersection, 196 of 212 AMC-only and 605 of 675 scoliosis-only genes are in the gene universe. Of the 112 missing: 90 X/Y-linked; 9 non-coding or pseudogene; 7 no gnomAD v2.1.1 row under current Ensembl ID; 6 extended MHC (the summary statistics are autosomal). 183 of the 200 top diffusion candidates have coordinates (the others are mostly X-linked).
- **[CAVEAT]** GCST90179478: the strongest association is chr21:38524887 with p = 2.39e-204 (genes nearby: DYRK1A, HLCS, PIGP, RIPPLY3, TTC3, VPS26C), implausibly strong for 1,358 cases; the gene-level minimum p of TTC3 is 0.045 in GCST008789 and 0.3 in GCST006902. The file is used as published (no SNP filter was pre-specified); the tests are rank-based, so a single locus has little weight.

### 4.6 AIS GWAS: gene-set comparisons

Gene statistic `mean_chi2` (not LD-aware). `beta` = difference in inverse-normal score adjusted for log10 gene length and log10 SNP count (HC3); one-sided p-values.

| Study | Comparison | n set / n ref | AUC | Mann-Whitney p | beta (SE) | regression p | permutation p |
|---|---|---|---|---|---|---|---|
| GCST008789 | intersection vs AMC-only | 203 / 196 | 0.509 | 0.374 | +0.002 (0.102) | 0.494 | 0.403 |
| GCST008789 | intersection vs all other genes | 203 / 17086 | 0.511 | 0.3 | +0.036 (0.073) | 0.312 | 0.222 |
| GCST008789 | top-200 candidates vs background | 182 / 14188 | 0.511 | 0.303 | +0.050 (0.073) | 0.249 | 0.264 |
| GCST008789 | top-200 vs background, degree-adjusted | 182 / 14188 | 0.511 | 0.303 | +0.049 (0.073) | 0.252 | 0.265 |
| GCST008789 | exploratory: scoliosis list vs all other genes | 808 / 16481 | 0.513 | 0.101 | +0.058 (0.037) | 0.0584 | 0.0252 |
| GCST90179478 | intersection vs AMC-only | 196 / 190 | 0.525 | 0.201 | +0.087 (0.100) | 0.193 | 0.201 |
| GCST90179478 | intersection vs all other genes | 196 / 16597 | 0.485 | 0.769 | -0.062 (0.069) | 0.814 | 0.784 |
| GCST90179478 | top-200 candidates vs background | 179 / 13798 | 0.513 | 0.269 | +0.026 (0.073) | 0.359 | 0.346 |
| GCST90179478 | top-200 vs background, degree-adjusted | 179 / 13798 | 0.513 | 0.269 | +0.026 (0.073) | 0.361 | 0.351 |
| GCST90179478 | exploratory: scoliosis list vs all other genes | 777 / 16016 | 0.500 | 0.508 | +0.000 (0.036) | 0.498 | 0.447 |
| GCST006902 | intersection vs AMC-only | 188 / 176 | 0.495 | 0.569 | -0.031 (0.113) | 0.608 | 0.602 |
| GCST006902 | intersection vs all other genes | 188 / 15116 | 0.512 | 0.292 | +0.018 (0.079) | 0.41 | 0.344 |
| GCST006902 | top-200 candidates vs background | 169 / 12570 | 0.556 | 0.00635 | +0.179 (0.072) | 0.00648 | 0.0091 |
| GCST006902 | top-200 vs background, degree-adjusted | 169 / 12570 | 0.556 | 0.00635 | +0.178 (0.072) | 0.00681 | 0.0076 |
| GCST006902 | exploratory: scoliosis list vs all other genes | 720 / 14584 | 0.539 | 0.000235 | +0.109 (0.039) | 0.00291 | 0.0005 |

- **[TARGET]** "AIS association is enriched in intersection genes vs AMC-only genes (p < 0.05)": **unmet** — primary study, regression p = 0.494, beta = +0.002 (SE 0.102); Mann-Whitney p = 0.374, permutation p = 0.403.
- **[TARGET]** "AIS association is enriched in the top-200 diffusion candidates vs background (p < 0.05)": **unmet** — primary study, regression p = 0.249, beta = +0.050 (SE 0.073); Mann-Whitney p = 0.303, permutation p = 0.264.
- **[TARGET]** Heritability enrichment (stratified LD-score regression): **not assessed** (no LD scores, see section 3). LD-aware polygenic convergence: **not assessed**.
- Secondary studies (do not decide targets). In GCST006902 the top-200 candidates score higher than background (regression p = 0.0065; `minp_adj` p = 0.00027) and so does the scoliosis list (p = 0.0029). Neither holds in the primary study or in the European study GCST90179478. Intersection vs AMC-only is null in all three studies.
- **[CAVEAT]** Multiplicity: 45 comparisons were computed (3 studies x [5 comparisons x 2 statistics + 5 reruns without genome-wide-significant loci]), each with three p-values; two of them decide targets. Ten of the 45 regression p-values are below 0.05, nine of them in GCST006902; only the GCST006902 top-200 `minp_adj` results stay below 0.05/45. The secondary and exploratory p-values are uncorrected and are reported as such.
- Calibration: random gene sets of the tested sizes give regression p < 0.05 in 0.044-0.050 of 2,000 draws (nominal 0.05) in every study.
- Genes at genome-wide-significant loci that are in the Latypova lists: GCST006902: ADGRG6, BNC2, CDH13, LBX1 (4 genes at such loci in total); GCST008789: ADGRG6, ARF1, BNC2, CDH13, DSE, LBX1, PIGO, SF3B4, SIGMAR1, TBX1 (45 genes at such loci in total); GCST90179478: LBX1 (5 genes at such loci in total). Removing these genes changes the outcome of neither target (`comparisons_excluding_genome_wide_significant_loci`).
- **[CAVEAT]** A null result here is weak evidence. The gene statistic ignores LD; windows of neighbouring genes share SNPs, so gene scores are not independent (a diagnostic counting set genes within 100 kb of each other could not be added: the platform's safety check failed on that step, and it was not retried); with about 200 genes per group the regression can only detect shifts of roughly 0.25 standard deviations (SE 0.10); and AMC genes act mainly through rare, high-penetrance variants, which common-variant GWAS do not measure.
- **[CAVEAT]** GCST008789 and GCST006902 are probably not independent: both include Japanese AIS case-control data from overlapping author groups. The extent of sample overlap was not verified here.

## 5. Departures from the task and from the blueprint

- Blueprint: MAGMA / VEGAS2-style LD-aware gene test -> replaced by a mean chi-square statistic without LD (no reference panel obtainable); stated wherever the result is reported.
- Task: "report and exclude" reference mismatches -> PIEZO2 mismatches are resolved by a verified MANE-to-UniProt alignment instead (4.2).
- Task: AlphaFold fragment models -> obtained from the proteome archive by Range requests, not by downloading the archive (section 3).
- Added beyond the task: E-utilities cross-check of the ClinVar selection; exploratory disease-entity analysis (post hoc); exploratory scoliosis-list comparison; calibration draws; rerun without genome-wide-significant loci; genome-build verification.
- Not done: gene-set genomic-clustering diagnostic (blocked by the platform safety check); experimental structures from RCSB were not used (no full-length human structures of these proteins were sought once fragment models were available).
- Raw cache: the four large files (ClinVar bulk file 459 MB; GWAS files 218, 122 and 55 MB) are hashed in the manifest but are not in `m3_raw_cache.tar.gz` (limit 400 MB). The runner regenerates `results/m3/` without them, from the ClinVar extract and the gene-level intermediates `data/processed/gwas_gene_level_<accession>.parquet`; `amc_sc.m3.build_gene_level` rebuilds those intermediates when the files are present or re-downloaded.

## 6. Gate

- `python scripts/gate.py m3`: 44 tests, 0 failures, 0 errors, 0 skipped -> gate passed = True. The suite takes about 100 s, most of it the byte-for-byte reproduction of all ten result files by `amc_sc.m3.run`.
- Tests cover: protein-change parsing; filter order; HPO closure and label rule (SYNTHETIC ontology); E-utilities record layout; reference residue of every retained variant; coordinates finite and equal to the stated model file; fragment numbering and coverage; fragment-restricted distances; statistics against brute force; uniform permutation p under a SYNTHETIC null and detection of planted separation; not-assessable handling; Holm; tar-header parsing, sorted-tar extraction, ranged download resume and MD5 rejection (offline, SYNTHETIC); alignment mapping; gene aggregation arithmetic; summary-statistics QC; HC3 regression against statsmodels; calibration under a SYNTHETIC null; schemas; manifest hashes; reproducibility. No test asserts an empirical outcome.
- The gate also passes (44 / 0 / 0 / 0) with the four large raw files moved away, i.e. from the contents of `m3_raw_cache.tar.gz` plus `data/processed/`.
- Large raw files not in the raw-cache bundle (re-downloadable; hashes as recorded in the manifest):
  - `clinvar/variant_summary.txt.gz` — 458,570,768 bytes, sha256 `1d910abfb5b576d92abcf042e118dd7ae1c6cf9e91382931093ae5555816206a`
  - `gwas/GCST006902/Genomewide_Summmary_Stats_TSRH.tsv.valid.gz` — 55,486,840 bytes, sha256 `216afc1f2b8fe034f32761f274155a1eb091b2f903adafd31296dd863e6bb4e9`
  - `gwas/GCST008789/AIS_ImputationMETA.RSQR03_MAF005.txt.gz` — 217,991,744 bytes, sha256 `684519c2af37f297d0a5ede4f5f995e3c22f13256d66a452d2854bd9090f4a83`
  - `gwas/GCST90179478/GCST90179478_buildGRCh37.tsv.gz` — 122,437,859 bytes, sha256 `4fbcde429a98ed02443510af800c4ec1b6f1a49f169118cdd6d279f9adb6ac16`
