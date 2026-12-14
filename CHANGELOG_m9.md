# CHANGELOG_m9 - Regulatory DNA and the allelic-series hypothesis

Step M9 of NEXT_STEPS_POST_M6.md. Every result of this step is **not LD-aware**: no LD reference panel is
available, variants are grouped by fixed distance windows, and no clumping or fine-mapping is done.

## 1. Design (pre-registered)

**Logged 2026-11-29T22:52:26+00:00 (UTC), before any GWAS summary statistic was read in this step and before any variant was
joined to a regulatory element or gene.**

What had been seen when this section was written: (i) reachability probes (table 1.1); (ii) ENCODE portal
*metadata* (list of annotations, biosample terms, donors, life stage, file sizes); (iii) the column layout of one
ENCODE-rE2G file (osteoblast, ENCFF850FNC) and the first lines of two fetal-atlas files; (iv) the M0-M6 results in
the repository, which include the M3 gene-level GWAS tables. From M3 it was already known that ADGRG6, BNC2, CDH13
and LBX1 lie at genome-wide-significant AIS loci and that the gene-level competitive tests of M3 were null. The
three GWAS files were being re-downloaded (hash check only) while this section was written; none had been parsed.

### 1.1 Reachability probes (one request per host)

| Host | UTC | Result |
|---|---|---|
| www.encodeproject.org | 2026-11-29T22:44:33+00:00 | HTTP 200 |
| encode-public.s3.amazonaws.com | 2026-11-29T22:44:34+00:00 | blocked by sandbox proxy (403 on CONNECT) |
| downloads.wenglab.org | 2026-11-29T22:44:34+00:00 | blocked by sandbox proxy (403 on CONNECT) |
| hgdownload.soe.ucsc.edu | 2026-11-29T22:44:34+00:00 | blocked by sandbox proxy (403 on CONNECT) |
| ftp.broadinstitute.org | 2026-11-29T22:44:34+00:00 | blocked by sandbox proxy (403 on CONNECT) |
| descartes.brotherslab.org | 2026-11-29T22:44:34+00:00 | blocked by sandbox proxy (403 on CONNECT) |
| atlas.fredhutch.org | 2026-11-29T22:44:34+00:00 | blocked by sandbox proxy (403 on CONNECT) |
| ftp.ncbi.nlm.nih.gov | 2026-11-29T22:44:34+00:00 | HTTP 200 |
| screen.wenglab.org | 2026-11-29T22:44:34+00:00 | blocked by sandbox proxy (403 on CONNECT) |
| ftp.ebi.ac.uk | 2026-11-29T22:44:34+00:00 | HTTP 200 |
| ftp.ensembl.org | 2026-11-29T22:44:35+00:00 | HTTP 200 |

`encode-public.s3.amazonaws.com` (the bucket to which the ENCODE portal redirects every file download) was then
requested through `request_network_access` and **granted** by the user. The other blocked hosts were not requested
because their content is not needed: the SCREEN registry of candidate cis-regulatory elements is also distributed
by the ENCODE portal (annotation ENCSR800VNX), ENCODE distributes activity-by-contact predictions made with the
same pipeline as ENCODE-rE2G, the GRCh37-to-GRCh38 chain file is on `ftp.ensembl.org` (reachable), and the fetal
chromatin accessibility atlas (Domcke et al. 2020) has its supplementary files on GEO (GSE149683,
`ftp.ncbi.nlm.nih.gov`, reachable). Consequences: the original ABC maps of Nasser et al. 2021
(`ftp.broadinstitute.org`) are **not used**; the per-cell-type peak sets of the fetal atlas
(`descartes.brotherslab.org`, `atlas.fredhutch.org`) are **not used**, only the GEO supplementary tables.
No promoter-capture Hi-C map was sought (the roadmap asks for activity-by-contact *or* promoter capture).

### 1.2 Question

Do common adolescent idiopathic scoliosis (AIS) risk variants lie in regulatory elements of the same genes whose
rare coding variants cause arthrogryposis multiplex congenita (AMC)?

### 1.3 Data sources

- **GWAS** (GRCh37, build verified in M3): GCST008789 (primary), GCST90179478, GCST006902 (secondary). Re-downloaded
  with `amc_sc.gwas.sumstats_path`; publisher MD5 and the SHA-256 recorded by M3 must match. Parsed with
  `amc_sc.gwas.read_sumstats` (autosomes 1-22, valid p, p floored at 1e-300; column choices as in M3).
- **Enhancer-gene links (primary link source)**: ENCODE-rE2G, DNase-only model, file type
  "thresholded element gene links" (bed3+), GRCh38, released 2025-04-24, one file per annotation. An element in
  such a file is a DNase-accessible candidate element of that biosample, so "accessible in the tissue set" and
  "linked to a gene" are both read from this file.
- **Tissue set** (fixed here from the ENCODE biosample ontology; all 81 released ENCODE-rE2G annotations
  with these term names; classification tissue, primary cell or in vitro differentiated cells; no cancer or
  immortalised cell lines as biosample term; cardiac and smooth muscle, tongue, nerve, bone-marrow stroma,
  mesenchymal stem cells and spinal-cord astrocytes are excluded):

| Tissue group | ENCODE term | Ontology ID | Life stage | Annotations |
|---|---|---|---|---|
| bone | femur | UBERON:0000981 | embryonic | 1 |
| bone | osteoblast | CL:0000062 | unknown | 1 |
| bone | osteocyte | CL:0000137 | embryonic | 1 |
| cartilage | chondrocyte | CL:0000138 | embryonic | 1 |
| embryonic limb | left forelimb | UBERON:8300002 | embryonic | 1 |
| embryonic limb | left hindlimb | UBERON:8300004 | embryonic | 1 |
| embryonic limb | limb | UBERON:0002101 | embryonic | 2 |
| embryonic limb | right forelimb | UBERON:8300001 | embryonic | 1 |
| embryonic limb | right hindlimb | UBERON:8300003 | embryonic | 1 |
| skeletal muscle, cultured cells | myocyte | CL:0000187 | adult | 1 |
| skeletal muscle, cultured cells | myotube | CL:0002372 | unknown | 1 |
| skeletal muscle, cultured cells | skeletal muscle cell | CL:0000188 | unknown | 1 |
| skeletal muscle, cultured cells | skeletal muscle myoblast | CL:0000515 | unknown | 1 |
| skeletal muscle, tissue | forelimb muscle | UBERON:0003662 | embryonic | 1 |
| skeletal muscle, tissue | gastrocnemius medialis | UBERON:0011907 | adult | 6 |
| skeletal muscle, tissue | hindlimb muscle | UBERON:0003663 | embryonic | 1 |
| skeletal muscle, tissue | muscle of arm | UBERON:0001499 | embryonic | 17 |
| skeletal muscle, tissue | muscle of back | UBERON:0002324 | embryonic | 15 |
| skeletal muscle, tissue | muscle of leg | UBERON:0001383 | embryonic | 13 |
| skeletal muscle, tissue | muscle of trunk | UBERON:0001774 | embryonic | 3 |
| skeletal muscle, tissue | psoas muscle | UBERON:0008450 | adult | 3 |
| skeletal muscle, tissue | psoas muscle | UBERON:0008450 | child | 2 |
| spinal cord | spinal cord | UBERON:0002240 | embryonic | 6 |

  ("embryonic" is the ENCODE life-stage label; ages are 53-127 days, i.e. embryonic and fetal.)
- **Second link source (secondary)**: ENCODE activity-by-contact predictions, DNase-only, "thresholded element
  gene links", from the same 81 annotations.
- **Candidate cis-regulatory elements**: ENCODE registry V4, "agnostic" GRCh38 cCREs, file ENCFF420VPZ
  (annotation ENCSR800VNX).
- **Fetal chromatin accessibility atlas** (Domcke et al. 2020, hg19): GEO GSE149683 File S1 (master list of
  sites) and File S4 (specificity scores of the top 10,000 sites per cell type). The atlas has no spinal cord,
  cartilage or bone sample. Used only as annotation columns (section 1.7, item S10).
- **Chain file**: `ftp.ensembl.org/pub/assembly_mapping/homo_sapiens/GRCh37_to_GRCh38.chain.gz`.
- **Gene model**: `amc_sc.gwas.gene_model` (the M3 universe: HGNC protein-coding genes joined by Ensembl gene ID
  to gnomAD v2.1.1 canonical-transcript coordinates, GRCh37, autosomes, extended MHC chr6:25-34 Mb excluded).
- **Expression**: GTEx v8 median TPM per tissue (cached file of M0).
- **Gene lists and M0 covariates**: `data/processed/harmonized_gene_sets.parquet`, `gene_covariates.parquet`.

### 1.4 Definitions

- **AIS-associated variant set** V(study, alpha): variants of the study with p < alpha after `read_sumstats`,
  duplicated (chromosome, position) pairs collapsed to the smallest p, variants in chr6:25,000,000-34,000,000
  (GRCh37) removed. **alpha = 5e-8** (primary). alpha = 1e-5 only in sensitivity analysis S4.
- **Locus** (fixed distance window, not LD-aware): variants of V on one chromosome are chained by single linkage
  with a maximum gap of **500,000 bp**; each chain is one locus; the lead variant is the smallest p (ties: smallest
  position).
- **Liftover**: GRCh37 positions are lifted to GRCh38 with an own implementation of the chain format. A variant
  **fails** if its position is in no chain block, is in more than one block, or maps to a different chromosome;
  failures are counted per study and dropped from GRCh38-based overlaps. **Verification**: the sentinel rsIDs of
  M3 (Ensembl REST positions on GRCh37 and GRCh38, in the cache) that have exactly one position on each build, on
  the same autosome; the lifted GRCh37 position must equal the Ensembl GRCh38 position. If concordance is below
  99 % the chain file counts as unverified and every GRCh38-based analysis is 'not assessable'.
- **Overlap**: a variant with 1-based position p lies in a BED element [start, end) if start < p <= end.
- **Link**: a row of a thresholded file: element (biosample-specific interval), target gene (Ensembl gene ID),
  biosample. All rows as distributed are used, including rows of class "promoter" and self-promoter rows.
- **Gene join**: target Ensembl gene ID -> gene model (which carries the HGNC ID). Targets absent from the gene
  model are dropped and counted. No join by symbol.
- **Universe U**: genes of the gene model with at least one link in the tissue set and a GTEx expression value.
- **Outcome** y(g) = 1 if at least one tissue-set element linked to g (in the biosample where the link is
  predicted) contains at least one variant of V(study, alpha); else 0.
- **Exposure** AMC(g) = 1 for the 441 harmonized AMC genes (`in_A`), else 0. The comparison group is every other
  gene of U (this includes the scoliosis-only list genes).
- **Matching covariates** (z-scored within U): log10 of gene length in bp (gene model); expression level = mean
  over the 54 GTEx v8 tissues of log2(TPM + 1); log2 of the number of linked elements, where linked elements are
  counted after merging overlapping elements across the tissue-set biosamples (union elements with >= 1 bp
  overlap) and counting the union elements that contain at least one element linked to g.

### 1.5 Primary test (one)

Study GCST008789, alpha = 5e-8, link source ENCODE-rE2G, tissue set of 1.3, universe U. Firth-penalized logistic
regression (`amc_sc.stats.firth_logistic`)

    y ~ 1 + AMC + z(log10 length) + z(expression) + z(log2 number of linked elements)

Effect: odds ratio exp(beta_AMC) with Wald 95 % interval from the Firth fit; p-value: penalized likelihood-ratio
test for beta_AMC (1 df, two-sided). Pre-stated direction: **odds ratio > 1** (AMC genes over-represented).
'supported' = raw p < 0.05 and odds ratio > 1. The unadjusted odds ratio (same model without covariates) is
reported next to it. No multiplicity correction is applied here.
**Not assessable** if any of: fewer than 20 genes of U with y = 1; these genes come from fewer than 5 loci; fewer
than 100 AMC genes in U; chain file unverified; link files or the GWAS file not retrievable.

Caveats fixed in advance: (a) genes at one locus are not independent (several genes share an element or a
window; AMC genes cluster, e.g. the MYH genes), so the regression p-value is anti-conservative - S9 addresses
this; (b) the scoliosis list of Latypova et al. contains genes that were listed *because* of AIS GWAS hits, so
intersection genes can be enriched by construction and the comparison group contains GWAS-derived scoliosis-only
genes - S5 addresses one side of this; (c) without LD the set of p < alpha variants at a locus is the LD shadow
of the causal variant(s); (d) chrX genes and variants are not analysed (autosomal summary statistics).

### 1.6 Thresholds that are not tuned

alpha, the 500 kb gap, the tissue set, the link files and the covariate definitions above are final. Any change
is logged under Deviations with the reason and whether results had been seen.

### 1.7 Secondary analyses (p-values uncorrected, labelled secondary)

- **S1** Intersection vs AMC-only among AMC genes of U: `amc_sc.m0.contrast_one` with outcome `in_S`, predictor
  y(g), covariates of M0 (z log10 CDS length, z log10(1 + publication count), z tau, z LOEUF; complete cases;
  z-scores within the analysed set, as `amc_sc.m0.design`); naive and adjusted odds ratios. Run only if at
  least 5 AMC genes have y = 1; otherwise counts are reported and the contrast is 'not assessable'.
- **S2** The primary model in GCST90179478 and in GCST006902. GCST90179478 is interpreted with caution (M3: top
  association p ~ 1e-204 on chr21 with 1,358 cases).
- **S3** Nearest-gene assignment. (a) y = 1 if the gene is the nearest gene-model gene (distance to the gene body
  on GRCh37, 0 inside; ties keep all) of at least one variant of V that lies in any tissue-set element; universe
  and covariates as primary. (b) the same without the element requirement, on all gene-model genes with
  expression; covariates length and expression only.
- **S4** alpha = 1e-5 (suggestive) in the primary study.
- **S5** Primary model after removing the scoliosis-only list genes from the comparison group.
- **S6** Link source = ENCODE activity-by-contact thresholded links (universe and element counts recomputed).
- **S7** Elements restricted to (a) those overlapping an ENCODE cCRE by >= 1 bp, (b) class other than "promoter".
- **S8** Biosamples with ENCODE life stage "embryonic" only.
- **S9** Clustering-robust check of the primary test: score statistic T = sum over AMC genes of (y - fitted
  probability under the covariate-only logistic model); null distribution from all circular shifts of the AMC
  labels along the genomic order of U (chromosome, start); one-sided p = (1 + number of shifts with T >= observed)
  / (number of shifts + 1). If S9 and the primary p-value disagree at the 0.05 level this is stated with the
  primary result.
- **S10** Per-locus tables for every genome-wide-significant locus of the three studies: lead variant, number of
  variants, span, overlapping tissue-set elements, tissue groups, linked genes, nearest gene, list genes among
  them; and explicit rows for ADGRG6, BNC2, LBX1 and CDH13 in every study (if no locus lies within 500 kb of the
  gene, the most significant variant within 500 kb of the gene body is reported and labelled as not genome-wide
  significant). "List gene at a genome-wide-significant locus" = any of the 1,116 harmonized genes that is linked
  (ENCODE-rE2G or activity-by-contact, tissue set) to an element containing a p < 5e-8 variant, or is the nearest
  gene of a p < 5e-8 variant, or whose gene body +/- 10 kb (the M3 window) contains one. Atlas columns: the variant
  lies in a site of the fetal-atlas master list; the site is among the top 10,000 specific sites of a muscle
  lineage cell type (cell types whose name contains "muscle", "satellite" or "myo", excluding smooth and cardiac).

### 1.8 Outputs

`results/m9/m9_primary_test.json`; `results/m9/secondary_tests.csv`; `results/m9/locus_table.csv`;
`results/m9/named_gene_loci.csv`; `results/m9/list_genes_at_gws_loci.csv`; `results/m9/liftover_report.json`;
`results/m9/universe_summary.json`; reusable `data/processed/m9_ais_locus_gene_links.parquet`.

## 2. Execution log

All times UTC, 2026-11-29. Decisions are tagged [DECISION], failures [FAILURE], post hoc changes [DEVIATION].

- 22:44 Reachability probes (section 1.1). [FAILURE] seven hosts blocked by the sandbox proxy; one
  (`encode-public.s3.amazonaws.com`) requested and granted; the others not requested (content obtainable from
  reachable official sources, or not needed). Probe record: `data/processed/m9_network_probes.json`.
- 22:44-22:58 The three GWAS files were re-downloaded with `amc_sc.gwas.sumstats_path` (range requests, publisher
  MD5 verified). SHA-256 of all three equals the value recorded by M3 in `data/raw/MANIFEST.json`.
- 22:52 Design section logged (section 1). Copy saved as an artifact at that time.
- 23:01-23:24 Regulatory data downloaded through the fetch adapter (ENCODE files: portal MD5 verified for each;
  manifest stores the stable portal URL, not the time-limited signed bucket URL). Free disk before download: 124 GB.
  New raw files: 1.20 GB in total (limit 1.5 GB). No file exceeds 300 MB, so nothing was stream-filtered.
- 23:25 Chain file: MD5 equals the entry in Ensembl's `CHECKSUMS`; 84,109 ungapped blocks;
  0 overlapping source blocks (single coverage of GRCh37). Verification:
  115 of 115 sentinel rsIDs lift to the Ensembl GRCh38 position (concordance
  1.000; required >= 0.99).
- about 23:30 `amc_sc.m9.build()` first run; first look at any GWAS-derived number.
- about 23:33 `amc_sc.m9.run()` first run; first look at the primary result.
- [DECISION] The SNP column of GCST008789 is read in addition to the M3 columns, for identifiers in the locus
  tables; it holds `chr:pos` strings for many variants, so `lead_rsid` is an identifier, not always an rsID.
- [DECISION] Fetal-atlas sites are treated as BED intervals (start < position <= end).
- [DECISION] "Any tissue-set element" in S3a means an element present in a thresholded ENCODE-rE2G file of the
  tissue set (elements with at least one predicted link), not every DNase peak.
- [DECISION] Upstream link files repeat an (element, Ensembl gene ID) pair when one Ensembl ID carries two gene
  symbols or TSSs (ENCODE-rE2G: 7,572 rows, 19 IDs; ABC: 15,866 rows,
  38 IDs). Rows are kept as distributed; the analysis uses set semantics per Ensembl ID, so
  the repeats change no count.
- [DECISION] The tissue set contains one annotation of term "myocyte" (in vitro differentiated cells) that ENCODE
  describes as originating from the immortalised myoblast line LHCN-M2. It was selected by the term rule of
  section 1.3 and is kept; the rule excludes cell lines by biosample classification, not by origin.

### 2.1 Data retrieved (new manifest entries: `data/raw/MANIFEST_m9_entries.json`, 172 entries)

| File (under data/raw/external/) | Bytes | SHA-256 | URL |
|---|---|---|---|
| `encode/ccre/ENCFF420VPZ.bed.gz` | 32,795,453 | `39d75c8e034d4c81b32020b14a9a616b6204215dccde18934450d02440e8f850` | https://www.encodeproject.org/files/ENCFF420VPZ/@@download/ENCFF420VPZ.bed.gz |
| `encode/meta/re2g_annotation_search.json` | 5,779,873 | `8b7d2bda9427d672f753ab33475b4239443ce33412f40bd08d56db8cae0d6ca9` | https://www.encodeproject.org/search/?type=Annotation&annotation_type=element+gene+regulatory+interaction+pred |
| `encode/meta/tissue_set_experiments.json` | 220,085 | `67fd9dfbdea5893666d10f9b03e36b1007153383ac05ea5c67793ea8a2ae05e5` | https://www.encodeproject.org/search/?type=Experiment&limit=all&format=json&field=accession&field=status&field |
| `ensembl/GRCh37_to_GRCh38.chain.gz` | 285,250 | `351de3cd4a01d9fcffd38881981767b697090d2eba876740891b96d5c546b100` | https://ftp.ensembl.org/pub/assembly_mapping/homo_sapiens/GRCh37_to_GRCh38.chain.gz |
| `ensembl/assembly_mapping_CHECKSUMS.txt` | 840 | `55d11e2a6d8f7df6e0c0887e2ef5e7d096b743dfabf47b2b2e45fdb45b3d894d` | https://ftp.ensembl.org/pub/assembly_mapping/homo_sapiens/CHECKSUMS |
| `geo/GSE149683/GSE149683_File_S1.Master_list_of_sites.txt.gz` | 14,295,709 | `c77d4f0077411168654cbfce4129287f7d468d562d2269e01306691f92ebca92` | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE149nnn/GSE149683/suppl/GSE149683_File_S1.Master_list_of_sites.txt.g |
| `geo/GSE149683/GSE149683_File_S4.Specificity_scores_for_top_10000_sites_per_cell_type.txt.gz` | 15,355,898 | `6532a51e5a97568fe36628495bae9f9603c09cba1914fa625aa787af2a72ccf5` | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE149nnn/GSE149683/suppl/GSE149683_File_S4.Specificity_scores_for_top |
| `encode/re2g_thresholded/ENCFF*.bed.gz` (81 files) | 263,437,319 | per file in the manifest entries | https://www.encodeproject.org/files/<accession>/@@download/<accession>.bed.gz |

The 81 activity-by-contact files and the three GWAS files are listed in section 6 (not in the raw-cache archive).

### 2.2 Input counts

Tissue set: 81 ENCODE annotations (bone: 3, cartilage: 1, embryonic limb: 6, skeletal muscle, cultured cells: 4, skeletal muscle, tissue: 61, spinal cord: 6); life stage
adult: 10, child: 2, embryonic: 65, unknown: 4.
ENCODE-rE2G links: 6,038,894 rows in the files, 237,813 not on autosomes (dropped),
5,801,081 kept; 3,706,040 distinct biosample elements, 3,692,963 of them overlap a cCRE;
17,269 target genes. Activity-by-contact: 7,425,640 rows kept, 19,776 target genes.
cCRE registry V4: 2,348,854 elements. Fetal atlas: 1,048,564 master sites; muscle-lineage cell
types by the pre-registered rule: Satellite cells, Skeletal muscle cells.

Gene model 17,360 genes; ENCODE-rE2G target genes on autosomes 17,269, of which 15,467 are in the
gene model (join by Ensembl gene ID); 29 without a GTEx value; **universe U = 15,438 genes**.
AMC genes: 441 harmonized, 399 in the gene model (42 are on chrX, in the extended MHC, or have no
gnomAD v2.1.1 coordinates; listed in `results/m9/universe_summary.json`), **393 in U**.

| Study | Variants | p < 5e-8 | p < 1e-5 | Loci (p < 5e-8, 500 kb gap) | Liftover failures, all variants | Liftover failures, p < 1e-5 | p < 5e-8 variants in an ENCODE-rE2G element | lambda_GC | min p |
|---|---|---|---|---|---|---|---|---|---|
| GCST006902 | 3,414,850 | 411 | 716 | 5 | 4,422 (0.129 %) | 0 | 64 | 1.066 | 2.33e-55 |
| GCST008789 | 9,291,511 | 1,112 | 4,062 | 22 | 15,241 (0.164 %) | 0 | 136 | 1.161 | 2.01e-82 |
| GCST90179478 | 7,908,664 | 62 | 374 | 4 | 9,745 (0.123 %) | 0 | 21 | 1.043 | 2.39e-204 |

Every liftover failure is "position in no chain block"; none maps to another chromosome or to several blocks. No
variant with p < 1e-5 failed, so no associated variant was lost to the build change. No p < 5e-8 variant lies in the
extended MHC in any study.

## 3. Results (all **not LD-aware**)

### 3.1 Primary test

GCST008789, p < 5e-8, ENCODE-rE2G links, 81 biosamples. Universe 15,438 genes (393 AMC, 15,045 other).
Genes linked to an accessible element containing an AIS-associated variant: **40**, from 12 of the 22 loci;
AMC genes among them: **1** (expected under no enrichment 1.02); other genes 39.

- Adjusted odds ratio (Firth) **1.42**, 95 % interval **0.28-7.15**, penalized likelihood-ratio
  **p = 0.688** (two-sided; pre-stated direction odds ratio > 1). n = 15,438.
- Unadjusted Firth odds ratio 1.45 (0.28-7.45), p = 0.672. Crude odds ratio from the counts
  0.98; the Firth penalty moves the estimate upward because only one AMC gene is linked.
- Circular-shift check S9: statistic -0.086 (null mean -0.050, SD 1.005), one-sided p = 0.523
  over 15,437 shifts. It agrees with the regression.
- **Outcome: not supported** (assessable: 40 linked genes >= 20, 12 loci >= 5, 393 AMC genes >= 100, chain verified).

The single linked AMC gene is ADGRG6 (intersection partition). The test has little power: with 40 linked genes
about one AMC gene is expected by chance, so only a large enrichment could have been detected. The interval
(0.28-7.15) is compatible with no enrichment and with a several-fold enrichment.

### 3.2 Secondary analyses (uncorrected p-values; secondary)

Columns: linked AMC genes / AMC genes in the universe; linked other genes / other genes; adjusted odds ratio is the
Firth estimate with Wald interval; "assessable" applies the minimum sample sizes of section 1.5.

| Analysis | Study | Description | n | AMC linked | Other linked | Loci | Crude OR | Unadjusted OR | Adjusted OR (95 % CI) | p (adjusted) | Assessable |
|---|---|---|---|---|---|---|---|---|---|---|---|
| primary | GCST008789 | AMC genes among genes linked (ENCODE-rE2G, tissue set) to an element containing a p < 5e-8 variant | 15438 | 1/393 | 39/15045 | 12 | 0.982 | 1.45 | 1.42 (0.28-7.15) | 0.688 | yes |
| S2 | GCST90179478 | primary model in secondary GWAS GCST90179478 | 15438 | 0/393 | 4/15045 | 2 | 0 | 4.25 | 5.83 (0.41-82.29) | 0.345 | no: 4 genes with y = 1 (minimum 20); 2 contributing loci (minimum 5) |
| S2 | GCST006902 | primary model in secondary GWAS GCST006902 | 15438 | 1/393 | 4/15045 | 4 | 9.59 | 12.77 | 11.95 (2.13-67.10) | 0.0394 | no: 5 genes with y = 1 (minimum 20); 4 contributing loci (minimum 5) |
| S3a | GCST008789 | nearest gene of p < 5e-8 variants that lie in a tissue-set element | 15438 | 1/393 | 20/15045 | 13 | 1.92 | 2.80 | 2.59 (0.51-13.07) | 0.325 | yes |
| S3b | GCST008789 | nearest gene of every p < 5e-8 variant (no element requirement); all gene-model genes | 17330 | 2/398 | 47/16932 | 22 | 1.81 | 2.24 | 2.02 (0.57-7.19) | 0.33 | yes |
| S3a | GCST90179478 | nearest gene of p < 5e-8 variants that lie in a tissue-set element | 15438 | 0/393 | 2/15045 | 2 | 0 | 7.65 | 11.17 (0.80-156.08) | 0.235 | no: 2 genes with y = 1 (minimum 20); 2 contributing loci (minimum 5) |
| S3b | GCST90179478 | nearest gene of every p < 5e-8 variant (no element requirement); all gene-model genes | 17330 | 0/398 | 5/16932 | 4 | 0 | 3.86 | 4.09 (0.26-63.76) | 0.429 | no: 5 genes with y = 1 (minimum 20); 4 contributing loci (minimum 5) |
| S3a | GCST006902 | nearest gene of p < 5e-8 variants that lie in a tissue-set element | 15438 | 1/393 | 3/15045 | 4 | 12.8 | 16.42 | 14.24 (2.49-81.62) | 0.0316 | no: 4 genes with y = 1 (minimum 20); 4 contributing loci (minimum 5) |
| S3b | GCST006902 | nearest gene of every p < 5e-8 variant (no element requirement); all gene-model genes | 17330 | 1/398 | 4/16932 | 5 | 10.7 | 14.20 | 14.08 (2.43-81.58) | 0.03 | no: 5 genes with y = 1 (minimum 20) |
| S4 | GCST008789 | suggestive threshold p < 1e-5 | 15438 | 8/393 | 142/15045 | 46 | 2.18 | 2.31 | 2.23 (1.11-4.51) | 0.0449 | yes |
| S5 | GCST008789 | comparison group without the scoliosis-only list genes | 14854 | 1/393 | 32/14461 | 10 | 1.15 | 1.70 | 1.69 (0.34-8.53) | 0.56 | yes |
| S6 | GCST008789 | link source: ENCODE activity-by-contact thresholded links | 17180 | 2/396 | 59/16784 | 11 | 1.44 | 1.78 | 2.01 (0.57-7.13) | 0.331 | yes |
| S7a | GCST008789 | elements overlapping an ENCODE cCRE | 15436 | 1/393 | 39/15043 | 12 | 0.981 | 1.45 | 1.42 (0.28-7.15) | 0.688 | yes |
| S7b | GCST008789 | elements of class other than promoter | 15156 | 1/386 | 39/14770 | 12 | 0.981 | 1.45 | 1.41 (0.28-7.10) | 0.693 | yes |
| S8 | GCST008789 | biosamples with ENCODE life stage embryonic only | 15019 | 1/392 | 32/14627 | 12 | 1.17 | 1.72 | 1.65 (0.33-8.29) | 0.579 | yes |

- **S1 (intersection vs AMC-only, M0 covariates): not assessable in any study.** Linked AMC genes with complete
  M0 covariates: GCST008789 1 (ADGRG6, intersection), GCST90179478 0, GCST006902 1 (ADGRG6); the minimum is 5.
  No naive or adjusted odds ratio is reported because none was estimated.
- **S2.** Neither secondary GWAS reaches the minimum sample size (4 and 5 linked genes). The nominal p of GCST006902
  rests on one gene (ADGRG6) among five linked genes and is not a test result. GCST90179478: its top association
  (chr21, p = 2.39e-204; 1,358 cases per M3) is implausibly strong; its four loci are reported but not
  interpreted.
- **S3 (nearest gene).** Same direction and same conclusion as the primary test in the primary study
  (one or two AMC genes among 21 and 49 nearest genes).
- **S4 (p < 1e-5).** 8 AMC genes among 150 linked genes from 46 windows: IBA57 (AMC-only), DYSF (AMC-only), PTH1R (AMC-only), ADGRG6 (intersection), CHUK (AMC-only), IGF2 (intersection), PTHLH (AMC-only), GLDN (AMC-only).
  Adjusted odds ratio 2.23 (1.11-4.51), p = 0.045, uncorrected, one of 14 secondary rows.
  Post hoc circular-shift p = 0.038 (one-sided; [DEVIATION], added after the result was seen). Most p < 1e-5
  variants are not genome-wide significant and lambda_GC of this study is 1.16; this row is hypothesis-generating
  only and does not change the primary outcome.
- **S5-S8.** Removing scoliosis-only genes from the comparison group, using activity-by-contact links, restricting
  to cCRE-overlapping or non-promoter elements, or to embryonic/fetal biosamples leaves the estimate between
  1.41 and 2.01 with p >= 0.33. S7a is almost identical to the primary test because
  99.6 % of the ENCODE-rE2G elements overlap a registry cCRE.
- **S9** for the secondary studies: one-sided p = 0.097 (GCST90179478) and 0.084 (GCST006902).

### 3.3 Loci of the primary study (S10; full table `results/m9/locus_table.csv`)

| Locus (GRCh37) | Variants p < 5e-8 | Lead variant | Lead p | Variants in an rE2G element | Elements hit | Genes linked by rE2G | Nearest gene of lead | List genes [partition] |
|---|---|---|---|---|---|---|---|---|
| chr10:102,958,531-104,111,570 | 115 | 10:102979207 | 2.01e-82 | 26 | 17 | BTRC;DPCD;FBXW4;LBX1;POLL;TLX1 | LBX1 | LBX1 [scoliosis_only] |
| chr12:16,928,334-16,933,039 | 2 | 12:16933039 | 3.96e-08 | 0 | 0 |  | LMO3 |  |
| chr12:17,763,139-17,821,038 | 97 | 12:17800607 | 5.96e-10 | 0 | 0 |  | RERGL |  |
| chr16:53,842,908-53,842,908 | 1 | 16:53842908 | 4.4e-08 | 0 | 0 |  | FTO |  |
| chr16:82,885,178-82,917,768 | 34 | 16:82894817 | 8.69e-09 | 2 | 1 | CDH13 | CDH13 | CDH13 [scoliosis_only] |
| chr1:118,536,418-118,559,747 | 2 | 1:118536418 | 2.72e-18 | 0 | 0 |  | SPAG17 |  |
| chr1:149,892,872-149,995,265 | 4 | 1:149906413 | 1.62e-10 | 1 | 1 | MTMR11 | MTMR11 | SF3B4 [scoliosis_only] |
| chr1:208,259,531-208,259,531 | 1 | 1:208259531 | 3.56e-08 | 1 | 1 | CD34;PLXNA2 | PLXNA2 |  |
| chr1:228,133,322-228,401,707 | 15 | 1:228272687 | 2.17e-10 | 7 | 7 | ARF1;GJC2;OBSCN;PRSS38;TRIM11;TRIM17;WNT3A;WNT9A | ARF1 | ARF1 [scoliosis_only];GJC2 [scoliosis_only];IBA57 [amc_only] |
| chr20:21,760,835-21,985,781 | 289 | 20:21894005 | 1.45e-11 | 31 | 11 | PAX1 | PAX1 | PAX1 [scoliosis_only] |
| chr22:19,749,525-19,764,608 | 11 | 22:19749525 | 3.26e-10 | 9 | 5 | CLDN5;GNB1L;GP1BB;RTL10;SEPTIN5;TBX1 | TBX1 | COMT [scoliosis_only];GP1BB [scoliosis_only];TBX1 [scoliosis_only] |
| chr4:85,145,296-85,300,586 | 144 | 4:85168056 | 9.78e-11 | 6 | 3 | NKX6-1 | NKX6-1 |  |
| chr6:116,424,653-116,628,414 | 9 | 6:116430533 | 2.3e-08 | 0 | 0 |  | NT5DC1 | DSE [amc_sc_intersection] |
| chr6:142,648,056-142,866,387 | 115 | 6:142653898 | 3.51e-20 | 18 | 13 | ADGRG6 | ADGRG6 | ADGRG6 [amc_sc_intersection] |
| chr6:81,228,722-81,387,850 | 2 | 6:81228722 | 3.15e-09 | 0 | 0 |  | BCKDHB |  |
| chr7:1,269,592-1,269,592 | 1 | 7:1269592 | 2.92e-08 | 1 | 1 | UNCX | UNCX |  |
| chr7:15,636,869-15,636,869 | 1 | 7:15636869 | 3.66e-08 | 0 | 0 |  | MEOX2 |  |
| chr7:28,587,817-28,587,817 | 1 | 7:28587817 | 9.1e-09 | 0 | 0 |  | CREB5 |  |
| chr8:3,118,513-3,136,331 | 99 | 8:3134239 | 1.31e-09 | 0 | 0 |  | CSMD1 |  |
| chr9:136,119,228-136,155,444 | 77 | 9:136145993 | 1.35e-11 | 14 | 5 |  | SURF6 |  |
| chr9:16,679,305-16,720,329 | 69 | 9:16690612 | 2.19e-17 | 15 | 5 | BNC2;CNTLN;SH3GL2 | BNC2 | BNC2 [scoliosis_only] |
| chr9:33,580,672-35,098,770 | 23 | 9:34318683 | 1.94e-09 | 5 | 4 | ARID3C;CCL19;CCL27;CNTFR;DCTN3;DNAI1;ENHO;FAM219A;RPP25L;SPMIP6 | KIF24 | PIGO [scoliosis_only];SIGMAR1 [scoliosis_only] |

Secondary studies:

| Study | Locus (GRCh37) | Variants | Lead variant | Lead p | Variants in an rE2G element | Genes linked by rE2G | Nearest gene of lead | List genes |
|---|---|---|---|---|---|---|---|---|
| GCST006902 | chr10:102,961,745-103,034,380 | 59 | rs11190870 | 2.33e-55 | 22 | LBX1;TLX1 | LBX1 | LBX1 [scoliosis_only] |
| GCST006902 | chr16:82,906,542-82,906,542 | 1 | rs4513093 | 3.71e-08 | 0 |  | CDH13 | CDH13 [scoliosis_only] |
| GCST006902 | chr20:21,812,118-22,077,982 | 197 | rs6047703 | 1.76e-11 | 19 | PAX1 | PAX1 | PAX1 [scoliosis_only] |
| GCST006902 | chr6:142,648,056-142,866,387 | 114 | rs6570507 | 6.59e-13 | 14 | ADGRG6 | ADGRG6 | ADGRG6 [amc_sc_intersection] |
| GCST006902 | chr9:16,680,138-16,708,146 | 40 | rs10756785 | 7.03e-10 | 9 | BNC2 | BNC2 | BNC2 [scoliosis_only] |
| GCST90179478 | chr10:102,959,219-103,021,164 | 40 | rs11190870 | 2.52e-21 | 20 | LBX1;TLX1 | LBX1 | LBX1 [scoliosis_only] |
| GCST90179478 | chr19:39,861,514-39,881,015 | 6 | rs40353 | 5.32e-12 | 1 | MED29;PAF1 | PAF1 |  |
| GCST90179478 | chr20:21,852,049-21,949,150 | 12 | rs6035995 | 1.94e-08 | 0 |  | PAX1 | PAX1 [scoliosis_only] |
| GCST90179478 | chr21:38,484,025-38,525,806 | 4 | rs147933343 | 2.39e-204 | 0 |  | TTC3 |  |

Named genes (`results/m9/named_gene_loci.csv`): **ADGRG6** (intersection) - genome-wide-significant locus in
GCST008789 and GCST006902, variants in 13 and 12 linked elements (bone, embryonic limb, skeletal muscle tissue and
cultured cells, spinal cord); not significant in GCST90179478 (best p within 500 kb 4.7e-6). **BNC2**
(scoliosis-only) - significant and element-linked in GCST008789 and GCST006902. **LBX1** (scoliosis-only) -
significant and element-linked in all three studies. **CDH13** (scoliosis-only) - significant in GCST008789 (one
linked element, spinal cord) and GCST006902 (single variant, no linked element; nearest gene only).
Other list genes at genome-wide-significant loci (`results/m9/list_genes_at_gws_loci.csv`): PAX1, TBX1, GP1BB,
ARF1, GJC2 (scoliosis-only, element-linked); SF3B4, SIGMAR1, COMT (scoliosis-only; activity-by-contact, nearest
gene or 10 kb window only); PIGO (scoliosis-only, 10 kb window only); **DSE** (intersection; nearest gene and
10 kb window at chr6:116.4 Mb, no linked element); **IBA57** (AMC-only; activity-by-contact link only, at the
chr1:228 Mb locus).

### 3.4 Reading

Among 22 distance-window loci of the primary AIS GWAS, one AMC gene (ADGRG6) is linked through accessible elements
that contain genome-wide-significant variants; DSE and IBA57 are positional or single-source candidates. This is
the number expected by chance for a set of this size, so the data give no statistical support for a general
allelic series (common regulatory AIS variants acting on AMC genes). They do not exclude it either: the interval is
wide, the element maps cover few cartilage, bone and spinal-cord samples, and without LD the causal variants are
not resolved. ADGRG6 is itself a published AIS association locus, so its place in the scoliosis list may derive from the
same kind of data (the reason for its listing was not traced here); this one gene is therefore not independent
evidence.

## 4. Deviations from the design

1. [DEVIATION, after results were seen] `or_crude` (odds ratio from the 2 x 2 counts) added to every row and to the
   primary record, because the Firth estimate with one linked AMC gene differs visibly from the crude ratio. No test
   was changed.
2. [DEVIATION, after results were seen] Post hoc circular-shift check for S4, labelled post hoc in
   `results/m9/s9_circular_shift.json`.
3. [DEVIATION, after results were seen] S9 is also reported for the two secondary studies (the design names the
   primary test only).
4. [DEVIATION, before results] Outputs added beyond section 1.8: `gene_level_table.parquet`,
   `s1_intersection_vs_amc_only.csv`, `s9_circular_shift.json`, `tissue_set.csv`.
5. [DEVIATION, before results] The SNP column of GCST008789 is read in addition to the M3 columns (identifiers only).
6. Sources named in the task and not used: original ABC maps of Nasser et al. 2021 (host blocked, not requested;
   ENCODE's activity-by-contact predictions used instead as second link source); per-cell-type peak calls of the
   fetal chromatin accessibility atlas (hosts blocked, not requested; GEO supplementary tables S1 and S4 used, as
   annotation only); promoter-capture Hi-C (not sought); SCREEN host `downloads.wenglab.org` (blocked, not requested;
   the same registry file was taken from the ENCODE portal).
7. The fetal atlas contains no cartilage, bone or spinal-cord sample; fetal accessibility for those tissues comes only
   from the ENCODE DNase-based link files (1 chondrocyte, 3 bone, 6 spinal-cord annotations).
8. No existing repository file was modified except `data/raw/MANIFEST.json` (through the fetch adapter; three GWAS
   entries re-recorded with unchanged hashes and a new retrieval time, 169 entries added).
9. No package was added; there is no `requirements_m9.txt`.
10. [ERRATUM to section 1.3, found by review after the design was logged; the tissue set is unchanged] The design
    text says that the "embryonic" annotations have ages of 53-127 days. That holds for the 63 tissue annotations.
    Two annotations labelled "embryonic, 5 day" by ENCODE are in vitro differentiated cells (chondrocyte
    ENCSR746NSE, osteocyte ENCSR430GDU), not fetal tissue. They are part of the primary tissue set and of the
    "embryonic only" subset of S8, so S8 is "ENCODE life stage embryonic" (63 embryonic or fetal tissues plus these
    two cell cultures), not "fetal tissue only".
11. [ERRATUM to section 1.3, same review] The design text says that no immortalised cell line is in the tissue
    set "as biosample term". One included annotation (myocyte, ENCSR264JNJ, in vitro differentiated cells)
    originates from the immortalised myoblast line LHCN-M2 according to its ENCODE biosample summary. This was
    visible in the metadata before the design was logged and was not stated there. The annotation is kept, because
    removing it after results were seen would be a post hoc change; it contributes 1 of 81 biosamples.

## 5. Gate

`python scripts/gate.py m9`: see `results/gates/m9.json` (tests, failures, errors, skipped). The tests cover: chain
parsing against hand-computed positions (plus and minus strand, gaps, multiple coverage); chain verification
against Ensembl rsID positions; interval union, point-in-interval, interval overlap, locus chaining and nearest
gene against brute-force references; the circular-shift statistic against `numpy.roll`; the Firth model against a
direct refit; the primary outcome against a plain-loop recomputation on the real link table; linked-element counts
against a Python loop; schemas of all outputs; manifest and hash checks; byte-identical reruns of `run()`.
`amc_sc.m9.build()` reproduces the six intermediates byte for byte (checked once by hand; it needs the raw files).

## 6. Files not included in `m9_raw_cache.tar` (archive limit 400 MB)

`amc_sc.m9.run()` and the tests do not need them; `amc_sc.m9.build()` does. Same list:
`data/processed/m9_files_not_in_raw_cache.csv`.

| File (under data/raw/external/) | Bytes | SHA-256 | URL |
|---|---|---|---|
| `encode/abc_thresholded/ENCFF025NGA.bed.gz` | 5,973,599 | `9b3fb6ee291a3d91f657ccc0bf3e0d57c13f99b9e75c8474d641b32f09a776c6` | https://www.encodeproject.org/files/ENCFF025NGA/@@download/ENCFF025NGA.bed.gz |
| `encode/abc_thresholded/ENCFF026GUB.bed.gz` | 6,068,022 | `2a37cb83aa40cbc738e16a40a823d52d21c7a5998d65e1705485b6f6607cae66` | https://www.encodeproject.org/files/ENCFF026GUB/@@download/ENCFF026GUB.bed.gz |
| `encode/abc_thresholded/ENCFF032HRY.bed.gz` | 6,013,045 | `1e043b6d05939111de3ba0e9b827862f6e0fdfc805e78748c05bea65b262c865` | https://www.encodeproject.org/files/ENCFF032HRY/@@download/ENCFF032HRY.bed.gz |
| `encode/abc_thresholded/ENCFF047MCE.bed.gz` | 5,831,527 | `2aac13263894bcec722b51089671dc5f3ba47c29f9115a25e4c4a597dcc9d730` | https://www.encodeproject.org/files/ENCFF047MCE/@@download/ENCFF047MCE.bed.gz |
| `encode/abc_thresholded/ENCFF064SDP.bed.gz` | 5,735,780 | `1b4d922fa1cd2ceb6b6f3f2eb1878b73e4af1663d65ed6e109f3755572038904` | https://www.encodeproject.org/files/ENCFF064SDP/@@download/ENCFF064SDP.bed.gz |
| `encode/abc_thresholded/ENCFF069XYI.bed.gz` | 5,828,571 | `c0c75981597c3ae480d1be8faf2affe5e5b9fdbe44be7c8199bf8e02331afbaf` | https://www.encodeproject.org/files/ENCFF069XYI/@@download/ENCFF069XYI.bed.gz |
| `encode/abc_thresholded/ENCFF074BPE.bed.gz` | 5,820,334 | `7b349e7854f294b37dd818c83c9556bbfe681eedc077e3b43f49a0d9b2b6fb56` | https://www.encodeproject.org/files/ENCFF074BPE/@@download/ENCFF074BPE.bed.gz |
| `encode/abc_thresholded/ENCFF090WOH.bed.gz` | 5,584,744 | `3cb783856432e85db28d1e1e44efbdb818d2bc2ff96cb7319b57c36f8c3fc7d2` | https://www.encodeproject.org/files/ENCFF090WOH/@@download/ENCFF090WOH.bed.gz |
| `encode/abc_thresholded/ENCFF101PNY.bed.gz` | 6,030,374 | `ee6818972ef0f20cf2c6542ad9ef1055d3011d6dc7351fc103570abc0bbec045` | https://www.encodeproject.org/files/ENCFF101PNY/@@download/ENCFF101PNY.bed.gz |
| `encode/abc_thresholded/ENCFF102MHW.bed.gz` | 6,184,905 | `2d8627f9c9b595f7b0d96a88be59f1637077e1078d5489c106cdb04eebbb8674` | https://www.encodeproject.org/files/ENCFF102MHW/@@download/ENCFF102MHW.bed.gz |
| `encode/abc_thresholded/ENCFF114NDH.bed.gz` | 5,693,153 | `731fa883f576c95d7580e3a6c2b672777a9c1e12f5ab5609b2d525d924adfa5b` | https://www.encodeproject.org/files/ENCFF114NDH/@@download/ENCFF114NDH.bed.gz |
| `encode/abc_thresholded/ENCFF133QTJ.bed.gz` | 5,619,008 | `f4accb8444420e82d2b21c378322a5a3280f13fb808f3484294f3600911509fb` | https://www.encodeproject.org/files/ENCFF133QTJ/@@download/ENCFF133QTJ.bed.gz |
| `encode/abc_thresholded/ENCFF141VDZ.bed.gz` | 5,993,511 | `9b99a3b88de2953cd615b71dd81c2f8524a8a06a9aa8adde645e3cca723e3751` | https://www.encodeproject.org/files/ENCFF141VDZ/@@download/ENCFF141VDZ.bed.gz |
| `encode/abc_thresholded/ENCFF143QDE.bed.gz` | 5,864,492 | `800f59266f1bda450779d04b67775f692537bd386798c06c9b20f732b6549a5b` | https://www.encodeproject.org/files/ENCFF143QDE/@@download/ENCFF143QDE.bed.gz |
| `encode/abc_thresholded/ENCFF159DBG.bed.gz` | 5,863,373 | `7df8c2233777479d2b629f77c9605c10aea26feed1794ec9747fd768593e1d9f` | https://www.encodeproject.org/files/ENCFF159DBG/@@download/ENCFF159DBG.bed.gz |
| `encode/abc_thresholded/ENCFF161XCB.bed.gz` | 6,296,735 | `00fe2d57de96d5c845956fda18803c9e1e69ad378de5dce86ac31fd4b26af169` | https://www.encodeproject.org/files/ENCFF161XCB/@@download/ENCFF161XCB.bed.gz |
| `encode/abc_thresholded/ENCFF164ZIC.bed.gz` | 6,202,531 | `01f13dff9f9ab79bf84541637ac2b14e2db4932d294ebce6f9f9c410f357c1a9` | https://www.encodeproject.org/files/ENCFF164ZIC/@@download/ENCFF164ZIC.bed.gz |
| `encode/abc_thresholded/ENCFF173VWS.bed.gz` | 5,982,736 | `1788f32e24f1c74fb03a46a1f74fd067b817b7e0ba7097e0007812cc5ed69cfb` | https://www.encodeproject.org/files/ENCFF173VWS/@@download/ENCFF173VWS.bed.gz |
| `encode/abc_thresholded/ENCFF209KFX.bed.gz` | 5,902,890 | `446a9b3eee72b89edc3d3affe16478e4770b2496bc2cb961291f18a33a4b3cc5` | https://www.encodeproject.org/files/ENCFF209KFX/@@download/ENCFF209KFX.bed.gz |
| `encode/abc_thresholded/ENCFF220OPF.bed.gz` | 5,494,054 | `f6b808515e6b4eeefb901cf4e4221d1336d1304be4eaf5c614d0f17ff3ddfb25` | https://www.encodeproject.org/files/ENCFF220OPF/@@download/ENCFF220OPF.bed.gz |
| `encode/abc_thresholded/ENCFF234JIL.bed.gz` | 5,792,988 | `29c8aabab8dbf01d0126a3abd0f91dfefe4b4de6db01fd0adf6b3c402a9aa8b9` | https://www.encodeproject.org/files/ENCFF234JIL/@@download/ENCFF234JIL.bed.gz |
| `encode/abc_thresholded/ENCFF240EYJ.bed.gz` | 5,870,007 | `9f734f4e8db2dd2abab918dc1c29e95bb72506379d205a763bbc202d92580647` | https://www.encodeproject.org/files/ENCFF240EYJ/@@download/ENCFF240EYJ.bed.gz |
| `encode/abc_thresholded/ENCFF254UTV.bed.gz` | 5,848,798 | `02c43cfc501f778e3709d146a0c1abd3134d267e2dd1ada749595ae68915cf81` | https://www.encodeproject.org/files/ENCFF254UTV/@@download/ENCFF254UTV.bed.gz |
| `encode/abc_thresholded/ENCFF277LZQ.bed.gz` | 5,932,770 | `c79b4c633fa302e87569a3d5835258f8ca94e17ebbbb74f73435263de6a464d9` | https://www.encodeproject.org/files/ENCFF277LZQ/@@download/ENCFF277LZQ.bed.gz |
| `encode/abc_thresholded/ENCFF277WVZ.bed.gz` | 5,874,476 | `6b1a5543d587075000bc7658bbc77952bcd852f63b1dde8f629139cf409742b6` | https://www.encodeproject.org/files/ENCFF277WVZ/@@download/ENCFF277WVZ.bed.gz |
| `encode/abc_thresholded/ENCFF286JUW.bed.gz` | 5,837,906 | `28ecc6327a6619e7dcdf5e40f6ec5febba95e95c60ecf0f42d72c3ae6a45c139` | https://www.encodeproject.org/files/ENCFF286JUW/@@download/ENCFF286JUW.bed.gz |
| `encode/abc_thresholded/ENCFF286LIY.bed.gz` | 6,004,761 | `67e557b61fa47a9097d6d3614dbdf3fd2b87f6a6600570488f67ca833cf2ae1b` | https://www.encodeproject.org/files/ENCFF286LIY/@@download/ENCFF286LIY.bed.gz |
| `encode/abc_thresholded/ENCFF297HLX.bed.gz` | 5,603,250 | `66ace72050fafc47a80406ad87f0e3cdeb749772cff5aa1a5be40865315507b5` | https://www.encodeproject.org/files/ENCFF297HLX/@@download/ENCFF297HLX.bed.gz |
| `encode/abc_thresholded/ENCFF347PUO.bed.gz` | 6,076,675 | `667b0d36cca85165dd801148a2e1243acd64561ce2a3c9aac225053bcd8c4856` | https://www.encodeproject.org/files/ENCFF347PUO/@@download/ENCFF347PUO.bed.gz |
| `encode/abc_thresholded/ENCFF374TXP.bed.gz` | 6,100,290 | `1b4f162c0032e938fffd25204b25734996dc3ce6b4b501d3ea4b713c363b0950` | https://www.encodeproject.org/files/ENCFF374TXP/@@download/ENCFF374TXP.bed.gz |
| `encode/abc_thresholded/ENCFF376GVM.bed.gz` | 5,853,354 | `0d9c6050ce08d8a2244f41d9f7b2c458946682157256ffb7f972d2fe01682af6` | https://www.encodeproject.org/files/ENCFF376GVM/@@download/ENCFF376GVM.bed.gz |
| `encode/abc_thresholded/ENCFF397NVY.bed.gz` | 5,652,934 | `797574fdffb9d0ae2a7434b9b59335894982884cb0a9212180305a0e2aa59d80` | https://www.encodeproject.org/files/ENCFF397NVY/@@download/ENCFF397NVY.bed.gz |
| `encode/abc_thresholded/ENCFF424PPK.bed.gz` | 6,032,633 | `a77a48f9dd4e82f023bc63a8ce80d74a7dbc6be9779dc9ef0afc97948758586f` | https://www.encodeproject.org/files/ENCFF424PPK/@@download/ENCFF424PPK.bed.gz |
| `encode/abc_thresholded/ENCFF433RIG.bed.gz` | 5,981,489 | `aa5b77145a272e36d891289207da9278c853b42e04bee19c1f6a740811a8c489` | https://www.encodeproject.org/files/ENCFF433RIG/@@download/ENCFF433RIG.bed.gz |
| `encode/abc_thresholded/ENCFF442GEZ.bed.gz` | 5,871,558 | `f43e45cc4b1698db67ecf119ee81ce176a9610e6ee5d32a3f1f396a2850f8f52` | https://www.encodeproject.org/files/ENCFF442GEZ/@@download/ENCFF442GEZ.bed.gz |
| `encode/abc_thresholded/ENCFF459VQD.bed.gz` | 5,757,007 | `329e830ee64d49e2842c6c779a2f6a782779d138fe1b79aefdcd4377e0d42d2f` | https://www.encodeproject.org/files/ENCFF459VQD/@@download/ENCFF459VQD.bed.gz |
| `encode/abc_thresholded/ENCFF472RVE.bed.gz` | 5,507,513 | `e9ad08545de95465f345e37c5dc0c93df8f424d89825e733188dbcd5144b3bb3` | https://www.encodeproject.org/files/ENCFF472RVE/@@download/ENCFF472RVE.bed.gz |
| `encode/abc_thresholded/ENCFF481RRI.bed.gz` | 6,049,026 | `da9eb5078df463a85946ad959544b0cc86595c579894030dbc5a138e99f18dbf` | https://www.encodeproject.org/files/ENCFF481RRI/@@download/ENCFF481RRI.bed.gz |
| `encode/abc_thresholded/ENCFF482PJD.bed.gz` | 5,805,517 | `a24b11a9b08c62b38d41c4caeada5a47a448dc738451437552dd8b728a189ad5` | https://www.encodeproject.org/files/ENCFF482PJD/@@download/ENCFF482PJD.bed.gz |
| `encode/abc_thresholded/ENCFF486XNR.bed.gz` | 5,886,828 | `12a8ff668dbdd570cb46fec656db12bce77011bdba090626823e48ea40f67b34` | https://www.encodeproject.org/files/ENCFF486XNR/@@download/ENCFF486XNR.bed.gz |
| `encode/abc_thresholded/ENCFF504OGH.bed.gz` | 5,586,112 | `a0ceca697624f5e64df1bc82035100e03beb8e34743f44259671d89e93c5d553` | https://www.encodeproject.org/files/ENCFF504OGH/@@download/ENCFF504OGH.bed.gz |
| `encode/abc_thresholded/ENCFF519URU.bed.gz` | 5,971,088 | `f7aaa5025ea576f2586c4875dcd0b05c97f19cdbf26cc50d1e93a9b63ed06ba4` | https://www.encodeproject.org/files/ENCFF519URU/@@download/ENCFF519URU.bed.gz |
| `encode/abc_thresholded/ENCFF525ZOU.bed.gz` | 6,254,252 | `389091a5a095a0580b6495bd6806781fe331d72aca31ca5d6fb89ac5f9f2381a` | https://www.encodeproject.org/files/ENCFF525ZOU/@@download/ENCFF525ZOU.bed.gz |
| `encode/abc_thresholded/ENCFF557LXI.bed.gz` | 5,989,779 | `cfd181101ae679be7fb4b693d09a9c1e3e435615609b24a0cf62d66f4a7862e6` | https://www.encodeproject.org/files/ENCFF557LXI/@@download/ENCFF557LXI.bed.gz |
| `encode/abc_thresholded/ENCFF559WCB.bed.gz` | 5,953,878 | `e4e66a92fd4ea7c039e29f80e27e20994d8e520ec587546d5fd107a20dc932e3` | https://www.encodeproject.org/files/ENCFF559WCB/@@download/ENCFF559WCB.bed.gz |
| `encode/abc_thresholded/ENCFF562NIP.bed.gz` | 5,682,708 | `6aba6f3635b4e1c08f8b4e329bed320ba39501014b70f8dab9df2cc3b2ee6dba` | https://www.encodeproject.org/files/ENCFF562NIP/@@download/ENCFF562NIP.bed.gz |
| `encode/abc_thresholded/ENCFF597XNF.bed.gz` | 5,748,003 | `3755093a6bb7c24dc18cc53888be244516fb3ece6dd3e1f5844da52be9db3761` | https://www.encodeproject.org/files/ENCFF597XNF/@@download/ENCFF597XNF.bed.gz |
| `encode/abc_thresholded/ENCFF606XHC.bed.gz` | 6,050,273 | `6bbdb850ce9a4eb3c66dc9e629e127f4c13846824aa76c8741b6f44998ff5496` | https://www.encodeproject.org/files/ENCFF606XHC/@@download/ENCFF606XHC.bed.gz |
| `encode/abc_thresholded/ENCFF632EAF.bed.gz` | 5,669,458 | `2b11ddcecb1a2b5e93904ef6199e33a7d13ebb3eef1dfd0db07c8a5fa228bb18` | https://www.encodeproject.org/files/ENCFF632EAF/@@download/ENCFF632EAF.bed.gz |
| `encode/abc_thresholded/ENCFF647AZN.bed.gz` | 6,131,450 | `d3e0754d08183777baf25cf0051dfaab86449757c4a8b379260c5a0840eeb5c9` | https://www.encodeproject.org/files/ENCFF647AZN/@@download/ENCFF647AZN.bed.gz |
| `encode/abc_thresholded/ENCFF662DVD.bed.gz` | 6,154,598 | `3054c3ef13e64ff5fc2248ad122a6633e94356ce78c210d88e5ddf5a2321789d` | https://www.encodeproject.org/files/ENCFF662DVD/@@download/ENCFF662DVD.bed.gz |
| `encode/abc_thresholded/ENCFF666DBS.bed.gz` | 5,663,347 | `820c2c501ff9105e2ea845e9cb50dd5da0c9e58e1614a824d4097e6bed82fdd4` | https://www.encodeproject.org/files/ENCFF666DBS/@@download/ENCFF666DBS.bed.gz |
| `encode/abc_thresholded/ENCFF683ELD.bed.gz` | 5,565,829 | `9dbad2b29ea9f0854a94848b2e9b072cf64707d9e96461da9841aff3592e209d` | https://www.encodeproject.org/files/ENCFF683ELD/@@download/ENCFF683ELD.bed.gz |
| `encode/abc_thresholded/ENCFF685GTN.bed.gz` | 6,154,554 | `f0b509ffb4de12a16dcd8e7982d241dd56fd88667878f351b83dbc1d8528cf09` | https://www.encodeproject.org/files/ENCFF685GTN/@@download/ENCFF685GTN.bed.gz |
| `encode/abc_thresholded/ENCFF691RNW.bed.gz` | 5,748,053 | `c1a342f52c17326d9ca5adc96f6442cbf657c933864358b68d7a13638f02fc29` | https://www.encodeproject.org/files/ENCFF691RNW/@@download/ENCFF691RNW.bed.gz |
| `encode/abc_thresholded/ENCFF706VBU.bed.gz` | 5,885,546 | `d331cb128798dff95f637da0ab8b4e720080e2f4932ca1b868d822961033330e` | https://www.encodeproject.org/files/ENCFF706VBU/@@download/ENCFF706VBU.bed.gz |
| `encode/abc_thresholded/ENCFF708YCK.bed.gz` | 5,938,680 | `dc9b079caad3f64ae2f3001e295fb404500a3759d4d2707edff06f657977746a` | https://www.encodeproject.org/files/ENCFF708YCK/@@download/ENCFF708YCK.bed.gz |
| `encode/abc_thresholded/ENCFF720TDF.bed.gz` | 5,767,143 | `e379647d215935cfa075c4b73b0a9bef9b875294512fae3e609446792af5a7ff` | https://www.encodeproject.org/files/ENCFF720TDF/@@download/ENCFF720TDF.bed.gz |
| `encode/abc_thresholded/ENCFF721KCN.bed.gz` | 5,887,460 | `8d630d8f2343d4991db152a4004af56c64ccabde09679dd497743fd34d6243ec` | https://www.encodeproject.org/files/ENCFF721KCN/@@download/ENCFF721KCN.bed.gz |
| `encode/abc_thresholded/ENCFF722ZAV.bed.gz` | 5,838,870 | `9f61ba1fc4f22f7172d5d44b2736895eb902ab89749482f12d7854f11ae817bb` | https://www.encodeproject.org/files/ENCFF722ZAV/@@download/ENCFF722ZAV.bed.gz |
| `encode/abc_thresholded/ENCFF726CAW.bed.gz` | 5,975,813 | `2c47d29485054e0dc7e9daca117e7cec6887ad74cd67edd87b8d485855596e34` | https://www.encodeproject.org/files/ENCFF726CAW/@@download/ENCFF726CAW.bed.gz |
| `encode/abc_thresholded/ENCFF729BHQ.bed.gz` | 5,949,759 | `0b99f161ff66a5765cf95bad0526a29dc3dc3dbceffb91dc18ac071d14ac9573` | https://www.encodeproject.org/files/ENCFF729BHQ/@@download/ENCFF729BHQ.bed.gz |
| `encode/abc_thresholded/ENCFF741WAX.bed.gz` | 5,829,023 | `1b61371e87a63b09c3ea9e91966c86f0ed545e4012c5a37b85dda4861c9fc9fd` | https://www.encodeproject.org/files/ENCFF741WAX/@@download/ENCFF741WAX.bed.gz |
| `encode/abc_thresholded/ENCFF753SPR.bed.gz` | 5,731,752 | `6723a545c50f36186089d34e210d469d6199cc3f513480b51cb44883c60f295c` | https://www.encodeproject.org/files/ENCFF753SPR/@@download/ENCFF753SPR.bed.gz |
| `encode/abc_thresholded/ENCFF763GBN.bed.gz` | 6,077,325 | `64bc2483454209d825de693088fc06fd30dd11904033ca93e88b1b4acedb9068` | https://www.encodeproject.org/files/ENCFF763GBN/@@download/ENCFF763GBN.bed.gz |
| `encode/abc_thresholded/ENCFF767UGV.bed.gz` | 5,806,934 | `f9c02273a8e7508b8e1b5c2a7ab8f4dbc3d90186e85592e7e5f244a9b9eb2a10` | https://www.encodeproject.org/files/ENCFF767UGV/@@download/ENCFF767UGV.bed.gz |
| `encode/abc_thresholded/ENCFF767UKR.bed.gz` | 5,821,409 | `8ce5fe05fdeec95c5ad910d2255be42e6f32ec7e877ce5877a522cf5ed906059` | https://www.encodeproject.org/files/ENCFF767UKR/@@download/ENCFF767UKR.bed.gz |
| `encode/abc_thresholded/ENCFF778RBD.bed.gz` | 5,696,691 | `3bdd8f38acd362768c7b7805ce324d17f8018db2046e6246929c0201fe979f70` | https://www.encodeproject.org/files/ENCFF778RBD/@@download/ENCFF778RBD.bed.gz |
| `encode/abc_thresholded/ENCFF796SQR.bed.gz` | 5,666,711 | `c9a5df30333831a25a2fd9ec27c0eb68d18b60834a02f682726bdc15257d832e` | https://www.encodeproject.org/files/ENCFF796SQR/@@download/ENCFF796SQR.bed.gz |
| `encode/abc_thresholded/ENCFF800SDH.bed.gz` | 5,258,429 | `953a30f17ced7a762df79d9a5a66ea8b1f214b256eda21b81c33aac4889df812` | https://www.encodeproject.org/files/ENCFF800SDH/@@download/ENCFF800SDH.bed.gz |
| `encode/abc_thresholded/ENCFF825RTR.bed.gz` | 6,026,424 | `bede5f73a1281c58687981d260d172ffdb80583f0424b66b8d633cbb55bbc13b` | https://www.encodeproject.org/files/ENCFF825RTR/@@download/ENCFF825RTR.bed.gz |
| `encode/abc_thresholded/ENCFF836KDL.bed.gz` | 6,038,677 | `a2b948c27139275a6bbd27ea9058a226949613c507a07b0384ca98584bbe894c` | https://www.encodeproject.org/files/ENCFF836KDL/@@download/ENCFF836KDL.bed.gz |
| `encode/abc_thresholded/ENCFF846INP.bed.gz` | 5,814,443 | `020c81fd66ba5f1101e1d86382173cc2f42532392bde2949daf79d9d7cff5f44` | https://www.encodeproject.org/files/ENCFF846INP/@@download/ENCFF846INP.bed.gz |
| `encode/abc_thresholded/ENCFF854EGW.bed.gz` | 5,839,976 | `fbff70f1abff58b41d9e054d6a71a3d05ad50b0c6820ad47c95f5f351149052b` | https://www.encodeproject.org/files/ENCFF854EGW/@@download/ENCFF854EGW.bed.gz |
| `encode/abc_thresholded/ENCFF869QZY.bed.gz` | 6,015,081 | `63a6751a301904c2234245001cea4f0035e8e6ffbb56c84f3d01cf39871afc7b` | https://www.encodeproject.org/files/ENCFF869QZY/@@download/ENCFF869QZY.bed.gz |
| `encode/abc_thresholded/ENCFF876SOE.bed.gz` | 5,959,702 | `65f599d597e83f337b878893aa311a6df0f3aab3b81a90a1cd836e5e2aee7fc1` | https://www.encodeproject.org/files/ENCFF876SOE/@@download/ENCFF876SOE.bed.gz |
| `encode/abc_thresholded/ENCFF879DWK.bed.gz` | 6,017,321 | `ae7378436c2f1324fd22e555c38cba0dcaccedbab007dcfe0d9ff05086ef2028` | https://www.encodeproject.org/files/ENCFF879DWK/@@download/ENCFF879DWK.bed.gz |
| `encode/abc_thresholded/ENCFF958BQI.bed.gz` | 5,510,745 | `ab1cf6df4b4e5cb4c7e61a883b745c11ef15e54a0cc55db6cf1739f7d457e573` | https://www.encodeproject.org/files/ENCFF958BQI/@@download/ENCFF958BQI.bed.gz |
| `encode/abc_thresholded/ENCFF960ISY.bed.gz` | 6,033,700 | `21cf14422b848b60ae2b66de446cbb162fc891e22ea4dd5685d22182db2e7d4f` | https://www.encodeproject.org/files/ENCFF960ISY/@@download/ENCFF960ISY.bed.gz |
| `encode/abc_thresholded/ENCFF967TLM.bed.gz` | 6,011,425 | `0734823c49ec1a94793fecef5e83d428046cc5408529337dff93590cac8a3f5a` | https://www.encodeproject.org/files/ENCFF967TLM/@@download/ENCFF967TLM.bed.gz |
| `encode/abc_thresholded/ENCFF997PNZ.bed.gz` | 6,167,449 | `b04ca819b74d50ba6a3f5dae94ee4e69622f327d56f76430850bf0f636a252b2` | https://www.encodeproject.org/files/ENCFF997PNZ/@@download/ENCFF997PNZ.bed.gz |
| `gwas/GCST006902/Genomewide_Summmary_Stats_TSRH.tsv.valid.gz` | 55,486,840 | `216afc1f2b8fe034f32761f274155a1eb091b2f903adafd31296dd863e6bb4e9` | https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST006001-GCST007000/GCST006902/Genomewide_Summmary_Stats_TSRH.tsv.valid.gz |
| `gwas/GCST008789/AIS_ImputationMETA.RSQR03_MAF005.txt.gz` | 217,991,744 | `684519c2af37f297d0a5ede4f5f995e3c22f13256d66a452d2854bd9090f4a83` | https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST008001-GCST009000/GCST008789/AIS_ImputationMETA.RSQR03_MAF005.txt.gz |
| `gwas/GCST90179478/GCST90179478_buildGRCh37.tsv.gz` | 122,437,859 | `4fbcde429a98ed02443510af800c4ec1b6f1a49f169118cdd6d279f9adb6ac16` | https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90179001-GCST90180000/GCST90179478/GCST90179478_buildGRCh37.tsv.gz |
