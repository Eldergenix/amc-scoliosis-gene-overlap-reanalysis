# LD reference panel: complete (2026-11-29)

**All 22 autosomes are built for both panels.**

## What it is
- Source: 1000 Genomes Project Phase 3, IGSR release 20130502, version v5b, GRCh37,
  `http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chrN.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz`
  (14,834,497,726 bytes of source VCF in total; per-file URL, size and sha256 are in `ld_panel_manifest.csv`).
- Two panels, defined by the IGSR sample file `integrated_call_samples_v3.20130502.ALL.panel`:
  EAS (504 samples) and EUR (503 samples). Both are built because the M3 log describes GCST90179478 as European and
  sought East Asian LD scores for the other studies; the ancestry of each GWAS must be confirmed from its own
  metadata before a panel is matched to it.
- Filters (plink2 v2.0.0-b.1.4): biallelic SNPs with A/C/G/T alleles only, minor allele frequency >= 0.01 within the
  panel, variants with duplicated identifiers removed.
- Format: PLINK 1 binary (`.bed/.bim/.fam`), one set per chromosome and population.
- Variant identifiers are `chrom:pos:ref:alt`. The v5b release carries no dbSNP rsIDs (its release notes state they
  were removed in March 2021), so joins to GWAS files must be by position and alleles.
- Size: 7,550,573 EAS variants and 8,550,209 EUR variants. Autosomes only; chromosome X is not included.

## Checks that were run
- Every source file: size equal to the server's Content-Length, gzip integrity test passed, sha256 recorded.
- Every panel file: sample count (504 / 503), variant count equal to the conversion record, `.bed` size equal to
  3 + variants x ceil(samples / 4) bytes, PLINK SNP-major header. No failures.
- The lead position of the M3 primary study, chr10:102979207, is present in the EAS panel.
- LD sanity check on the first 30,000 variants of chromosome 22 (`ld_panel_sanity_check.csv`):

| Panel | Samples | Missing rate | Minimum MAF | Mean r2 within 10 kb | Mean r2 at 100-200 kb | Mean r2 at 1-2 Mb | 1/n (unlinked expectation) |
|---|---|---|---|---|---|---|---|
| EAS | 504 | 0.0 | 0.0109 | 0.2197 | 0.0177 | 0.0021 | 0.002 |
| EUR | 503 | 0.0 | 0.0109 | 0.1976 | 0.0178 | 0.0021 | 0.002 |

  r-squared falls with distance and reaches the sampling-noise floor at 1-2 Mb, as expected for a correct panel.
  This check covers one chromosome only; the other 21 were checked structurally, not for LD.

## Not checked
- Concordance of allele frequencies with an independent source (for example gnomAD).
- Sample relatedness was not tested. The IGSR known-issues file notes that NA20318 is related to NA20317 and
  NA20319; none of these three samples is in the EAS or EUR sample lists.

## Per chromosome

| Chromosome | EAS variants | EUR variants | Download route |
|---|---|---|---|
| 1 | 594,176 | 661,226 | fresh |
| 2 | 620,922 | 714,082 | fresh |
| 3 | 543,169 | 602,454 | resumed_clean_prefix |
| 4 | 552,717 | 624,694 | fresh |
| 5 | 469,631 | 537,015 | first_run_curl |
| 6 | 519,329 | 580,057 | fresh |
| 7 | 447,330 | 506,637 | fresh |
| 8 | 407,260 | 470,749 | resumed_chunks |
| 9 | 333,269 | 372,149 | resumed_chunks |
| 10 | 386,140 | 436,648 | resumed_chunks |
| 11 | 368,080 | 424,230 | fresh |
| 12 | 363,005 | 410,205 | resumed_clean_prefix |
| 13 | 272,250 | 313,005 | resumed_clean_prefix |
| 14 | 248,678 | 281,157 | first_run_curl |
| 15 | 222,345 | 244,691 | fresh |
| 16 | 233,886 | 266,568 | first_run_curl |
| 17 | 200,975 | 229,019 | fresh |
| 18 | 215,357 | 243,711 | first_run_curl |
| 19 | 177,720 | 201,344 | fresh |
| 20 | 160,565 | 188,605 | fresh |
| 21 | 107,341 | 120,528 | fresh |
| 22 | 106,428 | 121,435 | first_run_curl |

"first_run_curl" = fetched whole by the first downloader and accepted because it passed the checks; "fresh" =
verified 2 MB chunks; "resumed_clean_prefix" and "resumed_chunks" = a partial file completed by verified chunks.

## Problems met while building
- The first downloader resumed interrupted transfers with curl, and 12 chromosome files then failed the gzip
  integrity test (chromosomes 1, 2, 4, 6, 7, 8, 9, 10, 11, 15, 17, 19); a partial chromosome 21 file was discarded
  without being tested. All were discarded and fetched again with `fetch_panel.py` (HTTP Range chunks, each checked for
  status and length, progress kept on disk).
- Link speed varied between about 13 kB/s and 1.3 MB/s; background cells were stopped three times by the platform
  and the download was resumed from saved state each time.
- The AWS copy of 1000 Genomes was tested and not used: it holds the older v5a files and was no faster.

## Not included
Chromosome X, and annotation-stratified LD scores. Plain LD scores were added on 2026-11-30 (last section).

## Files
- `ld_panel_1000G_phase3_v5b_GRCh37_EAS.tar.gz` (sha256 f9d0a92294fbee6da12397c1edefbb3f91bf141f461dcd8617be6823976ba4f8)
- `ld_panel_1000G_phase3_v5b_GRCh37_EUR.tar.gz` (sha256 579e9c9aa8c567211bf73fa93671186afc08d1b8de71ae7307a589c81126bf5a)
- `ld_panel_manifest.csv`, `ld_panel_sanity_check.csv`, `fetch_panel.py`

## LD scores: computed 2026-11-30
- Files: [ld_scores_1000G_phase3_v5b_GRCh37_EAS_maf01_1Mb.tar.gz]({{artifact:4d40b163-cc3a-47c1-824a-d008b9c20887}}) and [ld_scores_1000G_phase3_v5b_GRCh37_EUR_maf01_1Mb.tar.gz]({{artifact:be60cd9a-7c3c-4de7-a51b-7439db5faa04}});
  one `.l2.ldscore.gz` (columns CHR, SNP, BP, MAF, L2), `.l2.M` and `.l2.M_5_50` per chromosome, in the ldsc file layout.
- Method: [ldscore.py]({{artifact:43bce5d1-1b1a-4799-9d15-d0395c7e3a08}}), a numpy implementation of the ldsc estimator. For each variant, the sum of bias-adjusted
  r-squared (r2 - (1 - r2)/(N - 2)) over all panel variants within 1 Mb on either side, itself included.
- Window: **1 Mb, not 1 cM.** The panel carries no genetic map. ldsc accepts either; scores are not interchangeable with
  published 1 cM scores.
- Variant set: every panel variant (minor allele frequency >= 0.01), not restricted to HapMap3. Identifiers are
  chrom:pos:ref:alt.
- Counts: EAS 7,550,516 variants scored (5,579,144 with frequency above 0.05), mean score 123.35, median 80.71;
  EUR 8,550,163 (6,042,519), mean 127.78, median 83.4.
- Dropped: 57 EAS and 46 EUR variants at which every sample is heterozygous (zero variance, so correlation is undefined;
  ldsc drops these too). Lists: [EAS_excluded_zero_variance.csv]({{artifact:690a71b3-a061-42db-832f-140a3f0317b5}}), [EUR_excluded_zero_variance.csv]({{artifact:bb78a2e5-f029-4bae-b5ef-442c2039f653}}).
- Checks: (i) for 25 random chr22 EAS variants the score equals the sum of plink2 pairwise unphased r-squared values to
  within 0.0006, with identical window membership; (ii) allele frequencies agree with plink2 to 5e-6; (iii) the highest
  scores fall in the HLA region (EAS, chr6:32.55 Mb) and the 17q21.31 inversion (EUR, chr17:44.18 Mb), two known
  regions of long-range LD; (iv) a few thousand variants have slightly negative scores, which the bias adjustment
  produces by design. Per-chromosome record: [ld_scores_run_summary.csv]({{artifact:baaf9391-2c85-4c97-a84e-200458b5fccd}}).
- Not done: annotation-stratified scores. `ldscore.py --annot` computes them from a variant-by-annotation table.
