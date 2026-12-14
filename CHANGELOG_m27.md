# CHANGELOG_m27 - Mendelian randomisation and colocalisation (Tier 3, step M27)

## 1. Design (pre-registration)

Design logged (UTC): 2026-11-30T18:13:06+00:00
State at this time: only metadata have been read (GWAS Catalog study records, FTP directory listings, readme / yaml
files, the header line of each summary-statistics file and, for three exposure files, the first two data rows to see
the number format). No AIS (outcome) association value has been read in this step, no exposure file has been
downloaded, and no exposure table has been merged with an outcome table in any form. The probe log is
`data/processed/m27_source_probes.jsonl`.

### 1.1 Question
Is there evidence that muscle strength (hand-grip strength), and secondarily lean mass and bone mineral density,
causally affects the risk of adolescent idiopathic scoliosis (AIS)? Method: two-sample Mendelian randomisation (MR)
with summary statistics. MR uses inherited variants associated with the exposure as instruments; it gives a causal
estimate only if the instruments act on the outcome through the exposure alone (no horizontal pleiotropy), which the
sensitivity estimators probe but cannot prove.

### 1.2 What the probes showed (metadata only; this fixes which analyses are possible)
- Outcome GWAS available from M3: GCST008789 (5,327 Japanese cases, 73,884 Japanese controls; East Asian; PLINK
  meta-analysis file with columns CHR BP SNP A1 A2 N P P(R) OR OR(R) Q I; no standard error, no allele frequency);
  GCST90179478 (1,358 cases from Texas, 12,507 controls, European ancestry, PMID 38277211; columns variant_id p_value
  chromosome base_pair_location Ref_Allele Alt_Allele Alt_Allele.1 EFFECT_RA EFFECT_SE; the allele to which EFFECT_RA
  refers is not documented in the deposit); GCST006902 (mixed East Asian + European meta-analysis; p-values only in
  M3's record, not usable for MR).
- Hand-grip strength GWAS with full summary statistics: the GWAS Catalog trait 'grip strength measurement' lists 63
  studies, 36 with full statistics, none of them East Asian. BioBank Japan PheWeb (345 phenotypes), KoGES PheWeb (136),
  China Kadoorie Biobank PheWeb (3,149 phenocodes; 'HGS' there is a protein, n = 3,974) and Taiwan Biobank PheWeb (242)
  were probed: none has a hand-grip strength GWAS. Taiwan Biobank has heel-ultrasound bone measures (n = 137,477) and
  fat-free / muscle mass (n = 5,193), but its download page states that PheWeb data are not available for download
  (application by e-mail). That statement is respected: the Taiwan Biobank statistics are not harvested through the
  display interface. Label-based Catalog searches for lean mass and bone density found no East Asian study with full
  statistics either (search is by trait label and is not exhaustive).
- Consequence: no exposure GWAS of East Asian ancestry is retrievable, so no analysis with the Japanese AIS GWAS is
  ancestry-compatible. European exposure GWAS (UK Biobank) are retrievable, and one AIS GWAS is European (GCST90179478).
- LD: the project panel (1000 Genomes Phase 3 v5b, GRCh37; EUR 503 samples, EAS 504 samples) is used. One other open
  LD source was probed and answers: the Ensembl REST LD endpoint (grch37.rest.ensembl.org, 1000 Genomes phase 3
  populations). It is used only to cross-check the panel on a few variant pairs.
- Fetal expression QTL: the eQTL Catalogue API is retired (HTTP 410); its release 7 dataset table (758 datasets) has no
  fetal musculoskeletal tissue. The only fetal-derived or gestational entries are cultured neural progenitors
  (Aygun_2021, n = 85), iPSC-derived floor-plate progenitors (Jerber_2021) and placenta (Peng_2018, n = 149).
- Download speed from the EBI FTP server was 0.08 MB/s on one connection and 0.3 MB/s on 16 parallel connections at
  the time of the probe, and free disk fell from 17.5 to 8.9 GB during the probes. Downloads therefore follow the fixed
  priority order in 1.9 and files are stream-filtered; an analysis whose file cannot be fetched in the session is
  reported as 'not assessed (bandwidth)' or 'not assessed (disk)'.

### 1.3 Data sets (all GRCh37; joins by chromosome, position and alleles, never by rsID or symbol unless stated)
| Role | Accession | Trait | Ancestry, N | File |
|---|---|---|---|---|
| Primary exposure | GCST90691861 | Hand grip strength, right (UKB field 47), Pan-UK Biobank | European, 418,827 | GCST90691861.tsv.gz (465,032,247 bytes, md5 4d7e808075fde522a1ebf2dd66b6bbd8) |
| Primary outcome | GCST90179478 | AIS | European (U.S.), 1,358 cases / 12,507 controls | GCST90179478_buildGRCh37.tsv.gz (md5 ff19b75efae12c582e87c5054643b073) |
| Secondary outcome (cross-ancestry) | GCST008789 | AIS | Japanese, 5,327 / 73,884 | AIS_ImputationMETA.RSQR03_MAF005.txt.gz (md5 31c702165df7e29ba49923f8a30febeb) |
| Secondary exposure | GCST90000025 | Appendicular lean mass (Pei et al. 2020, PMID 33097823) | European, 450,243 | harmonised/33097823-GCST90000025-EFO_0004980-Build37.f.tsv.gz (419,909,069 bytes; the Catalog's formatted build-37 copy of the author file, chosen over the 1.02 GB uncompressed author file for bandwidth) |
| Secondary exposure | GCST006979 | Heel bone mineral density, eBMD (Morris et al. 2019, PMID 30598549) | European (British), 426,824 | Biobank2-British-Bmd-As-C-Gwas-SumStats.txt.gz (477,256,721 bytes) |
| Exploratory covariate exposures | GCST90691864, GCST90691769 | Standing height (field 50), BMI (field 21001), Pan-UK Biobank | European, 419,596 / 419,163 | <accession>.tsv.gz |
| Exploratory replicate exposure | GCST90691860 | Hand grip strength, left (field 46) | European, 418,776 | GCST90691860.tsv.gz |

Ancestry statement. Primary analysis: exposure and outcome are both European (UK Biobank participants classified as
European by genetics; U.S. cases and controls of European ancestry), LD from the EUR panel. Sample overlap: none known
(UK Biobank versus a Texas case series with dbGaP controls). Cross-ancestry analyses (European exposure, Japanese
outcome) are NOT ancestry-compatible: instrument strength in East Asians is unverified, the lead variant chosen in
Europeans may tag the causal variant poorly in East Asians (bias toward the null, loss of power), and allele-frequency
and environment differences can change effects. They are reported as labelled sensitivity analyses and cannot make the
primary test 'supported'.

Rule for the outcome of the primary test (fixed because of 1.2): the primary outcome GWAS is the AIS study whose
ancestry matches the exposure GWAS, i.e. GCST90179478. This differs from M3's choice of GCST008789 as its primary
study and is declared as a deviation from the task wording.

### 1.4 Variable definitions
- Exposure effect bx, standard error sx: columns beta / standard_error (Pan-UKB, lean mass) or BETA / SE (eBMD), per
  copy of the effect allele. Scale: s = median over variants of the stored extract with minor allele frequency >= 0.05
  of sx * sqrt(2 f (1 - f) N). If 0.8 <= s <= 1.1 the effects are taken as per standard deviation (SD) and left
  unchanged; otherwise bx and sx are divided by s. Estimates are reported per SD of the exposure.
- Instrument candidate: autosomal biallelic SNP (alleles in A, C, G, T), Wald chi-square (bx / sx)^2 >=
  29.7168 (two-sided p < 5e-8; the Wald statistic is used for every exposure so that selection is uniform and does
  not depend on p-value underflow), exposure minor allele frequency >= 0.01, Pan-UKB flag low_confidence = False
  where the column exists, not palindromic (A/T or C/G pairs are excluded before clumping, so no strand has to be
  guessed), outside the extended MHC region chr6:25,000,000-34,000,000, present in the LD panel of the exposure
  ancestry with the same allele pair, and present in the outcome file with a finite effect and standard error and a
  compatible allele pair. A position that occurs more than once in either file is dropped.
- Harmonisation: the allele pair of the outcome must equal the exposure pair either directly or after complementing
  both alleles (strand flip; unambiguous because palindromic pairs are excluded). The outcome effect is signed to the
  exposure effect allele. Incompatible pairs are dropped and counted. No proxies are used: candidates are restricted to
  variants present in all three sources before clumping, so each locus is represented by its strongest available
  variant.
- Independence (LD clumping): candidates are ordered by decreasing Wald chi-square (ties: chromosome, position); the
  first is kept and every candidate within 10,000 kb with genotype r^2 >= 0.001 in the panel is removed; repeat.
  r^2 is the squared Pearson correlation of allele counts in the 503 EUR (504 EAS) panel samples. With about 500 samples
  the sampling noise of r^2 for unlinked variants is about 0.002, so this threshold also removes some truly independent
  variants; it errs toward independence.
- Outcome effect by, sy. GCST90179478: by = EFFECT_RA (log odds ratio), sy = EFFECT_SE. Effect allele: the convention
  ('Alt_Allele' or 'Ref_Allele') is fixed without reference to any exposure by a positive control: among variants with
  p < 5e-8 in GCST008789 (where the odds ratio refers to A1, the PLINK convention, itself checked against the
  risk alleles curated by the GWAS Catalog for that study) and p < 1e-4 in GCST90179478, the convention under which
  at least 90 percent of effects have the same sign in both studies is adopted (at least 10 such variants; they come
  mostly from the LBX1 locus, the one locus replicated across ancestries). If neither convention reaches 90 percent,
  the orientation is undetermined and every analysis with GCST90179478 is 'not assessable'. A Wald check
  (p from by / sy against the p_value column) confirms the scale.
  GCST008789: by = ln(OR) for A1; sy = |ln OR| / |z|, z from the fixed-effect P (two-sided). When |ln OR| < 0.002 the
  rounding of the printed odds ratio makes this ratio unreliable; then sy = k_N / sqrt(2 f (1 - f)), with f the EAS
  panel frequency and k_N the median of sy * sqrt(2 f (1 - f)) over stored variants with |ln OR| >= 0.01 and the same
  number of contributing studies N. Variants for which neither route works are dropped and counted.
- Instrument strength: F = (bx / sx)^2 per instrument; mean and minimum reported; I^2_GX for MR-Egger. All instruments
  have F >= 29.7 by selection; winner's curse (overestimated bx in the discovery sample) biases a two-sample estimate
  toward the null.

### 1.5 PRIMARY TEST (one)
Inverse-variance weighted (IVW) estimate of the effect of genetically predicted right-hand grip strength
(GCST90691861, European) on AIS (GCST90179478, European): weighted regression of by on bx through the origin with
weights 1 / sy^2; standard error multiplied by the residual standard deviation when that exceeds 1 (multiplicative
random effects; never reduced below the fixed-effect value). Statistic: z = estimate / SE, normal reference.
Sidedness: TWO-SIDED (the project's rod model predicts curvature both below and above a force corridor, so no direction
is pre-stated). Effect reported: odds ratio of AIS per 1 SD higher grip strength with 95% interval (estimate +/- 1.96 SE,
exponentiated), raw p, number of instruments. No covariate adjustment applies (this is not an intersection versus
AMC-only gene contrast; rule 6 does not apply and `covariate_adjusted` is false).
Inclusion: the instruments defined in 1.4 (EUR panel). Minimum: at least 10 independent instruments present in the
outcome data after harmonisation; fewer gives 'not assessable'. Also 'not assessable' if either file cannot be
retrieved or the outcome allele orientation is undetermined.
'Supported' = two-sided raw p < 0.05. The p-value is not corrected here (the lead applies Benjamini-Hochberg across the
Tier 3 family).
Power is computed after instrument selection and before the outcome is joined: with R^2 = sum of
2 f (1 - f) bx^2 (SD units) and case fraction K = 1358 / 13865, the smallest |ln OR| detectable with 80 percent power
at two-sided alpha 0.05 is (1.960 + 0.842) / sqrt(N_out R^2 K (1 - K)). It is reported with the result whatever the
outcome.

### 1.6 Sensitivity estimators for the primary test (reported with it; they do not change its outcome label)
MR-Egger (instruments oriented to bx > 0, weights 1 / sy^2, slope and intercept with t reference on n - 2 degrees of
freedom; the intercept tests directional pleiotropy); weighted median (weights 1 / ratio-SE^2 with first-order ratio
SE sy / |bx|; SE from 1,000 parametric bootstrap draws, seed 42); weighted mode (Gaussian kernel, bandwidth
0.9 * min(SD, MAD) * n^(-1/5), weights from the second-order ratio SE; SE = MAD of 1,000 bootstrap draws, seed 42);
fixed-effect IVW; Cochran Q with n - 1 degrees of freedom and I^2; leave-one-out IVW; Steiger directionality
(exposure r^2 = z^2 / (z^2 + N - 2); outcome r^2 on the observed scale = z^2 / (z^2 + N_total - 2); Fisher z test of
the difference of the summed r^2, and the share of instruments with exposure r^2 above outcome r^2; IVW repeated
without instruments that fail). Labelled sensitivity for the clumping rule: r^2 threshold 0.01, and distance-only
pruning (strongest variant per 1 Mb, no LD information; cannot replace the primary). MR-PRESSO and other outlier
methods are not run.

### 1.7 Secondary analyses (p-values uncorrected, labelled secondary; same estimators, same minimum of 10 instruments)
- S1. Appendicular lean mass (GCST90000025) on AIS (GCST90179478). European to European.
- S2. Heel bone mineral density (GCST006979) on AIS (GCST90179478). European to European.
- S3. Cross-ancestry sensitivity: each European exposure (grip, lean mass, bone density) on Japanese AIS (GCST008789),
  instruments re-selected among variants present in that outcome file (EUR panel for clumping). Not
  ancestry-compatible (1.3).
- S4. Reverse direction: AIS instruments on grip strength. (a) GCST90179478 instruments (EUR panel) on GCST90691861;
  (b) cross-ancestry, GCST008789 instruments (clumped in the EAS panel) on GCST90691861. Outcome here is continuous
  (SD of grip strength per unit log-odds of AIS liability).
- S5. East Asian exposures (grip strength, lean mass, bone density) on Japanese AIS: 'not assessable' (no retrievable
  summary statistics; see 1.2). Recorded, not run.
- S6. Colocalisation of AIS loci with fetal expression QTL: run only if an openly retrievable fetal eQTL data set from
  skeletal muscle, tendon / ligament, limb, vertebral column / notochord / intervertebral disc or whole fetus exists
  (cartilage and bone are excluded by stopping rule R2). The probe found none, so S6 is 'not assessed'; the
  colocalisation code (approximate Bayes factors, single causal variant per trait) is delivered and verified on a
  labelled SYNTHETIC fixture against closed-form values.

### 1.8 Exploratory analyses (labelled exploratory; run only if bandwidth allows, in this order)
- E1. Multivariable IVW of AIS on grip strength adjusted for standing height and BMI, using the grip-strength
  instruments only (regression of by on the three exposure effects through the origin, weights 1 / sy^2). Reason:
  absolute grip strength scales with body size, and stature and low BMI are known correlates of AIS. Conditional
  instrument strength cannot be computed without the phenotypic covariance and is reported as not computed.
- E2. Left-hand grip strength (GCST90691860) as a replicate exposure.

### 1.9 Download priority and disk rules
Order: GCST90179478, GCST90691861 (primary pair), GCST008789, GCST90000025, GCST006979, GCST90691864, GCST90691769,
GCST90691860. Each full file is fetched with resumable range requests, checked against the publisher's MD5 where
one is published, SHA-256 recorded, reduced to an extract and deleted. Exposure extracts keep rows with Wald
chi-square >= 29.7168 plus rows at positions with p < 5e-8 in either AIS file (for S4) plus, for height and BMI, rows
at grip-strength candidate positions (for E1). AIS extracts keep rows with p < 5e-8 plus rows at any exposure
candidate position. Downloading stops if free disk falls below 6 GB. LD panel: the needed variants are copied from the
panel archives (read in memory, not unpacked to disk) into a small PLINK subset.

### 1.10 Stopping rule and labels
No cell-type heritability and no test involving chondrocyte or osteoblast specificity is computed (rule R2). M27 uses
no AMC-only genes as negatives. All results are genetic associations in adults (exposures) and adolescents (outcome):
a lifelong genetic predisposition to higher or lower adult grip strength is the exposure, not fetal muscle force.

## 2. Deviations from the design and from the task wording (all logged; D2 touches the primary test)

| # | What | When, results seen? | Reason and effect |
|---|---|---|---|
| D1 | Primary outcome GWAS is GCST90179478 (European), not M3's primary study GCST008789 (Japanese). | In the design, before any data. | No East Asian grip-strength GWAS is retrievable; the task requires ancestry-compatible exposure and outcome. GCST008789 is analysed as a labelled cross-ancestry secondary (S3). |
| D2 | A third candidate convention for the effect allele of GCST90179478 was added to the orientation rule: the seventh column (header 'Alt_Allele.1'). | After the outcome file was opened, before any exposure-outcome estimate was computed. | The design, written from the header alone, assumed that column was a frequency. It is an allele, equal to Ref_Allele or Alt_Allele in every row, and EFFECT_RA is never negative, i.e. the file reports the effect of the risk allele named in that column. The decision rule itself (single convention with >= 90 percent sign concordance with GCST008789 on >= 10 variants) was not changed; all three conventions were evaluated (section 4.1). **Under the literal text of the design (two named conventions, neither reaches 90 percent: 0.76 and 0.24) every analysis with GCST90179478, including the primary test, would be 'not assessable'.** The primary result is reported with the corrected reading of the file and this deviation is repeated in `m27_primary_test.json` (`outcome_under_literal_design_text`); the lead decides which label enters the Tier 3 family. Independent support for the reading: a separate project track (PW) reached the same convention for this file. |
| D3 | Complete upstream files were held in memory and never written to disk; the design said 'fetched, reduced to an extract and deleted'. `remote.fetch_ranged` (resumable on disk) was not used. | Before downloading. | Free disk fell to 4.9-5.3 GB (below the 6 GB floor) while the fetch code was being written, then recovered above 20 GB before the first byte was downloaded. The fetch code pauses while free disk is below 6 GB; no pause occurred during the downloads (free disk 20-24 GB throughout). |
| D4 | The ALM file is the Catalog's formatted build-37 copy (420 MB) of the author file, not the 1.02 GB author file. | In the design. | Bandwidth. The first data rows of both files are identical (probe). |
| D5 | The 12 variant pairs of the Ensembl LD cross-check were chosen from the GCST90179478 extract as it stood at 18:58 UTC (before the final extract was written). `pairs.json` in the cache is the record; re-running `scripts/m27_ld_crosscheck.py` now would choose other pairs. | Not outcome related. | Avoids orphaned cache entries. 9 of 12 pairs returned a value. |
| D6 | A descriptive column `outcome_r2_expected_from_noise_alone` was added to `mr_analyses.csv`. | After results were seen. | Needed to read the Steiger analyses (section 5). It is not a test. |
| D7 | GCST90691860 (left-hand grip) failed once (read time-outs from 19:03 to 19:24 UTC) and the final outcome pass failed once (proxy errors, 19:25-19:49 UTC); both were repeated successfully at 19:59-20:13 UTC after a 4 MB probe showed the server reachable. | No analysis definition changed in between. | Transfer failures are logged in `data/raw/fetch_failures.jsonl` and `data/processed/m27_fetch_progress.log`. Between the two passes the session itself was interrupted by a model-service connection failure and resumed by the lead; kernel state was lost, files were intact. Results computed before the interruption were preliminary for S2 / S3c (panel subset incomplete) and are superseded. |
| D8 | A multi-allelic site is recognised only among the rows stored in each extract (design 1.4 says 'occurs more than once in either file'). | Follows from stream-filtering. | An exposure site with a second, non-significant allele in the full file is not detected through the exposure file; it is still excluded if the outcome or panel alleles disagree. |
| D9 | Not run: MR-PRESSO / outlier methods, conditional F for E1, proxies for instruments absent from the outcome file (by design). | In the design. | - |

Download order actually used: GCST90179478, GCST90691861, GCST008789, GCST90000025, GCST006979, GCST90691864,
GCST90691769, GCST90691860 (design order). The primary result was first computed at about 18:50 UTC with the first
extracts and did not change afterwards (the primary instruments depend only on GCST90691861, GCST90179478 and the
EUR panel).

## 3. Access log and data provenance

- Probes: `results/m27/access_log.csv` (78 requests; from `data/processed/m27_source_probes.jsonl`). Hosts blocked at
  first and granted by the user: koges.leelabsg.org, pheweb.ckbiobank.org, taiwanview.twbiobank.org.tw,
  pheweb.twbiobank.org.tw. No request was made to storage.googleapis.com. The eQTL Catalogue API answered HTTP 410
  (retired); its dataset table was read from the project's GitHub repository.
- Listings behind 'no East Asian exposure GWAS' and 'no fetal eQTL of a pre-specified tissue':
  `results/m27/exposure_availability.csv`, rebuilt offline from `data/raw/external/m27/probes/`.
- Summary statistics (`results/m27/data_sources.csv`, `data/processed/m27_files_not_in_raw_cache.csv`): eight
  upstream files, 3.10 GB in total, each fetched whole, MD5 equal to the publisher's value for seven (GCST006979
  publishes none), SHA-256 recorded, reduced to an extract (header plus verbatim rows). The SHA-256 of both AIS files
  equals the value recorded by M3. Extracts: 29,773 of 23,861,808 rows (grip right), 202,956 of 18,391,926 (lean
  mass), 133,542 of 13,753,401 (bone density), 28,146 each (height, BMI), 29,174 (grip left), 290,194 of 8,110,512
  (AIS European), 255,873 of 9,570,454 (AIS Japanese).
- LD panel (project artifact, 1000 Genomes Phase 3 v5b, GRCh37): EUR archive sha256
  579e9c9aa8c567211bf73fa93671186afc08d1b8de71ae7307a589c81126bf5a (233,872,899 bytes, 503 samples, 8,550,209
  variants); EAS archive sha256 f9d0a92294fbee6da12397c1edefbb3f91bf141f461dcd8617be6823976ba4f8 (203,598,361 bytes,
  504 samples, 7,550,573 variants). Verified here (`results/m27/ld_panel_verification.csv`): both hashes equal the
  status note; variant and sample counts of all 22 chromosomes equal the panel manifest; every identifier equals
  chrom:pos:ref:alt of its .bim row; mean r2 on chromosome 22 falls from 0.194 (EUR) / 0.220 (EAS) within 10 kb to
  0.0145 / 0.0142 at 100-200 kb and 0.0021 / 0.0021 at 1-2 Mb (1/n = 0.0020). Cross-check against the Ensembl LD
  endpoint (1000 Genomes phase 3 EUR, haplotype-based r2) on 9 variant pairs: largest absolute difference 0.021
  (`results/m27/ld_panel_ensembl_crosscheck.csv`). The archives were read as streams; 294,005 EUR and 241,899 EAS
  variants at positions stored in the AIS extracts were copied into PLINK subsets (37 MB and 30 MB). Nothing else
  was extracted. No cache part of M0-M24 was extracted. Disk used by this step: 104 MB raw cache, about 1 MB results.
- No new package and no new environment (`requirements_m27.txt` is not needed).

## 4. Results (run of 2026-11-30, `amc_sc.m27.run()`; every p-value is raw / uncorrected)

### 4.1 Outcome allele orientation (no exposure data involved; `results/m27/outcome_allele_orientation.json`)
- GCST008789: 'OR refers to A1' reproduces the risk allele of 19 of 19 associations curated by the GWAS Catalog for
  this study that could be matched by GRCh37 position.
- GCST90179478: on the 101 variants of the pre-stated set (p < 5e-8 in GCST008789 and p < 1e-4 in GCST90179478;
  5 loci), the share of effects with the same sign as in GCST008789 is 0.950 for 'effect allele = seventh column',
  0.762 for 'Alt_Allele' and 0.238 for 'Ref_Allele'. Only the seventh-column convention passes the 90 percent rule
  and is adopted. EFFECT_RA is non-negative in all rows; Wald p from EFFECT_RA / EFFECT_SE agrees with the p_value
  column (median absolute log10 ratio 0.003), so EFFECT_RA is a log odds ratio.
- GCST008789 standard errors: 244,875 rows from |ln OR| / |z|, 10,573 rows predicted from the EAS panel frequency
  (k = 0.0147 for 3 contributing studies, 0.0311 for 2), 425 rows without a usable value.

### 4.2 Scale of the exposures (`results/m27/exposure_scale.csv`)
s = 0.670 for grip strength (GCST90691861): the file's effects are per SD of the pooled phenotype, while the
residual SD after the GWAS covariates (age, sex and their products) is 0.67 of it. By the rule of 1.4 the effects
were divided by 0.670, so 'per SD' means per SD of grip strength after adjustment for age and sex. Lean mass
(0.897), bone density (0.853) and height (0.910) were left unchanged; BMI (1.166) was divided. The MR p-values do not
depend on this scaling. The instruments explain 2.1 percent of the variance of grip strength.

### 4.3 PRIMARY TEST (`results/m27/m27_primary_test.json`)
Instruments: 26,980 genome-wide significant variants -> 23,836 biallelic SNPs -> 20,229 not palindromic -> 15,743
outside the MHC -> 14,889 present in the outcome file -> 14,839 in the EUR panel with matching alleles -> 187
independent instruments (mean F 47.2, minimum 29.9).
Power fixed by the instruments and the outcome sample: smallest odds ratio detectable with 80 percent power is 1.73
(or 0.58); power for an odds ratio of 1.2 is 0.15.

| Estimator | OR of AIS per SD higher grip strength | 95% interval | p |
|---|---|---|---|
| **IVW, multiplicative random effects (primary)** | **0.570** | **0.335 - 0.967** | **0.0372** |
| IVW, fixed effect | 0.570 | 0.372 - 0.872 | 0.0095 |
| MR-Egger slope | 0.141 | 0.020 - 0.985 | 0.050 |
| Weighted median | 0.713 | 0.360 - 1.413 | 0.33 |
| Weighted mode | 1.353 | 0.237 - 7.733 | 0.73 |

Heterogeneity: Cochran Q = 288.2 on 186 d.f., p = 2.3e-06, I2 = 0.35. MR-Egger intercept 0.025 (SE 0.017), p = 0.15;
I2_GX = 0.73, below the 0.9 usually required for MR-Egger, so the slope is unreliable.
Outcome under the pre-stated rule: **supported** (two-sided raw p = 0.037 < 0.05; direction: higher genetically
predicted grip strength, lower AIS risk). The family-corrected outcome is decided by the lead.
This label depends on deviation D2 (outcome allele convention added after the outcome file was opened); under the
literal design text the test is 'not assessable'.

### 4.4 Pre-specified sensitivity analyses of the primary test (`mr_estimates.csv`, class 'sensitivity')
- Clumping at r2 < 0.01: 246 instruments, IVW OR 0.666 (0.423 - 1.050), p = 0.080.
- Distance-only pruning (1 Mb, no LD; labelled, cannot replace the primary): 225 instruments, OR 0.647 (0.406 -
  1.031), p = 0.067.
- Leave-one-out: IVW log OR between -0.614 and -0.483; p between 0.021 and 0.072; 177 of 187 leave-one-out
  estimates have p < 0.05.
- Steiger directionality: summed r2 0.0211 (exposure) versus 0.0213 (outcome); 66 percent of instruments explain more
  variance in the exposure. With 13,865 outcome samples, 187 variants with no effect at all are expected to give a
  summed outcome r2 of 0.0135 by noise alone, so this comparison says little about direction here. Removing the 64
  instruments that fail leaves OR 0.999 (0.597 - 1.670), p = 1.00, with Cochran Q p = 1.00: the filter removed the
  variants with the largest outcome z statistics, which truncates the outcome noise and pulls the estimate to zero.
  The filtered estimate is therefore not evidence against (or for) the primary estimate.

### 4.5 Secondary analyses (uncorrected; `mr_estimates.csv`, `mr_analyses.csv`)
| Analysis | Instruments | IVW OR (95% interval) | p | Weighted median OR, p | Power for OR 1.2 |
|---|---|---|---|---|---|
| S1 lean mass on AIS, European | 651 | 0.820 (0.664 - 1.013) | 0.066 | 0.867, 0.37 | 0.57 |
| S2 bone density on AIS, European | 564 | 0.958 (0.798 - 1.150) | 0.64 | 0.970, 0.84 | 0.67 |
| S3a grip strength on Japanese AIS (cross-ancestry) | 191 | 0.917 (0.677 - 1.243) | 0.58 | 0.918, 0.67 | 0.46 |
| S3b lean mass on Japanese AIS (cross-ancestry) | 636 | 1.078 (0.943 - 1.234) | 0.27 | 1.267, 0.007 | 0.99 |
| S3c bone density on Japanese AIS (cross-ancestry) | 557 | 1.010 (0.907 - 1.124) | 0.86 | 0.972, 0.69 | 1.00 |

- S3a does not reproduce the primary estimate in the larger Japanese study (5,327 cases): the interval 0.68 - 1.24
  excludes the European point estimate 0.57. This comparison is cross-ancestry (see 1.3) and biased toward the null by
  an unknown amount.
- S3b: the weighted median (p = 0.007) and weighted mode (OR 1.71, p = 0.017) point to HIGHER risk with more lean
  mass in the Japanese data, the opposite direction to S1; IVW is null in both. No consistent lean-mass effect.
- S4a reverse direction, European AIS instruments: 3 independent instruments, 'not assessable' (minimum 10).
- S4b reverse, Japanese AIS instruments (EAS panel) on European grip strength, cross-ancestry: 20 instruments, IVW
  -0.005 SD of grip strength per unit log-odds of AIS (SE 0.007), p = 0.47, strong heterogeneity (Q p = 2e-15);
  weighted median -0.014 (p = 0.0025), weighted mode -0.016 (p = 0.0021). Cross-ancestry and heterogeneous; no
  inference.
- S5 East Asian exposures: not assessable (no retrievable summary statistics). S6 colocalisation with fetal eQTL: not
  assessed (no fetal eQTL of a pre-specified tissue is openly retrievable); `src/amc_sc/coloc.py` is verified against
  closed-form values on a SYNTHETIC fixture only.

### 4.6 Exploratory analyses (uncorrected)
- E1 multivariable IVW with the 187 grip-strength instruments (`mvmr_estimates.csv`): grip strength adjusted for
  height and BMI, OR 0.633 (0.293 - 1.368), p = 0.25; height 0.913 (0.569 - 1.463); BMI 0.977 (0.285 - 3.350). The
  point estimate for grip strength barely moves; the interval widens to include 1. Japanese outcome: grip strength
  0.972 (0.632 - 1.495). Conditional instrument strength not computed.
- E2 left-hand grip strength on European AIS: 163 instruments, IVW OR 0.637 (0.379 - 1.069), p = 0.087; weighted
  median 0.843, p = 0.62. Same UK Biobank participants as the primary exposure, so this is a consistency check of the
  instrument set, not an independent replication.

## 5. Reading

- By the rule fixed in advance the primary test is nominally supported: IVW odds ratio 0.57 per SD higher grip
  strength, raw two-sided p = 0.037.
- The result is fragile. (i) The study could only detect odds ratios beyond 0.58 or 1.73 with 80 percent power, so a
  significant estimate had to be about this large; estimates that pass such a filter overstate the true effect.
  (ii) The two estimators that tolerate invalid instruments do not agree with IVW (weighted median OR 0.71, p = 0.33;
  weighted mode OR 1.35, p = 0.73). (iii) Heterogeneity between instruments is strong (Q p = 2e-06), which is the
  signature of pleiotropy; grip strength shares most of its instruments with body size. (iv) The other two
  instrument-selection rules give p = 0.07 - 0.08, and the left hand gives p = 0.09. (v) After adjustment for height
  and BMI the interval includes 1. (vi) The four-times larger Japanese AIS study shows OR 0.92 (0.68 - 1.24) with the
  same kind of instruments, although that comparison crosses ancestries.
- Lean mass and bone density give no consistent evidence in either outcome study.
- What the data do not show: an effect of bone density (European interval 0.80 - 1.15 per SD; this null is
  reasonably tight). For grip strength and lean mass the European intervals are wide and the nulls of the sensitivity
  estimators are not evidence of absence.
- Relation to the project's model: MR tests a monotone, lifelong shift in adult grip strength. It cannot test a
  corridor (risk at both low and high force), fetal muscle force, or asymmetry. A protective direction for higher
  strength would agree with the hypotonic branch only. Research hypothesis; no clinical guidance follows.
- What would make the test decisive: an AIS GWAS of European ancestry with several thousand cases, or a grip-strength
  GWAS of East Asian ancestry (Taiwan Biobank statistics on application; China Kadoorie Biobank grip-strength data
  exist but no GWAS is published in its PheWeb), and fetal muscle or tendon eQTL data for colocalisation.

Prior work found during the probes (not used as input): a published MR of body mass index on AIS used the same two
AIS data sets and reported that only three independent genome-wide significant variants exist in the U.S. data
(PMC10319580); S4a here finds the same number.

## 6. Gate and bundle

- `python scripts/gate.py m27`: 42 tests, 0 failures, 0 errors, 0 skipped (`results/gates/m27.json`). The suite runs
  `amc_sc.m27.run()` twice and compares the SHA-256 of every file under `results/m27/` (identical); one run takes
  about 40 s. Tests on real files check invariants only (instrument rules recomputed from the panel subset, table
  schemas, manifest hashes, design time stamp before every download); none asserts an empirical outcome.
- New files: `src/amc_sc/mr.py` (estimators, harmonisation), `ldpanel.py` (PLINK reader, r2, clumping), `coloc.py`,
  `mr_sources.py` (registry, in-memory download, extracts), `mr_data.py` (loaders, orientation, instrument selection),
  `m27.py` (runner); `scripts/m27_fetch.py`, `m27_build_panel.py`, `m27_ld_crosscheck.py`, `m27_probe_evidence.py`,
  `m27_finalize.py`; `tests/test_m27.py`; `results/m27/**`; `results/gates/m27.json`; `data/processed/m27_*`;
  `data/raw/MANIFEST_m27_entries.json` (44 entries); this file. No existing file was modified except
  `data/raw/MANIFEST.json` and `data/raw/fetch_failures.jsonl` (both through the fetch adapter).
- Raw cache `m27_raw_cache.tar`: the 44 registered files under `data/raw/external/m27/` (104 MB): eight extracts, two
  panel subsets with verification records, probe listings, Catalog and Ensembl answers. Nothing is left out; the
  eight complete upstream files were never stored (URL, bytes, MD5 and SHA-256 in
  `data/processed/m27_files_not_in_raw_cache.csv`). To rebuild the panel subsets the two panel archives (project
  artifacts) are needed; the runner and the tests need only the subsets.
- For later steps: `src/amc_sc/mr.py` and `ldpanel.py` are generic (any exposure / outcome summary statistics, any
  PLINK 1 panel subset); `results/m27/mr_instruments.csv` holds the harmonised instruments of every analysis;
  `results/m27/outcome_allele_orientation.json` records how to read GCST90179478 (effect allele = seventh column) and
  GCST008789 (odds ratio for A1; standard error from OR and P).
