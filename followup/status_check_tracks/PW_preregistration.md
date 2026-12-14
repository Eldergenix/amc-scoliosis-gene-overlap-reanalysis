# PW — pre-registration: genetics-anchored protein screen for adolescent idiopathic scoliosis (AIS)

Track PW, AMC-SC follow-up session. Written 2026-11-30 (UTC), before any exposure table was harmonised with, or merged with, any outcome table, and before any Mendelian randomisation (MR) estimate was computed. Saved as an artifact at the time stamped in the artifact record.

## Plain-language idea

Some common DNA variants near a gene raise or lower the blood level of the protein that the gene encodes. These are called cis-protein quantitative trait loci (cis-pQTLs). Variants are assigned at conception, so comparing AIS risk between carriers of protein-raising and protein-lowering alleles works like a natural experiment. This is Mendelian randomisation (MR). If genetically higher levels of a protein go with more (or less) AIS, that protein becomes a candidate causal factor, biomarker or drug target, and the direction of the effect is known. Everything in this track is a research hypothesis, not clinical guidance.

## What was already seen before this design was written (full disclosure)

1. **GWAS Catalog metadata (REST v2, retrieved 2026-11-30)** for every study mapped to "adolescent idiopathic scoliosis" (MONDO_0005488) or "scoliosis". The AIS studies with full summary statistics are:
   - GCST008789: 5,327 Japanese cases and 73,884 controls, East Asian, PMID 31417091.
   - GCST008788: the female-only subset of GCST008789.
   - GCST006902: meta-analysis of 2,295 East Asian cases + 11,084 controls and 1,503 European cases + 18,594 controls, PMID 30395268. Its deposited file is named `Genomewide_Summmary_Stats_TSRH.tsv.valid.gz`, i.e. it is probably only the Texas Scottish Rite Hospital (TSRH) cohort.
   - GCST90179478: 1,358 European cases and 12,507 controls, U.S., PMID 38277211, GRCh37, not harmonised by the Catalog.
   
   Broader (mostly adult) scoliosis outcomes with full statistics: MVP PheCode 737.3 European GCST90479003 (3,554 / 441,035, GRCh38, harmonised and tabix-indexed); UK Biobank WGS ICD10 M41 GCST90474059 (4,539 / 453,901); UK Biobank exome GCST90080472.
2. **Outcome files: column headers only**, read from the first 64 kB of each file. For GCST90179478 I also read the allele-column structure and the sign of `EFFECT_RA` in the first 300,000 rows (a partial download). I looked at no association result of any named variant or locus apart from the first printed row.
   - Columns: `variant_id` (rsID), `p_value`, `chromosome`, `base_pair_location`, `Ref_Allele`, `Alt_Allele`, `Alt_Allele.1`, `EFFECT_RA`, `EFFECT_SE`.
   - `Alt_Allele.1` equals `Ref_Allele` in 50.0% of rows and `Alt_Allele` in the other 50.0%.
   - `EFFECT_RA` is > 0 in 99.4% of rows and exactly 0 in 0.6%.
   - p computed from `EFFECT_RA`/`EFFECT_SE` matches the printed p (correlation of log10 p 0.999).
   - Reading: `Alt_Allele.1` is the risk allele and `EFFECT_RA` its log odds ratio. The authors' readme (`ReadMe_SRH.AK.Oct-26-2022.txt`) is not deposited. This reading must pass gate Q1 below.
   - GCST008789 is PLINK meta-analysis output (CHR, BP, SNP, A1, A2, N, P, P(R), OR, OR(R), Q, I) with no SE column.
3. **Project memory (earlier milestone M3).** M3 used GCST008789, GCST90179478 and GCST006902 for gene-level (not LD-aware) gene-set tests. It recorded the following:
   - The LBX1 locus is genome-wide significant in GCST90179478.
   - GCST90179478's top hit chr21:38524887 has p = 2.39e-204 with 1,358 cases, which is implausibly strong.
   - No protein-level or MR result has been computed in this project.
4. **Exposure side (Open Targets Platform 26.09 GraphQL API, retrieved 2026-11-30)**, exposure-only processing:
   - All 2,953 UKB-PPP European-discovery pQTL studies (Olink; 32,137 SuSiE-inf credible sets). The 802 Sun 2018 INTERVAL aptamer studies are enumerated but not yet fetched.
   - Counts after the instrument rules below, before any outcome contact: 1,749 genes (1,760 assays) have at least one eligible cis lead variant (7,826 credible sets).
   - Variance in protein level explained by each protein's strongest eligible instrument: median 0.41%, 25th percentile 0.10%, 75th percentile 1.8%, 90th percentile 6.2%.
   - Effect-allele check on three textbook cis-pQTLs: the beta refers to the alternate allele of the GRCh38 variant ID. IL6R rs2228145 C: +1.12 (Sun 2018). PCSK9 rs11591147 T: −0.22 (UKB-PPP). SERPINA1 rs28929474 T: −0.10 (UKB-PPP). All three match the known directions.
   - UKB-PPP credible sets carry beta and z but a null standard error, so SE = |beta / z|.
   - Open Targets holds GCST008789 only as 14 PICS credible sets from reported top hits (`hasSumstats` false), so it has no precomputed AIS–protein colocalisation.
5. **GWAS Catalog studies table (release "latest", 247,699 rows)** screened for East Asian protein-QTL studies. None with genome-wide plasma-proteome coverage was found; the only East Asian protein-biomarker sets are small panels (for example, a pregnancy biomarker study with about 141 traits).
6. **Literature context (project memory, not re-verified):** a cytokine-limited MR for scoliosis and AIS case-control plasma proteomics exist (e.g. PMID 41380998). I have seen no MR result of UKB-PPP proteins on AIS.

## Primary exposure–outcome pair (one)

- **Exposure:** UKB-PPP European-discovery plasma pQTLs (Sun et al. 2023; Olink Explore 3072; about 33,000 Europeans per assay), as fine-mapped by the Open Targets Platform release 26.09 (SuSiE-inf credible sets, GRCh38). Effect = beta of the alternate allele in SD units of the protein level. SE = |beta / z|.
- **Outcome:** GCST90179478, AIS, 1,358 European-ancestry cases and 12,507 controls (U.S.), GRCh37. Effect allele = `Alt_Allele.1`, effect = `EFFECT_RA` (log odds ratio), SE = `EFFECT_SE`; this is conditional on gate Q1.
- **Ancestry:** European on both sides. No participant overlap is expected (UK Biobank vs a U.S. AIS cohort).
- If gate Q1 fails, the primary is **not assessable**. The East Asian outcome may then be run only as clearly labelled exploratory cross-ancestry analysis.

### Gate Q1 — outcome effect-allele convention (outcome-only, no exposure data)

This gate is computed before any merge with exposure data.

1. Compare GCST90179478 with the GCST006902 TSRH file (standard `effect_allele`/`beta` columns, GRCh37), matching on GRCh37 chrom:pos and the unordered allele pair.
2. Use variants with p < 1e-5 in GCST006902 that are not strand-ambiguous.
3. Compute the fraction with concordant effect direction under the reading "effect allele = `Alt_Allele.1`".
4. Adopt the reading if concordance is ≥ 90% with ≥ 20 such variants.
5. If concordance is ≤ 10% under this reading, adopt the opposite convention, the deposited allele being then the other allele, and report the reversal.
6. Anything in between makes the primary not assessable.
7. Also reported: Pearson correlation of z-scores at these variants, which indicates the degree of sample overlap between the two deposits.

### Outcome QC (descriptive, pre-specified; does not change the primary)

- Genomic inflation λ_GC = median(z²) / 0.4549 over all outcome variants.
- Effective-N consistency per variant: SE·sqrt(2f(1−f)·N·φ(1−φ)), with f the 1000G EUR allele frequency and φ the case fraction; it should be about 1. Instruments whose outcome SE ratio is < 0.5 or > 2 are flagged.
- Sensitivity 1: the primary is re-run after excluding flagged instruments.
- Sensitivity 2: the primary is re-run with outcome SEs multiplied by sqrt(λ_GC) if λ_GC > 1.

## Instrument rules (exposure)

1. **Protein unit = the Ensembl gene** of the assay's Open Targets target. If more than one assay maps to a gene, keep the assay whose strongest eligible instrument has the largest |z| (an exposure-only rule).
2. **cis:** the lead variant lies on the gene's chromosome, within 1 Mb of the gene body. Coordinates are GRCh38 Ensembl start/end from Open Targets, so start − 1 Mb ≤ position ≤ end + 1 Mb. Open Targets' own cis/trans flag is not used.
3. Lead-variant p < 5e-8 and F = z² > 10.
4. **Extended MHC excluded:** GRCh38 chr6:25,000,000–34,000,000, for either the variant or the gene.
5. **Biallelic SNVs only.** Indels are excluded because the LD panel holds SNPs only.
6. **Minor allele frequency ≥ 0.01** in gnomAD non-Finnish Europeans (Open Targets `nfe_adj`).
7. **Palindromic SNVs** (A/T, C/G) are dropped if MAF > 0.42. If MAF ≤ 0.42 they are kept only for outcomes that report an effect-allele frequency, aligned by frequency and dropped if the frequency is inconsistent. GCST90179478 and GCST008789 report no frequency, so for them all palindromic SNVs are dropped.
8. **Build:** exposure variants are lifted GRCh38 → GRCh37 with the Ensembl chain file `GRCh38_to_GRCh37.chain.gz` (pyliftover). Variants that fail to lift, lift to another chromosome, or lift to several positions are dropped. On a minus-strand lift the alleles are complemented.
9. **Match to outcome:** GRCh37 chrom:pos plus the identical unordered allele pair. A complement match is accepted for non-palindromic SNVs and counted. No proxies.
10. **Independence:** within a protein, candidates present in the outcome are ordered by |z| (descending). A candidate is accepted if it is the first. Otherwise it is accepted only if it and every already-accepted instrument are in the 1000G Phase 3 v5b EUR panel (503 samples; all-heterozygous variants removed) and its r² < 0.01 with each of them. r² is computed from panel genotypes with plink2 (or numpy on the same genotypes).

## MR estimation

- **One instrument:** Wald ratio β = β_Y/β_X, SE = SE_Y/|β_X| (first-order).
- **≥ 2 instruments:** inverse-variance-weighted (IVW) estimate β = Σ(β_X β_Y SE_Y⁻²) / Σ(β_X² SE_Y⁻²), with fixed-effect SE = (Σ β_X² SE_Y⁻²)^−½. Multiplicative random effects are used: SE × max(1, sqrt(Q/(k−1))), where Q is Cochran's heterogeneity statistic.
- Two-sided p from the normal distribution.
- Units: log odds of AIS per 1-SD genetically higher protein level. The OR is reported as exp(β).

## PRIMARY TEST (one, screen level)

- K = number of proteins with at least one valid instrument present in GCST90179478.
- **If K < 200, or gate Q1 fails: not assessable.**
- Bonferroni threshold α = 0.05 / K.
- **Verdict:**
  - **supported** — at least one protein has MR p < α AND colocalisation PP.H4 ≥ 0.8 for at least one of its instrument credible sets.
  - **MR signal without colocalisation check** — at least one protein has p < α, none has PP.H4 ≥ 0.8, and colocalisation could not be computed for at least one passing protein.
  - **not supported (MR signal failed colocalisation)** — every protein with p < α has computable colocalisation with PP.H4 < 0.8.
  - **not supported** — no protein has p < α.

### Smallest detectable effect (stated in advance)

- Primary outcome effective sample size: N·φ·(1−φ) = 13,865 × 0.0979 × 0.9021 = 1,225.
- SE(MR) ≈ 1/sqrt(1,225 · R²_X), where R²_X is the protein variance explained by the instruments.
- At 80% power and α = 0.05/1,749 (the largest possible K), the smallest detectable OR per SD of protein is:

| R²_X | smallest detectable OR per SD |
|---|---|
| 0.10% | 94 |
| 0.41% (median strongest instrument) | 9.4 |
| 1.8% (75th percentile) | 2.9 |
| 6.2% (90th percentile) | 1.8 |
| 15% | 1.45 |

- For comparison at R² = 6.2%: GCST008789 (effective N 4,969) detects OR 1.33; MVP GCST90479003 (3,526) detects 1.40.
- **The primary screen can detect only large effects of proteins with strong instruments.** A null result does not exclude modest causal effects.
- Table: `pw_power_table_prereg.csv` (saved with this design).

## Colocalisation (pre-specified)

The question is whether the protein and AIS share one causal variant in the instrument's region, rather than two nearby variants in LD.

- **Protein side:** the instrument's SuSiE-inf credible set from Open Targets (`locus`: per-variant posterior probability and log Bayes factor). Variants are lifted to GRCh37.
- **Outcome side:** all GCST90179478 variants inside the credible set's locus window (Open Targets `locusStart`–`locusEnd`, endpoints lifted to GRCh37). Wakefield approximate Bayes factors are computed with prior SD 0.2 on the log-OR scale.
- **Model:** single-causal-variant coloc with protein Bayes factors set to zero outside the credible set. The five hypotheses are H0 = 1, H1 = p1·S1, H2 = p2·S2, H3 = p1·p2·(S1·S2 − S12), H4 = p12·S12. Here S1 = Σ BF1, S2 = Σ BF2 and S12 = Σ BF1·BF2, all computed in log space.
- **Priors:** p1 = p2 = 1e-4, p12 = 1e-5 (coloc defaults). PP.H4 with p12 = 5e-6 is also reported as sensitivity.
- **Computable** only if credible-set variants present in the outcome carry ≥ 80% of the set's posterior mass and the window holds ≥ 50 outcome variants. Otherwise "not computable".
- Applied to every protein with p < α or FDR ≤ 5%. If there are none, it is applied to the 20 smallest p-values, as illustration only.

## Secondary analyses (all pre-specified; none changes the primary verdict)

1. **S1 — FDR list:** Benjamini–Hochberg q ≤ 0.05 across the K primary proteins.
2. **S2 — Steiger directionality:** run for proteins with p < 0.05.
   - r²_X = Σ z²/(z² + N − 2).
   - r²_Y on the liability scale from the log OR, with AIS prevalence 0.025 and the effect-allele frequency from 1000G EUR (TwoSampleMR `get_r_from_lor` formula).
   - The direction is "correct" if r²_X > r²_Y. A Fisher-z test p is reported.
3. **S3 — instrument threshold sensitivity:** the lead p threshold is set to 5e-6 and to 1e-10, all else unchanged. Reported: K, number with p < 0.05/K, and the Spearman correlation of the estimates with the primary.
4. **S4 — QC sensitivities:** the two outcome QC sensitivities above, plus Cochran's Q for proteins with ≥ 2 instruments. MR-Egger is not run (too few cis instruments).
5. **S5 — exposure replication (exploratory):** Sun 2018 INTERVAL SomaScan pQTLs (Open Targets / eQTL Catalogue processing, European), same rules, same outcome. Run for proteins with p < 0.05/K, FDR ≤ 5%, or (if none) the 20 smallest p.
6. **S6 — other outcomes (exploratory, labelled):** run with the primary's instruments where present.
   - (a) GCST008789, Japanese AIS. This is **cross-ancestry** (European instruments, East Asian outcome). SE = |ln OR| / z(P).
   - (b) GCST006902 TSRH file. Probably overlaps the primary outcome cohort, so it is not independent.
   - (c) GCST90479003, MVP European "kyphoscoliosis and scoliosis" (mostly adult, not AIS). Retrieved by tabix range reads if feasible on this link; harmonised GRCh38 file, matched on GRCh38 chrom:pos:alleles.
   - UK Biobank outcomes (GCST90474059, GCST90080472) are **not used**: their participants overlap the UKB-PPP exposure sample, and GCST90474059 is 3.6 GB.
7. **S7 — descriptive annotation only (no test):** whether the gene is on the Latypova AMC list or scoliosis list (joined by Ensembl / HGNC ID from the project kit), and whether it lies within 500 kb of a genome-wide-significant AIS variant in the outcome.
   - No test relating MR results to list membership, list partition or fetal cell-type specificity scores will be run.

## Stage 3 — drug-target triage (research hypotheses only)

- **Proteins triaged:** those with FDR ≤ 5% in the primary. If none, the 20 smallest p-values, labelled "not significant, shown to illustrate the pipeline only".
- **Source:** Open Targets Platform 26.09, by Ensembl ID. For each protein, recorded:
  - known drugs and their mechanism (action type);
  - highest clinical phase;
  - small-molecule and antibody tractability buckets;
  - target safety liabilities.
- **Direction match:**
  - If MR β > 0 (higher protein, higher AIS risk), risk-lowering actions are inhibitor, antagonist, blocker, negative modulator, degrader, inverse agonist and antisense / RNAi.
  - If β < 0, they are agonist, activator, positive modulator, opener and protein replacement.
  - Drugs with other action types are "unclear".
- **Caveats on every row:** AIS arises during adolescent growth, so adult safety data do not transfer, and the rows are not treatment suggestions.

## Stage 4 — exploratory cross-check

- Only if the tables are retrievable as open access from Europe PMC: do the top or passing proteins appear among proteins reported as differing in AIS case-control plasma proteomics (PMID 41380998)?
- Matching by gene symbol to the reported proteins, then checking the UniProt / Ensembl ID where the paper provides it.
- Descriptive only.

## Rules kept

- No use of any `partition` column.
- No contrast between the intersection and the AMC-only genes.
- No use of fetal cell-type specificity scores.
- Joins on GRCh37/GRCh38 chrom:pos:alleles and Ensembl IDs, never on symbols alone.
- No tuning toward a target. Unmet gates are reported as unmet.
- Random seed 20261130 for any resampling.

---

## Amendment A1 (written 2026-11-30, about 17:30 UTC)

This amendment was written before any exposure–outcome merge and before any MR estimate. It replaces Q1 steps 4–6 and is reported as a deviation.

**What happened**

1. Gate Q1 ran as specified at 373 variants (p < 1e-5 in the GCST006902 TSRH file). Direction concordance under "effect allele = `Alt_Allele.1`" was 0.0027, and the z-score correlation was −0.96. The literal rule therefore returns `pass_reversed`.
2. *After* seeing this I checked the strongest known AIS variant, LBX1 rs11190870 (outcome-only, no exposure data):
   - The GWAS Catalog curated risk allele is **T** in three independent AIS studies: GCST008789 (OR 1.52), GCST008788 (OR 1.49) and GCST003052 (OR 1.61), retrieved from the Catalog REST v2 `/associations?rs_id=rs11190870`.
   - GCST90179478 read as designed (effect allele `Alt_Allele.1` = T) gives T a log OR of +0.412, i.e. OR 1.51: **consistent**.
   - The GCST006902 TSRH file labels T as `effect_allele` with beta −0.467, i.e. **inverted** relative to the curated risk allele.
3. The gate's premise was that the TSRH file's allele labels are correct. That premise fails. Following the literal rule would invert the sign of every MR estimate.

**Amended rule (replaces Q1 steps 4–6)**

The convention of GCST90179478 is decided by direction agreement with **curated GWAS Catalog AIS risk alleles**, as follows.

- Sources: all associations of GWAS Catalog studies mapped to adolescent idiopathic scoliosis (MONDO_0005488) or scoliosis, with a stated risk allele (not "?") and an OR. Studies GCST90179478 and GCST006902 are excluded.
- Variants qualify if they are present in GCST90179478 with p < 1e-3. They are matched on GRCh37 position (Catalog GRCh38 locations lifted with the Ensembl chain) and on allele: the risk allele must be one of the outcome's two alleles, and the pair must be non-palindromic.
- One variant per 500 kb: the most significant in GCST90179478.
- Decision:
  - adopt **as read** if ≥ 80% of loci agree (with ≥ 3 loci);
  - adopt **reversed** if ≤ 20% agree;
  - otherwise the primary is **not assessable**.
- The same check is reported for the TSRH file. If it confirms that file's inversion, the sign of the TSRH file is flipped for the exploratory analysis S6b, stated as a correction.
- What I had seen when writing this rule: the LBX1 check above and the Q1 gate numbers. I had seen no other per-locus result.
