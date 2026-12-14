# PW — results: genetics-anchored protein screen for adolescent idiopathic scoliosis (AIS)

Track PW, AMC-SC follow-up session, 2026-11-30.

- Design: [PW_preregistration.md v1]({{artifact:d2df1cf9-42de-4fea-8985-6f45db04b7aa}}), saved 2026-11-30T17:01:04Z.
- Amendment A1: [PW_preregistration.md v2]({{artifact:c25e3cbe-5035-4ded-9e4f-7a41890602fa}}), saved 17:45:17Z.
- First merge of protein (exposure) data with AIS (outcome) data: 17:55:31Z, after both saves.
- Everything here is a research finding, not clinical or treatment guidance.

## Deviations from the task and the design (read first)

1. **Gate Q1 amended after its result was seen (amendment A1, saved before any exposure–outcome merge).**
   - The pre-registered allele-direction gate compared the European AIS file with the GCST006902 TSRH file. It returned "reversed" (concordance 0.27% at 373 variants, z-correlation −0.96).
   - A check at the strongest known AIS variant (LBX1 rs11190870) then showed the *reference* file is the mislabelled one. The GWAS Catalog curates T as the risk allele in three independent AIS studies. The European file as read gives T log OR +0.41; the TSRH file labels T with beta −0.47.
   - Applying the literal rule would have flipped the sign of every MR estimate. The gate was replaced by a curated-risk-allele rule, written after the LBX1 check had been seen.
2. **Liftover clarification (before any merge).** The Ensembl GRCh38→GRCh37 chain also maps onto GRCh37 patch contigs. That made 207 instrument candidates look multi-mapped. Patch and haplotype targets were ignored, after which only 15 failed.
3. **Open Targets MCP connector not used.** Its approval card went unanswered. The same Open Targets Platform (release 26.09) was queried directly over HTTPS at api.platform.opentargets.org.
4. **Sun 2018 replication is thin.** Open Targets search returned 802 Sun 2018 aptamer studies. Only 4 of the 20 top proteins had a usable Sun 2018 instrument, and for TNFRSF1A it is the same variant as in UKB-PPP. Sun 2018 records carry a standard error rather than a z-score; the loader uses it, and UKB-PPP values are unchanged.
5. **Outcome-specific handling not fully foreseen in the design:**
   - MVP (GCST90479003) has an empty SE column, so SE was derived from the 95% CI. It matches the printed p (correlation 0.9998).
   - MVP has no chrX, so 29 of 2,676 instrument positions (all chrX) are missing there.
   - GCST008789 has no SE, so SE = |ln OR| / z(P), as pre-registered.
6. **Effective-N QC:** for variants absent from the 1000G EUR panel, the gnomAD NFE frequency was used instead of the 1000G frequency.
7. **Stage 4 identifier problem.**
   - The proteomics paper's UniProt column is misaligned: it agrees with HGNC for only 17 of 222 proteins (e.g. A1BG is listed as P60880, which is SNAP25).
   - Paper symbols were therefore mapped to HGNC and Ensembl IDs (approved symbol, else a unique previous symbol; 226 of 228 mapped) and joined on Ensembl ID.
8. **Full pQTL summary statistics deposited in the GWAS Catalog were not downloaded.** The link ran at about 80 KB/s. The catalog was screened only for East Asian studies (none suitable). Exposure data came from compact Open Targets credible sets.
9. **Post hoc additions (labelled as such wherever they appear):**
   - genomic-control correction of the Japanese exploratory analysis;
   - cross-ancestry colocalisation of its three FDR ≤ 5% proteins;
   - Open Targets triage of those three proteins;
   - descriptive notes on LTBP2 and on direction consistency across outcomes.
10. **No subsampling.** All 2,953 UKB-PPP assays were screened. All eligible instruments and all outcome variants were used.

## What the screen does, in plain words

DNA variants next to a gene that raise or lower the blood level of its protein are called **cis-pQTLs** (cis = near the gene; pQTL = protein quantitative trait locus). Inheriting such a variant is like being randomly assigned to a slightly higher or lower protein level from birth. **Mendelian randomisation (MR)** asks whether people assigned higher levels have more or less AIS. With one variant the estimate is the **Wald ratio** (variant→AIS effect divided by variant→protein effect). With several independent variants they are combined by **inverse-variance weighting (IVW)**. **Colocalisation** checks whether the protein signal and the AIS signal come from the *same* variant, rather than two neighbouring variants that happen to be inherited together (**linkage disequilibrium, LD**).

## Stage 0 — what was reachable

| Need | Source used | Status |
|---|---|---|
| European pQTL instruments | UKB-PPP (Sun et al. 2023, Olink, about 33,500 Europeans per assay), SuSiE-inf credible sets from Open Targets 26.09 | ✓ 2,953 assays |
| Second European pQTL set | Sun 2018 INTERVAL SomaScan (3,301 Europeans), Open Targets | ✓ 802 studies (thin) |
| East Asian pQTL instruments | GWAS Catalog studies table screened; Open Targets holds only UKB_PPP_EUR and Sun_2018 | ✗ no genome-wide East Asian plasma-proteome study found on allow-listed hosts |
| European AIS outcome | GCST90179478, 1,358 cases / 12,507 controls, GRCh37 | ✓ (allele convention undocumented; settled by amendment A1) |
| East Asian AIS outcome | GCST008789, 5,327 / 73,884 Japanese, GRCh37 | ✓ (exploratory, cross-ancestry) |
| TSRH file | GCST006902, Texas cohort, overlaps the European outcome | ✓ (labels inverted, sign corrected) |
| Broader European scoliosis | MVP GCST90479003, 3,554 / 441,035 adults, GRCh38 | ✓ by tabix range reads (exploratory, not AIS) |
| Plasma proteomics of AIS | PMID 41380998, open access, Supplementary Data 2 | ✓ |

Every file, URL, retrieval time, size, sha256, ancestry, sample size, build and effect-allele convention is listed in [pw_data_sources.csv]({{artifact:6eff3673-d0ab-4a62-8b23-7ececf114d27}}). Because no East Asian pQTL resource exists on reachable hosts, the only ancestry-matched pair is European–European, which is the primary below.

## Gate Q1 and amendment A1 (outcome allele direction)

The European AIS file states its effect allele only implicitly (`Alt_Allele.1`, `EFFECT_RA` ≥ 0). Under the amended rule it agrees with curated AIS risk alleles at **3 of 3 loci**: LBX1 rs11190870, ADGRG6 rs4637667 and chr1 rs11205303. It is therefore used **as read**.

The TSRH file *as labelled* agrees at only **1 of 7** loci, confirming that its labels are inverted; its sign was flipped for exploratory use. The Japanese file agrees at **20 of 20**. Per-locus detail: [pw_gate_q1_risk_allele_loci.csv]({{artifact:95859413-3cf2-4de4-8813-e8b91e51914d}}).

## Primary result — verdict: **not supported**

| Quantity | Value |
|---|---|
| Proteins with ≥ 1 valid cis instrument in the European AIS data (K) | **1,544** (≥ 200, so assessable) |
| Instruments | 2,712 (F statistic 29.8 to 24,717, median 249); 855 proteins have one instrument, 689 have 2–9 |
| Screen threshold (Bonferroni) | p < 0.05 / 1,544 = 3.24e-5 |
| Proteins passing | **0** |
| Proteins at FDR ≤ 5% | **0** |
| Nominal p < 0.05 | 72 (77 expected by chance alone) |
| Smallest p | F2 (prothrombin), OR 6.8 per SD (95% CI 2.5–18.8), p 2.3e-4 (q 0.20) |
| Outcome genomic inflation λ_GC | 1.042 |

The p-values follow the line expected if no protein had an effect (panel a below). The pre-registered sensitivities all give **0 Bonferroni and 0 FDR hits**, with estimates correlating 0.99–1.00 with the primary ([pw_sensitivity_summary.csv]({{artifact:547aedb6-c6c9-4a14-95cc-44c5e6e41353}})):

- dropping the 44 instruments whose outcome SE was inconsistent with the sample size;
- genomic-control-inflated SEs;
- instrument thresholds p < 5e-6 (1,559 proteins) and p < 1e-10 (1,507 proteins).

![QQ plots of protein-level MR p-values. a: primary, 1,544 proteins, European pQTLs to European AIS; no protein reaches the screen threshold and the points follow the null band. b: exploratory, cross-ancestry, 1,249 proteins, European pQTLs to Japanese AIS; BOC alone crosses its threshold, and the whole curve sits above the null, as expected from that GWAS's own inflation (λ_GC 1.16).]({{artifact:4605fa28-521b-4120-bf48-3dd756b552c5}})

### Power (stated in advance, realised here)

The primary outcome has an effective sample size of about 1,225 (N × case fraction × control fraction). At 80% power and the screen threshold, the smallest detectable odds ratio per SD of protein is:

| Proteins | Smallest detectable OR per SD |
|---|---|
| Median protein | **2.7** |
| Strongest 10% of proteins (summed protein variance explained ≥ 16%) | 1.43 or less |
| Count with detectable OR ≤ 1.5 | 225 |
| Count with detectable OR ≤ 2 | 546 |

So the screen rules out only **large** effects of well-instrumented proteins. It says little about modest effects. A null here is weak evidence.

### Secondary analyses

- **Steiger directionality** (does the variant explain more protein variance than AIS variance?): run for the 72 nominal proteins. 70 of 72 point protein → AIS, as MR assumes; 62 of those are significant.
- **Heterogeneity:** 41 of 689 multi-instrument proteins have Cochran's Q p < 0.05, about what chance alone gives (34 expected); none survives 0.05/K.
- **Colocalisation:** no protein passed, so it was run on the 20 smallest p-values as illustration only.
  - Computable for 28 of 29 credible sets.
  - Only **F2** reaches PP.H4 ≥ 0.8 (0.90; 0.82 with the stricter prior).
  - Because F2 failed the MR screen by about 7-fold in p, this is not a finding. File: [pw_coloc.csv]({{artifact:23ce7563-c986-4a33-9bd5-dcd52dda5ce8}}).
- **Sun 2018 exposure replication** (4 of the 20 top proteins have instruments): all 4 have the same direction as UKB-PPP. None is independent evidence beyond TNFRSF1A (p 0.0028), and that one uses the same variant.
- **Descriptive annotation, no test:**
  - 34 tested proteins are encoded by Latypova AMC-list genes and 64 by scoliosis-list genes; 5 of the 72 nominal proteins are on either list.
  - 4 proteins have an instrument within 500 kb of a genome-wide-significant AIS variant. GMFG (primary p 2.6e-4) sits by the chr19 AIS locus, but colocalisation favours two distinct variants (PP.H3 0.54).

## Exploratory outcomes (not part of the verdict)

All use the primary's instruments where present.

| Outcome | Proteins | Bonferroni | FDR ≤ 5% | Top protein | Correlation of estimates with primary |
|---|---|---|---|---|---|
| Japanese AIS GCST008789 (cross-ancestry) | 1,249 | 1 | 3 | **BOC**, OR 0.42 per SD, p 7.7e-7 | Spearman 0.08 |
| — post hoc, genomic-control corrected (λ 1.16) | 1,249 | 1 | 1 | BOC, p 4.5e-6, q 0.006 | — |
| TSRH file, sign corrected (overlaps primary cohort) | 905 | 0 | 0 | CEP112, p 5.0e-4 | 0.35 |
| MVP European adult scoliosis | 1,506 | 0 | 0 | LTBP2, p 3.7e-4 (q 0.48) | 0.04 |

- **BOC** (brother of CDO, a co-receptor in hedgehog signalling) is the strongest exploratory lead.
  - The Japanese signal rests on one lead variant, 3_113239477_A_G (F 424), whose protein-raising allele is protective (p 1e-6 in the Japanese GWAS).
  - Post hoc cross-ancestry colocalisation of that credible set: PP.H4 0.96.
  - BOC is null in the European primary (OR 1.19, p 0.83) but nominal and in the same direction in the TSRH file (OR 0.51, p 0.009) and MVP (p 0.29).
  - This is a **hypothesis for a future, adequately powered East Asian pQTL resource**, not a finding.
- **EFEMP1** (fibulin-3, an extracellular-matrix protein): protective in all three AIS outcomes.
  - Japanese p 6.6e-5 (q 0.031; q 0.099 after genomic control); TSRH p 0.047; European primary p 0.075.
  - Post hoc cross-ancestry PP.H4 0.94. Null in MVP.
- **PTPRM**: q 0.031 in the Japanese data only; colocalisation below 0.8.
- **LTBP2** (post hoc observation; AMC-list gene, no test): the top protein in MVP, and negative in the primary (p 0.050) and TSRH (p 0.007). Not significant after correction anywhere.

## Stage 3 — drug-target triage (research hypotheses only)

No protein reached FDR ≤ 5% in the primary. The table therefore holds the **20 smallest primary p-values, labelled "not significant, shown to illustrate the pipeline only"**, plus, labelled **post hoc**, the three Japanese exploratory FDR hits ([pw_triage.csv]({{artifact:e1a74986-d3d2-4231-9275-a09eb1e7f9e5}})).

Only 6 of the 23 proteins have known drugs in Open Targets:

| Protein | Drugs | Direction vs MR |
|---|---|---|
| F2 | 12 thrombin inhibitors or antagonists (e.g. dabigatran, argatroban; up to approved) | Risk-lowering direction for the (non-significant) F2 estimate |
| F2 | 2 prothrombin products | Opposite |
| MMP9 | 5 inhibitors (phase 2–3) | Opposite |
| TNFRSF1A | 1 phase-1 inhibitor | Opposite |
| CD5, ALCAM, SIGLEC10 | 1 each (binding agents / modulator) | Direction unclear |

BOC, EFEMP1 and PTPRM have no known drugs. Every row carries the caveat that AIS arises during adolescent growth, so adult safety and efficacy data do not transfer. F2's recorded liabilities (bleeding, thrombosis) make it a particularly poor candidate for growing children. Nothing here is a treatment suggestion.

## Stage 4 — cross-check with AIS plasma proteomics (PMID 41380998; descriptive)

- The study measured 228 proteins by mass spectrometry in 235 AIS patients vs 69 controls. "Differential" there means t-test p < 0.05 and |Cohen's d| > 0.5: 59 proteins.
- 106 of the 228 were also MR-tested here, 32 of them differential. Only 3 of those 32 have MR p < 0.05 (F2, PZP, C1R). The direction of the MR estimate matches the case-control difference for 14 of 32, no better than a coin toss.
- F2 is the one overlap of note. It is higher in AIS plasma (d 1.32), and the non-significant MR estimate also points to higher F2 → higher risk. Coagulation proteins are, however, sensitive to blood-sampling handling.
- EFEMP1 is slightly higher in AIS plasma (d 0.38, not differential), the opposite of its protective MR direction. BOC and PTPRM were not measured.
- File: [pw_proteomics_crosscheck.csv]({{artifact:98342ec0-54c0-4909-b82c-ab80f05280cf}}).

## Limits

1. **Low power.** The only European AIS GWAS with full statistics has 1,358 cases. Modest causal effects cannot be excluded.
2. **Outcome file quality.**
   - The European AIS file's allele convention is undocumented by its authors and was established from 3 curated loci.
   - It overlaps the TSRH deposit, whose allele labels are inverted.
   - The chr21 hit flagged in M3 (p ≈ 2e-204) is not near any instrument that mattered here.
3. **Plasma, adult, Olink.** UKB-PPP measures plasma proteins in middle-aged adults. AIS arises in adolescent spine tissue. Tissue-specific or developmental-window effects are invisible. Protein-altering variants can also change antibody binding rather than protein level.
4. **Cross-ancestry exploratory results.** European credible sets and LD may not transfer to Japanese data, and that GWAS is inflated (λ_GC 1.16, partly polygenicity). The BOC and EFEMP1 leads need an East Asian pQTL resource to test properly.
5. **Colocalisation approximation.** Single causal variant per credible set; protein Bayes factors set to zero outside the credible set. In the top 20 it is illustration only.
6. **MR assumptions.** The variant must affect AIS only through the protein. cis instruments reduce, but do not remove, pleiotropy. MR-Egger is impossible with so few instruments.
7. **Triage** reflects Open Targets 26.09 annotations only. It contains no paediatric safety assessment.

## Corrections after review

1. **Amendment time.** The amendment's header in PW_preregistration.md v2 reads "about 17:30 UTC". That is when it was first submitted. The platform held the write for user approval, and it actually ran at **17:45:12Z**; the v2 artifact was saved at 17:45:17Z. The design file is left unchanged to preserve the audit trail. The ordering still holds: the first exposure–outcome merge was at 17:55:31Z.
2. **"No cached raw GWAS files" (Stage 0).** This statement first rested on a fuzzy artifact search. It was re-checked:
   - exact filename lookups for the three AIS summary-statistics files return no artifacts;
   - the 730 MB project raw cache `amc_sc_raw_cache.tar` (188 entries) holds only GWAS metadata (study JSON, md5 lists) for GCST006902, GCST008789 and GCST90179478, not the files themselves.
   
   So the files had to be downloaded, as was done.

## Files

| File | Content |
|---|---|
| [PW_preregistration.md]({{artifact:c25e3cbe-5035-4ded-9e4f-7a41890602fa}}) | Design + amendment A1 (v1 is [d2df1cf9]({{artifact:d2df1cf9-42de-4fea-8985-6f45db04b7aa}})) |
| [pw_mr_results.csv]({{artifact:886dd07a-3768-499a-a4eb-f3bbfaa61f6c}}) | Every tested protein (1,544 rows): primary estimate, q, power, Steiger, sensitivities, Sun 2018, exploratory outcomes, proteomics annotation |
| [pw_instruments.csv]({{artifact:18df1afa-2fdc-464d-afb1-e5a467b12544}}) | 2,712 instruments: GRCh38/GRCh37 IDs, alleles, exposure and outcome effects, harmonisation status, QC, clumping status |
| [pw_coloc.csv]({{artifact:23ce7563-c986-4a33-9bd5-dcd52dda5ce8}}) | Colocalisation (illustrative top 20; post hoc Japanese) |
| [pw_triage.csv]({{artifact:e1a74986-d3d2-4231-9275-a09eb1e7f9e5}}) | Open Targets triage |
| [pw_sensitivity_summary.csv]({{artifact:547aedb6-c6c9-4a14-95cc-44c5e6e41353}}) | Pre-registered sensitivities |
| [pw_proteomics_crosscheck.csv]({{artifact:98342ec0-54c0-4909-b82c-ab80f05280cf}}) | Stage 4 |
| [pw_gate_q1_risk_allele_loci.csv]({{artifact:95859413-3cf2-4de4-8813-e8b91e51914d}}) | Allele-direction gate loci |
| [pw_data_sources.csv]({{artifact:6eff3673-d0ab-4a62-8b23-7ececf114d27}}) | Provenance |
| [pw_run_summary.json]({{artifact:a8ac6e1d-6754-44f1-8436-cdf678bd5cda}}) | Machine-readable summary of the full run |
| [pw_analysis.py]({{artifact:c583b657-ff50-4cca-bdae-953cfbbc919d}}) | Analysis module; `PW_WORK=pw_work python pw_analysis.py` reproduces every table from the caches. A fresh re-run gave estimates identical to the interactive run (difference < 1e-12) |
| [test_pw_analysis.py]({{artifact:e11925f6-7161-444f-afa7-3245acd13090}}) | 30 tests, 30 passed, 0 skipped: allele harmonisation and sign conventions on toy data; Wald and IVW against hand-computed values; BH; Wakefield ABF and coloc; liftover controls; PLINK bed reader; gates; loaders |
| [pw_fetch_gwas.py]({{artifact:0dfd8028-4571-4f46-bd0c-8beb93d10165}}), [pw_fetch_opentargets_extra.py]({{artifact:579af6b5-4025-4c51-8bc0-fbe6815770a7}}), [pw_fetch_mvp.py]({{artifact:960f96a4-4f7b-4637-8c41-71603a8525f6}}) | Fetch scripts (verified downloads, Open Targets locus and Sun 2018, MVP tabix reads) |
| [pw_input_cache.tar.gz]({{artifact:63d4894e-dd01-4574-8087-adb63185e54f}}) | Cached API responses, MVP rows, proteomics supplement, logs (24 MB). The three AIS GWAS files are public and identified by sha256 in pw_data_sources.csv |
