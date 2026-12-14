# evA pre-registration — Evo 2 scoring of AIS-associated variants at the four shared loci

**Track prefix:** evA_ · **Project:** AMC-SC MechanoGenomics (follow-up to M9)
**Design written and frozen: 2026-11-30T17:21:30Z (UTC).** This file is saved as an artifact before any Evo 2 request is
sent, before any control variant is selected, and before any score is joined to case/control status.

## 0. What had been seen when this was written

- M0–M24 results, including M9 (ENCODE-rE2G links: 1 of 393 AMC genes linked, adjusted Firth OR 1.42, 95% CI
  0.28–7.15, p = 0.688) and M3 (genes at genome-wide-significant AIS loci).
- GWAS summary statistics of GCST008789 (downloaded 2026-11-30 from the GWAS Catalog FTP, publisher MD5
  31c702165df7e29ba49923f8a30febeb verified) and the 1000 Genomes Phase 3 v5b EAS panel, used **only** to build
  the case sets below (GWAS p-values and panel LD). Case counts per locus (table 2) were seen.
- Published Evo 2 benchmark numbers used for the plausible effect size (section 4).
- **No Evo 2 request has been sent in this track. No control variant has been selected. No sequence score
  exists.**

## 1. Question and an important restriction found while designing

Allelic-series hypothesis: rare coding variants in a gene give AMC; common regulatory variants at the same locus
give adolescent idiopathic scoliosis (AIS). Prediction: AIS-associated variants at the shared loci are more
sequence-functional (larger Evo 2 |Δ log-likelihood|) than matched non-associated variants.

**Restriction (checked against the authoritative partition `harmonized_gene_sets.parquet`, by HGNC ID):** of the
four genes, only **ADGRG6** (HGNC:13841) is an AMC gene (`in_A` = True, partition `amc_sc_intersection`).
**BNC2 (HGNC:30988), LBX1 (HGNC:16960) and CDH13 (HGNC:1753) are on the Latypova scoliosis list only**
(partition `scoliosis_only`, `in_A` = False). For three of the four loci the "AMC" half of the allelic series is
therefore not defined by the project's own lists, and the scoliosis-list membership of these genes may itself
derive from AIS GWAS (M9 caveat b: circular). The primary is kept on the four loci because the task specifies
them, but any result could speak to an AMC/AIS allelic series only through ADGRG6.

## 2. Data and ancestry match (from each study's own metadata, GWAS Catalog API v2 record)

| Study | Role | Ancestry in the study's metadata | LD panel used |
|---|---|---|---|
| GCST008789 (PMID 31417091) | primary | 5,327 Japanese-ancestry cases, 73,884 Japanese-ancestry controls; discovery ancestry "East Asian" | 1000G Phase 3 v5b **EAS** (504 samples, all five EAS populations; not Japanese-only) |
| GCST90179478 (PMID 38277211) | context only (S5) | 1,358 European-ancestry cases, 12,507 controls (U.S.) | EUR would match; not used to define cases |
| GCST006902 (PMID 30395268) | context only (S5) | trans-ancestry meta-analysis: East Asian + European discovery | no single panel matches; not used to define cases |

GRCh37 throughout. Panel joined to GWAS by position and unordered allele pair (v5b has no rsIDs). Panel variants
at which every non-missing sample is heterozygous, or with zero genotype variance, are dropped (known defect).
Reference: Ensembl GRCh37 soft-masked chromosome FASTA (`dna_sm`, from `ftp.ensembl.org/pub/grch37/current`); sequence sent to Evo 2 is upper-cased. TSS: every transcript of `protein_coding` genes in
Ensembl GRCh37.87 GTF.

**Case sets (built before this file; file `evA_primary_case_variants.csv`, sha256 6e211f96aaca737aa7cebd5a7a8b40dd42a43db561bea49c66b018d1ebf26dbc).**
Lead = smallest-p GCST008789 variant within ±500 kb of the M9 lead that is present in the EAS panel and not
defective (all four M9 leads are in the panel). Cases = panel-matched variants within ±500 kb of the lead with
GCST008789 p < 5e-8 **and** EAS r² ≥ 0.8 with the lead (lead included).

| Locus | GWS variants in ±500 kb | of which in panel | defective dropped | lead (EAS panel ID) | lead p | cases (r² ≥ 0.8) | GWS but r² < 0.8 |
|---|---|---|---|---|---|---|---|
| ADGRG6 | 115 | 109 | 0 | 6:142653898:A:G | 3.51e-20 | 38 | 71 |
| BNC2 | 69 | 60 | 0 | 9:16690612:G:C | 2.19e-17 | 28 | 32 |
| LBX1 | 113 | 105 | 0 | 10:102979207:T:C | 2.01e-82 | 1 | 104 |
| CDH13 | 34 | 30 | 0 | 16:82894817:G:A | 8.69e-09 | 29 | 1 |

Total: 96 case variants at 4 loci (m = ADGRG6 38, BNC2 28, LBX1 1, CDH13 29).

## 3. PRIMARY test (one) — fully specified

- **Outcome / grouping:** case (AIS-associated, section 2) vs matched control variant.
- **Predictor (variant effect score):** for each variant, an 8,192-bp GRCh37 window [pos−4096, pos+4095] (variant
  at 0-based index 4096; ≥ 4,095 bp from either edge). Four Evo 2 40B forward passes (`arc/evo2-40b/forward`,
  `output_layers: ["unembed"]`): reference and alternate window on the + strand, and the reverse complement of
  each (variant at index 4095). Per pass, mean log-likelihood = mean over positions i = 1..8191 of
  log softmax(logits[i−1])[x_i] over the full 512-symbol vocabulary (the evo2 reference scoring convention).
  Δ+ = meanLL(alt) − meanLL(ref) on +; Δ− likewise on −; **s = (Δ+ + Δ−)/2; statistic uses |s|** (no direction
  pre-specified). Ref allele = GRCh37 base (must equal the panel REF, else the variant is excluded and counted);
  alt = panel ALT. Windows containing N are excluded and counted.
- **Universe / controls:** EAS panel variants on the **same chromosome** as the case that (i) are in GCST008789 with
  p ≥ 0.1, (ii) lie > 1 Mb from every GCST008789 variant with p < 1e-5, (iii) are outside chr6:25–34 Mb, (iv) are
  present in the EAS LD-score file (defective variants already excluded there), (v) pass the REF and N checks.
  **k = 9 controls per case**, sampled without replacement (no control reused anywhere in the track), seed 20261130,
  cases processed in (locus, position) order.
- **Matching tolerances:** |ΔMAF (EAS)| ≤ 0.02; LD score (EAS, 1-Mb window, project-computed) ratio within
  [1/1.2, 1.2]; |Δ log10(TSS distance + 1)| ≤ 0.10; |ΔGC of the 8,192-bp window| ≤ 0.015. If fewer than k eligible
  controls exist, all four tolerances are widened ×1.5, then ×2.0 (level recorded); a case still short of k keeps
  the controls found (recorded).
- **Test statistic:** per case i, u_i = (#controls with |s| < |s_case| + 0.5·#ties)/k_i. Locus mean ū_j over the
  case variants of locus j. **T = mean of ū_j over the 4 loci** (locus-weighted, so the 38 ADGRG6 proxies do not
  outweigh the single LBX1 lead).
- **Null and p-value:** under H0 each ū_j is at most as dispersed as one U(0,1) draw, whatever the within-locus LD
  correlation; p = P(Irwin–Hall(4)/4 ≥ T), one-sided (cases higher). The independence permutation null (every case
  rank uniform on its matched set) is **not valid** here: in simulation its type-I error is
  0.139 at within-locus correlation 0.5 and 0.181 at 0.9
  (conservative rule: 0.018 and 0.045).
- **Decision rule:** supported if T > 0.5 and p < 0.05; not supported otherwise.
- **Minimum-n / assessability criteria (all required):** (a) ≥ 4 loci each with ≥ 1 scored case with ≥ 5 matched
  scored controls; (b) **simulated power ≥ 0.80 at a plausible effect (AUROC = 0.66), under favourable assumptions
  (the causal variant is in every case set, no within-locus correlation), with the valid p-value rule.** If (b) fails,
  the primary is **NOT ASSESSABLE** and is not run as a hypothesis test.

## 4. Power calculation (done before any score exists) and verdict

**Plausible effect size.** Effect is expressed as the AUROC with which a truly causal regulatory variant's
|score| beats a matched control. Published Evo 2 40B figures: chromatin-accessibility QTL AUROC 0.58 and
DNase-sensitivity QTL AUROC 0.66 (DART-eval zero-shot; Evo 2 paper, Nature article s41586-026-10176-5); TraitGym v2 complex-trait
fine-mapped (PIP > 0.9) causal variants vs 9 matched controls: AUPRC 0.137 (LLR) / 0.139 (|LLR|) against a 0.1
baseline, which corresponds to AUROC ≈ 0.60 under an equal-variance binormal model (computed here: AUROC 0.60 →
AUPRC 0.140). These are for **fine-mapped causal** variants; GWAS tag variants can only be weaker. Plausible range:
AUROC 0.58–0.66.

**Simulation** (`power.py`, seed 20261130, 20,000 replicates; file `evA_power_simulation.csv`): one causal
variant per locus with AUROC A, other case variants null, regional correlation rho, k = 9.

| Scenario | A = 0.58 | A = 0.66 | A = 0.75 | A = 0.85 | A = 0.95 |
|---|---|---|---|---|---|
| Actual case sets (m = 38, 28, 1, 29), valid rule, rho = 0 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| Actual case sets, valid rule, rho = 0.5 | 0.028 | 0.036 | 0.050 | 0.072 | 0.102 |
| Actual case sets, independence rule (invalid; for reference), rho = 0 | 0.079 | 0.120 | 0.190 | 0.293 | 0.465 |
| **Oracle upper bound**: causal variant known at each locus (m = 1,1,1,1), rho = 0 | 0.165 | 0.329 | 0.579 | 0.853 | 0.991 |

Minimum detectable AUROC at 80% power: actual case sets — none up to 0.95 (valid or independence rule); oracle
with perfect fine-mapping — 0.83 (valid rule) / 0.86 (independence rule).

**Verdict (pre-registered): PRIMARY = NOT ASSESSABLE.** Power at the plausible effect (AUROC 0.66) is
0.000–0.036 with the actual case sets and at most 0.329 even if
the causal variant were known at every locus. The limit is the number of independent loci (four), not the number
of variants: no test on these four loci can exceed the oracle bound. The primary statistic T and its p-value will
**not be computed**.

## 5. Secondary analyses (uncorrected; labelled as such; none can rescue the primary)

- **S1 — all AMC genes at suggestive loci (NOT ASSESSABLE, not run).** GCST008789 p < 1e-5, MHC removed, 500-kb
  single-linkage loci (M9 rule): 132 loci, 21 with an AMC-gene body (Ensembl GRCh37.87, by Ensembl gene ID) within
  500 kb, 19 with ≥ 1 panel case (r² ≥ 0.8 with the lead, p < 1e-5), 311 case variants (GLDN locus alone 167).
  Power with the same statistic, valid rule, assuming **every** suggestive locus is real: A = 0.58 →
  0.079; A = 0.66 → 0.265; minimum detectable AUROC 0.80; oracle (causal known at all 19) A = 0.66 → 0.766.
  Cost at k = 9: 12,440 Evo 2 requests (≈ 23 h at ≤ 9 requests/min). Declared not assessable on power; it will not
  be run on a subsample.
- **S2 — per-gene breakdown at the four loci (descriptive; no p-values).** Every case variant is scored (both
  strands). Controls: per-locus pools with k_j = max(2, ceil(30/m_j)) matched controls per case, same eligibility,
  tolerances, widening and seed as section 3: ADGRG6 2×38 = 76, BNC2 2×28 = 56,
  LBX1 30×1 = 30, CDH13 2×29 = 58 (total 316 variants, 1264 requests). Reported per locus:
  each case's percentile of |s| within its locus pool; median and mean case percentile; number of cases above the
  pool's 95th percentile (vs 0.05·m_j expected); the three highest-|s| cases; within-locus Spearman of |s| with
  −log10 p (LD-confounded; descriptive). **No across-locus combination and no p-value** (that would be the
  underpowered primary by another route).
- **S2b — second score (descriptive).** Single-position |LLR| = |mean over strands of log p(alt | prefix) − log p(ref |
  prefix)| at the variant, read from the reference passes (the TraitGym zero-shot score); same S2 summaries.
- **S3 — comparison with M9.** Coverage: fraction of the 96 case variants receiving an Evo 2 score vs fraction
  inside an M9 tissue-set ENCODE-rE2G element (M9's lifted GRCh38 positions, start < pos ≤ end), with the linked
  target genes. Descriptive median percentile of rE2G-overlapping vs non-overlapping cases (no p-value).
- **S4 — QC (not a test).** Strand concordance (Spearman of Δ+ vs Δ− over all scored variants); determinism (two
  windows re-requested, maximum absolute logit difference); counts of REF mismatches, N windows, failed requests;
  achieved covariate balance (case vs control means of MAF, LD score, log10 TSS distance, GC).
- **S5 — cross-study context (lookup only).** GCST90179478 and GCST006902 p-values at the four EAS leads.

## 6. Budget, stopping and logging

Evo 2 hosted endpoint, ≥ 7 s between requests plus 0–1.5 s jitter (< 9 requests/min), exponential back-off on HTTP
429/5xx, ≤ 6 tries per request. Cap: 1,400 successful requests for the track. If > 20% of requests fail after
retries, scoring stops and the affected variants are reported as unscored. Every request body (full sequence) and a
response summary (HTTP status, elapsed, sha256 of the returned array, shape) is appended to `evA_requests.jsonl`.
Per-base log-probabilities (not full logits) are stored for offline recomputation of every score.

## 7. Pre-stated limits (what this design cannot show)

Evo 2 gives no direction of effect and does not identify the target gene of a regulatory variant; a GWAS lead is a
tag variant, not necessarily causal, and the true causal variant may be absent from the panel (MAF < 0.01 or
non-SNV) or from the GWAS file (GCST008789 is filtered to MAF ≥ 0.05); the EAS panel is pan-East-Asian, not
Japanese; three of the four genes are not AMC genes in the project lists.


---

## Addendum A1 — written 2026-11-30T17:27:37Z (UTC), after the QC check of one variant and before any further scoring or any case–control comparison

**What was done after the design was frozen:** the endpoint was tested on the first variant of the queue
(6:142648056:A:T, an ADGRG6 case; 4 requests) and the pre-registered S4 determinism check was run on its + strand
reference window (1 request). No control has been scored. No case–control comparison has been made.

**QC observations.** (1) The endpoint is deterministic: the identical window re-sent gives per-base log-probs
that agree to 2.2e-7 (max abs). (2) It is not numerically causal: changing the single variant base changes
the log-probs of the 4,095 positions *before* the variant, which an autoregressive model must leave unchanged.
The difference is flat with distance (mean |Δ| about 0.002–0.006 nats per position from 1 to 4,095 bp upstream),
i.e. numerical noise (consistent with reduced-precision FFT long convolutions), not information leakage near
the variant. For this variant the should-be-zero prefix sums are −0.30 (+ strand) and −0.21 (− strand) nats,
against suffix sums of −1.04 and −0.20 nats. The real effect is concentrated within ~100 bp after the
variant (mean |Δ| 0.08–0.25 at the variant base, 0.04–0.07 at 1–9 bp, 0.008–0.011 at 10–99 bp, then the 0.004 floor).

**Consequence.** The pre-registered whole-window score s carries noise summed over ~8,000 positions. For common
variants with small effects it may be dominated by this noise. All pre-registered definitions stay unchanged and
are reported as planned. The primary verdict (NOT ASSESSABLE) is unchanged.

**Added readouts (post hoc, chosen on QC grounds from this one variant's noise profile; secondary,
uncorrected, no p-values):**
- **S4b noise floor.** For every scored variant and strand, the prefix sum Σ Δ_i over positions strictly before the
  variant (exactly zero in exact arithmetic) is an empirical null for a half-window. Reported: the distribution of
  |prefix sums| vs |suffix sums| (positions from the variant onward), and the fraction of variants whose |suffix
  sum| (mean over strands) exceeds the 95th percentile of |prefix sums| over all variants.
- **S2c local score.** s_local = mean over strands of Σ Δ_i over the 100 positions starting at the variant base
  (+ strand: the variant and 99 bases downstream; − strand: the same on the reverse complement, i.e. 99 bases
  upstream in genome coordinates). The S2 summaries are given for |s_local| as well.
The pre-registered single-position |LLR| (S2b) is largely unaffected by this noise (one position, noise about
0.004 nats).
