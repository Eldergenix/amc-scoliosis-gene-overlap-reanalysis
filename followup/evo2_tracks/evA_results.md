# evA results — Evo 2 scoring of AIS-associated variants at ADGRG6, BNC2, LBX1, CDH13

Track prefix evA_ · report built 2026-11-30T22:25:20Z (UTC) · pre-registration {{artifact:3e1e649d-3f1b-4db1-a3d8-bed7e5e827da}} (design frozen 2026-11-30T17:21:30Z; addendum A1 17:27:37Z, before any control was scored).

## Deviations and reductions (declared)

1. PRIMARY not computed: declared NOT ASSESSABLE in the pre-registration on power grounds before any score existed (no T, no p-value).
2. S1 (all AMC genes at suggestive loci) not run: pre-registered NOT ASSESSABLE on power and cost; not run on a subsample.
3. S2 used locus pools of k_j = 2 matched controls per case (LBX1: 30 planned), as pre-registered for budget, not the k = 9 of the primary design. LBX1 obtained only 21 of 30 controls even at the ×2.0 tolerance widening (pre-registered fallback), so 211 controls were scored instead of 220.
4. Tolerance widening (pre-registered rule) was needed for some controls: ADGRG6 ×1.5: 4; CDH13 ×1.5: 18; LBX1 ×2.0: 21; all others matched at the base tolerances.
5. Post-hoc addendum A1 (saved 17:27:37Z, after one case variant had been scored for QC and before any control was scored): S2c 100-bp local score and S4b noise floor added. The LBX1 note in S2 is a post-hoc look at one variant.
6. 27 genome-wide-significant GCST008789 variants at the four loci are not in the 1000G EAS panel (indels, or alleles/positions not matching) and could not be case variants.
7. Control candidates with a non-positive LD score (1201 of 1,472,621 panel variants on chr 6/9/10/16, 0.08%) cannot satisfy the LD-score ratio tolerance and were implicitly excluded.
8. LD from the pan-East-Asian 1000G EAS panel (504 samples, five populations); no Japanese-only sensitivity was run.
9. Scores come from the hosted NVIDIA endpoint (Evo 2 40B), which is deterministic but numerically non-causal (section 3); they were not reproduced with the open weights (no GPU in this session). Request bodies are logged for that purpose.
10. Endpoint failures: 10 failed attempts (1 HTTP 504, 1 HTTP 500, 8 connection/proxy errors incl. read timeouts); all retried successfully, so no variant is unscored.
11. The raw archive holds GCST008789 rows for chromosomes 6, 9, 10 and 16 only (the files needed for case and control selection); the full GWAS files (MD5s recorded) are not bundled because of size.

## 1. PRIMARY — NOT ASSESSABLE (pre-registered verdict, decided on power before any score existed)

Primary: AIS-associated variants (GCST008789, p < 5e-8, EAS r² ≥ 0.8 with the locus lead) at the four shared loci vs 9 matched non-associated controls each, |Δ mean log-likelihood| over an 8,192-bp window, locus-weighted mean matched-set percentile, one-sided Irwin–Hall null.

| Case-set design | AUROC 0.58 | AUROC 0.66 | AUROC 0.75 | AUROC 0.85 | AUROC 0.95 |
|---|---|---|---|---|---|
| Actual case sets (m = 38, 28, 1, 29), valid rule, rho = 0 | 0.000 | 0.000 | 0.000 | 0.000 | 0.000 |
| Actual case sets, valid rule, rho = 0.5 | 0.028 | 0.036 | 0.050 | 0.072 | 0.102 |
| Oracle: causal variant known at each locus (m = 1 × 4) | 0.165 | 0.329 | 0.579 | 0.853 | 0.991 |

Plausible effect for Evo 2 on causal regulatory variants: AUROC 0.58–0.66 (published caQTL/dsQTL AUROC; TraitGym complex-trait AUPRC 0.139 ≈ AUROC 0.60, since AUROC 0.60 gives AUPRC 0.1401 at 10% prevalence under a binormal model). Power at AUROC 0.66 is 0.000–0.036 with the actual case sets and 0.329 even with perfect fine-mapping; the minimum detectable AUROC at 80% power is 0.83 (oracle, valid rule; 0.86 under the independence rule) and is not reached up to 0.95 with the actual case sets. Four independent loci cap any test on these genes. **The primary statistic was not computed. This is not a null result: the design cannot detect a plausible effect.**

Scope restriction found while designing: only **ADGRG6** is an AMC gene in the project partition; BNC2, LBX1 and CDH13 are scoliosis-list-only genes. Even a positive result could have bearing on an AMC/AIS allelic series only through ADGRG6.

## 2. Secondary analyses (uncorrected; descriptive; none is a test of the hypothesis)

**S1 — all AMC genes at suggestive loci: NOT ASSESSABLE, not run.** 21 suggestive loci of GCST008789 lie within 500 kb of an AMC gene; 19 have panel case variants (311 variants). Power at AUROC 0.58 / 0.66 = 0.079 / 0.265 even if every suggestive locus were real (minimum detectable AUROC 0.8); 12,440 Evo 2 requests would be needed at k = 9.

**S2 — per-locus breakdown** (case percentile within the locus pool of matched controls; 0.5 = no difference; no p-values by design):

| Locus | Score | cases | controls | median case percentile | mean case percentile | cases above control 95th pct (expected) | Spearman(score, −log10 p) |
|---|---|---|---|---|---|---|---|
| ADGRG6 | |s| window Δ (pre-registered) | 38 | 76 | 0.21 | 0.35 | 0 (1.9) | -0.08 |
| BNC2 | |s| window Δ (pre-registered) | 28 | 56 | 0.46 | 0.44 | 1 (1.4) | 0.39 |
| LBX1 | |s| window Δ (pre-registered) | 1 | 21 | 1.00 | 1.00 | 1 (0.1) |  |
| CDH13 | |s| window Δ (pre-registered) | 29 | 58 | 0.52 | 0.46 | 0 (1.5) | -0.13 |
| ADGRG6 | |LLR| at variant (S2b) | 38 | 76 | 0.37 | 0.38 | 0 (1.9) | -0.18 |
| BNC2 | |LLR| at variant (S2b) | 28 | 56 | 0.42 | 0.45 | 1 (1.4) | 0.18 |
| LBX1 | |LLR| at variant (S2b) | 1 | 21 | 1.00 | 1.00 | 1 (0.1) |  |
| CDH13 | |LLR| at variant (S2b) | 29 | 58 | 0.43 | 0.45 | 0 (1.5) | -0.01 |
| ADGRG6 | |s_local| 100 bp (S2c, post hoc) | 38 | 76 | 0.21 | 0.35 | 0 (1.9) | -0.08 |
| BNC2 | |s_local| 100 bp (S2c, post hoc) | 28 | 56 | 0.33 | 0.46 | 1 (1.4) | 0.30 |
| LBX1 | |s_local| 100 bp (S2c, post hoc) | 1 | 21 | 1.00 | 1.00 | 1 (0.1) |  |
| CDH13 | |s_local| 100 bp (S2c, post hoc) | 29 | 58 | 0.48 | 0.44 | 0 (1.5) | -0.17 |

Reading the table: at ADGRG6, the only AMC gene, the 38 cases scored *below* their matched controls (median percentile 0.21; 0 above the controls' 95th percentile vs 1.9 expected). BNC2 and CDH13 median case percentiles span 0.33–0.52 across the three scores. The proxies in a locus are in LD and share sequence context, so each locus is one correlated observation; none of these numbers is evidence for or against the hypothesis.

Highest-scoring case variants per locus (|LLR|, S2b; candidates for follow-up, not causal calls):

- ADGRG6: 6:142780251:A:T(3.19);6:142773210:G:T(3.06);6:142746992:G:A(3.02)
- BNC2: 9:16697663:G:T(4.43);9:16696510:G:C(2.7);9:16697339:C:T(1.99)
- LBX1: 10:102979207:T:C(6.27)
- CDH13: 16:82904182:G:A(3.34);16:82898667:A:C(3.16);16:82899519:G:A(2.63)

*LBX1 note (post hoc, descriptive, one variant):* the LBX1 lead rs11190870 (10:102979207 T>C) has |LLR| 6.27 nats (+ strand -5.87, − strand -6.67) and a 100-bp local |Δ| of 23.0 nats, above all 21 of its matched controls, and rank 3 of 307 scored variants (largest control |LLR| 6.95; control 95th pct 4.30). The window is repeat-free (0.004 masked) and the model gives the reference T a probability of about 0.995, i.e. Evo 2 reads this as a constrained base. Being top of 21 controls has a chance probability of about 1 in 22 under exchangeability, and this locus was not singled out in advance, so it is an observation, not evidence. It agrees with published work placing rs11190870 in a conserved enhancer downstream of LBX1 (doi 10.1093/hmg/ddae011; doi 10.1371/journal.pgen.1005802). There the T allele is the AIS risk allele with higher reporter activity, which is the allele Evo 2 expects: the Evo 2 preference says nothing about the direction of effect.

**S3 — comparison with M9 (ENCODE-rE2G).** Evo 2 scored 96 of 96 case variants (coverage set only by the panel and the sequence). 17 of 96 cases lie in an M9 tissue-set rE2G element (ADGRG6 7/38, BNC2 8/28, LBX1 0/1, CDH13 2/29). M9's gene-level result linked 1 of 393 AMC genes (ADGRG6). Median case percentile, rE2G-overlapping vs not:

| Score | in rE2G element: n, median pct | not in element: n, median pct |
|---|---|---|
| |s| window Δ (pre-registered) | 17, 0.34 | 79, 0.41 |
| |LLR| at variant (S2b) | 17, 0.37 | 79, 0.41 |
| |s_local| 100 bp (S2c, post hoc) | 17, 0.23 | 79, 0.38 |

**S5 — cross-study context at the four EAS leads (lookup):**

| Locus | lead | GCST008789 (Japanese) p | GCST90179478 (European) p | GCST006902 (EAS+EUR) p |
|---|---|---|---|---|
| ADGRG6 | 6:142653898 (rs9389985) | 3.51e-20 | 4.73e-05 | 2.04e-12 |
| BNC2 | 9:16690612 (rs7028900) | 2.19e-17 | not in file | 1.12e-09 |
| LBX1 | 10:102979207 (rs11190870) | 2.01e-82 | 2.52e-21 | 2.33e-55 |
| CDH13 | 16:82894817 (rs2194285) | 8.69e-09 | 0.012 | 1.19e-06 |

## 3. Quality control (S4, S4b)

- Scored: 96 cases + 211 controls; REF mismatches 0; windows with N 0; requests: 1230 successful, 10 failed attempts (retried).
- Offline reproducibility: re-running the analysis from the extracted raw archive reproduced all 307 per-variant score rows (max |diff| 0.0) and the S2 summary table exactly.
- Determinism: identical windows re-sent reproduce per-base log-probs to max |diff| 0.00e+00 and 2.35e-07.
- **Numerical non-causality:** the prefix sum (positions before the variant; exactly 0 in exact arithmetic) has median |value| 0.267 nats (95th pct 1.068) against a median |suffix sum| of 1.349; only 0.577 of variants (cases 0.510, controls 0.607) have a suffix change beyond the 95th percentile of this noise (median |prefix|/|suffix| ratio 0.20). The whole-window score therefore carries a noise term of about one fifth of the typical change, and for about four in ten variants the change cannot be told apart from it. The single-position LLR differs between the reference and alternate pass by a median 0.0037 nats (95th pct 0.0186, max 0.207) — the same noise at one position.
- Strand concordance (Spearman, + vs − strand): window Δ 0.78; single-position LLR 0.67; 100-bp local Δ 0.89. Agreement between scores: |s| vs |LLR| 0.72; |s| vs |s_local| 0.82.
- Covariate balance (case vs control means): ADGRG6 MAF 0.392/0.390, LD score 124.4/124.9, log10 TSS 4.09/4.10, GC 0.364/0.366; BNC2 MAF 0.333/0.335, LD score 67.6/70.4, log10 TSS 4.04/4.03, GC 0.401/0.401; LBX1 MAF 0.461/0.462, LD score 45.6/49.2, log10 TSS 4.01/4.01, GC 0.568/0.555; CDH13 MAF 0.119/0.127, LD score 152.7/141.2, log10 TSS 4.75/4.74, GC 0.399/0.401.

## 4. What this cannot show

- **Nothing about the allelic-series hypothesis either way.** The primary is not assessable; the S2 summaries are descriptive and have no error control.
- Evo 2 gives **no direction of effect** (|Δ| and |LLR| were used; sign is not interpretable as gain or loss of regulatory function), and it does **not identify the target gene** of a regulatory variant. A high-scoring variant near BNC2 or ADGRG6 need not act on that gene.
- GWAS lead variants are **tag variants**, not necessarily causal; the cases are the lead plus r² ≥ 0.8 proxies, and the causal variant may be absent (GCST008789 is filtered to MAF ≥ 0.05; the panel holds SNVs with MAF ≥ 0.01; indels are not scored). At LBX1 the case set is the lead alone.
- **Ancestry:** GCST008789 is Japanese; LD was taken from the pan-East-Asian 1000G EAS panel (504 samples, five populations), not a Japanese-only panel. The European study was used only as a lookup; GCST006902 is trans-ancestry and has no single matching panel.
- Three of the four genes are not AMC genes in the project lists; the scoliosis-list membership of BNC2, LBX1 and CDH13 may itself come from AIS GWAS (circularity).
- Scores come from the hosted NVIDIA endpoint, which is deterministic but not numerically causal; they have not been reproduced with the open Evo 2 weights (needs a GPU). Request bodies are logged for that purpose.
