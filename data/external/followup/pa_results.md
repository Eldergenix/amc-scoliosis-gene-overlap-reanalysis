# Track A — scoliosis penetrance atlas: results

Research findings only; not validated for clinical use. No clinical recommendation is made or implied.
Design: {{artifact:1d870225-758d-47f3-a469-f61d383cff22}} (written 2026-11-30T04:39:58Z, saved before any outcome was joined to a predictor or to the AMC list).
All numbers below are read from {{artifact:c9006f40-a13c-4910-a288-4be46b953e3d}} and the two atlas tables by the code that wrote this file.

**Terms used.** *Penetrance* here is the curated fraction k/n: of n reported patients with a gene-disease, k had
scoliosis, as written in the HPO frequency field. It is conditional on scoliosis having been recorded for that disease,
and it comes from selectively reported cohorts and case series; it is not the population penetrance. *Beta-binomial
regression* models counts k out of n while allowing the true fraction to vary between genes beyond chance (that
extra variation is summarised by rho, the intra-class correlation: 0 = no extra variation). *Empirical Bayes (EB)
shrinkage* pulls each gene's raw fraction toward the overall average, more strongly when n is small. *LRT* =
likelihood-ratio test. *OR* = odds ratio. *GO* = Gene Ontology. *IEA* = electronically inferred GO annotation.

## Result

### A1. The atlas
- {{artifact:2c616ad2-3296-4540-a23f-f0314d402b15}}: 1641 genes (any HPO scoliosis-branch row or any Phenopacket individual);
  612 genes have at least one k/n value (125 of them on the AMC list).
  {{artifact:05a982b9-9acb-44e3-9a27-33d28c9b22ad}}: 2490 gene-disease rows; 677 carry a k/n value
  (selected from 730 k/n rows by the pre-registered rule: the HP:0002650 row, else the descendant row
  with the largest n).
- Frequency forms are kept apart: of 2041 scoliosis-branch rows, 730 are k/n,
  1054 are HPO frequency classes (own ordinal column), 1 is a percentage and
  256 have no frequency.
- EB priors (maximum-likelihood beta distribution): gene level Beta(1.482, 1.710), mean
  0.464; gene-disease level Beta(1.433, 1.615).
  The prior is wide, so the median width of a gene's 95% EB interval is 0.55: most single-gene estimates are imprecise.
- Phenopacket Store columns: 10377 individuals, 10308 with exactly one gene, 699 genes.
- Same-publication flag (gene-disease rows with k/n): 154 share at least one PMID with a
  Phenopacket of the same gene, 1 share the curator ORCID, 23 have the same disease in both
  sources without a shared reference, 499 are HPO-only. Among the 63 genes with a primary k/n value and at
  least 5 Phenopacket individuals with scoliosis recorded, 61 share a publication and the two sources agree closely
  (Spearman 0.93). **HPO k/n and Phenopacket counts are therefore largely drawn from the same publications (and so
  probably overlap in patients); they are not two independent measurements, and their agreement is inflated by that overlap.**

### A3. Primary test (pre-registered)
Question: does scoliosis penetrance differ across the 11 M0 mechanism categories (TABLE1_TO_GO)?
Universe: 358 eligible gene-disease rows (n >= 5, disease attached to one gene, protein-coding) over 335 genes;
2 genes without GO annotation excluded; **333 genes, 2101 patients with scoliosis out of
5880**. All 11 categories were retained (each had at least 22 member genes).
Gene-level beta-binomial regression, omnibus LRT of the 11 category indicators, two-sided, alpha 0.05:
**chi-square 18.93, df 11, p = 0.0624. Verdict: not supported.** Overdispersion rho = 0.205
(full model). Overall mean penetrance in the universe 0.379 (0.351-0.408).

Per category (marginal mean = intercept-only beta-binomial in member genes; OR = conditional on the other
categories, Wald interval; categories overlap, so genes count in several rows):

| Category | Genes | k / n | Mean penetrance (95% CI) | OR (95% CI) | Wald p |
|---|---|---|---|---|---|
| Membrane Receptor/Ion Channel | 23 | 197 / 396 | 0.485 (0.398-0.572) | 1.34 (0.84-2.13) | 0.226 |
| Kinase | 28 | 148 / 329 | 0.472 (0.369-0.579) | 1.66 (1.03-2.67) | 0.037 |
| Homeostasis | 31 | 309 / 792 | 0.425 (0.334-0.521) | 1.21 (0.80-1.83) | 0.361 |
| Intracellular transport | 28 | 404 / 922 | 0.399 (0.315-0.490) | 1.17 (0.77-1.78) | 0.464 |
| Signal Transduction | 86 | 962 / 2501 | 0.399 (0.346-0.454) | 1.06 (0.80-1.41) | 0.665 |
| Extra Cellular Matrix | 26 | 200 / 526 | 0.392 (0.297-0.497) | 0.96 (0.61-1.51) | 0.867 |
| Enzyme | 142 | 647 / 1965 | 0.371 (0.327-0.417) | 0.84 (0.65-1.09) | 0.191 |
| Cytoskeleton | 65 | 582 / 1451 | 0.337 (0.281-0.399) | 0.81 (0.59-1.11) | 0.184 |
| Structural | 22 | 110 / 293 | 0.332 (0.240-0.440) | 0.81 (0.49-1.33) | 0.401 |
| Transcription Factor/regulation | 90 | 881 / 2346 | 0.327 (0.281-0.378) | 0.74 (0.57-0.97) | 0.026 |
| Mitochondria | 33 | 133 / 507 | 0.314 (0.244-0.394) | 0.79 (0.53-1.18) | 0.242 |

Two per-category ORs have nominal Wald p < 0.05. With the omnibus not supported and 11 categories, they are not
interpreted.

### A2. Bias diagnostics (descriptive)
- Small-study effect: k/n falls with n (Spearman -0.54, 677 gene-disease rows; beta-binomial OR per SD
  of log10 n 0.61 (95% CI 0.54 to 0.69)). By n stratum:

| n | Rows | Median k/n (IQR) | Pooled k/n | Share with k = n |
|---|---|---|---|---|
| 1 | 103 | 1.00 (1.00-1.00) | 0.9709 | 0.971 |
| 2-4 | 186 | 0.50 (0.33-1.00) | 0.5664 | 0.301 |
| 5-9 | 184 | 0.33 (0.17-0.60) | 0.3963 | 0.082 |
| 10-19 | 132 | 0.28 (0.12-0.50) | 0.3656 | 0.030 |
| >=20 | 72 | 0.32 (0.12-0.61) | 0.5064 | 0.014 |

  Single-patient rows almost always report scoliosis present, as expected if case reports mention scoliosis mainly
  when it is there. The high pooled value for n >= 20 is driven by one contiguous-gene disease (OMIM:176270, 150/180)
  repeated for 10 genes; restricted to diseases attached to one gene (post hoc descriptive), pooled k/n by stratum is
  n 1 0.97, n 2-4 0.56, n 5-9 0.39, n 10-19 0.37, n >=20 0.33 (58 rows at n >= 20).
- Zeros are rarely written down: 16 explicit 0/n rows against 133 expected under the fitted gene-disease
  prior given each row's n; 0 rows use the Excluded class.
- Not recorded is not zero: of 5477 protein-coding HPO disease genes, 4305 have no scoliosis-branch row at all,
  572 have branch rows without k/n, and 600 have a scoliosis k/n row. Of 5432 diseases with a k/n value for any term,
  655 have a scoliosis k/n value and 833 any scoliosis row.
- Publication count: given annotation depth, more-published genes are *less* likely to carry any scoliosis row
  (Firth OR per SD 0.75 (95% CI 0.69 to 0.81); depth OR 7.88, 5203 genes). Penetrance itself does not track publication
  count (beta-binomial OR per SD 0.98 (95% CI 0.87 to 1.10), 335 genes; Spearman -0.05); publication count correlates with pooled
  n (Spearman 0.18).

## Figure
![Scoliosis penetrance atlas]({{artifact:8934fb66-71f1-47bd-baf8-1c7bfcb9439c}})

(a) Empirical-Bayes gene estimates with 95% intervals, 612 genes with k/n values. (b) Raw k/n against cohort size for 677
gene-disease rows, with pooled k/n per n stratum (the n >= 20 point includes one contiguous-gene disease repeated for 10
genes). (c) Primary test: mean penetrance per M0 category, member-gene counts in brackets. (d) HPO k/n against the
Phenopacket fraction for genes with both; shared publications, not shared patients, are what is shown. All frequencies are
conditional on scoliosis having been recorded for the disease and come from selectively reported cohorts.

## Controls
- Calibration (rows of the category matrix permuted across genes, 1,000 times, seed 42): 3.3% of permuted
  p < 0.05 (nominal 5%), so the asymptotic LRT is slightly conservative here. The permutation p-value of the observed
  chi-square is 0.045. **The pre-registered verdict rests on the asymptotic p (0.062) and stays "not
  supported"; a reader using the permutation p would call the result borderline.** This is stated, not used to change
  the verdict.
- Positive control **not met**: muscle-weakness penetrance vs the "Structural" (contractile muscle fiber) indicator,
  OR 1.42 (95% CI 0.75 to 2.69), one-sided p = 0.137, 237 genes; muscle-weakness omnibus chi-square 18.97, p = 0.062.
  The design therefore has limited sensitivity to category-level differences in curated frequencies, and the null
  primary is weak evidence that no difference exists.

## Secondary (pre-registered, uncorrected)
- S1 AMC-list genes vs other genes (n = 335 genes, n in_A = 87): OR 1.62 (95% CI 1.25 to 2.10), p = 0.00036; adjusted for publication
  count OR 1.66 (95% CI 1.28 to 2.17), p = 0.00022. Mean penetrance 0.465 (0.408-0.524) in AMC-list genes vs
  0.344 (0.314-0.376) in other genes.
- S2 composite K (fetal limb skeletal-myocyte + tenocyte specificity), *feeds the two-route model; secondary*: OR per SD
  1.07 (95% CI 0.96 to 1.20), p = 0.237; adjusted for the four M0 covariates 1.01 (95% CI 0.89 to 1.15), p = 0.883 (332 genes).
- S3 limb chondrocyte specificity, *feeds the two-route model; secondary*: OR per SD 1.24 (95% CI 1.10 to 1.39), p = 0.00046; adjusted
  1.22 (95% CI 1.08 to 1.37), p = 0.002. The direction matches the M8-C1 hint that was known before the design (listed in its section 0).
- S4 n threshold: n >= 1 chi-square 15.46, p = 0.162 (580 genes); n >= 10 14.71, p = 0.196
  (166 genes); n >= 20 not assessable (52 genes, below the 100-gene threshold).
- S5 ordinal classes included (proportional-odds model, HPO class scale): with the primary row rules 18.00,
  df 11, p = 0.082 (536 genes); with every value (any n, all diseases incl. Orphanet classes) 27.74,
  p = 0.004 (1101 genes).
- S6 including multi-gene diseases: 18.01, p = 0.081. S7 binomial mixed model with a normal gene random
  intercept: 19.16, p = 0.058. S8 adding publication count and log n: 18.68, p = 0.067 (OR per SD log n
  0.88, 0.79-1.00; publication count 1.00). S9 GO without IEA: 17.89, p = 0.084.
  S10 largest-n row rule: 18.90, p = 0.063.

## Post hoc (exploratory; added after S1 and S3 were seen)
- Single-gene-disease pooled k/n by n stratum (descriptive, added after D1 was seen): reported in A2 above.
- Chondrocyte specificity and AMC-list membership in one model (335 genes): chondrocyte OR per SD 1.22 (95% CI 1.09 to 1.38), p = 0.00078;
  AMC list OR 1.59 (95% CI 1.22 to 2.06), p = 0.00061. K with AMC list: K OR 1.01 (95% CI 0.89 to 1.13), p = 0.93.
- Chondrocyte OR per SD within AMC-list genes 1.24 (95% CI 1.02 to 1.52) (87 genes, p = 0.029); within other genes 1.21 (95% CI 1.04 to 1.41)
  (248 genes, p = 0.012).

## Reading
1. The atlas converts the yes/no label into a measured, interval-bounded value for 612 genes, but most
   gene estimates are imprecise and all are conditional on scoliosis having been recorded.
2. The pre-registered question is not supported: the 11 M0 mechanism categories do not differ clearly in scoliosis
   penetrance (p = 0.062). The result is borderline under the permutation calibration, and the positive control failed,
   so this is an inconclusive null rather than evidence of equal penetrance.
3. Among genes where scoliosis is recorded, penetrance is higher for AMC-list genes and rises with fetal limb chondrocyte
   specificity, but not with muscle/tendon specificity (K). For the two-route model this points to a cartilage-linked
   gradient in how often scoliosis occurs; in the post hoc joint model it persists with AMC-list membership included.
   The AMC-list difference may partly reflect scoliosis secondary to contractures and weakness, and the list itself was
   built partly from HPO. These are uncorrected secondary and post hoc results.
4. The strongest findings are about the data: a large small-study effect, under-recorded zeros, and the fact that
   HPO k/n and Phenopacket counts mostly come from the same publications.

## Deviations
- GO gene mapping uses UniProtKB accession -> HGNC only; the M0 symbol fallback was dropped (R6). GO release is current
  (go-basic.obo releases/2026-07-26; GAF generated 2026-05-21) and may differ from the release M0 used.
- The primary universe has 333 genes, not the 364 "genes with n >= 5" counted from raw rows. The difference comes from the
  pre-registered root-term row rule, single-gene diseases, protein-coding genes and the GO requirement.
- S5 was run in two forms: with the primary row rules (n >= 5, single-gene diseases) and with every value (S5b).
  The pre-registration text ("every gene-disease scoliosis value") literally describes S5b.
- Two Entrez IDs with k/n rows have no HGNC mapping; they stay in the atlas with hgnc_id empty and are not in any test.
- The figure is drawn by `make_figure()` in the analysis script from the saved tables.

## Limits
- Penetrance values are conditional on scoliosis having been recorded, come from selectively reported cohorts, and
  mix case series of very different sizes; small n rows are inflated toward 1.
- Phenopacket counts are not independent of HPO k/n; agreement between them is not replication.
- GO categories are broad and overlap; IEA annotations are included in the primary test (S9 drops them).
- Diseases attached to several genes (e.g. contiguous-gene syndromes) give every gene the same k/n; they are flagged
  and kept out of the primary test.
- Phenopacket "excluded" counts any explicitly excluded scoliosis-branch term, including subtypes.
- Secondary and post hoc tests are uncorrected; S2/S3 and PH1 involve the same limb-atlas predictors as M8.
- Research use only; not validated for clinical use.

## Files
- Pre-registration {{artifact:1d870225-758d-47f3-a469-f61d383cff22}}; atlas {{artifact:2c616ad2-3296-4540-a23f-f0314d402b15}} and {{artifact:05a982b9-9acb-44e3-9a27-33d28c9b22ad}}; results table {{artifact:c9006f40-a13c-4910-a288-4be46b953e3d}};
  primary universe {{artifact:283bcc74-8377-43f7-b05d-f86211c6e61b}}; permutation p-values {{artifact:1b0839f7-fd10-42a8-9743-2b1737699ced}}; figure {{artifact:8934fb66-71f1-47bd-baf8-1c7bfcb9439c}} / {{artifact:97c8813f-8da5-4c20-94cf-f18d7dd9b9c5}};
  script {{artifact:3b75e87d-dd6b-4157-a8b4-00a0319c7414}}; tests {{artifact:b1c6a0e4-bd5e-4abe-bdb4-02b3e1f03502}} (23 passed, 0 skipped); raw GO downloads {{artifact:cd532b31-1426-4085-aa31-707d00a14a89}} with checksums {{artifact:1542d4bf-042f-45c1-91c0-4fd384da7733}}.
