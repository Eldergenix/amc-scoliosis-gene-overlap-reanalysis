# Track B — two-route model of scoliosis: results

Design: `tr_preregistration.md`, written and saved 2026-11-30T04:38:56Z (UTC) before any outcome was joined to a
predictor or to the AMC list. First outcome join (first full run of `tr_analysis.py`): 2026-11-30T04:43:06Z.
Post hoc analyses were defined after that run (before 04:44:36Z). Every number below is read from `tr_results.csv`
(one row per estimate) and `tr_counts.csv` (genes at each filter), both produced by `tr_analysis.py` from the analysis
kit and the M3 gene-level GWAS tables. Invariant checks: `tr_test_invariants.py`, 14 passed, 0 failed, 0 skipped.

These are research findings, not validated for clinical use. No clinical recommendation follows from them.

**Terms used.** *AMC genes*: the 441 genes Latypova et al. list as causing arthrogryposis multiplex congenita
(congenital joint contractures). *Specificity score*: how much more a gene is expressed in one cell type of the
embryonic limb atlas (post-conception weeks 5–9) than across all its cell types, as a z-score. *K*: the average of the
skeletal-myocyte and tenocyte/fibroblast scores (the "muscle–tendon" score of M8). *Chondrocyte score*: the same for
cartilage cells. *MGI*: the Mouse Genome Informatics database, which curates phenotypes of mouse mutants from the
literature. *IMPC*: the International Mouse Phenotyping Consortium, which knocks out genes systematically and runs the
same tests (including an X-ray of the skeleton) on every line, so its calls do not depend on which genes researchers
chose to study. *HPO*: the Human Phenotype Ontology gene annotations. *Odds ratio (OR) per SD*: the factor by which the
odds of the outcome change per one standard deviation of the score; 1 means no association. *Firth regression*: a
logistic regression with a small-sample bias correction, suited to rare outcomes. *One-sided test*: a test of one
pre-stated direction (here OR > 1). *Covariates*: coding length, publication count, tissue specificity across adult
tissues (GTEx tau) and loss-of-function tolerance (LOEUF), plus *annotation depth* (how many other phenotypes the mouse
mutant has), which absorb part of the bias that well-studied genes collect more phenotypes. *q-value*
(Benjamini–Hochberg): a p-value adjusted for the number of tests in a family.

## Result: primary test NOT SUPPORTED

Among 3,572 Mendelian disease genes outside both Latypova lists that have a one-to-one mouse orthologue with a
characterised mutant (99 with spine curvature in the mouse), the chondrocyte specificity score does not detectably
predict mouse spine curvature: **OR 1.10 per SD (95% CI 0.91–1.32), one-sided p = 0.18** (two-sided p = 0.35).
The pre-registered criterion (one-sided p < 0.05) is not met. The estimate points in the hypothesised direction, but the
interval includes 1. The test had 80% power only for an OR of about 1.29 or more, so an effect as small as the
hypothesis-generating HPO estimate (1.17 per SD, below) is neither shown nor excluded.

Universe at each filter (`tr_counts.csv`): 5,210 protein-coding genes with at least one HPO row; 4,134 outside both
lists; 4,130 in the limb atlas; 4,047 with complete covariates; 3,826 with a one-to-one mouse orthologue; 3,572 with a
characterised MGI mutant. This is the universe of M8-C2 S7, as pre-registered (3,572 genes and 99 events confirmed).

## Controls (same universe, chondrocyte score, same covariates; annotation depth excludes each outcome's own branch)

| Analysis | Genes | Outcome = 1 | OR per SD (95% CI) | One-sided p (OR > 1) | Expected | Outcome |
|---|---|---|---|---|---|---|
| Positive: mouse abnormal cartilage morphology (MP:0000163) | 3,572 | 138 | 1.33 (1.17–1.51) | 1.7e-05 | OR > 1 | passed |
| Negative: mouse abnormal hearing physiology (MP:0001963) | 3,572 | 260 | 1.13 (1.02–1.26) | 0.013 | not OR > 1 | **failed** |
| Negative: mouse abnormal eye morphology (MP:0002092) | 3,572 | 986 | 0.96 (0.89–1.04) | 0.86 | not OR > 1 | passed |

- The chondrocyte score does pick out genes with cartilage defects in the mouse, so the null primary result is not
  explained by a predictor that fails to measure cartilage biology.
- The hearing control is positive. Under the pre-registered rule this signals possible residual ascertainment (genes
  with high chondrocyte scores being examined more thoroughly in ways the covariates miss), and every positive
  chondrocyte result in this track must be read with that caveat. A biological explanation is also possible (the inner
  ear is enclosed in a cartilage-derived capsule, and some cartilage collagen genes cause hearing loss), but this
  analysis cannot separate the two. A post hoc adjustment for a mouse cartilage phenotype leaves it almost unchanged
  (PH3 below).

## Pre-registered secondary analyses (uncorrected; q over the 16-test secondary family)

| Analysis | Genes | Events | Estimate (95% CI) | p (as pre-registered) | q |
|---|---|---|---|---|---|
| S1: Schwann score instead of chondrocyte (outside lists) | 3,572 | 99 | OR 1.10 (0.92–1.30) | one-sided 0.15 | 0.41 |
| S2: five limb scores jointly, 5-df test (outside lists) | 3,572 | 99 | chi-square 4.01 | 0.55 | 0.70 |
| S3: two-route model, chondrocyte × AMC term (predicted < 1) | 3,983 | 165 | ratio 1.10 (0.83–1.48) | one-sided 0.75 | 0.80 |
| S3: two-route model, K × AMC term (predicted > 1) | 3,983 | 165 | ratio 1.35 (0.99–1.85) | one-sided 0.028 | 0.23 |
| S3: two-route model, joint 2-df test of both interactions | 3,983 | 165 | chi-square 3.88 | 0.14 | 0.41 |
| S4: curvature without a mouse muscle phenotype, chondrocyte (outside lists) | 3,531 | 58 | OR 1.05 (0.82–1.33) | one-sided 0.36 | 0.61 |
| S4: curvature without a muscle phenotype, K (outside lists) | 3,531 | 58 | OR 0.87 (0.62–1.21) | two-sided 0.40 | 0.61 |
| S4: curvature with a muscle phenotype, chondrocyte (outside lists) | 3,514 | 41 | OR 1.19 (0.91–1.54) | two-sided 0.24 | 0.54 |
| S4: curvature with a muscle phenotype, K (outside lists) | 3,514 | 41 | OR 1.31 (0.98–1.74) | two-sided 0.091 | 0.40 |
| **S5: IMPC systematic screen, chondrocyte (outside lists)** | 4,884 | 57 | **OR 1.23 (1.02–1.47)** | **one-sided 0.024** | 0.23 |
| S6: AIS GWAS GCST008789 (lead), chondrocyte | 17,286 | – | β −0.003 (−0.017 to 0.011) | one-sided 0.67 | 0.76 |
| S6: AIS GWAS GCST008789 (lead), myocyte | 17,286 | – | β 0.004 (−0.011 to 0.019) | two-sided 0.57 | 0.70 |
| S6: AIS GWAS GCST006902, chondrocyte | 15,301 | – | β 0.002 (−0.014 to 0.017) | one-sided 0.42 | 0.61 |
| S6: AIS GWAS GCST006902, myocyte | 15,301 | – | β −0.013 (−0.030 to 0.003) | two-sided 0.10 | 0.40 |
| S6: AIS GWAS GCST90179478, chondrocyte | 16,791 | – | β −0.015 (−0.029 to −0.001) | one-sided 0.98 (two-sided 0.041) | 0.98 |
| S6: AIS GWAS GCST90179478, myocyte | 16,791 | – | β 0.008 (−0.008 to 0.023) | two-sided 0.33 | 0.61 |

Notes on the secondary analyses:
- **S2** coefficients per z (outside lists, mouse label): myocyte +0.113, tenocyte −0.042, chondrocyte +0.158,
  osteoblast −0.122, Schwann +0.097. The pattern seen on the HPO label (myocyte −0.148, chondrocyte +0.182) is only
  partly repeated: chondrocyte is again the largest positive coefficient, but myocyte is now positive.
- **S3, the formal two-route test** (pooled over AMC genes and the outside-lists genes; scoliosis-only genes not
  included). The model fits a separate chondrocyte slope and a separate K slope in each gene set. Outside the lists:
  chondrocyte OR 1.10 (0.91–1.33), K 1.03 (0.81–1.29). Within AMC genes: chondrocyte 1.22 (0.97–1.52), K 1.39
  (1.11–1.73). The K difference goes the predicted way. The chondrocyte difference goes the wrong way: the chondrocyte
  slope is not steeper outside the lists than inside. The joint test is not significant (p = 0.14). The within-AMC K
  slope rests partly on data already seen in M8-C2 (OR 1.30 there), so the K × AMC term is not independent confirmation.
  AMC membership main effect in this model: OR 4.33 (2.94–6.40), a restatement of M8-C2 PH1 (already seen).
- **S4 within AMC genes** (pre-registered "for completeness", partly seen, outside the q family): curvature without a
  muscle phenotype, chondrocyte OR 1.43 (1.06–1.93), two-sided p = 0.022 (376 genes, 31 events), K 0.87 (0.55–1.38);
  curvature with a muscle phenotype, K OR 1.78 (1.24–2.58), two-sided p = 0.002 (380 genes, 35 events),
  chondrocyte 0.96 (0.67–1.36).
- **S5 sensitivity**, IMPC restricted to HPO-annotated genes: 1,466 genes, 21 events, OR 1.20 (0.87–1.67), one-sided
  p = 0.17. Only 21 of the 57 IMPC events are in HPO-annotated genes.
- **S6** gene statistic: rank-based inverse-normal transform of the mean chi-square over SNPs within gene ± 10 kb (M3's
  statistic), regressed on both scores plus log gene length and log SNP count, with HC3 (heteroskedasticity-robust)
  standard errors. **Not LD-aware**: linkage disequilibrium (LD; correlation between nearby SNPs) is ignored, and
  neighbouring genes share SNPs. Sensitivities do not change the reading: with standard errors clustered on 3-Mb
  genomic blocks (899 blocks in the lead study) the lead-study chondrocyte estimate is −0.003 (−0.019 to 0.013); with
  Latypova genes removed it is −0.001 (−0.015 to 0.014); with M3's SNP-count-adjusted minimum-p statistic it is −0.005
  (−0.020 to 0.009). In GCST90179478 the chondrocyte coefficient is negative in three of four versions (two-sided
  p 0.041 HC3, 0.053 clustered, 0.094 without Latypova genes) and positive with the minimum-p statistic (0.006).
- **S7** sensitivities of the primary: without the annotation-depth covariate OR 1.11 (0.93–1.33), one-sided p = 0.14.
  Lateral curvature only (scoliosis, kyphoscoliosis): 11 events, **not assessable** (pre-registered minimum 20).

## Post hoc (defined after the first full run; exploratory; decide nothing)

| Analysis | Genes | Events | OR per SD (95% CI) | Two-sided p |
|---|---|---|---|---|
| PH1: IMPC screen, K instead of chondrocyte (outside lists) | 4,884 | 57 | 0.94 (0.72–1.23) | 0.67 |
| PH2: S5 adjusted for IMPC pleiotropy (number of other significant IMPC phenotypes) | 4,884 | 57 | 1.23 (1.03–1.48) | 0.045 |
| PH3: hearing negative control adjusted for a mouse cartilage phenotype | 3,572 | 260 | 1.12 (1.01–1.24) | 0.045 |

- PH1 and PH2: in the IMPC screen the association is specific to the chondrocyte score and is not explained by
  chondrocyte-specific genes simply having more IMPC phenotypes overall.
- PH3: the failed hearing control is not explained by mice that also have a cartilage phenotype.

## Figure

`tr_fig_two_routes.png` / `.pdf`: odds ratios per SD for K and the chondrocyte score, within AMC genes (a) and outside
both lists (b), on three labels (human HPO scoliosis; MGI mouse spine curvature; IMPC spine curvature). Open circles
are estimates already seen in M8-C1/M8-C2 (hypothesis-generating; the within-AMC chondrocyte estimate on the MGI label
is "partly seen" because its coefficient appeared in the M8-C2 five-score model); the diamond is this track's primary
test; the filled circle is the pre-registered IMPC secondary; the triangle is post hoc. Within-AMC IMPC is not
assessable (4 events in 158 genes, M8-C2 S4; not recomputed here). Each row states genes / events.

## Reading

1. **The confirmatory test of the cartilage route failed.** Using a mouse label nobody had inspected for this
   predictor, chondrocyte specificity does not detectably predict spine curvature among disease genes outside the two
   lists (OR 1.10, 0.91–1.32). The HPO-based hint (OR 1.17 on overlapping genes) is therefore not confirmed by the
   literature-curated mouse label.
2. **The formal two-route test is not supported.** The muscle–tendon side behaves as predicted (stronger within AMC
   genes), but that side was already known. The cartilage side does not: the chondrocyte slope is, if anything,
   slightly larger within AMC genes than outside them. The data do not show two routes split between gene sets.
3. **One literature-independent hint remains.** In the IMPC systematic screen, chondrocyte specificity predicts a
   significant spine-curvature call among genes outside the lists (OR 1.23, 1.02–1.47; one-sided p = 0.024), and K
   does not. This is a pre-registered secondary result with 57 events, uncorrected (q = 0.23 across 16 secondary
   tests), and the failed hearing control shows that the chondrocyte score can pick up associations beyond its target.
   It is a hypothesis for an independent test (a later IMPC release, or another species), not a finding.
4. **A different structure is suggested, within AMC genes, and it is not confirmed.** There, curvature that comes with a
   muscle phenotype tracks K, and curvature without a muscle phenotype tracks the chondrocyte score (S4, partly seen,
   uncorrected). If real, the two routes would coexist within the contracture genes rather than separate contracture
   genes from other disease genes. This needs its own pre-registered test and must not be presented as a result.
5. **Common-variant AIS genetics shows no gene-level link** to either specificity score in the lead study, with tight
   intervals (about ±0.015 SD of gene score per SD of specificity). The gene scores are not LD-aware, so this does not
   contradict published LD-aware cell-type heritability analyses, which use different methods and tissues.

## Deviations from the pre-registration

- The composition of the q-value family was fixed in the code after the pre-registration was saved and before the
  first run. The pre-registration said only "Benjamini–Hochberg q over this family". Family: S1; S2 omnibus; S3 joint
  test and both interaction terms; the four outside-lists S4 models; S5; the six S6 main models (3 studies × 2 scores).
  Not in the family: components (S2 per-score terms, S3 slopes), the pre-registered sensitivities (S5b, S6a–c, S7a–b),
  the within-AMC S4 rows (partly seen) and the figure-only estimates (S8).
- The within-AMC IMPC entry of the figure uses the M8-C2 S4 count (4 events in 158 genes); it was not recomputed.
- Post hoc analyses PH1–PH3 were not pre-registered.
- No new data were downloaded. `tr_raw_inputs.tar.gz` holds copies of the kit and M3 input files larger than 1 MB that
  the script reads, with their sha256 (`tr_inputs_sha256.csv`); all hashes match those in the pre-registration.
- The R5 exclusion was kept: no contrast between intersection genes and AMC-only genes was computed or inspected on any
  label. AMC membership in S3 pools both groups.

## Limits

1. The primary universe is the universe of M8-C2 S7 and overlaps heavily with the M8-C1 universe whose HPO label
   generated the hypothesis. The mouse label is a new measurement on largely the same genes, not on new genes.
2. Power: 80% only for OR ≥ about 1.29 in the primary test; the interaction test (S3) and the IMPC test (57 events) have
   less. A null result does not exclude a small cartilage effect.
3. The hearing negative control failed (OR 1.13). Positive chondrocyte associations may be partly inflated by residual
   ascertainment or broad pleiotropy that the covariates do not absorb.
4. MGI labels are literature-curated; mouse models are made preferentially for disease genes and examined for the human
   phenotype. IMPC is systematic but small, and 36 of its 57 events fall in genes without an HPO annotation.
5. Mouse spine curvature is mostly kyphosis and often accompanies muscle weakness; it is a proxy for, not the same trait
   as, human scoliosis. Lateral curvature alone had 11 events and could not be tested.
6. The atlas measures embryonic limb cells (weeks 5–9), not vertebral or intervertebral-disc cartilage, sclerotome or
   notochord.
7. The AIS GWAS gene statistics are not LD-aware; standard errors do not fully account for correlation between
   neighbouring genes (block clustering widened them by 5–13% across the three studies). Common variants may act differently from the
   rare variants of Mendelian disease genes.
8. Results are research findings, not validated for clinical use.

## Files

- `tr_preregistration.md` — design, saved before any outcome join.
- `tr_results.csv` — every estimate (id, role, seen status, universe, outcome, predictor, n, events, effect, CI, p, q).
- `tr_counts.csv` — genes at each filter of every universe. `tr_gene_labels.csv` — per-gene mouse labels and scores
  for the outside-lists and AMC universes (no intersection/AMC-only field).
- `tr_analysis.py` — standalone script; reproduces every number from the kit and the M3 gene-level tables.
- `tr_test_invariants.py` — 14 invariant checks; `tr_pytest_log.txt` — 14 passed, 0 failed, 0 skipped.
- `tr_fig_two_routes.png`, `tr_fig_two_routes.pdf` — figure. `tr_raw_inputs.tar.gz`, `tr_inputs_sha256.csv` — raw inputs.
