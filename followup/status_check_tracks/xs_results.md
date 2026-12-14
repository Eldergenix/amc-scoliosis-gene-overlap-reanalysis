# Track C (xs_) — cross-species link between contracture genes and spinal curvature: results

Design: [xs_preregistration.md]({{artifact:84c59283-1824-426d-b2fa-c0b4feff6e7c}}), saved 2026-11-30T05:27:59Z (UTC) before any outcome was joined to a human gene, the AMC list or a
predictor. Code: [xs_analysis.py]({{artifact:3afa029d-cac3-40a0-ae39-b0606e4c952c}}); every number below is read from its outputs
([xs_results.csv]({{artifact:d7dddea0-daa6-494e-beba-9c05f42222c3}}), [xs_counts.csv]({{artifact:3365d712-25d9-49f7-bd17-2b716b7c3aa5}}), [xs_zebrafish_proportions.csv]({{artifact:f12693e3-cd17-4f07-91a6-c92c91c55579}}),
[xs_mouse_class_proportions.csv]({{artifact:c00e3990-7165-4bc5-83bc-b9d4db2339c2}})). Invariant tests: [xs_test_invariants.py]({{artifact:71ab1ace-de8e-4236-8f59-78f4f0e4cf79}}) — 22 passed in 88.41s (0:01:28), 0 skipped.
These are research findings, not validated for clinical use; nothing here is a clinical recommendation.

**Terms.** *AMC* (arthrogryposis multiplex congenita): congenital contractures of several joints; "AMC genes" are the 441 genes of the
Latypova et al. (2021) AMC list (439 are protein-coding here). *Orthologue*: the corresponding gene in another species; zebrafish often have two
copies (*co-orthologues*) because of a genome duplication in teleost fish. *Odds ratio (OR)*: how much higher the odds of the phenotype are
for AMC genes than for other genes after adjustment (1 = no difference). *Firth regression*: logistic regression with a small-sample bias
correction. *One-sided p*: the probability of an OR at least this far above 1 if the true OR were 1. *Morpholino*: an injected antisense
reagent that knocks a gene down transiently and is known to cause non-specific body-axis defects. *F0 crispant*: an injected embryo carrying
mosaic CRISPR mutations. *Annotation depth*: the number of distinct phenotype statements recorded for a gene (a proxy for how much it has been
studied). *Wilson interval*: a 95% confidence interval for a proportion.

## Result — primary test: not supported
Universe: 1,431 protein-coding disease genes (HPO-annotated or on the AMC list) whose zebrafish orthologue has a phenotype from a stable
mutant allele (morpholino and F0-crispant evidence excluded; control conditions), with complete covariates; 158 are AMC genes.
Outcome STRICT (post-embryonic curvature of the vertebral column or axial skeleton, or whole-body curvature from 14 days post fertilisation):
58 genes.

- Raw proportions: AMC genes 10 of 158 (6.3%); other disease genes 48 of 1273 (3.8%).
- Adjusted for coding length, publication count, tissue specificity, constraint (LOEUF) and zebrafish annotation depth:
  **OR 1.53 (95% CI 0.76–3.08), one-sided p = 0.13** (two-sided 0.26).
- Pre-registered criterion: one-sided p < 0.05. **Verdict: not supported.** The test was assessable (all 'not assessable' thresholds met:
  ≥ 500 genes, ≥ 30 events, ≥ 50 AMC genes, ≥ 5 events per group).
- The estimate points the same way as in mouse but is much smaller. The upper confidence limit (3.08) lies below the mouse
  estimate computed in the same genes (5.33; post hoc PH1 below). A moderate effect (OR about 2–3) cannot be excluded; the
  design had about 60% power at OR 2 (pre-registration, section 7).

## Controls
| Analysis | Genes | Outcome = 1 | OR (95% CI) | Two-sided p | One-sided p |
|---|---|---|---|---|---|
| Positive control: zebrafish skeletal-muscle phenotype | 1,431 | 190 (51 of 158 AMC) | 3.87 (2.62–5.73) | 1e-10 | 5e-11 |
| Negative control: zebrafish liver phenotype | 1,431 | 204 (29 of 158 AMC) | 1.35 (0.86–2.13) | 0.20 | 0.099 |
| Negative control: zebrafish pigment-cell phenotype | 1,431 | 98 (5 of 158 AMC) | 0.40 (0.17–0.97) | 0.024 | 0.99 |

The positive control behaves as expected (AMC genes, many of them muscle genes, have zebrafish muscle phenotypes far more often). Neither negative
control shows OR > 1 at one-sided p < 0.05 (the liver control points upward, OR 1.35, one-sided p = 0.099).
The zebrafish label therefore can detect a true AMC-linked phenotype, and AMC genes are not simply annotated more often for every organ.

## Secondary (pre-registered, uncorrected)
| Analysis | Genes | Outcome = 1 | OR (95% CI) | Two-sided p | One-sided p |
|---|---|---|---|---|---|
| S1: BROAD (embryonic curved body, trunk, tail or notochord) | 1,431 | 104 (8 of 158 AMC) | 0.55 (0.26–1.15) | 0.090 | 0.95 |
| S2: M8 composite K (muscle + tendon specificity), within AMC genes | 158 | 10 | not assessable (events<20) | – | – |
| S3: one-to-one orthologues only | 1,062 | 48 (8 of 109 AMC) | 1.58 (0.73–3.44) | 0.27 | 0.14 |
| S4: evidence incl. F0 crispants | 1,583 | 61 (10 of 168 AMC) | 1.51 (0.75–3.03) | 0.27 | 0.14 |
| S5: evidence incl. morpholinos | 2,402 | 66 (11 of 257 AMC) | 1.35 (0.70–2.62) | 0.39 | 0.19 |
| S6: vertebral-column entities only | 1,431 | 48 (7 of 158 AMC) | 1.31 (0.59–2.91) | 0.53 | 0.26 |
| S7: without depth covariate | 1,431 | 58 (10 of 158 AMC) | 1.75 (0.88–3.49) | 0.13 | 0.067 |
| S8: adjusted for BROAD | 1,431 | 58 (10 of 158 AMC) | 1.75 (0.86–3.55) | 0.14 | 0.072 |
| S9: comparison = genes on neither Latypova list | 1,203 | 39 (10 of 158 AMC) | 2.31 (1.11–4.81) | 0.038 | 0.019 |
| S10: unadjusted | 1,431 | 58 (10 of 158 AMC) | 1.79 (0.90–3.56) | 0.12 | 0.059 |

- Every STRICT variant points upward (OR 1.31 to
  2.31); only S9 is below 0.05 one-sided
  (0.019, uncorrected, one of ten secondaries). S9 removes the scoliosis-only genes from the comparison group;
  those are human scoliosis genes and may curve more often in fish, which would make the primary comparison conservative (their own rate was not inspected).
- S1: embryonic body curvature (BROAD, known to be non-specific) is not more frequent in AMC genes with stable-mutant evidence
  (AMC 8 of 158 (5.1%) vs other 96 of 1273 (7.5%)).
- S2 was not assessable: 10 STRICT events among 158 AMC genes (threshold 20).

## Post hoc (defined after the primary result; exploratory)
- **PH1, same genes in mouse.** Among the 1,330 genes of the zebrafish universe that also have a characterised one-to-one mouse
  mutant, mouse spine curvature is strongly linked to AMC membership: 37 of 152 AMC genes vs
  56 of 1178 other genes; OR 5.33 (95% CI 3.27–8.70), two-sided p = 1.6e-10 (M0 covariates + mouse depth).
  The zebrafish null is therefore not explained by a different set of genes.
- **PH2, gene-level agreement of the two species' labels** (same 1,330 genes; mouse+/zebrafish+, mouse+/−, mouse−/+, mouse−/−):
  STRICT 7, 86, 47, 1190 (Fisher OR 2.06, p = 0.095);
  BROAD 3, 90, 87, 1150 (OR 0.44, p = 0.20).
  The two labels mark largely different genes.
- **PH3, ascertainment.** A non-curvature zebrafish phenotype recorded at ≥ 14 days post fertilisation (i.e. the fish were examined after the
  spine forms): AMC 78 of 158, other
  630 of 1273 (Fisher OR 1.00).
  **PH4:** the primary model restricted to such late-examined genes gives OR 1.51 (95% CI 0.70–3.29), one-sided p = 0.15.
  Less frequent late-stage examination of AMC-gene mutants does not explain the null.

## Part 2 — mouse curvature typology (pre-registered Part 2 test)
208 disease genes have a one-to-one mouse orthologue with spine curvature (MP:0004174 branch): 66 AMC genes and
142 others (the same counts as M8-C2's post hoc comparison). Per-gene classes: [xs_mouse_curvature_typology.csv]({{artifact:c809b46f-c1d7-45f5-ab67-bca4b8733cd9}}).

| Co-phenotype class (mouse) | AMC curvature genes | Other curvature genes |
|---|---|---|
| Muscle | 35 of 66 (53.0%) | 64 of 142 (45.1%) |
| Neuromuscular junction, motor neuron or peripheral nerve | 25 of 66 (37.9%) | 50 of 142 (35.2%) |
| Muscle or neuromuscular (test outcome) | 45 of 66 (68.2%) | 82 of 142 (57.7%) |
| Skeletal malformation other than curvature | 43 of 66 (65.2%) | 105 of 142 (73.9%) |
| — of which vertebral | 25 of 66 (37.9%) | 49 of 142 (34.5%) |
| Connective tissue or tendon | 10 of 66 (15.2%) | 9 of 142 (6.3%) |
| None of these | 5 of 66 (7.6%) | 13 of 142 (9.2%) |
| Kyphosis | 52 of 66 (78.8%) | 109 of 142 (76.8%) |
| Scoliosis | 17 of 66 (25.8%) | 26 of 142 (18.3%) |
| Lordosis | 4 of 66 (6.1%) | 23 of 142 (16.2%) |
| Curvature type unspecified only | 12 of 66 (18.2%) | 18 of 142 (12.7%) |

- **Part 2 test** (muscle or neuromuscular co-phenotype ~ AMC membership, adjusted for mouse annotation depth): OR 1.68 (95% CI 0.90–3.15),
  one-sided p = 0.049 (two-sided 0.099). **Verdict: supported at the pre-registered threshold, but
  marginal**: the interval includes 1 and p sits just below 0.05.
- Secondary: with the four M0 covariates OR 1.56 (95% CI 0.81–3.01), one-sided p = 0.085; muscle class alone OR 1.42
  (one-sided p = 0.12); neuromuscular class alone OR 1.23 (one-sided p = 0.25).
- Descriptively, mouse curvature is mostly kyphosis in both groups, and most curvature genes of either group carry a muscle or neuromuscular
  co-phenotype. Connective-tissue/tendon co-phenotypes are more frequent among AMC curvature genes (not tested).

## Figure
![Cross-species curvature results]({{artifact:37c6e2a4-76cd-4da6-b9af-7ffa84e7c534}})
[xs_fig_cross_species.pdf]({{artifact:9da96e94-a9c6-477c-bac2-89f6b349fb9a}}). (a) Proportion of disease genes whose orthologue shows the phenotype, with Wilson 95% intervals; mouse
n = 413 AMC / 4,223 other genes;
zebrafish n = 158 / 1,273. (b) Co-phenotype classes of the 208 mouse curvature genes (66 AMC, 142 other).
(c) Adjusted odds ratios for AMC membership; the diamond is the pre-registered primary test; "same genes" is post hoc PH1.

## Reading
1. The zebrafish data do not replicate the mouse association at the pre-registered threshold. The direction is the same, but the size is
   much smaller: OR 1.53 in zebrafish against 5.33 in mouse for the same genes, and the two intervals do not overlap
   (zebrafish upper limit 3.08, mouse lower limit 3.27; descriptive, not a formal test). The cross-species claim
   ("AMC genes are conserved spinal-curvature genes") is therefore not established; it rests on the mouse label alone.
2. Possible reasons, none tested here: mouse curvature is mostly kyphosis, which often follows muscle weakness or neuromuscular disease, and a
   fish supported by water may not develop the same posture; ZFIN records few adult phenotypes (STRICT has 58 events in
   1,431 genes) and its curation marks different genes (PH2). Differential late-stage examination is not the reason (PH3, PH4).
3. Within mouse curvature genes, AMC genes carry muscle or neuromuscular co-phenotypes slightly more often (Part 2 test marginally supported,
   not robust to the M0 covariates). This fits the reading that part of the mouse AMC-curvature link is curvature secondary to neuromuscular
   weakness, but the difference from other curvature genes is small.

## Deviations from the pre-registration
- S5b (BROAD outcome with morpholino evidence) was coded before any result was seen but is not in the pre-registration; it is exploratory:
  OR 1.49 (95% CI 1.08–2.06), one-sided p = 0.008. With morpholinos, embryonic curvature becomes AMC-associated,
  whereas with stable mutants it is not (S1); this is consistent with morpholino-related non-specific axis defects but was not tested.
- PH1–PH4 were defined after the primary result was seen.
- Not computed, as pre-registered (rule R5): no intersection vs AMC-only contrast on any zebrafish, mouse or IMPC label. The per-gene files
  ([xs_zebrafish_labels.csv]({{artifact:717c7b9b-73ac-4225-a84d-1e190192afab}}), [xs_mouse_curvature_typology.csv]({{artifact:c809b46f-c1d7-45f5-ab67-bca4b8733cd9}})) carry in_A only; they must not be used for that contrast
  before its own design is saved.
- Implementation detail: Wilson interval bounds are clipped to contain the point estimate (floating-point round-off at k = 0 or k = n); no
  reported value changed.

## Limits
- ZFIN and MGI annotations are curated from the literature; animal models are made and examined preferentially for human disease genes. The
  publication and depth covariates absorb this only partly. No systematic zebrafish vertebral screen was available.
- Zebrafish spinal curvature has many causes (muscle weakness, notochord sheath, cerebrospinal-fluid flow / Reissner fibre, bone mineralisation)
  and is a proxy for, not the same trait as, human scoliosis.
- STRICT has few events (58; 10 in AMC genes): moderate effects (OR 2–3) remain possible. Embryonic-lethal mutants
  cannot show post-embryonic curvature.
- Term lists and class definitions were fixed by name before any join, but other reasonable choices exist; the vertebral-only variant (S6) and
  evidence variants (S3–S5) were checked.
- Mouse typology classes are not exclusive and depend on how thoroughly each mouse was phenotyped; Part 2 has 208 genes.
- Raw downloads (ZFIN reports of 28 Nov 2026, ZFA, PATO) with sha256: [xs_raw_downloads.tar.gz]({{artifact:94232e79-86a5-4b34-a18c-bab8b9c96f8a}}), manifest
  [xs_raw_downloads_sha256.csv]({{artifact:7fd231cf-1f39-4160-93eb-3034e47919b8}}). The sandbox CA bundle lacked the SSL.com 2022 root used by zfin.org; TLS was verified with the
  Mozilla root store shipped in the environment (no verification was disabled).
