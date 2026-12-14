# High-novelty tracks A–D: integrated summary (2026-11-30)

Four parallel analyses, each with a design saved before any outcome was joined to a predictor (checked by the lead:
every pre-registration artifact was saved before its results artifacts). All are research findings on public data,
not validated for clinical use. The comparison of intersection vs AMC-only genes on animal labels was not computed in
any track (reserved for roadmap step M17; the four analysis scripts were checked for it).

## Pre-registered primary tests

| Track | Question | Result | Verdict |
|---|---|---|---|
| A, penetrance atlas | Does scoliosis penetrance differ across the 11 mechanism categories? | chi-square 18.93, 11 df, p = 0.062 (333 genes, 2,101 of 5,880 patients) | not supported |
| B, two-route model | Outside the Latypova lists, does chondrocyte specificity predict mouse spine curvature? | OR 1.10 per SD (95% CI 0.91–1.32), one-sided p = 0.18 (3,572 genes, 99 events) | not supported |
| C, cross-species | Do zebrafish orthologues of AMC genes show spinal curvature more often than those of other disease genes? | OR 1.53 (0.76–3.08), one-sided p = 0.13 (1,431 genes, 58 events) | not supported |
| C, part 2 | Among mouse curvature genes, do AMC genes more often carry a muscle or neuromuscular co-phenotype? | 45 of 66 (68%) vs 82 of 142 (58%); OR 1.68 (0.90–3.15), one-sided p = 0.049 | supported, marginal |
| D, gene prediction | Does a model on 2022 knowledge rank genes that later gained a scoliosis annotation better than publication count plus annotation depth? | AUROC 0.753 vs 0.649; difference +0.104 (0.071–0.139), p = 0.0005 (3,677 genes, 129 gains) | supported |

Lead's independent recomputation: track B primary (OR 1.096, 0.910–1.321) and track D AUROCs (0.7528, 0.6487)
reproduce from the saved files; track A group means and track C raw proportions agree with the saved tables.

## What each track adds

**A. Penetrance atlas** ([pa_results.md]({{artifact:97dfbca7-9fd7-4ee4-8ab5-7c3bbf429024}}); tables [pa_scoliosis_penetrance_atlas_gene.csv]({{artifact:2c616ad2-3296-4540-a23f-f0314d402b15}}),
[pa_scoliosis_penetrance_atlas_gene_disease.csv]({{artifact:05a982b9-9acb-44e3-9a27-33d28c9b22ad}})).
- 612 genes now have a measured scoliosis frequency with an interval; most single-gene estimates are imprecise.
- Secondary: AMC-list genes have higher penetrance than other genes (0.465 vs 0.344; OR 1.62, p = 0.0004), and penetrance
  rises with chondrocyte specificity (OR 1.24 per SD, p = 0.0005; similar inside and outside the AMC list) but not with
  muscle–tendon specificity (OR 1.07, p = 0.24). Uncorrected.
- Data-quality findings: single-patient reports almost always record scoliosis as present (0.97), frequency falls with
  cohort size (Spearman −0.54), only 16 explicit zeros are recorded where about 133 would be expected, and the
  phenotype database and the patient-record store mostly cite the same papers, so their agreement is not replication.
- The positive control failed, so the null primary is inconclusive, not evidence of equal penetrance.

**B. Two-route model** ([tr_results.md]({{artifact:0a58d68b-b537-45d8-afe5-34af262a3c22}})).
- The cartilage route is not confirmed on the literature-curated mouse label, and the formal test of "muscle–tendon
  within contracture genes, cartilage elsewhere" is not supported: the chondrocyte slope is not steeper outside the lists.
- One literature-independent hint: in the systematic mouse knockout screen, chondrocyte specificity predicts a
  spine-curvature call outside the lists (OR 1.23, 1.02–1.47; one-sided p = 0.024; q = 0.23 over 16 secondary tests).
- A negative control failed (chondrocyte score vs mouse hearing phenotypes, OR 1.13), so chondrocyte associations can
  reflect more than their target.
- Hypothesis for a new test: within contracture genes, curvature with a mouse muscle phenotype tracks the muscle–tendon
  score (OR 1.78) and curvature without one tracks the chondrocyte score (OR 1.43). Partly seen data, uncorrected.
- AIS GWAS gene statistics show no link to either score (not LD-aware).

**C. Cross-species** ([xs_results.md]({{artifact:2c373f65-3cfa-4065-ac9e-7fe0b8a5232d}}); typology [xs_mouse_curvature_typology.csv]({{artifact:c809b46f-c1d7-45f5-ab67-bca4b8733cd9}})).
- Zebrafish does not replicate the mouse result: 10 of 158 AMC genes (6.3%) vs 48 of 1,273 (3.8%). In the same genes the
  mouse odds ratio is 5.33 (3.27–8.70). The claim that contracture genes are conserved spinal-curvature genes therefore
  rests on the mouse label alone.
- Mouse curvature is mostly kyphosis (79% of AMC curvature genes), and most curvature genes in both groups carry a muscle
  or neuromuscular co-phenotype, consistent with curvature that follows weakness.

**D. Gene prediction** ([gp_results.md]({{artifact:f096bb9c-7b43-4b2b-98b2-a191c66d93f1}}); forward list [gp_forward_predictions_2026.csv]({{artifact:6182ecc0-d854-40b6-a980-d5b6ee6c2ff8}})). Roadmap M15, run early.
- The gain comes from the baseline phenotype profile (musculoskeletal, vertebral, joint hypermobility); mouse labels and
  fetal cell-type specificity add little. Leak checks and a permutation control passed.
- Practical size: 10 of the top 50 ranked genes gained the annotation (20%, against 3.5% by chance); AUPRC 0.118.
- Within AMC-list genes the model ranks only modestly (AUROC 0.577, 17 gains).
- A forward ranking of 4,047 genes without a scoliosis annotation is frozen with a timestamp for checking against future
  releases. Top five: GLI3, VCP, COL11A1, SATB2, PLAA.
- Consequence for earlier steps: missing scoliosis annotations are predictable, so "not annotated" is not "no scoliosis".

## Reading across tracks
1. One confirmed, checkable result: unrecognised scoliosis genes can be predicted ahead of curation (D).
2. One resource: the penetrance atlas, with its biases documented (A).
3. One recurring but unconfirmed signal: chondrocyte specificity is positively related to scoliosis on four labels
   (human annotation outside the lists, penetrance, systematic mouse screen, curated mouse label; odds ratios 1.10–1.24),
   but its pre-registered confirmatory test failed and one negative control failed.
4. Two ideas narrowed: the two-route split by gene set is not supported (B), and the cross-species link is mouse-only (C).

## Declared deviations and post hoc analyses (complete list from the tracks)
**A — penetrance**
- GO mapping by UniProt accession only (M0 also used a symbol fallback); GO release current, possibly not the M0 release.
- Secondary S5 run in two forms (536 and 1,101 genes); the design wording literally describes the second.
- Two Entrez IDs without an HGNC mapping are in the atlas with a blank ID and excluded from all tests.
- Post hoc, after results: joint and stratified chondrocyte models (PH1); a single-gene-disease summary, which shows the
  high pooled frequency in large cohorts (0.51) is driven by one disease entry repeated across 10 genes (0.33 without it).

**B — two routes**
- The 16-test correction family for secondary tests was fixed in code after the design was saved and before the first run.
- The within-AMC IMPC figure entry reuses the M8-C2 count (4 events in 158 genes); not recomputed.
- Post hoc, after the first run: PH1 (K in the IMPC screen, OR 0.94), PH2 (IMPC result adjusted for pleiotropy, OR 1.23),
  PH3 (hearing control adjusted for a cartilage phenotype, OR 1.12; the control failure is not explained by cartilage).
- Sensitivity S7b (lateral curvature only) not assessable: 11 events against a pre-registered minimum of 20.
- No new downloads; its raw-input archive holds copies of kit files.

**C — cross-species**
- S5b (BROAD outcome with morpholino evidence) added at coding time, not in the design; exploratory.
- Post hoc PH1–PH4 added after the primary result (same-gene mouse comparison; mouse–zebrafish gene agreement; late
  examination rates; primary within late-examined genes).
- The Part 2 typology result (one-sided p = 0.049) does not survive adding the M0 covariates.
- Two downloaded files were archived but not used; the purl.obolibrary.org host was approved by the user mid-run.

**D — prediction**
- Baseline is February 2022, the earliest release with gene files.
- Mouse features use only rows with a PubMed ID (64,233 of 283,823 rows are undated and were never used).
- Five baseline Entrez IDs without a current HGNC entry (non-coding loci) were dropped.
- The baseline contracture branch uses 5 of the kit's 6 root terms (HP:0034392 is absent from the 2022 ontology);
  inheritance flags come from OMIM rows only.
- The publication-count file was not repacked into the track's raw archive (it is in the pipeline cache; checksum recorded).
- The figure was drawn from saved result files outside the standalone script.
- The permutation control used one repeat of 5-fold cross-validation per permutation, as pre-registered (primary: 10).
- Post hoc: 58 of 129 gains were re-annotations of an already linked disease and 71 were new gene–disease links; the
  model's advantage is similar in both (+0.105 and +0.103).

Designs: [pa_preregistration.md]({{artifact:1d870225-758d-47f3-a469-f61d383cff22}}), [tr_preregistration.md]({{artifact:16a4c8f0-3a8c-48a0-9eaa-ee247fd332be}}), [xs_preregistration.md]({{artifact:84c59283-1824-426d-b2fa-c0b4feff6e7c}}), [gp_preregistration.md]({{artifact:b63c2f5e-fcb3-45fb-ae83-c3c30923b19e}}).
Scripts: [pa_analysis.py]({{artifact:3b75e87d-dd6b-4157-a8b4-00a0319c7414}}), [tr_analysis.py]({{artifact:b7585061-2c81-4a8b-8060-575f157f2e9d}}), [xs_analysis.py]({{artifact:3afa029d-cac3-40a0-ae39-b0606e4c952c}}), [gp_analysis.py]({{artifact:18db0b62-e490-4f52-b8de-747cae85f17a}}).
