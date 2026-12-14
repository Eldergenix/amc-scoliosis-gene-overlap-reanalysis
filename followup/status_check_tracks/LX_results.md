# LX — pilot results: extracting scoliosis frequencies from open-access case reports

Design: `LX_preregistration.md` (saved 2026-11-30T14:47:47Z, before any extraction and before any paper-level curated
value was read). Frozen configuration: `LX_frozen_config.md` (saved before the test run). Scoring: `lx_score.py`;
all numbers below are read from `lx_results.csv`. Machine-extracted values; a method test, not a clinical resource.

**Terms.** *Paper–gene pair*: one paper's patients with variants in one gene. *Curated truth*: the hand-curated
Phenopacket Store record of the same paper. *Sensitivity*: share of curated scoliosis-positive pairs the extraction also
calls positive. *Specificity*: share of curated scoliosis-negative pairs it also calls negative. *Verified quote*: a
supporting passage the model returned that is found word for word in the paper text.

## Result: primary test SUPPORTED
On 74 test pairs (72 papers, never used for development), "at least one patient with scoliosis":

| | curated positive | curated negative |
|---|---|---|
| extraction positive | 13 | 2 |
| extraction negative | 0 | 59 |

- Sensitivity 1.000 (95% CI 0.772–1.000); specificity 0.967 (0.888–0.991).
  Both exceed the pre-set 0.85, with at least 10 curated positives and negatives, so the gate is met.
- The interval for sensitivity is wide because only 13 test pairs are curated positive.

## Secondary (uncorrected)
- **S1 adjudication.** Both disagreements are papers whose text states scoliosis in the gene's patient ("thoracolumbar
  kyphoscoliosis", EXTL3, PMID 28331220; "dextroscoliosis with lumbar hyperlordosis", TUBB2B, PMID 28966590) while the
  curated record has none. Read by the analyst (the agent; not an independent clinician; not blind), both are curation
  gaps, not extraction errors. Adjudicated: sensitivity 1.000 (0.796–1.000), specificity 1.000 (0.939–1.000).
- **S2 counts.** Scoliosis-present count equals the curated count in 67 of 74 pairs (Spearman 0.93; totals
  76 extracted against 69 curated). The number of individuals equals the curated number in 49 of 74;
  in 20 the paper describes more patients than were curated (totals 688 against 564). Without the
  two cohorts above 100 individuals: 67 of 72 exact for scoliosis counts.
- **S3 explicit absences: the weak part.** The curated store marks scoliosis as excluded for 291 individuals in
  15 pairs. The extraction returned a verified "absent" statement in 9 pairs (7 shared with the curated
  store, 2 new) and recovered 100 of the 291 curated exclusions. Two further "absent" calls had no verified
  quote and were not counted. Reasons seen: (i) cohort papers give "k of n had scoliosis" and the extraction left the
  remaining patients as "not stated" in two large cohorts (TGFB3, 32 curated exclusions; NF1, 97) while treating
  the same construction as "absent" in a third (NF1, 12): inconsistent; (ii) in the development set, curated
  exclusions had no explicit statement in the text, so part of the curated "excluded" is curator inference; (iii) some
  verified "absent" quotes are general negatives ("no skeletal abnormalities"), not the word scoliosis.
  The two new absences were read: one is a table row with a negative scoliosis entry for the gene's patient (ACTA1,
  PMID 30517146); one is "without spinal deformity" (TGFBR2, PMID 32528524).
- **S4.** 40 of 41 returned quotes were found word for word. In 8 of 74 pairs the model flagged that
  patient-level data sit only in supplementary files or images, which are not read.
- **S5.** Without the quote requirement the primary table is identical.

## Post hoc (exploratory)
- Of the 59 pairs both sources call negative, 47 texts never contain the string "scolio". In the other 12 the model's
  notes attribute the mention to background text, to a patient with another gene, or to an explicit absence. These
  notes were not checked one by one.

## What this means for a literature-based atlas
- Detecting whether a paper reports scoliosis in a gene's patients works, and the extraction found two positives and
  about 120 patients that the curated store does not hold for the same papers.
- Denominators are not solved. The atlas needs "absent" counts, and here the extraction recovered about a third of the
  curated ones. A second prompt version needs one stated rule for cohort frequency statements and a way to read
  supplementary tables, and it needs a fresh test set, because this one has now been used.
- Coverage: 89 of the 270 curated papers (33%) are open access. An atlas built this way covers the open-access
  literature only, which is its own selection.
- Cost: about 10,000 input tokens per paper (737,000 for the 74 test pairs).

## Limits
- 13 curated positives in the test set; 47 genes; all papers are ones a curator had already chosen.
- The curated truth is itself incomplete (shown by S1) and partly inferred (S3), so agreement with it is not accuracy.
- Adjudication was done by the analyst who built the method.
- Model outputs are not deterministic; the saved outputs (`lx_test_outputs.jsonl.txt`) are the record of this run.
- Supplementary files, image tables and non-open-access papers were not read.
- Research findings only; not validated for clinical use; no clinical recommendation.
