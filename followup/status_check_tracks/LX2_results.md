# LX2 — second version of the scoliosis extraction, tested on fresh papers (results)

All extracted values in this track are **machine-extracted** (a language model reading open-access papers). They are a
method test, not curated data, and must not be used as clinical information. No atlas was built and no penetrance
estimate is given.

## Deviations from the task (read first)
1. **70 fresh pairs, not 90.** The stratum "no scoliosis observed, at least one excluded" (S2) had only 10 eligible
   open-access pairs in the whole pool; all 10 were taken, as the task allows. Strata: S1 30, S2 10, S3 30. The primary was
   still assessable (22 truth-positive, 48 truth-negative pairs).
2. **Development ran on 10 of the 25 chosen v1 pairs, with 0 revisions.** The fresh papers are long (about 1.24 million
   input tokens estimated), so the budget rule fixed in the design allowed only 132,619 development tokens. The design
   requires every revision to run on all 25 pairs, so no revision was possible. One check run of prompt v2a on 10 pairs
   (106,273 tokens) was made, and v2a was frozen unchanged, although the check run showed one failure (below).
3. **Added before the fresh run, after the development check** (disclosed in [LX2_frozen_config.md]({{artifact:d162ec4f-553a-485c-ab84-e532636e731e}})):
   secondary K10 (explicit absences counted only when a verified quote names scoliosis or the spine), and the fixed
   order and budget rule for the supplementary step K9.
4. **K9 ran on 12 of the 14 eligible pairs** (budget rule). 7 of the 21 flagged pairs had no spreadsheet or Word table
   in their supplement (PDF or images only), so they were not eligible. K9 cost 681,892 tokens against an estimate of
   576,333, because spreadsheet text is denser in tokens than prose. The session total, 1,993,470 tokens, is just under
   the ~2 million ceiling, so no further model calls were possible.
5. **Adjudication used a fourth class, added during adjudication (post hoc):** "not in supplied text (supplement or
   image)". Most disagreements fit none of the three pre-set classes.
6. **Post hoc analyses** (labelled as such below): primary and K1 split by the extraction's own supplement/image flag;
   primary and K1 with the K9 outputs substituted.
7. K3 "without cohorts above 100 individuals" is identical to "all pairs": no fresh pair has more than 100 curated
   individuals (largest 80). For K1 I used the v1 assessability rule (at least 10 truth-positive and 10 truth-negative
   pairs); the task gave no K1 rule.
8. Before the design was written I printed part of one fresh-pool record (ESAM, PMID 36996813) while checking the file
   format. That pair was not drawn into the sample.

## Terms
*Paper–gene pair*: one paper's patients with a variant in one gene. *Curated truth*: the hand-curated Phenopacket Store
0.1.27 record of the same paper and gene. Per individual it is *observed* (scoliosis recorded present), *excluded*
(recorded absent) or *not recorded*. *Sensitivity*: share of truth-positive pairs the extraction also calls positive.
*Specificity*: share of truth-negative pairs it also calls negative. *Verified quote*: a passage returned by the model that
is found word for word in the paper text. *Wilson interval*: a 95% confidence interval for a proportion. *Frequency rule*:
when a paper reports "k of n" patients with scoliosis, the other n−k count as absent. *General negative*: a negative
statement that does not name scoliosis or the spine, e.g. "no skeletal abnormalities".

## How it was done
- Design: [LX2_preregistration.md]({{artifact:d88375b1-d832-4ae8-b006-3ccf2ec75ad3}}), saved 2026-11-30T16:30:24Z. That was before sampling, before any
  extraction and before any fresh truth value was computed. Development record: [LX2_dev_log.md]({{artifact:b4ebd57c-169f-41c8-bbac-d94c948462c8}}). The
  configuration was frozen at 16:46:21 UTC. The single fresh run took place 16:47–16:48 UTC, and its outputs were saved as
  [lx2_fresh_outputs.jsonl.txt]({{artifact:c194c9e5-7a94-483f-9610-f9def05286ea}}). The K9 outputs were saved as [lx2_k9_outputs.jsonl.txt]({{artifact:deacdf20-1555-48d6-8d84-055feee31b61}}). The
  sealed truth was opened at 16:56:29 UTC.
- Handling check: my parser reproduced PMID, HGNC ID and scoliosis status for all 1,807 individuals of
  `patient_level_records.csv` (208 observed, 518 excluded, 1,081 not recorded; 0 mismatches).
- Candidate pool: 1,477 paper–gene pairs (1,462 papers, 620 genes). These are papers not used in v1 and genes not among
  the 79 v1 genes. **556 of the 1,462 candidate papers (38.0%) are open access with a PMCID** in Europe PMC. That gave one
  pair per paper (556 pairs), stratified by script with seed 20261201. Two texts failed to download and were replaced by
  the next pair of the same stratum. Sample: [lx2_fresh_sample.csv]({{artifact:a5f4b17c-6668-42c5-8b15-7d550f506721}}) (no truth columns).
- Extraction: prompt v2a ([lx2_extract.py]({{artifact:b803ea50-a7c8-4241-abae-8a3695bfc696}})), the platform reasoning model (`claude-sonnet-5`, the same as
  v1), one call per pair. Its rules:
  - Presence logic as in v1.
  - Three separate absence fields: explicit, from-frequency, general-negative.
  - Atlas absent count = explicit + from-frequency. General negatives are reported but never counted.
  - Every count needs a verified quote.

## PRIMARY TEST: not supported
Pair-level "at least one individual with scoliosis absent", extraction against curated truth (at least one individual
excluded), 70 fresh pairs:

| | curated: ≥1 excluded | curated: none excluded |
|---|---|---|
| extraction: absent call | 9 | 2 |
| extraction: no absent call | 13 | 46 |

- Sensitivity 9/22 = 0.409 (95% CI 0.233–0.613); specificity 46/48 = 0.958 (0.860–0.988).
- The gate was sensitivity ≥ 0.75 and specificity ≥ 0.85. Specificity passes; sensitivity fails by a wide margin.
  **Verdict: not supported.**
- Re-weighted to the pool's stratum sizes (K7): sensitivity 0.413, specificity 0.965.

## Secondary results (uncorrected)
- **K1, presence (replication of the v1 primary): not replicated.** Sensitivity 19/30 = 0.633 (95% CI 0.455–0.781); specificity
  39/40 = 0.975 (0.871–0.996). Gate 0.85 / 0.85: not met (v1 had 13/13 and 59/61). After adjudication (one curation gap reclassified):
  sensitivity 0.645, specificity 1.000.
- **K4, adjudication.** Read by me, the analyst who built the method; not an independent clinician; not blind to the
  curated record. Every disagreement was read: 12 for K1 and 15 for the primary
  (fewer than 20, so no sampling); file [lx2_adjudication.csv]({{artifact:36ddfc03-2dbe-44d1-a555-1360dfaf0f54}}).
  - K1: extraction error 0; curation gap 1 (DDX59: the text
    states "thoracic right convex lateral scoliosis"); ambiguous 1 (SON: a combined row
    "Scoliosis/kyphosis" marked +); not in supplied text 10.
  - Primary: extraction error 2; curator inference 2;
    ambiguous 1; not in supplied text 10.
  - The two primary extraction errors: FGF4, where the model joined a table header and a cell into one "quote", so the
    quote check removed a correct absent call; and NR6A1, where spine X-ray entries listing vertebral findings without
    the word scoliosis were counted as explicit absences, against the prompt rule.
  - In 10 of 15 primary and 10 of 12 K1 disagreements, the paper text contains no scoliosis statement for the gene's
    patients at all; the per-patient data are in supplementary tables or image-only tables, which the curators used.
- **K2, individual level.** 25 of 136 curated
  exclusions were recovered (v1: 100 of 291; different papers). All recovered exclusions came from explicit statements.
  The frequency rule produced **0** absences on fresh pairs (0 of 70 pairs). The model returned frequency quotes in some
  pairs but correctly declined to apply them: the denominators mixed new with previously published patients, or were
  composite ("27 of 37 with skeletal defects such as scoliosis, pectus excavatum, ...").
- **K3, counts.** Number of individuals equals the curated number in 48 of 70 pairs (Spearman
  0.90). Present count is exact in 55 of 70 (extracted total 35
  against 60 curated). Absent count is exact in 54 of 70 (extracted
  31 against 136 curated; Spearman 0.39).
- **K5, quotes and fields.**
  - 71 of 74 quotes were verified (present 34/34,
    explicit 16/18, frequency
    8/9, general 13/13).
  - The general-negative field was used in 8 pairs (39 individuals).
  - 11 of 16 verified explicit-absent quotes name
    scoliosis or the spine.
  - Category counts add up to the number of individuals in 57 of 70.
  - 21 of 70 pairs were flagged by the model as having patient data only in
    supplements or images.
- **K6, general negatives counted:** sensitivity 0.409, specificity 0.792. Counting them
  adds 8 false positives and no true positive, so keeping them out of the absent count is right.
- **K7, by stratum.** Sensitivity: S1 5/12 = 0.417 (95% CI 0.193–0.680), S2 4/10 = 0.400 (95% CI 0.168–0.687). Specificity: S1 17/18 = 0.944 (0.742–0.990), S3 29/30 = 0.967 (0.833–0.994).
- **K8, without the quote requirement.** Primary: sensitivity 0.455, specificity 0.938.
  K1: sensitivity 0.633, specificity 0.975.
- **K10, explicit absences only with a scoliosis/spine word in the quote:** sensitivity 0.409,
  specificity 0.979. One false positive (NR6A1) is removed; nothing else changes.
- **K9, supplementary tables (exploratory).** 12 flagged pairs were re-run with spreadsheet/Word
  supplement tables appended.
  - 5 presence calls changed, all towards agreement with curation.
  - 1 absence call changed, towards agreement.
  - With these outputs substituted (post hoc): primary sensitivity 0.455, specificity 0.958;
    K1 sensitivity 0.800, specificity 0.975.
- **Development check (10 v1 pairs, truth already known).** The frequency rule was applied consistently in all three
  cohort papers. v1 had no verified absent call in two of them: TGFB3 was left "not stated", and the TGFBR1 count of 2
  had no quote (the development log's wording "left not stated" is imprecise for TGFBR1). The general-negative separation failed in 2 of 2 test
  pairs ("no ... skeletal system abnormalities" and a "Skeletal anomaly: None" column were put in the explicit field).
  Presence calls were identical to v1.

## Post hoc (exploratory; chosen after the results were seen)
Split by the extraction's own flag "patient data only in supplements or images". This flag is set by the model for every
pair, independently of truth.

| subset | primary sensitivity | primary specificity | K1 sensitivity | K1 specificity |
|---|---|---|---|---|
| not flagged (n=49) | 9/11 = 0.818 (95% CI 0.523–0.949) | 36/38 = 0.947 (0.827–0.985) | 16/17 = 0.941 (95% CI 0.730–0.990) | 31/32 = 0.969 (0.843–0.994) |
| flagged (n=21) | 0/11 = 0.000 (95% CI 0.000–0.259) | 10/10 = 1.000 (0.722–1.000) | 3/13 = 0.231 (95% CI 0.082–0.503) | 8/8 = 1.000 (0.676–1.000) |

Where the patient data are in the text, both calls work at about the level of the gates; the intervals are wide (11
truth-positive pairs for the primary). The failure is concentrated in papers whose data sit in supplements or images.

## What works, what does not
- **Works:** reading explicit statements and table entries in the text. Quotes are almost always verbatim (96%).
  Specificity is high for both presence and absence. Counting general negatives is correctly harmful and should stay out.
  The frequency rule is applied consistently when a clean "k of n" for the new patients exists (development check).
- **Does not work:** papers that keep patient-level data in supplementary files or image tables. In the fresh sample
  these are 21 of 70 pairs (30%), including 13 of the 30 curated scoliosis-positive pairs and 11 of the 22
  curated-absent pairs. They are mostly recent cohort papers: median publication year 2024 against 2021 for the other
  pairs, and median 15 curated individuals against 3. Parsing spreadsheet supplements recovered part of this (K9), but
  PDF supplements and images were not read.
- **Does not work:** the separation of general skeletal negatives from scoliosis-specific negatives (development check;
  5 of 16 fresh explicit quotes do not name the spine). Other weak points: quote formatting for table cells (FGF4), and
  vertebral findings treated as absence (NR6A1).
- **Not tested on fresh papers:** the frequency rule, which never applied there.

## What an atlas built with v2 could and could not claim
- It could list, per gene, papers whose main text states scoliosis present (high specificity) and explicit absences with
  verbatim quotes, labelled machine-extracted.
- It could not claim complete denominators. On fresh papers about one in five curated exclusions was recovered, and
  absence calls missed 13 of 22 curated-absent pairs. Without supplement reading (including PDF) and a fix for general
  negatives, any "k of n" built from extracted values would undercount absences and bias penetrance upward. So no
  penetrance estimate should be published from it.
- Coverage: only open-access papers (38% of candidate papers here; 33% in v1), and only what is in the article XML.

## Cost
- Fresh run: 1,153,793 input and 51,512 output tokens for 70 papers. Mean
  16,483 input tokens per paper (median 14,215, max 49,918), plus about
  736 output tokens: about 17,000 tokens per paper, against about 10,000 in v1, because the fresh
  papers are longer.
- Appending supplements raised the cost to about 57,000 tokens per re-run paper.
- Development check: 106,273. Session total: 1,993,470. Ledger: [lx2_token_ledger.csv]({{artifact:781fa88c-d787-4c1c-a9eb-835932911bd3}}).

## Limits
- 22 truth-positive pairs for the primary, so the intervals are wide. Strata were sampled 30/10/30, not in pool proportions
  (pool-weighted estimates are given in K7).
- The curated truth is incomplete (one curation gap) and partly inferred (two exclusions with no textual basis), so
  agreement with it is not accuracy.
- Adjudication was done by the method's author, not blind. The "not in supplied text" class is post hoc.
- Model outputs are not deterministic; the saved outputs are the record of this run.
- Only 10 development pairs were run, with no revision.
- Research findings only; not validated for clinical use; no clinical recommendation.

## Files
- Pair-level table with quotes and curated counts: [lx2_fresh_scored.csv]({{artifact:3f64bf8d-af60-4d32-859d-d003ee567244}}); all analyses:
  [lx2_results.csv]({{artifact:a3287107-d2f9-4e1e-a581-1ee0172416b6}}).
- Truth (opened only after the outputs were saved): [lx2_fresh_truth.csv]({{artifact:06214b1c-58dd-4623-b80e-433964cc2823}}).
- Code: [lx2_score.py]({{artifact:d8f9d3b9-d6a8-4e06-8f95-6f9452f13611}}), [lx2_truth.py]({{artifact:33c75106-60cc-49c3-8d5f-e0ec76530cce}}), [lx2_sample.py]({{artifact:a1a51694-0465-4fdd-8909-a71bad6ffd58}}),
  [lx2_supp.py]({{artifact:468c2c22-8cd8-4f10-b1d9-2a5d80ab21bd}}); tests [test_lx2.py]({{artifact:f5a95f89-45e9-44b5-a56a-b9b462ba65d9}}) (13 passed, 0 skipped).
- Texts used (full text and parsed supplements): [lx2_texts_bundle.tar.gz]({{artifact:4ce4d9c0-511f-44e2-a53b-b2d34230dacb}}).
