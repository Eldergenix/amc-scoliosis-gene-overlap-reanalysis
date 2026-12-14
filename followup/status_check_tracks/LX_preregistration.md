# LX — pilot: can scoliosis frequencies be extracted from open-access case reports? (design)

Written 2026-11-30T14:47:47Z, before any extraction was run and before any curated scoliosis value was read at paper level.
Research method test only; machine-extracted values are labelled as such and are never presented as curated data.

## What has been seen
- From `patient_level_records.csv` only the columns phenopacket_id, pmid, hgnc_id and symbol were read in this work
  (to list papers). The `scoliosis` column has not been read at paper level.
- Known beforehand, from `PATIENT_DATA_README.md`: totals over all 1,807 individuals (208 scoliosis observed, 518 excluded,
  1,081 not recorded) and per-gene totals for a few genes. No paper-level value.

## Material (fixed)
- Curated truth: Phenopacket Store 0.1.27 records for the 79 AMC genes (1,807 individuals, 270 PubMed IDs, 274
  paper–gene pairs). Truth per pair: individuals curated (n), with scoliosis observed (k_obs), explicitly excluded (k_exc).
  Scoliosis = HP:0002650 or a descendant.
- Texts: Europe PMC full-text XML for papers flagged open access (89 of 270; 88 retrieved, 1 server error), converted to
  plain text with tables (`lit/fulltext_meta.csv`, sha256 ed71c6a73230bcf20bd45219002e2b9321c5a8a5f81f0ada282c70a04ded4f0d). Seven papers have tables only as
  images and 36 cite supplementary files; neither is read. Papers that are not open access are not used.
- Units: 90 paper–gene pairs (88 papers, 47 genes, 587 curated individuals).
- Split, by sha256(PMID) mod 5 == 0 (`lit/pairs_split.csv`, sha256 1dcfcfc35219ea55cf1f71573d0c26b70e41dcbf20dfbe118621ae23031b4928):
  development 16 pairs (23 individuals), test 74 pairs (564 individuals).

## Procedure
1. Development set only: write the extraction prompt, compare with the curated truth of these 16 pairs, revise at most
   three times. Compare the utility model with the reasoning model; choose the more accurate, the cheaper one on a tie.
2. Freeze prompt, model and post-processing; save them as an artifact with a sha256.
3. Run the frozen extraction once on the 74 test pairs and save the outputs as an artifact.
4. Only then load the curated truth of the test pairs and score.

## Extraction (per paper–gene pair)
Input: the paper text and the target gene symbol. Output (structured): number of individuals with variants in the gene
who are newly described in the paper; how many have scoliosis stated as present, how many stated as absent (or spine
stated normal), how many with no statement; verbatim supporting quotes for "present" and for "absent"; curve type, age
at recognition and spinal surgery where stated. Scoliosis includes kyphoscoliosis; isolated kyphosis or lordosis does
not count.
- **Quote check.** Every quote is searched in the supplied text after normalising case, whitespace and punctuation.
  A "present" or "absent" call counts only if at least one of its quotes is found. Unverified calls are reported.

## PRIMARY TEST (one)
Test pairs; binary outcome "at least one individual with scoliosis": extraction (verified calls only) against curated
truth (k_obs >= 1). Sensitivity and specificity with Wilson 95% intervals.
- **Supported** if both point estimates are at least 0.85. Otherwise not supported.
- Not assessable if the test set has fewer than 10 truth-positive or fewer than 10 truth-negative pairs.
- This is the raw comparison. Curators may not have recorded scoliosis that a paper mentions, so raw "false positives" can
  be curation gaps; that is handled in S1, not in the primary.

## Secondary (uncorrected)
- S1 Adjudication: every disagreement of the primary is read by the analyst (the agent, not an independent clinician,
  not blind) against the verified quotes and the paper text, and classed as extraction error, curation gap or ambiguous.
  Adjudicated sensitivity and specificity are reported next to the raw ones.
- S2 Counts: extracted individuals and scoliosis-present counts against n and k_obs (Spearman, exact-match rate, mean
  absolute error), over all test pairs and without the two cohorts above 100 individuals.
- S3 Explicit negatives: extracted "absent" counts against k_exc; number of pairs where extraction finds a verified
  "absent" statement and the curated record has no exclusion, with a sample of up to 15 read by the analyst.
- S4 Quote verification rate; share of pairs where the model reports that patient-level data sit only in supplements or
  images.
- S5 Primary without the quote requirement (model calls as given).

## Not done here
No gene-set contrast of any kind, and no use of the `partition` column. No penetrance estimate is published from
extracted values in this pilot.
