# LX2 — second version of the scoliosis extraction, tested on fresh papers (design)

Written and saved 2026-11-30T16:30:24Z (UTC), as an artifact, before (a) the sampling script was run, (b) any extraction was run on a fresh
pair, and (c) any curated scoliosis value of a fresh pair was computed or read. Development of prompt v2 has not
started either. Research method test only: every value the model returns is a **machine-extracted value**, is labelled
as such, and is never presented as curated data. No atlas is built and no penetrance estimate is published here.

**Terms.** *Paper–gene pair*: one paper's patients with a variant in one gene. *Curated truth*: the hand-curated
Phenopacket Store record of the same paper and gene. *Observed / excluded / not recorded*: the curator recorded scoliosis
as present, as explicitly absent, or not at all. *Sensitivity*: share of truth-positive pairs that the extraction also
calls positive. *Specificity*: share of truth-negative pairs that the extraction also calls negative. *Verified quote*: a
supporting passage returned by the model that is found word for word in the paper text (after the v1 normalisation of
case, whitespace and punctuation). *Wilson interval*: a 95% confidence interval for a proportion that behaves well for
small counts.

## What has been seen before this design was written
- All v1 documents, code and outputs in the kit (`LX_preregistration.md`, `LX_results.md`, `LX_frozen_config.md`).
- The curated truth of all 90 v1 pairs (they were used in v1; per-pair values for the 19 pairs listed below were printed
  while choosing the development subset).
- The `scoliosis` column of `patient_level_records.csv` (1,807 individuals, the 79 AMC genes) for the required handling
  check. My parser (`lx2_truth.py`) reproduces PMID, HGNC ID, source file and scoliosis status for all 1,807
  (208 observed, 518 excluded, 1,081 not recorded; 0 mismatches). The `partition` column was not read.
- Identifiers only for the rest of the release: 10,377 phenopackets, each with exactly one PMID; 69 packets
  (11q terminal deletion) carry no HGNC gene and are not eligible. Candidate pool before the open-access filter:
  8,491 packets, 1,462 PMIDs, 620 HGNC genes, 1,477 paper–gene pairs (gene not among the 79 v1 genes, PMID not among
  the 270 v1 PMIDs).
- Europe PMC lookup of the 1,462 PMIDs (search API, 15 cached batch responses, `lx2_epmc_lookup_pool.csv`,
  sha256 b59e96f21ee89bfbfce5809bf834ae5e9044d47867c099658dbf8da08be73d69): all 1,462 found; 556 (38.0%) have
  isOpenAccess == 'Y' and a PMCID.
- One exception to "no fresh phenotype seen": while checking the file format I printed the first record of the zip
  (`PMID_36996813_Individual_11`, gene ESAM, HGNC:17474), about 30 of its phenotypic features, truncated. No scoliosis
  term was in the printed part; its scoliosis status was not seen. If this pair is sampled it is flagged in the results.
- No scoliosis status has been computed for any packet outside the 1,807 v1 individuals.

## Material (fixed)
- Phenopacket Store 0.1.27 (`all_phenopackets.zip`, sha256 d0c70005bb09b87035087516252b6b539fbc0415be7c664b73c9cde7eedf205a);
  HPO 2026-09-01 (`hp.obo`, sha256 93dace952fcb3ec4728818857f6ba76bc2d5312f4d83266519b8694b8e798f22).
- Truth rules (PATIENT_DATA_README.md): scoliosis = HP:0002650 or an is_a descendant (11 terms); per individual
  `observed` if any scoliosis term is present, else `excluded` if any is recorded as excluded, else `not_recorded`.
  Per pair: n_curated, k_obs (observed), k_exc (excluded). Joins on PMID and HGNC ID, never on symbols.
- Texts: Europe PMC full-text XML, converted with the v1 module `lx_fulltext.py` unchanged
  (sha256 c75b794d93e1105a08c0a40b3c592e58c947484b1294e298d8168b98e1f2e14d).
- Parser `lx2_truth.py` (sha256 fc313ac4a5a9c6bbd04e063d36d8f302cd5fbe4b87ef67d27952586af1da97ae); sampling script
  `lx2_sample.py` (sha256 d4826f43e46d89faf40f378249d6b51773283b73192abc7bc82172b48fa453c9).

## Fresh sample (by script, seed 20261201)
1. Candidate pairs: one per open-access paper of the pool. If a paper has several eligible genes, one is chosen with
   `numpy.random.default_rng(20261201)` over papers in increasing PMID order (genes sorted by HGNC number). This choice
   uses no phenotype.
2. The script computes curated truth for the candidate pairs and puts each in one stratum:
   S1 at least one individual observed; S2 none observed and at least one excluded; S3 neither.
3. Within each stratum (pairs sorted by PMID) a permutation from a second `default_rng(20261201)` (strata in the order
   S1, S2, S3) gives the draw order; the first 30 are taken. If a stratum has fewer than 30, all are taken and the count
   is reported.
4. Replacement rule for texts: the script fetches the full-text XML of each drawn pair (3 tries); if the fetch fails or the
   XML cannot be converted, the next pair in the same stratum's draw order replaces it. No other reason for replacement.
5. Outputs: `lx2_fresh_sample.csv` (pair_id, PMID, PMCID, HGNC ID, symbol, text length and table/supplement counts;
   rows sorted by PMID; **no truth column and no stratum**); the truth sits in `sealed/` files that are not opened again
   until the frozen fresh outputs have been saved as an artifact. The script prints only pool and stratum sizes, sample
   counts, fetch counts, text-length totals and file hashes.
- Why stratify on truth: sensitivity and specificity are estimated within truth classes, so drawing a fixed number per
  truth class does not bias them; it guarantees enough truth-positive and truth-negative pairs. Note that the primary
  truth-positive class (k_exc >= 1) is S2 plus the S1 pairs that also have exclusions, so its composition follows the
  sampling (30/30/30), not the pool; K7 reports per-stratum and pool-weighted estimates for this reason.

## Development (v1 pairs only; their truth is already seen)
- Development subset, fixed now (`lx2_dev_pairs.csv`, sha256 13e48304baebcd4ae3ea36b8967fbe59c2bce4aba9fd502638b3458cb03474da),
  25 of the 90 v1 pairs: all 19 v1 pairs with a curated exclusion or a v1 'absent' call (FBN1 22219643, 22539873,
  32404357, 33576469, 37845262; MUSK 23326516; TGFB3 25835445; NF1 26178382, 29290338, 38596211; FBN2 30147916;
  ACTA1 30517146; VRK1 30847374; TGFBR1 and TGFBR2 31569402; TGFBR2 32528524; COL3A1 36189931; FLNB 27977582;
  EXTL3 28148688), plus 3 plain positives (curated observed, no exclusion, no v1 absent call: TGFBR2 24220024,
  ROR2 24932600, TGFBR2 28163941) and 3 plain negatives (nothing curated, no v1 call: PANK2 28821231, COL2A1 28841907,
  PMP22 29078790), the last six drawn with `default_rng(20261201)`.
- Prompt v2a (`lx2_extract.py`) implements the required changes: (a) one explicit cohort frequency rule ('k of n' or a
  table count among the gene's newly described patients, with the n evidently assessed, makes the other n−k
  absent_from_frequency); (b) three separate absence fields: absent_explicit (a statement or table entry about
  scoliosis, spinal curvature or the spine itself), absent_from_frequency, absent_general_negative (e.g. 'no skeletal
  abnormalities'; reported, never counted); (c) every non-zero count needs at least one verbatim quote in its own field;
  (d) the presence wording, the presence call and the quote check are copied unchanged from v1.
- At most three revisions after v2a. A revision is made only for a failure seen on the development pairs: the frequency
  rule applied inconsistently; general negatives placed in the explicit field; a new verified absent call on a pair whose
  text has no scoliosis-specific negative; or presence calls worse than v1 on the same pairs. Each revision is run on the
  full 25-pair subset; if the remaining development budget (below) does not cover a full run, no further revision is
  made. Presence check: v2 presence calls on the 25 pairs must not be worse than the v1 calls on the same pairs
  (same or fewer disagreements with curated truth); if worse, the presence wording is reverted.
- Model: `host.reasoning_model()` (currently `claude-sonnet-5`, the v1 model). No model comparison this time.

## Token budget
- The platform caps model use at about 2,000,000 tokens per session. Estimated cost per call = 0.42 tokens per character
  of text (calibrated on the 90 v1 calls; up to 160,000 characters) + 1,500.
- Development may use at most min(650,000; 2,000,000 − 1.3 × E − 150,000 − 100,000) tokens, where E is the estimated
  cost of the 90 fresh pairs, 150,000 is the reserve for the supplementary-file step and 100,000 a margin.
- The fresh run is a hard requirement and comes before the supplementary step. If the ceiling is reached during the fresh
  run, the run stops, exactly what was run is declared, and the fresh set is not reduced silently; the model is not
  switched.

## Frozen configuration and the single fresh run
- Before the fresh run: prompt, schema, model id, max_tokens, truncation and post-processing are frozen in
  `LX2_frozen_config.md` with the sha256 of `lx2_extract.py` and of the configuration, saved as an artifact.
- Technical retries only: an API error or a reply without the structured tool input is retried up to twice; a reply cut
  at max_tokens is retried once with a larger cap (6,000). A pair that still fails is counted as extraction-negative
  (no present, no absent call) and listed.
- The fresh set is run once; the outputs are saved as an artifact (`lx2_fresh_outputs.jsonl.txt`); only then are the
  sealed truth files opened and scored by `lx2_score.py`.

## Post-processing (fixed)
- Quote check as in v1. Present call (verified) = (any_scoliosis_present == 'yes' or n_present >= 1) and >= 1 verified
  present quote. Each absence count counts only if at least one quote in its own field is verified, otherwise it is 0.
- Absent count (atlas rule) = verified absent_explicit + verified absent_from_frequency. General negatives are not
  counted. Absent call = absent count >= 1.

## PRIMARY TEST (one), on the fresh pairs
Pair-level "at least one individual with scoliosis absent": extraction absent call (explicit + from-frequency,
verified quote required) against curated truth (k_exc >= 1). Sensitivity and specificity with Wilson 95% intervals.
- **Supported** if sensitivity >= 0.75 AND specificity >= 0.85 (point estimates). Otherwise not supported.
- **Not assessable** if fewer than 20 truth-positive or fewer than 20 truth-negative pairs.
- Raw comparison: curated exclusions are partly curator inference (v1 finding) and curated records can miss stated
  absences, so disagreements are adjudicated in K4, not in the primary.

## Secondary (uncorrected; none can rescue or replace the primary)
- K1 Replication of the v1 primary on the fresh pairs: pair-level "any scoliosis present" (verified calls) against
  k_obs >= 1; thresholds 0.85 / 0.85, Wilson intervals.
- K2 Individual-level recovery of curated exclusions: sum over pairs of min(extracted absent count, k_exc) out of the
  sum of k_exc (v1: 100 of 291); also split into explicit and from-frequency.
- K3 Count agreement: extracted n_individuals vs n_curated, present count vs k_obs, absent count vs k_exc (exact-match
  rate, Spearman correlation, mean absolute error), all pairs and without pairs with more than 100 curated individuals.
- K4 Adjudication (by me, the analyst who built the method; not an independent clinician; not blind to the curated
  record): all K1 disagreements and a random sample (seed 20261201) of up to 20 primary disagreements, read against the
  quotes and the paper text, classed as extraction error / curation gap or curator inference / ambiguous. Adjudicated
  values are reported next to the raw ones, never instead of them.
- K5 Quote verification rate per field; how often the general-negative field is used (pairs, individuals); share of
  explicit-absent quotes that contain a scoliosis or spine word (descriptive).
- K6 Sensitivity analysis: the primary recomputed with general negatives counted as absent.
- K7 Primary by stratum (S1, S2 for sensitivity; S1, S3 for specificity) and re-weighted to the pool's stratum sizes.
- K8 Primary and K1 without the quote requirement (model calls as given).
- K9 Supplementary files (exploratory, not part of the primary): for fresh pairs the frozen extraction flags as having
  patient data only in supplements or images, request the Europe PMC supplementary-files endpoint for the PMCID, parse
  spreadsheet / CSV / Word tables only (no PDF, no image OCR), append them to the text, re-run the frozen extraction
  once, and report how many pairs change and how (present call, absent call, counts), scored against the same truth.
- Cost: input and output tokens per paper; share of candidate papers that are open access (556 of 1,462).

## Not done here
No atlas, no penetrance estimate from extracted values, no gene-set contrast, no use of the `partition` column, no
relation to fetal cell-type scores, no clinical recommendation.
