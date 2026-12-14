# LX2 frozen extraction configuration

Frozen 2026-11-30T16:46:21Z (UTC), after the development check and before any extraction was run on a fresh pair. The sealed fresh
truth files have not been opened. Design: `LX2_preregistration.md` (artifact version d88375b1, sha256
ad411c2bb32d4088f033e20573a1a649dbb8db9dfda4d70f3a80882ce56fde41). Development record: `LX2_dev_log.md`.

## Frozen items
- Code and prompt: `lx2_extract.py`, prompt version v2a, file sha256 f46911b85ce2dc8241d7e708970d30063a0c06f5d36344be7a5e136caacae285;
  configuration sha256 (prompt + schema + limits, `config_sha256()`) 7e9a9ab8ab02e307bf70c301f8b394af13f3065f1fd033715319569b3b178f44.
- Model: `host.reasoning_model()` at run time = `claude-sonnet-5` (the v1 model). One call per paper–gene pair, forced
  structured output (tool `record_scoliosis_counts`), no thinking parameter sent (server default), max_tokens
  3000; a reply cut at max_tokens is retried once with 6000; API errors retried up to twice.
- Text: v1 conversion (`lx_fulltext.py` unchanged, sha256 c75b794d93e1105a08c0a40b3c592e58c947484b1294e298d8168b98e1f2e14d), truncated at
  160,000 characters (no fresh text reaches it; longest 117,655).
- Post-processing (`postprocess`): v1 quote check (normalised quote of at least 8 characters found in the normalised
  text). Present call = (any_scoliosis_present == 'yes' or n_present >= 1) and at least one verified present quote.
  Each absence count (explicit, from-frequency, general-negative) counts only with at least one verified quote in its
  own field, else 0. Atlas absent count = verified explicit + verified from-frequency; absent call = count >= 1.
  General negatives are reported, never counted (except in the K6 sensitivity analysis).
- Pairs whose call still fails after the retries count as extraction-negative and are listed.
- Prompt revisions used: 0 of 3 (none possible within the pre-set development budget; see `LX2_dev_log.md`).

## Added after the development check, before the fresh run (disclosed)
- K10: primary recomputed with an explicit-absent count kept only if one of its verified quotes contains, after v1
  normalisation, 'scolio', 'spine', 'spinal', 'curvature' or 'vertebral column'. Motivation: in the check run the model
  put general skeletal negatives into the explicit field (2 of 2 pairs). Secondary only.
- K9 settings (exploratory supplementary step): `lx2_supp.py` (sha256 bd3b8a50c77c8d0b1e8f0eb328cfeefddcaf2059b4262ec747bd88aad882cecb); Europe PMC
  `/{PMCID}/supplementaryFiles`; parsed: .xlsx, .xls, .csv, .tsv, .docx (tables only); appended text capped at 60,000
  characters, then the frozen 160,000-character truncation applies to the whole. Eligible: fresh pairs whose frozen output
  has patient_data_only_in_supplement_or_image = true and whose supplement yields at least one parsed table. Run order:
  `numpy.random.default_rng(20261201).permutation` of the eligible pairs sorted by PMID; pairs are run while the estimated
  cost (0.42 tokens per character + 1,500) fits within the tokens left after the fresh run minus a 100,000 margin. The
  number run is reported.

## Token use before the fresh run
- Development check: 106,273 tokens (10 calls). Estimated fresh run: about 1.25 million (70 pairs).
