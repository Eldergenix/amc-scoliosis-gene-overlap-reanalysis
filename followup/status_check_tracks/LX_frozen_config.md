# LX frozen extraction configuration

Frozen 2026-11-30T14:54:05Z, after the development set and before the test set was run or its curated truth read.

- Code and prompt: `lx_extract.py`, prompt version v1, sha256 fe891d13a8d7ec743d72d9aecc0d9a7b89fae3519e5a13dc3df339bd17b1cfed.
- Model: the platform's reasoning model at run time (`claude-sonnet-5`), one call per paper–gene pair, forced structured output,
  max 1,500 output tokens, text truncated at 160,000 characters (no development paper reached it).
- Post-processing: quote check as in the design; a "present" or "absent" call counts only with a verified quote.
- Prompt revisions used: 0 of 3 allowed. The first prompt was kept.

## Development set (16 pairs; truth visible)
| Model | TP | FN | FP | TN | scoliosis count exact | individuals exact | explicit-absent count exact |
|---|---|---|---|---|---|---|---|
| utility (`claude-haiku-5-5`) | 2 | 0 | 2 | 12 | 14/16 | 12/16 | 14/16 |
| reasoning (`claude-sonnet-5`) | 2 | 0 | 0 | 14 | 16/16 | 12/16 | 14/16 |

Choice: reasoning model (no false positives against two for the utility model).

Observations from development, recorded before the test run:
- The count of individuals differs from the curated count in 4 of 16 pairs because the curated store holds a subset of
  a paper's patients (e.g. 1 curated, 8 described). Count agreement on the test set (S2) must be read with this in mind.
- Both curated exclusions in the development set (FLNB, PMID 27977582; EXTL3, PMID 28148688) have no explicit "no
  scoliosis" statement in the text; the curated "excluded" appears to be the curator's inference. The prompt was not
  changed to imitate this: silence stays "not stated". S3 is therefore expected to show low agreement with curated
  exclusions, and that would not by itself indicate an extraction error.
- Only 2 of 16 development pairs are truth-positive, so development says little about sensitivity.

---
## Clarification added after the test run (the frozen content above is unchanged)
A reviewer asked whether the FLNB development pair (PMID 27977582) was scored correctly, because the paper contains
"AP-radiograph of the spine showed cervico-thoracic kyphoscoliosis with a Cobbs angle of 90°". Checked against the text:
- The paper reports three patients in three sections: acampomelic campomelic dysplasia (SOX9), Larsen syndrome (FLNB)
  and Morquio syndrome type A (GALNS).
- Both kyphoscoliosis sentences (the radiograph sentence and its figure caption) are in the SOX9 patient's section.
- The Larsen syndrome (FLNB) section contains the word "kyphosis" three times and no form of "scoliosis".
So for the FLNB patient the text gives kyphosis only. The reasoning model's call (not present, not stated) matches the
text; the utility model's "present" call attached the SOX9 patient's finding to FLNB and is a false positive. The
development table and the model choice stand. The note above should have included this evidence when it was written.
The statement that the curated "excluded" status has no explicit basis in the text also stands for this pair: the
section never says scoliosis is absent.
