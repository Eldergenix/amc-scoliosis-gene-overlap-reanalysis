# LX2 development log (written before each step; machine-extracted values only)

## 2026-11-30T16:42:28Z — budget consequence of the fresh sample (deviation)
- The sampling script gave 70 fresh pairs (S2 had only 10 available pairs; all taken) and an estimated 1,244,139 input
  tokens for them. Pre-set rule: development budget = min(650,000; 2,000,000 - 1.3 x 1,244,139 - 250,000) = 132,619 tokens.
- A full 25-pair development round costs about 316,000 tokens, so the pre-set plan cannot run. Decision (made before any
  v2 output exists): one CHECK run of prompt v2a on a part of the 25-pair development subset, chosen by failure mode
  (frequency rule, general negative, plain negatives, plain positives, explicit absences), cheapest pairs first within
  a mode where several exist, taking pairs in that order while the estimated cost (v1 input tokens + 1,800) stays within
  90% of the budget (119,357 tokens).
- Because the design requires every revision to run on the full 25 pairs, no revision is possible: v2a will be frozen
  whatever the check run shows. Problems seen in the check run are written down here before the fresh run and reported.
  A purely technical failure (no structured output, truncation) would be fixed in the call settings, not in the prompt.
- Check-run pairs (10): 38596211 HGNC:7765 (frequency); 31569402 HGNC:11772 (frequency); 25835445 HGNC:11769 (frequency (footnote: not all evaluated)); 22219643 HGNC:3603 (general negative); 33576469 HGNC:3603 (general negative); 29078790 HGNC:9118 (plain negative); 28841907 HGNC:2200 (plain negative); 28821231 HGNC:15894 (plain negative); 24220024 HGNC:11773 (plain positive); 28163941 HGNC:11773 (plain positive). Estimated 110014 tokens.
- Not run: 24932600 HGNC:10257 (plain positive); 32404357 HGNC:3603 (explicit group absence); 30517146 HGNC:129 (explicit table cell); 23326516 HGNC:7525 (explicit sentence) and the remaining development pairs (NF1 26178382 and 29290338, FBN1 22539873 and 37845262, FBN2 30147916, VRK1 30847374, TGFBR2 31569402 and 32528524, COL3A1 36189931, FLNB 27977582, EXTL3 28148688), for budget.

## 2026-11-30T16:44:57Z — check run of v2a done (10 pairs; 106273 tokens used of 132,619)
Seen against the (already known) curated truth and the v1 outputs of the same pairs:
1. Cohort frequency rule: applied in all three frequency pairs (NF1 38596211: 3/15 -> 12 absent_from_frequency;
   TGFBR1 31569402: 10/12 -> 2; TGFB3 25835445: 11/43 -> 32). v1 had left the last two 'not stated'. In TGFB3 the
   table footnote says not all patients were evaluated for all features; the model noted this and still applied the
   rule. Each count equals the curated exclusion count of the pair.
2. General negatives: FAILED in both test pairs. FBN1 22219643 ('none of them displayed any abnormalities in the
   ... skeletal system'; table row 'skeletal system | - ...') and FBN1 33576469 (table column 'Skeletal anomaly' = 'None')
   were put in absent_explicit (7 and 8 individuals), not in absent_general_negative. Only one general quote was placed in
   the general field. So the explicit field will contain some general skeletal negatives on fresh pairs, and the primary
   will count them. Curated records hold exclusions for both pairs, so agreement with curation is not affected here.
3. Plain negatives (PMP22, COL2A1, PANK2): no absent call of any kind ('normal cervical spine MRI' in PANK2 was not used).
4. Presence: v2a presence calls equal v1 calls on all 10 pairs (5 present, 5 not); not worse than v1.
5. Quotes: 18 of 18 verified. Category counts add up to n_individuals in 10 of 10.
6. The supplement/image flag was set in 3 of 10 (the three cohort papers).
Decision (per design, no revision possible): v2a is frozen unchanged. Added BEFORE the fresh run, as a disclosed
secondary analysis (K10): the primary recomputed counting an explicit-absent count only if at least one of its verified
quotes contains a scoliosis or spine word (after v1 normalisation: 'scolio', 'spine', 'spinal', 'curvature',
'vertebral column'). It measures failure 2 on fresh pairs; it does not replace the primary.
Cost calibration: v2a input tokens = v1 input tokens x 1.096 on these pairs (about 681 more per call);
mean output 745 tokens.
