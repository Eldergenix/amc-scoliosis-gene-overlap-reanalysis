# CG — cartilage lead: zebrafish test (results) and frozen design for the next IMPC release

Design: `CG_preregistration.md`, saved 2026-11-30T06:23:41Z before any association between the chondrocyte score and a
zebrafish label was computed. The score column had already been merged into the label table to count missing values,
which breached the project's "design before any join" rule in its letter (see the second disclosure below). Code: `cg_analysis.py`; all pre-registered numbers are read from `cg_results.csv`, post hoc ones from
`cg_posthoc.csv` and `cg_leave_one_out.csv`. Research findings only; not validated for clinical use.

**Terms.** *Chondrocyte score*: how specific a gene's expression is to cartilage cells in the embryonic limb atlas
(z-score). *STRICT outcome*: post-embryonic curvature of the vertebral column or axial skeleton in a stable zebrafish
mutant (Track C's definition, fixed before this test). *OR per SD*: change in the odds of the outcome per standard
deviation of the score.

## Result: primary test SUPPORTED

Among 1,431 disease genes whose zebrafish orthologue has a stable-mutant phenotype (58 with spinal curvature),
the chondrocyte score predicts zebrafish spinal curvature: **OR 1.35 per SD (95% CI 1.10–1.65),
one-sided p = 0.0037** (two-sided 0.0074; permutation one-sided p = 0.005).
The test turned out better powered than stated in advance: 80% power for an OR of 1.29, not 1.45.

| Analysis | Genes | Events | OR per SD (95% CI) | Two-sided p | One-sided p |
|---|---|---|---|---|---|
| Negative control: liver phenotype | 1,431 | 204 | 0.79 (0.64–0.96) | 0.012 | 0.99 |
| Negative control: pigment-cell phenotype | 1,431 | 98 | 0.92 (0.73–1.16) | 0.48 | 0.76 |
| S1: genes on neither Latypova list | 1,045 | 29 | 1.28 (0.97–1.68) | 0.11 | 0.055 |
| S2: muscle–tendon score K instead | 1,431 | 58 | 0.91 (0.69–1.21) | 0.53 | 0.74 |
| S3: BROAD embryonic curvature | 1,431 | 104 | 1.22 (1.02–1.46) | 0.042 | 0.021 |
| S4: vertebral-column-only outcome | 1,431 | 48 | 1.35 (1.08–1.68) | 0.015 | 0.0075 |
| S5: without depth covariate | 1,431 | 58 | 1.38 (1.13–1.68) | 0.0044 | 0.0022 |
| S6: without AMC-list covariate | 1,431 | 58 | 1.36 (1.11–1.67) | 0.0057 | 0.0029 |
| S7: with scoliosis-list covariate added | 1,431 | 58 | 1.32 (1.08–1.62) | 0.014 | 0.0069 |

- Both negative controls pass (neither shows OR > 1). The liver control is significantly below 1, which was not predicted.
- The muscle–tendon score shows nothing (S2), so this is not a property of every limb score (but see the osteoblast
  score under Post hoc).
- S3 was expected to be null and is not: the chondrocyte score also relates to embryonic body-axis or notochord curvature
  (OR 1.22). Either that outcome is less non-specific than assumed for cartilage-type genes (the notochord sheath is
  built from cartilage-type matrix), or the score carries some general signal. Not resolved here.
- S1: outside both lists the estimate is the same size but misses 0.05 (29 events).

## Disclosure about the design
A first, unsaved draft put the primary test on genes outside both lists, on a miscount of events (39; correct 29, below
the 30-event minimum). The universe was changed to all disease genes before the design was saved and before any association with the score
was computed.
Under the draft universe the result would be S1 above (one-sided p = 0.055). Readers should weigh the primary with
that in mind.

**Second disclosure (added 2026-11-30T06:35:25Z).** The design states it was written "before the chondrocyte specificity score was
joined to any zebrafish label". That is inaccurate: the drafting cell merged the chondrocyte column into the zebrafish
label table and printed the count of missing values (0) before the design was saved. No association between the score
and any zebrafish label was computed or seen before saving; the model outputs seen beforehand were Track C's two
results with AMC-list membership as predictor, and marginal event counts. The project rule (design saved before any
outcome–predictor join) was breached in its letter. A correction is appended to the design file. The clean confirmation
of this lead is the frozen prospective test on the next IMPC release.

## Post hoc (exploratory)
- Each limb score alone in the primary model: chondrocyte 1.35, **osteoblast 1.35** (p = 0.0041), tenocyte 1.07,
  Schwann 1.06, myocyte 0.87. Jointly: chondrocyte 1.22 (p = 0.11), osteoblast 1.26
  (p = 0.052). The two scores are correlated (Spearman 0.62), so the signal is better described as
  **skeletal-lineage (cartilage and bone) specificity** than as chondrocyte-specific.
- Influence: leaving out any one of the 58 event genes keeps the OR between 1.30 and 1.38 (all two-sided p < 0.05). A
  rank-transformed score gives OR 1.49 (p = 0.0048). Removing the five event genes with the highest scores
  (SOX6, PLOD2, MAK, FGFR3, CCN2) reduces it to 1.11; that removal is selective by construction.
- Without collagen genes: OR 1.40. Event genes: `cg_zebrafish_event_genes.csv`.

## Reading
1. The cartilage lead now has one pre-registered confirmation, in an independent species, on a label built from stable
   mutants, with predictor specificity and negative controls in its favour. Its earlier confirmatory test (curated mouse
   label, OR 1.10) was not supported. Across five labels (human annotation, human penetrance, systematic mouse screen, curated mouse label, zebrafish) the
   estimates are all positive (1.10–1.35).
2. Stated carefully: among disease genes, genes specific to the skeletal lineage (cartilage and bone cells) of the fetal
   limb are more likely to be linked to spinal curvature, in zebrafish mutants and in human penetrance data; genes
   specific to muscle and tendon are not, outside the contracture gene set.
3. Limits: 58 events; the zebrafish database is literature-curated; the atlas is of the limb, not the spine; the
   design disclosure above; the unexpected S3 result; no zebrafish positive control was available.
4. Stopping rule applied: no further outcomes will be tried on existing data for this lead.

## Part 2 — prospective test (not run; frozen)
IMPC release 25.0 is the latest. The design for the next release (genes newly X-rayed after release 25.0; frozen list
`cg_impc_r25_xray_genes.csv`, 5,846 genes) is in the pre-registration.
