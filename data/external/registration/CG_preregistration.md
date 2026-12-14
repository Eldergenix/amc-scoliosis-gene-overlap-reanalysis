# CG — last test of the cartilage lead on existing data, and a frozen design for the next IMPC release

Written 2026-11-30T06:23:41Z, before the chondrocyte specificity score was joined to any zebrafish label.
Looked at beforehand: Track C's results (AMC membership against zebrafish labels; its primary and its S9 were reproduced
here from `xs_zebrafish_labels.csv` as a handling check: OR 1.53 and 2.31); marginal zebrafish counts by list
membership. Never computed by anyone: the chondrocyte score, or any limb score other than K within AMC genes (which was
not assessable), against a zebrafish label.

## Background
The chondrocyte (cartilage-cell) specificity score is positively related to scoliosis on four labels (HPO annotation
outside the Latypova lists, HPO penetrance, IMPC systematic mouse screen, MGI curated mouse label; odds ratios 1.10–1.24),
but its one pre-registered confirmatory test (MGI label, Track B) was not supported and one negative control failed.

## Part 1 — zebrafish test (run now)
- Data: `xs_zebrafish_labels.csv` (sha256 df821b0df41b0cfd9864ba8bb4d3d7e54999fb4f698f0622148145314dca87ff), Track C's per-gene labels from ZFIN stable
  mutants; predictor and covariates from the analysis kit.
- Statement of the lead being tested: after Tracks A and B the chondrocyte relation looks similar inside and outside the
  AMC list (penetrance OR 1.24 and 1.21; mouse slopes 1.22 and 1.10), so the lead is "chondrocyte specificity relates to
  spinal curvature across disease genes", not "only outside the lists".
- Universe: all 1,431 genes of Track C's zebrafish universe (58 STRICT events, known).
- Outcome: STRICT post-embryonic spinal curvature (`f_strict`). Predictor: limb_z_chondrocyte, z-scored within the set.
- Covariates: the four M0 covariates, z(log10(1 + depth_main)) as in Track C, and AMC-list membership (in_A).
  Scoliosis-list membership (in_S) is not a covariate: it is a human version of the outcome.
- **PRIMARY TEST (one):** Firth logistic regression; one-sided test of OR > 1, alpha 0.05; 'not assessable' below 30 events.
- Power, stated in advance: with 58 events the test can detect only fairly large effects (roughly OR 1.45 per SD or more);
  an effect of the size seen so far (about 1.2) will most likely not reach significance. A null result therefore will
  not count against the lead; only a positive result is informative.
- Secondary (uncorrected): S1 genes on neither Latypova list (1,045 genes, 29 events; reported whatever the count and
  labelled low-power); S2 the muscle–tendon composite K in the primary model; S3 BROAD embryonic curvature
  (non-specific; expected null); S4 vertebral-column-only outcome (`f_strict_a`); S5 without the depth covariate;
  S6 without the in_A covariate; S7 with in_S added.
- Negative controls: chondrocyte score against zebrafish liver and pigment-cell phenotypes, same model, with depth_main
  as the depth covariate (the outcome-specific depth columns are not in the label table). Expected: not OR > 1.
- Positive control: not available (the label table has no zebrafish cartilage label). The score's validity as a
  cartilage score was shown in mouse (Track B: OR 1.33 for abnormal cartilage morphology).
- **Stopping rule:** this is the last test of the cartilage lead on existing data. Whatever the result, no further
  outcome will be tried on current data; the only further test is Part 2.
- Correction made before saving: a first draft, never saved, put the primary test on genes outside both lists using a
  miscount (39 events; the correct marginal count is 29, below the 30-event minimum). The universe above was fixed
  after that correction and before the chondrocyte score was joined to any zebrafish label.

## Part 2 — prospective test on the next IMPC release (frozen now, to be run when the release exists)
- IMPC release 25.0 is the latest today (checked on the EBI server).
- Universe: mouse genes with a successful X-ray procedure in the new release that are NOT in the frozen list of 5,846
  genes with a successful X-ray in release 25.0 (`cg_impc_r25_xray_genes.csv`, sha256 4c1280be330a1bfebf9b3cade78e7aa15e1767bb85dc4a814d5ddfd3f0a18393);
  one-to-one human orthologue, protein-coding, on neither Latypova list, in the limb atlas, complete M0 covariates.
- Outcome: a significant IMPC call in the MP:0004174 branch (abnormal spine curvature) in the new release.
- Predictor: limb_z_chondrocyte from `genomewide_specificity.parquet` (artifact version
  65ce2548-8ac6-4e0c-80d9-d746cf0088f2), z-scored within the set. Covariates: the four M0 covariates.
- Test: Firth logistic regression, one-sided OR > 1, alpha 0.05; 'not assessable' below 20 events.


---
## Correction added 2026-11-30T06:35:25Z (after the results; the design text above is unchanged)
The opening line says this design was written "before the chondrocyte specificity score was joined to any zebrafish
label". That wording is inaccurate. In the cell that drafted the design, the chondrocyte column was merged into the
zebrafish label table, and the number of missing chondrocyte values in the universe was printed (0). No statistic relating
the score to any zebrafish label was computed or displayed before this design was saved; the only model outputs seen
beforehand were the reproductions of Track C's two results (AMC-list membership as predictor) and marginal event counts by
list membership. The accurate statement is: "written before any association between the chondrocyte score and a
zebrafish label was computed". The project rule (design saved before any outcome–predictor join) was therefore breached
in its letter, and this is disclosed in the results.
