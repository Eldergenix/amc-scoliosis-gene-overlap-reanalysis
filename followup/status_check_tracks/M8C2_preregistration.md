# M8-C2 — within-AMC confirmation of the M8 cell-type signal with a mouse spine-curvature label: pre-registration

Written 2026-11-30T02:52:08Z, before any mouse phenotype was joined to a human gene, to the AMC gene set or to a predictor.
Done before this point: files downloaded; headers and row counts read; MP term IDs looked up by name in mp.obo;
number of marker entries in MGI_GenePheno counted (16,547); presence of MP:0002169 rows checked (3,227 rows).

## 1. Why
M8-C1 showed that the M8 association (fetal muscle and tendon specificity -> scoliosis) does not extend beyond the
Latypova gene lists, but holds within the AMC genes under two human labels (Latypova list, HPO). Both human labels
come from human case reports. This step asks whether the association within the AMC genes is reproduced by a label
from another species: spine curvature in mouse mutants of the orthologous gene.

## 2. Sources (sha256)
- MGI `MGI_GenePheno.rpt` (4110aea768a59530fc37c7fc2175e7cfec59871f4d9c9ba294443f8db865c56d): genotypes attributable to one marker, MP annotations,
  including MP:0002169 "no abnormal phenotype detected". Rows naming more than one marker are dropped.
- MGI `HMD_HumanPhenotype.rpt` (d6841bfaba0c09340d6ed651c2f0ead136fb067eb5b42aff10ab8ef0840c1226): human Entrez ID to mouse MGI ID orthology.
- MP ontology `mp.obo`, data-version releases/2026-11-18 (0ddebb807d9a030de7dea8f366c977faf1e92148aae59f318b51262368e67740).
- IMPC data release 25.0: `genotype-phenotype-assertions-ALL.csv.gz` (bcdcfe21f380dfa09a30b6b93c1b1d68a9ed1e8b4dd687d4bc7e991e507edce3) and
  `procedureCompletenessAndPhenotypeHits.csv.gz` (f38d63c3fa631315ccb6d71a31ac1f9d46b7d41507af9ae6109b66d48c6dcb54).
- Predictor, covariates and human labels: exactly as in M8-C1 (`m8c1_analysis.py`, `M8C1_preregistration.md`).

## 3. Universe (primary)
The AMC genes (in_A of the M0 harmonized sets) that are in the limb atlas, have complete M0 covariates, have a
**one-to-one** mouse orthologue in the HMD report (human Entrez ID on exactly one row and that MGI ID on exactly one
row), and whose orthologue has at least one row in MGI_GenePheno (a characterised single-gene mutant). Genes without a
characterised mouse mutant are "not assessed", not "no phenotype".

## 4. Variables
- Outcome y = 1 if any MGI_GenePheno annotation of the orthologue is MP:0004174 (abnormal spine curvature) or a
  descendant in mp.obo (includes kyphosis MP:0000160, scoliosis MP:0000161, lordosis MP:0000162).
- Predictor K = mean of the limb-atlas specificity z-scores for skeletal myocyte and tenocyte/fibroblast, standardized
  within the analysed set (identical to M8-C1).
- Covariates: the four M0 covariates, z-scored within the analysed set, plus mouse annotation depth
  z(log10(1 + number of distinct MP terms annotated to the orthologue, excluding the spine-curvature branch and
  MP:0002169)).

## 5. PRIMARY TEST (one)
Firth-penalized logistic regression (`amc_sc.stats.firth_logistic`) of y on intercept + 5 covariates + K.
**One-sided test of OR > 1, alpha 0.05**; two-sided p reported alongside; odds ratio per SD with 95% Wald interval.
'Supported' = one-sided p < 0.05. 'Not assessable' if fewer than 100 genes or fewer than 20 with y = 1.
Reported on its own as a confirmation of M8; not added to any correction family.

## 6. Controls (do not decide the result)
- Positive control: outcome mouse abnormal skeletal muscle morphology (MP:0000759 and descendants), predictor limb
  z_skeletal_myocyte alone, same covariates (depth excludes that branch). Expected OR > 1.
- Negative controls: outcomes mouse abnormal hearing physiology (MP:0001963 and descendants) and abnormal eye
  morphology (MP:0002092 and descendants), predictor K. Expected: not OR > 1.

## 7. Secondary analyses (uncorrected, labelled secondary)
- S1: each of the two entries alone.
- S2: primary model plus an indicator for any mouse muscle phenotype (MP:0000759 or MP:0002106 abnormal muscle
  physiology, and descendants). In mice, kyphosis often accompanies muscle weakness; this asks whether K predicts
  curvature beyond that.
- S3: outcome restricted to lateral curvature: scoliosis MP:0000161 and kyphoscoliosis MP:0000069 (and descendants).
- S4: IMPC-only label, a systematic screen not driven by the literature. Universe: AMC genes whose one-to-one
  orthologue has the X-ray procedure listed as successful in at least one IMPC colony. Outcome: a significant IMPC
  call in the MP:0004174 branch. Not assessable if fewer than 50 genes or fewer than 10 with y = 1; counts are
  reported either way.
- S5: any-orthologue mapping (y = 1 if any listed orthologue has the phenotype) instead of one-to-one.
- S6: M8's omnibus with the five limb entries (df = 5).
- S7: the M8-C1 primary universe (HPO disease genes outside both Latypova lists) with the mouse label; expected null
  if M8-C1's reading is right.
- S8: without the mouse-depth covariate.

## 8. Deliberately not computed here
The contrast "intersection genes vs AMC-only genes" on the mouse label is the pre-specified primary test of roadmap
step M17, which the pipeline session has not yet designed. It is not computed or inspected here, so that M17's
design-before-outcome rule is not compromised.

## 9. Interpretation limits fixed now
- MGI annotations are curated from the literature: mouse models are preferentially made for human disease genes and
  examined for the human phenotype, so the mouse label is not free of study bias. S4 (IMPC) is the unbiased check but
  is expected to be small.
- Mouse curvature is mostly kyphosis; it is a proxy for, not the same trait as, human scoliosis.
- Knockouts that die before the skeleton can be examined cannot show a curvature phenotype.
- One gene set of about 440 genes; a supported result strengthens the within-AMC claim only.
