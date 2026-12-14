# NEXT_STEPS_POST_M6 — discovery extension (M7–M14) and cross-disciplinary tier (M15–M28)

Status: **M7–M14 approved by the user on 2026-11-29. M15–M28 (Tier 3) approved by the user on 2026-11-29
("Yes start M7 - M28", given in the pipeline session after M6 was delivered). Execution started 2026-11-29.**
Results are not recorded in this file; they go to CHANGELOG_RESEARCH.md and the manuscript.
This file is a plan. Apart from the dated update notes of 2026-11-30, it contains no results. Dataset names are candidate sources from general knowledge;
their reachability from the sandbox is **unchecked** and must be probed (and logged) at the start of each step.

Source logs for the motivating results: [CHANGELOG_RESEARCH.md]({{artifact:ed0fe536-306f-45ce-9faa-3c0c2839d44f}}) (M0–M1),
[CHANGELOG_m2.md]({{artifact:3de12e68-d963-4db1-9453-e5916bc3d0e1}}), [CHANGELOG_m3.md]({{artifact:386e2ef7-5847-4e61-9d56-24c1f3cb3b6e}}),
[CHANGELOG_m4.md]({{artifact:4fe78647-263a-44ce-a042-48a60e23a2c6}}), [CHANGELOG_m5.md]({{artifact:b05f14ed-45a1-45bb-8e95-bf7567f9ee62}}).

## Update 2026-11-30 — results from the follow-up session (read before M14 integration and before Tier 3)

A separate session ran eight pre-registered follow-up tests on public data. Full handoff, with what each result changes
for M14–M27: FOLLOWUP_HANDOFF_TO_PIPELINE.md (artifact, and in the shared folder under `AMC-SC_followup/`). In brief:

- **M8 does not generalise.** Outside both lists the muscle–tendon score is unrelated to scoliosis (OR 0.94, 0.81–1.09);
  within AMC genes it is weakly corroborated in mouse (OR 1.30, 0.97–1.75). Frame M8 as a property of the AMC gene set.
- **M15's time-split validation has been run** (AUROC 0.753 vs 0.649, p 0.0005; all disease genes). The AMC-only
  version in this file's M15 wording was seen there as a secondary (AUROC 0.577 vs 0.435; 17 gains). See M15 below.
- **M17's contrast has not been computed**, but overall animal-label counts are known. See M17 below.
- **LD scores are computed** (input 1 below).
- **New lead, with a stopping rule:** skeletal-lineage (cartilage and bone) specificity relates to spinal curvature across
  disease genes; 1 of 2 pre-registered confirmations. No further tests on existing data; one prospective test is frozen
  for the next IMPC release.
- **Caveat for all earlier nulls:** a missing scoliosis annotation is predictable, so "not annotated" is not "no scoliosis".
- **Second wave (added 2026-11-30 20:40Z):** literature extraction of scoliosis status did not replicate on fresh papers
  (LX2, not supported); proteome-wide Mendelian randomisation of 1,544 plasma proteins on European AIS found nothing
  (PW, not supported; exploratory BOC and EFEMP1 signals in the Japanese study). The GCST006902 file has inverted allele
  labels. Details and an 11-test digest: FOLLOWUP_HANDOFF_TO_PIPELINE.md ("Findings digest for M28") and WAVE2_SUMMARY.md.

## Why an extension

M0–M5 compared whole gene lists. At that level the intersection genes (AMC and scoliosis) are not
distinguishable from AMC-only genes by functional category, loop topology or AIS GWAS signal. The extension
changes the unit of analysis: allele mechanism, cell type and developmental window, regulatory DNA, physical
protein complexes, structure at patient level, and epigenetic regulation.

## Rules carried over from M0–M6 (unchanged)

- Each step fixes its design and **one primary test** in the changelog before any outcome data are inspected.
  Everything else is labelled secondary or exploratory.
- Unmet targets are recorded as unmet and the run continues. Nothing is tuned toward a target.
- A gate passes only with zero failures, zero errors and **zero skipped tests**. Tests assert invariants, schemas,
  convergence and reproducibility, never an empirical outcome.
- Real database output and synthetic test fixtures are kept apart and labelled. No fabricated data or API responses.
- Joins use HGNC, Ensembl or Entrez IDs, never symbols. gnomAD v2.1.1 remains the primary constraint source.
- Covariates from M0 (publication count, CDS length, tau, LOEUF) enter every intersection vs AMC-only contrast.
- Multiplicity: the seven primary tests of M7–M13 (one per step) form one family (Benjamini-Hochberg). Secondary p-values are
  reported uncorrected and labelled.
- A count obtained from partial input is reported as "not assessed", not as an absence.

## Steps

### M7 — Allele-mechanism contrast (DNA, allele level)
- **Question.** Does how a gene breaks (loss of function, gain of function, dominant-negative) or its inheritance
  mode predict whether an AMC gene also causes scoliosis?
- **Inputs.** [mechanism_annotations.csv]({{artifact:f01b85dc-0d84-483b-a214-e8ce39ade4eb}}) from M5 (441 genes; calls: 297 loss,
  11 gain, 39 mixed, 94 unknown). Inheritance mode from GenCC / Gene2Phenotype / ClinGen.
- **Primary test.** Firth logistic regression of intersection membership on "any gain-of-function or
  dominant-negative evidence" (yes/no) with M0 covariates.
- **Secondary.** Inheritance mode; truncating share of ClinVar pathogenic variants; sensitivity with the 94 unknown
  genes dropped vs coded as a separate level.
- **Known limit.** Only 11 genes carry a pure gain call, so the pure-gain contrast has little power; this is why the
  primary predictor pools gain and dominant-negative evidence.

### M8 — Cell type and developmental window (RNA)
- **Question.** Are intersection genes expressed in different fetal cell types or gestational windows than AMC-only genes?
- **Inputs.** Human Developmental Cell Atlas / fetal single-cell expression atlas (cell-type level); the Evo-Devo
  developmental time series already cached by M5 (window level).
- **Primary test.** Pre-specified cell-type panel (skeletal myocyte, tenocyte/fibroblast, chondrocyte, osteoblast,
  notochord/sclerotome, motor neuron, proprioceptive sensory neuron, Schwann cell): specificity score per gene,
  intersection vs AMC-only, covariate-adjusted, one omnibus test across the panel.
- **Secondary.** Peak gestational window per gene; a systematic list of fetal-restricted genes and paralogue
  replacements of the CHRNG -> CHRNE type, with the threshold fixed before the list is inspected.

### M9 — Regulatory DNA and the allelic-series hypothesis (DNA, non-coding)
- **Question.** Do common AIS risk variants act on regulatory elements of the same genes whose rare coding variants
  cause AMC?
- **Inputs.** The three AIS GWAS files cached by M3; fetal chromatin accessibility atlas and ENCODE candidate
  cis-regulatory elements for muscle, cartilage and related tissues; enhancer-gene links (activity-by-contact or
  promoter-capture maps).
- **Primary test.** Among genes linked to an accessible element overlapping an AIS-associated variant, are AMC genes
  over-represented relative to genes matched on length, expression and element count?
- **Secondary.** Intersection vs AMC-only among linked genes; per-locus tables for ADGRG6, BNC2, LBX1, CDH13 and the
  other list genes at genome-wide-significant loci.
- **Former blocker, lifted.** An LD reference panel is now available (see Inputs). LD must be computed from it for
  the population matching each GWAS; any analysis that still uses fixed distance windows is labelled "not LD-aware".

### M10 — Structural variants: chr5 breakpoints, non-coding genes, chrX ZC4H2 deletion
- **Question.** Does the chr5 deletion act through position effects or non-coding genes, and what does the same
  analysis say about the chrX deletion (DECIPHER 262492)?
- **Inputs.** Chromatin domain boundaries from public Hi-C; Ensembl gene models; DECIPHER / ClinVar copy-number
  records overlapping chr5q23; ClinGen dosage sensitivity.
- **Work.** (a) Genes outside the deletion that share a disrupted chromatin domain with a breakpoint. (b) The
  non-protein-coding genes in the interval (196 of 280 under the primary GRCh37 reading; only 65 of 84 protein-coding
  genes were scored in M1) annotated with fetal expression. (c) Leave-locus-out scoring of the ZC4H2 deletion.
- **Primary test.** ECM-BMP dosage cluster: in **independent** chr5q23 deletions, is scoliosis more frequent when
  SMAD5, TGFBI or P4HA2 is co-deleted with FBN2 than when FBN2 is deleted alone?
- **Caveat fixed now.** This hypothesis was generated from patient 260667, so that patient is excluded from the test.
  If fewer than a pre-set number of independent deletions carry phenotype data, the test is "not assessable".

### M11 — Protein layer: physical complexes and mechanical coupling
- **Question.** Do intersection genes concentrate in specific physical complexes, and do they bridge modules?
- **Inputs.** CORUM, BioPlex and HuRI (physical interactions); fetal tissue proteome maps; AlphaMissense scores.
- **Primary test.** Bridging: participation coefficient of intersection genes across network modules vs
  degree-matched random sets. This tests the reading of the M2 result that the set is compact by path length
  (z = -3.2) but dispersed by diffusion distance (z = 5.6).
- **Secondary.** Complex-level enrichment, intersection vs AMC-only; protein-level detection in fetal muscle and
  cartilage; interface vs core location and AlphaMissense score of hub variants.
- **Graph repair for M5.** Add a mechanical-coupling edge layer (sarcomere force -> mechanosensing -> ECM and
  growth signalling), stored separately from database-only edges and labelled curated, then recompute the MYH3
  reversal score that was undefined in M5. A score that is positive only because of curated edges is reported as such.

### M12 — Structure and biochemistry: the M3 test with usable labels
- **Question.** Do alleles with different skeletal outcomes occupy different regions of the same protein?
- **Inputs.** ClinVar submission-level conditions and phenotype terms; case-level literature; any patient-level
  data the user supplies; AlphaFold models from M3.
- **Primary test.** MYH3: vertebral-fusion entities (CPSFS1A/1B) vs distal-arthrogryposis entities, 3D separation
  beyond sequence separation (the residual statistic of M3), minimum 5 unique positions per class or "not assessable".
- **Secondary.** The same contrast for PIEZO2, RYR1, FBN2, TNNI2 wherever submission-level phenotypes give a
  contracture-without-scoliosis class.

### M13 — Epigenetic regulation
- **Question.** Is imprinting or chromatin regulation over-represented among scoliosis-associated genes?
- **Inputs.** Curated imprinted-gene list; chromatin-regulator catalogue (EpiFactors); published methylation
  episignature catalogue.
- **Primary test.** Imprinted genes in the intersection vs AMC-only sets (Fisher exact, with the disease-gene
  universe of M0 as a second reference).
- **Secondary.** Chromatin-regulator content of each set; a table of list genes with a published episignature.
- **Limit.** No patient methylation data are in scope; this step can show enrichment, not mechanism.

### M14 — Integration of the extension
- Merge M7–M13 into the manuscript as a second part, with one table of all primary tests (effect, CI, raw p, BH q,
  met / unmet / not assessable), an extended pytest suite, and updated limitations.

## Model-derived hypotheses carried forward

| Hypothesis | Origin | Step that tests it |
|---|---|---|
| ECM-BMP dosage cluster in the chr5 deletion (SMAD5, P4HA2, TGFBI outrank FBN2) | M1 | M10 primary test |
| Intersection genes bridge modules | M2 | M11 primary test |
| Input losses are rescuable downstream, core-factor losses are not | M2 | no data route yet |
| AMC-only genes include unlabelled scoliosis genes (publication count predicts membership, p = 0.021) | M0 | M15 primary test |
| Rate of force onset, not force magnitude, sets the upper stability limit | M4 | M16 (expression-steepness proxy) and M19 (analysis); direct test needs timing measurements |
| CHRNG two-phase course: collapse by week 20, overload at week 33; rescue needed by week 16 | M4 | re-examined in the 3D model (M20); direct test needs longitudinal data |

## Inputs: status on 2026-11-29

1. **LD reference panel: obtained.** 1000 Genomes Phase 3 v5b (GRCh37), EAS (504 samples, 7,550,573 variants) and
   EUR (503 samples, 8,550,209 variants), PLINK format, all 22 autosomes. Artifacts
   `ld_panel_1000G_phase3_v5b_GRCh37_EAS.tar.gz`, `ld_panel_1000G_phase3_v5b_GRCh37_EUR.tar.gz` and
   `LD_PANEL_STATUS.md`. Variant IDs are chrom:pos:ref:alt (no rsIDs). **LD scores computed 2026-11-30**
   (`ld_scores_1000G_phase3_v5b_GRCh37_EAS_maf01_1Mb.tar.gz`, `..._EUR_...`; 1 Mb windows, all variants with frequency
   >= 0.01; script `ldscore.py`, which also computes annotation-stratified scores; details in `LD_PANEL_STATUS.md`).
   This lifts the LD blocker on M9 and M27 and on the heritability enrichment left open in M3.
2. **Patient-level data: open records obtained; controlled cohorts not.** 1,807 individuals with variants in 79 of
   the 441 AMC genes from the Phenopacket Store (`patient_level_records.csv`, `PATIENT_DATA_README.md`). The M3 hub
   proteins are thinly covered (FBN2 14, PIEZO2 11, MYH3 2, RYR1 0, TNNI2 0); NF1, LMNA, FBN1, TGFB3, TGFBR2 and ROR2
   each have at least 5 individuals with scoliosis and 5 with it excluded, so M12 should consider them. Controlled
   cohorts need the user's own application (`DATA_ACCESS_REQUESTS.md`).
3. **Experimental collaborator: not obtained.** A publication-based shortlist and a draft message are in
   `COLLABORATOR_OUTREACH.md`. Nobody has been contacted.
4. Kiefer & Hall 2019 (doi 10.1002/ajmg.c.31733) PDF: still needed. Settles HWE1, PTLAH and CACNA1 from M0.

## Order

M7 -> M8 -> M9 are the priority and are independent of each other. M10–M13 are independent of each other and can
run in parallel after M7–M9. M14 closes the extension. Tier 3 starts after M14 (approved); its own
order is given at the end of the Tier 3 section.

---

# Tier 3 — cross-disciplinary integration (M15–M28)

Status: **approved by the user on 2026-11-29** (first recorded as a proposal on the same day).

Aim: connect the layers into one chain from variant to spine shape and test it on data it has not seen. M7–M14 ask
layer by layer whether intersection genes differ from AMC-only genes; Tier 3 asks whether a quantitative model can
predict which genes and alleles cause scoliosis.

## Additional rules for Tier 3

- All rules of M0–M14 apply.
- Literature facts used as inputs (kinetic constants, animal phenotypes, enzyme parameters) are retrieved and
  verified against the source before use, and the source is recorded. No constant is taken from memory.
- A step whose key dataset cannot be retrieved is recorded as "not assessable". It is not replaced by synthetic data.
- **Empirical steps** (M15, M16, M17, M21, M24, M25, M26, M27) have one pre-specified primary test each. These eight
  tests form their own Benjamini-Hochberg family, separate from M7–M13.
- **Modelling steps** (M19, M20, M22, M23) produce predictions conditional on stated assumptions. They pass on
  verification gates (agreement with analytic limits, convergence, conservation), and report no p-values.
- M18 adds no new test; it re-expresses existing results.
- Added 2026-11-30: a design is saved before the predictor and outcome tables are merged at all, including merges made
  only to count missing values (lesson from the follow-up session's CG test).
- Added 2026-11-30: the skeletal-lineage lead is under a stopping rule. It is not tested on further existing labels,
  including LD-aware AIS heritability, without a new decision by the user.

## Class A — public data and local compute

### M15 — Positive-unlabelled model of the scoliosis annotation (statistics, genetics)
- **Question.** Are some AMC-only genes scoliosis genes that have not been annotated yet?
- **Design.** Train on features available at the Latypova cut-off only (network scores from M1, covariates from M0,
  layers from M7–M13). Treat AMC-only as unlabelled, not negative.
- **Primary test.** Time-split validation: among AMC-only genes, does the model rank those that gained a scoliosis
  annotation in later HPO releases above those that did not, and better than publication count alone?
- **Output.** A ranked list of predicted scoliosis genes with calibrated probabilities.
- **Status 2026-11-30.** The time-split validation was run in the follow-up session (`gp_preregistration.md`,
  `gp_results.md`): universe = all 3,677 disease genes without a scoliosis annotation in HPO 2022-02-14, 129 gains by
  2026-09-01; full model AUROC 0.753 against 0.649 for publication count plus annotation depth. The AMC-only form of
  the primary test above was seen as a secondary (181 genes, 17 gains, AUROC 0.577 against 0.435) and can no longer be
  run unseen. Proposed, for the user to confirm: M15 enters the Tier 3 family with the follow-up session's primary and
  this deviation stated; further positive-unlabelled modelling is secondary. Forward ranking:
  `gp_forward_predictions_2026.csv` (use ranks; probabilities are under-dispersed).

### M16 — Onset-rate proxy (physics meets RNA)
- **Question.** Are genes whose fetal expression switches on abruptly over-represented among scoliosis genes?
- **Design.** Onset steepness per gene from the developmental time series cached by M5; steepness definition fixed
  before the outcome is joined.
- **Primary test.** Firth logistic regression of intersection membership on onset steepness with M0 covariates.
- **Caveat.** Expression steepness is a proxy for the rate of force onset in M4, not a measurement of it.

### M17 — Cross-species phenotype label (comparative genomics)
- **Question.** Do orthologues of intersection genes show spine-curvature phenotypes in zebrafish and mouse more
  often than orthologues of AMC-only genes?
- **Primary test.** Covariate-adjusted contrast restricted to genes with at least one characterised mutant, so that
  "never studied" is not counted as "no phenotype".
- **Use.** Supplies a scoliosis label independent of human case reports; also a secondary validation set for M15.
- **Caution 2026-11-30.** The follow-up session built mouse and zebrafish label tables and looked at AMC genes as a
  whole (mouse curvature in 66 of 411 AMC genes; zebrafish post-embryonic curvature in 10 of 158). It never computed
  the intersection vs AMC-only contrast. Save the M17 design before the partition column is merged with those tables.
  With 10 zebrafish events the zebrafish arm will not be assessable; plan the primary on mouse.

### M18 — Bounded nulls and evidence integration (statistics)
- Equivalence tests and minimum detectable effects for every null in M0–M13, so each reads as "any effect is smaller
  than X" instead of "not significant".
- A hierarchical Bayesian model combining all gene-level layers into one posterior per gene, with a study-bias term.

### M19 — Mathematics of the rod (mathematics, calculus)
- Rate-induced tipping analysis and an asymptotic formula for the critical onset rate in terms of the ratio of the
  force rise time to the stiffness adaptation time.
- Analytic optimal control (Pontryagin) compared with the numerical front-loaded schedule of M4.
- Stochastic rod: penetrance as the probability that noise carries the column across the threshold, giving a
  predicted penetrance curve as a function of force.
- **Gate.** Asymptotic and numerical thresholds agree within a tolerance fixed in advance.

### M20 — Three-dimensional, postnatal and closed-loop rod (physics, biophysics)
- Torsion, gravity and growth through adolescence; a proprioceptive sensor feeding back on muscle force, with gain
  and delay as parameters.
- **Pre-registered question.** Does a double curve without fusion appear? It did not in M4.
- **Gate.** Existing helix, twist and elastica benchmarks, plus stability-margin checks for the feedback loop.

### M21 — Variant-level chemistry (chemistry, structural biology)
- Folding-stability and interface predictions per variant for the hub proteins, using open-source predictors.
- Binding-pocket conservation for myosin inhibitors across myosin isoforms.
- **Primary test.** Predicted destabilisation differs between loss-type alleles and gain or dominant-negative
  alleles, with labels taken from M7 and M12.

### M22 — Cross-bridge model and the variant-to-spine chain (biophysics)
- A cross-bridge kinetic model converts published variant kinetics into the force parameter of the rod.
- Chain: M21 stability -> cross-bridge kinetics -> rod force -> predicted curve.
- Validation against reported genotype-phenotype pairs is attempted where the literature gives enough cases;
  otherwise "not assessable". Dimensional calibration is parked (P1).

### M23 — 2-oxoglutarate dioxygenase kinetics (biochemistry)
- Kinetic model of the collagen prolyl hydroxylases (P4HA2 lies in the chr5 deletion) and the HIF prolyl
  hydroxylases (the TNNI2-HIF3A-VEGF axis), which share cofactors and oxygen dependence.
- **Prediction sought.** Relative sensitivity of collagen maturation and of HIF signalling to oxygen and to
  hydroxylase inhibition. Relevant to how the HIF-pathway candidates of M5 should be read.

### M24 — RNA sequencing re-analysis and signature reversal (transcriptomics, pharmacology)
- Registry of public datasets first (AIS paraspinal muscle, animal models of the hub genes). Availability unchecked.
- Differential expression signatures, then reversal scoring against drug-perturbation profiles.
- **Primary test.** Drugs that pass the M5 sign filter reverse the disease signatures more than drugs it rejects.
- Research hypotheses only; not treatment guidance.

### M25 — Signed pathway reasoning and cell-cell signalling (pathway analysis)
- Signed causal reasoning from mechanosensors to transcription factors, using the M24 signatures.
- Ligand-receptor signalling between fetal muscle, tendon and cartilage cells, reusing the M8 atlas data.
- **Primary test.** Ligand-receptor pairs between myocytes and chondrocytes are enriched for AMC genes relative to
  expression-matched genes.

## Class B — needs the LD panel (now available) or biobank summary data

### M26 — Rare-variant burden for scoliosis (DNA sequencing)
- Gene-based burden results for scoliosis phenotypes from public biobank exome summaries.
- **Primary test.** AMC genes carry more burden signal than genes matched on length and constraint.

### M27 — Mendelian randomisation and colocalisation (statistical genetics)
- Muscle strength, lean mass and bone density as exposures; AIS as outcome.
- **Primary test.** Causal estimate of muscle strength on AIS (inverse-variance weighted, with pleiotropy-robust
  sensitivity estimators).
- Colocalisation of AIS loci with fetal expression quantitative trait loci, where such data exist.
- **Dependency.** LD reference panel (input 1; obtained). Exposure GWAS summary statistics still have to be retrieved.

## Class C — parked until new data exist

| Item | What it needs |
|---|---|
| P1. Dimensional calibration of the rod against spine imaging | Imaging data with gestational age or growth stage |
| P2. End-to-end validation of the variant-to-spine chain | Kinetic measurements for specific variants and matched phenotypes |
| P3. Patient methylation and patient RNA analysis | A patient cohort |

## M28 — Integration of Tier 3

One table of the eight primary tests (effect, CI, raw p, BH q, met / unmet / not assessable), one table of model
predictions with their assumptions, and an updated manuscript section and test suite.

**Required input (added 2026-11-30):** before writing the M28 tables and manuscript section, read the "Findings digest
for M28" at the top of FOLLOWUP_HANDOFF_TO_PIPELINE.md (shared-folder top level; artifact
46bc8a36-521a-41b3-9b17-7d33de7abf94) and WAVE2_SUMMARY.md (artifact 2efbdc5d-3ecc-46d7-86c8-37f5deb824f7). Report
the follow-up session's 11 tests in their own table, separate from the Tier 3 correction family, and cite them
without rerunning.

## Order within Tier 3

M15 first (its validation already exists; see the M15 status note), then M16 and M17. M18–M21 are independent of each other.
M22 needs M19–M21. M23 is independent. M24 precedes M25. M26–M27 start when their inputs exist. M28 runs last.
