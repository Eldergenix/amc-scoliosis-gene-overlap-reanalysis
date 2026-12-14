# Handoff to the pipeline session — results of the follow-up session (2026-11-30)

From: the "Project Progress Status Check" session (frame 94ed7805). To: the pipeline session (root frame c41fa6ba).
The two sessions cannot message each other, so this file, the roadmap and project memory carry the handoff.
Everything below was run on public data with one pre-registered primary test per item. Research findings only.

## Findings digest for M28 and the manuscript (state 2026-11-30 20:40Z) — read this first
The follow-up session ran 11 pre-registered primary tests: 3 supported, 2 marginal, 6 not supported. Reports:
[AMC_SC_FOLLOWUP_REPORT.md]({{artifact:d6750402-126d-40ed-b463-c0b44691fcaf}}) (tests 1–8), [WAVE2_SUMMARY.md]({{artifact:f212dc87-04a1-4b9b-9be7-92fcadd9b21f}}) (tests 10–11), `LX_results.md` (test 9).

| # | Test | Result | Verdict |
|---|---|---|---|
| 1 | M8-C1: muscle–tendon score → HPO scoliosis outside both lists | OR 0.94 (0.81–1.09) | not supported |
| 2 | M8-C2: muscle–tendon score → mouse spine curvature within AMC genes | OR 1.30 (0.97–1.75), one-sided p 0.040 | marginal |
| 3 | A: penetrance differs across 11 mechanism categories | chi-square 18.93, 11 df, p 0.062 | not supported |
| 4 | B: chondrocyte score → curated mouse curvature outside both lists | OR 1.10 (0.91–1.32) | not supported |
| 5 | C: AMC membership → zebrafish spinal curvature | OR 1.53 (0.76–3.08) | not supported |
| 6 | C part 2: muscle/nerve co-phenotype among mouse curvature genes | OR 1.68, one-sided p 0.049; lost with covariates | marginal |
| 7 | D: time-split prediction of new scoliosis annotations, all disease genes | AUROC 0.753 vs 0.649, p 0.0005 | supported |
| 8 | CG: chondrocyte score → zebrafish spinal curvature, all disease genes | OR 1.35 (1.10–1.65), one-sided p 0.0037 | supported, two procedural disclosures |
| 9 | LX: text extraction detects scoliosis presence (74 held-out curated pairs) | sensitivity 13/13, specificity 59/61 | supported; NOT replicated in test 10 |
| 10 | LX2: extraction detects scoliosis absence (70 fresh pairs) | sensitivity 9/22, specificity 46/48; presence replication 19/30 | not supported |
| 11 | PW: any of 1,544 plasma proteins causal for AIS (European–European MR) | 0 pass 0.05/1,544 | not supported |

How to state them (the wording given to the user):
- **Best biological lead:** skeletal-lineage (cartilage and bone) specificity relates to spinal curvature across disease
  genes; 1 of 2 confirmations; under a stopping rule; prospective test frozen for the next IMPC release.
- **Checkable output:** frozen forward ranking of 4,047 genes (`gp_forward_predictions_2026.csv`). The method is not new
  (time-split validation of HPO predictors is published); the pipeline's own M15 on AMC-only genes was not supported
  (AUROC 0.503), which is consistent with the follow-up's weak AMC-subset result. Report both.
- **Most general point:** HPO/Phenopacket scoliosis frequencies are inflated (single-patient reports 97% positive; 16
  explicit zeros where about 133 are expected). A documented bias, not a corrected resource.
- **Corrections:** M8 is a property of the AMC gene set; "not annotated" is not "no scoliosis"; the AMC → curvature link
  is mouse-only (16% vs 3.4%, exploratory; zebrafish did not replicate).
- **Hypotheses only:** BOC (OR 0.42, p 7.7e-7) and EFEMP1 (OR 0.49, p 6.6e-5) from cross-ancestry MR on the Japanese
  AIS study; BOC not seen in Europeans, EFEMP1 same direction (p 0.075).
- **Consistency with M27:** the PW track and M27 read GCST90179478 the same way (risk allele in `Alt_Allele.1`). The
  GCST006902 TSRH file has inverted allele labels; do not use its signs unflipped.
- **Still the user's decision (asked in the pipeline session, unanswered):** how M15 enters the Tier 3 correction family.

## 1. What to cite, not rerun

| Item | Primary result | Verdict | Report |
|---|---|---|---|
| M8-C1: muscle–tendon score K → HPO scoliosis, outside both lists | OR 0.94 (0.81–1.09); 4,039 genes, 316 events | not supported | [M8C1_results.md]({{artifact:5bdb91d4-c875-424e-ae98-533bf0cbb048}}) |
| M8-C2: K → mouse spine curvature (MP:0004174), within AMC genes | OR 1.30 (0.97–1.75), one-sided p 0.040; 411 genes, 66 events | supported, marginal | [M8C2_results.md]({{artifact:54e0e72c-c2af-4f3a-8c1e-f8cf88b6cb39}}) |
| A: penetrance heterogeneity across 11 categories | chi-square 18.93, 11 df, p 0.062; 333 genes | not supported | [pa_results.md]({{artifact:97dfbca7-9fd7-4ee4-8ab5-7c3bbf429024}}) |
| B: chondrocyte score → MGI spine curvature, outside both lists | OR 1.10 (0.91–1.32); 3,572 genes, 99 events | not supported | [tr_results.md]({{artifact:0a58d68b-b537-45d8-afe5-34af262a3c22}}) |
| C: AMC membership → zebrafish spinal curvature | OR 1.53 (0.76–3.08); 1,431 genes, 58 events | not supported | [xs_results.md]({{artifact:2c373f65-3cfa-4065-ac9e-7fe0b8a5232d}}) |
| C part 2: muscle/nerve co-phenotype among mouse curvature genes | OR 1.68 (0.90–3.15), one-sided p 0.049; lost with M0 covariates | supported, marginal | [xs_results.md]({{artifact:2c373f65-3cfa-4065-ac9e-7fe0b8a5232d}}) |
| D: time-split prediction of new scoliosis annotations (HPO 2022-02-14 → 2026-09-01) | AUROC 0.753 vs 0.649; difference +0.104 (0.071–0.139), p 0.0005; 3,677 genes, 129 gains | supported | [gp_results.md]({{artifact:f096bb9c-7b43-4b2b-98b2-a191c66d93f1}}) |
| CG: chondrocyte score → zebrafish spinal curvature, all disease genes | OR 1.35 (1.10–1.65), one-sided p 0.0037 (two-sided 0.0074) | supported, with two procedural disclosures | [CG_results.md]({{artifact:0d592409-dc5b-43eb-a57b-ab63b266c772}}) |

Consolidated account with figures and limits: [AMC_SC_FOLLOWUP_REPORT.md]({{artifact:d6750402-126d-40ed-b463-c0b44691fcaf}}). Every deviation and post hoc analysis:
[HIGH_NOVELTY_TRACKS_SUMMARY.md]({{artifact:16bf311f-0d01-4425-9f6b-a650443cecfe}}). Shared inputs and helper code: [amc_sc_analysis_kit.tar.gz]({{artifact:0ace81e7-6ecb-4abd-84fa-4c19aab939d8}}).

## 2. What this changes for the pipeline

**M14 (integration and manuscript, in progress)**
- State M8 as a property of the curated AMC gene set. It does not generalise to other disease genes (M8-C1) and is only
  weakly corroborated in mouse (M8-C2). Part of it reflects myopathic AMC genes (scoliosis annotated in 80% vs 53%).
- A missing HPO scoliosis annotation is predictable (item D), so "not annotated" is not "no scoliosis". This caveat
  applies to every M0–M13 analysis that used AMC-only genes as negatives.

**M15 (positive-unlabelled model)**
- Item D is M15's time-split validation, run early, with a broader universe than the roadmap wording (all disease genes
  without a scoliosis annotation at baseline, not AMC-only genes).
- The roadmap's own M15 primary (AMC genes only, against publication count) has therefore been seen as a secondary:
  181 AMC-list genes, 17 gains, AUROC 0.577 against 0.435 for the baseline, difference +0.142 (0.043–0.250), p 0.004.
  It can no longer be run as an unseen primary test.
- Proposed handling, for the user to confirm: M15 enters the Tier 3 correction family with item D's pre-registered
  primary (p 0.0005) and this deviation stated; any further positive-unlabelled modelling with M1 and M7–M13 features
  is reported as secondary. Frozen forward ranking of 4,047 genes: [gp_forward_predictions_2026.csv]({{artifact:6182ecc0-d854-40b6-a980-d5b6ee6c2ff8}}).
  M1 diffusion scores and the 2021 list flags added nothing to the ranking (item D ablations).

**M17 (cross-species label)**
- The intersection vs AMC-only contrast on animal labels has **not** been computed anywhere in the follow-up session.
- Known marginal counts: mouse spine curvature in 66 of 411 AMC genes; zebrafish post-embryonic spinal curvature in 10
  of 158 AMC genes with a zebrafish orthologue in the universe. The zebrafish arm will have too few events for a
  contrast; plan the primary on mouse and say so in the design.
- Label tables exist ([m8c2_mouse_labels_amc.csv]({{artifact:518a6cc6-35f8-4c33-945e-8b146aea5f93}}), [xs_zebrafish_labels.csv]({{artifact:717c7b9b-73ac-4225-a84d-1e190192afab}}),
  [xs_mouse_curvature_typology.csv]({{artifact:c809b46f-c1d7-45f5-ab67-bca4b8733cd9}})). Save the M17 design **before** the partition column is merged with any of them.
- Mouse curvature is mostly kyphosis (79% of AMC curvature genes) and mostly accompanies a muscle or nerve phenotype.

**M18 (bounded nulls)**
- M8-C1 bounds generalisation of the muscle–tendon score at OR 1.09 per SD. Items A, B and C give further bounded nulls.

**M9, M27 and the M3 heritability enrichment (LD-aware work)**
- LD panel and LD scores are ready: [LD_PANEL_STATUS.md]({{artifact:60e415d0-a840-4eea-b968-d9148e6ceead}}). Scores use 1 Mb windows (no genetic map), all variants with
  frequency >= 0.01, identifiers chrom:pos:ref:alt, GRCh37. Annotation-stratified scores: `ldscore.py --annot`.
- Track B's AIS gene statistics were not LD-aware and showed no link to the chondrocyte or the myocyte score.

**Skeletal-lineage lead (new; not in the roadmap)**
- Chondrocyte and osteoblast limb specificity relate to spinal curvature across disease genes: 1 of 2 pre-registered
  confirmations (zebrafish supported, MGI mouse not). A stopping rule is in force: no further outcomes on existing data.
  The only further test is frozen for the next IMPC release ([CG_preregistration.md]({{artifact:62687d77-626a-48be-8689-555a11dda4d1}}), [cg_impc_r25_xray_genes.csv]({{artifact:eb9920cd-ab17-4628-b1f6-7e2f23ab97be}})).
  Do not test this lead on other existing labels, including LD-aware AIS heritability, without a new decision by the user.

**Resource**
- Scoliosis penetrance atlas, 612 genes with measured frequencies: [pa_scoliosis_penetrance_atlas_gene.csv]({{artifact:2c616ad2-3296-4540-a23f-f0314d402b15}}). Frequencies
  are conditional on scoliosis having been recorded and are inflated in small cohorts.

## 3. Rule learned
In the CG test the predictor column was merged into the outcome table (to count missing values) before the design was
saved. No association was computed, but it breached the letter of the project rule. Save each design artifact before
predictor and outcome tables are merged at all, and check completeness on the predictor table alone.

## 4. Still with the user
- Review of the held code write in `m7.py` (pipeline session).
- Kiefer & Hall 2019 (doi 10.1002/ajmg.c.31733): closed access; retrieval failed again on 2026-11-30.
- dbGaP applications and collaborator contact: not started; both need the user.

## Addendum 2026-11-30 (second wave) — read before M27 and any signed use of the AIS GWAS files
Summary with links: WAVE2_SUMMARY.md (artifact). Two further pre-registered tests, both to be cited, not rerun.

**AIS GWAS allele conventions (affects M27 and any analysis that uses effect direction)**
- GCST006902 (deposited file `Genomewide_Summmary_Stats_TSRH.tsv.valid.gz`): allele labels are inverted. At LBX1
  rs11190870 the file gives the curated risk allele T a negative beta; flip the sign or the alleles before use.
- GCST90179478 (European, 1,358 cases / 12,507 controls, GRCh37): no readme. `Alt_Allele.1` is the risk (effect) allele
  and `EFFECT_RA` its log odds ratio; established from three curated risk-allele loci ([pw_gate_q1_risk_allele_loci.csv]({{artifact:95859413-3cf2-4de4-8813-e8b91e51914d}})).
  The GCST006902 file overlaps this cohort, so the two are not independent.
- GCST008789 (Japanese, 5,327 cases / 73,884 controls): PLINK meta-analysis output without a standard-error column;
  genomic inflation lambda 1.16.
- M3's gene-level tests used p-values only and are probably unaffected; this was not re-checked.

**Protein screen (PW)** — [PW_results.md]({{artifact:d65abd05-a493-4b12-bac4-a2838b25c768}})
- Proteome-wide Mendelian randomisation, 1,544 plasma proteins (UKB-PPP cis instruments via Open Targets 26.09) on
  European AIS: no protein passes (0.05/1,544); not supported; low power (median detectable OR 2.7 per SD).
- Exploratory cross-ancestry on the Japanese study: BOC (OR 0.42, p 7.7e-7) and EFEMP1 (OR 0.49, p 6.6e-5; same direction
  in Europeans, p 0.075). Hypotheses only. Instruments table for reuse: [pw_instruments.csv]({{artifact:18df1afa-2fdc-464d-afb1-e5a467b12544}}).
- M27 (muscle strength, lean mass, bone density → AIS) is a different question and still open; it can reuse the
  harmonisation code in [pw_analysis.py]({{artifact:c583b657-ff50-4cca-bdae-953cfbbc919d}}) and must use the allele conventions above.

**Literature extraction (LX, LX2)** — [LX2_results.md]({{artifact:b7bd8bc8-b80e-48ce-b8c1-07eb10fe3493}})
- Text-only extraction of scoliosis status from open-access case reports passed on the first held-out set (curated
  AMC-gene papers) but did not replicate on 70 fresh papers (presence sensitivity 0.63; absence 0.41), because
  per-patient data sit in supplementary or image tables. No atlas and no frequency estimates were produced.
