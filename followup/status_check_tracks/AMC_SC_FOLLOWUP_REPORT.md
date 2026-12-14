# AMC-SC follow-up report: what determines scoliosis among disease genes (2026-11-30)

Computational re-analysis on public data. Eight pre-registered tests, each with its design saved before any association
between outcome and predictor was computed (one procedural exception, test 8, is disclosed in section 2). Research findings only; not validated for clinical use, and no clinical recommendation follows.

## Summary
1. **Unrecognised scoliosis genes are predictable.** A model that uses only what was known in February 2022 ranks the
   genes that gained a scoliosis annotation by September 2026 better than publication count and annotation depth
   (AUROC 0.753 vs 0.649). A ranking of 4,047 currently unannotated genes is frozen for future checking.
2. **Scoliosis tracks skeletal-lineage genes, not muscle–tendon genes, across disease genes.** Specificity for cartilage
   cells of the fetal limb is positively related to scoliosis or spinal curvature on five labels in three species
   (odds ratios 1.10–1.35 per SD). One of its two pre-registered confirmatory tests was supported (zebrafish, OR 1.35,
   1.10–1.65) and one was not (curated mouse mutants, OR 1.10, 0.91–1.32). Osteoblast specificity behaves the same way
   in zebrafish (post hoc), so "skeletal lineage" describes it better than "cartilage" alone. Muscle–tendon specificity
   shows no association on any of the five labels.
3. **The muscle–tendon signal (M8) is confined to the contracture gene set.** It does not generalise to other disease
   genes (OR 0.94, 0.81–1.09) and is only weakly corroborated in mouse within the set (OR 1.30, 0.97–1.75).
4. **A scoliosis penetrance atlas** gives measured frequencies for 612 genes and documents strong reporting biases.
5. **Two ideas were narrowed.** A split into "muscle–tendon route in contracture genes, cartilage route elsewhere" is
   not supported, and the link between contracture genes and spinal curvature is seen in mouse but not replicated in
   zebrafish.

![Cell-type specificity scores against scoliosis and spinal-curvature labels]({{artifact:90fa13ed-b7f2-4f6d-8ba8-b5b436b7eb42}})

*Figure 1. Odds ratio per standard deviation of two fetal limb specificity scores for five labels. (a) Cartilage-cell
(chondrocyte) score. (b) Muscle–tendon score (mean of the skeletal-myocyte and tenocyte/fibroblast scores). Filled
circles are pre-registered primary tests; open circles are secondary or exploratory estimates, including the human
annotation estimate that generated the cartilage hypothesis. Bars are 95% confidence intervals. All models adjust for
coding length, publication count, tissue specificity and constraint; models on curated databases also adjust for
annotation depth, and the zebrafish model for contracture-list membership. The labels cover different gene sets, stated under each row,
so the rows are separate estimates and not replicates of one experiment. Values: [fig_evidence_table.csv]({{artifact:207fb6d5-403a-4df4-893b-33b25eddea4d}}).*

## Pre-registered primary tests

| # | Test | Result | Verdict | Report |
|---|---|---|---|---|
| 1 | M8-C1: muscle–tendon score → human scoliosis annotation, outside the gene lists | OR 0.94 (0.81–1.09); 4,039 genes, 316 events | not supported | [M8C1_results.md]({{artifact:5bdb91d4-c875-424e-ae98-533bf0cbb048}}) |
| 2 | M8-C2: muscle–tendon score → mouse spine curvature, within contracture genes | OR 1.30 (0.97–1.75), one-sided p = 0.040; 411 genes, 66 events | supported, marginal | [M8C2_results.md]({{artifact:54e0e72c-c2af-4f3a-8c1e-f8cf88b6cb39}}) |
| 3 | A: penetrance differs across 11 mechanism categories | chi-square 18.93, 11 df, p = 0.062; 333 genes | not supported | [pa_results.md]({{artifact:97dfbca7-9fd7-4ee4-8ab5-7c3bbf429024}}) |
| 4 | B: cartilage score → curated mouse spine curvature, outside the lists | OR 1.10 (0.91–1.32); 3,572 genes, 99 events | not supported | [tr_results.md]({{artifact:0a58d68b-b537-45d8-afe5-34af262a3c22}}) |
| 5 | C: contracture-list membership → zebrafish spinal curvature | OR 1.53 (0.76–3.08); 1,431 genes, 58 events | not supported | [xs_results.md]({{artifact:2c373f65-3cfa-4065-ac9e-7fe0b8a5232d}}) |
| 6 | C part 2: contracture genes among mouse curvature genes more often carry a muscle or nerve phenotype | 68% vs 58%; OR 1.68 (0.90–3.15), one-sided p = 0.049 | supported, marginal; lost when covariates are added | [xs_results.md]({{artifact:2c373f65-3cfa-4065-ac9e-7fe0b8a5232d}}) |
| 7 | D: time-split prediction beats publication count plus annotation depth | AUROC 0.753 vs 0.649; difference +0.104 (0.071–0.139) | supported | [gp_results.md]({{artifact:f096bb9c-7b43-4b2b-98b2-a191c66d93f1}}) |
| 8 | CG: cartilage score → zebrafish spinal curvature, all disease genes | OR 1.35 (1.10–1.65), one-sided p = 0.004; 1,431 genes, 58 events | supported | [CG_results.md]({{artifact:0d592409-dc5b-43eb-a57b-ab63b266c772}}) |

Tests 1–2 were designed and run by the lead; tests 3–7 by four sub-agents and audited by the lead (design artifacts
saved before result artifacts; headline numbers of tests 4, 5 and 7 recomputed from saved files); test 8 by the lead.

## Results

### 1. Predicting which genes will be recognised as scoliosis genes
![Time-split prediction of genes that gain a scoliosis annotation]({{artifact:73e67bc0-2abb-42ef-a1cd-1a36e8d63bdf}})

*Figure 2. (a) ROC curves, (b) precision–recall curves and (c) gains captured among the top-ranked genes for the full
model and the baseline; (d) change in AUROC when feature blocks are added or removed.*

- Universe: 3,677 genes annotated in the February 2022 phenotype database without a scoliosis term; 129 gained one by
  September 2026.
- Ten of the top 50 ranked genes gained the annotation (20%, against 3.5% by chance); AUPRC 0.118.
- The gain comes from the gene's existing phenotype profile (musculoskeletal, vertebral, joint hypermobility). Mouse
  labels and fetal cell-type specificity add little. A permutation control and a leakage check passed.
- Forward ranking for future checking: [gp_forward_predictions_2026.csv]({{artifact:6182ecc0-d854-40b6-a980-d5b6ee6c2ff8}}) (top five: GLI3, VCP, COL11A1, SATB2, PLAA).
- Consequence: a missing scoliosis annotation is predictable, so "not annotated" is not "no scoliosis". This weakens every
  earlier analysis that treated unannotated genes as negatives, including test 1.

### 2. Skeletal-lineage specificity and scoliosis
- Origin: a hint in test 1's secondary analysis (five limb scores jointly, uncorrected p = 0.0086).
- Human penetrance (secondary): OR 1.22 per SD (1.08–1.37), similar inside and outside the contracture list.
- Systematic mouse screen (pre-registered secondary): OR 1.23 (1.02–1.47); not explained by overall pleiotropy.
- Curated mouse mutants (pre-registered primary): OR 1.10 (0.91–1.32), not supported.
- Zebrafish stable mutants (pre-registered primary): OR 1.35 (1.10–1.65), supported; permutation p = 0.005; stable when
  any single gene is left out (1.30–1.38).
- Cautions: (i) in mouse the cartilage score also related to hearing phenotypes, a failed negative control; in zebrafish
  both negative controls passed; (ii) the zebrafish design was corrected before it was saved (the first draft's gene
  set had too few events; on that set the estimate is 1.28, one-sided p = 0.055), and the score column was merged into
  the label table, to count missing values, before the design was saved; no association was computed before saving, but
  this breaches the letter of the project rule and the design file carries a correction; (iii) the score also relates to
  non-specific embryonic curvature in zebrafish (OR 1.22); (iv) common-variant AIS gene statistics show no link to the
  score in an analysis that ignores linkage disequilibrium; (v) the atlas is of the limb, not the spine.
- A prospective test is frozen for the next release of the systematic mouse screen: [CG_preregistration.md]({{artifact:62687d77-626a-48be-8689-555a11dda4d1}}),
  [cg_impc_r25_xray_genes.csv]({{artifact:eb9920cd-ab17-4628-b1f6-7e2f23ab97be}}).

### 3. Muscle–tendon specificity (M8) and the contracture gene set
- Within contracture genes the M8 association holds under an independent human label (OR 1.59) and weakly in mouse
  (test 2). Part of it reflects myopathic contracture genes carrying scoliosis more often (80% vs 53%).
- Outside the set there is no association on any label (Figure 1b).
- Hypothesis for a new test, from partly seen data: within contracture genes, mouse curvature that comes with a muscle
  phenotype tracks the muscle–tendon score (OR 1.78), and curvature without one tracks the cartilage score (OR 1.43).

### 4. Scoliosis penetrance atlas
![Scoliosis penetrance atlas]({{artifact:8934fb66-71f1-47bd-baf8-1c7bfcb9439c}})

*Figure 3. (a) Shrunken gene estimates with 95% intervals; (b) reported frequency against cohort size; (c) mean penetrance
by mechanism category; (d) agreement of the two human sources, which mostly cite the same papers.*

- Tables: [pa_scoliosis_penetrance_atlas_gene.csv]({{artifact:2c616ad2-3296-4540-a23f-f0314d402b15}}) (1,641 genes; 612 with a measured frequency) and
  [pa_scoliosis_penetrance_atlas_gene_disease.csv]({{artifact:05a982b9-9acb-44e3-9a27-33d28c9b22ad}}).
- Contracture-list genes show higher penetrance where scoliosis is recorded (0.465 vs 0.344; OR 1.62, p = 0.0004;
  secondary).
- Reporting biases: single-patient reports record scoliosis as present 97% of the time; frequency falls with cohort size
  (Spearman −0.54); 16 explicit zeros are recorded where about 133 would be expected.
- Frequencies are conditional on scoliosis having been recorded and come from selectively reported cohorts.

### 5. Contracture genes and spinal curvature across species
![Cross-species curvature results]({{artifact:37c6e2a4-76cd-4da6-b9af-7ffa84e7c534}})

*Figure 4. (a) Share of genes whose orthologue shows the phenotype; (b) co-phenotypes of mouse curvature genes;
(c) adjusted odds ratios for contracture-list membership.*

- Mouse: 66 of 413 contracture genes (16%) against 142 of 4,223 other disease genes (3.4%); exploratory.
- Zebrafish: 10 of 158 (6.3%) against 48 of 1,273 (3.8%); not supported. In the same genes the mouse odds ratio is 5.33.
- Mouse curvature is mostly kyphosis (79% of contracture curvature genes) and usually accompanies a muscle or nerve
  phenotype, which fits curvature that follows weakness; the difference from other curvature genes (test 6) is marginal
  and is lost when the gene-level covariates are added. Typology per gene: [xs_mouse_curvature_typology.csv]({{artifact:c809b46f-c1d7-45f5-ab67-bca4b8733cd9}}).

## What changed relative to the earlier framing
- The paper's one positive finding from the extension (M8) is a property of the contracture gene set, not a general
  principle.
- The most general statement the data now support concerns skeletal-lineage genes, with one of two confirmatory tests
  passed. It should be written as "supported in zebrafish and in human penetrance data, not confirmed in curated mouse
  data".
- The strongest single result is methodological and practical: scoliosis annotation gaps are predictable.

## Limits
- Every label except the systematic mouse screen is curated from the literature and carries study bias; publication
  count and annotation depth absorb it only partly.
- Mouse curvature is mostly kyphosis; zebrafish adult phenotypes are sparsely recorded (58 events).
- The fetal atlas is of the limb at post-conception weeks 5–9; spine-relevant cell types were not assessable.
- Each track's full list of deviations and post hoc analyses is in [HIGH_NOVELTY_TRACKS_SUMMARY.md]({{artifact:16bf311f-0d01-4425-9f6b-a650443cecfe}}).
- Secondary and post hoc estimates are uncorrected. Eight primary tests were run; with a Bonferroni threshold of
  0.05 / 8 = 0.00625, test 7 passes (p = 0.0005) and test 8 passes on its pre-registered one-sided p (0.0037) but not on
  its two-sided p (0.0074); the two marginal results do not pass.
- No experiment was performed; mechanisms and drug effects remain hypotheses.

## Frozen for future checking
- Gene ranking: [gp_forward_predictions_2026.csv]({{artifact:6182ecc0-d854-40b6-a980-d5b6ee6c2ff8}}), against future phenotype-database releases.
- Cartilage score against the next systematic mouse-screen release: [CG_preregistration.md]({{artifact:62687d77-626a-48be-8689-555a11dda4d1}}).
- Not computed anywhere, reserved for roadmap step M17: intersection vs AMC-only genes on animal labels.

## Files
Designs: [M8C1_preregistration.md]({{artifact:9fda99d6-f382-46ff-ad2a-a5011ab06820}}), [M8C2_preregistration.md]({{artifact:a630ebe7-6233-405f-a907-8b859def818e}}), [pa_preregistration.md]({{artifact:1d870225-758d-47f3-a469-f61d383cff22}}), [tr_preregistration.md]({{artifact:16a4c8f0-3a8c-48a0-9eaa-ee247fd332be}}),
[xs_preregistration.md]({{artifact:84c59283-1824-426d-b2fa-c0b4feff6e7c}}), [gp_preregistration.md]({{artifact:b63c2f5e-fcb3-45fb-ae83-c3c30923b19e}}), [CG_preregistration.md]({{artifact:62687d77-626a-48be-8689-555a11dda4d1}}).
Track summary: [HIGH_NOVELTY_TRACKS_SUMMARY.md]({{artifact:16bf311f-0d01-4425-9f6b-a650443cecfe}}). Shared inputs: [amc_sc_analysis_kit.tar.gz]({{artifact:0ace81e7-6ecb-4abd-84fa-4c19aab939d8}}).
LD panel and LD scores: [LD_PANEL_STATUS.md]({{artifact:60e415d0-a840-4eea-b968-d9148e6ceead}}).
Further figure: [tr_fig_two_routes.png]({{artifact:bffa4457-0ab0-44bb-a027-9455e69eda4d}}).
