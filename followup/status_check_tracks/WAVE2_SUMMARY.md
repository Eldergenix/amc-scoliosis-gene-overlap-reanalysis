# Second wave (2026-11-30): literature extraction v2 and the protein screen — lead summary

Two sub-agents ran in parallel; the lead checked design-before-result timestamps, recomputed the headline numbers from
the saved tables, and confirmed that neither script uses the gene-list partition or cell-type scores.
Research findings only; no clinical or treatment recommendation.

## Verdicts
| Track | Pre-registered primary test | Result | Verdict |
|---|---|---|---|
| LX2 | Extraction detects "scoliosis absent" in a paper's patients (70 fresh paper–gene pairs) | sensitivity 9/22 = 0.41 (0.23–0.61), specificity 46/48 = 0.96 | not supported |
| PW | At least one of 1,544 blood proteins shows a causal signal for AIS (European data on both sides) | 0 pass the screen threshold; 72 nominal against 77 expected by chance | not supported |

## LX2 — extraction, second version ([LX2_results.md]({{artifact:b7bd8bc8-b80e-48ce-b8c1-07eb10fe3493}}))
- **The first pilot's good result on presence did not replicate.** On fresh papers from other genes, "scoliosis present"
  was found in 19 of 30 curated-positive pairs (0.63; target 0.85); specificity 39/40.
- **Cause, from reading all 27 disagreements (by the sub-agent that built the method, not blind):** in 20 the paper text
  holds no scoliosis statement at all; per-patient data sit in supplementary files or image tables, which the curators
  used. Two were extraction errors, three curator inference or gaps, two ambiguous.
- Post hoc split by the extraction's own "data only in supplement or image" flag: unflagged pairs (49) presence 16/17,
  absence 9/11; flagged pairs (21) presence 3/13, absence 0/11.
- Reading spreadsheet/Word supplements for 12 flagged pairs changed 5 presence calls and 1 absence call, all towards
  agreement (exploratory).
- The new "k of n" rule produced no absences on fresh papers: such statements mixed new and published cases.
- Declared limits: 70 pairs, not 90 (only 10 open-access pairs existed in one stratum); development was cut to 10 pairs
  with no revision because of the model-token ceiling, and a known flaw (general negatives entered as explicit) was
  frozen in; 38% of candidate papers are open access; about 16,500 input tokens per paper.
- Files: [LX2_preregistration.md]({{artifact:d88375b1-d832-4ae8-b006-3ccf2ec75ad3}}), [LX2_frozen_config.md]({{artifact:d162ec4f-553a-485c-ab84-e532636e731e}}), [lx2_fresh_scored.csv]({{artifact:3f64bf8d-af60-4d32-859d-d003ee567244}}), [lx2_adjudication.csv]({{artifact:36ddfc03-2dbe-44d1-a555-1360dfaf0f54}}),
  [lx2_results.csv]({{artifact:a3287107-d2f9-4e1e-a581-1ee0172416b6}}), [lx2_extract.py]({{artifact:b803ea50-a7c8-4241-abae-8a3695bfc696}}), [lx2_score.py]({{artifact:d8f9d3b9-d6a8-4e06-8f95-6f9452f13611}}).

**Consequence.** Text-only extraction is not a sound basis for a frequency atlas. The blocking step is reading
supplementary tables, including PDF ones, not the wording of the instructions.

## PW — protein screen ([PW_results.md]({{artifact:d65abd05-a493-4b12-bac4-a2838b25c768}}))
![Observed against expected p-values for the protein screen]({{artifact:4605fa28-521b-4120-bf48-3dd756b552c5}})

*Each dot is one protein. Dots on the dashed line are what chance alone produces; the red line is the screen threshold.
(a) Pre-registered European analysis. (b) Exploratory analysis with European protein instruments and the Japanese AIS
study; the whole curve sits above the line, which reflects inflation in that study as well as any real signal.*

- **Primary (European protein instruments → European AIS, 1,358 cases): nothing passes.** Smallest p: prothrombin (F2),
  p = 2.3e-4, about 7-fold short of the threshold. All pre-registered sensitivity analyses are also null.
- **Power is low.** The median protein could only have been detected at an odds ratio of 2.7 per SD; 225 proteins at 1.5 or
  less. Small and moderate effects are not excluded.
- **Exploratory, cross-ancestry (European instruments → Japanese AIS, 5,327 cases; 1,249 proteins):**
  - BOC: OR 0.42 per SD higher protein (0.30–0.59), p = 7.7e-7; shared-signal probability 0.96 (post hoc). Not seen in
    the European primary (p = 0.83).
  - EFEMP1 (fibulin-3): OR 0.49 (0.35–0.70), p = 6.6e-5; same direction and size in the European primary (OR 0.51,
    p = 0.075).
  - Cautions: instruments and outcome come from different ancestries; the Japanese study is inflated (lambda 1.16);
    estimates in the two analyses barely correlate overall (Spearman 0.08). Hypotheses, not findings.
- **Triage** ([pw_triage.csv]({{artifact:e1a74986-d3d2-4231-9275-a09eb1e7f9e5}})): of the 20 top proteins (none significant) and the three Japanese-analysis proteins,
  6 have drugs in Open Targets; BOC, EFEMP1 and PTPRM have none. Illustration of the pipeline only.
- **Cross-check with published patient plasma proteomics** (PMID 41380998): direction agrees for 14 of 32 shared
  proteins, which is chance level.
- **Data-quality finding that matters for the pipeline:** the deposited GCST006902 file has inverted allele labels, and
  the European AIS file (GCST90179478) has an undocumented allele convention, settled here from three curated risk
  alleles ([pw_gate_q1_risk_allele_loci.csv]({{artifact:95859413-3cf2-4de4-8813-e8b91e51914d}})). The allele rule was amended after its first result was seen and
  before any protein data were merged; the screen's verdict uses two-sided p-values and does not depend on it.
- Other declared deviations: the Open Targets connector's approval card went unanswered, so the same public Open Targets
  API was called directly; full protein summary statistics were not downloaded (slow link), so colocalisation uses
  credible sets; replication with a second protein platform covers 4 of the top 20 proteins.
- Files: [PW_preregistration.md]({{artifact:c25e3cbe-5035-4ded-9e4f-7a41890602fa}}), [pw_mr_results.csv]({{artifact:886dd07a-3768-499a-a4eb-f3bbfaa61f6c}}) (all 1,544 proteins), [pw_instruments.csv]({{artifact:18df1afa-2fdc-464d-afb1-e5a467b12544}}),
  [pw_coloc.csv]({{artifact:23ce7563-c986-4a33-9bd5-dcd52dda5ce8}}), [pw_sensitivity_summary.csv]({{artifact:547aedb6-c6c9-4a14-95cc-44c5e6e41353}}), [pw_proteomics_crosscheck.csv]({{artifact:98342ec0-54c0-4909-b82c-ab80f05280cf}}), [pw_data_sources.csv]({{artifact:6eff3673-d0ab-4a62-8b23-7ececf114d27}}),
  [pw_analysis.py]({{artifact:c583b657-ff50-4cca-bdae-953cfbbc919d}}).
