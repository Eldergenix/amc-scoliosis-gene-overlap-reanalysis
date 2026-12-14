# results/m5 - sign-aware, time-windowed causal drug repurposing

**Computational hypotheses for research only. Not treatment recommendations; no row is evidence of clinical efficacy or safety.**

`safe_repurposed_drugs.csv` lists drug - gene - allele-class rows that were *not* rejected by the sign-consistency filter. `SAFE` means only that the drug's direction of action is opposite to the documented mechanism class of the gene in the sources used; it says nothing about efficacy, dosing, tissue exposure, placental transfer or toxicity. `needs manual review` rows were not auto-passed (mixed or unknown mechanism, or a drug action without direction).
`rejected_pairs.csv` lists every rejection with its reason. `mechanism_annotations.csv` and `expression_windows.csv` give the source of every call. Literature-curated rows carry `source_type = literature_curated` and are excluded from database-derived counts.
