# CHANGELOG_m25 — M25: signed pathway reasoning and cell-cell signalling

Track log of one step of the Tier 3 roadmap (NEXT_STEPS_POST_M6.md, section M25). Own working copy; the lead merges
the bundle and re-runs the gate. Seed 42. Environment `amcsc`. No package added.

## 0. Design (pre-registration)

**Logged: 2026-11-30T17:07:17+00:00 (UTC).** At this time NO table had been merged with any other table: the
ligand-receptor tables had not been joined to the expression table, to the gene catalogue or to each other; the
signed graph had not been joined to the signatures or to the mechanosensor list; no count by AMC membership or by
partition had been made of anything. What had been inspected, each table on its own: column names and row counts of
all inputs; cell-type labels and cell numbers of the M8 table; names, roles and row counts of the 15 M24
signatures; the `omnipath_dataset` values of the M5 graph (and the number of DoRothEA transcription factors with at
least 10 targets, 105); the first lines, column names, the share of complex rows (2,051 of 6,658) and the distribution of the number
of resources per row of the OmniPath `ligrecextra` file; the category counts of the OmniPath `intercell` file;
term names in the Gene Ontology file and the number of human proteins annotated to three terms (19, 28, 22);
the columns of `m15_genomewide_features.parquet`; the CellPhoneDB documentation (threshold).

### 0.1 Questions
* **Part 2 (carries the PRIMARY TEST).** Are genes that take part in ligand-receptor signalling between fetal
  skeletal myocytes and chondrocytes enriched for AMC genes (the 441 genes with `in_A`), relative to
  ligand/receptor genes with the same role and the same expression in the two cell types?
* **Part 1 (exploratory, no primary test).** Do the M24 expression signatures agree in sign with what the signed
  causal graph predicts for transcription factors downstream of mechanosensors?

### 0.2 Sources (one probe per host; log in `data/processed/m25_source_probes.json`)
| Source | Host | Release / date | Use |
|---|---|---|---|
| OmniPath `interactions`, dataset `ligrecextra`, human, academic licence | omnipathdb.org (reachable, HTTP 200; granted in M5) | omnipath-server 0.1.5 (`/about`), retrieved 2026-11-30 | ligand-receptor pairs |
| OmniPath `intercell`, categories `ligand`, `receptor`, proteins | omnipathdb.org | same | role of each protein |
| CellPhoneDB documentation (README.md, docs/RESULTS-DOCUMENTATION.md, branch master) | raw.githubusercontent.com | retrieved 2026-11-30 | source of the expression threshold: "expressed in the corresponding cell type by more than 10% of cells (`threshold = 0.1`)"; complexes: all subunits |
| Gene Ontology `go-basic.obo` (data-version releases/2026-07-26) and `goa_human.gaf.gz` (generated 2026-05-21) | cached in M0 | - | mechanosensor list |
| HGNC complete set (project release 2026-11-20) | cached in M0 | - | UniProt accession -> HGNC ID (`causal.uniprot_to_hgnc`), protein-coding status |
| M5 signed graph `results/m5/signed_graph_edges.parquet`; M11 layer `data/processed/m11_mechanical_coupling_edges.csv` | repository | - | Part 1 |
| M24 signatures `data/processed/m24_signatures.parquet` (15 kept signatures) | repository | - | Part 1 |
| M8 table `data/processed/m8_celltype_expression.parquet` (atlas L: limb, 19,219 genes x 27 cell types; atlas C: Cao 2020) | repository | - | Part 2 |
| M0 covariates `data/processed/gene_covariates.parquet`; genome-wide `m15_genomewide_features.parquet` (publication count at the M15 cut-off) | repository | - | adjustment |

Cache members extracted (part 1 only): `hgnc/hgnc_complete_set.txt`, `go/goa_human.gaf.gz`, `go/go-basic.obo`,
`omnipath/about.txt(.gz)`, `omnipath/interactions_omnipath_dorothea.tsv.gz` (64 MB). No other cache part.

### 0.3 Part 2: definitions
* **Cell types** (atlas L, panel groups of M8, post-conception weeks 5-9): M = `skeletal myocyte` (1,656 cells),
  Ch = `chondrocyte` (12,860), T = `tenocyte/fibroblast` (13,288). If M or Ch were missing the primary would be
  'not assessable'; both labels exist.
* **Expressed**: gene g is expressed in cell type c if `frac_expressing(g, c) >= 0.10` (CellPhoneDB default).
* **Ligand-receptor pair set P (primary)**: rows of `ligrecextra` in which (i) source and target are single proteins
  (no `COMPLEX:` endpoint) whose UniProt accessions map to an approved protein-coding HGNC gene; (ii) the source
  protein has an `intercell` record with category `ligand`, scope `generic`, source `composite`, and the target
  protein one with category `receptor`, scope `generic`, source `composite`; (iii) the row is reported by at least
  two resources, counting distinct names in `sources` after removing everything from the first underscore
  (`HPRD_LRdb` counts as HPRD); (iv) ligand gene != receptor gene. Rows are collapsed to ordered gene pairs
  (ligand HGNC ID, receptor HGNC ID); every drop category is counted.
* **Active pair** in direction X -> Y: the ligand gene is expressed in X and the receptor gene is expressed in Y.
  **Directions counted in the primary: both, M -> Ch and Ch -> M** (a pair is a myocyte-chondrocyte pair if it is
  active in at least one of the two directions). Autocrine pairs (X = Y) are not counted.
* **Unit and outcome**: gene; y(g) = 1 if g is the ligand or the receptor of at least one active
  myocyte-chondrocyte pair, in the role and cell type that make the pair active.
* **Exposure**: a(g) = 1 if g is an AMC gene (`in_A`, 441 genes), joined by HGNC ID.
* **Universe U** (matching on 'being a ligand or receptor at all'): approved protein-coding HGNC genes that are the
  ligand or the receptor of at least one pair of P and have a row in atlas L. Genes outside U are never used as
  comparison genes in the primary test.
* **Analysed set U_e**: genes of U expressed in M or in Ch. A gene of U below the threshold in both cell types has
  y = 0 by definition whatever its partners are; after matching on expression it carries no information, so it is
  excluded (counted, by exposure, in the unadjusted table).
* **Matching variables** (all are functions of the gene's own annotation and own expression, not of its partners):
  role (ligand only / receptor only / both, in P); expression pattern (M only / Ch only / both); expression level
  e_M, e_Ch = `expr` (mean ln(CPTT+1) over all cells of the type), z-scored within U_e.

### 0.4 PRIMARY TEST (one)
Firth-penalized logistic regression (`amc_sc.firthx`) on the genes of U_e:

    logit P(y = 1) = b0 + b_AMC a + role (2 dummies; reference ligand only)
                     + expression pattern (2 dummies; reference M only) + z(e_M) + z(e_Ch)

Effect: odds ratio exp(b_AMC) with 95% profile-penalized-likelihood interval. Test: penalized likelihood-ratio test of
b_AMC = 0 (1 df), **one-sided, H1: odds ratio > 1** (enrichment; one-sided p = p/2 if b_AMC > 0, else 1 - p/2).
**'Supported' = one-sided raw p < 0.05 and odds ratio > 1.** Alpha 0.05; no correction here (the lead corrects
across the Tier 3 family). Reported next to it, without matching: the same model with a only (i) on U_e and (ii) on
U (2 x 2 table), so that the effect of matching is visible ("with and without adjustment").
**Not assessable** if M or Ch is missing from the atlas, if fewer than 20 AMC genes are in U_e, if fewer than 10
genes of U_e have y = 1 or fewer than 10 have y = 0, or if the Firth fit or its profile interval does not converge.
Thresholds (0.10; two resources), directions, universe, covariates and sidedness are fixed here and are not changed
after results are seen. The M0 covariates do not enter the primary test (it is not an intersection vs AMC-only
contrast; rule 6 applies to secondary S1).
Known limits, stated in advance: (a) the number of annotated partners of a gene in ligand-receptor databases grows
with how much the gene has been studied, and AMC genes are disease genes; the primary test matches on expression
and role as the roadmap fixes it, and S4f adds partner number and publication count; (b) the atlas is a limb atlas
at weeks 5-9, not spine or later fetal muscle; (c) co-expression of a ligand and a receptor in two cell types of
dissociated tissue is not evidence that the cells signal to each other (no spatial information); (d) fractions come
from a portal summary (M8), not from the per-cell matrix; (e) 1,656 myocytes.

### 0.5 Part 2: secondary analyses (p-values uncorrected, labelled secondary or exploratory)
* **S1 Intersection vs AMC-only (M0 covariates).** Outcome: intersection (1) vs AMC-only (0). (a) Among AMC genes in
  U: predictor x = y(g) (takes part in an active myocyte-chondrocyte pair). (b) Among all AMC genes: x = gene is in
  U (is a ligand or receptor at all). (c) Among all AMC genes: x = y(g), 0 for genes outside U. Each as Firth
  logistic regression, naive and adjusted for the four M0 covariates exactly as `m0.design` (complete cases, z-scores
  within the analysed set), two-sided. Not assessable for a model with fewer than 40 genes, fewer than 15 genes in
  either partition group, or fewer than 8 genes with x = 1 or with x = 0. AMC-only means 'no scoliosis annotation in
  the 2021 catalogue'; a missing annotation is predictable from a gene's earlier phenotype profile, so AMC-only genes
  are not verified negatives. Reading of rule R2: no chondrocyte or osteoblast specificity score is used anywhere in
  M25, and no expression level of chondrocytes or osteoblasts is entered as a predictor of a scoliosis or curvature
  label; S1 uses the binary pair-participation variable that the task names.
* **S2 Tenocyte pairs.** The primary model with the cell-type pair replaced by M-T, by T-Ch, and by 'any of the
  three pairs' (M-Ch, M-T, T-Ch; analysed set and covariates defined with the cell types of the pair(s)).
* **S3 Table of active pairs involving list genes**: every pair of P active in at least one of the six directed
  cell-type combinations in which the ligand or the receptor is one of the 1,116 catalogue genes, with partitions,
  fractions expressing, number of resources and flags per direction.
* **S4 Sensitivity of the primary** (same model, one change each): (a) threshold 0.05 and 0.20; (b) resource filter
  >= 1 and >= 3; (c) without the `intercell` role filter (source = ligand side, target = receptor side);
  (d) complexes included: `COMPLEX:` endpoints are expanded to their member proteins, a complex is expressed if all
  members are expressed (CellPhoneDB rule), every member gene takes part; (e) one direction only (M -> Ch; Ch -> M);
  (f) partner number and study intensity added: z log2(1 + number of partner genes in P) and
  z log10(1 + publication count at the M15 cut-off) from `m15_genomewide_features.parquet` (genes without a count
  dropped and counted); (g) expression pattern x role interaction replaced by exact strata: Mantel-Haenszel
  common odds ratio and Cochran-Mantel-Haenszel test over strata role x pattern x quartile of (e_M + e_Ch)
  (quartiles over U_e; strata without both exposure levels drop out).
* **S5 Context for 'enriched in general'**: among protein-coding genes of atlas L, (a) AMC membership vs being in U;
  (b) AMC membership vs y without any matching. 2 x 2 tables, Firth odds ratios.
* **S6 Second atlas (tenocyte pairs only)**: atlas C (Cao 2020, weeks 10-18) has skeletal muscle cells and muscle
  stromal cells but no chondrocyte; the S2 M-T model is repeated there with `frac_expressing >= 0.10`. Not a
  replication of the primary.
* **S7 Power** (descriptive): minimal detectable odds ratio at 80% power for the 2 x 2 version of the primary
  (`firthx.minimal_detectable_or`, grid 1.1 to 10 in steps of 0.1).

### 0.6 Part 1: signed causal reasoning (exploratory; method and all settings fixed here)
* **Mechanosensor list** (start nodes), from GOA human (2026-05-21), UniProtKB protein rows, qualifier without NOT,
  evidence code other than IEA, term or a descendant (is_a, part_of) in go-basic 2026-07-26:
  class `mechanosensitive_channel` = GO:0008381 mechanosensitive monoatomic ion channel activity;
  class `integrin` = GO:0008305 integrin complex; class `hippo_yap_taz` = GO:0035329 hippo signaling.
  Mapped UniProt -> HGNC. In addition the perturbed gene of each hub-model signature (MYH3, PIEZO2, RYR1, TNNI2,
  ZC4H2) is a start node of class `hub_control` (a gene already in a GO class keeps its GO class and is flagged).
* **Graphs**: G_db = M5 database graph (`source_type == database`); G_aug = G_db + the two M5 curated edges + the 14
  M11 mechanical-coupling edges (curated edges flagged; a result that exists only in G_aug is labelled so).
* **Transcription factors and activity**: TFs = sources of DoRothEA edges of the M5 graph (`omnipath_dataset`
  contains `dorothea`; confidence A and B); regulon = those edges with their signs. For signature s, u_t = rank-based
  inverse normal transform (Blom, average ranks) of the moderated t over all genes of s with an HGNC ID. Activity
  a_f(s) = sum over measured targets of sign x u_t / sqrt(n_f), n_f >= 10 measured targets, else not measured.
  Under exchangeable genes a_f is approximately N(0,1). This is a signed weighted-sum regulon score computed with
  numpy; no external solver.
* **Predicted sign** p(m,f) of TF f for an activated start node m: over all shortest directed paths from m to f
  (length <= 3 edges, all edge types), sign = sign(number of positive paths - number of negative paths), where the
  sign of a path is the product of its edge signs; 0 if tied or if no path of length <= 3 exists. Computed from
  powers of the signed and the absolute adjacency matrix; checked against explicit path enumeration in the tests.
* **Concordance score** (sign-consistency scoring in the manner of causal reasoning on signed graphs, without an
  integer programme): S(m,s,G) = sum_f p(m,f) a_f(s) / sqrt(number of TFs with p != 0), over measured TFs f != m;
  scored only if at least 5 TFs have p != 0 and at least 20 TFs are measured in s. S > 0: the signature agrees with
  increased activity of m; S < 0: with decreased activity. p-value: two-sided permutation of the activities over the
  measured TFs (B = 10,000, seed 42, p = (1 + #{|S*| >= |S|}) / (B + 1)). Benjamini-Hochberg q within signature
  and graph over the GO-defined start nodes, labelled exploratory.
* **Direction controls declared in advance** (reported whatever the result; they are not tests of the catalogue):
  S(PIEZO2) < 0 in the two Piezo2 conditional knock-out signatures; S(MYH3) < 0 in the four Myh3 knock-out
  signatures; S(ZC4H2) < 0 in the ZC4H2 knock-down signature. No direction is declared for RYR1 patients and Tnni2
  K175del. A control whose start node cannot be scored is 'not assessable'.
* **Sensitivity**: path length <= 2; thresholded version (TF called up/down if |a_f| >= 1.96, score = number of
  agreeing minus number of disagreeing TFs, same permutation p).
* **Summaries**: per signature and graph, number of start nodes scored, number with p < 0.05 next to 5% of the
  number scored, median S per class. Part 1 is 'not assessable' for a signature with fewer than 20 measured TFs.
* Known limits: DoRothEA regulons are not tissue-specific; the mouse signatures were mapped to human one-to-one
  orthologues in M24; the three AIS-versus-reference signatures do not agree with each other (M24); structural and
  channel proteins have few or no outgoing edges in signalling databases (M5), so several start nodes will not be
  scorable; MYH3 and PIEZO1/2 have outgoing edges only in the curated M11 layer.

### 0.7 Determinism, outputs
`amc_sc.m25.run()` regenerates `results/m25/` offline from the cache, byte-identically (tested). Outputs:
`m25_primary_test.json`, `lr_primary_and_sensitivity.csv`, `lr_secondary_partition.csv`, `lr_context_tables.csv`,
`lr_gene_table.csv`, `lr_active_pairs_list_genes.csv`, `lr_pair_set_counts.json`, `causal_start_nodes.csv`,
`causal_tf_activity.csv`, `causal_concordance.csv`, `causal_direction_controls.csv`, `causal_summary.csv`,
`m25_summary.json`; intermediates `data/processed/m25_lr_pairs.parquet`, `m25_mechanosensors.csv`,
`m25_source_probes.json`. Tests assert invariants, schemas, brute-force agreement and reproducibility only.


## 1. Execution log (after the design was logged)

* 2026-11-30 17:01-17:04 UTC (before the design). `omnipathdb.org` probed once (HTTP 200); `/about`, `ligrecextra` and
  `intercell` cached with `m5_fetch.fetch_gz`; CellPhoneDB documentation cached from `raw.githubusercontent.com`.
  Only layouts were read (section 0). A platform notice reported one blocked outbound connection after the probe
  cell; both requests of that cell returned HTTP 200, no request of this track failed, the failure log has no M25
  entry, and the host could not be identified. No host was requested.
* 17:07:17 UTC. Design logged; saved as an artifact (`m25_design_preregistration.md`, SHA-256
  `60ef260aa32e44ef3ea5f40b2ddc89d9a65c33f6021360a15de2663830e1728b`) before any merge.
* 17:15 UTC. First run of `m25.run()`: first merge of the ligand-receptor tables, the expression table and the
  catalogue, and of the graph, the mechanosensor list and the signatures.
* 17:17-17:25 UTC. The primary test was found not assessable (section 2.1). The marginal distribution of
  `frac_expressing` and the CELLxGENE processing documentation were then inspected (deviations D1, D2); post hoc
  thresholds, their robustness rows and two descriptive columns were added (D2-D4); a rule omission in the
  Mantel-Haenszel row was corrected (D5).
* Disk: 18.1 GB free at the start, 13.3 GB when the design was logged (other tracks were writing). This track
  extracted 64 MB from cache part 1, downloaded 0.58 MB and wrote under 3 MB of results. Working directory about
  260 MB in total (repository checkout 188 MB). No conda environment was created and no package was installed.

## 2. Results (all numbers are read from `results/m25/`)

### 2.1 PRIMARY TEST: **not assessable**
| Item | Value |
|---|---|
| `ligrecextra` rows | 6,658 |
| dropped: complex endpoint / unmapped or not protein-coding / role filter / fewer than 2 resources / shared gene | 2,051 / 93 / 1,831 / 117 / 0 |
| pairs in P (ordered gene pairs) | 2,540 (2,536 with both genes in atlas L) |
| universe U | 1,156 genes (603 ligand only, 530 receptor only, 23 both); 34 AMC genes |
| analysed set U_e (expressed in M or Ch at >= 10% of cells) | **52 genes, 3 AMC genes** (FBLN1, FGFR1, IGF2) |
| genes in an active myocyte-chondrocyte pair | 11 (2 AMC genes: FBLN1, FGFR1; 9 other genes) |

The pre-set minimum of 20 AMC genes in the analysed set is not met (3). **Outcome: not assessable; no effect size,
interval or p-value is reported for the primary test** (`m25_primary_test.json`). The M and Ch labels exist; the
analysis fails on the number of expressed ligand/receptor genes, not on the labels.

Why the analysed set is so small (found after the result, D1): the M8 limb table is the CZ CELLxGENE summary cube.
Its documentation (cached, `m25_refs/cellxgene_gene_expression_data_processing.mdx.gz`) states that "any gene/cell
combination counts less or equal than 3 are set to missing data" before the number of expressing cells is counted.
`frac_expressing` is therefore the fraction of cells with more than three counts of the gene, not the fraction with
a non-zero count that CellPhoneDB's 10% rule refers to. In this table the 95th percentile of the fraction over all
19,219 genes is 0.15 (chondrocyte), 0.10 (myocyte), 0.14 (tenocyte/fibroblast); 1,285, 936 and 1,271 genes reach
0.10. The threshold fixed in the design was taken from a method whose input is defined differently. This is a
design error of this step (the marginal distribution could have been inspected before the design was logged and
was not). The threshold was not changed for the primary test.

Unmatched versions (pre-registered as secondary; uncorrected): on U_e not assessable (same rule). On the whole
universe U (2 x 2): 2 of 34 AMC genes vs 9 of 1,122 other genes take part in an active pair, Firth odds ratio 9.02
(1.67-33.5), one-sided p 0.0074. **This rests on two genes** and is not matched on expression; it is not evidence
for the hypothesis.

### 2.2 Secondary analyses (uncorrected)
* **S1 intersection vs AMC-only.** (a) among AMC genes in U: not assessable (34 genes < 40; 2 genes with x = 1).
  (b) being a ligand or receptor at all, all AMC genes with complete M0 covariates (n = 437; 18 of 228 intersection,
  16 of 209 AMC-only genes are in U): odds ratio 1.03 (0.52-2.08), p 0.93 unadjusted; 0.73 (0.35-1.54), p 0.41
  adjusted for the M0 covariates. (c) active pair, all AMC genes: not assessable (2 genes with x = 1).
  AMC-only genes are not verified negatives (section 0.5).
* **S2 tenocyte pairs.** M-T, T-Ch and 'any of the three pairs': not assessable (5 AMC genes in each analysed set;
  73, 76 and 83 genes).
* **S3 table of active pairs involving list genes** (`lr_active_pairs_list_genes.csv`): 4 pairs at the fixed
  threshold: COL6A3 -> ITGB1 (T -> M, T -> Ch), COMP -> ITGB1 (Ch -> M, Ch -> T), FBLN1 -> ITGB1 (Ch -> M, Ch -> T,
  T -> M, T -> Ch), FGF7 -> FGFR1 (M -> Ch, M -> T, T -> Ch). Three of them are myocyte-chondrocyte pairs. With a
  threshold this strict the table is close to empty; it is not a list of the signalling that exists.
* **S4 sensitivity.** Matched model not assessable in every variant: threshold 0.05 (8 AMC genes of 84), 0.20
  (1 of 31), at least 1 resource (6 of 60), at least 3 resources (3 of 50), no role filter (12 of 120), complexes
  included (6 of 60), single directions (3 of 52), partner number and publication count (3 of 52), exact strata
  (3 of 52).
* **S5 context.** Among 19,209 protein-coding genes of atlas L (439 AMC genes), 34 AMC genes (7.7%) and 1,122
  other genes (6.0%) are in U: odds ratio 1.34 (0.92-1.87), two-sided p 0.12. AMC genes are not clearly enriched
  for ligands and receptors as defined here. Active pair without any matching: odds ratio 11.3 (2.2-39.9), p 0.008,
  2 AMC genes (same two genes as above).
* **S6 atlas C (M-T only).** Not assessable (9 AMC genes of 83 analysed genes). Cao fractions are fractions of cells
  with a non-zero count, but the data are sparse (sci-RNA-seq3).
* **S7 power.** Not computed (primary not assessable).

### 2.3 POST HOC exploratory analysis (added after the primary result was seen; D2, D3)
Thresholds 0.005, 0.01 and 0.02 were chosen after it was known that 0.10 leaves 3 AMC genes. They cannot change the
outcome of the primary test and their p-values are uncorrected and optimistic (the grid was chosen with knowledge of
the data, and three thresholds, three models each, were run).

| threshold | analysed genes / AMC | active: AMC / other | matched OR (95%), one-sided p | + partner number and publication count | exact strata (Mantel-Haenszel) |
|---|---|---|---|---|---|
| 0.005 | 328 / 21 | 19 of 21 / 191 of 307 | 5.25 (1.60-26.8), 0.0021 | 3.03 (0.73-18.2), 0.067 | 5.13 (1.10-24.0), 0.012 |
| 0.01 | 255 / 21 | 17 of 21 / 123 of 234 | 4.19 (1.52-14.1), 0.0023 | 2.48 (0.77-9.47), 0.066 | 5.86 (1.56-22.0), 0.0029 |
| 0.02 | 184 / 14 | 10 of 14 / 59 of 170 | not assessable (14 AMC genes) | not assessable | not assessable |

Reading: at thresholds where the model can be fitted, AMC ligand/receptor genes take part in an active
myocyte-chondrocyte pair more often than role- and expression-matched genes, but the excess shrinks to an odds ratio
of 2.5 to 3 with an interval that includes 1 once the number of annotated partners and the publication count are
added. AMC genes in U have about twice as many annotated partners (mean 8.1 vs 4.3; median 6 vs 3). The post hoc
signal is therefore at least partly a property of how thoroughly disease genes are annotated in ligand-receptor
databases. The 21 AMC genes are a few families (FGFR1/2/3, TGFB3/TGFBR1/TGFBR2, GDF5, WNT5A, PTHLH/PTH1R, IGF2/INSR,
ERBB3, ITGA6, CDON, SEMA3A, FGF9, COL6A3, FBLN1; ROR2 and ADGRG6 without an active pair), largely growth-factor
signalling (FGF, TGF-beta/BMP, WNT, PTHrP, IGF); this is a lead for a new pre-registered test with a per-cell matrix, not a result.
Post hoc S1c (intersection vs AMC-only, all AMC genes): odds ratios 0.87 to 0.93 adjusted (p 0.77 to 0.92), 1.25 to
1.33 unadjusted (p 0.59 to 0.64); 10 to 19 genes with x = 1. No indication that shared genes differ from AMC-only
genes in pair participation; power is very low.

### 2.4 Part 1: signed causal reasoning (exploratory; no primary test)
Data actually used:

| Item | Value |
|---|---|
| Start nodes | 73: 69 GO-defined (19 mechanosensitive channel, 28 integrin, 22 Hippo) + MYH3, RYR1, TNNI2, ZC4H2 as hub controls (PIEZO2 is GO-defined and flagged) |
| Start nodes that are graph nodes / have an outgoing edge | 55 / 42 in G_db, 46 in G_aug (the four added: MYH3, PIEZO1, PIEZO2, TNNI2, all through curated edges) |
| Mechanosensitive channels with an outgoing database edge | 1 of 19 (TRPV4) |
| Graphs | G_db 30,311 edges; G_aug 30,327 (2 M5 + 14 M11 curated edges) |
| Transcription factors | 335 with DoRothEA edges (6,745 edges); 58 to 102 with at least 10 measured targets per signature |
| GO-defined start nodes scored (path length <= 3) | 41 (G_db), 43 (G_aug) per signature; 24 distinct prediction vectors (G_aug) |
| Signatures | 15 (all assessable: at least 20 measured TFs) |

The M24 signatures were usable, so Part 1 is assessed. Findings:

1. **Direction controls: 2 of 6 scorable controls as declared, 4 opposite, 1 not assessable.** PIEZO2 in the two
   Piezo2 knock-out signatures: score -2.24 (p 0.47, soleus) and -4.51 (p 0.0029, gastrocnemius), both negative as
   declared. MYH3 in the four Myh3 knock-out signatures: +5.34, +1.21, +2.19, +4.45 (p 0.14, 0.45, 0.57, 0.52), all
   opposite to the declared sign and none distinguishable from the permutation null. ZC4H2: no outgoing edge, not
   assessable. All six scorable controls exist only in G_aug: they depend entirely on the curated M11 edges
   (PIEZO1/2 -> YAP1, CTNNB1, NFATC1; MYH3 -> SMAD3, MAPK14, CTNNB1). In the database graph none of the seven
   controls can be scored. The method therefore does not reliably recover the direction of a known perturbation
   here; for MYH3 the curated edges come from over-expression in HEK cells (M11 caveat) and may not describe a
   knock-out in muscle.
2. **Concordance scores across the GO-defined start nodes** (G_aug, path length <= 3): 645 scored
   start-node x signature combinations, 52 with permutation p < 0.05 (32 expected at 5%); 10 with exploratory
   Benjamini-Hochberg q < 0.05 (within signature), in three signatures: bone-marrow stromal cells AIS vs healthy
   (GSE110359): ITGB1; Piezo2 knock-out gastrocnemius: FAT4, LATS1, PIEZO1, PIEZO2 (PIEZO1 and PIEZO2 share one
   prediction vector, both from the curated layer); facet-joint osteoblasts apex vs non-curve (GSE324067): ITGB1,
   ITGB3, ITGB4, ITGB5, ITGB7. Start nodes are not independent hypotheses: the 43 scored nodes have 24 distinct
   prediction vectors and the integrin beta subunits share most of their downstream paths.
3. **Integrin beta-1 across the three AIS-versus-reference signatures** (G_db, exploratory, uncorrected): stromal
   cells -5.38 (p 0.0008), osteoblasts -12.67 (p 0.0002), paraspinal muscle +2.41 (p 0.45). Two of three signatures
   agree in sign with reduced integrin-beta-1 signalling; the third does not. M24 found the three signatures
   mutually uncorrelated; the osteoblast signature comes from primary cultures. The asymmetry signatures do not
   show it (idiopathic concave vs convex +7.60, p 0.052, opposite sign; osteoblast concave vs convex -1.98, p 0.23). This is a hypothesis, not a finding: no correction across the 15
   signatures, 4 graph-by-path-length variants and two score versions has been applied.
4. **Assumption check.** TF activities are not N(0,1) under these data (standard deviation 1.09 to 2.01 across
   TFs per signature), so the normal p-values in `causal_tf_activity.csv` are anti-conservative and the scores are
   not z-scores; only the permutation p-values are used. The permutation treats TFs as exchangeable and does not
   model the overlap between regulons.
5. Sensitivity: with path length <= 2, 18 to 21 GO-defined start nodes are scored (11 to 14 distinct vectors);
   10 of 15 signatures have at most one start node with p < 0.05. The thresholded score gives the same picture
   (`causal_summary.csv`).

### 2.5 Interpretation limits
* The primary question of M25 is unanswered. 'Not assessable' is not evidence against enrichment.
* The atlas is a limb atlas at weeks 5 to 9 without spatial information; fractions are portal summaries after a
  count filter. A per-cell matrix (blocked hosts, see M8) would be needed for a usable 'expressed' call.
* Ligand-receptor databases are literature-derived; partner number tracks study intensity.
* Nothing here bears on the stopping rule R2: no chondrocyte or osteoblast specificity score and no curvature, HPO or
  AIS label was used in Part 2; Part 1 uses expression signatures only as the scored outcome of graph predictions.
* Research hypotheses only; not treatment guidance.

## 3. Deviations and post hoc changes
| # | What | When (relative to results) | Effect |
|---|---|---|---|
| D1 | The marginal distribution of `frac_expressing`, marker-gene values and the CELLxGENE processing documentation were inspected, and the meaning of the fraction (cells with more than 3 counts) established. | **After the primary result was seen** | Explains 'not assessable'; the primary threshold was not changed |
| D2 | Post hoc thresholds 0.005, 0.01, 0.02 for the matched model (rows `X1 ...`, labelled POST HOC) and post hoc S1c at these thresholds. | **After the primary result was seen** | Exploratory only; cannot change the primary outcome |
| D3 | For the post hoc thresholds: the model with partner number and publication count, and the exact-strata Mantel-Haenszel row. | **After the first post hoc rows were seen** | Robustness rows; they weaken the post hoc signal |
| D4 | Descriptive columns added to the Part 1 tables: `prediction_vector_id`, numbers of distinct prediction vectors, `sd_tf_activity`. | **After Part 1 results were seen** | No test changed |
| D5 | The Mantel-Haenszel row (S4g) did not apply the minimum sizes of section 0.4 in the first run and returned a p-value from 3 AMC genes; the rule is now applied to it as to every other sensitivity row. | **After results were seen** | S4g: 'not assessable' instead of a p-value |
| D6 | Complex rows (S4d): the design did not say how the role filter applies to a complex endpoint. Implemented: the role filter applies to single-protein endpoints; a complex is taken by its position (source = ligand side, target = receptor side). | Fixed in the code before the first run | S4d only (not assessable anyway) |
| D7 | Design text said TF activity is approximately N(0,1) under exchangeable genes; it is not (section 2.4, item 4). | After results | Normal p-values in the TF table are flagged; concordance uses permutation only |
| D8 | 'Any of the three pairs' (S2) uses one expressed-indicator per cell type instead of pattern dummies (the design did not spell out the three-cell-type coding). | Fixed in the code before the first run | S2 only (not assessable anyway) |
| D9 | Pairs with a gene that has no row in atlas L are dropped before the universe is formed (4 of 2,540 pairs). | Fixed in the code before the first run | Universe 1,156 genes |
| D10 | The M5 raw OmniPath file was extracted from the cache but is not read by the runner (the M5 graph parquet carries the dataset flags). | - | None |
| D11 | Scope not covered: no CARNIVAL-type integer programme was run (sign-consistency scoring with a permutation null, as fixed in section 0.6); complexes are excluded from the primary pair set; no secreted/membrane distinction; autocrine pairs not counted. | By design | Stated limits |

No existing repository file was changed except `data/raw/MANIFEST.json` (6 entries added through `m5_fetch.fetch_gz`,
none modified; listed in `data/raw/MANIFEST_m25_entries.json`). No host was requested; no data were fabricated;
synthetic data occur only as labelled fixtures in `tests/test_m25.py`.

## 4. Gate
`python scripts/gate.py m25`: 41 tests, 0 failures, 0 errors, 0 skipped; gate_passed = True (record:
`results/gates/m25.json`). The suite covers: pair-set filters, activity calls and the gene table against brute force
(SYNTHETIC fixtures); the Mantel-Haenszel estimator against statsmodels; the Firth 2 x 2 fit against its closed form
and invariance to reparametrisation; shortest-path sign predictions against explicit path enumeration (networkx);
TF activity, concordance score and permutation p against brute force; Benjamini-Hochberg against statsmodels; GO
parsing rules; manifest hashes of the six new raw files; the retrieved documentation sentences behind the threshold
and behind D1; recomputation of U, U_e and y of the primary definition from the pair table and the M8 table;
recomputation of TF activities and of one concordance score from the inputs; schema and decision rule of
`m25_primary_test.json`; the minimum-size rule on every row; a static check that no specificity score and no
curvature, HPO or AIS label is read (R2); and two runs of `m25.run()` with the network disabled giving byte-identical
files. Tests of other steps were not run here (their caches were not extracted).

## 5. Files
New code: `src/amc_sc/ligrec.py`, `src/amc_sc/signreason.py`, `src/amc_sc/m25.py`; `tests/test_m25.py`.
Results (`results/m25/`): `m25_primary_test.json`, `lr_primary_and_sensitivity.csv`, `lr_secondary_partition.csv`,
`lr_context_tables.csv`, `lr_gene_table.csv` (1,156 universe genes with roles, partner numbers, fractions and
pair-participation flags at the fixed and the post hoc thresholds), `lr_active_pairs_list_genes.csv`,
`lr_pair_set_counts.json`, `causal_start_nodes.csv`, `causal_tf_activity.csv`, `causal_concordance.csv`,
`causal_direction_controls.csv`, `causal_summary.csv`, `m25_summary.json`.
Intermediates: `data/processed/m25_lr_pairs.parquet` (2,540 pairs), `m25_mechanosensors.csv`,
`m25_source_probes.json`. Manifest entries: `data/raw/MANIFEST_m25_entries.json`.
New raw cache (0.58 MB, all in `m25_raw_cache.tar`): `omnipath/m25_about.txt.gz`,
`omnipath/m25_interactions_ligrecextra.tsv.gz`, `omnipath/m25_intercell_ligand_receptor.tsv.gz`,
`m25_refs/cellphonedb_README.md.gz`, `m25_refs/cellphonedb_RESULTS-DOCUMENTATION.md.gz`,
`m25_refs/cellxgene_gene_expression_data_processing.mdx.gz`. The runner also reads, from cache part 1,
`hgnc/hgnc_complete_set.txt`, `go/go-basic.obo`, `go/goa_human.gaf.gz`.
No `requirements_m25.txt`: no package was added (networkx and statsmodels, used by the tests, are in the pinned
environment).
