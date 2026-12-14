# CHANGELOG_m11 — Protein layer: physical complexes and mechanical coupling (M11)

All outputs are computational research hypotheses. Nothing in this step is treatment guidance.

## 0. Design, fixed before any outcome was computed

**Design logged (UTC): 2026-11-30T01:23:24Z.**

State of knowledge at this time. Read: roadmap section M11, README, CHANGELOG_m2 (the M2 compactness caveat),
`network.py`, `diffusion.py`, `topology.py`, `m0.py`, `stats.py`, `causal.py`, `drugs.py`, `mechanism.py`, `m5.py`,
and the existing M5 result `results/m5/blueprint_case_scores.csv` (MYH3 score undefined; this is the published M5
result, not a new outcome). Computed on the network without any gene-set label: node and edge counts
(16,908 nodes, 373,970 edges) and ONE timing run of the module detection (seed 42, resolution 1.0: 21 modules,
2.3 s). No participation coefficient, no statistic on any gene set, and no external M11 dataset had been
retrieved, joined or inspected.

### 0.1 Question
Do intersection genes (AMC and scoliosis, n = 229) bridge network modules, and do they concentrate in specific
physical complexes, compared with AMC-only genes (n = 212)? The primary test addresses the reading of the M2
caveat that the intersection set is compact by shortest-path length (z = -3.2) but dispersed by diffusion
distance (z = 5.6): if the genes sit on module boundaries, their participation coefficient should be high.

### 0.2 Data sources
- Network (primary): M1 primary interactome `notm040_tissue` (STRING v12 without text mining, score >= 0.40,
  tissue-weighted, largest component), `data/processed/interactome_{W,nodes}_notm040_tissue.*`.
- Gene sets and covariates: `data/processed/harmonized_gene_sets.parquet`, `gene_covariates.parquet` (M0).
- To be probed once each and logged in `data/processed/m11_source_probes.json`: CORUM (human complexes),
  EBI Complex Portal (human), BioPlex 3.0 (293T, HCT116), HuRI, Human Proteome Map (Kim et al. 2014; fetal
  tissues) directly or as Expression Atlas E-PROT-1, AlphaMissense scores (AlphaFold DB per-protein files and/or
  EBI ProtVar; the Google storage bucket is not requested), PDBe-KB interface residues, Europe PMC (literature).
- M5 inputs reused as they are: `results/m5/signed_graph_edges.parquet`, `results/m5/drug_target_actions.parquet`,
  `results/m5/mechanism_annotations.csv`, `results/m5/graph_summary.json` (beta).
- M3 input reused: `results/m3/variant_coordinates.parquet` (448 ClinVar hub variants with residue mapping).

### 0.3 Definitions for the primary test
- **Graph.** Weighted undirected graph G of the primary interactome (weights w_ij as stored).
- **Module detection.** Louvain modularity optimisation, `networkx.community.louvain_communities(G,
  weight="weight", resolution=1.0, threshold=1e-7, seed=s)`, networkx 3.6.1.
- **Instability across seeds.** R = 25 runs with seeds s = 42, 43, ..., 66. Every statistic is computed in each
  run and the **median over the 25 runs** is used. Stability is reported (number of modules per run, pairwise
  adjusted Rand index) but is not a criterion.
- **Participation coefficient** (Guimera & Amaral 2005), weighted: P_i = 1 - sum_m (s_im / s_i)^2, where s_im is
  the summed weight of the edges from node i to nodes of module m and s_i = sum_m s_im is the node strength.
- **Set statistic.** T(S) = median over the 25 runs of [ mean over genes i in S of P_i ].
- **Set.** S_int = intersection genes (partition `amc_sc_intersection`) that are nodes of the network
  (joined by HGNC ID).
- **Null.** B = 10,000 random node sets with the same degree-bin composition as S_int, drawn from all network
  nodes with `amc_sc.diffusion.matched_random_sets`; bins = 20 equal-frequency bins of the unweighted node
  degree over all nodes (`amc_sc.diffusion.degree_bins(degree, 20)`, the M2 background-null convention);
  generator `numpy.random.default_rng([42, 11, 0])`. T is computed for each draw exactly as for S_int.

### 0.4 PRIMARY TEST (the only one)
H1: T(S_int) is larger than for degree-matched random sets (**one-sided, intersection higher**).
- Statistic: T(S_int); p = (1 + #{T_null >= T_obs}) / (B + 1).
- Effect: Delta = T_obs - mean(T_null) (difference in mean participation coefficient); also reported as
  z = Delta / sd(T_null).
- 95% interval for Delta: percentile interval of a nonparametric bootstrap over the genes of S_int
  (10,000 resamples with replacement, generator `default_rng([42, 11, 1])`), each resample giving
  T* - mean(T_null). The interval reflects sampling of genes only, not the Monte-Carlo error of the null mean.
  The 2.5 and 97.5 percentiles of T_null are also reported.
- Covariates: none can enter a set-level permutation test; degree is controlled by matching. The covariate rule
  applies to the intersection vs AMC-only contrast (secondary S2), which is run with and without M0 covariates.
- Inclusion: all intersection genes that are network nodes. **Not assessable** if fewer than 50 intersection
  genes are nodes, if fewer than 2 modules are found in a majority of runs, or if a degree bin cannot supply
  the required number of nodes.
- Outcome rule: 'supported' if p < 0.05 and Delta > 0; otherwise 'not supported'. The p-value is reported raw.

### 0.5 Secondary analyses (all p-values uncorrected and labelled secondary or exploratory)
- **S1. AMC-only bridging.** Same statistic, null and sidedness for the AMC-only genes in the network
  (generator `default_rng([42, 11, 2])`).
- **S2. Intersection vs AMC-only contrast.**
  (a) Difference T(S_int) - T(S_amc) against B = 10,000 label permutations within 10 equal-frequency degree
  bins among the AMC genes in the network (`permute_labels_within_bins`, M2 contrast convention;
  `default_rng([42, 11, 3])`); two-sided p = min(1, 2 min(p_upper, p_lower)).
  (b) Firth-penalized logistic regression among AMC genes in the network with complete M0 covariates
  (complete-case rule and z-scoring of `amc_sc.m0.design`): outcome intersection (1) vs AMC-only (0); predictor
  = z-scored gene-level participation coefficient (median over the 25 runs). Three models: unadjusted;
  adjusted for the four M0 covariates (log10 CDS length, log10(1 + publications), tau, LOEUF); the same plus
  z-scored log10(degree). Odds ratio per SD, Wald 95% interval, penalized likelihood-ratio p.
- **S3. Sensitivity of the primary statistic** (same null size): resolution 0.5 and 2.0; unweighted
  participation coefficient (edge counts instead of weights); matching on 20 bins of weighted strength (M1
  convention) and on 50 bins of degree; distribution of the per-run one-sided p over the 25 runs.
- **S4. Node roles.** Reference partition = the run with the highest modularity (ties: lowest seed).
  Within-module degree z-score (weighted strength inside the own module, standardised within the module) and
  P_i in the reference partition; share of set genes with P_i > 0.62 ('connector', Guimera-Amaral boundary
  R2/R3) and with z >= 2.5 ('hub'); descriptive, with the degree-matched null percentile.
- **S5. Physical-interaction replication.** If BioPlex 3.0 and/or HuRI are retrieved: unweighted union graph of
  the retrieved physical interactions, largest component, same module detection and statistic for both sets
  (20 degree bins of that graph; `default_rng([42, 11, 4])`). Not assessable below 50 set genes in the component.
- **S6. Complex-level enrichment** (CORUM human complexes; if CORUM cannot be retrieved, EBI Complex Portal
  human complexes is the declared substitute; if both are retrieved, Complex Portal is a sensitivity analysis).
  (a) Gene level: 'member of at least one complex' as predictor of intersection vs AMC-only, Firth, with and
  without M0 covariates. (b) Co-complex pair density: share of within-set gene pairs that share at least one
  complex, intersection minus AMC-only, against 10,000 unrestricted label permutations among AMC genes
  (`default_rng([42, 11, 5])`), two-sided. (c) Per-complex scan (exploratory): complexes with at least 3 AMC
  genes, identical AMC-member sets merged; two-sided Fisher exact test of intersection vs AMC-only membership
  among the 441 AMC genes; raw p and Benjamini-Hochberg q within the scan.
  A Firth model is 'not assessable' if fewer than 10 genes are exposed or fewer than 10 unexposed.
- **S7. Fetal protein detection.** Human Proteome Map fetal tissues (gene-level values). Detected = value > 0.
  Outcomes: detected in fetal heart (the only fetal striated muscle in that map), detected in any fetal tissue;
  Firth with and without M0 covariates. Fetal skeletal muscle, cartilage and bone are analysed the same way
  only if an open gene- or protein-level dataset is found by the logged probes; otherwise 'not assessed'.
- **S8. Hub variants (M3 set of 448).** AlphaMissense pathogenicity per variant where a score is retrieved
  (join by UniProt accession, residue number and amino-acid change; isoform numbering as recorded by M3).
  Location: 'core' = relative solvent accessibility < 0.20 in the AlphaFold model used by M3 (Shrake-Rupley,
  Biopython; Tien et al. 2013 maximum accessibilities), 'surface' otherwise; 'interface' = residue listed as an
  interface residue for that UniProt accession by PDBe-KB (experimental complexes), where such data exist, else
  interface 'not assessed'. Exploratory comparison of AlphaMissense score and core share between M3 labels
  (scoliosis-positive vs unlabelled; M3 found no contracture-only class), Mann-Whitney / Fisher per gene.

### 0.6 Graph repair for M5: curated mechanical-coupling layer (rules fixed here, before the literature search)
- Content: signed directed gene-to-gene edges along sarcomere force -> mechanosensing -> ECM and growth
  signalling. Maximum 20 edges. This is a hand-curated layer, not a systematic review; search queries are logged.
- Admission rule for an edge: (i) the source document is retrieved from Europe PMC (open-access full text, or
  the title/abstract record) through the fetch adapter and cached; (ii) a verbatim quote is found in that
  document programmatically (normalisation of `amc_sc.mechanism._norm`: tags removed, dashes unified, whitespace
  collapsed, lower case); (iii) the quote states the direction and sign of the effect; (iv) evidence level is
  recorded: `gene_level` if the quote names both gene products (human gene or the orthologue named in the
  paper; the names used are listed per edge), `process_level` if the quote names the process that the source
  gene product carries out (for example muscle contraction for a sarcomeric myosin) instead of the gene.
- Sign: +1 if activity of the source increases activity/expression/signalling of the target, -1 if it decreases it.
- Storage: `data/processed/m11_mechanical_coupling_edges.csv`, `source_type = literature_curated_m11`, kept
  apart from database-derived edges; edges already present in the M5 database graph are flagged.
- MYH3 recomputation: M5 definitions unchanged (K = sum_{k=1..3} beta^k (A^T)^k, K0 adds the identity;
  beta from results/m5/graph_summary.json). Disease vector: +1 on MYH3 (gain-of-function class). Drug:
  para-aminoblebbistatin (tau = -1 on MYH3, curated in M5). Graphs: G0 database only; G1 = G0 + the two M5
  curated edges; G2 = G1 + M11 gene-level edges; G3 = G1 + all M11 edges.
- Known in advance (algebra, not a result): for a drug whose only directed target is the disease gene with
  tau = -m, the propagated drug vector is the negative of the propagated disease vector, so the reversal score
  is exactly +1 whenever it is defined. A defined score of +1 is therefore not evidence of efficacy; what
  changes with the layer is only whether the score is defined. To give the layer an informative use, two
  further tables are produced: the downstream footprint of the MYH3 vector under each graph, and the reversal
  score of every ChEMBL drug with a directed target against the MYH3 gain-of-function vector under G0-G3,
  each flagged when it is defined only because of curated edges. No ranking is validated and no target is set.

### 0.7 Determinism and outputs
Seed 42 throughout (streams listed above). `amc_sc.m11.run()` regenerates `results/m11/` offline from the cache.
Reusable: `data/processed/m11_module_membership.parquet`, `data/processed/m11_mechanical_coupling_edges.csv`.

### 0.8 Design addendum after the source probes (logged 2026-11-30T01:39:15Z; file layouts inspected, no gene-set label joined)
Probes are logged one by one in `data/processed/m11_source_probes.json`.
- **CORUM**: host `mips.helmholtz-muenchen.de` was blocked, access was granted by the user. The server's
  certificate chain is not in the sandbox CA bundle; the download verifies TLS against the certifi root store
  (verification is not disabled). File: current human complexes (5,628 complexes, Last-Modified 2026-04-14).
  Join: `subunits_uniprot_id` (isoform suffix removed) -> HGNC through the HGNC table.
- **EBI Complex Portal** (human, 2,533 complexes): reachable; used as the sensitivity source for S6
  (`Expanded participant list`, UniProt protein accessions only).
- **BioPlex 3.0** (293T and HCT116 networks as distributed, no further score filter): host blocked, access
  granted. Join by Entrez ID (GeneA/GeneB), UniProt accession as fallback.
- **HuRI**: `www.interactome-atlas.org` was blocked, access was granted, but the server presents a TLS
  certificate that is not valid for its host name; verification is not disabled, so the file HuRI.tsv is **not
  retrieved from that site**. SUBSTITUTION (declared): the IMEx/IntAct records of the same publication
  (Luck et al. 2020, PMID 32296183, IM-25472) are retrieved through the IntAct PSICQUIC service at
  `www.ebi.ac.uk` (162,719 evidence rows; MITAB 2.5, 3,000 rows per page; each page is stored column-reduced
  with SHA-256 and size of the complete upstream page in the manifest). Pairs = distinct gene pairs whose two
  interactors are human UniProt proteins. This set contains every screen deposited for the publication and is
  therefore not identical to the published HuRI.tsv edge list.
- **S5 graph** (fixed): union of BioPlex 293T, BioPlex HCT116 and the IntAct HuRI pairs, unweighted, largest
  connected component; each source's coverage is reported.
- **Human Proteome Map**: `www.humanproteomemap.org` is blocked and was not requested because the same study is
  distributed by Expression Atlas as E-PROT-1 on `ftp.ebi.ac.uk` (30 assay groups, 9,641 genes with a row).
  Fetal groups: brain, gut, heart, liver, ovary, placenta, testis. **There is no fetal skeletal muscle,
  cartilage or bone sample**; one further probe (Expression Atlas experiment list) returned no usable listing.
  S7 is therefore restricted to fetal heart and 'any fetal tissue'; fetal skeletal muscle, cartilage and bone are
  'not assessed'. Detected = SpectralCount > 0 in the group; a gene without a row is 'not detected'. Join by
  Ensembl gene ID.
- **AlphaMissense**: per-protein tables from AlphaFold DB exist for proteins with a single model (MYH3 P11055,
  TNNI2 P48788). For PIEZO2, RYR1 and FBN2 (fragment models only) the scores are taken per residue from the EBI
  ProtVar API (`/score/{accession}/{position}`, rows of type AM). MYH3 and TNNI2 are retrieved from both and
  compared as a consistency check. `storage.googleapis.com` is not requested.
- **PDBe-KB interface residues** (`/pdbe/graph-api/uniprot/interface_residues/{accession}`): data exist for
  P48788; P11055 returns 'no data' (HTTP 404). The other three are probed by the runner's fetch.
- Minimum for a Firth model in S6/S7 (restated): >= 10 exposed and >= 10 unexposed genes.

## 1. Results (computed after section 0 was logged; all numbers are read from `results/m11/`)

### 1.1 PRIMARY TEST — bridging of the intersection genes: **not supported**
`results/m11/m11_primary_test.json`, `bridging_summary.json`, `bridging_null_draws.parquet`.

| Quantity | Value |
|---|---|
| Intersection genes analysed | 222 of 229 (7 are not nodes of the primary interactome: not assessed) |
| T(S_int), mean participation coefficient, median of 25 runs | 0.3540 |
| Degree-matched null (10,000 sets) | mean 0.3357, SD 0.0147, 2.5-97.5 percentiles 0.3065-0.3648 |
| Effect (difference in mean participation coefficient) | +0.0183 (z = 1.25) |
| 95% interval (bootstrap over genes) | -0.0119 to +0.0494 |
| p, one-sided (intersection higher), raw | **0.1056** |
| Outcome by the pre-stated rule (p < 0.05 and effect > 0) | **not supported** |

- Module detection: 19-25 modules per run (median 22), modularity up to 0.643, pairwise adjusted Rand index
  between runs 0.45-0.77 (mean 0.59). The partition is only moderately stable, which is why the median over 25
  runs is used; per-run one-sided p ranges from 0.030 to 0.357 (median 0.101; 3 of 25 runs below 0.05).
- **[CAVEAT]** A set-level permutation test cannot carry the M0 covariates; degree is controlled by matching.
- **[CAVEAT]** The null is "random genes of the same degree"; it does not separate intersection genes from
  disease genes in general. See S1 and S2.
- Reading for the M2 caveat: the hypothesis that the intersection set is dispersed in diffusion distance
  because its genes sit between modules is not supported. Descriptively (S4), intersection genes are more often
  within-module hubs than matched random genes, which fits the alternative given in the M2 log (heat stays
  inside tight modules); this is exploratory and uncorrected.

### 1.2 Secondary analyses (p-values uncorrected; several dozen secondary tests in total)
- **S1 AMC-only bridging** (n = 200 of 212 in the network): T = 0.3581, null mean 0.3207 (SD 0.0152), effect
  +0.0374 (bootstrap interval +0.0043 to +0.0711), z = 2.46, one-sided p = 0.0064; 23 of 25 runs below 0.05.
- **S2 intersection vs AMC-only.** (a) Label permutation within 10 degree bins: T(int) - T(AMC-only) = -0.0041,
  null mean +0.0160 (SD 0.0214), two-sided p = 0.355. (b) Firth regression, odds ratio of intersection
  membership per SD of the gene-level participation coefficient (n = 420: 222 intersection, 198 AMC-only; 2 AMC
  genes in the network lack an M0 covariate): unadjusted 0.970 (95% CI 0.800-1.174), p = 0.751; **adjusted for
  the M0 covariates 0.882 (0.709-1.097), p = 0.254**; plus log degree 0.881 (0.707-1.096), p = 0.250.
  The covariates are z-scored over the 437 complete-case AMC genes exactly as in M0 and the rows are then
  restricted to genes in the network.
  => The participation coefficient does not distinguish intersection from AMC-only genes; the excess over
  random genes is, if anything, larger in the AMC-only set.
- **S3 sensitivity** (`bridging_sensitivity.csv`), one-sided p for intersection / AMC-only: resolution 0.5:
  0.221 / 0.027; resolution 2.0: 0.182 / 0.038; unweighted coefficient: 0.145 / 0.0042; matching on 20 strength
  bins: 0.156 / 0.031; matching on 50 degree bins: 0.123 / 0.0091. No setting gives p < 0.05 for the intersection.
- **S4 node roles** (reference partition, seed 66, 22 modules; `node_roles.csv`, descriptive): connectors
  (P > 0.62) 41 of 222 intersection genes (18.5%; matched null 14.7%, upper p = 0.063) and 42 of 200 AMC-only
  genes (21.0%; null 13.9%, p = 0.0034); within-module hubs (z >= 2.5) 16 of 222 (7.2%; null 3.6%, p = 0.0027)
  and 8 of 200 (4.0%; null 2.6%, p = 0.14).
- **S5 physical-interaction replication** (`physical_network_bridging.json`): union of BioPlex 3.0 293T
  (117,654 gene pairs), BioPlex HCT116 (70,601) and HuRI as deposited in IntAct (46,465); 211,477 pairs, largest
  component 15,858 genes and 211,469 edges; 15 modules (median). Intersection (n = 207): effect +0.0103,
  p = 0.227; AMC-only (n = 189): effect -0.0091, p = 0.738; contrast two-sided p = 0.442. Not replicated for
  either set. Direct physical edges inside a set: 65 of 21,321 pairs (intersection), 41 of 17,766 (AMC-only).
- **S6 complexes** (`complex_*.csv`, `complex_enrichment_summary.json`). CORUM (file of 2026-04-14, 5,628 human
  complexes, 5,298 with at least two mapped subunits; 581 contain an AMC gene): 106 of 229 intersection and 87
  of 212 AMC-only genes are in a complex. Gene level (n = 437): unadjusted OR 1.22 (0.83-1.78), p = 0.308;
  adjusted 0.96 (0.63-1.45), p = 0.830. Co-complex pair density 20 pairs (7.7e-4) vs 28 pairs (1.25e-3),
  two-sided p = 0.115 (lower in the intersection, not higher). Scan: 10 complexes with at least 3 AMC genes, none
  with p < 0.05, smallest q = 0.249 (muscle acetylcholine receptor 4 vs 0; TGF-beta receptor complex 3 vs 0;
  emerin complex 3 vs 0; peroxisomal AAA-ATPase, tRNA splicing endonuclease and two integrin alpha6-beta4
  complexes 0 vs 3). Complex Portal (2,238 complexes with two or more mapped subunits) agrees: adjusted OR 1.13
  (0.74-1.72), p = 0.574; pair density p = 0.885; smallest scan q = 0.207. With 3-4 AMC genes per complex the
  scan has almost no power (the smallest two-sided p observed, for 0 vs 3 and 4 vs 0, is 0.11-0.12).
  => No concentration of intersection genes in specific physical complexes is detectable.
- **S7 fetal protein detection** (Human Proteome Map, 7 fetal tissues; `fetal_proteome_*.{csv,json}`).
  Detected in fetal heart: 95 of 229 intersection vs 57 of 212 AMC-only genes; n = 437: unadjusted OR 1.90
  (1.27-2.84), p = 0.0016; **adjusted 1.86 (1.20-2.86), p = 0.0045**. Detected in any fetal tissue: 124 vs 96;
  adjusted OR 1.37 (0.91-2.05), p = 0.128. Secondary and uncorrected; detection by shotgun proteomics follows
  protein abundance, and fetal heart is not skeletal muscle. **Fetal skeletal muscle, cartilage and bone: not
  assessed** (no such sample in the map and no other open gene-level dataset found by the probes).
- **S8 hub variants** (`hub_variant_*.{csv,json}`). All 448 M3 variants received an AlphaMissense score
  (52 from the AlphaFold DB tables of MYH3 and TNNI2, 396 from ProtVar; the two sources agree exactly on the 52
  variants that have both). Classes as given by the sources: 420 likely pathogenic, 16 ambiguous, 12 likely
  benign. Scoliosis-positive vs unlabelled, Mann-Whitney on the score: FBN2 p = 0.75, MYH3 0.63, PIEZO2 0.72,
  RYR1 0.27, TNNI2 not assessable (7 vs 2), pooled (not stratified) 0.074. Location: 234 core, 209 surface, 5
  interface (all PIEZO2, homomeric interface); buried share does not differ between labels in any gene (Fisher
  p 0.76-1.0). Interface status is assessed only for PIEZO2 and TNNI2; **MYH3, RYR1 and FBN2: interface not
  assessed** (PDBe-KB has no experimental complex for the human accession).
  **[CAVEAT]** All 448 variants are ClinVar pathogenic or likely pathogenic, and AlphaMissense was calibrated on
  such labels, so near-uniform high scores are expected and carry little information; M3 labels are disease-level.

### 1.3 Graph repair for M5: curated mechanical-coupling layer
`data/processed/m11_mechanical_coupling_edges.csv` (14 edges, `source_type = literature_curated_m11`),
`results/m11/mechanical_coupling_quote_verification.csv`, `mechanical_coupling_not_admitted.csv`,
`mechanical_coupling_summary.json`, `myh3_reversal_scores.csv`, `myh3_downstream_footprint.csv`,
`myh3_all_drug_scores.csv`.

| Tier | Edge | Sign | Level | Source (PMID) | Text checked |
|---|---|---|---|---|---|
| 1 | MYH3 -> SMAD3 | + | gene | Zieba 2017, Sci Rep 7:41803 (28205584) | full text |
| 1 | MYH3 -> MAPK14 ('p38') | + | gene | same | full text |
| 1 | MYH3 -> CTNNB1 | + | process (muscle contraction) | Kahn 2009, Dev Cell 16:734 (19460349) | abstract |
| 2 | PIEZO1 -> YAP1, CTNNB1, NFATC1 | + | gene | Zhou 2020, eLife 9:e52779 (32186512) | full text |
| 2 | PIEZO2 -> YAP1, CTNNB1, NFATC1 | + | gene ('Piezo1/2') | same | full text |
| 2 | FLNB -| SMAD3, CCN2 | - | gene (knock-out) | Zieba 2016, PLoS Genet 12:e1005936 (27019229) | full text |
| 3 | FBN2 -| BMP7 | - | gene (genetic interaction) | Sengle 2015, PLoS Genet 11:e1005340 (26114882) | full text |
| 3 | FBN2 -| TGFB1 ('TGF-beta') | - | gene (knock-out) | Nistala 2010, J Cell Biol 190:1107 (20855508) | full text |
| 3 | TGFB1 -> CCN2 | + | gene | Zieba 2016 | full text |

- All 14 quotes are found verbatim in the cached Europe PMC documents (checked by the runner and again,
  independently, by the gate). None of the 14 ordered pairs exists in the M5 database graph.
- **[GAP]** No retrieved sentence states that sarcomeric force activates a named mechanosensor gene, so the
  layer has no sarcomere -> mechanosensor edge; MYH3 connects directly to signalling nodes. Five candidates that
  failed the admission rules are listed with the reason (`mechanical_coupling_not_admitted.csv`).
- **MYH3 reversal score (para-aminoblebbistatin against the MYH3 gain-of-function vector, K with k = 1..3):**
  G0 database only: undefined; G1 plus the two M5 curated edges: undefined; G2 plus the 13 gene-level M11 edges:
  **+1.0**; G3 plus all 14 M11 edges: **+1.0**. MYH3 has 0 outgoing edges in G0 and G1, 2 in G2, 3 in G3.
  **The score is defined only because of the curated M11 edges, and its value of +1 is an algebraic identity**
  (the drug's only directed target is the disease gene, so its propagated vector is minus the disease vector);
  it would be +1 for any non-empty set of outgoing MYH3 edges of any sign. It is not evidence of efficacy.
  The M5 target 'myosin inhibitor positive for MYH3 gain of function' is therefore met only formally and only
  with curated edges; it should be reported as such, not as a database-derived result.
- Footprint of the MYH3 vector within three steps: G2 2,960 nodes reached (59 intersection and 65 AMC-only
  genes; 444 of the nodes have exactly cancelling signed paths), G3 3,009 nodes. Almost all of it is the
  generic downstream neighbourhood of SMAD3 and p38.
- All 3,717 drugs with a directed target scored against the MYH3 vector: none is defined without the M11 layer;
  2,858 are defined with it (1,820 positive under G2). The highest-scoring drugs after para-aminoblebbistatin
  act on the neighbourhood of the curated targets (for example p38 inhibitors, about 0.25); this follows
  directly from the curated MYH3 -> MAPK14 edge and is not an independent finding. The ranking is not validated.
- **[CAVEAT]** MYH3 -> SMAD3 / MAPK14 come from over-expression of wild-type MYH3 in HEK cells; in the same
  paper the spondylocarpotarsal-synostosis alleles lower this signalling. A vector of +1 on MYH3 therefore does
  not describe those alleles, and the hypercontractile distal-arthrogryposis alleles act through muscle tension
  on the notochord (Whittle 2020), a mechanical route with no gene-level target in the retrieved sources.
- These are research hypotheses, not treatment guidance.

## 2. Decisions, hyper-parameters and deviations

### 2.1 Hyper-parameters (all fixed in section 0 unless listed under 2.2)
Louvain: networkx 3.6.1, weighted, resolution 1.0 (sensitivity 0.5, 2.0), threshold 1e-7, seeds 42-66.
Null: B = 10,000, 20 equal-frequency degree bins (50 and strength bins as sensitivity). Bootstrap: 10,000.
Contrast: 10 degree bins among AMC genes. Roles: P > 0.62, z >= 2.5. Minimum set size 50. Firth models: >= 10
exposed and >= 10 unexposed. Complex scan: >= 3 AMC genes. Core: relative accessibility < 0.20 (Shrake-Rupley,
probe 1.4 A, 100 points). Katz order 3, beta = 0.0240862 from M5 (0.5 / spectral radius 20.7588 of the database
graph, recomputed here and equal).

### 2.2 Deviations from the design and from the task text
1. **HuRI source substituted.** `www.interactome-atlas.org` (access granted) serves a TLS certificate that does
   not match its host name; verification was not disabled. The IntAct records of the same publication (PSICQUIC,
   162,719 evidence rows in 55 pages, every page stored column-reduced with the hash and size of the complete
   upstream page) are used instead. This set is not identical to HuRI.tsv (it holds all deposited screens).
   Declared in section 0.8 before any join.
2. **CORUM TLS trust store.** The CORUM download verifies its certificate against the certifi root store,
   because the sandbox CA bundle lacks the issuer. Verification stays on.
3. **Fetal proteome.** The Human Proteome Map is read from Expression Atlas (E-PROT-1), not from
   humanproteomemap.org (blocked, not requested). Fetal skeletal muscle, cartilage and bone are not assessed.
4. **AlphaMissense.** Scores come from AlphaFold DB (2 proteins) and the ProtVar API (per substitution), not
   from the bulk release files; the Google bucket was not requested. Only the 448 hub variants were retrieved.
5. **Interface status** exists for 2 of the 5 hubs. Post hoc (before the variant overlap was looked at): the
   green fluorescent protein fusion tag (P42212), listed by PDBe-KB as a 'partner' of PIEZO2, is not counted.
6. **Network coverage.** 222 of 229 intersection and 200 of 212 AMC-only genes are nodes of the primary
   interactome; the others are not assessed. S2b uses 420 genes (2 further genes lack an M0 covariate).
7. **Random streams.** Sub-stream indices were appended where one design stream served several sets or sources
   (physical network `[42, 11, 4, k]`, complex pairs `[42, 11, 5, k]`), and three streams not named in the design
   were added (strength bins, 50 bins, AMC-only bootstrap). Decided while writing the code, before those
   results existed.
8. **Unregistered analytic choices** (made in the code before the respective result was seen): complexes are
   restricted to those with at least two subunits mapped to HGNC; the S8 table has a pooled row (labelled 'not
   stratified'); AlphaMissense classes use the labels supplied by the sources; a 'connector hub' row and the
   null-draw file `bridging_null_draws.parquet` were added; the S4 null percentile uses the primary null sets.
9. **Before the design timestamp**: one timing run of Louvain on the unlabelled network (stated in section 0).
10. **Probes** were made with plain range requests and logged in `data/processed/m11_source_probes.json`, not
    through the fetch adapter; one PSICQUIC test page (3,000 rows) and a few small API responses were read during
    probing and later fetched again through the adapter. All files used by the runner are in the manifest.
11. **Literature.** The layer is hand-curated (14 edges, 6 papers); search queries are logged in
    `data/processed/m11_literature_search_log.json`. Two full texts could not be retrieved (Europe PMC HTTP 500:
    PMC7157585, PMC4250098); their candidates were not admitted. One edge rests on an abstract. Process-level
    edges were written for MYH3 only. 'p38' and 'TGF-beta' are mapped to MAPK14 and TGFB1 by assumption.
12. **Drug names** are missing in `myh3_all_drug_scores.csv` for drugs whose molecule record M5 did not retrieve
    (M5 fetched names only for drugs acting on AMC or HIF-axis genes); ChEMBL IDs are complete.
13. No existing repository file was modified except `data/raw/MANIFEST.json` and `data/raw/fetch_failures.jsonl`
    (both through the adapter; the added entries are in `data/raw/MANIFEST_m11_entries.json` and
    `data/raw/fetch_failures_m11.jsonl`). `amc_sc.m11_sources.ensure_manifest_entries()` registers the entries in
    a repository whose manifest lacks them. No package was installed; `certifi` (a dependency of requests) is
    imported directly.

### 2.3 Gate
`python scripts/gate.py m11`: 58 tests, 0 failures, 0 errors, 0 skipped (`results/gates/m11.json`). The suite
includes a run of `amc_sc.m11.run()` with the network disabled that reproduces all 22 files of `results/m11/`
and the four `data/processed/m11_*` outputs byte for byte. Runner time about 110 s on 14 cores.

### 2.4 Raw cache
`m11_raw_cache.tar`: 538 files, 15.1 MB, nothing omitted (CORUM, Complex Portal, BioPlex x2, 55 IntAct pages and
the count, E-PROT-1 table and configuration, 2 AlphaFold DB AlphaMissense tables, 438 ProtVar responses, 5 PDBe-KB
records, 31 Europe PMC documents and search results).
