# CHANGELOG_m2 — Track M2: persistent homology and finite-field regulatory systems

Tags: **[DECISION]** analytical choice, **[CAVEAT]** limitation, **[FAILURE]** something that did not work or was not
assessed, **[TARGET]** pre-specified empirical target with its outcome. This file supplements CHANGELOG_RESEARCH.md
(M0/M1) and does not edit it. Blueprint sections 4.4 and 4.5; the blueprint calls this work part of its "M3".

## 0. Design fixed before any result on the disease gene sets was computed (2026-11-29)

Only timing runs on *random* node sets (not the disease sets) were made before this section was written.

### A. Persistent homology
- **[DECISION]** Node sets: in-network intersection genes (222) and AMC-only genes (200) from the `partition` column
  of the primary network `notm040_tissue` (16,908 nodes). Genes absent from the network are not assessed.
- **[DECISION]** Metrics. (i) Diffusion distance d_t(i,j) = ||exp(-tL)e_i - exp(-tL)e_j||_2, L = normalized Laplacian,
  columns from `scipy.sparse.linalg.expm_multiply` (no eigendecomposition). Primary t = 2.0 (M1's nested-CV choice);
  sensitivity t in {0.5, 1.0}. Distances are evaluated from the Gram matrix of the heat-kernel columns
  (d^2 = g_ii + g_jj - 2 g_ij, clipped at 0, exact zero diagonal). (ii) Weighted shortest-path distance, edge length
  -log(w), Dijkstra. The two "primary configurations" are diffusion t = 2.0 and shortest path.
- **[DECISION]** Vietoris-Rips persistence with ripser (`distance_matrix=True`, Z/2 coefficients, no threshold).
  H0 and H1 everywhere; H2 for the full sets in the two primary configurations (observed and nulls); the
  sensitivity scales and all subsampled statistics use H0/H1 only (runtime).
- **[DECISION]** Statistics per diagram (finite bars only; the single infinite H0 bar is excluded): number of bars,
  total persistence TP_k = sum(d - b), maximum persistence, persistence entropy; plus the mean pairwise distance and
  the scale-normalized H1 total persistence TP_1 / (mean pairwise distance). Between diagrams: Wasserstein distance
  with Euclidean ground metric, order 1 (persim's definition; own implementation checked against persim) and order 2
  (blueprint).
- **[DECISION]** Size comparability (222 vs 200). Primary between-set statistics use repeated equal-size
  subsampling: R = 20 random subsets of m = 200 genes drawn without replacement from the larger set; each statistic
  is computed on every subset and compared with the smaller set taken whole; the R differences (and the R
  Wasserstein distances) are averaged. The full-set (222 vs 200) differences are also reported; their p-values remain
  valid because every permutation keeps the sizes 222 and 200, but their raw effect sizes mix topology with set size.
- **[DECISION]** Contrast null (B = 500, seed 42): intersection / AMC-only labels permuted among the 422 AMC genes
  within 10 equal-frequency degree bins computed on those 422 genes (about 42 genes per bin; the genome-wide 20-bin
  scheme of M1 leaves bins with 9 to 49 AMC genes). The identical statistic (including its subsampling step, with
  an independent seeded stream per permutation) is recomputed for each permutation. The same 500 permutations are
  used for every metric.
- **[DECISION]** Background null (B = 500 per set, seed 42): degree-matched random gene sets of the same size from
  the whole network (20 genome-wide equal-frequency degree bins, as in M1), for each set's own full-set statistics,
  primary configurations only.
- **[DECISION]** Empirical p = (1 + #{null >= observed}) / (B + 1); the lower-tail version (<=) is reported next to
  it. With B = 500 the smallest attainable p is 0.002.
- **[TARGET] (fixed here)** `h1_persistence_intersection_gt_amc_only`: blueprint hypothesis "intersection genes carry
  more H1 (loop) persistence than AMC-only genes". Test statistic: subsample-averaged difference in H1 total
  persistence (intersection minus AMC-only), diffusion distance at t = 2.0, contrast null, one-sided upper tail,
  alpha = 0.05. Supported if p < 0.05. All other statistics, metrics and scales are secondary and are reported
  without multiplicity correction as descriptive.
- **[DECISION]** Representative H1 cycles (intersection set, full 222 genes, both primary configurations, the five
  longest-lived classes): for a class born at filtration value b, the birth edge is the pair whose distance equals b;
  the cycle is that edge plus the shortest path (by summed distance) between its endpoints in the Rips graph of
  edges shorter than b. Any cycle through the birth edge is a class born at b; it equals the persistence generator
  only up to addition of earlier-born classes. Generators are not unique.

### B. Polynomial dynamical systems
- **[DECISION]** Each module is analysed in F2 and F3, with two wirings and two logical forms (below), under
  synchronous update. Fixed points are found twice: (1) sympy Groebner basis (lex order, modulus p) of the ideal
  <f_i(x) - x_i, x_i^p - x_i>, solved by back-substitution through the elimination ideals, with the number of
  standard monomials as a count check; (2) exhaustive enumeration of all p^n states and the synchronous
  state-transition graph (attractors, limit cycles, basins).
- **[DECISION]** Node coding. F3: 0 = loss, 1 = wild type, 2 = gain, for every node. F2: one bit per node; nodes whose
  normal state is "active" are coded 1 = normal, 0 = lost; nodes that act as inhibitors or carry gain-of-function
  alleles (NOG, FGFR3, TNNI2, HIF3A, PROLIF) are coded 1 = excess, 0 = normal. F2 therefore cannot represent loss of
  an inhibitor or gain of an activator; F3 can.
- **[DECISION]** Input nodes (no regulator inside the module) keep their value (f_i = x_i). "Wild type" = all input
  nodes clamped to their wild-type value. The "healthy attractor" is the wild-type attractor if it is a unique fixed
  point; it is named by its readout-node values. If the wild type has no unique fixed-point attractor, control is
  reported as undefined for that model.
- **[DECISION]** Mutants are clamps (node held at a value). Intervention sets: clamps of nodes other than the mutated
  node(s) and other than readout nodes (clamping a readout is not a mechanism), any value in F_p. A set is
  *successful* if every one of the p^n initial states converges to a fixed point whose readout nodes equal the
  healthy attractor's readout values. Exhaustive search by increasing subset size up to 4; all minimum-cardinality
  sets are reported, or "none up to size 4". Whether a successful set also restores every unclamped node to its
  wild-type value is reported separately.
- **[DECISION]** Logical forms. Form A ("canalizing"): AND / AND-NOT / OR in F2 and their lattice generalization
  min / (2 - x) / max in F3, node by node as listed in `pds.py`. Form B ("additive threshold"): F3 target =
  clip(1 + sum_s sign_s (x_s - 1), 0, 2); F2 target = 1 iff (basal + active activators) > (active inhibitors), where
  basal = 1 only for nodes with no activator. Both forms are modelling assumptions, not data.
- **[DECISION]** Wirings. "literature": every edge I could trace to the Latypova text or a retrieved primary paper
  (table `pds_edge_evidence.csv`). "blueprint": the literal wiring of blueprint 4.5 (subset of edges). The primary
  model of each module is literature wiring, form A, F3; all others are sensitivity analyses.
- **[CAVEAT]** PDS results are logical consequences of the assumed wiring and update rules. They are not empirical
  findings and no clinical label is attached to an attractor.

## 1. Data sources and retrieval

- Network, gene sets, HGNC table: unchanged M0/M1 inputs (STRING v12.0 without text mining, threshold 0.40, tissue-weighted, 16,908 nodes; HGNC release 2026-11-20). No new numerical dataset was downloaded for this track.
- Literature evidence: Europe PMC REST API (`www.ebi.ac.uk/europepmc/webservices/rest`), 16 article records (metadata + abstract, queried by DOI) and 3 open-access full texts (JATS XML), retrieved 2026-11-29 through `amc_sc.fetch.fetch`; cached under `data/raw/external/europepmc/`, SHA-256 in `data/raw/MANIFEST.json`. DOIs/PMIDs in `pds_edge_evidence.csv` are read from these records, not typed.
- **[FAILURE]** Europe PMC `fullTextXML` returned HTTP 500 for five papers (PMC3739301 Millay 2013, PMC3110954 Dai 2011, PMC555995 Yoon 2005, PMC509165 Gazzerro 1998, PMC187468 Akiyama 2002; logged in `data/raw/fetch_failures.jsonl`). Their edges rest on the abstracts (`primary_evidence_level = abstract`). Papers without a PMC copy (Gong 2015, Wilson 2003, Wilson & Rotwein 2007, Gicquel 2005, Nishitoh 1996, Deng 1996, Gerber 1999) were also read at abstract level only. Full text was read for Millay 2014, Seemann 2009 and Zhu 2014.
- **[CAVEAT]** The platform's article-fetch tool was additionally used to look for Gong 2015 (no open full text found) and to confirm that Dai 2011 and Zhu 2014 are retrievable; those copies are not part of the repository and no statement relies on them beyond the Europe PMC records.
- **[DECISION]** Two connectivity probe files (`pubmed/_probe_*`) written while testing endpoints were deleted and removed from the manifest; they held no data used anywhere.
- No package was installed. `joblib` (already present as a scikit-learn dependency) is used for the null loops; it is not pinned separately in `pyproject.toml` (installed version 1.6.0; integration should add `joblib==1.6.0`).
- **[CAVEAT]** During this track the machine's disk filled up (space used outside the project). One smoke test aborted on `mkdir`; nothing was lost and no analysis is marked failed or not assessed for that reason. The full heat kernel and the all-pairs shortest-path matrix (2.3 GB each) are held in memory one at a time and never written to disk.

## 2. Persistent homology — results (B = 500, seed 42)

Runtime of `python -m amc_sc.m2`: about 14 min (heat kernel for all 16,908 columns about 130 s; all-pairs Dijkstra about 100-170 s; nulls on 8 workers). A second complete run reproduced the seven persistent-homology/PDS result files byte for byte.

| configuration | set | n | mean pairwise d | H1 bars | H1 total persistence | H1 max persistence | H2 bars |
|---|---|---|---|---|---|---|---|
| diffusion_t2 | amc_sc_intersection | 222 | 0.2547 | 11 | 0.0254 | 0.0056 | 0 |
| diffusion_t2 | amc_only | 200 | 0.2416 | 9 | 0.0196 | 0.0039 | 2 |
| shortest_path | amc_sc_intersection | 222 | 1.5182 | 14 | 0.9885 | 0.1836 | 0 |
| shortest_path | amc_only | 200 | 1.5464 | 14 | 0.6927 | 0.1723 | 0 |
| diffusion_t0.5 | amc_sc_intersection | 222 | 0.8706 | 37 | 0.0448 | 0.0050 | not computed |
| diffusion_t0.5 | amc_only | 200 | 0.8681 | 15 | 0.0190 | 0.0057 | not computed |
| diffusion_t1 | amc_sc_intersection | 222 | 0.5543 | 21 | 0.0483 | 0.0052 | not computed |
| diffusion_t1 | amc_only | 200 | 0.5476 | 14 | 0.0255 | 0.0087 | not computed |

- **[TARGET]** `h1_persistence_intersection_gt_amc_only` — **unmet (hypothesis not supported)**. Subsample-averaged difference in H1 total persistence (intersection minus AMC-only, diffusion t = 2.0) = 0.00086; contrast-null mean 0.00063, SD 0.01331, z = 0.02, one-sided p = 0.473 (B = 500).
- Full sets (222 vs 200): difference 0.00584, null mean 0.00635 (the positive null mean is the set-size effect that the subsampled statistic removes), p = 0.489.
- Secondary, same contrast: shortest-path metric difference 0.106, p = 0.371; scale-normalized H1 persistence (diffusion t = 2) difference -0.0009, p = 0.511; H1 Wasserstein distances between the two sets are not larger than under permutation (diffusion t = 2: W1 p = 0.635, W2 p = 0.834; shortest path: W1 p = 0.411, W2 p = 0.269).
- Sensitivity scales (contrast null only, secondary, uncorrected): t = 0.5: H1 total persistence difference p = 0.148, number of H1 bars difference 14.8 (p = 0.036), H1 entropy p = 0.032, H1 W1 distance p = 0.008; t = 1.0: H1 total persistence p = 0.238, H1 bars p = 0.385, H1 W1 p = 0.062.
- **[CAVEAT]** At t = 0.5 the intersection set has more (short) H1 classes than the AMC-only set at nominal p < 0.05 for several secondary statistics (number of H1 bars, H1 entropy, H1 Wasserstein distances). This is not the pre-specified statistic or scale, is not corrected for the roughly 30 statistics x 4 configurations examined, and weakens at t = 1.0 and disappears at t = 2.0. It is reported as exploratory and does not change the target outcome.
- Other contrasts at the primary scale (secondary): the intersection set is more spread out in diffusion distance than the AMC-only set (mean pairwise distance difference 0.0134, p = 0.006; largest H0 bar difference 0.160, p = 0.010); no such difference in the shortest-path metric (p = 0.226).
- Background null (each set against 500 degree-matched random gene sets of the same size from the whole network):
  - diffusion_t2, amc_sc_intersection: H1 total persistence 0.0254 vs null 0.0096 (SD 0.0053), p = 0.010; H1 bars 11 vs 7.0, p = 0.112; mean pairwise distance 0.255 vs 0.236 (upper p = 0.002, lower p = 1.000).
  - diffusion_t2, amc_only: H1 total persistence 0.0196 vs null 0.0058 (SD 0.0045), p = 0.014; H1 bars 9 vs 4.2, p = 0.032; mean pairwise distance 0.242 vs 0.237 (upper p = 0.102, lower p = 0.900).
  - shortest_path, amc_sc_intersection: H1 total persistence 0.9885 vs null 0.2522 (SD 0.1577), p = 0.004; H1 bars 14 vs 7.2, p = 0.040; mean pairwise distance 1.518 vs 1.735 (upper p = 1.000, lower p = 0.002).
  - shortest_path, amc_only: H1 total persistence 0.6927 vs null 0.2134 (SD 0.1467), p = 0.014; H1 bars 14 vs 6.0, p = 0.020; mean pairwise distance 1.546 vs 1.852 (upper p = 1.000, lower p = 0.002).
- **Reading.** Both AMC gene sets carry more H1 persistence than degree-matched random gene sets (nominal p between 0.004 and 0.014), but the two sets do not differ from each other. The blueprint hypothesis (scoliosis-associated AMC genes sit on more loops than AMC-only genes) is not supported in this network.
- **[CAVEAT]** H1 features are few and short-lived: 11 and 9 bars at t = 2.0, the longest lasting 2.2% of the mean pairwise distance (diffusion) and 12.1% (shortest path). Both metric spaces are close to tree-like, so every H1 statistic rests on about ten small classes and has little power.
- **[CAVEAT]** H2: 0 classes in the intersection set and 2 in the AMC-only set (diffusion t = 2.0; total persistence 0.0012); none in the shortest-path metric. The background null almost never produces an H2 class (mean 0.004 bars), so the p = 0.002 and the very large z for the AMC-only set reflect a null that is degenerate at zero, not a strong effect; the two voids are minute and are not interpreted.
- **[CAVEAT]** The two metrics disagree on compactness: against degree-matched random sets the intersection genes are closer in shortest-path distance (z = -3.2) but farther apart in diffusion distance at t = 2.0 (z = 5.6). Diffusion distance is the norm of a difference of heat profiles and is dominated by how localized each profile is (genes inside tight modules retain heat), so it is not a monotone function of network proximity.
- **[CAVEAT]** The degree-stratified permutation fixes the number of intersection genes per degree bin, so the contrast null is not centred exactly at zero for every statistic; p-values account for this.
- Representative H1 cycles of the intersection set (shortest loop through the birth edge; generators are not unique; a loop is a cycle in the metric space, `n_direct_network_edges` of its edges are direct STRING edges):
  - diffusion_t2 #1: persistence 0.0056 (birth 0.2107, death 0.2162); KLHL41 - KBTBD13 - MYBPC1 - MYH2 (3 of 4 edges direct)
  - diffusion_t2 #2: persistence 0.0040 (birth 0.2124, death 0.2163); FLNB - EZH2 - EGR2 - PRX - LAMA2 (3 of 5 edges direct)
  - diffusion_t2 #3: persistence 0.0038 (birth 0.2164, death 0.2202); COL1A2 - COL2A1 - FBN2 - FBN1 (3 of 4 edges direct)
  - diffusion_t2 #4: persistence 0.0025 (birth 0.2077, death 0.2101); FGFR3 - MEGF10 - NF1 - HRAS (2 of 4 edges direct)
  - diffusion_t2 #5: persistence 0.0024 (birth 0.2131, death 0.2155); HSD17B4 - PEX5 - PEX7 - KCNA1 (2 of 4 edges direct)
  - shortest_path #1: persistence 0.1836 (birth 1.3302, death 1.5139); UBA1 - ACTA1 - FKRP - FKTN - CRPPA (2 of 5 edges direct)
  - shortest_path #2: persistence 0.1286 (birth 1.1573, death 1.2859); UBA1 - ACTB - MASP1 - COLEC11 (1 of 4 edges direct)
  - shortest_path #3: persistence 0.1186 (birth 0.5531, death 0.6717); ERCC2 - ACTB - GBA1 - NEU1 (0 of 4 edges direct)
  - shortest_path #4: persistence 0.1170 (birth 0.2454, death 0.3623); RYR1 - ACTB - TGFBR2 - TGFBR1 (1 of 4 edges direct)
  - shortest_path #5: persistence 0.0851 (birth 0.5007, death 0.5857); COL1A1 - AKT1 - PPIB - CRTAP (2 of 4 edges direct)
- **[CAVEAT]** The two metrics give different loops; none is shared. With persistences of at most a few percent of the distance scale these cycles are descriptive pointers, not established feedback circuits.
- **[DECISION]** Added after the first full run (no change to any statistic): the individual null draws are stored (`ph_contrast_null_draws.parquet`, `ph_background_null_draws.parquet`) so that every p-value can be recomputed and the first permutations re-derived in the test suite.

## 3. Polynomial dynamical systems — results

**All statements in this section are logical consequences of the assumed wiring and update rules, not empirical findings.** Attractors are named by readout state only.

- Edge evidence: 23 signed edges (12 myogenesis, 11 chondro-ossification); 14 are supported by a verbatim passage of the Latypova text and all 23 by a retrieved primary paper; confidence high 16, medium 7. Table: `results/m2/pds_edge_evidence.csv`.
- **[DECISION]** Departures from blueprint 4.5 wiring (the literal blueprint wiring is kept as the `blueprint` variant):
  - NRG (neuregulin input to AKT) is omitted: the task's node list does not include it and the Latypova text mentions NRG only as part of the IPA network picture.
  - PROLIF (IMP2-dependent translation of N-RAS / c-MYC) and the edges IMP2 -> PROLIF -| DIFF, MYOD1 -> IGF2 and MYOD1 -> MYMK are added in the `literature` wiring: the primary paper behind the LncMyoD passage (Gong 2015) describes LncMyoD as blocking IMP2-driven proliferation genes to permit differentiation; MyoD induces IGF-II (Wilson 2003) and myomaker (Millay 2014).
  - In the chondro-ossification module the `literature` wiring adds the feedback SMAD -> NOG (BMP signalling induces noggin; Gazzerro 1998, Seemann 2009); in the `blueprint` wiring NOG is an input.
  - MYH3 and TNNI2 are not nodes of the myogenesis module (no retrieved source gives them a regulatory wiring there); the readout is DIFF (differentiation including fusion). TNNI2 appears in the chondro-ossification module as the input of the HIF3A -| VEGF axis.
  - The blueprint's attractor labels (`Fetal_Akinesia`, `Delayed_Ossification`, `Hypercontractile_Fusion`) are not used.
- **[CAVEAT]** The LncMyoD-sensitivity of IGF2 translation rests on the Latypova sentence; the abstract of the muscle paper names N-Ras and c-Myc only, and the IMP2 -> IGF2 translation evidence (Dai 2011) is from a non-muscle context. HIF3A -| VEGF is the authors' inference from the Tnni2 mutant. SMAD -> NOG is shown for BMP signalling in osteoblast and micromass cultures, not for the GDF5-BMPR1B route specifically.

| model | nodes | fixed points, inputs free | limit cycles, inputs free | wild-type attractors (synchronous) | wild-type attractors (asynchronous) | healthy attractor |
|---|---|---|---|---|---|---|
| myogenesis|literature|A|F3 (primary) | 9 | 9 | 0 | 1 fixed, 0 cycles | 1 fixed, 0 complex | DIFF=1 |
| myogenesis|literature|A|F2 | 9 | 4 | 0 | 1 fixed, 0 cycles | 1 fixed, 0 complex | DIFF=1 |
| myogenesis|literature|B|F3 | 9 | 9 | 0 | 1 fixed, 0 cycles | 1 fixed, 0 complex | DIFF=1 |
| myogenesis|literature|B|F2 | 9 | 4 | 0 | 1 fixed, 0 cycles | 1 fixed, 0 complex | DIFF=1 |
| myogenesis|blueprint|A|F3 | 8 | 27 | 0 | 1 fixed, 0 cycles | 1 fixed, 0 complex | DIFF=1 |
| myogenesis|blueprint|A|F2 | 8 | 8 | 0 | 1 fixed, 0 cycles | 1 fixed, 0 complex | DIFF=0 |
| myogenesis|blueprint|B|F3 | 8 | 27 | 0 | 1 fixed, 0 cycles | 1 fixed, 0 complex | DIFF=1 |
| myogenesis|blueprint|B|F2 | 8 | 8 | 0 | 1 fixed, 0 cycles | 1 fixed, 0 complex | DIFF=1 |
| chondro_ossification|literature|A|F3 (primary) | 11 | 27 | 45 | 1 fixed, 0 cycles | 1 fixed, 0 complex | CART=1, OSSIF=1 |
| chondro_ossification|literature|A|F2 | 11 | 4 | 8 | 0 fixed, 2 cycles | 0 fixed, 1 complex | undefined |
| chondro_ossification|literature|B|F3 | 11 | 9 | 81 | 1 fixed, 5 cycles | 1 fixed, 1 complex | undefined |
| chondro_ossification|literature|B|F2 | 11 | 4 | 8 | 0 fixed, 2 cycles | 0 fixed, 1 complex | undefined |
| chondro_ossification|blueprint|A|F3 | 11 | 81 | 0 | 1 fixed, 0 cycles | 1 fixed, 0 complex | CART=1, OSSIF=1 |
| chondro_ossification|blueprint|A|F2 | 11 | 16 | 0 | 1 fixed, 0 cycles | 1 fixed, 0 complex | CART=1, OSSIF=1 |
| chondro_ossification|blueprint|B|F3 | 11 | 81 | 0 | 1 fixed, 0 cycles | 1 fixed, 0 complex | CART=1, OSSIF=1 |
| chondro_ossification|blueprint|B|F2 | 11 | 16 | 0 | 1 fixed, 0 cycles | 1 fixed, 0 complex | CART=1, OSSIF=1 |

- Groebner basis (lex, GF(p)) and exhaustive enumeration give identical fixed-point lists in all 132 systems (16 models x {inputs free, wild type, mutants}; 441 fixed points in total); the number of standard monomials equals the number of fixed points in every case.
- Primary model `myogenesis|literature|A|F3` — rules: LncMyoD = MYOD1; IMP2 = NOT(LncMyoD); PROLIF = IMP2; IGF2 = MIN(ICR1, MAX(MYOD1, IMP2)); AKT1 = IGF2; MYMK = MYOD1; DIFF = MIN(MYOD1, AKT1, MYMK, NOT(PROLIF)). Wild type: unique fixed point, DIFF=1, all nodes at 1.
  - MYOD1=0: attractor DIFF=0 (100% of states); minimal interventions: none up to size 4
  - ICR1=0: attractor DIFF=0 (100% of states); minimal interventions: size 1: {AKT1=1}, {AKT1=2}, {IGF2=1}, {IGF2=2}
  - MYMK=0: attractor DIFF=0 (100% of states); minimal interventions: none up to size 4
  - AKT1=0: attractor DIFF=0 (100% of states); minimal interventions: none up to size 4
  - IGF2=0: attractor DIFF=0 (100% of states); minimal interventions: size 1: {AKT1=1}, {AKT1=2}
- Primary model `chondro_ossification|literature|A|F3` — rules: BMPR1B = MIN(GDF5, NOT(NOG)); SMAD = BMPR1B; NOG = SMAD; SOX9 = SMAD; CART = MIN(SOX9, NOT(FGFR3)); HIF3A = TNNI2; VEGF = NOT(HIF3A); OSSIF = MIN(CART, VEGF). Wild type: unique fixed point, CART=1, OSSIF=1, all nodes at 1.
  - GDF5=0: attractor CART=0, OSSIF=0 (100% of states); minimal interventions: size 1: {SOX9=1}, {SOX9=2}, {SMAD=1}, {SMAD=2}, {BMPR1B=1}, {BMPR1B=2}
  - BMPR1B=0: attractor CART=0, OSSIF=0 (100% of states); minimal interventions: size 1: {SOX9=1}, {SOX9=2}, {SMAD=1}, {SMAD=2}
  - NOG=0: attractor CART=1, OSSIF=1 (100% of states); minimal interventions: no intervention needed (readout already healthy)
  - NOG=2: attractor CART=0, OSSIF=0 (100% of states); minimal interventions: size 1: {SOX9=1}, {SOX9=2}, {SMAD=1}, {SMAD=2}, {BMPR1B=1}, {BMPR1B=2}
  - FGFR3=0: attractor CART=1, OSSIF=1 (100% of states); minimal interventions: no intervention needed (readout already healthy)
  - FGFR3=2: attractor CART=0, OSSIF=0 (100% of states); minimal interventions: none up to size 4
  - TNNI2=2: attractor CART=1, OSSIF=0 (100% of states); minimal interventions: size 1: {VEGF=1}, {VEGF=2}, {HIF3A=0}, {HIF3A=1}
  - SOX9=0: attractor CART=0, OSSIF=0 (100% of states); minimal interventions: none up to size 4
- Sensitivity to the logical form (same wiring, F3, additive threshold form B):
  - myogenesis MYOD1=0: DIFF=0; minimal interventions size 2, 14 sets (listed in the JSON)
  - myogenesis ICR1=0: DIFF=0; minimal interventions size 1, 6 sets: {AKT1=1}, {IGF2=1}, {PROLIF=0}, {IMP2=0}, {LncMyoD=2}, {MYMK=2}
  - myogenesis MYMK=0: DIFF=0; minimal interventions size 1, 4 sets: {AKT1=2}, {IGF2=2}, {PROLIF=0}, {ICR1=2}
  - myogenesis AKT1=0: DIFF=0; minimal interventions size 1, 4 sets: {PROLIF=0}, {IMP2=0}, {LncMyoD=2}, {MYMK=2}
  - myogenesis IGF2=0: DIFF=0; minimal interventions size 1, 5 sets: {AKT1=1}, {PROLIF=0}, {IMP2=0}, {LncMyoD=2}, {MYMK=2}
  - chondro-ossification without the NOG feedback (`blueprint` wiring, form B), where control is defined:
    - GDF5=0: attractor CART=0, OSSIF=0 (100% of states); minimal interventions: size 1: {SOX9=1}, {SMAD=1}, {BMPR1B=1}, {NOG=0}, {FGFR3=0}
    - BMPR1B=0: attractor CART=0, OSSIF=0 (100% of states); minimal interventions: size 1: {SOX9=1}, {SMAD=1}, {FGFR3=0}
    - NOG=0: attractor CART=2, OSSIF=2 (100% of states); minimal interventions: size 1: {SOX9=1}, {SMAD=1}, {BMPR1B=1}, {GDF5=0}, {FGFR3=2}
    - NOG=2: attractor CART=0, OSSIF=0 (100% of states); minimal interventions: size 1: {SOX9=1}, {SMAD=1}, {BMPR1B=1}, {GDF5=2}, {FGFR3=0}
    - FGFR3=0: attractor CART=2, OSSIF=2 (100% of states); minimal interventions: size 1: {SOX9=0}, {SMAD=0}, {BMPR1B=0}, {NOG=2}, {GDF5=0}
    - FGFR3=2: attractor CART=0, OSSIF=0 (100% of states); minimal interventions: size 1: {SOX9=2}, {SMAD=2}, {BMPR1B=2}, {NOG=0}, {GDF5=2}
    - TNNI2=2: attractor CART=1, OSSIF=0 (100% of states); minimal interventions: size 1: {VEGF=1}, {HIF3A=1}
    - SOX9=0: attractor CART=0, OSSIF=0 (100% of states); minimal interventions: size 1: {FGFR3=0}
- **Conclusions that do not depend on the logical form** (F3, wirings with a defined healthy attractor): GDF5 = 0, BMPR1B = 0 and NOG = 2 abolish the cartilage and ossification readouts and are rescued by a single clamp downstream on the BMPR1B-SMAD-SOX9 chain; TNNI2 = 2 leaves CART at 1 and sets OSSIF to 0 and is rescued by clamping HIF3A or VEGF to the wild-type level; ICR1 = 0 and IGF2 = 0 set DIFF to 0 and are rescued by clamping AKT1 (or, for ICR1 = 0, IGF2) to the wild-type level.
- **Conclusions that depend on the logical form**: (i) with the canalizing form, loss of an essential activator acting directly on a readout (MYOD1 = 0, MYMK = 0, AKT1 = 0 on DIFF; SOX9 = 0 and FGFR3 = 2 on CART) has no rescuing intervention of any size up to 4, by construction of MIN; with the additive form the same mutants are rescued by one or two compensating clamps. (ii) Loss of an inhibitor (NOG = 0, FGFR3 = 0) is silent under the canalizing form (MIN saturates at the wild-type level) but drives CART and OSSIF to 2 under the additive form. Rescue predictions for these mutants are therefore assumptions, not results.
- **[CAVEAT]** The literal blueprint wiring of the myogenesis module is internally inconsistent as a Boolean model: MYOD1 -> LncMyoD -| IMP2 -> IGF2 -> AKT1 -> DIFF with DIFF requiring MYOD1 and AKT1 gives a wild-type fixed point with DIFF=0 in `myogenesis|blueprint|A|F2` (MyoD switches off its own required co-factor). In `myogenesis|blueprint|B|F3` the same incoherent path makes MYOD1 = 0 land on DIFF=1. The `literature` wiring (MyoD also induces IGF2 directly; IMP2 feeds a proliferation node that opposes differentiation) has a consistent wild type in F2 and F3. For `myogenesis|blueprint|A|F2` the 'healthy' attractor is DIFF=0, so its mutant and control entries are vacuous (`readouts_at_wild_type_level = false`).
- **[CAVEAT]** The NOG feedback (BMPR1B -> SMAD -> NOG -| BMPR1B) is a three-node negative loop. In F2 it has no fixed point when GDF5 is present: the wild type of `chondro_ossification|literature|A|F2` has 2 limit cycles and no fixed point, and the oscillation persists under asynchronous update (1 complex attractor). In F3 the canalizing form has the unique all-ones fixed point, while the additive form has that fixed point with only 3.7% of the synchronous state space and 5 limit cycles (1 complex attractor under asynchronous update). Whether the feedback module settles or oscillates is thus decided by the assumed logic; control is reported as undefined for the three models without a unique wild-type fixed point.
- **[CAVEAT]** Apart from the NOG loop both modules are feed-forward, so every clamped system has exactly one attractor and every 'basin shift' is 0% or 100% of the state space. Graded basin shifts cannot occur in these wirings; this follows from the wiring, not from data.
- **[CAVEAT]** F2 cannot encode loss of an inhibitor or gain of an activator (NOG = 0 and FGFR3 = 0 equal the wild type in the F2 `blueprint` wiring). Update is synchronous; fixed points are update-independent (checked against the asynchronous graph), cyclic attractors are not. No kinetic parameters, time scales, tissue context or gestational timing are represented.
- **[DECISION]** Added after seeing limit cycles in the feedback wiring (no existing definition changed): attractors under fully asynchronous update (terminal strongly connected components) are computed for the wild type and every mutant, to show which cyclic attractors are artefacts of synchronous update. Control remains defined on the synchronous dynamics.
- **[CAVEAT]** 'None up to size 4' means the exhaustive search over all clamp sets of at most that size on the candidate nodes found nothing; for the canalizing-form cases listed above no larger set can work either, because the mutated node enters the readout through MIN.

## 4. Gate and reproducibility

- `python scripts/gate.py m2`: 40 tests, 0 failures, 0 errors, 0 skipped -> **M2 gate passed** (about 40 s). The first gate run had one failure, a malformed evidence-level field in the edge table (two citations, one level); fixed in `pds.py` and the table regenerated.
- Tests cover: heat-kernel columns against dense expm and symmetry; metric axioms incl. the triangle inequality for both distances on the 422 AMC genes; H0 bar counts; birth <= death; Betti-0 from n to 1; statistics on hand-made diagrams; Wasserstein against persim; SYNTHETIC circle (one dominant H1 class, loop through all points) and SYNTHETIC tree metric (no H1); null constructions (sizes, degree bins, seed reproducibility, serial = parallel); stored observed statistics and the first stored null draws re-derived; every stored p-value recomputed from the stored draws; generator cycles valid; edge table passages found verbatim in the Latypova text and citations present in the Europe PMC cache; update rules monotone in the direction of every edge sign; interpolating polynomials equal to the update functions; f(x*) = x* mod p for every reported fixed point; Groebner = enumeration (stored and recomputed); basins sum to p^n; attractors invariant; asynchronous fixed points = synchronous ones; every intervention set verified on all p^n states with no working proper subset; reduced-state shortcut = full enumeration; schemas; target file consistency.
- No test asserts an empirical outcome. The shell used here does not accept a `PYTHONPATH=src` command prefix, so the gate and runner were started as `python scripts/gate.py m2` (the gate sets PYTHONPATH itself) and through `sys.path`; the commands in the task description are equivalent.
- **[CAVEAT]** The working copy had no `.git` directory, so `results/gates/m2.json` records an empty commit id.
