# CHANGELOG_m21 — Step M21: variant-level chemistry (folding stability, interface, myosin-inhibitor pocket)

Tags: **[DECISION]** a choice made; **[CAVEAT]** a limitation on interpretation; **[FAILURE]** something that did not
run or a source that was unreachable; **[DEVIATION]** a change after the design was logged.
This file belongs to step M21 only; `CHANGELOG_RESEARCH.md`, `README.md` and `paper/` are not edited by this step.
Nothing here is treatment guidance; the pocket analysis is a research hypothesis.

## 1. Design, logged 2026-11-30T14:07:00Z (UTC), before any stability prediction was made for a hub protein and before any predictor value was merged with, or tabulated against, a mechanism label

### 1.0 What had been looked at when this section was written
- Roadmap section M21, the Tier 3 rules and the update of 2026-11-30; `README.md`; `CHANGELOG_m3.md`,
  `CHANGELOG_m7.md`, `CHANGELOG_m11.md`, `CHANGELOG_m12.md` (design and result sections); the code of
  `structure3d.py`, `hubvariants.py`, `m12.py` (label construction), `fetch.py`.
- **Label tables, each on its own (no structural or predictor column was read next to a label):**
  `data/processed/m12_allele_labels.parquet` - counts per gene of `entity_class`, of `entity_inheritance` and of
  the OMIM identifiers behind each inheritance value; `data/processed/m7_gene_mechanism_inheritance.parquet` - the
  rows of the five hub genes. Column names (only) of `results/m3/variant_coordinates.parquet` and
  `results/m11/hub_variant_alphamissense_location.csv`.
  Counts seen (ClinVar alleles, before any filter): alleles whose submitted OMIM entities are all autosomal recessive:
  RYR1 13, MYH3 4, PIEZO2 3, FBN2 0, TNNI2 0; all autosomal dominant: RYR1 57 (53 including OMIM:145600), MYH3 16,
  PIEZO2 13, FBN2 73, TNNI2 7; 438 unique residue substitutions among the 448 alleles.
- **Known from earlier logs** (not recomputed): M11 found no difference in buried share or AlphaMissense score
  between the M3 labels (scoliosis-positive vs unlabelled; a different label from the one used here). M12 reported
  that 6 of 7 vertebral-fusion and 9 of 11 distal-arthrogryposis positions of MYH3 have pLDDT >= 70.
- **Predictors:** ThermoMPNN was run on one benchmark structure (PDB 1A0F, an S669 protein) as an installation
  probe; EvoEF2 was compiled and run on its bundled example (1aac). **No predictor had been run on a hub protein.**
- **Literature:** Europe PMC, two searches and one full text, to find a statement of the mechanism of dominant RYR1
  alleles (see 1.2).
- Network probes (section 3).

### 1.1 Question and data sources
- **Question.** Does predicted destabilisation of the fold differ between loss-type alleles and gain-of-function or
  dominant-negative alleles of the hub proteins?
- **Allele universe.** The 448 ClinVar pathogenic / likely pathogenic single amino-acid substitutions of MYH3, PIEZO2,
  RYR1, FBN2 and TNNI2 retained by M3 (`results/m3/variant_coordinates.parquet`), with the M3 residue mapping and the
  AlphaFold DB v6 model (and fragment) that M3 assigned to each residue. Nothing in the M3 selection is changed.
- **Labels.** `data/processed/m12_allele_labels.parquet` (M12: per allele, the OMIM entities of its counting
  pathogenic / likely pathogenic ClinVar submissions and their HPO inheritance, `entity_inheritance`) and
  `data/processed/m7_gene_mechanism_inheritance.parquet` (M7: gene-level mechanism evidence).
- **Stability predictors (open source, local CPU).**
  - **ThermoMPNN** (Dieckhaus et al. 2024, PNAS 121:e2314853121, doi 10.1073/pnas.2314853121; MIT licence),
    github.com/Kuhlman-Lab/ThermoMPNN at commit `370f76ec62bd929f7425e311d8df04a0d094990f`, default model
    `models/thermoMPNN_default.pt` on ProteinMPNN `v_48_020.pt`; structure-based graph network; input = backbone of one
    chain; output ddG in kcal/mol, **positive = destabilising** (the repository multiplies S669 values by -1).
    Runs in the new conda environment `m21-stab` (PyTorch, CPU).
  - **EvoEF2** (Huang, Pearce and Zhang 2020, Bioinformatics 36:1135; `LICENSE` file MIT; the README adds "free to
    academic users"), github.com/tommyhuangthu/EvoEF2 at commit `38df01d305ed728ef067c3e0d22072058f33e255`, compiled
    with `g++ -O3 -ffast-math`; physics-based energy function; protocol of its README: `RepairStructure` once per
    model, `BuildMutant` per substitution (defaults), ddG = `ComputeStability` total of the mutant model minus that of
    the repaired wild type, in EvoEF2 energy units, positive = destabilising.
  - **Not run:** DDGun (sequence-based; repository reachable) needs a multiple-sequence-alignment profile built with
    hhblits on a UniClust database of tens of GB, beyond the 1.5 GB limit for new raw files; FoldX and Rosetta are not
    open source. No sequence-based stability predictor is therefore used. AlphaMissense (M11, 448 of 448 scored) is a
    pathogenicity covariate, not a stability predictor.
- **Benchmark of measured ddG.** S669 (Pancotti et al. 2022, Brief Bioinform 23:bbab555; 669 substitutions in 94
  proteins), the copy `data_all/testing/s669_clean_dir.csv` of the ThermoMPNN repository (columns PDB+chain, MUT,
  DDG with negative = destabilising); structures from files.rcsb.org (94 entries, PDB format).
- **Structural covariates.** pLDDT (M3, per residue); relative solvent accessibility and core flag (M11:
  Shrake-Rupley on the same AlphaFold model, RSA < 0.20 = buried); interface flag (M11: PDBe-KB interface residues
  of the human accession in experimental complex structures; assessed for PIEZO2 and TNNI2, "not assessed" for
  MYH3, RYR1 and FBN2, for which PDBe-KB lists no experimental complex). The PDB entries behind the PIEZO2 and
  TNNI2 flags are read from the cached PDBe-KB responses and listed.
- **Myosin-inhibitor pocket.** PDB 1YV3 ("The structural basis of blebbistatin inhibition and specificity for
  myosin II", title verified through the PDBe API on 2026-11-30); human myosin II heavy-chain sequences from UniProt.

### 1.2 Variables
- **Unit of analysis.** A unique residue substitution = (UniProt accession, UniProt residue number, reference amino
  acid, alternate amino acid) among the 448 alleles (438 units).
- **Allele-level mechanism labels.** No table of the project states a mechanism per allele; M7 calls are per gene
  and cannot separate alleles inside one gene. What exists per allele is the set of disease entities under which it
  was submitted (M12). The label is therefore an **entity-level proxy**:
  - inheritance tokens of an allele = the values `AD` / `AR` in M12 `entity_inheritance` (other tokens, i.e.
    HP:0003829 "typified by incomplete penetrance", are ignored);
  - **loss-type (L)**: tokens = {AR} (every submitted OMIM entity with an inheritance annotation is recessive) **and**
    M7 `has_lof_evidence` is true for the gene (true for MYH3, PIEZO2, RYR1; the recessive entities are the ones
    with a Gene2Phenotype loss-of-function record: MYH3 spondylocarpotarsal synostosis, PIEZO2 OMIM:617146, RYR1
    minicore myopathy OMIM:255320);
  - **gain-of-function or dominant-negative (G)**: tokens = {AD} **and** a gain-of-function or dominant-negative
    mechanism of dominant alleles of the gene is on record: M7 `any_gof_or_dn` is true (MYH3, PIEZO2, TNNI2: gain of
    function, curated quotes of M5; FBN2: dominant negative, Gene2Phenotype), **or**, for RYR1, the allele's entities
    include malignant hyperthermia susceptibility 1 (OMIM:145600) - see the decision below;
  - **unlabelled**: everything else (no OMIM entity with an inheritance annotation; entities of both inheritance
    modes; RYR1 dominant-only alleles without OMIM:145600).
  - A unit takes the label of its labelled alleles; a unit whose alleles carry both L and G is excluded and counted.
- **[DECISION] RYR1 dominant alleles.** M7 has no gain-of-function or dominant-negative flag for RYR1 (its
  Gene2Phenotype record covers only the recessive myopathy). So that the largest hub (280 alleles) is not lost, one
  source was retrieved: Europe PMC abstract of PMID 42948550 (Hum Mutat 2026, "Functional Characterization of an
  Immortalized Human Muscle Cell Line Carrying the Heterozygous RyR1 p.T4288_A..."): "Gain of function RYR1 mutations
  usually affect the biophysical properties of the calcium channel and are associated with malignant hyperthermia
  susceptibility trait with or without a myopathy." This is an abstract-level statement about the entity, not about
  each allele ("usually"). The RYR1 expert-panel paper (PMID 33767344, full text retrieved) does not use the words
  gain or loss of function. Because this label is not in M7 or M12, secondary analysis S1 repeats the primary test
  without RYR1 (labels from M7 and M12 only).
- **[CAVEAT] PIEZO2.** Gene2Phenotype calls dominant "PIEZO2-related arthrogryposis, distal" loss of function
  ("inferred"), the curated quote of M5 (Coste et al. 2013) gain of function. The M7 flag (gain of function) is used;
  S2 repeats the primary test without PIEZO2.
- **Predictor.** ThermoMPNN ddG of the substitution in the AlphaFold model (fragment) that M3 assigned to the residue.
- **Covariates per unit.** pLDDT, RSA, core flag, interface flag, AlphaMissense score (M11), domain class (M3).
- **Low-confidence residues.** A unit enters the primary test only if the pLDDT of its residue is >= 70 (a ddG
  computed on a low-confidence local structure is not interpretable). Sensitivity S3 uses all units and pLDDT >= 90.

### 1.3 PRIMARY TEST (one test)
- **Statement.** Within hub proteins that carry both classes, loss-type substitutions have a higher predicted ddG
  (are predicted to be more destabilising) than gain-of-function or dominant-negative substitutions.
- **Inclusion.** Units labelled L or G with pLDDT >= 70 and a ThermoMPNN value. **Strata** = proteins; a protein is
  an informative stratum if it has at least 2 units of each class after these filters; other proteins do not enter
  (FBN2 and TNNI2 have no loss-type allele and are reported descriptively).
- **Model.** Ordinary least squares, ddG = protein fixed effects + beta * 1[loss-type]. **Effect** = beta (kcal/mol;
  the within-protein difference in mean ddG, L minus G). **95% interval** = beta +/- t(0.975, n - k - 1) * SE with
  the HC3 heteroscedasticity-consistent standard error (k = number of strata).
- **P-value.** Stratified permutation test: labels are permuted within each protein (class sizes per protein fixed),
  B = 100,000 permutations, generator `numpy.random.default_rng([42, 21, 0])`, **one-sided, upper tail**,
  p = (1 + #{beta_perm >= beta_obs}) / (B + 1). Pre-stated direction: beta > 0 (loss-type more destabilising).
- **Minimum sample size.** At least 10 units of each class in total over the informative strata; otherwise the test
  is **"not assessable"** and no p-value is computed. (The M7 minimum; fixed after the label counts in 1.0 had
  been seen on the label table alone, before the pLDDT filter and the unit collapse were applied.)
- **Predictor validity condition.** ThermoMPNN must correlate with the measured values of S669 in the right
  direction: Pearson r between predicted and measured ddG (both positive = destabilising) with a 95% interval
  (Fisher z) above 0. If it does not, or if it cannot be run on the hub models, EvoEF2 replaces it under the same
  condition; if neither qualifies, the test is "not assessable". The benchmark is evaluated before any hub
  prediction is merged with a label.
- **Outcome rule.** "supported" = raw p < 0.05 and beta > 0; "not supported" = assessable and not that. The p-value
  is not corrected here (the lead applies Benjamini-Hochberg over the Tier 3 family).
- **Covariates.** The M0 gene-level covariates (publication count, CDS length, tau, LOEUF) do not apply: the contrast
  is between alleles within proteins, not between intersection and AMC-only genes. `covariate_adjusted = false`.

### 1.4 Secondary analyses (all p-values uncorrected and labelled secondary; none decides the outcome)
- **S1.** Primary test with labels from M7 and M12 only (RYR1 excluded); minimum 5 units per class.
- **S2.** Primary test without PIEZO2.
- **S3.** Primary test without the pLDDT filter, and with pLDDT >= 90.
- **S4.** Primary test with EvoEF2 ddG instead of ThermoMPNN; Spearman correlation of the two predictors over all
  units. If EvoEF2 on the large fragment models needs more than about 2 hours for all units, it is run on the
  labelled units only and this is declared.
- **S5.** Same data as the primary test: van Elteren stratified Wilcoxon test (one-sided, normal approximation);
  per-protein difference in mean ddG with a one-sided Mann-Whitney U test.
- **S6.** Primary model with RSA, pLDDT and AlphaMissense score added as covariates (HC3 interval, two-sided t
  test of beta); and the primary model with RSA, and with AlphaMissense score, as the response instead of ddG
  (do the classes differ in burial or predicted pathogenicity?).
- **S7.** M12 entity classes used directly (difference in mean ddG, two-sided permutation test with B = 100,000,
  minimum 5 units per class, pLDDT >= 70): MYH3 `vertebral_fusion` vs `distal_arthrogryposis`; PIEZO2
  `recessive_daipt` vs `dominant_da`; both on the ClinVar alleles and on the 458-row table that adds the
  UniProt-only alleles of M12.
- **S8. Descriptive, no test:** distribution of ddG per gene and label (median, quartiles, share with ddG >= 1
  kcal/mol, a conventional cut-off used here only for description), per location class (core / surface / interface
  where assessed), and for FBN2 the share of substitutions that remove or create a cysteine.
- **S9. Benchmark.** Each predictor on S669: number of the 669 substitutions that map to the RCSB structure (chain
  and residue number as given, wild-type residue must match; no manual re-mapping), Pearson r and Spearman rho with
  95% intervals (Fisher z; bootstrap over proteins, 2,000 resamples, seed 42), RMSE (ThermoMPNN only; EvoEF2 units
  are not kcal/mol), share of substitutions with the correct sign.
- **S10. Blebbistatin pocket conservation (research hypothesis only).** Pocket = residues of the myosin chain of
  PDB 1YV3 with a heavy atom within 4.5 angstrom of a heavy atom of the bound blebbistatin (ligand identified from the
  entry's own chemical component records). Human myosin II heavy chains: sarcomeric MYH1, MYH2, MYH3, MYH4, MYH6,
  MYH7, MYH7B, MYH8, MYH13, MYH15; smooth and non-muscle MYH9, MYH10, MYH11, MYH14 (reviewed UniProt entries, accession
  resolved through the HGNC table of M0). The sequence of the 1YV3 chain is aligned to each human sequence by local
  pairwise alignment (Biopython PairwiseAligner, BLOSUM62, gap open -10, gap extend -0.5); each pocket residue is
  mapped through the alignment. Reported: residue at every pocket position in every isoform, number of pocket
  positions at which MYH3 is identical to each isoform, and positions at which MYH3 differs from the other isoforms.
  No statistical test.
- **Reusable output for M22:** `data/processed/m21_variant_stability.parquet` (one row per allele: gene, UniProt
  accession and residue, substitution, ddG per predictor, pLDDT, RSA, core flag, interface flag and status,
  AlphaMissense score, mechanism label, M12 entity class).

### 1.5 Caveats fixed in advance
- **[CAVEAT]** The mechanism label is a proxy built from the inheritance of the disease entity chosen by the
  submitter and from gene-level or entity-level mechanism statements. It is not a functional measurement of the
  allele. Recessive missense alleles may be hypomorphic rather than null; dominant alleles of one entity may differ
  in mechanism.
- **[CAVEAT]** AlphaFold models are monomers (no myosin dimer or filament, no RYR1 tetramer, no fibrillin
  microfibril); PIEZO2, RYR1 and FBN2 are fragment models. A substitution that acts on an assembly interface, on
  ligand or calcium binding, or on a disulfide bond (FBN2 cbEGF cysteines) is not captured by a folding ddG.
- **[CAVEAT]** ThermoMPNN was trained on small single domains; large multidomain proteins, membrane regions (PIEZO2,
  RYR1) and coiled coils (MYH3 tail) are outside its training distribution. The S669 benchmark measures accuracy on
  small soluble proteins, not on these hubs.
- **[CAVEAT]** All 448 alleles are pathogenic or likely pathogenic single substitutions; truncating alleles, which
  dominate the recessive entities, are not in the comparison.
- The scoliosis annotation is not used in this step; no intersection vs AMC-only contrast is made.

### 1.6 Fixed constants
pLDDT thresholds 70 (primary) and 90; RSA core threshold 0.20 (M11); pocket distance 4.5 angstrom; B = 100,000
permutations; seeds derived from 42; alpha 0.05; minimum counts as in 1.3, S1, S7; EvoEF2 and ThermoMPNN defaults.
Nothing is tuned.

## 2. Decisions and deviations after the design was logged

Section 1 was saved as an artifact (`CHANGELOG_m21_design_snapshot.md`, SHA-256
`f304a9f4e93d806cfa85ee1152e955e05cb9f0277f4a46ec3a65c0c267864b00`, artifact version
`1711922c-c026-496e-98f0-4c0a07dec27c`, 2026-11-30T14:08:56Z) before the first prediction for a hub protein
(the benchmark run finished at 14:15:11Z, the hub runs followed it) and before the first merge of a predictor
value with a label (`amc_sc.m21.allele_table`, first executed after the pocket files had been fetched at 14:38Z). Section 1 above is unchanged.

### 2.1 Clarifications made before the first predictor-label merge (results not seen)
- **[DECISION]** The 10 UniProt-only alleles of the M12 table (9 MYH3, 1 PIEZO2; needed for S7) were added to the
  predictor input (`data/processed/m21_hub_prediction_input.csv`, 448 rows = 438 units of the 448 ClinVar alleles +
  10). They carry an M12 entity class but no mechanism label (no ClinVar submission) and never enter the primary test.
  The table for M22 therefore has 458 rows with the flag `in_clinvar_plp_m3`.
- **[DECISION]** S6a (covariate-adjusted model) reports the two-sided t test of the HC3 fit; no permutation p is
  computed for a model with covariates. S6b and S6c use a two-sided permutation p.
- **[DECISION]** Predictor output is stored rounded to 4 decimals (kcal/mol or EvoEF2 units).
- **[DECISION]** EvoEF2 copies its own path into a short fixed buffer and failed when called through the long
  absolute workspace path; the wrapper calls it through a relative path from a scratch directory next to its
  source directory. No numerical setting is involved.

### 2.2 Changes made after the primary result and S1-S10 had been seen
- **[DEVIATION]** (results seen: yes; decides nothing; labelled post hoc exploratory in `posthoc_contrasts.csv`)
  Three additions, made because the primary estimate turned out to be carried by RYR1:
  **E1** the primary model with the AlphaFold fragment model as stratum instead of the protein (does the difference
  hold inside one fragment?); **E2** RYR1 alone with RSA, pLDDT and AlphaMissense as covariates; **E3** RYR1 alone
  with RSA as the response.
- No definition, threshold, label rule or inclusion rule of section 1 was changed after results were seen.

### 2.3 Platform events
- **[FAILURE] Three commands were held by the platform safety check ("could not run, needs the user's approval").**
  (1) the compilation of EvoEF2; (2) a read-only `sed` print of the PDB-parser functions of the cached ThermoMPNN
  source; (3) a cell that compared the vectorised ThermoMPNN wrapper with the repository's forward pass. None was
  resubmitted or attempted by another route before the user answered; the user was asked twice with `ask_user`
  (once for (1) and (2), once for (3)) and approved each; the commands were then run unchanged.
- **[FAILURE]** The session stalled once for more than 35 minutes after the first run of the pipeline (the lead
  stopped and resumed it). Kernel state was lost; all files were intact; nothing was recomputed differently.

### 2.4 Not done, and source substitutions
- **[DEVIATION] S669 source.** The home site of S669 (ddgemb.biocomp.unibo.it) is blocked by the network allowlist;
  access was not requested. The benchmark table is the copy distributed with ThermoMPNN
  (`data_all/testing/s669_clean_dir.csv`, same pinned commit). It was not compared with the original file.
- **No sequence-based stability predictor** was run (DDGun needs an hhblits profile from a database far above the
  raw-file limit). Two structure-based predictors were run.
- **Interface flags** were not extended beyond M11: PDBe-KB lists experimental complexes only for PIEZO2 (PDB 9vee,
  9vef) and TNNI2 (PDB 2mkp); **MYH3, RYR1 and FBN2: interface not assessed.** Structures of orthologues (for
  example rabbit RyR1) were not mapped.
- Files fetched and not used by any result: `thermompnn/datasets.py`, `thermompnn/local.yaml`,
  `thermompnn/data_all/testing/ssym-5fold_clean_{dir,inv}.csv`, `europepmc/m21_search_ryr1_vcep.json`.
- The direct wrapper check (2.3, item 3) and the two predictor runs are not part of the gate: the gate runs in
  `amcsc`, which has no PyTorch and no EvoEF2 executable. The gate checks the stored predictor tables instead.

## 3. Data sources and network log

| Source | Host | Outcome |
|---|---|---|
| ThermoMPNN code, weights, S669 copy (11 files, 45.8 MB) | raw.githubusercontent.com (tree and commit through api.github.com) | probe 200 (2026-11-30T11:08:15Z); files of commit `370f76ec` (committed 2026-09-09) fetched 11:11Z |
| EvoEF2 source tarball (18.2 MB) | codeload.github.com | 200 (11:16:14Z), commit `38df01d3` (2023-05-06) |
| DDGun repository | raw.githubusercontent.com | probe 200; not used (needs an alignment database) |
| S669 structures, 94 entries, PDB format (89.0 MB) | files.rcsb.org | 94 of 94 retrieved |
| PDB 1YV3 (mmCIF) | files.rcsb.org | 200 |
| PDB entry summaries, molecules, publications (1yv3, 2mkp, 9vee, 9vef) | www.ebi.ac.uk (PDBe API) | 200 |
| UniProt FASTA of 14 human myosin II heavy chains and P08799 | rest.uniprot.org | 200 (15 files) |
| Europe PMC: two searches, full text of PMC8263483 | www.ebi.ac.uk | 200 |
| RCSB data API | data.rcsb.org | **TLS error on the single probe**; not needed (PDBe API used for entry metadata), not requested |
| S669 home site | ddgemb.biocomp.unibo.it | **blocked by the allowlist (proxy)**; not requested (see 2.4) |
| Zenodo API | zenodo.org | **blocked by the allowlist (proxy)**; not needed, not requested |

- Probe log: `data/processed/m21_source_probes.json`. No entry was added to `data/raw/fetch_failures.jsonl`.
- New raw files: 133, 153,258,542 bytes in total, all in `m21_raw_cache.tar` and listed in
  `data/raw/MANIFEST_m21_entries.json`. Free disk space before downloads: 39 GB. No file above 300 MB.
- Cache parts extracted for this step: part 1 (M0-M6: AlphaFold models, HPO, HGNC, UniProt entries) and part 2
  (M7-M13: PDBe-KB interface files, M12 ClinVar records). Part 3 was not extracted.
- Environments: `amcsc` unchanged; new environment `m21-stab` (`requirements_m21.txt`).

## 4. Results

### 4.1 Predictors and benchmark (S9)
- ThermoMPNN wrapper: the vectorised evaluation equals the repository's own forward pass (40 substitutions of PDB
  1A0F, largest absolute difference 9.5e-7 kcal/mol). A second run on the hub models reproduced all 438 values of
  the first run exactly (4 decimals). EvoEF2 repeated on one model gave identical values.
- All 448 input rows (35 AlphaFold model files) received a value from both predictors; all 669 S669 substitutions
  mapped to the RCSB structures with a matching wild-type residue.

| Predictor | n (proteins) | Pearson r (Fisher 95%; protein bootstrap 95%) | Spearman rho (Fisher 95%) | RMSE | Correct sign | Valid for the primary test |
|---|---|---|---|---|---|---|
| ThermoMPNN | 669 (94) | 0.428 (0.364 to 0.488; 0.276 to 0.572) | 0.485 (0.425 to 0.541) | 1.52 kcal/mol | 0.757 | yes |
| EvoEF2, README protocol | 669 (94) | -0.024 (-0.100 to 0.052; -0.123 to 0.098) | 0.148 (0.073 to 0.222) | not applicable | 0.645 | **no** |

- 74.8% of the non-zero measured S669 values are destabilising, so a predictor that always says "destabilising" has a sign
  agreement of 0.748.
- **[CAVEAT]** EvoEF2 as run here (chain extracted from the deposited entry, `RepairStructure`, `BuildMutant`,
  difference of total energies) does **not** reproduce measured ddG on S669. Its values are kept in the tables, but
  every EvoEF2 contrast (S4, S7) is uninformative about stability. On the AlphaFold models its values reach 162
  energy units (repulsion terms), far outside the range of measured ddG.
- Agreement of the two predictors over the 438 units: Spearman rho 0.234 (0.143 to 0.320); RYR1 0.528, PIEZO2 0.480,
  MYH3 0.355, TNNI2 -0.119 (8 units), **FBN2 -0.501** (89 units).

### 4.2 Labels
| Gene | loss-type alleles (units; units with pLDDT >= 70) | gain or dominant-negative alleles (units; pLDDT >= 70) | unlabelled alleles |
|---|---|---|---|
| MYH3 | 4 (4; 3) | 16 (16; 14) | 23 |
| PIEZO2 | 3 (3; 3) | 13 (13; 11) | 10 |
| RYR1 | 13 (13; 12) | 53 (52; 52) | 214 |
| FBN2 | 0 | 73 (73; 70) | 17 |
| TNNI2 | 0 | 7 (6; 1) | 2 |

No unit carries conflicting labels. 266 of the 448 alleles (59%) are unlabelled; they are not "no mechanism".

### 4.3 PRIMARY TEST
- n = 95 unique residue substitutions in three informative strata: 18 loss-type and 77 gain or dominant-negative
  (MYH3 3 / 14, PIEZO2 3 / 11, RYR1 12 / 52). FBN2 and TNNI2 have no loss-type allele and do not enter.
- Within-protein difference in mean ThermoMPNN ddG, loss-type minus gain or dominant-negative:
  **beta = +0.771 kcal/mol, 95% interval +0.310 to +1.233 (HC3)**; pooled means 1.61 and 0.83 kcal/mol;
  **one-sided stratified permutation p = 0.00072** (100,000 permutations); van Elteren one-sided p = 0.0010.
- **Outcome under the pre-stated rule: supported** (raw p < 0.05, pre-stated direction). The p-value is raw; the
  lead applies Benjamini-Hochberg over the Tier 3 family.
- Verification: statsmodels OLS with HC3 gives the same estimate and interval (0.77135; 0.31011 to 1.23259); an
  independent permutation with explicit loops and another random stream (20,000 permutations) gives p = 0.00105.
- **[CAVEAT] The estimate is carried by one protein, RYR1, and by the one label that does not come from M7 or M12.**
  Per protein (S5): RYR1 +1.064 kcal/mol (12 vs 52; one-sided Mann-Whitney p = 0.0002), PIEZO2 +0.456 (3 vs 11;
  p = 0.23), MYH3 -0.083 (3 vs 14; p = 0.66). With labels from M7 and M12 only (S1, RYR1 excluded) the difference
  is +0.180 kcal/mol (-0.671 to +1.031), p = 0.35, n = 6 vs 25: **not supported, and with 6 loss-type units hardly
  informative.** What the data show is therefore: *in RYR1, substitutions submitted only under the recessive
  minicore myopathy are predicted to be about 1 kcal/mol more destabilising than substitutions submitted only under
  malignant hyperthermia susceptibility; in MYH3 and PIEZO2 the comparison has 3 loss-type units each and shows
  nothing.* It is not evidence about the scoliosis-relevant hub MYH3.

### 4.4 Secondary analyses (uncorrected p-values, labelled secondary; none decides the outcome)

| Analysis | n loss / gain-DN (strata) | beta (95% interval) | p |
|---|---|---|---|
| PRIMARY, ThermoMPNN, pLDDT >= 70 | 18 / 77 (MYH3, PIEZO2, RYR1) | +0.771 (+0.310 to +1.233) kcal/mol | 0.00072, one-sided permutation |
| S1 labels from M7 and M12 only (no RYR1) | 6 / 25 (MYH3, PIEZO2) | +0.180 (-0.671 to +1.031) | 0.35 |
| S2 without PIEZO2 | 15 / 66 (MYH3, RYR1) | +0.832 (+0.343 to +1.321) | 0.0005 |
| S3a no pLDDT filter | 20 / 81 | +0.670 (+0.213 to +1.127) | 0.0023 |
| S3b pLDDT >= 90 | 10 / 48 (PIEZO2, RYR1) | +1.188 (+0.527 to +1.849) | 0.0002 |
| S4 EvoEF2 (predictor not valid on S669) | 18 / 77 | +7.9 (-7.9 to +23.8) EvoEF2 units | 0.10 |
| S6a adjusted for RSA, pLDDT, AlphaMissense | 18 / 77 | +0.682 (+0.234 to +1.129) kcal/mol | 0.0032, two-sided t |
| S6b response = RSA | 18 / 77 | -0.037 (-0.129 to +0.055) | 0.50, two-sided |
| S6c response = AlphaMissense score | 18 / 77 | -0.014 (-0.103 to +0.076) | 0.71, two-sided |
| E1 post hoc: fragment model as stratum | 8 / 40 (3 models) | not assessable (below 10 per class) | - |
| E2 post hoc: RYR1 alone, adjusted as S6a | 12 / 52 | +0.877 (+0.308 to +1.447) kcal/mol | 0.0031, two-sided t |
| E3 post hoc: RYR1 alone, response = RSA | 12 / 52 | -0.123 (-0.218 to -0.028) | 0.045, two-sided permutation |

- The sensitivity runs S2, S3a, S3b all contain RYR1 and agree with the primary; they are not independent support.
- Across the three proteins the classes do not differ in burial or AlphaMissense score (S6b, S6c), and adjusting for
  both leaves the estimate at +0.68 kcal/mol. Inside RYR1 the loss-type residues are more buried (E3, post hoc,
  nominal), which is part of what a stability predictor reads; the RYR1 difference remains after adjustment (E2).
- AlphaMissense does not separate the classes (all are pathogenic alleles; mean score 0.86 to 0.89 in RYR1).
- **S7, M12 entity classes used directly.** MYH3 vertebral-fusion vs distal-arthrogryposis units (pLDDT >= 70):
  ClinVar alleles 6 vs 9, +0.08 kcal/mol (-0.87 to +1.03), two-sided p = 0.87; with the UniProt-only alleles 6 vs
  16, +0.07 (-0.56 to +0.70), p = 0.86. PIEZO2 recessive vs dominant entities: 3 vs 11 (3 vs 12 with UniProt-only):
  **not assessable** (minimum 5).
- **S8, description (ThermoMPNN, all units).** Median ddG: MYH3 0.88, PIEZO2 0.81, RYR1 0.75, FBN2 0.78, TNNI2 0.41
  kcal/mol; share with ddG >= 1 kcal/mol: MYH3 0.44, PIEZO2 0.42, RYR1 0.38, FBN2 0.39, TNNI2 0.13 (1 of 8). Buried
  residues (M11 core class) have higher medians than surface residues in every protein with both (MYH3 1.24 vs 0.84,
  PIEZO2 1.01 vs 0.63, RYR1 1.10 vs 0.45, FBN2 0.98 vs 0.19). So fewer than half of these pathogenic substitutions
  are predicted to destabilise the monomer fold by 1 kcal/mol or more.
- **FBN2 cysteines.** 72 of 89 FBN2 units remove or create a cysteine. ThermoMPNN gives them a median of 0.76
  kcal/mol (first quartile -0.57: a quarter are predicted *stabilising*), EvoEF2 a median of 27.8 units against 7.2
  for the other 17. The two predictors disagree in sign of rank (rho -0.50): ThermoMPNN does not represent the loss
  of a disulfide bond. **ThermoMPNN ddG is not usable as a severity measure for FBN2**, as stated in advance (1.5).

### 4.5 Interface (reused from M11) and PDB entries behind it
- PIEZO2: PDB 9vee and 9vef (cryo-EM, human PIEZO2 with MDFIC2 / MDFIC, released 2026-04-08; no publication listed
  by PDBe); 5 of 26 PIEZO2 units lie in an interface (homomeric), median ThermoMPNN ddG 0.00 kcal/mol.
- TNNI2: PDB 2mkp (solution NMR, N domain of cardiac troponin C with the switch fragment of fast skeletal troponin
  I; PMID 24333682); no TNNI2 variant lies in that interface.
- MYH3, RYR1, FBN2: **not assessed** (no experimental complex of the human protein in PDBe-KB).

### 4.6 S10, blebbistatin pocket across human myosin II isoforms (research hypothesis only; no test)
- Structure: PDB 1YV3, Dictyostelium discoideum myosin II motor domain (762 residues) with MgADP-vanadate and
  blebbistatin (component BIT, 22 heavy atoms), X-ray, 2.0 angstrom; Allingham, Smith and Rayment 2005, Nat Struct Mol
  Biol (PMID 15750603, doi 10.1038/nsmb908). Title, ligand and organism verified through the PDBe API and the
  mmCIF file.
- Pocket (heavy atom within 4.5 angstrom of the ligand): **19 residues** - R238, F239, G240, Y261, L262, L263, E264,
  I455, S456, F466, E467, C470, I471, T474, V630, Y634, Q637, L638, L641 (numbering of 1YV3 = UniProt P08799). An
  independent recomputation with the Biopython structure parser gives the same list (gate test).
- All 19 positions align in all 14 human isoforms; 14 of the 19 are identical in all 14.
- **MYH3 pocket residues are identical (19 of 19) to MYH1, MYH2, MYH4, MYH8 and MYH13** (identity to MYH3 over the
  aligned motor domain 0.84 to 0.88).
- MYH3 differs at **2 of 19** positions from MYH6, MYH7 and MYH7B (MYH3 L474 -> F; MYH3 F652 -> H) and from MYH15
  (A464 -> T; F652 -> H), and at **3 of 19** from MYH9, MYH10, MYH11 and MYH14 (L474 -> F; F652 -> Y; N655 -> Q or S).
- The grouping of the 14 genes into "sarcomeric" and "smooth or non-muscle" in the tables follows general gene
  nomenclature; it was not retrieved from a source and is used only as a display label.
- Reading: at the level of pocket residues a blebbistatin-class compound has no handle to distinguish MYH3 from
  MYH1, MYH2, MYH4, MYH8 or MYH13, while two pocket positions separate this group from MYH6 / MYH7 (the genes of the
  cardiac heavy chains). This is a sequence comparison on a Dictyostelium complex: it predicts nothing about affinity,
  says nothing about para-aminoblebbistatin specifically, and is not treatment guidance.

## 5. Caveats
- **[CAVEAT]** "Supported" in 4.3 is the outcome of the pre-stated rule. It rests on RYR1 (12 vs 52 units), whose
  gain-of-function label was added in M21 from one abstract-level statement; with M7 and M12 labels alone the test
  is not supported (S1). Whoever cites the primary result must cite this with it.
- **[CAVEAT]** Labels are entity-level proxies: the inheritance of the disease entity under which a submitter filed
  the allele. An RYR1 allele filed only under malignant hyperthermia may also cause recessive myopathy that nobody
  submitted; 214 of 280 RYR1 alleles are unlabelled: 121 have no OMIM entity with an inheritance
  annotation, 89 were filed under entities of both inheritance modes, 4 under King-Denborough syndrome only.
- **[CAVEAT]** ClinVar classification of malignant-hyperthermia alleles follows expert-panel criteria that rely on
  functional assays and hot-spot regions; recessive myopathy alleles are classified on other evidence. The classes
  can differ in residue type and region for reasons of ascertainment (15 of 52 gain units replace an arginine).
- **[CAVEAT]** ThermoMPNN is validated here only on small soluble proteins (S669: r 0.43). RYR1 is a 5,038-residue
  tetrameric channel modelled as overlapping monomer fragments; a predicted ddG of a fragment is not a measured
  stability change of the channel.
- **[CAVEAT]** A lower predicted ddG for the gain class does not show that those alleles are stable; it is
  consistent with, and does not prove, an action through regulation or interfaces rather than through loss of fold.
- **[CAVEAT]** EvoEF2 failed the benchmark in the protocol used; no second valid predictor confirms the result.
- The scoliosis annotation is not used in this step. No intersection vs AMC-only contrast is made, so the M0
  covariates do not apply and the note on unannotated AMC-only genes is not triggered.

## 6. Outputs and gate
- `results/m21/` (18 files): `m21_primary_test.json`, `mechanism_contrasts.csv` (primary, S1-S4, S6),
  `posthoc_contrasts.csv` (E1-E3), `per_protein_contrasts.csv` (S5), `entity_class_contrasts.csv` (S7),
  `label_counts.csv`, `ddg_descriptive.csv` (S8), `predictor_agreement.csv`, `benchmark_s669.csv`,
  `benchmark_s669_predictions.csv` (S9), `interface_structures.csv`, `pocket_residues_1YV3.csv`,
  `pocket_conservation_by_isoform.csv`, `pocket_conservation_long.csv`, `pocket_conservation_summary.csv` (S10),
  `variant_stability.csv`, `unit_table.csv`, `m21_sources.json`.
- `data/processed/`: **`m21_variant_stability.parquet`** (reusable for M22; 458 rows = 448 ClinVar alleles + 10
  UniProt-only alleles; columns gene, hgnc_id, uniprot_acc, uniprot_position, ref, alt, protein_change, unit_id,
  clinvar_variation_id, in_clinvar_plp_m3, model_id, fragment, model_file, resseq, ddg_thermompnn, ddg_evoef2 and
  their status, plddt, sasa, rsa, core, interface, interface_partners, interface_status, location_class,
  am_pathogenicity, am_class, domain_class, cysteine_change, entity_inheritance, source_condition_ids,
  mechanism_label, mechanism_label_basis, unit_mechanism_label, entity_class_scheme, entity_class,
  entity_class_clinvar); `m21_thermompnn_ssm_MYH3.parquet` (ThermoMPNN ddG of all 19 substitutions at each of the
  1,940 MYH3 residues, for M22); predictor tables `m21_hub_prediction_input.csv`, `m21_hub_thermompnn.csv`,
  `m21_hub_evoef2.csv`, `m21_s669_thermompnn.csv`, `m21_s669_evoef2.csv`; `m21_source_probes.json`.
- **For M22:** use `ddg_thermompnn` (kcal/mol, positive = destabilising) only where `plddt` >= 70; do not use it
  for FBN2 cysteine substitutions; `ddg_evoef2` is not validated and should not be used as a stability value.
- New code: `src/amc_sc/stabpred.py` (predictor wrappers), `src/amc_sc/m21_predict.py` (predictor runs),
  `src/amc_sc/stabstats.py`, `src/amc_sc/pocket.py`, `src/amc_sc/m21.py` (runner), `tests/test_m21.py`.
  No existing file was changed except `data/raw/MANIFEST.json` (133 entries added through the fetch adapter;
  delivered as `data/raw/MANIFEST_m21_entries.json`).
- `amc_sc.m21.run()` (about 8 s) uses no network (tested with every `requests` entry point disabled) and
  regenerates the 18 result files and the reusable table byte for byte from the stored predictor tables.
  Regenerating the predictor tables needs `m21-stab` (ThermoMPNN, about 3 minutes) and the EvoEF2 executable
  (about 4 minutes, 4 threads).
- Gate: `python scripts/gate.py m21` -> 28 tests, 0 failures, 0 errors, 0 skipped, gate passed = True (record in
  `results/gates/m21.json`). Tests cover: PDB cleaning, the index map of the ThermoMPNN parser and EvoEF2 output
  parsing on SYNTHETIC inputs; fixed-effects OLS and HC3 interval against statsmodels; the stratified permutation
  against complete enumeration; van Elteren against the Wilcoxon test; calibration under SYNTHETIC random labels
  and detection of a planted SYNTHETIC shift; minimum-count rule; benchmark metrics against scipy; label truth
  table; brute-force recomputation of all 448 allele labels from the M7 and M12 tables; reference residue of every
  input row in its AlphaFold model; coverage of the predictor tables; agreement of the MYH3 saturation matrix with
  the allele table; invariants and schema of the reusable table; recomputation of the primary estimate, interval
  and permutation p with independent code; schemas and logic of all contrast tables; outcome rule of the primary
  record and presence of the design time stamp; benchmark table; pocket extraction on SYNTHETIC atoms and against
  an independent Biopython implementation; conservation tables against the UniProt sequences; interface table;
  manifest hashes of all new raw files; offline byte-for-byte reproducibility. No test asserts an empirical outcome.
