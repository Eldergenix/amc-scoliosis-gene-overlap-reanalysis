# CHANGELOG_m5 — Track M5: sign-aware, time-windowed causal drug repurposing

Tags: **[DECISION]** a choice made; **[CAVEAT]** a limitation on interpretation; **[FAILURE]** something that did
not run or a source that was unreachable; **[TARGET]** a pre-stated empirical target with its outcome.

All outputs of this track are **computational hypotheses for research. They are not treatment recommendations.**

## 0. Rules fixed before any data content was inspected (pre-registration, 2026-11-29)

Only host reachability, file headers / column names and the Table 1 category names had been seen when this
section was written. The machine-readable copy is `results/m5/m5_preregistration.json` (written by the runner from
constants in `src/amc_sc/causal.py`).

### 0.1 Signed directed graph
- **[DECISION]** Sources: OmniPath `interactions` (datasets `omnipath`,`dorothea`; DoRothEA confidence levels as
  served by default, A and B; academic licence; with `sources`, `references`) and SIGNOR (all human relations,
  `getData.php?organism=9606`).
- **[DECISION]** Nodes are proteins only, mapped UniProt accession -> HGNC ID with the `uniprot_ids` column of the
  project's HGNC release (2026-11-20). Complexes, protein families, small molecules, miRNAs, phenotypes, stimuli
  and accessions without an HGNC record are dropped and counted. No complex or family expansion.
- **[DECISION]** OmniPath sign rule: an edge must have `is_directed`. sign = +1 if `is_stimulation` and not
  `is_inhibition`; -1 if `is_inhibition` and not `is_stimulation`; if both flags are set, OmniPath's own majority
  vote over its resources is used (`consensus_stimulation` xor `consensus_inhibition`), and if that is also tied
  the edge is dropped as *conflicting*; if neither flag is set the edge is dropped as *unsigned*.
- **[DECISION]** SIGNOR sign rule: EFFECT beginning `up-regulates` -> +1, `down-regulates` -> -1; `form complex`
  and `unknown` are dropped as unsigned. Rows of one ordered pair are combined by majority of rows; a tie is
  dropped as conflicting.
- **[DECISION]** Merge: one edge per ordered HGNC pair. If both databases give a sign and the signs differ the edge
  is dropped as a *cross-database conflict*. Self-loops are removed. Every drop category is counted in
  `graph_summary.json`.
- **[DECISION]** Two literature-curated edges (TNNI2 -> HIF3A, +1; HIF3A -> VEGFA, -1; Zhu et al. 2014) are kept
  in a separate, flagged layer (`source_type = literature_curated`). The **primary** graph is database-only; the
  **augmented** graph (database + the two curated edges) is used only where stated.

### 0.2 Mechanism polarity m_g (441 AMC genes: 229 intersection + 212 AMC-only)
- **[DECISION]** ClinVar evidence (GRCh38 VCF, field `MC`): variants whose `GENEINFO` names exactly one gene,
  `CLNSIG` in {Pathogenic, Likely_pathogenic, Pathogenic/Likely_pathogenic}, review status of at least one star
  (criteria provided / expert panel / practice guideline). Truncating = `MC` contains nonsense, frameshift_variant,
  splice_donor_variant or splice_acceptor_variant. **Loss of function is supported when n_PLP >= 10 and the
  truncating share >= 0.50.** ClinVar can only support loss of function: a low truncating share is *not* taken as
  gain of function (missense variants can be loss of function).
- **[DECISION]** Curated-database evidence: Gene2Phenotype (all panels), records with confidence definitive, strong
  or moderate; `molecular mechanism` = loss of function -> LoF evidence, gain of function -> GoF evidence, dominant
  negative -> DN evidence; `undetermined` and `undetermined non-loss-of-function` give no evidence. Joined on HGNC ID.
- **[DECISION]** Literature-curated evidence is added (never overriding) only for the blueprint cases: CHRNG
  (loss of function; Latypova et al. 2021 and its reference), MYH3 (Whittle et al. 2020), TNNI2 (Zhu et al. 2014),
  each only if the retrieved text states the mechanism.
- **[DECISION]** Combination: GoF evidence only -> +1; LoF evidence only -> -1; (LoF and GoF) or any DN evidence
  -> `mixed`; no evidence -> `unknown`. Gene-level calls pool all diseases of a gene (not AMC-specific).
- **[DECISION]** Allele classes. A drug-gene pair is evaluated once per *documented* allele class of the gene:
  LoF (m = -1) and/or GoF (m = +1); a gene with DN evidence only gets the single class `mixed_unresolved`; an
  unannotated gene gets `unknown`.

### 0.3 Expression windows
- **[DECISION]** Developmental resource: the Evo-Devo human organ series (Cardoso-Moreira et al. 2019, E-MTAB-6814)
  as processed by Expression Atlas (TPM; brain, cerebellum, heart, kidney, liver, ovary, testis; 4 weeks post
  conception to adulthood). `sustained` = median TPM >= 1 in at least one postnatal stage of at least one organ.
  This resource contains no skeletal muscle, bone or cartilage, so it can document postnatal expression but can
  never establish `prenatal only`.
- **[DECISION]** `prenatal only until week N` is assigned only from a retrieved publication that states the
  developmental switch for the disease-relevant tissue (CHRNG: gamma -> epsilon subunit switch, week 33, as stated
  by Latypova et al. 2021). A literature switch in the disease-relevant tissue takes precedence over Evo-Devo; the
  Evo-Devo values stay in the table. Everything else is `unknown`. Adult GTEx is not used.

### 0.4 Drug-target actions
- **[DECISION]** Source: ChEMBL web services (`mechanism`, `target`, `molecule`, `drug_warning`). Targets are
  expanded to their human protein components (UniProt -> HGNC); complex-level and family-level mechanisms are
  propagated to every component and flagged with the ChEMBL target type.
- **[DECISION]** Direction map (ChEMBL `action_type` as given):
  +1 = AGONIST, PARTIAL AGONIST, ACTIVATOR, OPENER, POSITIVE ALLOSTERIC MODULATOR, POSITIVE MODULATOR;
  -1 = ANTAGONIST, INHIBITOR, BLOCKER, NEGATIVE ALLOSTERIC MODULATOR, NEGATIVE MODULATOR, INVERSE AGONIST,
  ALLOSTERIC ANTAGONIST, ANTISENSE INHIBITOR, RNAI INHIBITOR, DEGRADER, SEQUESTERING AGENT, DISRUPTING AGENT;
  everything else (MODULATOR, BINDING AGENT, STABILISER, CROSS-LINKING AGENT, RELEASING AGENT, SUBSTRATE,
  EXOGENOUS PROTEIN / GENE, missing, ...) = `undirected`. A drug-gene pair with both +1 and -1 mechanisms is
  `conflicting` and treated as undirected. Undirected pairs are never SAFE.
- **[DECISION]** LINCS L1000 signatures are not used.
- **[DECISION]** Literature-curated drug rows (flagged `source_type = literature_curated`, excluded from every
  database-derived count): para-aminoblebbistatin, myosin II ATPase inhibitor, tau = -1 on MYH3 (Whittle et al.
  2020). HIF-pathway modulators for the TNNI2 axis are the HIF-prolyl-hydroxylase inhibitors found in ChEMBL
  (INHIBITOR of EGLN1/EGLN2/EGLN3; database rows); the *link* of these drugs to TNNI2 is literature-curated.

### 0.5 Filters (applied before scoring)
- **[DECISION]** Sign filter per (drug, gene, allele class): tau undirected -> NEEDS_MANUAL_REVIEW; class m
  undefined (`mixed_unresolved`, `unknown`) -> NEEDS_MANUAL_REVIEW; sign(tau) = sign(m) -> REJECTED;
  sign(tau) = -sign(m) -> SAFE when the gene-level call is definite, NEEDS_MANUAL_REVIEW when the gene is `mixed`.
- **[DECISION]** Time-window filter per dosing window in {prenatal, postnatal}: a target that is `prenatal only
  until week N` rejects the postnatal window; the surviving row is labelled `Prenatal <W N`.
- **[DECISION]** Pregnancy / teratogenicity: only ChEMBL `drug_warning` records of class teratogenicity are
  reported; absence of a record is reported as `not assessed`, never as safe.

### 0.6 Reversal score
- **[DECISION]** A[u, v] = sign of edge u -> v. Perturbations are propagated downstream:
  K = sum_{k=1..3} beta^k (A^T)^k, so (K v)[x] is the signed effect on x of perturbing its (up to third-order)
  upstream regulators. **beta = 0.5 / rho(|A|)**, rho(|A|) = spectral radius of the unsigned adjacency of the
  primary graph (the infinite Katz series would converge at this beta; the same beta is used on the augmented
  graph). Score = -cos(K v_d, K v_dis). If either propagated vector is zero (no outgoing signed edges within three
  steps) the score is **undefined (NaN)**; an undefined score does not meet a "> 0" target.
- **[DECISION]** v_d = tau over all directed target genes of the drug (undirected and conflicting = 0).
  Subtypes: (i) *category subtype* = Table 1 category x allele class (for example `Membrane Receptor/Ion Channel|LoF`
  = hypotonic / neuromuscular-junction loss; `Structural|GoF` = hypercontractile sarcomere gain; AMC-only genes
  form `AMC-only|LoF` and `AMC-only|GoF`), v_dis = m_g on the genes of that category with a **definite** call;
  (ii) *gene subtype* = one gene and one allele class, v_dis = m e_g. `reversal_score` is the category score,
  `reversal_score_gene` the gene score; ranks are within category subtype.
- **[DECISION]** Sensitivity (reported, never used for targets): K0 = I + K (k = 0..3), which keeps the perturbed
  node itself and is defined for sink nodes.
- **[DECISION]** Separation check: AUROC of the score for SAFE versus sign-REJECTED pairs, (a) as defined, and
  (b) leave-target-out (the tested gene removed from v_d), because with the tested gene in v_d a one-target drug
  scores exactly +/-1 against the gene subtype by construction.

### 0.7 Targets (fixed here; never tuned toward)
- **[TARGET]** `curarizing_agents_rejected_CHRNG_CHRNA1_LoF`: every neuromuscular-blocking nicotinic antagonist
  retrieved is REJECTED for the LoF allele class of CHRNG and of CHRNA1 (also enforced by test).
- **[TARGET]** `myosin_inhibitor_positive_MYH3_GoF`: para-aminoblebbistatin has reversal score > 0 for the gene
  subtype MYH3 GoF on the primary (database-only) graph, K with k = 1..3.
- **[TARGET]** `hif_modulator_positive_TNNI2_GoF`: at least one ChEMBL HIF-prolyl-hydroxylase inhibitor has
  reversal score > 0 for the gene subtype TNNI2 GoF on the augmented graph (the database-only result is reported
  next to it).

## 1. Data sources (all cached under data/raw/external/, SHA-256 in data/raw/MANIFEST.json)

| Source | Version / date | Retrieved (UTC) | Notes |
|---|---|---|---|
| OmniPath `interactions`, datasets omnipath + dorothea (levels A, B), academic licence | omnipath-server 0.1.5 | 2026-11-29 04:02 | 101,456 rows |
| SIGNOR, all human relations (`getData.php?organism=9606`) | no version string served; dated by retrieval | 2026-11-29 04:31 | 43,824 rows |
| Gene2Phenotype, all panels (`/api/panel/all/download/`) | dated by retrieval | 2026-11-29 04:44 | 3,860 records |
| ClinVar GRCh38 VCF (`clinvar.vcf.gz`) | fileDate 2026-11-22 | 2026-11-29 07:56 | 201,647,329 bytes read, 4,621,387 lines; 553,052 records of the 441 AMC genes kept |
| ChEMBL web services (`mechanism`, `target`, `molecule`, `drug_warning`, `molecule/search`) | ChEMBL_37, released 2026-05-01 | 2026-11-29 04:44-06:51 | 7,561 mechanisms, 1,518 targets, 2,304 warnings |
| Evo-Devo human organ series E-MTAB-6814, Expression Atlas TPM table (ftp.ebi.ac.uk) | Atlas processing, Ensembl 107 | 2026-11-29 08:01 | 89,757,820 bytes read, 58,736 lines; 441 gene rows kept |
| Europe PMC full text: PMC7645368 (Whittle 2020), PMC4207604 (Zhu 2014), PMC4502549 (Schiaffino 2015); Europe PMC records PMID 23487782 (Coste 2013), 16826520 (Hoffmann 2006) | - | 2026-11-29 | used only for verbatim quote checks |
| HGNC complete set (project input) | release 2026-11-20 | (M0) | UniProt -> HGNC mapping |

- **[DECISION]** Network hosts requested and granted for this track: `omnipathdb.org`, `signor.uniroma2.it`.
- **[DECISION]** New fetch helpers in `src/amc_sc/m5_fetch.py` (same manifest, same failure log, `fetch.py` untouched):
  `fetch_gz` stores a body gzip-compressed; `fetch_filtered` streams a large file, keeps only the lines needed and
  records the SHA-256 and byte count of the *complete* upstream body. Reason: the disk was nearly full while this
  track ran, and the ClinVar VCF (202 MB) and the Evo-Devo table (90 MB) are needed for 441 genes only. This is a
  departure from "every file goes through `fetch.fetch`": the raw ClinVar VCF and the raw Evo-Devo table are **not**
  in the cache, only their gene-filtered extracts (the upstream hashes are in the manifest).
- **[DECISION]** `fetch_filtered` is resumable (HTTP Range) and drops a connection that averages under 60 kB/s after
  6 s: throughput through the proxy varied between about 5 kB/s and 450 kB/s per connection during this run.
- **[DECISION]** No package was installed.

## 2. Failures and repairs

- **[FAILURE]** Open Targets connector: the first call (`get_open_targets_graphql_schema`) needed an approval that
  was not given within 10 minutes; the tool was not called and the call was not repeated. Drug-target actions
  therefore come from the ChEMBL web services only (Open Targets' mechanism-of-action table is derived from the
  same ChEMBL release table).
- **[FAILURE]** `https://www.ebi.ac.uk/chembl/api/data/action_type.json` returned HTTP 404 (no such endpoint; my
  error). The direction map of section 0.4 is the explicit list in `causal.py`.
- **[FAILURE]** `https://www.ebi.ac.uk/gxa/experiments-content/E-MTAB-6814/...tpms.tsv` returned HTTP 403 from the
  server; the same table was taken from the Expression Atlas FTP area on `ftp.ebi.ac.uk`.
- **[FAILURE -> fixed]** Four entries in `data/raw/fetch_failures.jsonl` for `www.ebi.ac.uk` say "blocked by proxy"
  or ProxyError. They were transient proxy errors on an allowlisted host (the same URLs succeeded later).
  `fetch._is_block` labels every ProxyError as a policy block; in addition my first helper tested for the substring
  "403" in the error text, which matched ChEMBL identifiers in the URL. `m5_fetch._is_policy_block` now requires
  "Tunnel connection failed: 403"; everything else is retried.
- **[FAILURE -> fixed]** Disk full (ENOSPC) during the first SIGNOR / G2P downloads. Not a data-source failure and
  not logged as one; all files were re-fetched after space was freed and verified (Content-Length equal to bytes
  received, gzip integrity of the stored file, kept-line count equal to the manifest).
- **[FAILURE -> fixed]** The first Evo-Devo extract had no column header (the header starts with `GeneID`, my line
  filter looked for `Gene ID`). The header is now taken from a separate 16 kB range request of the same file and
  checked against the 119 assay groups of the configuration file. The `filter` text of the manifest entry was
  corrected; the stored file is unchanged.
- **[FAILURE -> fixed]** My first mutation-test harness for the gate counted a crashed test run (import error) as a
  caught mutation. It was rebuilt: a mutation counts only if pytest exits with code 1 and the intended test is
  named as failed, and an unmutated copy must pass. Result: 9 of 9 mutations caught (deleted curarizing rejection,
  curarizing agent placed in the candidate table, no nicotinic antagonist in the drug table, CHRNG window changed,
  CHRNG postnatal dosing allowed, tau flipped on a SAFE row, curated row relabelled, source blanked, duplicated row).
- **[CAVEAT]** `scripts/gate.py` records an empty `git_commit`: the unpacked bundle has no `.git` directory.

## 3. Signed directed graph (results/m5/signed_graph_edges.parquet, graph_summary.json)

- OmniPath: 101,456 rows -> 26,567 signed directed gene pairs. Dropped: 52,936 rows with a complex or other
  non-protein endpoint, 368 with a UniProt accession without HGNC record, 20,337 unsigned, 242 conflicting (both
  flags set and no consensus), 42 ties after collapsing accessions to genes. 1,694 rows had both flags and were
  resolved by OmniPath's consensus.
- SIGNOR: 43,824 rows -> 18,938 pairs. Dropped: 16,284 rows with a complex, family, chemical, phenotype or stimulus
  endpoint, 232 unmapped accessions, 976 unsigned, 103 pairs with tied opposite signs.
- Merge: 30,900 ordered pairs in the union, 14,605 in both databases; 323 dropped for a sign disagreement between
  the databases, 266 self-loops removed. **30,311 edges (21,918 activating, 8,393 inhibiting), 7,700 nodes.**
- rho(|A|) = 20.7588 (power iteration, 37 iterations; agrees with ARPACK to 1e-6), **beta = 0.5 / rho = 0.024086**.
- **[CAVEAT]** 50,677 of the 52,936 OmniPath rows dropped for a complex / non-protein endpoint list SIGNOR as a
  resource (51,279 have a complex as source; the rows I sampled were ubiquitin - E2 enzyme combinations). Dropping
  complexes also removes genuine complex-level regulation (for example receptor complexes).
- **[CAVEAT]** OmniPath already contains SIGNOR as one of its resources, so "in both databases" (14,605 pairs) is
  not independent confirmation.
- **[CAVEAT]** Coverage: 141 of the 229 intersection genes are nodes and only 89 have an outgoing edge (AMC genes:
  274 of 441 nodes, 170 with an outgoing edge). MYH3, TNNI2, CHRNG, CHRNA1, RYR1 and FBN2 have no outgoing signed
  edge: structural and channel proteins are sinks in signalling databases.
- The two literature-curated edges (TNNI2 -> HIF3A +1, HIF3A -> VEGFA -1; Zhu et al. 2014, PMID 25340332) were not
  already present in the database graph. The database graph does contain HIF3A -| HIF1A, HIF3A -| EPAS1,
  EGLN1/2/3 -| HIF1A and HIF1A -> VEGFA.

## 4. Mechanism polarity (results/m5/mechanism_annotations.csv)

- 441 AMC genes: **297 loss of function (-1), 11 gain of function (+1), 39 mixed, 94 unknown**. Intersection (229):
  164 / 10 / 23 / 32. Gain-of-function calls: ACTG1, AKT1, CACNA1E, CBL, FGFR2, HRAS, KCNH1, PTDSS1, TNNI2, TRPV4, IFIH1.
- ClinVar rule (n_PLP >= 10, truncating share >= 0.50): 275 genes supported; 325 genes have >= 10 P/LP records,
  44 have none. Gene2Phenotype: 369 usable records on AMC genes.
- **[DECISION] (after the pre-registration, before any filter result)** MYH3 is `mixed`: Whittle et al. 2020 state a
  hypercontractile, increased-tension effect of the dominant missense allele (recorded as the GoF class, with the
  note that the paper does not use the words "gain of function") and cite recessive loss-of-function / hypomorphic
  alleles; Gene2Phenotype and ClinVar also support loss of function.
- **[DECISION] (post hoc, declared)** One literature source was added beyond the three blueprint genes: PIEZO2 gain
  of function (Coste et al. 2013, PMID 23487782; quote checked against the Europe PMC record). Reason: Gene2Phenotype
  labels dominant PIEZO2 distal arthrogryposis "loss of function (inferred)", which contradicts the published
  functional result. PIEZO2 is therefore `mixed`. Before: -1. After: mixed.
- Every curated quote (12) is checked verbatim against the retrieved source text by the runner
  (`literature_quote_verification.csv`); the run aborts if a quote is not found.
- **[CAVEAT]** 3,645 of 3,860 Gene2Phenotype records carry mechanism support "inferred" (inferred by curators from
  variant consequence, not from functional evidence); 67 gene-level calls rest on inferred G2P records alone.
- **[CAVEAT]** ClinVar P/LP sets are enriched for truncating variants by ascertainment (missense variants are more
  often of uncertain significance). ClinVar support for loss of function is not evidence against an additional
  gain-of-function or dominant-negative mechanism. Known example not captured by the sources used: RYR1 is called
  -1 (G2P recessive myopathy + ClinVar), although malignant-hyperthermia alleles are generally described as
  gain of function - no source for that was retrieved here, so it is not in the table.
- **[CAVEAT]** Calls pool all diseases of a gene and are **not AMC-specific**. SCN4A and RET became `mixed` only
  because ClinVar added loss-of-function support to a G2P gain-of-function record; without ClinVar they would have
  been +1 and sodium-channel blockers / RET inhibitors would have been labelled SAFE.

## 5. Expression windows (results/m5/expression_windows.csv)

- CHRNG: `prenatal_only`, week 33 (Latypova et al. 2021, quote verified). MYH3, MYH8: new class
  `developmental_perinatal` (Schiaffino et al. 2015: developmental myosins "disappear shortly after birth" but
  persist in specialised muscles) - **[DECISION]** added after reading the source, because the paper gives no
  gestational week; postnatal dosing is not rejected for this class, the row is labelled.
- Evo-Devo: 428 genes `sustained`, 10 `unknown` (CHAT, CHRND, GLRA1, HOXA13, MYH2, MYOD1, RMRP, SHOX, TREX1, RNASEH2A).
- **[CAVEAT] The Evo-Devo criterion is saturated**: 428 of 441 genes reach 1 TPM postnatally in at least one of
  seven organs, none of which is skeletal muscle, bone or cartilage (prenatal samples cover 4-19 weeks post
  conception only). `sustained` here means "a transcript is detectable postnatally somewhere", not sustained
  expression in the disease tissue (CHRNA1 is `sustained` on 3 TPM in testis). The only effective time-window
  restriction in this track is the literature-documented CHRNG switch. The Human Developmental Cell Atlas and
  BrainSpan were not used.
- For CHRNG the Evo-Devo values agree in direction with the literature (prenatal maximum 9 TPM, postnatal maximum
  0.4 TPM), in organs that are not the relevant tissue.

## 6. Drug-target actions (results/m5/drug_target_actions.parquet)

- ChEMBL_37: 7,561 mechanism rows, 577 without a target, 1,518 targets (307 non-human), 5,730 rows mapped to a
  human gene -> **11,833 database drug-gene pairs** (4,109 drugs, 1,529 genes): 8,281 inhibiting, 2,482 activating,
  1,069 undirected, 1 conflicting. 785 pairs (410 drugs) hit 73 AMC genes.
- 1 literature-curated pair (para-aminoblebbistatin -| MYH3). The compound was not found in ChEMBL by name search,
  so it has no ChEMBL ID and no clinical phase.
- LINCS L1000 was not used.
- **[FAILURE -> fixed] Depolarizing neuromuscular blockers passed the sign filter.** ChEMBL annotates suxamethonium
  as AGONIST and decamethonium as PARTIAL AGONIST of the muscle-type nicotinic receptor; with the pre-registered
  rule both were SAFE for loss of function of CHRNA1, CHRND, CHRNE and CHRNG (8 rows). Fix (`functional_override`):
  a +1 action on a muscle nicotinic receptor subunit is set to -1 when ChEMBL itself classifies the drug as a
  peripherally acting muscle relaxant (ATC M03A; suxamethonium M03AB01) or annotates the mechanism as
  "depolarizing" (decamethonium). After: all 12 pair rows of these two drugs are rejected or under review, none
  SAFE. The action type is kept as given. This was found by reading the SAFE rows, not by a target.
- **[CAVEAT]** The override covers one audited case. Other drugs whose net effect is opposite to the molecular
  action type (desensitising or down-regulating agonists, for example) are not detected.
- **[CAVEAT]** Complex- and family-level ChEMBL targets are propagated to every component gene (for example the
  five subunits of the muscle nicotinic receptor, 80 tubulin-binding agents on TUBA1A / TUBB2A / TUBB2B).

## 7. Filters (results/m5/rejected_pairs.csv, safe_repurposed_drugs.csv)

- 929 drug - gene - allele-class rows on 74 genes (411 drugs): **292 REJECTED by the sign filter (38 genes), 70 SAFE
  (11 genes), 567 needs manual review.** Database rows: 291 / 70 / 566; literature-curated rows: 1 rejected (MYH3
  loss-of-function class), 1 under review (MYH3 gain-of-function class).
- 14 time-window rejections: postnatal dosing against CHRNG for all 14 drugs with a CHRNG pair (all 14 are also
  sign-rejected, so the candidate table contains no CHRNG row).
- SAFE rows by gene: FGFR2 GoF 23, AKT1 GoF 16, GLRA1 LoF 6, GLRB LoF 6, KCNH1 GoF 5, CACNA1E GoF 4, GRIN1 LoF 3,
  ABCC8 LoF 2, TNNT3 LoF 2, TRPV4 GoF 2, HRAS GoF 1.
- The fast skeletal troponin activators (tirasemtiv, reldesemtiv) are REJECTED for TNNI2 gain of function and SAFE
  for TNNT3 loss of function: the filter separates two genes of one complex by mechanism.
- **[CAVEAT] SAFE is a sign statement only.** Volatile anaesthetics are SAFE for GLRA1 / GLRB loss of function
  because ChEMBL lists them as positive modulators of the glycine receptor. Nothing in this table considers
  indication, dose, tissue exposure, placental transfer, fetal safety or whether the gene's AMC-relevant alleles
  are the ones the call refers to.
- Pregnancy / teratogenicity: a ChEMBL teratogenicity warning exists for one drug in the table (trastuzumab
  emtansine, 3 rows, all under review); the other 634 rows are `not assessed`.

## 8. Reversal score

- Category score defined for 52 of 70 SAFE rows and 94 of 292 rejected rows (the others have a zero propagated
  vector).
- **[TARGET] `curarizing_agents_rejected_CHRNG_CHRNA1_LoF`: met.** 12 non-depolarizing blockers retrieved
  (atracurium, cisatracurium, doxacurium, gallamine, metocurine, mivacurium, pancuronium, pipecuronium,
  rapacuronium, rocuronium, tubocurarine, vecuronium); all rejected for CHRNG and CHRNA1 loss of function; none in
  the candidate table for these genes; the two depolarizing blockers are rejected as well.
- **[TARGET] `myosin_inhibitor_positive_MYH3_GoF`: unmet.** The score is undefined: MYH3 has no outgoing signed
  edge, so both propagated vectors are zero under K (k = 1..3). Sensitivity K0 (k = 0..3): +1.0, which is true by
  construction for a one-target drug with tau = -m and carries no information. Beta and the graph were not changed.
- **[TARGET] `hif_modulator_positive_TNNI2_GoF`: met in the letter, negligible in size.** On the augmented graph all
  5 ChEMBL HIF-prolyl-hydroxylase inhibitors score above 0: roxadustat, daprodustat, molidustat, vadadustat 0.0205,
  enarodustat 0.0261 (the HIF-2alpha inhibitor belzutifan: -0.0099). A cosine of 0.02 means the propagated vectors
  are almost orthogonal. On the database-only graph the score is undefined for all 5 (TNNI2 has no outgoing edge).
  The positive sign exists only because the two curated edges were added, so this is not an independent result.
- **[CAVEAT] The score does not validate the sign filter.** SAFE versus sign-rejected pairs: AUROC 0.996 at pair
  level; 0.985 on per-gene medians (7 SAFE genes vs 19 rejected). With the tested gene removed from the drug vector:
  0.986 (pairs), 0.958 (6 vs 12 genes). With every AMC gene removed from the drug vector (added post hoc): 0.990
  (pairs), 1.00 (6 vs 10 genes). I read this as following from construction rather than as confirmation: drugs act
  on paralogues and complex partners with the same sign as on the tested gene (AKT inhibitors on AKT2/3, FGFR
  inhibitors on FGFR4, channel blockers on the other subunits), these share downstream targets with the disease
  gene, and the disease vector carries the sign of m. The gene-level sample is small (6-7 SAFE genes). I have not
  shown that construction explains all of the separation.
- **[CAVEAT]** The ranking inside the candidate table is therefore unvalidated; no held-out drug-disease truth set
  was used.

## 9. Gate

- `PYTHONPATH=src python scripts/gate.py m5`: 27 tests, 0 failures, 0 errors, 0 skipped (about 14 s).
- **[CAVEAT]** Two assertions in `test_chrng_postnatal_dosing_rejected` run on an empty slice (no CHRNG row
  survives the sign filter); the pair-level part of that test is not vacuous (mutation-tested).
- **[CAVEAT]** `test_runner_is_deterministic` and `test_literature_quotes_verified` need the raw cache
  (`m5_raw_cache.tar.gz`) in place; without it they would try to download.

## 10. Integration notes

- `data/raw/MANIFEST.json` and `data/raw/fetch_failures.jsonl` in this track's bundle are the M1 files plus this
  track's entries. For merging with the other tracks, the entries added here are also written separately to
  `data/raw/MANIFEST_m5_entries.json` and `data/raw/fetch_failures_m5.jsonl`.
- New modules: `m5_fetch.py`, `causal.py`, `chembl.py`, `mechanism.py`, `drugs.py`, `m5.py`. No existing module,
  `tests/conftest.py`, `pyproject.toml` or `requirements.txt` was changed; no new dependency.
- `results/m5/all_pairs_scored.parquet` holds every pair row (including rejected ones) with all score variants;
  `blueprint_case_scores.csv` holds the MYH3 and TNNI2 cases on both graphs and both operators.
