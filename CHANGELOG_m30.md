# CHANGELOG_m30 - M30 Data-access package for controlled human exome cohorts (no data access, no test)

Step log of plan step M30 (plan M29-M36, Phase 1, track 'Data access'). Sections are written in the order in which the
work was done. Section 0 was written before any cohort record, study page, consent-group listing, access-route page or
documentation page was retrieved in this step.

## 0. Design (logged 2026-12-01T03:50:17Z, before any metadata was retrieved in this step)

State of knowledge when this section was written (disclosure):
- Read: the follow-up session's draft `DATA_ACCESS_REQUESTS.md` (artifact version 71123235) and its collaborator note
  `COLLABORATOR_OUTREACH.md` (version 58094780); `CHANGELOG_m26.md`, `src/amc_sc/burden.py`, `src/amc_sc/m26.py`, the
  M14 and M28 sections of `CHANGELOG_RESEARCH.md`. The draft says phs001410, phs001677, phs000693 and phs000711 were found
  in the dbGaP index through E-utilities on 2026-11-30, that GREGoR phs003047 was NOT found there, and that only phs001410
  had been read from a study page; consent groups, participant numbers and PIs were not recorded. Nothing has been
  retrieved in this step.
- This step requests, downloads and processes NO controlled-access data (rule R4; NIH NOT-OD-24-157 requires NIST SP
  800-171 compliant systems for controlled-access data, and this sandbox is not such a system). Nothing is submitted,
  registered, uploaded or sent; nobody is contacted (R3). Clinical content is research information only (R5).

Question (descriptive, no hypothesis test). Which controlled-access human cohorts with exome or genome sequence data could
replicate the M26 statistic (rare-variant burden for scoliosis in AMC genes versus matched genes), and what must the user,
a principal investigator and an institutional signing official do to apply? Deliverables: a verified cohort table, request
texts, a data-security note with questions for the institution, and an analysis pipeline tested on SYNTHETIC data only.

Primary test: NONE by design. `results/m30/m30_primary_test.json` carries outcome 'not assessable', reason 'no test by
design (data-access step)', p_value null. M30 is not a member of the third correction family (M31, M33, M34, M35).
Secondary analyses: none. Exploratory analyses: none.

### 0.1 Sources (public metadata only; each host probed once; every download through `amc_sc.fetch` with SHA-256)
S1. NCBI E-utilities, db=gap (`eutils.ncbi.nlm.nih.gov`): esearch and esummary for the five named accessions and for the
    search terms of 0.2.
S2. dbGaP public study metadata on the NCBI FTP site over HTTPS (`ftp.ncbi.nlm.nih.gov/dbgap/studies/<phs>/`): the
    study's GapExchange XML (consent groups, data-use limitations, participant counts, PI), if present.
S3. dbGaP study pages and any dbGaP JSON / FHIR API that answers (`www.ncbi.nlm.nih.gov`, `dbgap-api.ncbi.nlm.nih.gov`).
S4. Official pages of the access routes and rules: dbGaP authorized-access help (limits of the research use statement and
    non-technical summary; review steps), NIH notice NOT-OD-24-157 (`grants.nih.gov`), NIH security best practices for
    controlled-access data, NIST SP 800-171 (`csrc.nist.gov`), Kids First Data Resource Center, AnVIL.
S5. Genebass mask definitions: the Genebass paper (Karczewski et al. 2022, Cell Genomics, DOI 10.1016/j.xgen.2022.100168)
    through the full-text tool, and Genebass documentation pages if reachable.
`web_search` is used only to locate official URLs. A fact enters the cohort table only from an official page or API
response retrieved here, with its URL. A fact seen only in a search-result snippet of an official page is labelled
'search snippet only' and does not count as verified. Blocked hosts: request_network_access once; no mirrors; the hosts
`storage.googleapis.com` and `public-download-files.storage.googleapis.com` are not requested.

### 0.2 Cohort search and inclusion (fixed)
- Named candidates (always reported): phs001410, phs001677, phs000693, phs000711, phs003047 (GREGoR).
- Search: esearch db=gap with each of the terms `scoliosis`, `idiopathic scoliosis`, `kyphoscoliosis`,
  `arthrogryposis`, `distal arthrogryposis`, `contracture`, `contractures`, `clubfoot`, `talipes`, `Mendelian genomics`;
  retmax 500 per term; esummary for every study-level hit (phs accession).
- Inclusion of a found study in `cohorts.csv`: its title or description (as returned by S1-S3) names scoliosis,
  kyphoscoliosis, arthrogryposis, (congenital) contracture(s), clubfoot or talipes, OR it is a Mendelian-genomics centre
  study that the named draft cites; AND its record lists exome or genome sequencing. Every screened hit is listed with the
  reason for inclusion or exclusion in `results/m30/cohort_search_screen.csv`.
- Fields per cohort (`results/m30/cohorts.csv`): accession, latest version found, title, data types (WES / WGS / SNP
  array / other), number of participants (as stated, with the field it came from), consent groups (number, short code,
  full name / data-use limitation text), access route (dbGaP authorized access; Kids First portal / NIH cloud platform;
  AnVIL), PI(s), source URL per field, fields not verified and why, retrieval time, candidate status ('named in task' or
  'found by search'), fit to aims (0.3).

### 0.3 Aims of the request and consent-group fit rule (fixed)
- Aim 1 (replication of M26): within one cohort's sequence data, the per-gene signed burden z for scoliosis (cases versus
  controls), pLoF mask; AMC genes (441) versus genes of no Latypova list matched in 10 deciles of CDS length x 5 nested
  quintiles of LOEUF (gnomAD v2.1.1); van Elteren test, one-sided; calibrated by sample-label permutation (0.4).
- Aim 2 (shared versus AMC-only): the same statistic, intersection (229) versus AMC-only (212) genes, Firth logistic
  regression with and without the four M0 covariates; and each partition group versus matched genes. AMC-only genes are
  'not annotated with scoliosis in the Latypova catalogue', which is not 'no scoliosis'.
- Aim 3 (allelic series within hub genes): in MYH3, PIEZO2, RYR1, FBN2, TNNI2 (the M3 hub set) and any AMC gene with
  enough carriers, whether scoliosis status of carriers differs by variant class (pLoF versus missense) or by protein
  position / domain.
- Consent fit, per consent group and aim (a pre-check only; the Data Access Committee decides): 'fits' if the data-use code
  is GRU or HMB; 'fits' if DS-<disease> and the disease covers scoliosis (aims 1-3) or arthrogryposis / contractures
  (aim 3 only); 'does not fit' if DS-<disease> covers neither; 'not determinable' if the code is not stated. Modifiers
  (IRB, COL, PUB, NPU, GSO, MDS, RS, other) are listed as conditions next to the fit value. 'NRUP' or 'not released'
  groups: 'not available'.

### 0.4 Pipeline specification (fixed here; `src/amc_sc/m30_pipeline.py`; it reproduces M26 where the inputs allow)
Inputs, three modes: (G) gene-level burden results per mask (Ensembl gene ID, burden p, burden beta; e.g. SAIGE-GENE or
REGENIE output); (C) per-sample, per-gene qualifying-variant counts per mask plus a sample manifest (sample ID, scoliosis
status 1/0, optional stratum, optional covariates, optional further binary phenotypes); (V) a VEP-annotated VCF (CSQ field
with Gene, Consequence and LOFTEE `LoF` subfields) plus the manifest, reduced to mode C.
- Masks: those of M26 / Genebass: pLoF, missense|LC, synonymous (negative control). The consequence sets, LOFTEE
  confidence levels and allele-frequency ceiling are read from the Genebass paper in this step (metadata, not outcome) and
  written in section 1 before any pipeline code uses them.
- Per-gene statistic in modes C and V: carrier = at least one qualifying allele of the mask; two-sided Fisher exact test of
  the 2 x 2 table cases/controls x carrier/non-carrier; sign = sign of (case carrier fraction - control carrier fraction)
  (0 if equal); signed z = sign x Phi^-1(1 - p/2) with p clipped to [1e-300, 1 - 1e-16] as in M26
  (`amc_sc.burden.signed_z`, beta = the difference of carrier fractions). Secondary statistic: Firth logistic regression of
  case status on carrier status plus the manifest's covariates (`amc_sc.stats.firth_logistic`), penalized LRT p, sign of the
  log OR. In mode G: `signed_z(p_burden, beta_burden)` as in M26.
- Universe: genes with at least one carrier of the mask in the analysis set (modes C/V) or with a statistic (mode G), joined
  by Ensembl gene ID (unversioned) to gnomAD v2.1.1 CDS length and LOEUF (both non-missing). AMC genes = `in_A` (441);
  comparison genes = genes of no Latypova list; scoliosis-only genes excluded (sensitivity: kept in).
- Matching and test: `amc_sc.burden.nested_cells` 10 x 5 (log10 CDS, LOEUF; ties by Ensembl ID); `van_elteren`
  (one-sided, list genes higher); theta; stratified bootstrap 2,000, seed 42; within-cell gene-label permutation 10,000,
  seed 42; tail version (Mantel-Haenszel, one-sided p < 0.05); regression version (OLS, HC3) - all as M26.
- Calibration, fixed now because M26 showed that the nominal p of this test is not calibrated: (K1, modes C/V) sample-label
  permutation: scoliosis labels permuted across samples (within the manifest's strata if given), 1,000 permutations, seed
  42; per permutation the per-gene Fisher z and theta are recomputed on the same genes and cells; calibrated one-sided
  p = (1 + #(theta_perm >= theta_obs)) / 1,001. (K2, all modes) negative-control phenotypes: the identical test for each
  further binary phenotype of the manifest (or further gene-level result files in mode G); empirical p
  = (1 + #(theta_control >= theta_scoliosis)) / (K + 1) and centre-shifted p, with the definitions of M26.
  (K3) synonymous mask as negative-control mask.
- Minimums (M26 defaults): at least 5,000 universe genes, 200 AMC genes and 1,000 cases, else 'not assessable'. The
  pipeline also reports the detectable theta at 80% power. A future registered analysis may fix a different case minimum
  from a power calculation BEFORE data access; it is not changed here.
- Aim 2 contrast: Firth logistic regression of intersection membership on the signed z (per SD) within AMC genes, with the
  four M0 covariates through `amc_sc.m0.design` (z-scored log10 CDS, log10(1 + publication count), tau, LOEUF; complete
  cases) and without them; two-sided penalized LRT p; as M26 secondary 5.
- Aim 3 functions: per gene, carriers grouped by scoliosis status; Fisher exact test of variant class (pLoF versus missense)
  by group; two-sample Kolmogorov-Smirnov statistic of protein positions between groups with a label-permutation p (1,000
  permutations, seed 42); domain inside/outside Fisher test if a domain table is supplied. Minimum: 5 carriers in each
  group, else 'not assessable' for that gene.
- Guards: no GWAS effect signs are used anywhere; the pipeline refuses any input path naming GCST006902. It never writes
  into the repository's `results/` when run on cohort data (output directory is a required argument).
- Reference table built here from public data: `data/processed/m30_gene_reference.parquet` (gnomAD v2.1.1 genes: Ensembl
  ID, CDS length, LOEUF; Latypova partition and HGNC ID by Ensembl ID; M0 covariates for list genes), so that the pipeline
  needs no download inside the secure environment.
- Tests (`tests/test_m30.py`): SYNTHETIC fixtures only (labelled), brute-force checks of the Fisher z, the VCF reduction,
  equality of modes V -> C -> G, the calibration counting rule, guards, schemas of `results/m30/`, the 'not assessable'
  primary record, character limits of the request texts, and byte-identical re-runs of `amc_sc.m30.run()`. No test asserts
  an empirical outcome.

### 0.5 Request texts (fixed content; wording drafted later)
Research use statement and non-technical summary within the character limits stated on the official dbGaP page (read in
this step and recorded with URL in `results/m30/request_text_limits.csv`); aims 0.3; consent fit per cohort; data-security
section stating the NIST SP 800-171 requirement and listing QUESTIONS for the user's institution (no platform is called
compliant unless an official page says so, cited). `DATA_ACCESS_PACKAGE.md`: who does what, in order, with review steps
as stated on official pages.

Rules restated: no chondrocyte or osteoblast specificity score is used (R2). Nothing is tuned toward an outcome (there is no
outcome). Seed 42.

## 1. Operational screening rule (logged 2026-12-01T04:16:52Z, after the search results were cached, before screening)

Disclosure: when this section was written, the study-level records of the FIRST page (500 ids) of every search term had
been printed once (accession, title, platforms, matching terms; 88 studies), and the five named studies had been parsed.
There is no outcome in this step; the rule below only makes 0.2 executable.
- Phenotype criterion (0.2): one of the regular expressions `scolio`, `kyphoscolio`, `arthrogryp`, `contracture`,
  `clubfoot`, `talipes`, `pterygium`, `Freeman.?Sheldon`, `Sheldon.?Hall` (case-insensitive) matches the study TITLE or the
  E-utilities DISEASE LIST (`d_study_disease_list`) of the latest study-level record. Multiple pterygium and
  Freeman-Sheldon / Sheldon-Hall syndromes are named because they are arthrogryposis syndromes (distal arthrogryposis
  types 2A/2B, multiple pterygium syndromes); this widening is declared here before screening. A match only in variables,
  documents or datasets of a study does not count.
- Sequencing criterion (0.2): the record's molecular data types contain `WXS` or `WGS`, or a platform names a sequencer
  (`HiSeq`, `NovaSeq`, `NextSeq`, `Genome Analyzer`, `Complete Genomics`, `BGISEQ`, `DNBSEQ`) or a whole-exome capture
  kit (`Exome` or `All Exon` or `VCRome` in the platform name, excluding names that contain `BeadChip`, `Chip` or
  `Custom`).
- Mendelian-genomics centre studies named in the draft (phs000693, phs000711; GREGoR phs003047) are reported in
  `cohorts.csv` regardless of the phenotype criterion (named candidates).
- Included found studies get the same public metadata retrieval as the named ones (GapExchange XML, Study Report,
  release notes, variable summaries of Subject_Phenotypes / Sample_Attributes tables).

## 2. Decisions made during the work (logged as they arose; there is no outcome in this step)

- 2a (about 04:11 Z, after the first search page had been cached; paged fetch finished 04:14:23 Z). Two search terms returned more than the design's single page
  of 500 ids ('scoliosis' 3,062; 'Mendelian genomics' 541). All pages were fetched (`esearch(..., all_pages=True)`), so
  the screen covers every hit (deviation D1: widens the search).
- 2b (before `cohorts.csv` was first written; consent groups had been printed). Coverage of disease-specific consents
  fixed in `m30_cohorts.DISEASE_COVERAGE`: 'Musculoskeletal Diseases' and 'Inherited Musculoskeletal Disorders' cover
  scoliosis and arthrogryposis (MeSH places both under Musculoskeletal Diseases; the DS-IMD restriction text names
  scoliosis, spine, muscle and connective tissue); 'Scoliosis, idiopathic' covers scoliosis only; 'Neuromuscular
  Disease' is 'uncertain (DAC decides)'. The value 'uncertain (DAC decides)' is added to the design's list (D2).
- 2c (about 05:38 Z). Lead's instruction received: the user has no institutional route (no PI with eRA Commons, no signing
  official, no NIST SP 800-171 environment). The request texts, checklist and security section are written for a
  collaborating PI who would become the Approved User; the user is the code author. The package links the collaborator
  shortlist and outreach draft (COLLABORATOR_OUTREACH.md, artifact version 58094780). Contact no one, submit nothing.
- 2d (after 05:40 Z; exact time not recorded). Free disk fell to 2.15 GB, then to 0.17 GB (other tracks). Downloads stopped (none were pending). The
  gnomAD v2.1.1 file was NOT extracted from cache part 1; the pipeline's gene reference is built from the repository's
  `data/processed/m15_genomewide_features.parquet` (HGNC protein-coding genes; CDS length and LOEUF from gnomAD v2.1.1
  via the same loader `covariates.gnomad_constraint_v2`, joined by Ensembl ID in M15) instead of the full gnomAD gene
  list used by M26 (D3). `reference_from_gnomad()` rebuilds the M26-identical reference from the public file inside the
  secure environment. With the user's approval, seven large files of OTHER steps were deleted from MY extracted working
  copy only (134.7 MB; not part of the bundle; the lead's repository is unaffected). Free space later recovered (24.8 GB
  at 08:13 Z).
- 2e. Platform safety holds: three cells (a read-only inspection, the disk clean-up, a runner re-run) were held; each was
  reported to the user once with ask_user, approved, and run unchanged.

## 3. Access log (`results/m30/access_log.csv`; raw records `data/processed/m30_probe_log.jsonl`)

| Host | First response | Access | Use |
|---|---|---|---|
| eutils.ncbi.nlm.nih.gov | HTTP 200 | none needed | study records, cohort search (one transient proxy error, retried once) |
| ftp.ncbi.nlm.nih.gov | HTTP 200 | none needed | GapExchange XML, Study Reports, release notes, variable summaries |
| dbgap.ncbi.nlm.nih.gov | HTTP 200 | none needed | FAQ page (answers load dynamically), seven study DUC PDFs |
| www.ncbi.nlm.nih.gov | reCAPTCHA page | none needed | Bookshelf FAQ archive: discarded, not retried |
| grants.nih.gov | HTTP 200; 404 for NOT-OD-24-157 | none needed | tips PDF, DUC page, Security Best Practices PDF |
| sharing.nih.gov | HTTP 200 | none needed | how to request dbGaP data |
| kidsfirstdrc.org | blocked, then HTTP 403 | requested once, granted | not readable by this client; not circumvented |
| anvilproject.org, help.anvilproject.org | blocked | requested once each, granted | AnVIL compliance statements |
| csrc.nist.gov | blocked | not requested (non-critical) | - |
| www.ebi.ac.uk | HTTP 200 | none needed | Genebass version of record (PMC9903662) |
| storage.googleapis.com | not probed | must not be requested | - |

No mirror, cache, proxy or alternate host was used; no user agent was changed; no host was denied.

## 4. Data retrieved and disk

- New raw files: 141 files, 18.3 MB, all under `data/raw/external/m30/` through `amc_sc.fetch` (SHA-256 in
  `data/raw/MANIFEST.json`; copies in `data/raw/MANIFEST_m30_entries.json`). Public metadata only. 23 manifest entries of
  files I deleted or discarded (renamed esummary chunks; the reCAPTCHA page) were removed from my working manifest.
- Nothing extracted from the cache archives (D3). No file above 300 MB; nothing stream-filtered.
- Package added: `pypdf==7.2.0` (pip, into `amcsc`; `requirements_m30.txt`). No conda environment created.

## 5. Results (read back from `results/m30/`)

- Cohort table: 7 cohorts (5 named, 2 found by search). Latest versions from the dbGaP study files: phs001410.v2.p2
  (598 participants; HMB 578, DS-MUS-SKEL-IRB 20; WGS through the Kids First DRC; DAC NCI); phs001677.v1.p1 (1,093;
  DS-IMD-IRB 668, DS-SCOID-IRB 425; WES; cases only; DAC NIAMS); phs000693.v7.p3 (every distribution set lists 0
  participants, data on AnVIL; 1,439 WES subjects at v5; DAC NHGRI); phs000711.v7.p2 (2,445; HMB-NPU 1,665,
  HMB-IRB-NPU 780; WES 954 + 468; DAC NHGRI); phs003047.v5.p4 (12,292; HMB 3,073, GRU 9,219; data on AnVIL; DAC NHGRI);
  phs000204.v1.p1 (3; GRU; DAC NHLBI); phs000655.v3.p1 (708; GRU 420, DS-NMD 109, HMB 179; DAC NHGRI).
- GREGoR phs003047: absent from the E-utilities db=gap index (esearch count 0) but present in the dbGaP study files;
  the earlier draft's 'not found, unverified' is resolved. The E-utilities index lags for three studies (phs001410 v1.p1,
  phs000693 v5.p1, phs000711 v5.p1 where the files hold v2/v7/v7).
- Search: 10 terms, all pages (3,062 / 95 / 10 / 82 / 30 / 24 / 197 / 61 / 61 / 541 ids); 103 distinct studies
  screened; included 6 (4 named + phs000204, phs000655); excluded 59 sequencing studies whose term matched only
  variables or documents, 1 phenotype-only study (phs000314, arrays), 37 neither.
- Consent fit (pre-check): see `consent_groups.csv`; every named cohort has at least one group that fits all aims
  (with IRB / NPU conditions where stated); phs000693 groups DS-EP, DS-BAV, DS-HFA, DS-NBIA, DS-BDIS, DS-CHDEF do not fit.
- Feasibility for Aim 1 under the M26 minimums: only phs001677 has more than 1,000 cases, and it has no controls;
  phs001410 has 281 affected participants; per-participant scoliosis / arthrogryposis counts are not public for the
  Mendelian collections and GREGoR.
- Request texts: research use statement 1,930 of 2,000 characters; non-technical summary 742 of 1,100; cloud use
  statement 521 (no limit stated). Official sources: 25 facts, 19 from cached official files (evidence phrases checked
  by the gate), 6 from search snippets only (labelled).
- Gene reference: 19,256 genes, 18,058 with CDS length and LOEUF (AMC: 228 intersection + 210 AMC-only usable).
- Primary record: 'not assessable', reason 'no test by design (data-access step)'.

## 6. Deviations (declared)

- D1. Search widened from one page of 500 ids per term to all pages (two terms were truncated); no outcome involved.
- D2. Consent-fit value 'uncertain (DAC decides)' added for DS-NMD; disease coverage map fixed after the consent groups
  had been read (no outcome involved).
- D3. Disk below 6 GB: the gene reference comes from `m15_genomewide_features.parquet` (HGNC protein-coding genes,
  gnomAD v2.1.1 values) rather than the complete gnomAD v2.1.1 gene list; differences affect genes without an HGNC
  protein-coding record only. `reference_from_gnomad()` restores the M26 universe in the secure environment.
- D4. Per-gene statistic in cohort data is a Fisher exact test on carrier counts (the M26 Genebass statistic was the
  SAIGE-GENE burden test); masks, frequency ceiling, signed-z transform, matching cells and gene-set test are identical
  (M26 functions are called unchanged). Mode G accepts SAIGE-GENE / REGENIE gene results for an exact M26 analogue.
- D5. Facts not fetchable from their official page are cited from web-search snippets and labelled (dbGaP FAQ limits and
  review time, NOT-OD-24-157 effective date, Kids First route page, CAVATICA statement, renewal reminders).
- D6. The Genebass mask definitions were read from the Europe PMC full text of the version of record (PMC9903662); the
  full-text tool had returned the medRxiv preprint, whose main text lacks the methods.
- D7. Kids First pages (granted host) answered HTTP 403; the phs001410 route rests on the dbGaP release notes.
- D8. Framing changed by the lead's instruction (2c): package for a collaborating PI.
- No existing repository file was modified except `data/raw/MANIFEST.json` (through the fetch adapter, plus removal of
  23 entries of my own deleted cache files).

## 7. Files

- Code: `src/amc_sc/m30_sources.py` (public metadata fetch + parsers), `src/amc_sc/m30_cohorts.py` (screen, consent fit,
  cohort table), `src/amc_sc/m30_texts.py` (request texts), `src/amc_sc/m30_pipeline.py` (cohort pipeline),
  `src/amc_sc/m30.py` (runner, build, package writer), `tests/test_m30.py`.
- Results `results/m30/`: `cohorts.csv`, `consent_groups.csv`, `cohort_search_screen.csv`, `request_texts.csv`,
  `request_text_limits.csv`, `official_sources.csv`, `access_log.csv`, `reference_summary.csv`, `pipeline_spec.json`,
  `m30_primary_test.json`.
- Intermediates: `data/processed/m30_gene_reference.parquet`, `data/processed/m30_access_log.csv`,
  `data/processed/m30_probe_log.jsonl`. Document: `DATA_ACCESS_PACKAGE.md` (repository root).
- Reusable: `amc_sc.m30_pipeline.run_cohort` (M26 statistic + calibration on cohort data), `fisher_two_sided_table`
  (vectorised Fisher p identical to SciPy), `m30_sources.parse_gapexchange` / `parse_study_report` (dbGaP public files).

Changelog sections 2-7 written 2026-12-01T08:13:50Z.

## 8. Gate

`python scripts/gate.py m30` at 2026-12-01T09:00:00+00:00: 28 tests, 0 failures, 0 errors, 0 skipped; gate passed.
The gate includes two byte-identical re-runs of `amc_sc.m30.run()` (10 result files). All pipeline tests use SYNTHETIC
fixtures (gene IDs 'ENSGSYN...'); no synthetic value is written to results/.

## 9. Reviewer findings handled (2026-12-01, after the first gate run)

- Genebass DOI cited in the design (section 0) before the paper was retrieved: the design listed it as a source to be
  read. It was retrieved afterwards (medRxiv preprint through the full-text tool; version of record PMC9903662 through
  Europe PMC, cached as `data/raw/external/m30/literature/PMC9903662_genebass.xml`) and the mask definitions are cited
  from the cached version of record (fact F24; checked by the gate). Section 0 is left as logged.
- Fact F25 named the reCAPTCHA page NBK570242 as the reason for a fact attributed to NBK570252: the reason now says that
  NBK570252 was seen in a search result only and was not fetched.
- Access log row for www.ncbi.nlm.nih.gov: one request (04:28:51Z) returned HTTP 200 with a reCAPTCHA body; the probe-log
  row at 05:24:23Z is the annotation of the discard, not a second request. The note now says so.
- After these text-only fixes the runner was re-run, the package regenerated and the gate re-run (section 10).

## 10. Gate (final)

`python scripts/gate.py m30` at 2026-12-01T09:15:08+00:00: 28 tests, 0 failures, 0 errors, 0 skipped; gate passed.
The bundle was also verified once on a fresh extraction of the post-M28 archive with the raw cache overlaid (before the
section-9 fixes; 28 / 0 / 0 / 0).
