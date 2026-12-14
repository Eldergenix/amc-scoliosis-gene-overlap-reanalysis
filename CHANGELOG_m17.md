# CHANGELOG_m17 - M17 Cross-species phenotype label (Tier 3, empirical step)

Step log of roadmap step M17 (`NEXT_STEPS_POST_M6.md`, Tier 3). Sections are written in the order in which the work was done.
Section 0 was written before any model-organism file was downloaded; section 1 (the binding design) was written after the
files and ontologies had been retrieved and their FORMAT and VOCABULARY had been read, and before any model-organism table
was merged with the Latypova gene lists or the M0 partition in any way.

## 0. Design draft (logged 2026-11-30T07:46:46Z, before any download of model-organism data)

State of knowledge when this draft was written (disclosure):
- Nothing has been downloaded or computed in this step. Only reachability probes were made (section 2).
- From project memory and the lead's message (recorded in section 3) I know MARGINAL counts obtained in a separate session:
  mouse spine curvature (MP:0004174 branch, MGI) in 66 of 411 AMC genes with a one-to-one orthologue and a characterised
  mutant; zebrafish strict post-embryonic spinal curvature (ZFIN stable mutants) in 10 of 158 AMC genes; AMC-gene mouse
  orthologues show curvature more often than other disease genes (post hoc, adjusted OR 4.57); mouse curvature is mostly
  kyphosis. No count by partition (intersection vs AMC-only) has been computed anywhere, and I have not opened any label
  table of that session.
- Indirect information on the expected direction exists and is declared: M8 found intersection genes more specific to
  fetal skeletal myocytes and tenocytes, and the follow-up test M8-C2 found that this specificity composite is weakly
  associated with mouse spine curvature within AMC genes (OR 1.30 per SD, one-sided p 0.040). The hypothesised direction
  (intersection higher) is the roadmap's and was fixed before those results.

Question. Do orthologues of intersection genes (AMC and scoliosis) show spine-curvature phenotypes in zebrafish and mouse
more often than orthologues of AMC-only genes?

Primary test (operationalisation of the roadmap's 'zebrafish or mouse'; decided now, before any data):
- Unit: human gene of the M0 primary partition, AMC genes only (intersection 229, AMC-only 212), joined by HGNC ID.
- Label x = 1 if the gene has a spine-curvature phenotype in mouse (among genes characterised in mouse) OR in zebrafish
  (among genes characterised in zebrafish); x = 0 if it is characterised in at least one species and has no such phenotype
  in any species in which it is characterised. Genes characterised in neither species are EXCLUDED (never studied is not
  'no phenotype').
- Model: Firth-penalized logistic regression of intersection membership (1 = intersection, 0 = AMC-only) on x plus the four
  M0 covariates (log10 CDS length, log10(1 + publication count), tau, LOEUF; z-scored; complete cases), exactly as in
  `amc_sc.m0.design` / `contrast_one`. Effect: odds ratio of x, 95% profile-penalized-likelihood interval, penalized
  likelihood-ratio test. p-value: ONE-SIDED in the hypothesised direction (OR > 1, intersection higher); two-sided also
  reported. Unadjusted model reported next to it.
- Why the union and not mouse alone: the roadmap wording is 'zebrafish or mouse'; choosing one species because of marginal
  counts already known would be a choice informed by outcome data. With about 66 mouse and about 10 zebrafish events the
  union is expected to be driven by mouse; the mouse-only and zebrafish-only contrasts are pre-declared components
  (secondary), each with the same minimum-size rule.
- Minimum size (set from the known margins only): 'not assessable' if, in the complete-case analysis set, fewer than 10
  genes have x = 1, or fewer than 10 have x = 0, or either partition group has fewer than 30 genes.
- 'supported' = one-sided p < 0.05 and OR > 1. No multiplicity correction here (the lead corrects across Tier 3).

Definitions to be fixed by ontology ID in section 1 after the ontologies have been read (rules stated now):
- Mouse: spine curvature = the Mammalian Phenotype term 'abnormal spine curvature' and all its is_a descendants (closure
  computed from the MP ontology file; the ID is verified in the file, not taken from memory). Source of annotations: MGI
  gene-level genotype-phenotype report restricted by MGI to genotypes attributable to one gene. All mutant allele classes
  count (mouse has no morpholino analogue). Characterised = at least one MP annotation of any term for a mutant of the
  orthologue. IMPC (systematic screen) is analysed separately as a secondary because its denominator (procedure done) is
  known.
- Zebrafish: annotations from the ZFIN gene-level phenotype file (fish with one affected gene, standard or control
  environment). Primary evidence = stable mutant fish only (every affector of the fish is a genomic feature, ZDB-ALT);
  fish carrying a morpholino, CRISPR or TALEN reagent (knock-down / F0) are excluded from the primary definition and added
  in a sensitivity analysis. Characterised = at least one phenotype statement (any entity, including statements tagged
  normal) in a stable mutant fish of an orthologue. Spine curvature STRICT (primary) = quality in a fixed set of curvature
  / bending / kinking shape terms (PATO IDs) tagged abnormal AND either (a) entity in the vertebral column or notochord
  branch (ZFA IDs with closure) at any stage, or (b) a whole-body / trunk / tail entity observed at a post-embryonic stage
  at which the vertebral column exists (stage threshold fixed in section 1 from the ZFIN stage table). BROAD (sensitivity)
  = the same qualities on any of these entities at any stage, i.e. including the common embryonic 'curved body'.
- Orthology by HGNC ID from the model-organism databases' own orthology tables. One-to-many: a human gene takes the
  logical OR over all its orthologues (characterised if any orthologue is; phenotype if any orthologue has it; annotation
  counts summed); a model-organism gene orthologous to several human genes contributes to each. Sensitivity: genes with
  exactly one orthologue.

Secondary analyses (all uncorrected, labelled secondary): each species separately; zebrafish broad definition; morphants
included; IMPC-only label; annotation counts per gene as extra study-intensity covariates; one-to-one orthologues only;
scoliosis-only genes and background genes (all other protein-coding genes; plus random and publication-matched draws,
seed 42) as context; mouse term breakdown; agreement of mouse and zebrafish labels; exact power / minimal detectable OR.

Not to be done (project stopping rule R2): no test of chondrocyte or osteoblast specificity scores against these labels.

## 1. Binding design (logged 2026-11-30T08:07:58Z; before any model-organism table was merged with the gene lists or the partition)

This section supersedes the draft in section 0 where it is more specific. It does not change the primary test of section 0.

What had been read when this section was written (complete list):
- Reachability probes and downloads (section 2). The probe printed the first data line of each ZFIN and MGI file (rows of the
  zebrafish locus `3m76`, zebrafish `ppardb`, mouse `Rb1` and human-mouse pair `A1BG`/`A1bg`); none was looked up in the lists.
- File formats: column documentation (`mgi/reports_index.html`, `zfin/downloads_index.html`, `impc/README.md`), column counts.
- Ontology structure: MP (is_a), PATO (is_a), ZFA (ZFIN `anatomy_item.txt`, `anatomy_relationship.txt`), ZFIN stage table.
- Gene-agnostic vocabulary tables, computed over ALL genes with no gene identifier shown and no join to any gene list:
  frequency of (entity, quality) pairs among ZFIN statements with a shape quality; counts of ZFIN fish by affector type;
  number of IMPC significant calls per (procedure, parameter, MP term) for the six MP terms below; IMPC procedure names;
  row counts of the MGI report (rows with MP:0002169, rows without PubMed ID); multiplicity of orthology pairs.
- `data/processed/gene_covariates.parquet` was opened alone (shape and column names only).
- NOT read: any count by gene list or partition; the follow-up session's label tables and reports (not opened).
- Known from memory and the lead (section 3): marginal counts for AMC genes as a whole (mouse 66 of 411; zebrafish 10 of 158).

### 1.1 Question and hypothesis
Do orthologues of intersection genes (AMC and scoliosis; 229) show spine-curvature phenotypes in zebrafish or mouse more often
than orthologues of AMC-only genes (212)? Hypothesised direction (roadmap): intersection higher (odds ratio > 1).

### 1.2 Data sources (all cached through `amc_sc.fetch`; SHA-256 in `data/raw/MANIFEST.json`)
| Source | Files | Release |
|---|---|---|
| MGI (www.informatics.jax.org/downloads/reports/) | `MGI_GenePheno.rpt`, `HGNC_AllianceHomology.rpt`, `HMD_HumanPhenotype.rpt`, `MGI_PhenotypicAllele.rpt`, `MPheno_OBO.ontology`, `index.html` | reports last modified 2026-11-23; MP ontology data-version releases/2026-11-18 |
| IMPC (ftp.ebi.ac.uk/pub/databases/impc/all-data-releases/release-25.0/results/) | `genotype-phenotype-assertions-ALL.csv.gz`, `procedureCompletenessAndPhenotypeHits.csv.gz`, `README.md` | release 25.0, files dated 2026-11-13 |
| ZFIN (zfin.org/downloads/) | `phenoGeneCleanData_fish.txt`, `fish_components_fish.txt`, `human_orthos.txt`, `anatomy_item.txt`, `anatomy_relationship.txt`, `stage_ontology.txt`, downloads page | archive 2026.11.29 (files last modified 2026-11-30 06:04 GMT) |
| PATO (github.com/pato-ontology/pato, tag v2026-10-01) | `pato.obo` | releases/2026-10-01 |
| Project | `data/processed/harmonized_gene_sets.parquet`, `gene_covariates.parquet` (M0), HGNC complete set (M0 cache) | as in M0 |

### 1.3 Orthology (by HGNC ID; never by symbol)
- Mouse: `HGNC_AllianceHomology.rpt` (MGI marker accession ID with its HGNC ID(s), pipe-delimited). Pairs = (MGI ID, HGNC ID).
- Zebrafish: ZFIN `human_orthos.txt` (ZFIN gene ID, HGNC ID given as a number; 'HGNC:' is prefixed). Pairs = distinct (ZFIN ID, HGNC ID).
- One-to-many (zebrafish duplicates, mouse gene families): a human gene takes the logical OR over ALL its orthologues:
  characterised if any orthologue is characterised; spine-curvature if any orthologue has the phenotype; annotation counts are
  summed over orthologues. Many-to-one: a model-organism gene orthologous to several human genes contributes to each of them.
- Sensitivity S7: human genes with exactly one orthologue in the species concerned, whose orthologue has exactly one human partner.
- QA only: the mouse pairs are compared with the `mgd_id` column of the HGNC complete set (agreement reported, not used).

### 1.4 Mouse variables (MGI)
- Annotation table: `MGI_GenePheno.rpt` (columns per `index.html`: allelic composition, allele symbol(s), allele ID(s), genetic
  background, MP ID, PubMed ID, MGI marker accession ID, MGI genotype accession ID). MGI builds this report from genotypes
  attributable to a single gene and excludes conditional mutations. All allele classes in the report count as mutants
  (targeted, endonuclease-mediated, spontaneous, chemically induced, gene trap, ...); there is no morpholino analogue.
  A row naming several markers (pipe-delimited) is assigned to each marker.
- `mouse_characterised` = the gene has at least one orthologue with at least one row (any MP term, including MP:0002169
  'no abnormal phenotype detected').
- `mouse_n_annotations` = number of distinct (genotype accession ID, MP ID) pairs, summed over orthologues.
- Spine-curvature term set (fixed by ID; is_a closure of MP:0004174 in MP releases/2026-11-18, 6 terms):
  MP:0000069 kyphoscoliosis, MP:0000160 kyphosis, MP:0000161 scoliosis, MP:0000162 lordosis, MP:0004174 abnormal spine curvature, MP:0031253 lordokyphosis.
- `mouse_spine` = at least one row of an orthologue with an MP ID in this set. `mouse_spine_terms` = the MP IDs found.
- Sensitivity S10: `mouse_spine_pmid` uses only rows with a PubMed ID (published reports; rows without a PubMed ID are data
  loads such as IMPC); the characterised filter is then also restricted to rows with a PubMed ID.

### 1.5 Mouse variables (IMPC systematic screen; secondary S3)
- `impc_xray_done` = at least one colony of an orthologue in `procedureCompletenessAndPhenotypeHits.csv.gz` whose successful
  procedures include one whose NAME starts with 'X-ray' (case-insensitive; the names found are 'X-ray', 'X-Ray', 'X-Ray (GMC)').
- `impc_spine` = at least one row of `genotype-phenotype-assertions-ALL.csv.gz` for an orthologue with an MP ID in the set of
  1.4 and a procedure name starting with 'X-ray' (case-insensitive). Embryo micro-CT calls are not part of this label.
- The IMPC label is restricted to genes with `impc_xray_done`.

### 1.6 Zebrafish variables (ZFIN)
- Annotation table: `phenoGeneCleanData_fish.txt` (25 columns per the downloads page; ZFIN's gene-level file: fish with one
  affected gene in standard or generic-control environments). The file holds only statements tagged 'abnormal'; statements
  tagged 'normal' are not in it. Consequence, stated as a limit: in zebrafish 'characterised' means 'has at least one curated
  abnormal phenotype statement', so a mutant examined and found normal is not counted as characterised.
- Evidence class of a fish from `fish_components_fish.txt` (affector ID prefix): STABLE MUTANT = every affector of the fish is a
  genomic feature (`ZDB-ALT-`); a fish with any `ZDB-MRPHLNO-`, `ZDB-CRISPR-` or `ZDB-TALEN-` affector is a knock-down / F0 fish.
  Primary definition = stable-mutant fish only. Sensitivity S4 = all fish in the file (morphants and F0 included).
- `zfish_characterised` = at least one statement (any entity and quality) in a stable-mutant fish for an orthologue.
- `zfish_n_annotations` = number of distinct (fish, entity-1 subterm, entity-1 superterm, quality, entity-2 subterm, entity-2
  superterm, start stage, end stage) tuples in stable-mutant fish, summed over orthologues.
- Curvature qualities Q (PATO releases/2026-10-01; fixed by ID): the is_a closure of PATO:0000406 'curved' restricted to
  PATO:0000406 curved, PATO:0001466 curved rostral, PATO:0001467 curved caudal, PATO:0001468 curved dorsal, PATO:0001469 curved
  ventral, PATO:0001649 curved lateral, PATO:0002164 curved medial, PATO:0001592 increased curvature, PATO:0001848
  asymmetrically curved, PATO:0002211 recurved; plus PATO:0001591 curvature, PATO:0001787 rotational curvature, PATO:0002049
  lateral and rotional curvature, PATO:0001989 sinuous; plus the closure of PATO:0000617 'bent' (PATO:0000617 bent,
  PATO:0001798 kinked, PATO:0104353 reflexed); plus PATO:0000967 undulate, PATO:0001878 sigmoid, PATO:0000405 curled.
  Excluded on purpose: decreased curvature, normal curvature, straight, flat / flattened, splayed, domed, upturned, coiled.
- Entity classes (entity 1 only; a post-composed entity has a superterm and an optional subterm):
  SPINE-type = superterm or subterm is ZFA:0001559 vertebral column, or ZFA:0001189 vertebra or ZFA:0000126 centrum or one of
  their is_a descendants, or ZFA:0000135 notochord or one of its is_a / part-of descendants (notochord posterior region,
  notochord outer sheath cell, notochord inner cell). Ribs, arches and Weberian ossicles are not included.
  BODY-type = not SPINE-type, superterm is ZFA:0001094 whole organism, ZFA:0000092 axis, ZFA:0001115 trunk or ZFA:0001117
  post-vent region, and the subterm is empty, a BSPO term (axis or region) or ZFA:0000092 axis.
  Other entities (spinal cord, fins, cartilages, ...) never count.
- Separation of axial curvature from the non-specific embryonic 'curved body': by stage. A statement REACHES the vertebral
  period if its end stage begins at 168 h or later (ZFIN stage 'Larval:Days 7-13' or later) and neither its start nor its end
  stage is 'Unknown'. 168 h is taken from ZFIN's own staged anatomy: the first individually named vertebrae (ZFA 'vertebra 1'
  to 'vertebra 4') and 'neural arch' have start stage 'Larval:Days 7-13' (begin 168 h in `stage_ontology.txt`).
- `zfish_spine_strict` (PRIMARY zebrafish label) = at least one stable-mutant statement with quality in Q that is
  (a) SPINE-type at any stage, or (b) BODY-type and reaches the vertebral period.
- `zfish_spine_broad` (sensitivity S2b) = quality in Q and SPINE-type or BODY-type at any stage (includes embryonic curved body).
- Further fixed variants, reported as sensitivity only: BODY-type threshold 72 h ('Larval:Protruding-mouth', start stage of ZFA
  'vertebra') and 720 h ('Juvenile:Days 30-44'); vertebral-column-only (SPINE-type without notochord, plus BODY-type reaching
  the vertebral period).
- `zfish_spine_terms` = the 'entity | quality' ID pairs that made the strict label.

### 1.7 Primary test (unchanged from section 0)
- Analysis set: AMC genes (M0 primary partition) that are `mouse_characterised` or `zfish_characterised`, complete cases for
  the four M0 covariates (`amc_sc.m0.design`: log10 CDS length, log10(1 + publication count), tau, LOEUF from gnomAD v2.1.1,
  z-scored within the analysis set).
- Label x = 1 if (`mouse_characterised` and `mouse_spine`) or (`zfish_characterised` and `zfish_spine_strict`), else 0.
- Model: Firth-penalized logistic regression, y = intersection (1) vs AMC-only (0), y ~ x + 4 covariates
  (`amc_sc.firthx.firth_table`). Effect = odds ratio of x; 95% profile-penalized-likelihood interval; penalized
  likelihood-ratio test (1 df). Primary p-value = ONE-SIDED (H1: OR > 1): p_two/2 if the estimate is > 1, else 1 - p_two/2.
  The two-sided p and the unadjusted model (y ~ x) are reported next to it.
- Not assessable if, in the analysis set, x = 1 for fewer than 10 genes, or x = 0 for fewer than 10 genes, or either partition
  group has fewer than 30 genes. (Thresholds set knowing only the AMC-wide margins of section 0.)
- 'supported' = one-sided p < 0.05 and OR > 1; otherwise 'not supported'. No correction here.

### 1.8 Secondary analyses (uncorrected, each with the same model, covariates and minimum-size rule unless stated)
- S1 mouse only (MGI): genes with `mouse_characterised`; x = `mouse_spine`.
- S2 zebrafish only, strict: genes with `zfish_characterised`; x = `zfish_spine_strict`. S2b: x = `zfish_spine_broad`.
  S2c: the fixed variants of 1.6 (72 h, 720 h, vertebral-column-only), reported in one table.
- S3 IMPC only: genes with `impc_xray_done`; x = `impc_spine`.
- S4 morphants and F0 fish included (zebrafish label and characterised filter from all fish), alone and in the union label.
- S5 study intensity: primary model plus z-scored log10(1 + `mouse_n_annotations`) and log10(1 + `zfish_n_annotations`);
  S1 plus the mouse count; S2 plus the zebrafish count.
- S6 context (descriptive): share of genes with the label among characterised genes, with Wilson 95% intervals, for
  intersection, AMC-only, scoliosis-only (675) and background = HGNC protein-coding genes on neither list; union, mouse,
  zebrafish strict and broad, IMPC. Random background: 10,000 draws (seed 42) of as many characterised background genes as there
  are characterised intersection genes, (i) unmatched and (ii) matched on publication-count decile of the intersection genes;
  empirical upper-tail percentile of the observed intersection count; the same for AMC-only and scoliosis-only genes.
  Firth contrasts of each list group against background with log10(1 + publication count) as the only covariate (the other
  M0 covariates are not built genome-wide in M0) are labelled exploratory.
- S7 one-to-one orthologues only (1.3).
- S8 mouse term breakdown (which of the six MP terms) by gene group, descriptive.
- S9 agreement of the mouse and zebrafish labels among genes characterised in both (2 x 2 table, Cohen's kappa), descriptive.
- S10 mouse published-report rows only (1.4).
- S11 exact power of the unadjusted 2 x 2 Firth test at the observed margins: minimal odds ratio detectable with 80% power
  (two-sided alpha 0.05; grid 1.1 to 10.0 in steps of 0.1).
- QA (not a test): agreement of the labels built here with the follow-up session's tables `m8c2_mouse_labels_amc.csv` and
  `xs_zebrafish_labels.csv` (their list-membership columns dropped on load), after the primary test has been run.

### 1.9 Not done by design
- No test of chondrocyte or osteoblast specificity scores against any label of this step (project stopping rule R2).
- The eight follow-up tests of the other session are cited, not rerun.
- The reusable table `data/processed/m17_model_organism_spine_labels.parquet` (all HGNC protein-coding genes plus all list
  genes, keyed by `hgnc_id`) contains no list-membership column.

### 1.10 Caveats fixed in advance
- Curators of model-organism databases and authors of human case reports are not independent: a gene known for human
  scoliosis is more likely to be examined, and annotated, for spine phenotypes in animals. The IMPC label (S3) is the only
  one from a hypothesis-free screen.
- 'Characterised' in zebrafish requires an abnormal statement (1.6). In mouse, annotation depth differs widely between genes.
- A missing HPO or list annotation of scoliosis is predictable from a gene's phenotype profile (follow-up item D), so
  'AMC-only' is 'not annotated with scoliosis in the 2021 catalogue', not 'no scoliosis'.
- Embryonic-lethal mouse mutants cannot show postnatal spine curvature in homozygotes.
- The union label is expected to be driven by mouse (about 66 mouse vs about 10 zebrafish events among AMC genes).

## 2. Network probes and downloads (each source probed once; all times UTC)

| Time | Method | URL | Result | Last-Modified |
|---|---|---|---|---|
| 2026-11-30T07:45:51+00:00 | GET | https://www.informatics.jax.org/downloads/reports/MGI_GenePheno.rpt | 200 | Mon, 23 Nov 2026 13:02:38 GMT |
| 2026-11-30T07:45:52+00:00 | GET | https://ftp.ebi.ac.uk/pub/databases/impc/all-data-releases/latest/results/ | 200 |  |
| 2026-11-30T07:45:52+00:00 | GET | https://zfin.org/downloads/human_orthos.txt | error: SSLError(MaxRetryError("HTTPSConnectionPool(host='zfin.org', port=443): Max retries exceeded with url: /downlo |  |
| 2026-11-30T07:45:53+00:00 | GET | https://raw.githubusercontent.com/pato-ontology/pato/master/pato.obo | 200 |  |
| 2026-11-30T07:45:53+00:00 | GET | https://api.github.com/repos/pato-ontology/pato/releases/latest | 200 | Thu, 01 Oct 2026 13:48:44 GMT |
| 2026-11-30T07:47:49+00:00 | GET | https://zfin.org/downloads/human_orthos.txt | 200 | Mon, 30 Nov 2026 06:04:49 GMT |
| 2026-11-30T07:47:49+00:00 | GET | https://zfin.org/downloads/phenoGeneCleanData_fish.txt | 200 | Mon, 30 Nov 2026 06:04:49 GMT |
| 2026-11-30T07:47:50+00:00 | GET | https://zfin.org/downloads/fish_components_fish.txt | 200 | Mon, 30 Nov 2026 06:04:49 GMT |
| 2026-11-30T07:47:50+00:00 | GET | https://zfin.org/downloads/phenotype_fish.txt | 200 | Mon, 30 Nov 2026 06:04:49 GMT |
| 2026-11-30T07:47:50+00:00 | GET | https://zfin.org/downloads/anatomy_item.txt | 200 | Mon, 30 Nov 2026 06:04:49 GMT |
| 2026-11-30T07:47:51+00:00 | GET | https://zfin.org/downloads/anatomy_relationship.txt | 200 | Mon, 30 Nov 2026 06:04:49 GMT |
| 2026-11-30T07:47:51+00:00 | GET | https://zfin.org/downloads/stage_ontology.txt | 200 | Mon, 30 Nov 2026 06:04:49 GMT |
| 2026-11-30T07:47:52+00:00 | GET | https://zfin.org/downloads/features.txt | 200 | Mon, 30 Nov 2026 06:04:49 GMT |
| 2026-11-30T07:47:52+00:00 | GET | https://zfin.org/downloads/features-affected-genes.txt | 200 | Mon, 30 Nov 2026 06:04:49 GMT |
| 2026-11-30T07:47:53+00:00 | GET | https://zfin.org/downloads/fish_model_disease.txt | 200 | Mon, 30 Nov 2026 06:04:49 GMT |
| 2026-11-30T07:47:53+00:00 | GET | https://zfin.org/downloads/genotype_features.txt | 200 | Mon, 30 Nov 2026 06:04:49 GMT |
| 2026-11-30T07:47:54+00:00 | GET | https://ftp.ebi.ac.uk/pub/databases/impc/all-data-releases/release-25.0/results/README.md | 200 | Fri, 13 Nov 2026 15:52:19 GMT |
| 2026-11-30T07:47:55+00:00 | GET | https://www.informatics.jax.org/downloads/reports/index.html | 200 |  |
| 2026-11-30T08:05:58+00:00 | HEAD | https://www.informatics.jax.org/downloads/reports/MGI_GenePheno.rpt | 200 | Mon, 23 Nov 2026 13:02:38 GMT |
| 2026-11-30T08:05:58+00:00 | HEAD | https://www.informatics.jax.org/downloads/reports/MGI_PhenotypicAllele.rpt | 200 | Mon, 23 Nov 2026 13:06:22 GMT |
| 2026-11-30T08:05:58+00:00 | HEAD | https://www.informatics.jax.org/downloads/reports/HGNC_AllianceHomology.rpt | 200 | Mon, 23 Nov 2026 13:01:10 GMT |
| 2026-11-30T08:05:59+00:00 | HEAD | https://www.informatics.jax.org/downloads/reports/HMD_HumanPhenotype.rpt | 200 | Mon, 23 Nov 2026 13:01:11 GMT |
| 2026-11-30T08:06:00+00:00 | HEAD | https://www.informatics.jax.org/downloads/reports/MPheno_OBO.ontology | 200 | Mon, 23 Nov 2026 13:06:38 GMT |
| 2026-11-30T08:06:01+00:00 | HEAD | https://www.informatics.jax.org/downloads/reports/index.html | 200 |  |
| 2026-11-30T08:06:02+00:00 | HEAD | https://ftp.ebi.ac.uk/pub/databases/impc/all-data-releases/release-25.0/results/README.md | 200 | Fri, 13 Nov 2026 15:52:19 GMT |
| 2026-11-30T08:06:02+00:00 | HEAD | https://ftp.ebi.ac.uk/pub/databases/impc/all-data-releases/release-25.0/results/genotype-phenotype-assertions-ALL.csv.gz | 200 | Fri, 13 Nov 2026 15:52:17 GMT |
| 2026-11-30T08:06:03+00:00 | HEAD | https://ftp.ebi.ac.uk/pub/databases/impc/all-data-releases/release-25.0/results/procedureCompletenessAndPhenotypeHits.csv.gz | 200 | Fri, 13 Nov 2026 15:52:18 GMT |

- `zfin.org`: the first probe failed TLS verification with the sandbox CA bundle (missing root 'SSL.com TLS RSA Root CA 2022').
  All later ZFIN requests verify against a combined bundle (sandbox bundle + the environment's `certifi` bundle;
  `amc_sc.modelorg.combined_ca_bundle`). Verification was never disabled. No host was blocked; no access request was needed.
- ZFIN files not downloaded after the probe (not needed by the design): `phenotype_fish.txt`, `features.txt`,
  `features-affected-genes.txt`, `fish_model_disease.txt`, `genotype_features.txt`.
- IMPC `statistical-results-ALL.csv.gz` (567 MB) was not downloaded; the procedure-completeness report gives the denominator.
- The IMPC URL is pinned to `release-25.0` (the directory `latest` pointed to the same files on the day of retrieval).
- PATO is pinned to tag `v2026-10-01` (latest release according to the GitHub API on 2026-11-30).
- Free disk space before the downloads: 40.0 GB. New raw files: 197 MB in 17 files.

| Cached file (under `data/raw/external/`) | Bytes | SHA-256 | Retrieved |
|---|---|---|---|
| `mgi/MGI_GenePheno.rpt` | 37,735,877 | `4110aea768a59530fc37c7fc2175e7cfec59871f4d9c9ba294443f8db865c56d` | 2026-11-30T07:49:02Z |
| `mgi/MGI_PhenotypicAllele.rpt` | 32,431,704 | `6f5c632c4767e27a9119192cc07435521e356af8ef22aaad9e4a872bf11dcbe8` | 2026-11-30T07:49:04Z |
| `mgi/HGNC_AllianceHomology.rpt` | 12,953,084 | `ed10deb685cc2cf22c15681ddddd1e342cc940eeed53dd9a8f6ac35ff31d9538` | 2026-11-30T07:49:23Z |
| `mgi/HMD_HumanPhenotype.rpt` | 1,991,961 | `d6841bfaba0c09340d6ed651c2f0ead136fb067eb5b42aff10ab8ef0840c1226` | 2026-11-30T07:49:25Z |
| `mgi/MPheno_OBO.ontology` | 7,749,219 | `0ddebb807d9a030de7dea8f366c977faf1e92148aae59f318b51262368e67740` | 2026-11-30T07:49:25Z |
| `mgi/reports_index.html` | 47,134 | `85300b34d0152b3a9397888d8bf646b12d0b2fa94718ef973908eff88123d0a8` | 2026-11-30T07:49:26Z |
| `impc/README.md` | 20,803 | `879dd4d10b20751f24c6b7f349e4536dba7a27502c0e300ded42fb652ab4dda3` | 2026-11-30T07:49:26Z |
| `impc/genotype-phenotype-assertions-ALL.csv.gz` | 6,510,037 | `bcdcfe21f380dfa09a30b6b93c1b1d68a9ed1e8b4dd687d4bc7e991e507edce3` | 2026-11-30T07:50:03Z |
| `impc/procedureCompletenessAndPhenotypeHits.csv.gz` | 26,038,347 | `f38d63c3fa631315ccb6d71a31ac1f9d46b7d41507af9ae6109b66d48c6dcb54` | 2026-11-30T07:53:51Z |
| `zfin/human_orthos.txt` | 9,741,425 | `911fd085d1954c608383a9754ce03c42014b4581b701b94c155ef46c81453c0f` | 2026-11-30T07:54:26Z |
| `zfin/phenoGeneCleanData_fish.txt` | 45,267,179 | `4eaf7732fd3167efa233c7c30710e8425e9750c660ee631bd70e0a7144f8824b` | 2026-11-30T07:57:01Z |
| `zfin/fish_components_fish.txt` | 15,467,529 | `e4a4206c1e27c0bcb241eaa1df3afa03bf4c08cfb408bab08e6286685fface83` | 2026-11-30T07:57:49Z |
| `zfin/anatomy_item.txt` | 226,263 | `b5d296611d1b28992f6ff7a576da45c598611de98d308bd8cbddb5ccd49de7f1` | 2026-11-30T07:57:51Z |
| `zfin/anatomy_relationship.txt` | 185,586 | `fbf854f6bcae3fb80437207dfd70fb2a2f92fc228ef15d76201d7bfc41fbdee1` | 2026-11-30T07:57:54Z |
| `zfin/stage_ontology.txt` | 2,766 | `5be4ad7a51ee159098497a22c17819d04a19025c22078f0161f87c9aa557299c` | 2026-11-30T07:57:54Z |
| `zfin/downloads_index.html` | 318,053 | `7d708a912bed33acde3625129df22a6145001c46fdd16433ad2a6db534d9e9d9` | 2026-11-30T07:57:55Z |
| `pato/pato.obo` | 771,224 | `951ca3dc2f0821ab56f46c240836cab1719c789dc79508cbec32e6f99cb8174e` | 2026-11-30T07:57:56Z |

## 3. Message from the lead (received 2026-11-30, after the draft of section 0 had been started and before section 1 was stamped)

Content (summary): a separate follow-up session built animal label tables and analysed AMC genes as a whole; the intersection
versus AMC-only contrast was never computed. Known margins: mouse 66 of 411, zebrafish 10 of 158. The lead asked that the
design decide, before the partition is merged, how 'zebrafish or mouse' is operationalised; offered existing tables for reuse;
and added two rules: (R1) save the design as an artifact before predictor and outcome tables are merged at all; (R2) no test of
chondrocyte or osteoblast specificity against any further existing label.

What was changed because of it:
- The margins are disclosed in sections 0 and 1 and were used only to set the minimum-size rule.
- The union label was kept as the primary (reason in section 0); mouse-only and zebrafish-only are pre-declared components.
- The data were retrieved independently through the fetch adapter. The follow-up tables are used only for a QA comparison
  after the primary test, with list-membership columns dropped on load (1.8).
- R1: sections 0 to 3 were saved as an artifact (design-only snapshot) before any merge; completeness of each table was
  checked separately. R2: written into 1.9.
- The caveat on AMC-only genes as negatives is in 1.10.

## 4. Execution log

- 2026-11-30T07:45Z probes; 07:46:46Z design draft (section 0); 07:49Z to 07:58Z downloads; format and ontology inspection;
  08:07:58Z binding design (section 1); 08:08Z sections 0 to 3 saved as artifact `CHANGELOG_m17_design_only.md`
  (version f40fe725-c934-4651-9afa-d1c839ce9f0f).
- Model-organism gene tables were then built genome-wide and checked without the gene lists (16,546 mouse markers with an
  annotation, 345 with a spine-curvature term; 5,378 zebrafish genes with a stable-mutant statement, 178 strict).
- PLATFORM HOLD. The cell that wrote `src/amc_sc/m17.py` was not run: the platform safety check could not run and required the
  user's approval. It was not resubmitted and no other route was tried. The user was asked and approved
  ('Approve: write m17.py and run it'); the identical cell was then submitted once and ran.
- 2026-11-30T08:44:05Z first run of `amc_sc.m17.run()`: FIRST join of the label table with the partition and covariates.
- Verification after the first run: independent maximisation of the penalized likelihood (BFGS) reproduces the primary estimate
  (odds ratio 2.4486, two-sided p 0.000853); the unadjusted odds ratio equals the closed-form Firth 2 x 2 value.
- Gate `python scripts/gate.py m17`: 33 tests, 0 failures, 0 errors, 0 skipped (first pass 2026-11-30T08:55:23Z; the record of the
  final run is `results/gates/m17.json`). Two test assertions were corrected for floating-point tolerance / bin sizes before
  the first pass (Wilson upper limit at k = n; decile sizes of 99 to 101); neither concerns an empirical result.
- Clean-copy check: the M14 repository archive plus both cache archives were extracted into a new directory, the bundle and
  `m17_raw_cache.tar` were added, and the gate was run there. All regenerated files under `results/m17/` and the label
  parquet were byte-identical to the bundle, and no pre-existing repository file changed. The first attempt failed one
  test because the archive made with macOS `tar` carried `._*` metadata files; the archives were rebuilt with Python
  `tarfile` (no metadata files) and the test now ignores dot-files, as `scripts/hash_results.py` does. The check was then
  repeated with the final archives and passed.

## 5. Results

### 5.1 Coverage
- Label table: 19,309 genes (HGNC protein-coding genes plus all list genes). Mouse: 14,082 characterised,
  335 with spine curvature. Zebrafish (stable mutants): 2,554 characterised, 123 strict,
  316 broad. IMPC: 6,072 with X-ray done, 65 with a spine-curvature call.
- AMC genes (441): mouse orthologue 438, mouse characterised 420; zebrafish orthologue 414,
  zebrafish characterised 159; characterised in at least one species 423; IMPC X-ray done 171.
- Exclusion is uneven across the partition: characterised in at least one species 226 of 229 intersection genes and 197 of 212
  AMC-only genes (3 vs 15 excluded); 3 further genes lack an M0 covariate. Median mouse annotation count 28 (intersection) vs
  21 (AMC-only); median publication count 105 vs 74. AMC-only genes are the less studied group.
- Zebrafish orthology coverage: of 5,378 zebrafish genes with a stable-mutant statement, 2,738 have an entry in ZFIN
  `human_orthos.txt`; 2,640 do not (2,613 of ID class GENE). How many of these are uncloned mutant loci and how many are genes
  without curated orthology was NOT ASSESSED. Zebrafish 'characterised' counts are therefore a lower bound.
- Orthology QA (mouse): 21,650 of 22,245 MGI pairs are also in HGNC `mgd_id` (595 only MGI, 15 only HGNC).

### 5.2 Primary test
Adjusted Firth logistic regression, AMC genes characterised in mouse or zebrafish, complete cases: n = 420
(intersection 225, AMC-only 195). Label present in 56 of 225 intersection genes
(24.9%) and 22 of 195 AMC-only genes (11.3%).

| Model | Odds ratio (95% profile interval) | p one-sided | p two-sided |
|---|---|---|---|
| **Adjusted for the four M0 covariates (PRIMARY)** | **2.45 (1.44 to 4.29)** | **0.00043** | 0.00085 |
| Unadjusted | 2.57 (1.53 to 4.45) | 0.00015 | 0.00031 |
| Adjusted plus annotation counts (S5) | 2.36 (1.34 to 4.25) | 0.00131 | 0.00261 |

Outcome by the pre-stated rule (one-sided raw p < 0.05 and odds ratio > 1): **supported**. The p-value is raw; the lead applies
Benjamini-Hochberg across the Tier 3 family.

Source of the label in the primary set: intersection 44 mouse only, 5 zebrafish only, 7 both; AMC-only 18 mouse only,
4 zebrafish only, 0 both. The union result is the mouse result.

### 5.3 How many analyses stand behind this
- ONE primary test, fixed in sections 0 and 1.7 before any join. It was not selected among variants.
- 16 pre-declared analyses (1 primary, 15 secondary) were fitted, 35 model rows in `results/m17/contrasts.csv` (unadjusted and
  adjusted for all; plus annotation counts for P, S1, S2). No analysis was added, dropped or redefined after the first run.
- Of the 15 secondary analyses, 14 were assessable. Seven have adjusted one-sided p < 0.05: S1, S4-union, S7-union, S7-mouse,
  S10-mouse, S10-union (all contain the mouse label and are not independent of the primary) and S2c-72h.
- S2c-72h is ONE OF FIVE fixed zebrafish definitions on stable mutants (S2, S2b, S2c-72h, S2c-720h, S2c-vertebral); the other
  four are not significant. It is uncorrected and is not evidence of a zebrafish effect.

### 5.4 Secondary contrasts (uncorrected; adjusted model; counts = label / n, intersection vs AMC-only)
| ID | Label | n | Counts | Adjusted OR (95%) | p one-sided / two-sided | Unadjusted OR (95%) |
|---|---|---|---|---|---|---|
| P | union: mouse (MGI) or zebrafish strict (stable mutants) | 420 | 56/225 vs 22/195 | 2.45 (1.44 to 4.29) | 0.0004 / 0.0009 | 2.57 (1.53 to 4.45) |
| S1 | mouse (MGI), MP:0004174 closure | 417 | 51/222 vs 18/195 | 2.76 (1.57 to 5.05) | 0.0002 / 0.0004 | 2.88 (1.65 to 5.22) |
| S2 | zebrafish strict, stable mutants | 158 | 12/97 vs 4/61 | 1.81 (0.61 to 6.34) | 0.1471 / 0.2943 | 1.87 (0.64 to 6.45) |
| S2b | zebrafish broad (any stage), stable mutants | 158 | 22/97 vs 8/61 | 1.75 (0.75 to 4.39) | 0.0999 / 0.1998 | 1.88 (0.82 to 4.67) |
| S2c-72h | zebrafish strict with 72 h body threshold | 158 | 21/97 vs 5/61 | 2.72 (1.05 to 8.16) | 0.0192 / 0.0383 | 2.89 (1.13 to 8.62) |
| S2c-720h | zebrafish strict with 720 h body threshold | 158 | 10/97 vs 4/61 | 1.45 (0.48 to 5.15) | 0.2603 / 0.5206 | 1.53 (0.51 to 5.39) |
| S2c-vertebral | zebrafish vertebral-column-only (no notochord) | 158 | 8/97 vs 3/61 | 1.62 (0.46 to 6.94) | 0.2304 / 0.4608 | 1.59 (0.47 to 6.65) |
| S3 | mouse IMPC X-ray screen | 170 | 2/90 vs 3/80 | not assessable (5 genes with the label (< 10)) | - | - |
| S4-zfish | zebrafish strict, all fish (morphants and F0 included) | 257 | 15/148 vs 7/109 | 1.50 (0.61 to 3.98) | 0.1902 / 0.3804 | 1.59 (0.66 to 4.16) |
| S4-zfish-broad | zebrafish broad, all fish (morphants and F0 included) | 257 | 65/148 vs 40/109 | 1.32 (0.79 to 2.21) | 0.1436 / 0.2873 | 1.35 (0.81 to 2.24) |
| S4-union | union with zebrafish all fish | 425 | 59/226 vs 25/199 | 2.31 (1.38 to 3.94) | 0.0006 / 0.0013 | 2.43 (1.47 to 4.10) |
| S7-union | union, one-to-one orthologues only | 416 | 54/224 vs 18/192 | 2.82 (1.61 to 5.13) | 0.0001 / 0.0002 | 3.02 (1.74 to 5.44) |
| S7-mouse | mouse (MGI), one-to-one orthologues only | 411 | 51/221 vs 15/190 | 3.20 (1.77 to 6.07) | 0.0000 / 0.0001 | 3.42 (1.91 to 6.45) |
| S7-zfish | zebrafish strict, one-to-one orthologues only | 109 | 9/66 vs 3/43 | 1.86 (0.54 to 7.93) | 0.1685 / 0.3370 | 1.91 (0.57 to 8.04) |
| S10-mouse | mouse (MGI), rows with PubMed ID only | 372 | 47/205 vs 16/167 | 2.72 (1.51 to 5.12) | 0.0004 / 0.0007 | 2.75 (1.53 to 5.16) |
| S10-union | union with mouse rows with PubMed ID only | 381 | 53/212 vs 20/169 | 2.40 (1.38 to 4.30) | 0.0008 / 0.0016 | 2.45 (1.42 to 4.35) |

Study-intensity models (S5):

| ID | Extra covariates | OR (95%) | p one-sided / two-sided |
|---|---|---|---|
| P | z_log_mouse_n_annotations+z_log_zfish_n_annotations | 2.36 (1.34 to 4.25) | 0.0013 / 0.0026 |
| S1 | z_log_mouse_n_annotations | 2.83 (1.58 to 5.28) | 0.0002 / 0.0004 |
| S2 | z_log_zfish_n_annotations | 1.40 (0.45 to 5.05) | 0.2835 / 0.5670 |

Reading:
- Mouse (S1) carries the result: 51 of 222 vs 18 of 195. It holds with one-to-one orthologues only (S7-mouse) and with
  published-report rows only (S10-mouse).
- Zebrafish strict (S2): 12 of 97 vs 4 of 61, same direction, not significant; minimal odds ratio detectable with 80% power at
  these margins is 3.5 (power at OR 2: 0.28). This is an underpowered null, not a replication and
  not a refutation.
- IMPC X-ray screen (S3), the only hypothesis-free label: NOT ASSESSABLE (2 of 90 vs 3 of 80; minimum 10 labelled genes).
  It does not corroborate the primary; its five events point, if anywhere, the other way.
- Power of the primary design: minimal detectable odds ratio 2.0 (80% power, two-sided 0.05, unadjusted 2 x 2).

### 5.5 Context (descriptive; label / characterised genes)
| Label | Intersection | AMC-only | Scoliosis-only | Background (protein-coding, on neither list) |
|---|---|---|---|---|
| union | 56/226 (24.8%) | 22/197 (11.2%) | 67/637 (10.5%) | 304/13263 (2.3%) |
| mouse_mgi | 51/223 (22.9%) | 18/197 (9.1%) | 41/626 (6.5%) | 225/13036 (1.7%) |
| zebrafish_strict | 12/97 (12.4%) | 4/62 (6.5%) | 27/231 (11.7%) | 80/2164 (3.7%) |
| zebrafish_broad | 22/97 (22.7%) | 8/62 (12.9%) | 53/231 (22.9%) | 233/2164 (10.8%) |
| mouse_impc_xray | 2/91 (2.2%) | 3/80 (3.8%) | 1/263 (0.4%) | 59/5638 (1.0%) |
| zebrafish_strict_all_fish | 15/148 (10.1%) | 7/110 (6.4%) | 44/383 (11.5%) | 156/4048 (3.9%) |

Random background (10,000 draws, seed 42; mean of the null and empirical upper-tail p, unmatched and publication-decile-matched):

| Label | Group | Observed | Unmatched null mean (p) | Publication-matched null mean (p) |
|---|---|---|---|---|
| union | intersection | 56 | 5.2 (0.0001) | 6.8 (0.0001) |
| union | amc_only | 22 | 4.5 (0.0001) | 5.6 (0.0001) |
| union | scoliosis_only | 67 | 14.6 (0.0001) | 18.6 (0.0001) |
| mouse_mgi | intersection | 51 | 3.8 (0.0001) | 5.2 (0.0001) |
| mouse_mgi | amc_only | 18 | 3.4 (0.0001) | 4.2 (0.0001) |
| mouse_mgi | scoliosis_only | 41 | 10.8 (0.0001) | 13.5 (0.0001) |
| zebrafish_strict | intersection | 12 | 3.6 (0.0005) | 3.5 (0.0002) |
| zebrafish_strict | amc_only | 4 | 2.3 (0.2048) | 2.3 (0.1992) |
| zebrafish_strict | scoliosis_only | 27 | 8.5 (0.0001) | 8.6 (0.0001) |
| mouse_impc_xray | intersection | 2 | 1.0 (0.2504) | 0.9 (0.2467) |
| mouse_impc_xray | amc_only | 3 | 0.8 (0.0497) | 0.8 (0.0510) |
| mouse_impc_xray | scoliosis_only | 1 | 2.8 (0.9440) | 2.8 (0.9406) |

All three list groups exceed background on the curated mouse label, including AMC-only genes (18 observed vs about 4 expected).
On the IMPC label no group clearly exceeds background. Exploratory Firth contrasts against background with publication count
(union label): intersection OR 10.8, AMC-only 4.4, scoliosis-only 4.0 (`background_contrasts_exploratory.csv`).

Mouse terms (genes with the term among characterised genes; a gene can carry several):

| MP term | Intersection | AMC-only | Scoliosis-only | Background |
|---|---|---|---|---|
| MP:0000069 kyphoscoliosis | 9 | 1 | 8 | 9 |
| MP:0000160 kyphosis | 39 | 10 | 27 | 140 |
| MP:0000161 scoliosis | 10 | 1 | 8 | 23 |
| MP:0000162 lordosis | 2 | 1 | 8 | 30 |
| MP:0004174 abnormal spine curvature | 12 | 9 | 10 | 73 |
| MP:0031253 lordokyphosis | 1 | 1 | 1 | 14 |

Agreement of the mouse and zebrafish strict labels (genes characterised in both):

| Universe | n | Both | Mouse only | Zebrafish only | Neither | Cohen kappa |
|---|---|---|---|---|---|---|
| amc_genes | 156 | 7 | 31 | 9 | 109 | 0.134 |
| all_list_genes | 376 | 8 | 49 | 33 | 286 | 0.042 |
| all_genes | 2313 | 9 | 113 | 107 | 2084 | 0.026 |

### 5.6 QA against the follow-up session's tables (not a test)
- Mouse: all 411 genes of `m8c2_mouse_labels_amc.csv` are characterised here; labels identical (66 positive, kappa 1.000).
  The 66 of 411 known before the design equals S7-mouse here (51 + 15 = 66 of 411).
- Zebrafish: 1,431 common genes; 57 positive in both, 35 only here, 1 only there (kappa 0.747). All 35 are explained by this
  step's wider strict rule (18 carry a notochord term; the rest qualify through a vertebral entity or the 168 h threshold; 25 of
  the 35 are also positive at the 720 h threshold). The one gene positive only there (HGNC:9082) is not positive under this
  step's broad rule either, i.e. it rests on an entity or quality this design excludes. No parsing error was found.

### 5.7 Interpretation and limits
- Among AMC genes with a characterised animal mutant, intersection genes carry a curated spine-curvature phenotype about twice
  as often as AMC-only genes, after adjustment for publication count, CDS length, tau and LOEUF, and after further adjustment
  for the number of phenotype annotations.
- This is an association between two curated annotations. The mouse label comes from literature curation, and a gene known
  for human scoliosis is more likely to be examined and annotated for spine phenotypes in mouse. Adjustment for publication and
  annotation counts reduces, and cannot remove, this dependence. The only hypothesis-free label (IMPC) is not assessable.
  The result is therefore NOT an independent validation of the human scoliosis label.
- The result is mouse-only. Zebrafish is underpowered and its labels agree weakly with mouse (kappa 0.13 among AMC genes).
- Mouse curvature is mostly kyphosis (39 of 51 intersection genes with a mouse label carry MP:0000160); the follow-up session
  reported that it mostly accompanies muscle or nerve phenotypes. The label may mark neuromuscular severity rather than a
  spine-specific mechanism. That was not tested here.
- AMC-only genes are 'not annotated with scoliosis in the 2021 catalogue', not verified negatives; they also exceed background
  on the mouse label. Misclassified AMC-only genes would bias the contrast toward the null.
- Not done by design: no test of chondrocyte or osteoblast specificity (rule R2); follow-up tests cited, not rerun.

## 6. Deviations

- D1 (procedure). A cell was held by the platform safety check (section 4). Handled by asking the user; resubmitted once after
  approval. No result had been seen.
- D2 (code, before the first join, no result seen). After the approved cell, `m17.py` and `modelorg.py` were edited: a pandas
  dtype call (`fillna(False).astype(bool)` replaced by `.eq(True)`; identical output, verified by comparing the label tables),
  and the column names of the follow-up tables in the QA function (`m_spine`, `f_strict`; only `hgnc_id` and the label column
  are read; `in_A` and all predictor columns are never read). No definition of section 1 was touched.
- D3 (design wording, S6). The random-background draws are simulated with hypergeometric variates (per publication decile for
  the matched version) instead of drawing gene indices; the distribution of the count is identical (tested against gene-level
  draws and the exact hypergeometric tail). No decile bin needed sampling with replacement.
- D4 (design wording, S11). 'Observed margins' for the power calculation = observed group sizes with the pooled label share
  used as the AMC-only rate.
- D5 (design wording, S6). Background publication counts come from the M0 function `covariates.pubmed_counts()` joined by
  Entrez ID; the exploratory background contrasts use only that covariate, as stated in 1.8.
- D6 (scope). `HMD_HumanPhenotype.rpt` and `MGI_PhenotypicAllele.rpt` were downloaded and are cached but not used: orthology
  comes from `HGNC_AllianceHomology.rpt` (1.3) and all allele classes count (1.4).
- D7 (source coverage, not a choice made here). ZFIN's curated orthology table covers 2,738 of 5,378 zebrafish genes with
  stable-mutant phenotypes (5.1). Ensembl Compara or Alliance orthology was not added because the design fixed the source.
  Zebrafish counts are provisional lower bounds.
- D8 (source content). ZFIN's gene-level file contains abnormal statements only (stated in 1.6): zebrafish 'characterised' =
  at least one abnormal statement. IMPC `statistical-results-ALL.csv.gz` (567 MB) was not used; the procedure-completeness
  report supplies the X-ray denominator.
- D9 (post hoc, descriptive, after results). Three tabulations were added after the first run and are reported as descriptive
  only: source of the union label by species and partition (5.2), exclusions and median annotation counts by partition (5.1),
  and the breakdown of the zebrafish disagreement with the follow-up table (5.6). None is a test; none changed any definition.
- No existing repository file was modified except `data/raw/MANIFEST.json` (through the fetch adapter).
- No new package. `modelorg.py` imports `certifi` (already present as a dependency of `requests`; listed in
  `requirements_m11.txt`). `requirements_m17.txt` records this.

## 7. Files

- Code: `src/amc_sc/modelorg.py` (sources, parsers, label rules), `src/amc_sc/m17.py` (runner), `tests/test_m17.py` (33 tests).
- Reusable: `data/processed/m17_model_organism_spine_labels.parquet` (19,309 genes keyed by `hgnc_id`; per species:
  characterised, annotation count, spine-curvature flags, terms, orthologue IDs, one-to-one flag; no list-membership column).
- Results (`results/m17/`): `m17_primary_test.json`, `contrasts.csv`, `amc_gene_labels.csv`, `group_proportions.csv`,
  `random_background.csv`, `background_contrasts_exploratory.csv`, `mouse_term_breakdown.csv`, `species_agreement.csv`,
  `power.json`, `followup_label_agreement.csv`, `term_sets_and_sources.json`, `m17_summary.json`.
- Inputs added: `data/external/followup/m8c2_mouse_labels_amc.csv` (SHA-256 1ccae26d2c7445f539ef6b3b4e9c10ad0c6ce665c9533b83db95cd94a227ccd7),
  `data/external/followup/xs_zebrafish_labels.csv` (SHA-256 df821b0df41b0cfd9864ba8bb4d3d7e54999fb4f698f0622148145314dca87ff); QA only.
- Raw cache: 17 files, 197 MB, all in `m17_raw_cache.tar` (nothing left out); manifest entries in
  `data/raw/MANIFEST_m17_entries.json` (`modelorg.manifest_entries()` falls back to it when `MANIFEST.json` lacks them).
- Merge note for the lead: add the 17 entries to `data/raw/MANIFEST.json`; the runner needs `ncbi/gene2pubmed.gz` and the HGNC
  file from the M0 cache; `run()` regenerates `results/m17/*` and the label parquet byte-identically (tested, offline).
