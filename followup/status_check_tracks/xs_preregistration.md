# Track C (xs_) — cross-species link between contracture genes and spinal curvature: pre-registration

Written 2026-11-30T05:27:59Z (UTC), before any zebrafish or mouse outcome was joined to a human gene, to the AMC list or to a
predictor, and before any mouse co-annotation class was tabulated for any gene.
Research analysis only; results will not be validated for clinical use and imply no clinical recommendation.

## 1. Question
Part 1 (zebrafish, data not used before in this project). A post hoc mouse result (M8-C2, PH1) found that orthologues of AMC
(arthrogryposis multiplex congenita) genes show spine curvature more often than orthologues of other disease genes
(66 of 413 vs 142 of 4,223; adjusted OR 4.57). Is this reproduced in zebrafish mutants?
Part 2 (mouse, kit data). Among disease genes whose mouse orthologue shows spine curvature, do AMC-list genes more often carry a
muscle or neuromuscular co-phenotype than other curvature genes (a mechanism typology)?

## 2. Sources (sha256)
ZFIN data reports of 28 Nov 2026 (downloaded 2026-11-30 from https://zfin.org/downloads; file choice taken from the column
documentation on that page; TLS verified with the Mozilla root store because the sandbox bundle lacks the SSL.com 2022 root):
- `phenoGeneCleanData_fish.txt` ("Phenotype of Zebrafish Genes": gene-attributed abnormal phenotype statements with Fish ID, stages, publication).
- `fish_components_fish.txt` (per fish: gene, affector ID; affector prefix ZDB-ALT = genomic feature (mutant allele or transgenic insertion),
  ZDB-MRPHLNO = morpholino, ZDB-CRISPR / ZDB-TALEN = injected reagent, i.e. F0 'crispant').
- `human_orthos.txt` ("Manually curated Human and Zebrafish Orthology": ZFIN ID, human symbol, Entrez Gene ID, HGNC ID, evidence).
- `stage_ontology.txt` (ZFS stage hours). `phenotype_fish.txt` + `pheno_environment_fish.txt` (experimental conditions; used only to
  keep statements observed in control conditions).
- `genotype_features.txt`: downloaded and inspected (headers only); not used.
- ZFA anatomy ontology `zfa.obo` (data-version releases/2026-07-16) and PATO `pato.obo` (releases/2026-10-01), via the ZFIN-linked
  purl.obolibrary.org (redirects to the ontologies' GitHub releases).
- Kit (AMC-SC analysis kit, 2026-11-30): covariates, harmonized gene sets (in_A), HPO v2026-09-01, MGI/HMD/mp.obo, Firth code.
- `raw/fish_components_fish.txt` sha256 cb8815cafbdef080776db86a4a7e3bed1968268347b43a75ea2c3943042c0331
- `raw/genotype_features.txt` sha256 57dd64d84d4b8f6ff690296c23540c7c58ee30fc4fcf5d03b39f8aa7c1fd803e
- `raw/human_orthos.txt` sha256 911fd085d1954c608383a9754ce03c42014b4581b701b94c155ef46c81453c0f
- `raw/pato.obo` sha256 951ca3dc2f0821ab56f46c240836cab1719c789dc79508cbec32e6f99cb8174e
- `raw/phenoGeneCleanData_fish.txt` sha256 d065259fd9fad433743d539e86a1c4d019c5fad6b1e2adc016713be9f04dd10e
- `raw/stage_ontology.txt` sha256 5be4ad7a51ee159098497a22c17819d04a19025c22078f0161f87c9aa557299c
- `raw/zfa.obo` sha256 ee378cb00699a69d8b6fb7c608041ae11db97f0caab5570d63982a9a2d18ee25
- `kit/tables/genomewide_covariates.parquet` sha256 4256891164136fbe86017e2b8aebceafb18f4c9c3d988de216aace1e9c55cb4f
- `kit/tables/genomewide_specificity.parquet` sha256 1f7ea2088d87d919c98543d7dead949ecad8a7d047ac946f80431708d0912fbc
- `kit/tables/harmonized_gene_sets.parquet` sha256 259d8fbaa967934778fb5b5a377d06a2d36f5ac849b3d19c862f9a33c427735a
- `kit/hgnc/hgnc_complete_set.txt` sha256 46b83736ec351f15e22331575dce2f08416c5233765b26a08c65e6b42e56b651
- `kit/hpo/genes_to_phenotype.txt` sha256 507a17bff9c49e6329fbd88b1f91734fa7e9fdea5c06304044c0892eb6ab248c
- `kit/mouse/MGI_GenePheno.rpt` sha256 4110aea768a59530fc37c7fc2175e7cfec59871f4d9c9ba294443f8db865c56d
- `kit/mouse/HMD_HumanPhenotype.rpt` sha256 d6841bfaba0c09340d6ed651c2f0ead136fb067eb5b42aff10ab8ef0840c1226
- `kit/mouse/mp.obo` sha256 0ddebb807d9a030de7dea8f366c977faf1e92148aae59f318b51262368e67740
- `kit/amc_kit.py` sha256 09e363a620df83728fbaa6e5d1f8881dcddf7282cf8db4e978035b488252825d
- `kit/stats.py` sha256 2814961544f180acddf3564caaf96c65df8f68a3d694f8097bba04d247205a80
- `raw/pheno_environment_fish.txt` sha256 f9f91f4c62936f8a121b88e58df6a2d427d79004b012cb752dd0224583bd15d7
- `raw/phenotype_fish.txt` sha256 1f7741f8cc5888545094b5aaeb95bf827c3a26bc093f9256ada1d2f2db7085a5

## 3. Zebrafish evidence filter (morpholino exclusion)
A gene-phenotype statement counts as PRIMARY evidence if, in that fish, the gene is affected by a genomic feature (ZDB-ALT) and the
fish contains no morpholino, CRISPR or TALEN reagent, and the statement (fish, entity, quality, stages, publication) was recorded in at
least one environment whose ZECO conditions are only 'standard conditions', 'control conditions' or 'generic control'.
Morpholino-only and morpholino-plus-mutant evidence is excluded from the primary analysis; F0 crispants are excluded from the primary
analysis and added back in S4; morpholinos are added back only in S5. Before writing this: 13,374 fish-gene pairs are allele-only,
6,704 morpholino-only, 3,294 morpholino in a transgenic-reporter background, about 850 F0 CRISPR/TALEN; 68 of 98,200 allele-only
statements occur only under non-control conditions.

## 4. Outcome term lists (fixed from ZFIN term frequencies alone)
Curvature qualities Q (PATO): PATO:0000406 curved; PATO:0000617 bent; PATO:0000967 undulate; PATO:0001466 curved rostral; PATO:0001467 curved caudal; PATO:0001468 curved dorsal; PATO:0001469 curved ventral; PATO:0001592 increased curvature; PATO:0001594 arched; PATO:0001649 curved lateral; PATO:0001787 rotational curvature; PATO:0001798 kinked; PATO:0001848 asymmetrically curved; PATO:0001989 sinuous; PATO:0002049 lateral and rotional curvature; PATO:0002164 curved medial; PATO:0104353 reflexed.
Not counted: decreased curvature, normal curvature, splayed, domed, flattened, compressed, upturned, recurved, retrorse/antrorse.
Statement entity = Affected Structure 1 superterm or subterm.

**STRICT (spinal curvature of the vertebral column / axial skeleton, post-embryonic).** A primary-evidence statement with quality in Q and
(a) entity in the vertebral column subtree (ZFA:0001559 and all is_a / part_of descendants, 95 terms, e.g. vertebra, centrum,
neural/hemal arch, Weberian apparatus, rib) or ZFA:0000317 postcranial axial skeleton itself, at any stage; or
(b) superterm whole organism ZFA:0001094, trunk ZFA:0001115, post-vent region ZFA:0001117, male organism ZFA:0000242 or female organism
ZFA:0000303, with no subterm or an axis subterm (BSPO:0000010, BSPO:0000013, BSPO:0000016, BSPO:0001001, BSPO:0000071, BSPO:0000072,
ZFA:0000092), and a known start stage at or after Larval:Days 14-20 (>= 336 h post fertilisation; by then the vertebral column has formed,
so whole-body curvature reflects spinal curvature). Stage 'Unknown' never counts for (b).
Scoliosis-type terms are covered by curved lateral, rotational curvature, lateral and rotational curvature, asymmetrically curved, kinked.

**BROAD (embryonic curved or bent body axis, trunk, tail or notochord; known to be non-specific).** A primary-evidence statement with quality
in Q, superterm in {whole organism, trunk, post-vent region, male/female organism, axis ZFA:0000092} or the notochord subtree
(ZFA:0000135 notochord; ZFA:0001670 notochord posterior region; ZFA:0005744 notochord outer sheath cell; ZFA:0005746 notochord inner cell), subterm empty or an axis subterm or a notochord term, and a known start stage before 72 h (embryonic periods up to Hatching:Pec-fin).

Zebrafish-level marginal counts read before writing (protein-coding ZFIN genes with primary-evidence phenotypes, before any human join):
5,338 genes; STRICT 117 (98 through component (a)); BROAD 230; both 23.

## 5. Universe (primary)
HGNC-approved protein-coding genes (locus_group 'protein-coding gene') whose Entrez ID appears in HPO genes_to_phenotype.txt
(any row) or that are on the AMC list (in_A), with at least one ZFIN-curated zebrafish orthologue (human_orthos.txt joined on HGNC ID)
that has at least one primary-evidence phenotype statement, and complete M0 covariates (kit design()). Genes without such an orthologue
are 'not assessed', not 'no phenotype'. Counts read before writing (no outcome): 1,431 genes with complete covariates, 158 of them AMC;
1,062 with a one-to-one orthologue (109 AMC).

## 6. Variables
- y = STRICT in any co-orthologue (primary-evidence statements only).
- Predictor: in_A (AMC-list membership; harmonized set). The scoliosis list (in_S) is not used as a predictor or covariate.
- Covariates: z_log_cds, z_log_pubmed, z_tau, z_loeuf (z-scored within the analysed set, kit design()) and zebrafish annotation depth
  z(log10(1 + D)), D = number of distinct statements (subterm, superterm, quality, entity-2 subterm, entity-2 superterm) of primary
  evidence over all co-orthologues, excluding every 'axial curvature' statement (quality in Q or curled/coiled, on the STRICT, BROAD or
  notochord entities above, any stage).

## 7. PRIMARY TEST (exactly one)
Firth-penalized logistic regression (kit `firth_logistic`) of y on intercept + 5 covariates + in_A. **One-sided test of OR > 1 for in_A,
alpha 0.05**; one-sided p = p/2 if beta > 0 else 1 - p/2, from the penalized likelihood-ratio p; OR with 95% Wald interval.
'Supported' = one-sided p < 0.05. 'Not supported' otherwise.
**'Not assessable'** if any of: fewer than 500 genes; fewer than 30 genes with y = 1; fewer than 50 AMC genes; fewer than 5 events among
AMC genes or fewer than 5 among other genes; the Firth fit fails to converge.
Design power (simulation, seed 42, n = 1,431 with 158 AMC, no covariates, Wald one-sided): for a baseline of 2% / 4% / 6% the power is
0.48 / 0.62 / 0.73 at OR 2, 0.83 / 0.96 / 0.99 at OR 3, >= 0.98 at OR 4.57.

## 8. Controls (do not decide the result)
Same universe and covariates; depth excludes the outcome's own statements.
- Positive control: any primary-evidence statement on the ZFA musculature system subtree (ZFA:0000548, is_a/part_of) excluding terms
  whose name matches cardi|myocard|smooth|heart|pericardial. Expected OR > 1 (AMC genes are enriched for muscle genes).
- Negative controls: liver subtree (ZFA:0000123) and pigment cell subtree (ZFA:0009090). Expected: not OR > 1.

## 9. Secondary analyses (uncorrected, labelled secondary)
- S1: BROAD outcome, primary model (specificity check). If OR(BROAD) is as large as OR(STRICT), the STRICT result cannot be read as
  specific to the spine.
- S2: within AMC genes of the universe that are in the limb atlas: M8 composite K (mean of limb z skeletal myocyte and
  tenocyte/fibroblast, z-scored) -> STRICT; covariates 4 M0 + depth. One-sided OR > 1. Not assessable if < 100 genes or < 20 events.
- S3: one-to-one orthologues only (human HGNC ID with exactly one ZFIN gene and that gene with exactly one HGNC ID), primary model.
- S4: evidence including F0 CRISPR/TALEN crispants (morpholinos still excluded); universe, outcome and depth recomputed.
- S5: evidence including morpholinos (all evidence classes); universe, outcome and depth recomputed.
- S6: STRICT component (a) only (vertebral column / axial-skeleton entities).
- S7: primary model without the depth covariate. S10: unadjusted (intercept + in_A).
- S8: primary model plus a BROAD indicator (does AMC membership predict spinal curvature beyond embryonic body curvature?).
- S9: comparison group restricted to genes on neither Latypova list (scoliosis-list genes not on the AMC list removed).
Secondary tests use the same 'not assessable' rules as the primary, except S2 (above).

## 10. Part 2 — mouse curvature typology (pre-registered Part 2 test; reported separately from the primary)
Universe: protein-coding genes with an HPO annotation (genes_to_phenotype, any row) or on the AMC list, with a one-to-one mouse orthologue
(kit one_to_one(), Entrez join) that has >= 1 single-marker MGI_GenePheno row; curvature genes = orthologue annotated to MP:0004174 or a
descendant (kit mouse_gene_sets, alt IDs mapped). Unlike M8-C2 PH1, no limb-atlas requirement.
Co-annotation classes (flags, not exclusive; terms found by name in mp.obo; class membership counts terms in the class or its is_a descendants):
- muscle: descendants of MP:0002108 abnormal muscle morphology and MP:0002106 abnormal muscle physiology, minus the subtrees of
  MP:0000767, MP:0010630, MP:0005330, MP:0004215, MP:0005595, MP:0010154, MP:0003221, MP:0003567, MP:0005503, MP:0030802, MP:0010290, MP:0012413 (smooth, cardiac, cardiomyocyte, vascular, sphincter, tendon, tumour-incidence terms) and minus any term whose
  name matches `cardi|heart|myocard|smooth|vascular|sphincter|uter|bladder|gastro|esophag|intestin|detrusor|tendon|aort|arter|vein|tumor` (318 terms).
- neuromuscular junction, motor neuron or peripheral nerve: descendants of MP:0002752 abnormal somatic nervous system morphology,
  MP:0001053 abnormal neuromuscular synapse morphology, MP:0000937 abnormal motor neuron morphology, MP:0000958 peripheral nervous system
  degeneration, MP:0004220 abnormal peripheral nervous system regeneration, MP:0005403 abnormal nerve conduction, MP:0001106 abnormal
  Schwann cell morphology, MP:0002651 abnormal sciatic nerve morphology (396 terms).
- connective tissue or tendon: descendants of MP:0005503 abnormal tendon morphology, MP:0030802 abnormal tendon physiology, MP:0005504
  abnormal ligament morphology, every term named '... collagen fibril morphology' or '... elastic fiber morphology', and joint laxity;
  cochlear 'spiral ligament' terms removed (45 terms).
- vertebral or skeletal malformation other than curvature: descendants of MP:0005508 abnormal skeleton morphology minus the MP:0004174
  branch and minus the connective-tissue class (1282 terms); sub-flag 'vertebral' = descendants of MP:0004703 abnormal
  vertebral column morphology minus the same.
- none of these.
Curvature type flags: kyphosis (MP:0000160 and descendants: kyphoscoliosis, lordokyphosis), scoliosis (MP:0000161 and descendants),
lordosis (MP:0000162 and descendants); 'unspecified' if only MP:0004174.
Output: `xs_mouse_curvature_typology.csv`, one row per curvature gene.
**Part 2 test:** among curvature genes, y2 = muscle or neuromuscular/motor/peripheral-nerve flag; Firth logistic of y2 on intercept +
z(log10(1 + D2)) + in_A, D2 = distinct MP terms of the orthologue excluding the curvature branch, MP:0002169 and all muscle and neuro
class terms. One-sided OR > 1, alpha 0.05. Not assessable if < 15 AMC curvature genes, < 15 other curvature genes, or fewer than 10
genes with y2 = 1 or with y2 = 0. Secondary (uncorrected): + four M0 covariates (complete cases); muscle alone; neuro alone; class
proportions with Wilson 95% intervals for both groups (descriptive).

## 11. Deliberately not computed (R5)
No contrast between intersection genes and AMC-only genes (the `partition` column, or in_S within in_A) on any zebrafish, mouse or IMPC
label is computed or inspected. That is another session's pre-specified test.

## 12. Interpretation limits fixed now
- ZFIN and MGI annotations are curated from the literature. Animal models are made preferentially for human disease genes and examined
  for the human phenotype; AMC genes, being contracture genes with known musculoskeletal effects, may be examined for body shape more
  often. The publication and depth covariates absorb this only partly. ZFIN has no systematic vertebral screen comparable to IMPC.
- Zebrafish spinal curvature has many causes (muscle weakness, notochord sheath defects, cerebrospinal-fluid flow / Reissner fibre,
  bone mineralisation); it is a proxy for, not the same trait as, human scoliosis.
- Mutants that die as embryos cannot show post-embryonic curvature, so STRICT is under-ascertained for embryonic-lethal genes.
- Teleost genome duplication: a human gene may have two zebrafish co-orthologues (two chances); S3 checks this.
- A supported primary result would show that the AMC-curvature association recurs in a second species; it would not identify a mechanism
  and would apply to the curated AMC list only.

## 13. What had been looked at before writing
Kit README, amc_kit.py, stats.py; M8-C2 pre-registration, results and script (including the PH1 counts 66/413 vs 142/4,223 and PH2
IMPC counts 4/159 vs 58/5,213); the M8-C1 summary in the task. ZFIN downloads page and column documentation; file headers and row counts;
affector-type counts per fish; ZFIN term frequencies of qualities on vertebral-column entities and of entities carrying curvature
qualities, with their stage distribution (zebrafish genes only); the environment table; the zebrafish-level marginal outcome counts in
section 4; the universe counts in section 5 (no outcome); MP term names and class sizes; the power simulation. No outcome was joined to a
human gene, the AMC list or a predictor, and no mouse co-annotation was tabulated for any gene, before this file was saved.
