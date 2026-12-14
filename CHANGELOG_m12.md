# CHANGELOG_m12 — Step M12: structure and biochemistry, the M3 spatial test with submission-level labels

Tags: **[DECISION]** a choice made; **[CAVEAT]** a limitation on interpretation; **[FAILURE]** something that did not
run or a source that was unreachable; **[DEVIATION]** a change after the design was logged.
This file belongs to step M12 only; `CHANGELOG_RESEARCH.md`, `README.md` and `paper/` are not edited by this step.

## 1. Design, logged 2026-11-30T01:25:30Z (UTC), before any allele-level label was built, counted or joined to a coordinate

### 1.0 What had been looked at when this section was written
- `CHANGELOG_m3.md` and the M3 code (`clinvar.py`, `structure3d.py`, `m3.py`). From M3 it is known that MYH3 has 43
  retained pathogenic / likely pathogenic single amino-acid substitutions at 40 residue positions, and that the M3
  disease-level HPO rule labelled 23 of them scoliosis-positive and 20 unlabelled. M3 reported no count per MYH3
  disease entity and no MYH3 spatial statistic.
- The **vocabulary** of ClinVar condition names and identifiers of the five hub genes in the cached
  `variant_summary` extract (distinct name / identifier strings only: no counts, no link to alleles or positions).
- HPO `phenotype.hpoa` disease names and inheritance terms (aspect I) of those OMIM identifiers; `hp.obo` term
  names and parents of the HPO roots used below.
- UniProt entries of the five hubs: the DISEASE comments (acronym, name, MIM number) and the number of
  `Natural variant` features per entry (MYH3 28, PIEZO2 11, RYR1 204, FBN2 45, TNNI2 1). No variant description was read
  except the single TNNI2 feature, printed to learn the JSON layout.
- The layout of a ClinVar VCV XML record, learned from a record of another gene (VariationID 7105, CFTR).
- MedGen record of MIM 178110 (uid 401232, CUI C1867440), to verify how "DA8" is identified (see 1.2).
- Network probes (section 3). No submission-level record of a hub gene had been retrieved.

### 1.1 Question and data sources
- **Question.** Do alleles with different skeletal outcomes occupy different regions of the same protein?
- **Allele universe.** The 448 ClinVar pathogenic / likely pathogenic single amino-acid substitutions retained by M3
  (`results/m3/variant_coordinates.parquet`: MYH3, PIEZO2, RYR1, FBN2, TNNI2), with the M3 residue mapping (including
  the PIEZO2 MANE-to-UniProt renumbering), the M3 AlphaFold DB v6 coordinates and the M3 distance rules (distances
  only inside one fragment model for PIEZO2, RYR1 and FBN2). Nothing in the M3 selection is changed.
- **Submission-level source.** ClinVar full records (VCV XML) through NCBI E-utilities `efetch` (`db=clinvar`,
  `rettype=vcv`, `is_variationid`), one record per VariationID, for (a) the 448 M3 alleles and (b) every MYH3
  single amino-acid substitution of the cached `variant_summary` extract on GRCh38 irrespective of classification
  (975 VariationIDs; needed only for sensitivity analysis S1g). Stored as gzipped JSON lines of raw XML through the
  fetch adapter. If `efetch` is unreachable, the bulk `submission_summary.txt.gz` (407,673,688 bytes) is the fallback
  (stream-filtered); if neither is retrievable, the step is "not assessable".
- **Per submission (SCV) the following are read:** accession, submitter, record status, the submitter's own germline
  classification, the Disease-type traits of the SCV's trait set (names and cross-references), ClinVar's
  `TraitMapping` of the SCV to MedGen concepts, `ModeOfInheritance`, per-observation origin, affected status,
  zygosity counts (`Homozygote`, `SingleHeterozygote`, `CompoundHeterozygote`, `VariantAlleles`), HPO-coded
  Finding traits, and PubMed citations.
- **MedGen-to-OMIM/Orphanet cross-references** are taken from ClinVar itself: the condition groups of `PhenotypeIDS`
  in the cached `variant_summary` extract (one group lists MedGen, MONDO, OMIM and Orphanet identifiers of the same condition).
- **Literature-derived labels.** UniProtKB `Natural variant` features of the five entries (curated from the cited
  case reports; description "in <ACRONYM>", acronym resolved to a MIM number through the DISEASE comments of the
  same entry). For MYH3 alleles of either class, the cited PubMed IDs are looked up in Europe PMC; where an
  open-access full text is retrievable, the presence of the protein change in the text (three-letter or
  one-letter notation) is checked and recorded (`verified_in_fulltext`). No allele is added from memory, and no
  allele is added by hand. No patient-level data were supplied by the user.
- **Inheritance of an entity**: HPO `phenotype.hpoa` aspect-I annotation of the OMIM record (HP:0000006 autosomal
  dominant, HP:0000007 autosomal recessive).

### 1.2 Class definitions for MYH3 (identifiers verified in ClinVar / MedGen / HPO, not taken from memory)
- **Vertebral-fusion class (F).** A condition belongs to F if it carries one of:
  OMIM:178110, Orphanet:65743, MedGen:C1867440, MONDO:0008338 (contractures, pterygia, and spondylocarpotarsal fusion
  syndrome 1A, CPSFS1A); OMIM:618469, MedGen:C5193114, MONDO:0020746 (contractures, pterygia, and variable skeletal
  fusions syndrome 1B, CPSFS1B); OMIM:272460, Orphanet:3275, MedGen:C1848934, MONDO:0010094 (spondylocarpotarsal
  synostosis syndrome); or, when a submitted condition has no identifier at all, if its name (lower case, trimmed)
  equals one of: "contractures, pterygia, and spondylocarpotarsal fusion syndrome 1a", "contractures, pterygia,
  and spondylocarpotarsal fusion syndrome 1b", "contractures, pterygia, and variable skeletal fusions syndrome 1a",
  "contractures, pterygia, and variable skeletal fusions syndrome 1b", "spondylocarpotarsal fusion syndrome 1a",
  "spondylocarpotarsal fusion syndrome 1b", "spondylocarpotarsal synostosis syndrome", "arthrogryposis, distal,
  type 8", "distal arthrogryposis type 8", "multiple pterygium syndrome, autosomal dominant",
  "autosomal dominant multiple pterygium syndrome".
- **[DECISION] DA8.** The task lists DA8 as a possible distal-arthrogryposis entity "as applicable". In MedGen,
  "Distal arthrogryposis type 8 / DA8, formerly" is a synonym of C1867440 = MIM 178110 = CPSFS1A. DA8 is therefore
  the same entity as CPSFS1A and belongs to class F, not to class D. No separate DA8 identifier exists in the ClinVar
  vocabulary of MYH3.
- **[DECISION] OMIM:272460** (spondylocarpotarsal synostosis syndrome, the FLNB entity) occurs in the MYH3 condition
  vocabulary. It is by definition a vertebral-fusion entity and is included in F. Sensitivity S1a removes it.
- **Distal-arthrogryposis class (D).** OMIM:193700, Orphanet:2053, MedGen:C0265224, MONDO:0008675 (Freeman-Sheldon
  syndrome, DA2A); OMIM:618436, MedGen:C5193098, MONDO:0032751 (DA2B3); OMIM:601680, Orphanet:1147, MedGen:C5193014,
  MONDO:0020820 (DA2B1); MedGen:C1834523, MONDO:0011128 (Sheldon-Hall syndrome, Orphanet:1147); OMIM:108120,
  Orphanet:1146, MedGen:C6022280, MONDO:0007157 (DA1A); or, for a condition without any identifier, the names
  "freeman-sheldon syndrome", "arthrogryposis, distal, type 2a", "distal arthrogryposis type 2a", "sheldon-hall
  syndrome", "arthrogryposis, distal, type 2b", "distal arthrogryposis type 2b", "arthrogryposis, distal, type
  2b3", "distal arthrogryposis type 2b3", "distal arthrogryposis type 2b1", "arthrogryposis, distal, type 2b1",
  "arthrogryposis, distal, type 1a", "distal arthrogryposis type 1a".
- **Not in either class** (too unspecific to state a skeletal outcome): "Distal arthrogryposis" (Orphanet:97120,
  MedGen:C0265213, OMIM:PS108120, HP:0005684), "Arthrogryposis multiplex congenita" (Orphanet:1037), "Arthrogryposis
  syndrome" (Orphanet:109007), "Arthrogryposis", "not provided", "not specified", "MYH3-related disorder",
  "Inborn genetic diseases" and every other condition. Sensitivity S1c adds the group "Distal arthrogryposis" to D.
- **Which submissions count.** Current SCVs of the allele whose own germline classification is exactly
  "Pathogenic", "Likely pathogenic" or "Pathogenic/Likely pathogenic" (case-insensitive). The conditions of an SCV
  are the identifiers the submitter gave on its Disease-type traits, the MedGen concepts ClinVar mapped the SCV to
  (`TraitMapping`), and the OMIM / Orphanet / MONDO identifiers ClinVar lists for those MedGen concepts.
- **Allele class.** `vertebral_fusion` = at least one counting SCV with an F condition and none with a D condition;
  `distal_arthrogryposis` = at least one with a D condition and none with an F condition; `both` = F and D
  conditions among the counting SCVs (in one SCV or in different SCVs); `unlabelled` = neither.
- **[DECISION] Alleles submitted under both classes** are labelled `both` and are **excluded** from the primary
  test (fixed before any count). Sensitivity S1b counts them as `vertebral_fusion`.
- **Units.** Unique UniProt residue positions. A position that carries a `vertebral_fusion` allele and a
  `distal_arthrogryposis` allele is excluded (counted and reported). Positions carrying only `both` or `unlabelled` alleles do not enter.

### 1.3 PRIMARY TEST (one test)
- **Statement.** In MYH3, residue positions of alleles submitted under vertebral-fusion entities and positions of
  alleles submitted under distal-arthrogryposis entities are farther apart in the AlphaFold model than their
  separation along the sequence explains.
- **Statistic.** The M3 residual statistic `T_sep_3d_resid` (`amc_sc.structure3d.spatial_test`, unchanged): pairwise
  C-alpha distances between the tested positions are regressed by OLS on log(1 + |i - j|); the statistic is the mean
  between-class residual minus the mean within-class residual (both classes pooled). Model AF-P11055-F1, version 6.
- **P-value.** Label permutation over the tested positions (class sizes fixed), 10,000 permutations, seed 42,
  **one-sided upper tail**, p = (1 + #{T_perm >= T_obs}) / (B + 1). Pre-stated direction: T_obs above the
  permutation null (greater 3D separation between classes than within).
- **Effect and interval.** Effect = `T_sep_3d_resid` in angstrom. 95% interval = delete-one-position jackknife:
  the statistic (including the residual regression) is recomputed with each position left out,
  SE = sqrt((n-1)/n * sum (T_(-i) - mean T_(-i))^2), interval = T_obs +/- 1.959964 SE. The standardized effect
  z = (T_obs - mean of the permutation null) / SD of the null is reported next to it.
- **Inclusion.** All positions of class F or D under 1.2; no pLDDT filter, no review-status filter.
- **Minimum sample size.** At least 5 unique positions in each class after exclusions; otherwise the primary test
  is **"not assessable"** and no p-value is computed.
- **Outcome rule.** "supported" = raw p < 0.05 (upper tail); "not supported" = assessable and p >= 0.05. The
  p-value is not corrected here.
- **Covariates.** The M0 gene-level covariates (publication count, CDS length, tau, LOEUF) do not apply: the test is
  within one protein between alleles, not a contrast of intersection genes against AMC-only genes. `covariate_adjusted = false`.

### 1.4 Secondary analyses (all p-values uncorrected and labelled secondary; none decides the outcome)
- **S1, MYH3 sensitivity runs of the primary contrast** (same statistic and rule, each with its own seed):
  (a) F restricted to CPSFS1A/1B (OMIM:272460 removed); (b) `both` alleles counted as `vertebral_fusion`;
  (c) the group condition "Distal arthrogryposis" added to D; (d) positions with pLDDT >= 70 only;
  (e) all current SCVs count, whatever their own classification; (f) ClinVar labels united with UniProt
  literature-derived labels (UniProt variants "in CPSFS1A / CPSFS1B" = F, "in DA2A / DA2B3" = D; an allele with
  conflicting labels between or within sources = `both`); (g) exploratory: all MYH3 single amino-acid
  substitutions of ClinVar irrespective of aggregate classification, an SCV counting unless its own classification
  is "Benign", "Likely benign" or "Benign/Likely benign"; (h) dominant entities only: CPSFS1A (OMIM:178110 and its
  identifiers) against D, i.e. with CPSFS1B and OMIM:272460 (the recessive entities) removed.
- **S2.** For the primary set: the other M3 statistics (`T_sep_3d`, `T_sep_seq`, `T_nn_3d`, `T_nn_seq`, domain
  chi-square) and the class-by-domain table (UniProt features, M3 priority rule).
- **S3, inheritance and zygosity.** Per allele: inheritance of each entity (HPO aspect I), submitter-stated mode of
  inheritance, zygosity counts, origin. Class-by-inheritance table for MYH3. **Rule fixed now:** the spatial
  contrast is called "separable from a recessive-versus-dominant contrast" only if S1h is assessable (at least 5
  positions per class among dominant entities); otherwise "not separable with these data".
- **S4, the other hubs (PIEZO2, RYR1, FBN2, TNNI2) and MYH3: phenotype-term classes at submission level.**
  Phenotype terms of an SCV = HPO identifiers on Finding-type traits of its observations and of its own trait
  set, plus Finding-type trait names that equal an HPO term name exactly (case-insensitive). Using the M3 roots,
  an SCV has a *scoliosis term* if any term is HP:0002650 (Scoliosis) or a descendant, and a *contracture term* if
  any term is HP:0002804 or HP:0001371 or a descendant. Counting SCVs as in 1.2. Allele phenotype-term class:
  `scoliosis_recorded` = at least one counting SCV with a scoliosis term; `contracture_without_scoliosis` = at
  least one counting SCV with a contracture term and no counting SCV with a scoliosis term; `no_terms` otherwise.
  Contrasts per protein, y = 1 for the scoliosis side: (strict) `scoliosis_recorded` vs
  `contracture_without_scoliosis`; (wide) M3 label `scoliosis_positive` minus the `contracture_without_scoliosis`
  alleles vs `contracture_without_scoliosis`. Same statistic, permutation scheme and 5-position minimum; class
  counts are reported for all five proteins whether or not a test is assessable. For MYH3 the number of alleles
  with a vertebral-fusion term (HP:0002948 or a descendant) is also reported.
- **S5, exploratory entity-level analogue in PIEZO2** (recessive loss-of-function entity against dominant
  entities): OMIM:617146 (distal arthrogryposis with impaired proprioception and touch; MedGen:C4310692,
  MONDO:0014941) against OMIM:114300 (DA3, Gordon; MedGen:C0220666, MONDO:0007252, Orphanet:376), OMIM:108145
  (DA5; MedGen:C1862472, MONDO:0007158, Orphanet:1154) and OMIM:248700 (Marden-Walker; MedGen:C0796033,
  MONDO:0009564, Orphanet:2461); same rules as 1.2 and 1.3, y = 1 for OMIM:617146. For RYR1, FBN2 and TNNI2 no
  entity-level contrast is defined (their vocabularies contain no pair of entities that differ by a stated spinal outcome).
- **Reusable output for M21:** `data/processed/m12_allele_labels.parquet`.

### 1.5 Caveats fixed in advance
- **[CAVEAT]** AlphaFold models are single-chain predictions (no dimer, no light chains, no actin, no filament).
- **[CAVEAT]** A ClinVar submission condition is an entity name chosen by the submitter, not an examined phenotype;
  absence of a scoliosis term in a submission is not absence of scoliosis in the carrier.
- **[CAVEAT]** In MYH3 the classes are confounded with inheritance (CPSFS1B recessive; DA entities and CPSFS1A dominant); see S3 for the rule that decides what can be said.

## 2. Decisions and deviations after the design was logged

### 2.1 Clarifications made before any allele label was inspected and before any statistic was computed (2026-11-30, 01:26-01:47 UTC)
- **[DECISION]** Storage of the ClinVar records. The design says "through the fetch adapter". `efetch` needs a POST
  with an identifier list, so the records are downloaded by `amc_sc.clinvar_scv.build_vcv_cache` (retry loop, block
  detection and failure log of the adapter) and registered in the manifest with `fetch.register_local`, as M3 did for
  its E-utilities extract. 1,380 of 1,380 requested records were returned (2026-11-30T01:32:01Z).
- **[DECISION]** S1c identifiers. The ClinVar condition group "Distal arthrogryposis" also carries MONDO:0019942
  (seen in the vocabulary, omitted from the text of 1.2); it is part of the group list used by S1c.
- **[DECISION]** Full-text verification covers the papers cited by UniProt **and** the papers cited by the counting
  ClinVar submissions of MYH3 alleles of either class (23 PubMed IDs). The design sentence was ambiguous about the
  second group. This was decided after the Europe PMC lookups of the five UniProt-cited papers had been seen (none
  with a retrievable full text) and before any allele label was looked at or any statistic computed; the list of
  PubMed IDs was assembled by code from the label table without displaying it. Verification adds no allele and
  changes no label.

### 2.2 Changes made after the primary result and S1a-S1h had been seen
- **[DEVIATION]** (results seen: yes; reason below; decides nothing) **S1i, "single-class submissions".** All five MYH3
  alleles labelled `both` owe that label to one submission each that lists conditions of both classes at once (three
  from one laboratory that lists every MYH3 entity, one each from two other laboratories); no allele has an F-only
  submission and a D-only submission. Such a submission carries no class information. S1i ignores submissions that
  list both classes and labels the allele from its remaining counting submissions. It is reported as
  **post hoc exploratory** in `myh3_contrasts.csv`.

- **[DEVIATION]** (results seen: yes; presentation only; no label, count or statistic changes) **Display names.** The
  first run showed empty condition names where a submitter had given only an identifier. `scv_conditions.parquet`
  now shows ClinVar's MedGen name of the condition in that case. Names are never used for matching when an
  identifier exists, and the display name is not used for matching at all.
- **[DEVIATION]** (results seen: yes; presentation only) `class_counts_by_protein.csv`: rows of schemes that are
  not defined for a protein were removed, and the pre-specified count of alleles with a vertebral-fusion HPO term
  (design 1.4, S4) was added as rows of that table.

### 2.3 Not done
- **[FAILURE]** An inspection cell that would have printed the descriptions of the UniProt `Natural variant` features
  of MYH3 (a manual check of the description parser) was held by the platform safety check and was not retried in
  any form. The parser is covered by a SYNTHETIC unit test and by invariants on the real entries (every resolved
  acronym is a DISEASE acronym of the entry; reference residues match the sequence); the unresolved first tokens
  are listed per variant in `uniprot_literature_alleles.csv` (`unresolved_tokens`) and were not reviewed by eye.
- No case-level allele was curated by hand from papers; no patient-level data were available.

## 3. Data sources and network log

| Source | Host | Outcome |
|---|---|---|
| ClinVar VCV XML, E-utilities `efetch` (`db=clinvar`, `rettype=vcv`) | eutils.ncbi.nlm.nih.gov | probe 200 (record of another gene, 2026-11-30T01:21:57Z); 1,380 records retrieved 01:28-01:32Z; `clinvar/m12_vcv_hub_alleles.jsonl.gz` (2,179,062 bytes) |
| ClinVar `submission_summary.txt.gz` (fallback) | ftp.ncbi.nlm.nih.gov | HEAD 200, 407,673,688 bytes, last modified Sun, 22 Nov 2026 23:46:18 GMT; **not downloaded** (fallback not needed) |
| MedGen record of MIM 178110 (uid 401232) | eutils.ncbi.nlm.nih.gov | 200; synonyms include "Distal arthrogryposis type 8" and "DA8, formerly" (used for decision 1.2; not cached as a pipeline input) |
| Europe PMC search (core records) | www.ebi.ac.uk | 200 for 23 of 23 PubMed IDs |
| Europe PMC `fullTextXML` | www.ebi.ac.uk | 12 of the 23 papers have a PMC identifier; 7 full texts retrieved; **5 answered HTTP 500 on every attempt** (PMC4481580, PMC4544753, PMC4570285, PMC5117933, PMC5992117), logged in `data/raw/fetch_failures.jsonl`; 11 papers have no PMC full text |
| PMC through E-utilities `efetch` (`db=pmc`), one probe for PMC4570285 | eutils.ncbi.nlm.nih.gov | 200, front matter only ("The publisher of this article does not allow download"); not used, not cached |
| Cached from M0-M3 (no new download) | | `variant_summary` extract of the five GeneIDs (bulk file of 23 Nov 2026, SHA-256 `1d910abf...`), HPO v2026-09-01, UniProtKB JSON entries, AlphaFold DB v6 models, Ensembl MANE proteins |

- No host was blocked; `request_network_access` was not needed. The 459 MB ClinVar bulk file was not re-downloaded.
- New raw files: 33, 3,165,048 bytes in total, all in `m12_raw_cache.tar` and listed in
  `data/raw/MANIFEST_m12_entries.json`. Free disk space before downloads: 61 GB.
- ClinVar state: the 448 VCV records were last updated between 2022-04-25 and 2026-11-22; all 448 M3 alleles are
  still pathogenic or likely pathogenic in the aggregate classification of their VCV record.
- No package was added (`requirements_m12.txt` is not needed).

## 4. Results

### 4.1 Submission-level labels
- 448 alleles, 1,677 submissions, of which 1,288 are current and carry the submitter's own pathogenic or likely
  pathogenic classification. MYH3: 43 alleles, 79 submissions, all 79 counting.
- No class assignment of a MYH3 allele rests on a name-only match (every matching condition has an identifier).
- MYH3 classes (primary rule): `vertebral_fusion` 7 alleles at 7 positions, `distal_arthrogryposis` 11 alleles at 11
  positions, `both` 5 alleles at 4 positions, `unlabelled` 20. No position carries alleles of both classes.
  - vertebral_fusion: p.F287V, p.T333R, p.Q1075P (CPSFS1A, OMIM:178110, dominant entity); p.P682Q, p.E701D, p.F834S
    (CPSFS1B, OMIM:618469, recessive entity); p.F645C (spondylocarpotarsal synostosis, OMIM:272460, recessive entity).
  - distal_arthrogryposis: p.T178I, p.S261F, p.Y387C, p.D462E, p.E467V, p.Y502D, p.P542T, p.P601R, p.V699D, p.G769A, p.V825D.
  - both: p.K235E, p.M516T, p.Y583S, p.R672H, p.R672C (see 2.2).
- UniProt (literature-derived): 24 MYH3 single-residue variants, 14 in DA2A / DA2B3, 4 in CPSFS1A, 6 without a
  disease acronym; 9 of them are also among the 43 ClinVar alleles. UniProt lists no CPSFS1B variant. Where both
  sources label an allele they never contradict each other (ClinVar `both` vs UniProt DA for p.Y583S, p.R672H, p.R672C).
- Full-text verification (58 MYH3 alleles of ClinVar or UniProt; 32 in a class): printed in a retrieved cited full
  text for 4 (p.T178I, p.Y583S, p.R672C, p.R672H); **no cited full text retrievable for 28**; none checked and absent.
  The papers cited for the vertebral-fusion alleles (PMID 18470895, 25741870, 25957469, 27381093, 29314551,
  29805041; p.F645C has no citation) have no full text in the open-access subset, so **no vertebral-fusion allele could be verified against a full text**; their labels rest on
  ClinVar submissions and UniProt curation.

### 4.2 PRIMARY TEST (MYH3, vertebral-fusion vs distal-arthrogryposis positions)
- n = 18 unique positions (7 vertebral-fusion, 11 distal-arthrogryposis); model AF-P11055-F1 v6.
- `T_sep_3d_resid` = **+0.19 angstrom**, jackknife 95% interval **-11.76 to +12.15**; z against the permutation null
  = 0.05; **one-sided permutation p = 0.409** (10,000 permutations, seed 42).
- **Outcome: not supported** (assessable; p >= 0.05). The p-value is raw; the lead applies Benjamini-Hochberg.
- Mean C-alpha distance between classes 48.4 angstrom, within classes 47.8 angstrom. An independent recomputation from
  the PDB file (explicit loops, another random stream, 20,000 permutations) gives T = 0.1937 and p = 0.407.
- **[CAVEAT]** Power. With 18 positions the interval spans about 12 angstrom on either side; the test can exclude only
  a large separation. "Not supported" is not evidence that the two classes share one region.
- Domain table (primary positions): myosin motor domain 5 vertebral-fusion and 10 distal-arthrogryposis positions;
  unannotated segment after the motor domain 1 and 1; coiled coil 1 and 0.

### 4.3 Secondary analyses for MYH3 (uncorrected p-values, labelled secondary; none decides the outcome)

| Analysis | positions F / D | `T_sep_3d_resid` (jackknife 95% interval), angstrom | p residual | p 3D | p sequence | p domain |
|---|---|---|---|---|---|---|
| primary | 7 / 11 | +0.19 (-11.76 to +12.15) | 0.409 | 0.353 | 0.220 | 0.682 |
| S1a CPSFS1A/1B only | 6 / 11 | +1.87 (-12.78 to +16.51) | 0.276 | 0.254 | 0.182 | 0.429 |
| S1b `both` counted as fusion | 11 / 11 | -1.77 (-5.37 to +1.82) | 0.870 | 0.961 | 0.615 | 1.000 |
| S1c group "Distal arthrogryposis" added to D | 7 / 12 | -1.07 (-10.65 to +8.52) | 0.549 | 0.532 | 0.323 | 0.705 |
| S1d pLDDT >= 70 | 6 / 9 | -1.09 (-14.49 to +12.31) | 0.571 | 0.391 | 0.154 | 0.681 |
| S1e any submission | 7 / 11 | +0.19 (-11.76 to +12.15) | 0.405 | 0.350 | 0.221 | 0.690 |
| S1f ClinVar united with UniProt | 8 / 17 | -1.31 (-10.55 to +7.94) | 0.567 | 0.325 | 0.022 | 0.113 |
| S1g exploratory, all missense, not benign | 19 / 74 | -2.09 (-8.79 to +4.61) | 0.689 | 0.737 | 0.709 | 0.934 |
| S1h dominant entities only | 3 / 11 | not assessable | | | | |
| S1i post hoc, single-class submissions | 7 / 13 | +3.26 (-10.81 to +17.33) | 0.193 | 0.192 | 0.181 | 0.425 |

- No analysis gives a residual p below 0.05. S1e equals the primary run because every MYH3 submission counts.
- In S1f the sequence-separation statistic is nominally significant (p = 0.022, one of the 36 secondary p-values shown
  in this table, uncorrected) while the 3D residual is not (p = 0.567): where the classes differ, they differ by position
  along the chain, not by 3D position beyond it. This is an exploratory observation.
- S1g uses 975 MYH3 single amino-acid substitutions of any classification (19 / 78 / 22 / 856 alleles fusion / DA /
  both / unlabelled); most are variants of uncertain significance named after the test indication.

### 4.4 Inheritance and zygosity (S3)
- Vertebral-fusion class: 3 alleles under the dominant entity CPSFS1A (no zygosity recorded), 4 alleles under
  recessive entities (CPSFS1B, spondylocarpotarsal synostosis); 3 of these 4 are recorded as compound heterozygous
  and 2 carry the submitter statement "autosomal recessive inheritance". Distal-arthrogryposis class: 11 alleles,
  all under dominant entities; 2 carry the statement "autosomal dominant inheritance", 2 are recorded as single heterozygotes.
- **Separability (rule fixed in 1.4):** S1h (CPSFS1A against D) has 3 fusion positions and is not assessable, so the
  spatial contrast **is not separable from a recessive-versus-dominant (loss-versus-dominant) contrast with these
  data**. Four of the seven fusion positions come from recessive entities.
- Zygosity and mode of inheritance are recorded for a minority of submissions; absence of a record is not information.

### 4.5 The other hubs (S4, S5)

| Protein | scoliosis term recorded (alleles / positions) | contracture term without scoliosis term | no HPO terms | strict contrast | wide contrast |
|---|---|---|---|---|---|
| FBN2 | 2 / 2 | 0 / 0 | 88 / 59 | not assessable | not assessable (54 vs 0 positions) |
| MYH3 | 1 / 1 | 4 / 3 | 38 / 36 | not assessable | not assessable (19 vs 3) |
| PIEZO2 | 1 / 1 | 1 / 1 | 24 / 21 | not assessable | not assessable (12 vs 0; one shared position excluded) |
| RYR1 | 2 / 2 | 6 / 6 | 272 / 193 | not assessable | assessed: 90 vs 5 positions |
| TNNI2 | 0 / 0 | 1 / 1 | 8 / 6 | not assessable | not assessable (4 vs 1) |

- RYR1, wide contrast (M3 scoliosis-positive alleles against alleles with a contracture term and no scoliosis term):
  90 vs 5 positions, 1,738 of 4,465 pairs inside a common fragment, `T_sep_3d_resid` = -5.97 angstrom (jackknife 95%
  interval -14.31 to +2.38), p = 0.861 (secondary, uncorrected).
- No allele of any hub has a vertebral-fusion term (HP:0002948 or a descendant) on a counting submission.
- **[CAVEAT]** HPO-coded phenotype terms exist on counting submissions of 41 of 448 alleles, and a scoliosis or
  contracture term for 18. A contracture term without a scoliosis term
  means that the submitter did not list scoliosis; the M3 entity-level label of all 12 such alleles is
  scoliosis-positive. This class is therefore a weak proxy and the counts are the main result.
- S5, PIEZO2 entity-level analogue: recessive entity (OMIM:617146) 3 alleles at 3 positions, dominant entities
  (DA3, DA5, Marden-Walker) 13 alleles at 10 positions, `both` 2 alleles at 1 position: **not assessable**.

## 5. Caveats
- **[CAVEAT]** AlphaFold models are monomer predictions: no myosin dimer, light chains, actin interface or thick
  filament; for PIEZO2, RYR1 and FBN2 distances exist only inside one 1,400-residue fragment model.
- **[CAVEAT]** ClinVar submission conditions are entity-level and chosen by the submitter. They are confounded with
  inheritance in MYH3 (4.4). Only single amino-acid substitutions enter; truncating and splice alleles, frequent
  among the recessive fusion alleles, have no single residue position.
- **[CAVEAT]** DA8 is the former name of CPSFS1A (OMIM:178110) and is counted in the vertebral-fusion class.
- **[CAVEAT]** The jackknife interval of a pairwise statistic is approximate; its standard error (6.1 angstrom) is
  larger than the SD of the permutation null (3.9 angstrom).
- **[CAVEAT]** The VCV records were retrieved on 2026-11-30; the allele set is the M3 selection from the bulk file of
  23 Nov 2026. All 448 alleles are present and still pathogenic / likely pathogenic.
- The M0 covariates are not used: no contrast of intersection genes against AMC-only genes is made in this step.

## 6. Outputs and gate
- `results/m12/`: `m12_primary_test.json`, `myh3_contrasts.csv`, `myh3_primary_positions.csv`,
  `myh3_class_by_domain.csv`, `myh3_class_by_inheritance.csv`, `myh3_alleles_clinvar_uniprot.csv`,
  `myh3_all_missense_labels.csv`, `hub_secondary_contrasts.csv`, `class_counts_by_protein.csv`,
  `allele_inheritance_zygosity.csv`, `uniprot_literature_alleles.csv`, `scv_conditions.parquet`, `m12_sources.json`.
- `data/processed/m12_allele_labels.parquet` (458 rows: the 448 M3 alleles and 10 UniProt-only alleles of MYH3 and
  PIEZO2 that carry a class): gene, HGNC ID, UniProt accession, protein change, UniProt residue, ClinVar variation
  ID, class label (`entity_class`, with the ClinVar and UniProt components), phenotype-term class, M3 label, source
  condition identifiers, inheritance and zygosity fields. For RYR1, FBN2 and TNNI2 `entity_class` is `not_defined`.
- New code: `src/amc_sc/clinvar_scv.py`, `src/amc_sc/uniprot_variants.py`, `src/amc_sc/m12.py`,
  `tests/test_m12.py`. No existing file was changed except `data/raw/MANIFEST.json` (33 entries added through the
  adapter; delivered as `data/raw/MANIFEST_m12_entries.json`) and `data/raw/fetch_failures.jsonl` (7 lines appended by the adapter: the Europe PMC HTTP 500 answers; delivered as
  `data/raw/fetch_failures_m12_entries.jsonl`).
- `amc_sc.m12.run()` uses no network (tested with every `requests` entry point disabled) and regenerates the 13
  result files and the label table byte for byte. `amc_sc.m12.build_raw()` is the only function that downloads.
- Gate: `python scripts/gate.py m12` -> 31 tests, 0 failures, 0 errors, 0 skipped, gate passed = True
  (about 10 s; record in `results/gates/m12.json`). Tests cover: identifier normalisation; disjoint class lists and DA8 placement; every
  class identifier present in ClinVar's own condition groups; VCV parsing, condition assembly, name fallback and
  counting rules on a SYNTHETIC record; label truth tables; HPO term classes; UniProt parsing (SYNTHETIC entry) and
  invariants on the real entries; full-text matcher; position table rules; residual statistic and jackknife against
  explicit-loop implementations and against `structure3d.spatial_test`; assessability rule; detection of a planted
  SYNTHETIC separation and calibration under SYNTHETIC random labels; cache coverage; reproduction of the M3 residue
  mapping for all 448 alleles; brute-force recomputation of every MYH3 class from the submission table and of the
  primary statistic from the PDB file; schemas; outcome rule of the primary record; design time stamp earlier than
  the retrieval of the ClinVar records; manifest hashes; offline byte-for-byte reproducibility. No test asserts an
  empirical outcome.
