# DATA_ACCESS_PACKAGE - controlled human exome / genome cohorts (step M30)

Status: DRAFT for a collaborating principal investigator. Nothing has been submitted, registered or sent, and nobody has been contacted. No controlled-access data were requested, downloaded or processed. Research information only; nothing here is clinical or treatment guidance.

## 1. Who applies, and what the code author can receive

- The project's user has no institutional route (no PI with an eRA Commons account, no Signing Official, no NIST SP 800-171 environment). The request must therefore be made by a collaborating PI at an eligible institution, who becomes the Approved User (F06, F07).
- The user's role is code author: the pre-specified analysis (CHANGELOG_m30.md section 0.4) and the pipeline `amc_sc.m30_pipeline`, tested on SYNTHETIC data only. The user does not access the data.
- Under the Data Use Certification (version of January 25, 2025, for all seven studies; F13), data and data derivatives may not be given to anyone not named in the approved request without written NIH approval (F10); external collaborators must be approved independently (F08, F11); data may move within a collaboration only if every member is an Approved User through their own institution (F12). Unless NIH or the DAC agree otherwise, the user would see only published results.
- Candidate collaborators: the shortlist and draft first message in [COLLABORATOR_OUTREACH.md]({{artifact:58094780-a9b7-485a-a800-158e1c35337f}}) (built for experimental collaborators, nobody contacted). One shortlisted name, Christina A. Gurnett, is listed in the dbGaP study files as PI of phs001677 and co-investigator of phs001410 (GapExchange XML). Whether a study's own investigators could run the code on their data under their own approvals is for them and their IRB to decide; this package does not assume it.
- Earlier draft superseded by this package: [DATA_ACCESS_REQUESTS.md]({{artifact:71123235-f97c-4f14-afd9-730036726f2e}}).

## 2. Verified cohorts (public dbGaP study files and NCBI E-utilities; `results/m30/cohorts.csv`)

| phs | accession_latest | title | data_types | n_participants | participants_by_consent | dac | access_route |
|---|---|---|---|---|---|---|---|
| phs001410 | phs001410.v2.p2 | Kids First: Pediatric Research Project on Adolescent Idiopathic Scoliosis | SNP array; WGS | 598 | c1 HMB=578; c2 DS-MUS-SKEL-IRB=20 | NCI (NCI) | dbGaP data access request; sequence data through the Kids First Data Resource Portal (analysis on CAVATICA) |
| phs001677 | phs001677.v1.p1 | Adolescent Idiopathic Scoliosis (AIS) 1000 Exomes Study | WES | 1093 | c2 DS-IMD-IRB=668; c3 DS-SCOID-IRB=425 | NIAMS (NIAMS) | dbGaP data access request; download through dbGaP Authorized Access |
| phs000693 | phs000693.v7.p3 | University of Washington Center for Mendelian Genomics (UW-CMG) | WES | not stated | every consent group lists 0 participants in the current configuration | National Human Genome Research Institute (NHGRI) | dbGaP data access request; individual-level data on AnVIL |
| phs000711 | phs000711.v7.p2 | Baylor Hopkins Center for Mendelian Genomics (BH CMG) | WES | 2445 | c2 HMB-NPU=1665; c3 HMB-IRB-NPU=780 | National Human Genome Research Institute (NHGRI) | dbGaP data access request; download through dbGaP Authorized Access |
| phs003047 | phs003047.v5.p4 | NHGRI GREGoR Consortium: Genomics Research to Elucidate the Genetics of Rare Disease | WES; WGS | 12292 | c1 HMB=3073; c2 GRU=9219 | National Human Genome Research Institute (NHGRI) | dbGaP data access request; individual-level data on AnVIL |
| phs000204 | phs000204.v1.p1 | Genetic Analysis of Limb Malformation Disorders: Freeman Sheldon Syndrome Exome Sequencing Study (LMD-FSS) | WES | 3 | c1 GRU=3 | National Heart, Lung, and Blood Institute DAC (NHLBI) | dbGaP data access request; download through dbGaP Authorized Access |
| phs000655 | phs000655.v3.p1 | Genetics of Inherited Muscle Disease | WES; WGS | 708 | c1 GRU=420; c2 DS-NMD=109; c3 HMB=179 | National Human Genome Research Institute (NHGRI) | dbGaP data access request; download through dbGaP Authorized Access |

Principal investigators (GapExchange XML), notes and unverified items, per cohort:

- **phs001410** (phs001410.v2.p2; named in task). PI(s): Jonathan Rios, PhD (UT Southwestern Medical Center, Texas Scottish Rite Hospital for Children, Dallas, TX, USA). Families with inherited adolescent idiopathic scoliosis (curves >= 20 degrees) and relatives [GX]. Trusted-partner study: limited phenotype data in dbGaP; all whole-genome sequence and phenotype data through the Kids First Data Resource Center [RN]. Affection status: 281 affected, 104 non-affected, 213 unknown; 167 probands [VS]. The E-utilities index still holds v1.p1 with 300 participants [EU]; the study files hold v2.p2 with 598 [SR]. Not verified: Number of participants with WGS on the Kids First portal (portal not read; login-gated); whether the portal applies the same consent groups; whether SNP-array data (AFFY 6.0 in the v1 E-utilities record) are part of v2. Aim 1: 281 affected is below the M26 minimum of 1,000 cases; a family-based design would be needed and is not part of the M26 statistic. Sources: https://ftp.ncbi.nlm.nih.gov/dbgap/studies/phs001410/phs001410.v2.p2/GapExchange_phs001410.v2.p2.xml ; https://ftp.ncbi.nlm.nih.gov/dbgap/studies/phs001410/phs001410.v2.p2/manifest/Study_Report.phs001410.GMKF_AIS.v2.p2.MULTI.pdf ; https://ftp.ncbi.nlm.nih.gov/dbgap/studies/phs001410/phs001410.v2.p2/release_notes/Release_Notes.phs001410.GMKF_AIS.v2.p2.MULTI.pdf ; https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gap&id=1723518 ; study page https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs001410.v2.p2
- **phs001677** (phs001677.v1.p1; named in task). PI(s): Christina A. Gurnett, MD, PhD (Washington University in St Louis, St Louis, MO, USA); Matthew B. Dobbs, MD (Washington University in St Louis, St Louis, MO, USA). Case Set: unrelated Caucasian individuals with moderate or severe spinal curvature having onset in childhood or adolescence, no congenital scoliosis or known underlying disorder [GX]. SCOLIOSIS_TYPE severe 881, moderate 212 [VS]. Exome capture IDT xGen Exome Research Panel v1.0 [EU]. Genotype VCFs and SRA exomes in dbGaP for 668 (c2) and 425 (c3) subjects [RN]. Not verified: The study has NO controls: Aim 1 needs an external control exome set with a compatible consent, ideally the same capture kit and joint calling (not identified here). Number of exomes passing QC. DS-SCOID-IRB (425) is limited to idiopathic-scoliosis research; whether the DAC accepts the AMC-gene framing under DS-IMD-IRB and DS-SCOID-IRB is the DAC's decision. Sources: https://ftp.ncbi.nlm.nih.gov/dbgap/studies/phs001677/phs001677.v1.p1/GapExchange_phs001677.v1.p1.xml ; https://ftp.ncbi.nlm.nih.gov/dbgap/studies/phs001677/phs001677.v1.p1/manifest/Study_Report.phs001677.Scoliosis_1000Exomes.v1.p1.MULTI.pdf ; https://ftp.ncbi.nlm.nih.gov/dbgap/studies/phs001677/phs001677.v1.p1/release_notes/Release_Notes.phs001677.Scoliosis_1000Exomes.v1.p1.MULTI.pdf ; https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gap&id=1909339 ; study page https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs001677.v1.p1
- **phs000693** (phs000693.v7.p3; named in task). PI(s): Debbie Nickerson, PhD (University of Washington, Seattle, WA, USA); Mike Bamshad, MD (University of Washington, Seattle, WA, USA); Suzanne Leal, PhD (Baylor College of Medicine, Houston, TX, USA). Mendelian-genomics centre. Current configuration v7.p3 lists 0 participants in every distribution set; individual-level data (raw sequence, VCF, phenotypes) are available on AnVIL [RN, SR]. The v5 release added whole-exome data for a total of 1,439 subjects [RN]. E-utilities disease list (v5.p1) names Arthrogryposis, Distal arthrogryposis type 2B, Freeman-Sheldon Syndrome, Multiple Pterygium Syndrome, Autosomal Dominant, and Marden-Walker Syndrome [EU]. Not verified: Current participant numbers per consent group (on AnVIL; AnVIL dataset pages not read); number of arthrogryposis families and whether scoliosis is annotated per participant; whether WGS exists in addition to WES. Sources: https://ftp.ncbi.nlm.nih.gov/dbgap/studies/phs000693/phs000693.v7.p3/GapExchange_phs000693.v7.p3.xml ; https://ftp.ncbi.nlm.nih.gov/dbgap/studies/phs000693/phs000693.v7.p3/manifest/Study_Report.phs000693.MendelianGenomics_UW.v7.p3.MULTI.pdf ; https://ftp.ncbi.nlm.nih.gov/dbgap/studies/phs000693/phs000693.v7.p3/release_notes/Release_Notes.phs000693.MendelianGenomics_UW.v7.p3.MULTI.pdf ; https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gap&id=1591015 ; study page https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs000693.v7.p3
- **phs000711** (phs000711.v7.p2; named in task). PI(s): David Valle, MD (Johns Hopkins School of Medicine, Baltimore, MD, USA); James Lupski, MD, PhD (Baylor College of Medicine, Houston, TX, USA). Mendelian-genomics centre. Whole-exome data: 954 subjects in c2 HMB-NPU and 468 in c3 HMB-IRB-NPU; phenotype subjects 1,665 and 780 [RN]. AFFECTION_STATUS affected 1,429, unaffected 906, unknown 109 [VS]. NPU: use limited to not-for-profit organisations [SR]. Not verified: Number of arthrogryposis families: the draft's '89-family arthrogryposis cohort' comes from a paper's accession statement and is not stated in any official file read here; the only arthrogryposis term in the E-utilities disease list is 'Arthrogryposis, Renal Dysfunction, And Cholestasis' [EU]. Scoliosis annotation per participant. Sources: https://ftp.ncbi.nlm.nih.gov/dbgap/studies/phs000711/phs000711.v7.p2/GapExchange_phs000711.v7.p2.xml ; https://ftp.ncbi.nlm.nih.gov/dbgap/studies/phs000711/phs000711.v7.p2/manifest/Study_Report.phs000711.MendelianGenomics_BaylorHopkins.v7.p2.MULTI.pdf ; https://ftp.ncbi.nlm.nih.gov/dbgap/studies/phs000711/phs000711.v7.p2/release_notes/Release_Notes.phs000711.BH_CMG.v7.p2.MULTI.pdf ; https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gap&id=1725459 ; study page https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs000711.v7.p2
- **phs003047** (phs003047.v5.p4; named in task). PI(s): Susanne May, PhD (University of Washington, Seattle, WA, USA); Richard Gibbs, PhD (Baylor College of Medicine, Houston, TX, USA); James Lupski, PhD, MD (Baylor College of Medicine, Houston, TX, USA); Jennifer Posey, PhD (Columbia University, New York, NY, USA); Anne O'Donnell-Luria, PhD, MD (Broad Institute, Cambridge, MA, USA); Heidi Rehm, PhD (Broad Institute, Cambridge, MA, USA); Michael Talkowski, PhD (Broad Institute, Cambridge, MA, USA); Eric Vilain, PhD, MD (University of California Irvine, Irvine, CA, USA); Stephen Montgomery, PhD (Stanford University, Stanford, CA, USA); Matthew Wheeler, PhD, MD (Stanford University, Stanford, CA, USA); Jon Bernstein, PhD, MD (Stanford University, Stanford, CA, USA); Chia-Lin Wei, PhD (University of Washington, Seattle, WA, USA); Evan Eichler, PhD (University of Washington, Seattle, WA, USA); Mike Bamshad, MD (University of Washington, Seattle, WA, USA). GREGoR. Absent from the E-utilities db=gap index (esearch count 0), present in the dbGaP study files as v5.p4 (version 5 released 2026-05-05) [RN]: this resolves the draft's 'not found, unverified'. Subjects/samples: HMB 3,073/3,180; GRU 9,219/12,003 [RN]. Short- and long-read genome and exome sequencing, transcriptomics and other data on AnVIL via dbGaP application [GX]. Not verified: Number of participants with arthrogryposis or scoliosis (not in public dbGaP files; the GREGoR data webpage was not read); per-participant phenotype coding (HPO) on AnVIL. Sources: https://ftp.ncbi.nlm.nih.gov/dbgap/studies/phs003047/phs003047.v5.p4/GapExchange_phs003047.v5.p4.xml ; https://ftp.ncbi.nlm.nih.gov/dbgap/studies/phs003047/phs003047.v5.p4/manifest/Study_Report.phs003047.GREGoR.v5.p4.MULTI.pdf ; https://ftp.ncbi.nlm.nih.gov/dbgap/studies/phs003047/phs003047.v5.p4/release_notes/Release_Notes.phs003047.GREGoR.v5.p4.MULTI.pdf ; study page https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs003047.v5.p4
- **phs000204** (phs000204.v1.p1; found by search). PI(s): Michael Bamshad, MD (University of Washington, Seattle, WA, USA). Exome sequences of individuals with Freeman-Sheldon syndrome (distal arthrogryposis) [GX]; 3 subjects [SR, RN]. Not verified: Too small for any aim (3 participants); listed for completeness. Sources: https://ftp.ncbi.nlm.nih.gov/dbgap/studies/phs000204/phs000204.v1.p1/GapExchange_phs000204.v1.p1.xml ; https://ftp.ncbi.nlm.nih.gov/dbgap/studies/phs000204/phs000204.v1.p1/manifest/Study_Report.phs000204.Exome_FreemanSheldon.v1.p1.MULTI.pdf ; https://ftp.ncbi.nlm.nih.gov/dbgap/studies/phs000204/phs000204.v1.p1/release_notes/Release_Notes.phs000204.Exome_FreemanSheldon.v1.p1.MULTI.pdf ; https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gap&id=195297 ; study page https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs000204.v1.p1
- **phs000655** (phs000655.v3.p1; found by search). PI(s): Stacey Gabriel (The Broad Institute, Boston, MA, USA). Neuromuscular disorders including congenital myopathy, muscular dystrophies and arthrogryposis, with some unaffected parents and siblings [GX]. Version 3: whole-exome, whole-genome and RNA sequencing (SRA) and VCFs [RN]. Participants: GRU 420, DS-NMD 109, HMB 179 [SR]. Not verified: Number of arthrogryposis patients; scoliosis annotation; whether data have moved to AnVIL (not stated in the files read). Sources: https://ftp.ncbi.nlm.nih.gov/dbgap/studies/phs000655/phs000655.v3.p1/GapExchange_phs000655.v3.p1.xml ; https://ftp.ncbi.nlm.nih.gov/dbgap/studies/phs000655/phs000655.v3.p1/manifest/Study_Report.phs000655.Inherited_MuscleDisease.v3.p1.MULTI.pdf ; https://ftp.ncbi.nlm.nih.gov/dbgap/studies/phs000655/phs000655.v3.p1/release_notes/Release_Notes.phs000655.Inherited_MuscleDisease.v3.p1.MULTI.pdf ; https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gap&id=1492137 ; study page https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs000655.v3.p1

The cohort search (E-utilities db=gap, ten terms, all pages) screened 103 studies; the screen with the reason for each decision is `results/m30/cohort_search_screen.csv`.

## 3. Aims and consent fit (pre-check by fixed rules; the DAC decides; `results/m30/consent_groups.csv`)

- Aim 1: replicate the M26 statistic (rare pLoF burden for scoliosis, AMC genes versus genes matched on CDS length and LOEUF; calibrated by case-label permutation).
- Aim 2: intersection versus AMC-only genes (AMC-only = not annotated with scoliosis, which is not 'no scoliosis').
- Aim 3: allelic series within MYH3, PIEZO2, RYR1, FBN2, TNNI2.

| phs | consent_group | code | participants | fit_aim1 | fit_aim3 |
|---|---|---|---|---|---|
| phs001410 | c0 | NRUP | - | not available | not available |
| phs001410 | c1 | HMB | 578 | fits | fits |
| phs001410 | c2 | DS-MUS-SKEL-IRB | 20 | fits [conditions: IRB] | fits [conditions: IRB] |
| phs001677 | c2 | DS-IMD-IRB | 668 | fits [conditions: IRB] | fits [conditions: IRB] |
| phs001677 | c3 | DS-SCOID-IRB | 425 | fits [conditions: IRB] | fits [conditions: IRB] |
| phs000693 | c1 | GRU | 0 | fits | fits |
| phs000693 | c2 | DS-EP | 0 | does not fit | does not fit |
| phs000693 | c8 | DS-BAV-IRB-PUB-RD | 0 | does not fit | does not fit |
| phs000693 | c9 | HMB | 0 | fits | fits |
| phs000693 | c21 | DS-HFA | 0 | does not fit | does not fit |
| phs000693 | c27 | DS-NBIA | 0 | does not fit | does not fit |
| phs000693 | c28 | HMB-IRB | 0 | fits [conditions: IRB] | fits [conditions: IRB] |
| phs000693 | c30 | GRU-IRB | 0 | fits [conditions: IRB] | fits [conditions: IRB] |
| phs000693 | c34 | DS-BDIS | 0 | does not fit | does not fit |
| phs000693 | c35 | DS-CHDEF | 0 | does not fit | does not fit |
| phs000711 | c0 | NRUP | - | not available | not available |
| phs000711 | c2 | HMB-NPU | 1665 | fits [conditions: NPU] | fits [conditions: NPU] |
| phs000711 | c3 | HMB-IRB-NPU | 780 | fits [conditions: IRB, NPU] | fits [conditions: IRB, NPU] |
| phs003047 | c1 | HMB | 3073 | fits | fits |
| phs003047 | c2 | GRU | 9219 | fits | fits |
| phs000204 | c1 | GRU | 3 | fits | fits |
| phs000655 | c1 | GRU | 420 | fits | fits |
| phs000655 | c2 | DS-NMD | 109 | uncertain (DAC decides) | uncertain (DAC decides) |
| phs000655 | c3 | HMB | 179 | fits | fits |

Aim 2 uses the same data as Aim 1, so its fit equals that of Aim 1. Feasibility that the consent codes do not show: phs001677 has cases only (Aim 1 needs external control exomes, jointly called); phs001410 has 281 affected participants, below the M26 minimum of 1,000 cases; for phs000693, phs000711, phs003047 and phs000655 the number of participants with scoliosis or arthrogryposis is not in the public files.

## 4. Request texts (character counts from `results/m30/request_texts.csv`)

### research_use_statement (1930 characters of at most 2000)

```text
Objectives. Genes that cause arthrogryposis multiplex congenita (AMC; 441 genes catalogued by Latypova et al., Genes 2021) are often also linked to scoliosis. In public UK Biobank exome statistics, AMC genes showed a small excess of rare loss-of-function burden for scoliosis, partly shared with unrelated diagnoses. We will test whether this excess replicates in sequence data of individuals with scoliosis, and whether it differs between AMC genes with and without a scoliosis annotation.
Design and analysis. Within each requested dataset, individuals with scoliosis are cases and unaffected individuals are controls [or: approved control exomes named here, jointly called]. Per gene we count carriers of rare predicted loss-of-function variants (secondary: missense and synonymous variants) and compute a Fisher exact burden statistic. AMC genes are compared with genes matched on coding length and constraint by a stratified Wilcoxon test, calibrated by permutation of case labels. Secondary aims: genes shared by AMC and scoliosis versus AMC-only genes; within MYH3, PIEZO2, RYR1, FBN2 and TNNI2, whether variant class or protein position differs by scoliosis status. Phenotypes used: scoliosis status and severity where recorded; sex and genetic principal components as covariates. The analysis plan is pre-registered before data access.
Data use limitations. The research concerns the genetics of scoliosis and arthrogryposis, inherited musculoskeletal disorders, consistent with the HMB, GRU, musculoskeletal and scoliosis consents requested. No study of ancestry or population origins. Local IRB approval will be provided where required. Each study is analysed separately; results are combined only as summary statistics.
Collaboration. The analysis code was written by [name, affiliation], who will not access the data. No data or derived data leave the approved environment except as the Data Use Certification allows.
```

### non_technical_summary (742 characters of at most 1100)

```text
Arthrogryposis multiplex congenita (AMC) is a group of conditions in which babies are born with stiff joints. Many of the genes involved can also cause a curved spine (scoliosis). We will use existing genetic data to ask whether rare changes that switch off these genes are more common in people with scoliosis than in people without it, and whether genes known for both conditions behave differently from genes known only for joint stiffness. We will also ask whether the type or position of a genetic change in a few key muscle genes is related to scoliosis. The results may help explain why some children with these conditions develop scoliosis and which genes matter for it. No attempt will be made to identify or contact any participant.
```

### cloud_use_statement (521 characters)

```text
[Only if a cloud or third-party system is used.] The data will be stored and analysed in [name of the cloud service provider or third-party system, e.g. the AnVIL platform for AnVIL-hosted studies, or the institution's approved environment], which [the institution attests / the provider states] meets NIST SP 800-171. The pre-specified analysis code (Python) runs inside that environment; individual-level data and per-gene results stay there; only aggregate results permitted by the Data Use Certification are exported.
```

Limits: the NIH tips PDF (2015) states 2,200 characters for the research use statement and 1,100 for the non-technical summary; the current dbGaP FAQ states 2,000 and 1,100. The stricter values are used (`results/m30/request_text_limits.csv`). Text in square brackets is for the collaborator to complete; keep the completed research use statement within 2,000 characters.

## 5. Security environment (NIST SP 800-171)

All users in possession of NIH controlled-access data must protect it in accordance with NIST SP 800-171, and the institution attests compliance (F14); a third-party or cloud system needs its own attestation (F15); non-U.S. users may attest to ISO/IEC 27001/27002 (F16). The requirement applies to new or renewed agreements from January 25, 2025 (F17, NOT-OD-24-157). This sandbox is not such a system. No platform is called compliant here on our own authority: AnVIL states that it meets NIST SP 800-171 (F18, F19); for CAVATICA only a FedRAMP / FISMA statement was seen (F23).

Questions for the collaborator's institution:

1. Which system will hold the data and every derived file: an institutional system for which the institution attests NIST SP 800-171 compliance (F14), an NIH-supported platform named in the request (F15), or, for a non-U.S. institution, a system attested to ISO/IEC 27001/27002 (F16)?
2. For AnVIL-hosted studies (phs003047 GREGoR, phs000693 UW-CMG): does the institution accept AnVIL's own statement of NIST SP 800-171 compliance (F18, F19) for its attestation, and who pays for cloud compute?
3. For phs001410 (Kids First): the sequence data are reached through the Kids First Data Resource Portal and analysed on CAVATICA (F22). The CAVATICA site names FedRAMP and FISMA, not NIST SP 800-171 (F23). Does the institution accept CAVATICA for its attestation, or must the analysis run elsewhere?
4. Who is the IT Director named in the request (F07), and who is the institutional Signing Official (F05)?
5. Is a Cloud Use Statement needed (name of the provider, security standard, how it is used; DUC page)?
6. IRB: which local IRB documentation is needed for the IRB-flagged consent groups (phs001410 c2, phs001677 c2 and c3, phs000693 c28 and c30, phs000711 c3), and does the institution's IRB need to review the project?
7. NPU: phs000711 limits use to not-for-profit organisations; is the institution not-for-profit?
8. May aggregate results be shared with the code author, who is not an Approved User? The DUC forbids distributing data or data derivatives to anyone not named in the approved request without written NIH approval (F10-F12), and AnVIL recommends confirming with NIH before moving derived results out (F20). Which outputs (gene-set statistics only? per-gene statistics?) may leave the environment, and when (only after publication?)
9. phs001677 has cases only: which control exomes (same capture kit IDT xGen v1.0 if possible, compatible consent, joint calling) would be requested in the same project, and is that consistent with their data use limitations?
10. Can Python 3.11 with numpy, scipy, pandas and pyarrow be installed in the chosen environment (AnVIL help states Conda can be installed in interactive environments; F19 page)?

## 6. Checklist: who does what, in order

| who | what | stated duration |
|---|---|---|
| Code author (the user) | Choose a candidate collaborating PI. The outreach shortlist was built for experimental collaborators; for this request the PI must be eligible to submit (F06), have an eRA Commons account and an institution with a Signing Official, an IT Director and a compliant environment. Nothing is sent by this package. | - |
| Code author | Freeze the analysis plan before any data access: CHANGELOG_m30.md section 0.4, results/m30/pipeline_spec.json and the case minimum (to be fixed in the registration step, M29 or later). | - |
| Collaborating PI | Confirm eligibility (F06) and the eRA Commons account; identify the Signing Official and the IT Director (F07). | - |
| Collaborator's institution | Answer the security questions below; choose the environment; prepare the NIST SP 800-171 (or ISO/IEC 27001/27002) attestation (F14-F16). | - |
| Collaborator's IRB | Provide local IRB documentation for IRB-flagged consent groups. | - |
| Collaborating PI | Create the dbGaP project; select the consent groups listed under 'consent fit'; paste the research use statement (<= 2,000 characters), the non-technical summary (<= 1,100 characters) and, if needed, the Cloud Use Statement; list collaborators (external collaborators need their own request, F08). | - |
| Signing Official | Review, approve and co-sign the request (F05). | time not stated on the pages read |
| NIH Data Access Committee (one per study: NCI, NIAMS, NHGRI, NHLBI) | Review against the data use limitations; approve, reject or return for revision (F05). | average two weeks, varies (F04, search snippet) |
| Collaborating PI | After approval: dbGaP download (phs001677, phs000711, phs000655, phs000204), AnVIL (phs003047, phs000693), or Kids First portal linked to the eRA Commons ID and CAVATICA (phs001410). | - |
| Collaborating PI | Run amc_sc.m30_pipeline.run_cohort inside the environment; keep per-gene files there; release only what the DUC and NIH allow (F10-F12, F20); acknowledge the submitting investigators in publications (DUC). | - |
| Collaborating PI and Signing Official | Annual progress update and renewal or close-out before the one-year access period ends (F09); data destruction confirmed at close-out. | one year (F09); reminders 30 and 14 days before expiry (F25, search snippet) |

## 7. Pipeline (runs only inside the approved environment)

- Code: `src/amc_sc/m30_pipeline.py`; specification `results/m30/pipeline_spec.json`; gene reference `data/processed/m30_gene_reference.parquet` (or `reference_from_gnomad` on the public gnomAD v2.1.1 constraint file).
- Inputs: a biallelic VEP + LOFTEE annotated VCF and a sample manifest (sample_id, scoliosis 1/0, optional stratum, covariates and negative-control phenotypes), or per-sample carrier counts, or gene-level burden results.
- Masks as Genebass (F24): pLoF = LOFTEE high-confidence; missense|LC = missense, in-frame indels and LOFTEE low-confidence; synonymous (negative control); variants with minor allele frequency at most 0.01.
- Call: `run_cohort(manifest, out_dir, vcf=..., negative_controls=(...), strata_col='stratum', covariates=pd.read_parquet('data/processed/gene_covariates.parquet'), hub_genes=[Ensembl IDs])`. `out_dir` must lie outside this repository (the pipeline refuses `results/` and `data/`). Files named `*_DATA_DERIVATIVE*` and every per-gene table stay in the environment.
- No GWAS effect sign is used; inputs naming GCST006902 are refused.
- Tests: `python scripts/gate.py m30` (SYNTHETIC fixtures only).

## 8. Official sources (`results/m30/official_sources.csv`)

| fact_id | fact | value | url | retrieval |
|---|---|---|---|---|
| F01 | Research use statement limit | 2,200 characters | https://grants.nih.gov/sites/default/files/flmngr/Tips%20for%20Preparing%20a%20Successful%20DAR.pdf | cached |
| F02 | Non-technical summary limit | 1,100 characters including spaces | https://grants.nih.gov/sites/default/files/flmngr/Tips%20for%20Preparing%20a%20Successful%20DAR.pdf | cached |
| F03 | Research use statement and non-technical summary limits (current dbGaP FAQ) | 2000 and 1100 characters | https://dbgap.ncbi.nlm.nih.gov/beta/FAQs/data-access-requests/ | search snippet only |
| F04 | Average DAC review time | two weeks (varies) | https://dbgap.ncbi.nlm.nih.gov/beta/FAQs/data-access-requests/ | search snippet only |
| F05 | Request route | PI submits in dbGaP -> institutional Signing Official reviews, approves and co-signs -> NIH Data Access Committee approves, rejects or returns for revision | https://sharing.nih.gov/accessing-data/accessing-genomic-data/how-to-request-and-access-datasets-from-dbgap | cached |
| F06 | PI eligibility | permanent employee at a level equivalent to tenure-track professor or senior scientist; trainees may not submit | https://grants.nih.gov/sites/default/files/flmngr/Tips%20for%20Preparing%20a%20Successful%20DAR.pdf | cached |
| F07 | IT Director | name and contact of a senior IT official who can affirm the IT capacities | https://grants.nih.gov/sites/default/files/flmngr/Tips%20for%20Preparing%20a%20Successful%20DAR.pdf | cached |
| F08 | External collaborators | must submit their own project request with the same project title | https://grants.nih.gov/sites/default/files/flmngr/Tips%20for%20Preparing%20a%20Successful%20DAR.pdf | cached |
| F09 | Access period | one year, then renewal or close-out; annual progress update | https://grants.nih.gov/policy-and-compliance/policy-topics/sharing-policies/accessing-data/certification-agreement | cached |
| F10 | Non-transferability | no distribution of data or data derivatives to anyone not identified in the approved request without written NIH approval | https://dbgap.ncbi.nlm.nih.gov/aa/wga.cgi?page=DUC&view_pdf&stacc=phs001677.v1.p1 | cached |
| F11 | External collaborators (DUC) | must be independently approved | https://dbgap.ncbi.nlm.nih.gov/aa/wga.cgi?page=DUC&view_pdf&stacc=phs001677.v1.p1 | cached |
| F12 | Inter-institutional sharing | only if all members of the collaboration are Approved Users through their home institutions | https://dbgap.ncbi.nlm.nih.gov/aa/wga.cgi?page=DUC&view_pdf&stacc=phs001677.v1.p1 | cached |
| F13 | DUC version of all seven studies | Ver. January 25, 2025 | https://dbgap.ncbi.nlm.nih.gov/aa/wga.cgi?page=DUC&view_pdf&stacc=<accession> | cached |
| F14 | Security standard | all users in possession of NIH controlled-access data must protect it in accordance with NIST SP 800-171; institutions attest | https://grants.nih.gov/sites/default/files/flmngr/NIH-Security-BPs-for-Users-of-Controlled-Access-Data.pdf | cached |
| F15 | Third-party systems / cloud | attestation that the third-party system is compliant with NIST SP 800-171 | https://grants.nih.gov/sites/default/files/flmngr/NIH-Security-BPs-for-Users-of-Controlled-Access-Data.pdf | cached |
| F16 | Non-U.S. users | may attest to ISO/IEC 27001/27002 instead | https://grants.nih.gov/sites/default/files/flmngr/NIH-Security-BPs-for-Users-of-Controlled-Access-Data.pdf | cached |
| F17 | Effective date | January 25, 2025, for new or renewed Data Use Certifications (NOT-OD-24-157) | https://grants.nih.gov/grants/guide/notice-files/NOT-OD-24-157.html | search snippet only |
| F18 | AnVIL statement | AnVIL states it meets NIST SP 800-171, holds a FISMA Moderate ATO and is FedRAMP Moderate authorized | https://anvilproject.org/news/2025/11/05/anvil-is-a-cadr | cached |
| F19 | AnVIL environments | all environments launched within the AnVIL/Terra boundary are compliant (AnVIL help) | https://help.anvilproject.org/t/using-nih-controlled-access-data-on-anvil-under-the-updated-nih-gds-policy/329 | cached |
| F20 | Export of derived results from AnVIL | AnVIL recommends confirming with NIH before moving any derived results out | https://help.anvilproject.org/t/using-nih-controlled-access-data-on-anvil-under-the-updated-nih-gds-policy/329 | cached |
| F21 | Kids First route | controlled-access Kids First files require dbGaP approval; an eRA Commons ID is needed | https://kidsfirstdrc.org/help-center/accessing-controlled-data-via-dbgap/ | search snippet only |
| F22 | phs001410 sequence data | all whole-genome sequence and phenotype data through the Kids First Data Resource Center | https://ftp.ncbi.nlm.nih.gov/dbgap/studies/phs001410/phs001410.v2.p2/release_notes/Release_Notes.phs001410.GMKF_AIS.v2.p2.MULTI.pdf | cached |
| F23 | CAVATICA | the CAVATICA site describes the platform as FedRAMP and FISMA compliant; it does not name NIST SP 800-171 in the text seen; not asserted as compliant here | https://cavatica.squarespace.com/ | search snippet only |
| F24 | Genebass masks | pLoF = LOFTEE high-confidence; missense\|LC = missense, in-frame indels and LOFTEE low-confidence; synonymous; maxMAFforGroupTest = 0.01 | https://www.ebi.ac.uk/europepmc/webservices/rest/PMC9903662/fullTextXML | cached |
| F25 | Renewal reminders | reminders 30 and 14 days before expiry; account suspended if renewal or close-out is not submitted 42 days after expiry (archived FAQ) | https://www.ncbi.nlm.nih.gov/books/NBK570252/ | search snippet only |

'search snippet only' = text seen in a web-search result of the official URL because the page could not be fetched (reason in the CSV); these facts are not counted as verified.

Design log: [CHANGELOG_m30.md, design section as logged]({{artifact:ea71ac84-8757-47d3-81e6-c28e9719c045}}).
