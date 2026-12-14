*Article*

# Most of the Reported Gene Overlap between Arthrogryposis Multiplex Congenita and Scoliosis Reflects Disease-Gene Ascertainment: A Pre-Specified Re-Analysis {-}

**Stefan Giovanni Creadore**

Independent Researcher; Correspondence: stefan@praxa.io

**Abstract:** Latypova et al. (2021) reported that 227 of 444 genes linked to arthrogryposis multiplex congenita (AMC) are also linked to scoliosis. We tested whether this overlap reflects shared biology, using primary tests whose designs were time-stamped before outcome data were joined, with Benjamini–Hochberg correction within two fixed families. After harmonisation to current HGNC records, 229 of 441 AMC genes are shared with 904 scoliosis genes. The overlap is 11.2-fold above chance among all protein-coding genes but 3.7-fold among curated disease genes, and publication count is the only covariate associated with shared-set membership. Shared genes are more specific to fetal skeletal myocytes and tenocytes (q = 0.019), but this score does not predict scoliosis annotation among other disease genes. Mouse orthologues of shared genes more often show spine curvature (odds ratio 2.45, 95% CI 1.44–4.29), which zebrafish and a systematic knockout screen did not confirm. Missing scoliosis annotations are predictable from earlier phenotype profiles. In a 10.8-Mb chromosome 5 deletion, neither network diffusion nor genomic language-model scoring placed FBN2 in the pre-specified top 5%, and common-variant, rare-variant and Mendelian randomisation analyses gave no robust association. Most of the AMC–scoliosis gene overlap reflects disease-gene ascertainment; frozen predictions are registered for prospective scoring.

**Keywords:** arthrogryposis multiplex congenita; scoliosis; ascertainment bias; gene–disease curation; Human Phenotype Ontology; fetal cell atlas; mouse phenotypes; Evo 2; Mendelian randomisation; pre-specified analysis

# 1. Introduction

Arthrogryposis multiplex congenita (AMC) denotes congenital contractures in two or more body areas and has several hundred known genetic causes [1,2]. Scoliosis is a frequent complication, reported in 20 to 25% of children with AMC in recent series [3]. Whether it arises through the same molecular routes as the contractures matters for clinical surveillance and for the interpretation of newly reported genes.

Latypova et al. [3] compiled 444 AMC genes (402 from two gene-ontology analyses [2,4], 30 from a literature search and 12 from the Human Phenotype Ontology, HPO) and 908 scoliosis genes (895 from HPO and 13 more from the literature). They reported 227 genes on both lists and described them by functional class, pathway analysis and two DECIPHER copy-number cases. The 227-of-444 figure has since been repeated in a special-issue overview [5] and in a systematic review of prenatal AMC [6].

The original analysis had no background test, no contrast between AMC genes with and without a scoliosis association, and no control for how intensively genes have been studied. The original authors noted that ascertainment bias could misrepresent the number of shared genes, that HPO supplied 98.5% of the scoliosis genes but only 21.7% of the AMC genes, and that a comparison of AMC genes with and without scoliosis was outside the focus of their study [3]. Both lists are drawn from known disease genes, and well-studied genes accumulate phenotype annotations, so a large overlap is expected even without shared biology. One of the two DECIPHER patients carries a 10.8-Mb deletion whose relevant content was left open: FBN2 alone, or an additive effect of FBN2, MEGF10 and PITX1 [3].

We re-analysed the catalogue with three questions. First, how much of the overlap survives an appropriate background and a correction for study intensity? Second, what distinguishes shared genes from AMC genes without a scoliosis association, using labels that do not come from human case reports where possible? Third, does the chromosome 5 deletion point to a single gene? Each primary test was fixed before its outcome data were joined, and null results are reported with the effect sizes they can exclude.

# 2. Materials and Methods

## 2.1. Study Design and Pre-Specification

The analysis ran as a sequence of steps. For each step, the question, data, statistic, direction, minimum counts and decision rule of one primary test were written to a time-stamped design file before outcome and predictor tables were merged. All other analyses are labelled secondary (pre-specified, uncorrected) or post hoc. A test whose minimum counts were not met is reported as not assessable and keeps its place in its correction family.

Primary tests form two families, each corrected by the Benjamini–Hochberg procedure [7] with the family size fixed in advance. The first family has seven layer-wise tests: allele mechanism, fetal cell type, regulatory DNA, structural variants, protein modules, allele classes in MYH3 and imprinting. The second has eight cross-disciplinary tests: annotation prediction, expression onset, animal phenotypes, protein stability, drug-signature reversal, ligand–receptor signalling, rare-variant burden and Mendelian randomisation. Fourteen further primary tests, designed in the same way outside these families, are reported without multiplicity correction. Table S1 (Supplementary Materials) lists all 29 tests with their step identifiers (M0–M31), which refer to the code repository.

Design files are time-stamped within the project repository; they were not deposited in an external registry before the analyses were run, which is a limitation. Forward predictions whose outcome data do not exist yet are deposited with their scoring rules as a hash-verified registration package, included in the ancillary files of this arXiv record and in the code repository (Section 3.8).

## 2.2. Gene Lists

The 1,125 symbols printed in Figure 2 of Latypova et al. [3] were resolved against the HGNC complete set [8] (release of 2026-11-20) in the order: curated correction, approved symbol, unique previous symbol, unique alias. Set membership was then recomputed per HGNC identifier, which moves genes printed under different symbols in the two lists into the intersection. Each correction carries an evidence grade (confirmed, probable, unresolved). A conservative partition without probable corrections was used for sensitivity analysis.

## 2.3. Overlap and Contrast

Overlap was tested with the hypergeometric distribution against all HGNC protein-coding genes and against protein-coding genes with a GenCC gene–disease record [9]. Membership of an AMC gene in the shared set was modelled by Firth-penalised logistic regression with penalised likelihood-ratio tests [10,11]. Four covariates were used: coding length and loss-of-function constraint (gnomAD v2.1.1 [12]), publication count (NCBI gene2pubmed, excluding papers linked to more than 100 genes) and tissue specificity (Yanai's tau [13] on GTEx v8 [14]). The functional categories of the original Table 1 [3] exist only for shared genes and cannot serve as predictors, so eleven of the twelve were mapped to Gene Ontology terms before any result was seen. All GO terms with at least ten AMC genes inside and outside were also scanned. Every later contrast between shared and AMC-only genes uses the same four covariates.

## 2.4. Fetal Cell-Type Specificity

Specificity scores for skeletal myocytes, tenocytes and fibroblasts, chondrocytes, osteoblasts and Schwann cells were computed from cell-type summaries of a human embryonic limb atlas (post-conception weeks 5–9) [15] served by CZ CELLxGENE Discover [16]. A fetal multi-organ atlas [17] was a second source. The primary test was a joint penalised likelihood-ratio test of the five scores. Three planned cell types (notochord or sclerotome, motor neuron, proprioceptive neuron) had no label in any reachable fetal atlas. Proprioceptive specificity was tested later and separately, using adult mouse dorsal root ganglion single-cell data [18].

## 2.5. Animal Phenotypes

A gene was labelled positive if its mouse orthologue has an abnormal spine curvature phenotype (MP:0004174 or a descendant) in Mouse Genome Informatics [19], or its zebrafish orthologue has strict post-embryonic axial curvature in a stable mutant in ZFIN [20]; morphants and F0 crispants were excluded. The analysis was restricted to genes with at least one characterised mutant. The X-ray screen of the International Mouse Phenotyping Consortium (IMPC) [21], release 25.0, provided a label that does not depend on which genes were studied.

## 2.6. Time-Split Annotation Prediction

To test whether missing scoliosis annotations are predictable, models with features dated on or before a cut-off were trained on HPO release v2022-02-14 and scored against annotations gained by release v2026-09-01 [22]. The baseline was publication count plus annotation depth. Temporal validation of gene–phenotype predictors is established [23,24]; here it serves only to ask whether "not annotated" can be read as "no scoliosis".

## 2.7. Chromosome 5 Deletion

The interactome was STRING v12 [25] without the text-mining channel (combined score at least 0.40), weighted by an adult GTEx neuromuscular and skeletal expression proxy and restricted to its largest component (16,908 genes and 373,970 edges). Heat-kernel diffusion and random walk with restart [26] were evaluated by five repeats of five-fold cross-validation. For the deletion of DECIPHER [27] patient 260667 (chr5:125286403–136102246, from the start position and length in Table 2 of Latypova et al. [3]), all interval genes were removed from the seed sets before scoring (leave-locus-out). Genes were also ranked on a pre-specified, equally weighted composite of network proximity, signed contrast, constraint and expression.

Independently, every base of the interval and of 550 background windows matched on GC content and gene density was scored on both strands with the Evo 2 40B genomic language model [28]. Per-base log-likelihoods were normalised within cells of local GC, repeat masking and CpG status. Each gene's score was the mean normalised value over its canonical exons (minimum 200 bp). The primary test asked whether FBN2 ranks in the top 5% of scorable interval genes. DECIPHER coordinates carry no stated genome build, so GRCh37 and GRCh38 readings were both analysed.

## 2.8. Human Genetics

Gene-level association with adolescent idiopathic scoliosis (AIS) was computed from three GWAS [29–31] as the mean chi-square within each gene plus or minus 10 kb, without linkage-disequilibrium correction, and compared between gene sets by competitive regression. Genome-wide-significant AIS variants were intersected with ENCODE-rE2G enhancer–gene links [32] for muscle, cartilage, bone, spinal cord and embryonic limb.

Rare-variant burden statistics for scoliosis (ICD-10 M41; 2,323 cases) came from UK Biobank exome sequencing via Genebass [33]. AMC genes were compared with genes matched on coding length and constraint by a stratified probability-of-superiority test. After the primary result was known, the same test was applied to 40 unrelated diagnoses of similar size as a calibration.

Two-sample Mendelian randomisation used inverse-variance weighting [34], with weighted-median and weighted-mode sensitivity analyses [35,36], instruments clumped on the 1000 Genomes reference panel [37], grip strength as the exposure and AIS as the outcome. A proteome-wide analysis used UK Biobank cis-protein-QTL instruments [38].

## 2.9. Reproducibility

Each step had an automated test suite that had to pass with no failures and no skipped tests before the next step began. The repository build contains 1,124 such tests in 28 step suites; later steps carry their own suites. Re-running each block of steps with its output folders emptied regenerated 76 of 76, 102 of 102 and 175 of 175 result files byte-identically. Random seeds were fixed, and every data source is recorded with its retrieval date and SHA-256 hash. Analyses used Python (numpy, scipy, statsmodels, pandas, networkx, ripser).

## 2.10. Use of Generative Artificial Intelligence

Claude Science (Anthropic), an agentic research environment built on Anthropic's Claude models, used from 28 November to 3 December 2026, was used to write the analysis code, run the analyses and draft the manuscript under the direction of the author, who set the research questions and approved each stage. Each primary test was specified in a time-stamped design file before outcome data were joined, and each step passed its automated test suite. Primary estimates of several steps were recomputed independently from saved files, and every number in the manuscript was checked by script against the result files. The author reviewed the analyses and the text and takes full responsibility for the content.

# 3. Results

## 3.1. The Catalogue after Harmonisation

Of 1,125 printed symbols, 1,119 map to 1,116 HGNC genes. Six tokens could not be mapped to a gene (Section S1). Three genes printed under different symbols in the two lists move into the intersection: ADGRG6 (also printed as GPR126), CRPPA (printed as ISPD in the AMC list) and, as a probable correction, HUWE1 (printed as HWE1). The harmonised partition has 229 shared, 212 AMC-only and 675 scoliosis-only genes, that is, 441 AMC and 904 scoliosis genes. One shared gene (RMRP) is non-coding. Of the AMC genes, 437 (228 shared and 209 AMC-only) have complete covariates.

## 3.2. The Overlap Mostly Reflects Ascertainment

Against 19,299 protein-coding genes, 228 shared protein-coding genes are observed where 20.4 are expected (11.2-fold; log10 p = −190). Restricted to the 6,053 protein-coding genes with a GenCC record, the enrichment is 3.7-fold (log10 p = −87). Roughly two thirds of the headline enrichment therefore reflects that both lists are drawn from known disease genes (Figure 1a).

Within AMC genes, publication count is associated with membership in the shared set (log-odds 0.23 per standard deviation, p = 0.021); coding length, tissue specificity and constraint are not (Figure 1c). None of the eleven pre-specified functional categories is significant after correction (smallest q = 0.23). The largest nominal effects are contractile-fibre genes (odds ratio 2.00, p = 0.042) and kinases (odds ratio 0.44, p = 0.027). Of 866 GO gene sets scanned, 1 is significant before and 0 after covariate adjustment (Figure 1b). Gain-of-function or dominant-negative mechanism evidence does not predict membership once the covariates are included (odds ratio 1.53, 95% CI 0.80–3.01, p = 0.20). The unadjusted odds ratio is 2.01 (p = 0.024), but genes with such evidence have a median of 416 publications against 75 for the others. With about 440 genes these contrasts detect only odds ratios of about two or more (Section S11), so they are absence of evidence, not evidence of absence.

Other layers do not separate the two sets either (Sections S3–S6; Table S1). These include loop persistence in the interactome (one-sided p = 0.47), bridging between network modules (p = 0.11), allele positions in MYH3 (p = 0.41) and abruptness of prenatal expression onset (odds ratio 0.85, 0.68–1.05). Imprinting could not be assessed: only 5 AMC genes are imprinted, below the minimum of 6. A planned test of whether scoliosis-positive and contracture-only alleles cluster apart in five hub proteins could not be run. Under disease-level HPO annotation, every arthrogryposis entity of the 448 pathogenic substitutions carries a scoliosis term, so no contracture-only class exists.

Loss-type substitutions in hub proteins are predicted to destabilise the fold more than gain-of-function or dominant-negative substitutions: difference in predicted folding free-energy change +0.77 kcal/mol (+0.31 to +1.23), one-sided p = 0.0007, q = 0.002 (Figure 3b). The difference comes from RYR1 alone and rests on a gain-of-function label added in that step; with earlier labels only it is +0.18 kcal/mol (−0.67 to +1.03), p = 0.35. The direction agrees with a published proteome-wide analysis, in which dominant non-loss-of-function mutations had much milder structural effects [39], so this result is a replication, not a new finding.

![**Figure 1.** Overlap and contrast. (a) Fold enrichment of the AMC–scoliosis overlap against all protein-coding genes and against protein-coding genes with a GenCC record. (b) Odds ratios for shared-set membership for eleven functional categories (Gene Ontology counterparts of the original Table 1 classes; numbers of AMC genes in parentheses), before and after covariate adjustment. (c) Covariate associations with membership.]({{artifact:6f4ffbf8-98c8-4b37-869c-b5e2195ba2da}})

## 3.3. Fetal Muscle–Tendon Specificity Is a Property of the Curated AMC Set

The joint test of five fetal limb cell-type scores is supported (penalised likelihood-ratio chi-square 18.2 on 5 degrees of freedom, p = 0.0027, q = 0.019, n = 437; Figure 2a). The contribution comes from skeletal myocytes (odds ratio per unit score 1.29, 1.11–1.50) and from tenocytes and fibroblasts (1.39, 1.07–1.81). Chondrocyte, osteoblast and Schwann-cell scores show no detectable contribution. A second fetal atlas gives the same direction (p = 0.00046), but it uses the same genes and labels and is not independent evidence.

The signal does not generalise. Among 4,039 disease genes outside both lists, the mean of the myocyte and tenocyte scores does not predict an HPO scoliosis annotation (odds ratio 0.94 per SD, 0.81–1.09; 316 events). Within AMC genes it predicts mouse spine curvature only marginally (1.30, 0.97–1.75; one-sided p = 0.040). Proprioceptive-neuron specificity, a candidate route from contracture to curvature, does not distinguish shared genes (odds ratio 0.93 per SD, 0.76–1.13; one-sided p = 0.78; n = 416; minimum detectable odds ratio 1.28).

Scoliosis is routinely sought in myopathies and connective-tissue disorders, so this association may reflect where clinicians look as much as biology. It is compatible with whole-genome sequencing of AIS families, in which candidate genes cluster into skeletal muscle contraction and extracellular matrix pathways [40].

![**Figure 2.** Layer-wise primary tests. (a) Odds ratio of shared-set membership per unit cell-type specificity score in the joint covariate-adjusted model; three planned cell types have no label in a reachable fetal atlas. (b) Mechanism evidence, unadjusted and adjusted for the four covariates; only the pooled predictor is a primary test. (c) Raw p-values and Benjamini–Hochberg q-values of the seven primary tests of the first family (step identifiers as in Table S1), with the family size fixed at seven.]({{artifact:bd8b6371-8427-4bd7-b661-467bb602702a}})

## 3.4. Spine Curvature in Animal Mutants

Among AMC genes with a characterised mutant, the orthologue has a spine-curvature phenotype for 56 of 225 shared and 22 of 195 AMC-only genes in the adjusted analysis: odds ratio 2.45 (1.44–4.29), one-sided p = 0.0004, q = 0.002, n = 420 (Figure 3a). With annotation counts as further covariates it is 2.36 (1.34–4.25). For comparison, the label is present for 10.5% of scoliosis-only genes and 2.3% of other protein-coding genes with a characterised mutant.

The result rests on the curated mouse label (odds ratio 2.76, 1.57–5.05) and is not confirmed elsewhere. Zebrafish alone is underpowered (1.81, 0.61–6.34; 16 labelled genes). In a separately pre-specified test across 1,431 disease genes, AMC-list membership did not predict zebrafish curvature (1.53, 0.76–3.08; one-sided p = 0.13). The IMPC X-ray screen, the only label independent of which genes were studied, had too few events to be assessed. Mouse curvature is mostly kyphosis (49 of 69 AMC genes with the label), and AMC-only genes are the less studied group (median 21 against 28 mouse phenotype annotations). Mouse phenotype curators and authors of human case reports are not independent sources. The result supports shared spinal biology among contracture genes as a hypothesis; it does not show that AMC-only genes are scoliosis-free.

A related lead concerns skeletal-lineage specificity beyond the AMC lists. Chondrocyte specificity predicted zebrafish curvature among 1,431 disease genes (odds ratio 1.35 per SD, 1.10–1.65; one-sided p = 0.0037), and in a post hoc analysis bone specificity predicted it equally well. It did not predict mouse curvature among 3,572 disease genes (1.10, 0.91–1.32; one-sided p = 0.18). This is one of two planned confirmations, and two procedural deviations in its design are disclosed in Section S12. No further test of this lead was run on existing data; it is frozen for the next IMPC release (Section 3.8).

![**Figure 3.** Cross-disciplinary primary tests. (a) Share of genes whose mouse or zebrafish orthologue has a spine-curvature phenotype, among genes with a characterised mutant (95% Wilson intervals). The counts include the three genes without complete covariates that the adjusted regression (n = 420) omits. (b) Mean predicted folding free-energy change of loss-type and of gain-of-function or dominant-negative substitutions, by protein (numbers of substitutions above the points). (c) Raw p-values and Benjamini–Hochberg q-values of the eight primary tests of the second family, with the family size fixed at eight.]({{artifact:ea216bed-25c9-467e-9a4e-baed34ab5525}})

## 3.5. Missing Scoliosis Annotations Are Predictable

Among 3,677 protein-coding genes without a scoliosis annotation in HPO v2022-02-14, 129 gained one by v2026-09-01. A time-safe model ranked them with AUROC 0.753, against 0.649 for publication count plus annotation depth (one-sided p = 0.0005); the information came from each gene's earlier phenotype profile. Among the 207 AMC-only genes at risk (18 later annotated), a positive-unlabelled model trained on features dated before the catalogue's cut-off did not rank the later annotations (AUROC 0.503, 0.361–0.646; one-sided p = 0.48; publication count alone 0.565). This was not an unseen test, because a closely related analysis of the AMC subset had been run before it was designed, and the design records this. A missing scoliosis annotation is partly predictable and is not evidence of absence. Every contrast that uses AMC-only genes as negatives, including the original catalogue's, inherits this limitation. The ranking of 4,047 genes is frozen for scoring against future HPO releases.

## 3.6. The Chromosome 5 Deletion

The deletion contains FBN2, MEGF10 and PITX1 under both genome builds. The count of 133 genes given for this deletion [3] was not reproduced (268 Ensembl genes under the GRCh38 reading, 280 under GRCh37). In the network, FBN2 keeps proximity to the remaining shared genes when all interval genes are removed from the seeds (z = 4.5, empirical p = 0.003), whereas MEGF10 (p = 0.45) and PITX1 (p = 0.38) do not (Figure S1c). On the composite score FBN2 ranks 4 of 65 scored protein-coding genes (pre-specified target: top 3), behind SMAD5, P4HA2 and TGFBI.

By Evo 2 sequence scoring, FBN2 ranks 20 of 244 scorable genes (normalised score 2.133; one-sided rank p = 0.082; pre-specified threshold rank 12 or better), 20 of 236 under the GRCh38 reading and 14 of 84 among protein-coding genes (Figure 4b). Nothing was subsampled: 4,454 of 4,454 scoring requests completed and all 550 background windows were scored. The two methods disagree about the network's leading neighbours (Evo 2 ranks TGFBI 54, SMAD5 91 and P4HA2 92) and are unrelated overall (Spearman rho = 0.107, p = 0.40, n = 65; Figure 4d). MEGF10 (rank 78) and PITX1 (rank 102) are unremarkable under both. Of the 19 elements ranked above FBN2 by Evo 2, nine are artefact-prone: five mitochondrial pseudogene fragments and four Ensembl readthrough loci that reuse exons of neighbouring genes. The other ten are nine named protein-coding genes and one unitary pseudogene. All four breakpoint regions score below background. Neither method supports the proposed multi-gene model (FBN2 with MEGF10, PITX1 and neighbours), and with one patient neither can establish causation.

The second DECIPHER patient (262492) carries a 233-kb chromosome X deletion. Its coordinates contain ZC4H2, the gene DECIPHER lists, only when read as GRCh38, so they are GRCh38 coordinates; whether the chromosome 5 coordinates use the same build is an inference, and both readings were analysed. The X deletion contains ZC4H2's promoter and its 5′ end (126 bp of exon, below the 200-bp scoring minimum). The promoter score is unremarkable (0.362), and the interval's elevation matches repeat-matched background, so the deletion is not assessable at sequence level. ClinGen rates ZC4H2 haploinsufficiency as established, so no position effect is needed to explain that patient.

A planned test of whether co-deletion of SMAD5, TGFBI or P4HA2 with FBN2 raises the frequency of scoliosis in other patients was not assessable. Of 34 independent public deletions that include FBN2, only 2 with and 6 without co-deletion carry usable phenotype terms, against a pre-set minimum of 5 per group.

![**Figure 4.** Evo 2 sequence scoring of the chromosome 5 deletion of DECIPHER patient 260667. (a) Window-mean log-likelihood against repeat-masked fraction for 550 background windows, before and after normalisation. (b) Normalised score of the 244 scorable genes in rank order, FBN2 circled; dashed line, pre-specified top 5%. (c) Mean normalised score per 50-kb bin along the interval, with breakpoints of both genome-build readings. (d) Evo 2 score against network diffusion z (labelled M1, the network step) for the 65 genes scored by both methods.]({{artifact:107daffc-9e11-42e7-843d-72d76f350f0d}})

## 3.7. Human Genetic Evidence Is Weak

Common-variant association with AIS is not higher in shared than in AMC-only genes (p = 0.49; 203 vs 196 genes), nor in the top network-diffusion candidates (p = 0.25). Of 40 genes linked by enhancer–gene maps to genome-wide-significant AIS variants at 12 loci, 1 is an AMC gene: ADGRG6, itself an established AIS locus (odds ratio 1.42, 0.28–7.15, p = 0.69). A planned comparison of AIS variants with matched controls at four shared loci using genomic language-model scores was not assessable on power grounds; the minimum detectable AUROC was 0.83 even with the causal variant known.

AMC genes have more positive signed loss-of-function burden scores for scoliosis than matched genes (probability of superiority 0.549, 0.524–0.576; one-sided p = 0.0004; 407 AMC genes against 15,251 matched genes), which meets the pre-specified rule. The calibration added afterwards shows that the test is not calibrated. Applied to 40 unrelated diagnoses of similar size, it gives a value above 0.5 in 37 (mean 0.516). Against that empirical null the evidence is p = 0.024 (the smallest value 40 controls allow) or 0.012. No single gene is significant, unsigned burden p-values are not smaller in AMC genes, and the statistic does not separate shared from AMC-only genes. Competitive gene-set tests on signed burden statistics for rare biobank phenotypes should be calibrated on unrelated phenotypes before their p-values are read.

Genetically predicted grip strength was associated with lower odds of AIS (odds ratio 0.57 per SD, 0.34–0.97; p = 0.037; 187 instruments; 1,358 cases). The estimate is fragile: heterogeneity is strong (Q p = 2.3 × 10^−6^), the weighted median (0.71, 0.36–1.41) and weighted mode (1.35) disagree, a looser instrument rule gives p = 0.080, and the four times larger Japanese study gives 0.92 (0.68–1.24). The primary test is entered as not assessable because the outcome allele convention that passed the concordance check was adopted after the outcome file had been opened. No plasma protein passed the proteome-wide threshold (0 of 1,544; smallest p = 2.3 × 10^−4^).

## 3.8. Summary of Tests and Registered Predictions

Of 29 empirical primary tests, 7 met their decision rule, 2 were marginal, 14 were not supported and 6 could not be assessed (Table 1; Table S1). Each supported result carries a qualifier stated above or in the Supplementary Materials:

- the cell-type result holds within the curated set only;
- the curvature result depends on a curated mouse label;
- the burden result is not calibrated;
- the stability result rests on a label added in the same step and replicates published work;
- the skeletal-lineage result is confirmed in one of two species;
- the annotation-prediction result uses an established method;
- text extraction of scoliosis status from case reports did not replicate on fresh papers (Section S7).

Four forward predictions were frozen before their outcome data exist and are registered with scoring rules:

1. the 4,047-gene ranking for future HPO scoliosis annotations;
2. the chondrocyte-specificity lead, on genes first X-rayed after IMPC release 25.0;
3. the shared-versus-AMC-only curvature contrast, on the same new IMPC genes;
4. replication of the burden result in an exome or genome cohort without UK Biobank participants, beyond the calibration shift.

Twenty-one prediction rows of the mechanical model (Section S9) are registered for scoring against future measurements.

Table: **Table 1.** Primary tests by group. Families 1 and 2 are corrected by the Benjamini–Hochberg procedure within the family; the other groups are uncorrected. Supported counts follow each test's pre-specified rule before qualifiers.

| Group | Tests | Supported | Marginal | Not supported | Not assessable |
|:----------------------------------|:------------|:------------|:------------|:------------|:------------|
| Family 1: layer-wise tests | 7 | 1 | 0 | 4 | 2 |
| Family 2: cross-disciplinary tests | 8 | 3 | 0 | 2 | 3 |
| Further tests outside the families | 11 | 3 | 2 | 6 | 0 |
| Latest tests (proprioception, Evo 2 deletion, Evo 2 AIS variants) | 3 | 0 | 0 | 2 | 1 |
| Total | 29 | 7 | 2 | 14 | 6 |

Table: **Table 2.** Selected primary tests discussed in the main text. OR, odds ratio; AUROC, area under the receiver operating characteristic curve; q, Benjamini–Hochberg q-value within the family (families 1 and 2 only).

| Test | n (events) | Estimate (95% CI) | p | q | Outcome |
|:-------------------------------|:------------|:-------------------|:---------|:--------|:---------------|
| Fetal cell-type specificity, shared vs AMC-only (omnibus, 5 cell types) | 437 | chi-square 18.2, 5 df | 0.0027 | 0.019 | supported |
| Muscle–tendon score predicts HPO scoliosis outside both lists | 4,039 (316) | OR 0.94 per SD (0.81–1.09) | 0.81 | – | not supported |
| Proprioceptor specificity, shared vs AMC-only | 416 | OR 0.93 per SD (0.76–1.13) | 0.78 | – | not supported |
| Orthologue spine curvature, shared vs AMC-only | 420 | OR 2.45 (1.44–4.29) | 0.0004 | 0.002 | supported |
| AMC-list membership predicts zebrafish curvature | 1,431 (58) | OR 1.53 (0.76–3.08) | 0.13 | – | not supported |
| Chondrocyte specificity predicts zebrafish curvature | 1,431 (58) | OR 1.35 per SD (1.10–1.65) | 0.0037 | – | supported |
| Chondrocyte specificity predicts mouse curvature outside both lists | 3,572 (99) | OR 1.10 per SD (0.91–1.32) | 0.18 | – | not supported |
| Time-split prediction of new HPO scoliosis annotations | 3,677 (129) | AUROC 0.753 vs 0.649 | 0.0005 | – | supported |
| FBN2 in top 5% of deletion genes by Evo 2 score | 244 | rank 20 | 0.082 | – | not supported |
| Signed loss-of-function burden, AMC vs matched genes | 407 vs 15,251 | 0.549 (0.524–0.576) | 0.0004 | 0.002 | supported (not calibrated) |
| Predicted destabilisation, loss-type vs gain or dominant-negative | 95 substitutions | +0.77 kcal/mol (0.31–1.23) | 0.0007 | 0.002 | supported |
| Grip strength on AIS (Mendelian randomisation) | 187 instruments | OR 0.57 (0.34–0.97) | 0.037 | – | not assessable by design rule |

# 4. Discussion

The overlap between the AMC and scoliosis gene lists is largely what one expects of two lists drawn from well-studied disease genes. The enrichment falls from 11.2-fold to 3.7-fold under a disease-gene background, and the only covariate that separates shared from AMC-only genes is publication count. The figure of 227 of 444 genes [5,6] should therefore not be read as evidence that half of AMC genes act on the spine.

Several of these tests answer questions that the original authors raised [3]. They noted that ascertainment bias could inflate the shared list; the disease-gene background puts a number on that inflation. They left a comparison of AMC genes with and without scoliosis outside their focus; that comparison finds publication count and fetal muscle–tendon specificity. They considered FBN2 alone or an additive effect of FBN2, MEGF10 and PITX1 for patient 260667; neither network nor sequence scoring supports the additive model. They suggested studying which MYH3 mutations lead to scoliosis; with 18 residue positions, vertebral-fusion and distal-arthrogryposis alleles were not separated in three dimensions (p = 0.41). They warned that pathway software lists curarizing agents against CHRNG, whose loss-of-function mutations such agents would worsen; a sign-consistency filter rejects all 24 pairs of non-depolarizing neuromuscular blockers with CHRNA1 or CHRNG loss of function (Section S10).

Two signals survive pre-specified testing within the catalogue: shared genes are more specific to fetal skeletal muscle and tendon or fibroblast cells, and their mouse orthologues more often show spinal curvature. Both are properties of curated gene sets. The cell-type signal disappears outside the lists, and the mouse signal is not reproduced in zebrafish or in the systematic IMPC screen. Both fit a muscle and connective-tissue route to scoliosis, also suggested by pathway clustering in AIS sequencing [40], and both could equally reflect where clinicians and curators look for spinal phenotypes. Cell-type heritability enrichment for AIS has been reported from GWAS [29]; the contribution here is the contrast within AMC genes and its failure to generalise.

The time-split analysis shows that missing scoliosis annotations can be predicted from a gene's earlier phenotype profile. This affects every analysis that treats unannotated genes as negatives, including the original catalogue. Temporal validation of phenotype predictors is an established method [23,24]; what is new here is the scoliosis-specific ranking, frozen for prospective scoring.

Two independent methods, network proximity and sequence likelihood, both place FBN2 high in the chromosome 5 deletion but outside the pre-specified top 5%. They disagree about its neighbours, and neither supports a multi-gene model. With one patient, the deletion cannot be resolved further by computation.

Human genetic evidence is weak. The burden result meets its rule only because the test is shifted upwards for unrelated diagnoses; we report the calibration as a methodological point. The Mendelian randomisation estimate for grip strength is fragile and was obtained with an allele convention adopted after the outcome file was opened. With 1,358 European cases, only odds ratios beyond about 0.58 or 1.73 per SD were detectable.

We also built a growing elastic-rod model of the developing spine, coupled to muscle force and tissue remodelling (Section S9). Buckling explanations of scoliosis have a long history [41] and have been argued to be of little use for AIS onset in a healthy spine [42]. Our model concerns congenital, genotype-driven force imbalance, is not fitted to data and generates hypotheses only. Measured kinetics of three MYH3 substitutions did not support the force value its calibration had assigned to MYH3-type disease.

Limitations:

- No new data were generated. All outcomes are curated annotations, and human and mouse annotations may share ascertainment.
- Pre-specification is documented by time-stamped files in the repository, not by an external registry before analysis.
- Contrasts on about 440 genes detect only odds ratios of about two or more.
- The 29 primary tests span many layers. Correction is applied within the two fixed families, and the remaining tests are uncorrected.
- The deletion analyses rest on single patients, and the genome build of the DECIPHER coordinates is inferred.
- Three printed symbols could not be resolved because the source list of Kiefer and Hall was not accessible, and one intersection gene (HUWE1) rests on a probable correction.
- The tissue weighting of the network uses adult expression, and the fetal atlas lacks axial tissues.

# 5. Conclusions

Most of the reported AMC–scoliosis gene overlap reflects disease-gene ascertainment. What remains is a muscle–tendon expression signal and a mouse curvature signal within the curated set, both of which need confirmation on labels that do not depend on how genes were studied. The registered predictions provide such tests as new database releases and cohorts appear.

**Supplementary Materials:** The following supporting information can be found in the ancillary files of this arXiv record and in the code repository (folder paper/). Sections S1–S14: extended methods and results, procedural disclosures, data sources and reproducibility records; Figure S1: Network diffusion; Figure S2: Persistent homology on diffusion distance; Figure S3: Variant labels and AIS association; Figure S4: Elastic-rod model; Figure S5: Sign-aware drug filter; Table S1: All primary tests; Table S2: Targets named in the analysis plan; Table S3: Further pre-specified tests outside the correction families; Table S4: Selected predictions of the mechanical model.

**Author Contributions:** Conceptualization, S.G.C.; methodology, software, formal analysis, data curation, visualization and writing—original draft preparation, S.G.C., with generative AI assistance as described in Section 2.10; writing—review and editing, S.G.C. The author has read and agreed to the published version of the manuscript.

**Funding:** This research received no external funding.

**Institutional Review Board Statement:** Not applicable; the study used only publicly available, de-identified data.

**Informed Consent Statement:** Not applicable.

**Data Availability Statement:** All inputs are public; sources, versions, retrieval dates and SHA-256 hashes are listed in Section S13 of the Supplementary Materials and in the repository manifest. Code, test suites, derived tables and time-stamped design files are available at https://github.com/Eldergenix/amc-scoliosis-gene-overlap-reanalysis (release v1.0.0). Frozen predictions and their scoring rules (the registration package of step M29, with SHA-256 hashes) are included in the ancillary files of this arXiv record and in the repository (folder results/m29/).

**Acknowledgments:** This study makes use of data generated by the DECIPHER community. A full list of centres who contributed to the generation of the data is available from https://deciphergenomics.org/about/stats and via email from contact@deciphergenomics.org. Funding for the DECIPHER project was provided by Wellcome. Those who carried out the original analysis and collection of the data bear no responsibility for the further analysis or interpretation of the data. This study used summary statistics derived from the UK Biobank Resource (Genebass; UK Biobank Pharma Proteomics Project). During the preparation of this work the author used Claude Science (Anthropic) to write analysis code, run analyses and draft the text, and Claude Code (Anthropic; Claude Opus 5.5) to typeset the manuscript and prepare the code release; the author reviewed and edited the output and takes full responsibility for the content of the publication.

**Conflicts of Interest:** The author is a co-author of the study re-analysed here [3] (data curation). The author declares no other conflicts of interest.

# References

1. Hall, J.G. Arthrogryposis (multiple congenital contractures): diagnostic approach to etiology, classification, genetics, and general principles. *Eur. J. Med. Genet.* **2014**, *57*, 464–472. https://doi.org/10.1016/j.ejmg.2014.03.008
2. Kiefer, J.; Hall, J.G. Gene ontology analysis of arthrogryposis (multiple congenital contractures). *Am. J. Med. Genet. C Semin. Med. Genet.* **2019**, *181*, 310–326. https://doi.org/10.1002/ajmg.c.31733
3. Latypova, X.; Creadore, S.G.; Dahan-Oliel, N.; Gustafson, A.G.; Wei-Hung Hwang, S.; Bedard, T.; Shazand, K.; van Bosse, H.J.P.; Giampietro, P.F.; Dieterich, K. A Genomic Approach to Delineating the Occurrence of Scoliosis in Arthrogryposis Multiplex Congenita. *Genes* **2021**, *12*, 1052. https://doi.org/10.3390/genes12071052
4. Hall, J.G.; Kiefer, J. Arthrogryposis as a Syndrome: Gene Ontology Analysis. *Mol. Syndromol.* **2016**, *7*, 101–109. https://doi.org/10.1159/000446617
5. Giampietro, P.F.; Hadley-Miller, N.; Raggio, C.L. Overview of Gene Special Issue "Genetic Conditions Affecting the Skeleton: Congenital, Idiopathic Scoliosis and Arthrogryposis". *Genes* **2022**, *13*, 1194. https://doi.org/10.3390/genes13071194
6. Leao, M.B.; Brock, M.F.; Leao, J.R.D.T.; Grisolia, G.; Lituania, M.; Neumann, S.E.; Tonni, G.; Ruano, R. Prenatal Diagnosis and Prognostic Factors in Fetuses With Arthrogryposis Multiplex Congenita-A Systematic Review. *J. Clin. Ultrasound* **2025**, *53*, 1131–1139. https://doi.org/10.1002/jcu.23983
7. Benjamini, Y.; Hochberg, Y. Controlling the False Discovery Rate: A Practical and Powerful Approach to Multiple Testing. *J. R. Stat. Soc. Ser. B* **1995**, *57*, 289–300. https://doi.org/10.1111/j.2517-6161.1995.tb02031.x
8. Seal, R.L.; Braschi, B.; Gray, K.; Jones, T.E.M.; Tweedie, S.; Haim-Vilmovsky, L.; Bruford, E.A. Genenames.org: the HGNC resources in 2023. *Nucleic Acids Res.* **2023**, *51*, D1003–D1009. https://doi.org/10.1093/nar/gkac888
9. DiStefano, M.T.; Goehringer, S.; Babb, L.; Alkuraya, F.S.; Amberger, J.; Amin, M.; Austin-Tse, C.; Balzotti, M.; Berg, J.S.; Birney, E.; et al. The Gene Curation Coalition: A global effort to harmonize gene-disease evidence resources. *Genet. Med.* **2022**, *24*, 1732–1742. https://doi.org/10.1016/j.gim.2022.04.017
10. Firth, D. Bias reduction of maximum likelihood estimates. *Biometrika* **1993**, *80*, 27–38. https://doi.org/10.1093/biomet/80.1.27
11. Heinze, G.; Schemper, M. A solution to the problem of separation in logistic regression. *Stat. Med.* **2002**, *21*, 2409–2419. https://doi.org/10.1002/sim.1047
12. Karczewski, K.J.; Francioli, L.C.; Tiao, G.; Cummings, B.B.; Alföldi, J.; Wang, Q.; Collins, R.L.; Laricchia, K.M.; Ganna, A.; Birnbaum, D.P.; et al. The mutational constraint spectrum quantified from variation in 141,456 humans. *Nature* **2020**, *581*, 434–443. https://doi.org/10.1038/s41586-020-2308-7
13. Yanai, I.; Benjamin, H.; Shmoish, M.; Chalifa-Caspi, V.; Shklar, M.; Ophir, R.; Bar-Even, A.; Horn-Saban, S.; Safran, M.; Domany, E.; et al. Genome-wide midrange transcription profiles reveal expression level relationships in human tissue specification. *Bioinformatics* **2005**, *21*, 650–659. https://doi.org/10.1093/bioinformatics/bti042
14. GTEx Consortium. The GTEx Consortium atlas of genetic regulatory effects across human tissues. *Science* **2020**, *369*, 1318–1330. https://doi.org/10.1126/science.aaz1776
15. Zhang, B.; He, P.; Lawrence, J.E.G.; Wang, S.; Tuck, E.; Williams, B.A.; Roberts, K.; Kleshchevnikov, V.; Mamanova, L.; Bolt, L.; et al. A human embryonic limb cell atlas resolved in space and time. *Nature* **2024**, *635*, 668–678. https://doi.org/10.1038/s41586-023-06806-x
16. CZI Cell Science Program; Abdulla, S.; Aevermann, B.; Assis, P.; Badajoz, S.; Bell, S.M.; Bezzi, E.; Cakir, B.; Chaffer, J.; Chambers, S.; et al. CZ CELLxGENE Discover: a single-cell data platform for scalable exploration, analysis and modeling of aggregated data. *Nucleic Acids Res.* **2025**, *53*, D886–D900. https://doi.org/10.1093/nar/gkae1142
17. Cao, J.; O'Day, D.R.; Pliner, H.A.; Kingsley, P.D.; Deng, M.; Daza, R.M.; Zager, M.A.; Aldinger, K.A.; Blecher-Gonen, R.; Zhang, F.; et al. A human cell atlas of fetal gene expression. *Science* **2020**, *370*, eaba7721. https://doi.org/10.1126/science.aba7721
18. Sharma, N.; Flaherty, K.; Lezgiyeva, K.; Wagner, D.E.; Klein, A.M.; Ginty, D.D. The emergence of transcriptional identity in somatosensory neurons. *Nature* **2020**, *577*, 392–398. https://doi.org/10.1038/s41586-019-1900-1; Author Correction: *Nature* **2025**, *647*, E6.
19. Baldarelli, R.M.; Smith, C.L.; Ringwald, M.; Richardson, J.E.; Bult, C.J.; Mouse Genome Informatics Group. Mouse Genome Informatics: an integrated knowledgebase system for the laboratory mouse. *Genetics* **2024**, *227*, iyae031. https://doi.org/10.1093/genetics/iyae031
20. Bradford, Y.M.; Van Slyke, C.E.; Ruzicka, L.; Singer, A.; Eagle, A.; Fashena, D.; Howe, D.G.; Frazer, K.; Martin, R.; Paddock, H.; et al. Zebrafish information network, the knowledgebase for Danio rerio research. *Genetics* **2022**, *220*, iyac016. https://doi.org/10.1093/genetics/iyac016
21. Groza, T.; Gomez, F.L.; Mashhadi, H.H.; Muñoz-Fuentes, V.; Gunes, O.; Wilson, R.; Cacheiro, P.; Frost, A.; Keskivali-Bond, P.; Vardal, B.; et al. The International Mouse Phenotyping Consortium: comprehensive knockout phenotyping underpinning the study of human disease. *Nucleic Acids Res.* **2023**, *51*, D1038–D1045. https://doi.org/10.1093/nar/gkac972
22. Gargano, M.A.; Matentzoglu, N.; Coleman, B.; Addo-Lartey, E.B.; Anagnostopoulos, A.V.; Anderton, J.; Avillach, P.; Bagley, A.M.; Bakštein, E.; Balhoff, J.P.; et al. The Human Phenotype Ontology in 2024: phenotypes around the world. *Nucleic Acids Res.* **2024**, *52*, D1333–D1346. https://doi.org/10.1093/nar/gkad1005
23. Liu, L.; Huang, X.; Mamitsuka, H.; Zhu, S. HPOLabeler: improving prediction of human protein-phenotype associations by learning to rank. *Bioinformatics* **2020**, *36*, 4180–4188. https://doi.org/10.1093/bioinformatics/btaa284
24. Liu, L.; Mamitsuka, H.; Zhu, S. HPODNets: deep graph convolutional networks for predicting human protein-phenotype associations. *Bioinformatics* **2022**, *38*, 799–808. https://doi.org/10.1093/bioinformatics/btab729
25. Szklarczyk, D.; Kirsch, R.; Koutrouli, M.; Nastou, K.; Mehryary, F.; Hachilif, R.; Gable, A.L.; Fang, T.; Doncheva, N.T.; Pyysalo, S.; et al. The STRING database in 2023: protein-protein association networks and functional enrichment analyses for any sequenced genome of interest. *Nucleic Acids Res.* **2023**, *51*, D638–D646. https://doi.org/10.1093/nar/gkac1000
26. Köhler, S.; Bauer, S.; Horn, D.; Robinson, P.N. Walking the interactome for prioritization of candidate disease genes. *Am. J. Hum. Genet.* **2008**, *82*, 949–958. https://doi.org/10.1016/j.ajhg.2008.02.013
27. Firth, H.V.; Richards, S.M.; Bevan, A.P.; Clayton, S.; Corpas, M.; Rajan, D.; Van Vooren, S.; Moreau, Y.; Pettett, R.M.; Carter, N.P. DECIPHER: Database of Chromosomal Imbalance and Phenotype in Humans Using Ensembl Resources. *Am. J. Hum. Genet.* **2009**, *84*, 524–533. https://doi.org/10.1016/j.ajhg.2009.03.010
28. Brixi, G.; Durrant, M.G.; Ku, J.; Naghipourfar, M.; Poli, M.; Sun, G.; Brockman, G.; Chang, D.; Fanton, A.; Gonzalez, G.A.; et al. Genome modelling and design across all domains of life with Evo 2. *Nature* **2026**, *652*, 1349–1361. https://doi.org/10.1038/s41586-026-10176-5
29. Kou, I.; Otomo, N.; Takeda, K.; Momozawa, Y.; Lu, H.F.; Kubo, M.; Kamatani, Y.; Ogura, Y.; Takahashi, Y.; Nakajima, M.; et al. Genome-wide association study identifies 14 previously unreported susceptibility loci for adolescent idiopathic scoliosis in Japanese. *Nat. Commun.* **2019**, *10*, 3685. https://doi.org/10.1038/s41467-019-11596-w
30. Yu, H.; Khanshour, A.M.; Ushiki, A.; Otomo, N.; Koike, Y.; Einarsdottir, E.; Fan, Y.; Antunes, L.; Kidane, Y.H.; Cornelia, R.; et al. Association of genetic variation in COL11A1 with adolescent idiopathic scoliosis. *eLife* **2024**, *12*, RP89762. https://doi.org/10.7554/eLife.89762
31. Khanshour, A.M.; Kou, I.; Fan, Y.; Einarsdottir, E.; Makki, N.; Kidane, Y.H.; Kere, J.; Grauers, A.; Johnson, T.A.; Paria, N.; et al. Genome-wide meta-analysis and replication studies in multiple ethnicities identify novel adolescent idiopathic scoliosis susceptibility loci. *Hum. Mol. Genet.* **2018**, *27*, 3986–3998. https://doi.org/10.1093/hmg/ddy306
32. Gschwind, A.R.; Mualim, K.S.; Karbalayghareh, A.; Sheth, M.U.; Dey, K.K.; Jagoda, E.; Nurtdinov, R.N.; Xi, W.; Tan, A.S.; Jones, H.; et al. An encyclopedia of enhancer-gene regulatory interactions in the human genome. *bioRxiv* **2023**. https://doi.org/10.1101/2023.11.09.563812
33. Karczewski, K.J.; Solomonson, M.; Chao, K.R.; Goodrich, J.K.; Tiao, G.; Lu, W.; Riley-Gillis, B.M.; Tsai, E.A.; Kim, H.I.; Zheng, X.; et al. Systematic single-variant and gene-based association testing of thousands of phenotypes in 394,841 UK Biobank exomes. *Cell Genom.* **2022**, *2*, 100168. https://doi.org/10.1016/j.xgen.2022.100168
34. Burgess, S.; Butterworth, A.; Thompson, S.G. Mendelian randomization analysis with multiple genetic variants using summarized data. *Genet. Epidemiol.* **2013**, *37*, 658–665. https://doi.org/10.1002/gepi.21758
35. Bowden, J.; Davey Smith, G.; Haycock, P.C.; Burgess, S. Consistent Estimation in Mendelian Randomization with Some Invalid Instruments Using a Weighted Median Estimator. *Genet. Epidemiol.* **2016**, *40*, 304–314. https://doi.org/10.1002/gepi.21965
36. Hartwig, F.P.; Davey Smith, G.; Bowden, J. Robust inference in summary data Mendelian randomization via the zero modal pleiotropy assumption. *Int. J. Epidemiol.* **2017**, *46*, 1985–1998. https://doi.org/10.1093/ije/dyx102
37. 1000 Genomes Project Consortium; Auton, A.; Brooks, L.D.; Durbin, R.M.; Garrison, E.P.; Kang, H.M.; Korbel, J.O.; Marchini, J.L.; McCarthy, S.; McVean, G.A.; et al. A global reference for human genetic variation. *Nature* **2015**, *526*, 68–74. https://doi.org/10.1038/nature15393
38. Sun, B.B.; Chiou, J.; Traylor, M.; Benner, C.; Hsu, Y.H.; Richardson, T.G.; Surendran, P.; Mahajan, A.; Robins, C.; Vasquez-Grinnell, S.G.; et al. Plasma proteomic associations with genetics and health in the UK Biobank. *Nature* **2023**, *622*, 329–338. https://doi.org/10.1038/s41586-023-06592-6
39. Gerasimavicius, L.; Livesey, B.J.; Marsh, J.A. Loss-of-function, gain-of-function and dominant-negative mutations have profoundly different effects on protein structure. *Nat. Commun.* **2022**, *13*, 3895. https://doi.org/10.1038/s41467-022-31686-6
40. Tuncay, I.O.; Lee, E.K.; Gustafson, A.; Lee, Y.; Jung, D.; Koh, J.Y.; Lee, W.; Lee, S.; Shazand, K. Whole genome sequencing in adolescent idiopathic scoliosis cohort implicates multiple biological pathways. *NPJ Genom. Med.* **2025**, *10*, 67. https://doi.org/10.1038/s41525-025-00520-5
41. Azegami, H.; Murachi, S.; Kitoh, J.; Ishida, Y.; Kawakami, N.; Makino, M. Etiology of idiopathic scoliosis. Computational study. *Clin. Orthop. Relat. Res.* **1998**, (357), 229–236. https://doi.org/10.1097/00003086-199812000-00029
42. Smit, T.H. Adolescent idiopathic scoliosis: The mechanobiology of differential growth. *JOR Spine* **2020**, *3*, e1115. https://doi.org/10.1002/jsp2.1115
