# End-to-End Autonomous Research & Engineering Blueprint
## From Genomic Catalog to Predictive Mechanobiological Framework for Arthrogryposis Multiplex Congenita and Scoliosis (AMC-SC)

**Base Reference:** Latypova, X., et al. (2021). *A Genomic Approach to Delineating the Occurrence of Scoliosis in Arthrogryposis Multiplex Congenita*. Genes, 12(7), 1052. DOI: `10.3390/genes12071052`  
**Document Purpose:** Complete scientific, mathematical, statistical, computational, and software engineering specification designed for end-to-end execution by an autonomous AI research/coding agent.

---

## 1. Executive Summary & Overarching Problem Statement

### 1.1 What Latypova et al. (2021) Accomplished (Baseline)
Latypova et al. established the first descriptive genomic intersection between **Arthrogryposis Multiplex Congenita (AMC)** and **Scoliosis (SC)** using Human Phenotype Ontology (HPO), PubMed curation, Ingenuity Pathway Analysis (IPA), and DECIPHER CNV scraping:
- **Scoliosis gene set ($S$):** $|S| = 908$ genes (895 from HPO `HP:0002650`, 16 from Perez-Machado et al. 2020 with 3 duplicates).
- **AMC gene set ($A$):** $|A| = 444$ genes (402 from Kiefer & Hall 2019, 30 from PubMed 2019-2020, 112 from HPO `HP:0002804` with 94 duplicates and 12 manually validated HPO-unique additions; 6 discarded).
- **Set Partition:**
  - **Intersection ($A \cap S$, AMC-SC):** $227$ genes.
  - **AMC-only ($A \setminus S$):** $217$ genes.
  - **Scoliosis-only ($S \setminus A$):** $681$ genes.
- **DECIPHER CNV hits ($n = 2$):**
  1. **Patient `#260667`:** De novo heterozygous deletion on `chr5` (start `125286403`, length `10,815,843` bp; 133 genes; haploinsufficiency score $50.51$), highlighting *FBN2*, *MEGF10*, and *PITX1*.
  2. **Patient `#262492`:** De novo heterozygous/hemizygous deletion on `chrX` (start `64954439`, length `233,145` bp; 1 gene), isolating *ZC4H2*.

### 1.2 Critical Gaps & Failure Modes to Solve
1. **No Statistical Contrast or Bias Control:** No background enrichment test, no contrast between $A \cap S$ and $A \setminus S$, and no adjustment for PubMed citation bias or asymmetric HPO recall (98.5% for scoliosis vs. 21.7% for AMC).
2. **Gene-Level Aggregation Obscures Allelic Pleiotropy:** Collapsing phenotypes to gene symbols hides domain-level and mechanism-level splits (e.g., *MYH3* causes scoliosis-prone Freeman-Sheldon/DA8 vs. scoliosis-rare DA1/DA2B; Gain-of-Function [GoF] vs. Loss-of-Function [LoF]).
3. **Static, Unsigned Pathway Analysis:** IPA lacks directionality, sign, and developmental timing, generating clinically dangerous drug hits (e.g., curarizing agents against LoF *CHRNG*, which is only expressed through gestational week 33).
4. **Unresolved Contiguous Gene Deletion:** Patient `#260667` deletes 133 genes on chromosome 5; whether *FBN2* acts alone or epistatically with *MEGF10*, *PITX1*, or other unannotated genes inside the locus is unknown.
5. **Unreconciled Biomechanical Paradox:** AMC-SC arises from *opposite* physiological extremes—**hypotonic fetal akinesia** (flaccid force loss in *CHRNA1-G*, *BICD2*, *ZC4H2* yielding early paralytic curves) and **hypercontractile muscular tension** (*MYH3*/*smyhc*, *TNNI2* yielding excessive notochord compression, *Hif3a*-mediated *Vegf* suppression, and vertebral fusions).

### 1.3 The Larger Problem This Pipeline Solves
> **Master Objective:** Build a predictive, quantitative, multi-scale genomic-to-mechanobiological framework that:
> 1. **Quantifies true scoliosis risk across the human genome** using bias-corrected statistics, signed/unsigned graph Laplacian diffusion, persistent homology, and finite-field dynamical systems (**Track A**).
> 2. **Unifies hypotonic and hypercontractile spinal deformities** within a single coupled mechanochemical growing Cosserat elastic-rod bifurcation model (**Track B**).
> 3. **Predicts mechanism-safe, gestational-window-aware therapeutic interventions** by integrating signed causal networks with optimal control simulations (**Track C**).

---

## 2. Repository Architecture & Environment Specification

The autonomous agent must initialize the following modular repository structure:

```text
amc-sc-framework/
├── pyproject.toml
├── README.md
├── configs/
│   ├── pipeline_config.yaml
│   └── mechanobiology_params.yaml
├── data/
│   ├── raw/
│   │   ├── latypova_2021_genes_raw.json       # Exact digitized sets from Fig. 2 & Table 1
│   │   ├── decipher_cnvs.json                 # Patient #260667 & #262492 coordinates
│   │   └── external/                          # Downloaded STRING, HGNC, ClinVar, OmniPath, etc.
│   ├── processed/
│   │   ├── harmonized_gene_sets.parquet       # HGNC-validated A, S, A∩S, A\S, S\A
│   │   ├── interactome_laplacian.npz          # Sparse normalized Laplacian & node index
│   │   ├── chr5_cnv_genes.parquet             # Ensembl genes in Patient #260667 locus
│   │   └── developmental_expression.parquet   # Fetal time-window expression matrix
│   └── results/
│       ├── track_a/                           # Enrichment, diffusion ranks, PH, PDS attractors
│       ├── track_b/                           # Bifurcation diagrams, rod states, control trajectories
│       └── track_c/                           # Signed drug repurposing rankings
├── src/
│   ├── amc_sc/
│   │   ├── __init__.py
│   │   ├── phase0_harmonization.py            # HGNC API resolution, OCR/typo cleaning, QC
│   │   ├── phase0_statistics.py               # Hypergeometric, bias-adjusted logistic, capture-recapture
│   │   ├── track_a_network.py                 # Interactome assembly & sparse Laplacian builder
│   │   ├── track_a_diffusion.py               # Heat kernel, RWR, signed contrast, permutation nulls
│   │   ├── track_a_cnv_dissection.py          # Chr5 133-gene ranking & epistatic scoring
│   │   ├── track_a_topology.py                # Persistent homology (Vietoris-Rips H0/H1/H2)
│   │   ├── track_a_pds.py                     # Finite-field F_2/F_3 Polynomial Dynamical Systems
│   │   ├── track_a_validation.py              # CV benchmarks + AIS GWAS (MAGMA/LDSC) bridge
│   │   ├── track_b_rod_model.py               # Growing 3D Cosserat/Kirchhoff rod physics
│   │   ├── track_b_mechanochem.py             # Coupled Piezo2/ECM + Hif3a/Vegf PDE/ODE kinetics
│   │   ├── track_b_bifurcation.py             # Stability analysis, phase diagrams, continuation
│   │   ├── track_b_control.py                 # In silico drug control (blebbistatin, Hif3a siRNA)
│   │   └── track_c_causal_drugs.py            # Signed SCMs + temporal masks + L1000 reversal
├── tests/
│   ├── test_harmonization.py
│   ├── test_diffusion_math.py
│   ├── test_topology_pds.py
│   └── test_mechanobiology_physics.py
├── scripts/
│   ├── run_all.py                             # Master orchestrator DAG
│   └── generate_report.py                     # Automated manuscript & figure compiler
└── reports/
    ├── figures/
    └── final_technical_report.md
```

### Required Python Stack (`Python >= 3.11`)
- **Core Scientific:** `numpy`, `scipy`, `pandas`, `polars`, `pyarrow`, `statsmodels`, `scikit-learn`, `lifelines`
- **Graph, Topology & Algebra:** `networkx`, `igraph`, `ripser`, `persim`, `gudhi`, `sympy`, `z3-solver`
- **Bioinformatics / APIs:** `requests`, `mygene`, `gseapy`, `biopython`
- **Dynamical Systems & Optimization:** `jax` or `numba` (optional acceleration), `scipy.integrate`, `scipy.optimize`
- **Visualization & Testing:** `matplotlib`, `seaborn`, `plotly`, `pytest`, `pydantic`, `pyyaml`

---

## 3. Phase 0: Data Ingestion, Hygiene, and Statistical Foundations

### 3.1 Ground-Truth Extraction & Mandatory Data Hygiene
The source PDF contains known typographical, OCR homoglyph, and curation inconsistencies that **must** be programmatically corrected and logged before any analysis:

1. **Known Paper & OCR Discrepancies to Sanitize:**
   - Replace non-ASCII Unicode homoglyphs (e.g., Cyrillic lookalikes in PDF text extraction such as `MYH3`, `TNNT3`, `TTPA`, `ACTA1`, `ACTB`). Enforce strict `^[A-Z0-9-]+$` ASCII validation before lookup.
   - `MGF10` (Abstract & p. 10) $\rightarrow$ `MEGF10`.
   - `CACN1E` (p. 4) $\rightarrow$ `CACNA1E`.
   - `SPAR` (Table 1 Mitochondria) $\rightarrow$ `SPART`.
   - `KHL7` (Fig. 2 AMC-only) $\rightarrow$ `KLHL7`.
   - `LG14` (Fig. 2 AMC-only) $\rightarrow$ `LGI4`.
   - `ERLIN1` vs. `ERLIN2` (Table 1 Homeostasis text describes `ERLIN1`, gene list contains `ERLIN2`; keep `ERLIN2` in $A \cap S$ and `ERLIN1` in $S \setminus A$ per Fig. 2).
   - `BCN2` $\rightarrow$ `BNC2`, `TT12` $\rightarrow$ `TTI2`, `KCNQ10T1` $\rightarrow$ `KCNQ1OT1`, `PTLAH` $\rightarrow$ resolve via HGNC alias check (likely `PTHLH` duplicate or `PTCH1` artifact; flag and log explicitly).
   - `2C4H2` (p. 10 text typo) $\rightarrow$ `ZC4H2`.
   - `Figure 1` mislabels the 13 literature-unique scoliosis genes as "Only HPO database" (should be "Only Literature").
2. **HGNC Canonicalization (`phase0_harmonization.py`):**
   - Query the HGNC REST API (`https://rest.genenames.org/fetch/symbol/{sym}` and `/search/{sym}`) or download the complete HGNC dataset (`hgnc_complete_set.txt`).
   - Map every symbol to `(hgnc_id, approved_symbol, ensembl_gene_id, entrez_id, locus_group, chromosome)`.
   - Verify exact post-cleaning set cardinalities and assert zero unintended overlap between $A \cap S$, $A \setminus S$, and $S \setminus A$.
   - Record all aliases, withdrawn symbols, and non-coding RNAs (e.g., `RMRP`, `H19`, `SNORD115-1`, `KCNQ1OT1`) in a machine-readable audit table `harmonization_audit.csv`.

### 3.2 Mathematical Specification: Bias-Corrected Statistical Analysis (`phase0_statistics.py`)

#### 3.2.1 Hypergeometric Overlap Test
Let $U$ be the background universe of HGNC protein-coding genes ($N = |U| \approx 19{,}500$; run sensitivity checks with $N \in \{19{,}500, 22{,}000, |V_{\text{STRING}}|\}$). Let $K = |S|$, $n = |A|$, and $k = |A \cap S|$. Under random sampling without replacement:
$$P(X \ge k) = \sum_{i=k}^{\min(n, K)} \frac{\binom{K}{i} \binom{N - K}{n - i}}{\binom{N}{n}}$$
Compute the exact fold-enrichment $\text{FE} = \frac{k N}{n K}$ and log-odds ratio with 95% Wilson/exact confidence intervals.

#### 3.2.2 Differential Contrast Modeling ($A \cap S$ vs. $A \setminus S$) Controlling for Confounders
To test whether functional category $c$ (from Latypova Table 1, GO Biological Process, Reactome, or MSigDB) is specifically enriched for **scoliosis within AMC** (rather than generic AMC biology), fit a penalized logistic regression over all $g \in A$:
$$\operatorname{logit}\left(P(Y_g = 1 \mid \mathbf{x}_g)\right) = \beta_0 + \beta_c \mathbb{I}(g \in c) + \beta_1 \log(\text{CDS\_Len}_g) + \beta_2 \log(1 + \text{PubMedCount}_g) + \beta_3 \tau_g + \beta_4 \text{pLI}_g$$
where:
- $Y_g = 1$ if $g \in A \cap S$, and $Y_g = 0$ if $g \in A \setminus S$.
- $\text{CDS\_Len}_g$ is canonical coding sequence length (controls for mutation target size).
- $\text{PubMedCount}_g$ is total PubMed citations linked via NCBI `gene2pubmed` (controls for literature ascertainment bias).
- $\tau_g \in [0, 1]$ is the Yanai tissue-specificity index computed from GTEx v8 median TPMs across tissues.
- $\text{pLI}_g$ / $\text{LOEUF}_g$ is gnomAD constraint.
Apply Benjamini-Hochberg FDR correction across all tested pathways ($q < 0.05$).

#### 3.2.3 Capture-Recapture Estimation of Undiscovered AMC Genes
Model the literature curation ($L$, $n_1 = 432$) and HPO curation ($H$, $n_2 = 106$ validated; $m_2 = 94$ overlap) as a two-list ecological capture-recapture experiment. Compute the **Chapman-adjusted Lincoln-Petersen estimator** for total true AMC genes $\hat{N}_{\text{AMC}}$ and its variance:
$$\hat{N}_{\text{AMC}} = \frac{(n_1 + 1)(n_2 + 1)}{m_2 + 1} - 1, \qquad \widehat{\operatorname{Var}}(\hat{N}_{\text{AMC}}) = \frac{(n_1 + 1)(n_2 + 1)(n_1 - m_2)(n_2 - m_2)}{(m_2 + 1)^2 (m_2 + 2)}$$
Extend to a **3-source log-linear capture-recapture model** by adding OMIM/Orphanet AMC queries as List 3 ($n_3$), fitting interaction terms $(\lambda_{12}, \lambda_{13}, \lambda_{23})$ selected via AIC/BIC to account for positive source dependence and estimate the missing fraction of AMC and AMC-SC genes.

#### 3.2.4 Longitudinal Competing-Risks Survival Specification (Clinical Registry Module)
Define a reusable statistical module (`fit_competing_risks`) for longitudinal cohorts (e.g., Shriners AMC Registry) where patients face mutually exclusive scoliosis subtypes $k \in \{1:\text{prenatal}, 2:\text{early paralytic}, 3:\text{late idiopathic-like}\}$. Model the **Fine-Gray subdistribution hazard**:
$$\bar{\lambda}_k(t \mid \mathbf{Z}_i) = \bar{\lambda}_{k,0}(t) \exp\left(\boldsymbol{\gamma}_k^\top \mathbf{Z}_i\right)$$
with cumulative incidence function $\text{CIF}_k(t \mid \mathbf{Z}_i) = 1 - \exp\left(-\int_0^t \bar{\lambda}_k(u \mid \mathbf{Z}_i)\,du\right)$, where $\mathbf{Z}_i$ encodes pathway burden vectors and Track B biomechanical regime classifications. Validate the implementation on synthetic survival benchmarks until real registry data is attached.

---

## 4. Track A: Mathematical Specification & Python Graph-Diffusion, Topological, and Algebraic Pipeline

### 4.1 Multi-Layer Weighted Interactome Construction (`track_a_network.py`)
Construct an undirected, weighted biological graph $G = (V, E, W)$ where $V$ represents all HGNC protein-coding genes ($|V| \approx 19{,}000$):
1. **Base Edges:** Download STRING v12.0 human links (`9606.protein.links.detailed.v12.0.txt.gz`). Filter out pure text-mining edges (to prevent circularity with PubMed curation!) by recomputing a **no-textmining combined score** from `experimental`, `database`, `coexpression`, `neighborhood`, `fusion`, and `cooccurence` channels using STRING's probabilistic independence formula:
   $$s_{ij}^{\text{no-TM}} = 1 - \prod_{m \in \mathcal{M}_{\text{no-TM}}} \left(1 - \frac{s_{ij}^{(m)} - p_0}{1 - p_0}\right)_{+}$$
   where $p_0 = 0.041$ is STRING's prior probability. Retain edges with $s_{ij}^{\text{no-TM}} \ge 0.40$ (sensitivity checks at $0.70$).
2. **Tissue-Specific Reweighting (Developmental Neuromuscular/Skeletal Layer):** Let $e_{i,\text{NMS}}$ be the normalized expression of gene $i$ in fetal skeletal muscle, spinal cord/motor neurons, cartilage/chondrocytes, and paraspinal mesoderm (from Human Developmental Cell Atlas / GTEx skeletal muscle & spinal cord). Define tissue-aware edge weights:
   $$w_{ij}^{\text{tissue}} = s_{ij}^{\text{no-TM}} \cdot \left(\lambda_{\text{base}} + (1 - \lambda_{\text{base}}) \sqrt{\tilde{e}_{i,\text{NMS}} \tilde{e}_{j,\text{NMS}}}\right), \qquad \lambda_{\text{base}} = 0.2$$
3. **Graph Operators:** Let $W \in \mathbb{R}_{\ge 0}^{|V| \times |V|}$ be the symmetric sparse adjacency matrix (`scipy.sparse.csr_matrix`) with zero diagonal, and $D = \operatorname{diag}(d_1, \dots, d_{|V|})$ where $d_i = \sum_j w_{ij}$. Define:
   - **Symmetric Normalized Adjacency:** $\tilde{W} = D^{-1/2} W D^{-1/2}$
   - **Symmetric Normalized Graph Laplacian:** $\mathcal{L}_{\text{sym}} = I - D^{-1/2} W D^{-1/2}$
   - **Random Walk Transition Matrix:** $P = D^{-1} W$

### 4.2 Unsigned & Signed Contrastive Network Diffusion (`track_a_diffusion.py`)

Implement three complementary propagation models and benchmark them head-to-head:

#### Model 1: Heat Kernel Diffusion (Continuous-Time)
$$\frac{d\mathbf{f}(t)}{dt} = -\mathcal{L}_{\text{sym}} \mathbf{f}(t) \implies \mathbf{f}(t) = \exp(-t \mathcal{L}_{\text{sym}}) \mathbf{f}_0$$
- **Numerical Implementation:** Do **not** explicitly invert or eigendecompose $\mathcal{L}_{\text{sym}}$ (which requires $O(|V|^3)$). Use `scipy.sparse.linalg.expm_multiply(-t * L_sym, f0)` (Al-Mohy & Higham Krylov/scaling-and-squaring algorithm), which operates in $O(|E|)$ per matrix-vector product.
- Tune diffusion time $t \in \{0.05, 0.1, 0.25, 0.5, 1.0, 2.0\}$ via nested cross-validation.

#### Model 2: Random Walk with Restart (RWR / Personalized PageRank)
$$\mathbf{f}^* = (1 - \alpha) (I - \alpha \tilde{W})^{-1} \mathbf{f}_0$$
- **Numerical Implementation:** Solve the sparse linear system $(I - \alpha \tilde{W}) \mathbf{f}^* = (1 - \alpha) \mathbf{f}_0$ via Conjugate Gradient (`scipy.sparse.linalg.cg`, since $I - \alpha \tilde{W}$ is symmetric positive definite for $\alpha \in (0, 1)$) to tolerance $10^{-10}$. Tune restart probability $r = 1 - \alpha \in \{0.1, 0.3, 0.5, 0.7\}$.

#### Model 3: Signed Contrastive Diffusion (Isolating Scoliosis-Specificity inside AMC)
Standard diffusion blurs generic AMC biology with scoliosis-driving biology. Define a **zero-mean signed seed vector** $\mathbf{f}_0^{(\pm)} \in \mathbb{R}^{|V|}$:
$$(\mathbf{f}_0^{(\pm)})_i = \begin{cases} +\dfrac{1}{|A \cap S|} & \text{if } i \in A \cap S \\ -\dfrac{1}{|A \setminus S|} & \text{if } i \in A \setminus S \\ 0 & \text{otherwise} \end{cases}$$
Because $\mathbf{1}^\top \mathbf{f}_0^{(\pm)} = 0$, the diffused vector $\mathbf{f}^{(\pm)} = (1 - \alpha)(I - \alpha \tilde{W})^{-1} \mathbf{f}_0^{(\pm)}$ measures **net pull toward the AMC-SC module relative to the AMC-without-scoliosis module**. Positive scores identify scoliosis-predisposing mechanisms; negative scores identify contracture-only mechanisms.

#### Degree-Matched Permutation Null (Hub Bias Elimination)
High-degree hubs (e.g., *AKT1*, *HRAS*, *UBC*) artificially accumulate diffusion mass. For every gene $i \in V$, compute an empirical $z$-score across $B = 1{,}000$ degree-stratified null draws:
1. Partition $V$ into logarithmic degree bins (e.g., 20 equal-frequency bins).
2. For permutation $b = 1, \dots, B$, sample random seed sets $A_{\text{rand}}^{(b)}$ matching the exact degree-bin distribution of the true seeds, and compute $\mathbf{f}^{(b)}$.
3. Compute gene-wise standardized score and empirical $p$-value:
   $$z_i = \frac{f_i - \mu_i^{\text{null}}}{\sigma_i^{\text{null}} + \epsilon}, \qquad p_i = \frac{1 + \sum_{b=1}^{B} \mathbb{I}(f_i^{(b)} \ge f_i)}{B + 1}$$
   Apply Benjamini-Hochberg FDR across all non-seed genes ($q_i < 0.05$) to produce the genome-wide **Novel AMC-SC Candidate Atlas**.

### 4.3 Dissecting DECIPHER Patient `#260667` (Chr5 10.82 Mb Deletion) (`track_a_cnv_dissection.py`)
Solve whether Patient `#260667`'s phenotype is monogenic (*FBN2* alone) or oligogenic/epistatic across the 133 deleted genes:
1. **Coordinate Resolution:** Verify DECIPHER Patient `#260667` coordinates (`chr5:125286403-136102246`) genome build (GRCh37 vs. GRCh38) via Ensembl REST API (`/overlap/region/human/...` and `/map/human/GRCh37/.../GRCh38`). Confirm that *FBN2*, *MEGF10*, and *PITX1* fall inside the exact interval.
2. **Per-Gene Candidate Scoring:** For every gene $g \in \mathcal{D}_{\text{chr5}}$ inside the deletion, compute a composite contiguous-gene pathogenicity score:
   $$S_{\text{CNV}}(g) = w_1 z_g^{\text{RWR}} + w_2 z_g^{\text{contrast}} + w_3 \Phi^{-1}(\text{pHaplo}_g) + w_4 \tilde{e}_{g,\text{NMS}}$$
   where $\text{pHaplo}_g$ is the Collins et al. (2022) dosage-sensitivity probability (or gnomAD LOEUF).
3. **Pairwise & Higher-Order Epistatic Synergy Test:** Compute the pairwise diffusion kernel $K_{ij} = [(1-\alpha)(I - \alpha \tilde{W})^{-1}]_{ij}$ between all pairs $(g_a, g_b) \in \mathcal{D}_{\text{chr5}} \times \mathcal{D}_{\text{chr5}}$ and their joint coverage of distinct AMC-SC sub-modules (ECM/cytoskeleton vs. neuromuscular/myopathy vs. hindlimb patterning). Test whether `FBN2 + MEGF10 + PITX1` (or an alternative subset inside $\mathcal{D}_{\text{chr5}}$) achieves significantly higher multi-module disruption than random same-size deletion windows across the genome ($p_{\text{emp}}$ via 1,000 shifted 10.82 Mb genomic windows).

### 4.4 Algebraic Topology: Persistent Homology of Disease Modules (`track_a_topology.py`)
Test the hypothesis that scoliosis arises when mutations disrupt **redundant regulatory feedback loops** ($H_1$ cycles) rather than isolated linear cascades:
1. **Metric Space Embedding:** Define the symmetric **diffusion distance** at scale $t$ between genes $i$ and $j$:
   $$d_t(i, j) = \left\| \mathbf{p}_t(i, \cdot) - \mathbf{p}_t(j, \cdot) \right\|_2, \qquad \mathbf{p}_t(i, \cdot) = \left(e^{-t\mathcal{L}_{\text{sym}}}\right)_{i, \cdot}$$
   Compute pairwise distance matrices $D_{A \cap S} \in \mathbb{R}^{227 \times 227}$ and $D_{A \setminus S} \in \mathbb{R}^{217 \times 217}$ (also compute shortest-path distance matrices $D^{\text{SP}}$ with edge lengths $\ell_{ij} = -\log(w_{ij})$).
2. **Vietoris-Rips Filtration:** Using `ripser(D, distance_matrix=True, maxdim=2)`, compute persistence diagrams $\text{PD}_k(A \cap S)$ and $\text{PD}_k(A \setminus S)$ for homology dimensions $k \in \{0, 1, 2\}$:
   - $H_0$: Connected functional sub-syndromes (clustering persistence).
   - $H_1$: 1-dimensional loops (compensatory feedback / cross-talk pathways).
   - $H_2$: 2-dimensional voids (higher-order multi-pathway cages).
3. **Statistical Comparison:** Compute total persistence $\text{TP}_k = \sum_{(b,d) \in \text{PD}_k} (d - b)$, persistence entropy $E_k = -\sum_i \frac{l_i}{L} \log\left(\frac{l_i}{L}\right)$ (where $l_i = d_i - b_i$), and Wasserstein-2 distances $W_2(\text{PD}_k(A \cap S), \text{PD}_k(A \setminus S))$. Assess statistical significance against $B = 500$ size- and degree-matched random subgraphs from $A$. Extract exact **representative generator cycles** for the longest-persisting $H_1$ loops in $A \cap S$ to pinpoint critical feedback circuits.

### 4.5 Finite-Field Polynomial Dynamical Systems (PDS) (`track_a_pds.py`)
Formalize two core developmental switches highlighted by Latypova et al. into exact algebraic dynamical systems over a finite field $\mathbb{F}_p$:

#### Subnetwork 1: Myogenesis Switch (*MYOD1* / *LncMyoD* / *IMP2* / *IGF2* / *AKT1* / *MYH3* / *TNNI2*)
Define state vector $\mathbf{x} = (x_1, \dots, x_n) \in \mathbb{F}_3^n$ where $0 = \text{LoF / Off}$, $1 = \text{Wild-Type / Basal}$, $2 = \text{GoF / Hyperactive}$ (also build a binary $\mathbb{F}_2^n$ Boolean version for exact Groebner basis verification). Construct polynomial update functions $f_i \in \mathbb{F}_p[x_1, \dots, x_n]$ encoding biological interactions:
- $x_{\text{LncMyoD}}(t+1) = f_{\text{act}}(x_{\text{MYOD1}}(t))$
- $x_{\text{IMP2}}(t+1) = f_{\text{inh}}(x_{\text{LncMyoD}}(t))$
- $x_{\text{IGF2}}(t+1) = f_{\text{imprint}}(x_{\text{ICR1\_meth}}, x_{\text{IMP2}}(t))$
- $x_{\text{AKT}}(t+1) = f_{\text{sig}}(x_{\text{IGF2}}(t), x_{\text{NRG}}(t))$
- $x_{\text{MyoDiff}}(t+1) = f_{\text{diff}}(x_{\text{MYOD1}}(t), x_{\text{AKT}}(t), x_{\text{MYMK}}(t))$

#### Subnetwork 2: Chondrogenesis & Ossification Switch (*GDF5* / *BMPR1B* / *NOG* / *SMAD* / *FGFR3* / *SOX9* / *HIF3A* / *VEGF*)
Encode the paradoxical dual regulation of *GDF5* (positive via *BMPR1B* $\rightarrow$ *SMAD*, negative via *NOG*) and *FGFR3* attenuation of cartilage growth, coupled to *TNNI2*-induced *HIF3A* $\dashv$ *VEGF*.

#### Algebraic Tasks:
1. **Fixed-Point Enumeration:** Use `sympy.groebner` (or `z3-solver` over $\mathbb{F}_2 / \mathbb{F}_3$) to solve the ideal:
   $$I = \langle f_1(\mathbf{x}) - x_1, \; \dots, \; f_n(\mathbf{x}) - x_n, \; x_1^p - x_1, \; \dots, \; x_n^p - x_n \rangle$$
   Enumerate all fixed-point attractors and limit cycles via state-transition graph (STG) traversal.
2. **Mutant Basin Analysis:** Fix mutant alleles (e.g., $x_{\text{MYOD1}} \equiv 0$, $x_{\text{ICR1}} \equiv 0$, $x_{\text{TNNI2}} \equiv 2$) and measure the shift in basin-of-attraction sizes toward pathological attractors (`Fetal_Akinesia`, `Delayed_Ossification`, `Hypercontractile_Fusion`).
3. **Minimal Intervention Set (Algebraic Control):** Solve for the minimum-cardinality control intervention $U \subseteq \{1, \dots, n\}$ (fixing target node values $x_j = u_j$) such that every mutant state converges to the healthy developmental attractor.

### 4.6 Validation & Rare-to-Common Genetic Bridge (`track_a_validation.py`)
1. **5-Fold Stratified Cross-Validation:** Hold out 20% of $A \cap S$ genes per fold (stratified by functional class), re-run Heat Kernel, RWR, and Signed Contrastive Diffusion, and compute **AUROC**, **AUPRC**, and **Top-$k$ Recall ($k \in \{25, 50, 100, 200\}$)** against two baselines: (a) random ranking, (b) degree-only ranking. Target threshold: $\text{AUROC} \ge 0.80$ on $A \cap S$ vs. genome background and statistically significant lift ($p < 0.01$, DeLong test) on $A \cap S$ vs. $A \setminus S$.
2. **Rare-to-Common AIS GWAS Convergence Test:** Download publicly available Adolescent Idiopathic Scoliosis (AIS) GWAS summary statistics (e.g., from GWAS Catalog: Kou et al. 2019 / Khanshour et al. 2018 / Japan/UK Biobank AIS GWAS). Perform gene-level aggregation (MAGMA or VEGAS2-equivalent LD-aware $\chi^2$ test) and test whether common AIS polygenic association is significantly enriched in:
   - $A \cap S$ vs. $A \setminus S$ (one-sided Mann-Whitney U + competitive regression).
   - Top-200 novel diffusion-predicted AMC-SC genes vs. background.

---

## 5. Track B: Coupled Mechanochemical Elastic-Rod Bifurcation Model

### 5.1 Scientific Hypothesis to Formalize
Latypova et al. reveal a fundamental paradox: scoliosis in AMC occurs under **two opposite mechanical states**:
- **State I (Hypotonic / Akinetic):** Loss of neural drive or neuromuscular junction transmission (*CHRNA1-G*, *MUSK*, *BICD2*, *ZC4H2*, *GLE1*) leads to sub-physiological muscle loading $\rightarrow$ loss of mechanical stimulation $\rightarrow$ osteopenia/soft spine + pelvic obliquity $\rightarrow$ **long C-shaped paralytic thoracolumbar curve**.
- **State II (Hypercontractile):** Gain-of-function sarcomeric mutations (*MYH3*, *TNNI2*, *TPM2*) generate excessive contractile tension $\rightarrow$ compressive overload of the developing notochord/vertebral column $\rightarrow$ mechanical buckling + local hypoxia (*Hif3a* $\uparrow$, *Vegf* $\downarrow$) $\rightarrow$ **notochord kinks, vertebral fusions, and rigid contractural scoliosis**.
- **State III (Asymmetric / Borderline):** Moderate bilateral imbalance or ECM laxity (*FBN1/2*, *COL1A1/2*, *COL6A1-3*) excites higher-order elastic buckling modes $\rightarrow$ **balanced thoracic/thoracolumbar idiopathic-like double curve**.

Track B translates these qualitative mechanisms into a unified nonlinear continuum-mechanics and reaction-diffusion dynamical system.

### 5.2 Governing Continuum Equations: Growing 3D Kirchhoff / Cosserat Rod (`track_b_rod_model.py`)

Model the embryonic/fetal vertebral column (notochord $\rightarrow$ cartilaginous anlage $\rightarrow$ ossifying spine) as a slender, unshearable, inextensible growing Kirchhoff elastic rod of instantaneous length $L(t)$ parameterized by material coordinate $s \in [0, L(t)]$, with centerline position $\mathbf{r}(s, t) \in \mathbb{R}^3$ and orthonormal material director triad $\{\mathbf{d}_1(s,t), \mathbf{d}_2(s,t), \mathbf{d}_3(s,t)\}$ where $\mathbf{d}_3 = \partial_s \mathbf{r}$ is the unit tangent.

#### 5.2.1 Kinematics
The Darboux strain vector $\boldsymbol{\kappa}(s, t) = \kappa_1 \mathbf{d}_1 + \kappa_2 \mathbf{d}_2 + \kappa_3 \mathbf{d}_3$ encodes coronal bending ($\kappa_1$), sagittal bending ($\kappa_2$), and axial twist/torsion ($\kappa_3$, capturing vertebral rotation in 3D scoliosis):
$$\frac{\partial \mathbf{d}_i}{\partial s} = \boldsymbol{\kappa} \times \mathbf{d}_i, \qquad i \in \{1, 2, 3\}$$
Rod elongation follows a developmental growth law $L(t) = L_0 \exp\left(\int_0^t g_{\text{axial}}(u)\,du\right)$, where $g_{\text{axial}}$ is modulated by chondrogenic signaling (*FGFR3*, *GDF5*, *SOX9*, *IGF2*).

#### 5.2.2 Quasi-Static Force & Moment Balance
Because morphogenetic timescales (weeks) vastly exceed inertial elastic wave timescales (milliseconds), the rod evolves through quasi-static mechanical equilibria at each gestational time $t$:
$$\frac{\partial \mathbf{n}}{\partial s} + \mathbf{f}_{\text{muscle}}(s, t) + \mathbf{f}_{\text{visc}}(s, t) + \mathbf{f}_{\text{ext}}(s, t) = \mathbf{0}$$
$$\frac{\partial \mathbf{m}}{\partial s} + \mathbf{d}_3 \times \mathbf{n} + \mathbf{l}_{\text{muscle}}(s, t) = \mathbf{0}$$
where:
- $\mathbf{n}(s, t)$ is the internal resultant force vector (axial compression $N_3 = \mathbf{n} \cdot \mathbf{d}_3$ and shear forces $N_1, N_2$).
- $\mathbf{m}(s, t)$ is the internal bending/twisting moment vector.
- $\mathbf{f}_{\text{ext}}(s, t)$ represents surrounding soft-tissue elastic foundation (Winkler foundation $-k_{\text{tissue}}(s) \mathbf{u}_\perp$ from trunk/ribcage confinement) plus intrauterine crowding boundary loads or postnatal gravity.
- $\mathbf{f}_{\text{muscle}}(s, t)$ and $\mathbf{l}_{\text{muscle}}(s, t)$ are distributed follower forces and moments generated by bilateral paraspinal muscle bundles (left/right moment arms $\pm h(s) \mathbf{d}_2$).

#### 5.2.3 Constitutive Law (Genetically Modulated Rigidity & Intrinsic Curvature)
$$\mathbf{m}(s, t) = \mathbf{B}(s, t) \left(\boldsymbol{\kappa}(s, t) - \boldsymbol{\kappa}^0(s, t)\right), \qquad \mathbf{B}(s, t) = \operatorname{diag}\left(EI_1(s,t), \; EI_2(s,t), \; GJ(s,t)\right)$$
where $\boldsymbol{\kappa}^0(s, t)$ is the stress-free intrinsic curvature evolving via Hueter-Volkmann load-dependent asymmetric growth:
$$\frac{\partial \boldsymbol{\kappa}^0}{\partial t} = \frac{1}{\tau_{\text{HV}}} \left(\eta_{\text{HV}} \left(\boldsymbol{\kappa} - \boldsymbol{\kappa}^0\right) - \gamma_0 \boldsymbol{\kappa}^0\right)$$
(compressive stress on the concave side inhibits physeal growth, locking elastic deflection into permanent structural wedging).

### 5.3 Coupled Mechanochemical Kinetics (`track_b_mechanochem.py`)

Map the functional gene classes from Latypova Table 1 directly onto four coupled state fields along the spine $s \in [0, L(t)]$:

#### 1. Bilateral Neuromuscular Active Force ($F_L, F_R$)
$$F_{L/R}(s, t) = F_{\max} \cdot \underbrace{a_{\text{NMJ}}(t; \theta_{\text{NMJ}})}_{\text{CHRNA1-G, MUSK, BICD2, ZC4H2}} \cdot \underbrace{\beta_{\text{sarcomere}}(\theta_{\text{myo}})}_{\text{MYH3, TNNI2, MYBPC1, ACTA1, NEB}} \cdot \left(1 \pm \frac{\delta}{2}\right) \cdot (1 - u_{\text{bleb}}(t))$$
- Total axial compressive load induced by bilateral paraspinal muscles: $P_{\text{ax}}(s, t) = F_L(s, t) + F_R(s, t)$.
- Net lateral bending moment from bilateral asymmetry $\delta$: $M_{\text{asym}}(s, t) = h(s) \left(F_L(s, t) - F_R(s, t)\right)$.
- Therapeutic control input $u_{\text{bleb}}(t) \in [0, 1)$ models myosin ATPase inhibition (e.g., para-aminoblebbistatin).

#### 2. Mechanotransduction-Driven Stiffness Remodeling ($EI(s, t)$)
Piezo2-mediated mechanosensing responds to cyclic fetal movement strain $\epsilon_{\text{cyc}}(s, t) \propto a_{\text{NMJ}} \cdot \text{freq}_{\text{kick}}(t)$:
$$\mathcal{M}(\epsilon_{\text{cyc}}) = \frac{\epsilon_{\text{cyc}}^{n_P}}{K_{\text{Piezo}}^{n_P} + \epsilon_{\text{cyc}}^{n_P}}$$
Stiffness $EI(s, t)$ evolves through ECM collagen/fibrillin synthesis (*COL1A1*, *COL2A1*, *FBN1/2*) and VEGF-dependent endochondral ossification:
$$\frac{\partial (EI)}{\partial t} = \underbrace{k_{\text{ecm}} \theta_{\text{ECM}} \cdot \mathcal{M}(\epsilon_{\text{cyc}}) \cdot \frac{V(s,t)}{K_{V,\text{oss}} + V(s,t)} \left(EI_{\max} - EI\right)}_{\text{Load- \& angiogenesis-driven maturation}} - \underbrace{\gamma_{\text{deg}} \left(1 - \mathcal{M}(\epsilon_{\text{cyc}})\right) \left(EI - EI_{\min}\right)}_{\text{Disuse / akinesia osteopenia}}$$

#### 3. Compression-Induced Hypoxia (*Hif3a*) & Angiogenesis (*Vegf*) Axis
Directly formalizes the *Tnni2* gain-of-function mechanism from Latypova et al. (Zhu et al. 2014): excessive compressive notochord stress $\sigma_{\text{comp}}(s, t) = \max\left(0, \frac{-N_3(s,t)}{A_{\text{cs}}} + \frac{R_{\text{rod}} \|\mathbf{m}(s,t)\|}{I(s,t)}\right)$ elevates *Hif3a* ($H$), suppressing *Vegf* ($V$):
$$\frac{\partial H}{\partial t} = D_H \frac{\partial^2 H}{\partial s^2} + k_H \cdot \frac{\sigma_{\text{comp}}^{m_H}}{K_\sigma^{m_H} + \sigma_{\text{comp}}^{m_H}} \left(1 - u_{\text{siRNA}}(t)\right) - \gamma_H H$$
$$\frac{\partial V}{\partial t} = D_V \frac{\partial^2 V}{\partial s^2} + \frac{k_V}{1 + (H / K_H)^{m_V}} - \gamma_V V$$
where $u_{\text{siRNA}}(t) \in [0, 1)$ models *Hif3a* RNAi / PHD inhibition therapy.

#### 4. Vertebral Synostosis / Fusion Indicator ($\phi_{\text{fuse}}(s, t) \in [0, 1]$)
Persistent local notochord kinking ($\|\boldsymbol{\kappa}(s,t)\| > \kappa_{\text{kink}}$) combined with hypoxia-impaired segmentation ($V < V_{\text{crit}}$) drives irreversible intervertebral fusion:
$$\frac{\partial \phi_{\text{fuse}}}{\partial t} = k_{\text{fuse}} (1 - \phi_{\text{fuse}}) \cdot \sigma_{\text{sig}}\left(\|\boldsymbol{\kappa}\| - \kappa_{\text{kink}}\right) \cdot \sigma_{\text{sig}}\left(V_{\text{crit}} - V\right)$$
where $\sigma_{\text{sig}}(z) = (1 + e^{-\beta z})^{-1}$ is a smooth sigmoid.

### 5.4 Non-Dimensionalization & Analytical Bifurcation Structure (`track_b_bifurcation.py`)

Scale length by $L$, time by developmental horizon $T_{\text{gest}}$, stiffness by $EI_{\text{WT}}$, and force by the fundamental Euler buckling scale $P_E = \frac{\pi^2 EI_{\text{WT}}}{L^2}$. This yields **four dimensionless governing parameters**:

| Dimensionless Group | Definition | Biological / Genetic Meaning |
| :--- | :--- | :--- |
| **Contractility Number ($\Pi_F$)** | $\Pi_F = \dfrac{P_{\text{ax}} L^2}{\pi^2 EI_{\text{WT}}}$ | Ratio of active muscle compression to wild-type spinal buckling threshold. |
| **Stiffness Ratio ($\Pi_E$)** | $\Pi_E = \dfrac{EI_{\text{eff}}}{EI_{\text{WT}}}$ | Combined ECM/collagen + ossification flexural rigidity relative to wild type. |
| **Mechanotransduction Ratio ($\Pi_M$)** | $\Pi_M = \dfrac{\epsilon_{\text{cyc}}}{K_{\text{Piezo}}}$ | Ratio of fetal movement strain to *PIEZO2* activation threshold. |
| **Asymmetry Index ($\Pi_\delta$)** | $\Pi_\delta = \dfrac{|F_L - F_R|}{F_L + F_R}$ | Bilateral paraspinal neuromuscular imbalance. |

#### Exact Analytical Stability Corridor (2D Planar Reduction for Verification)
For the planar reduction $\theta(s)$ with elastic Winkler foundation stiffness $\bar{k} = \frac{k_{\text{tissue}} L^4}{\pi^4 EI_{\text{eff}}}$ and simply supported ends, linearizing around the straight spine $\theta \equiv 0$ yields buckling modes $n \in \{1, 2, 3, \dots\}$ with critical contractility threshold:
$$\Pi_{F,\text{crit}}(n) = \Pi_E \left(n^2 + \frac{\bar{k}}{n^2}\right)$$
- **Mode $n = 1$ (Single C-Curve):** Minimizes $\Pi_{F,\text{crit}}$ when soft-tissue confinement is weak ($\bar{k} < 4$) $\rightarrow$ **Paralytic / C-shaped thoracolumbar scoliosis**.
- **Mode $n = 2$ (Double S-Curve):** Becomes the primary buckling mode when thoracic/trunk confinement is higher ($4 < \bar{k} < 36$) $\rightarrow$ **Balanced idiopathic-like thoracic/thoracolumbar double curve**.
- **Bounded Homeostatic Corridor:** A spine remains straight ($\text{Cobb angle} < 10^\circ$) if and only if:
  $$\Pi_{\min}(\Pi_M, \theta_{\text{ECM}}) \;<\; \Pi_F \;<\; \Pi_E(\Pi_M, V) \cdot \min_{n \ge 1}\left(n^2 + \frac{\bar{k}}{n^2}\right)$$
  1. **Regime I (Hypotonic Collapse):** $\Pi_M \ll 1$ causes $\Pi_E(t) \rightarrow \Pi_{E,\min}$; even minimal passive/gravitational load exceeds $\Pi_E(t)(1 + \bar{k})$, triggering a low-stiffness, progressive C-curve (Cobb angle $\ge 10^\circ$).
  2. **Regime II (Hypercontractile Buckling & Synostosis):** $\Pi_F > \Pi_{F,\text{crit}}$ triggers a supercritical pitchfork bifurcation (or imperfect saddle-node bifurcation when $\Pi_\delta > 0$). High post-buckling curvature drives $\sigma_{\text{comp}} > K_\sigma \implies H \uparrow, V \downarrow \implies \phi_{\text{fuse}} \rightarrow 1$.
  3. **Regime III (Homeostatic Wild-Type):** Inside the corridor, Cobb angle stays $< 10^\circ$ and $\phi_{\text{fuse}} \approx 0$.

#### Clinical Cobb Angle Readout
Compute the exact radiographic **Cobb angle** from the simulated 3D rod centerline projected onto the coronal plane $(\mathbf{e}_x, \mathbf{e}_z)$:
$$\theta_{\text{Cobb}}(t) = \max_{s_1, s_2 \in [0, L(t)]} \left| \arctan\left(\frac{dx}{dz}\Big|_{s_1}\right) - \arctan\left(\frac{dx}{dz}\Big|_{s_2}\right) \right| \times \frac{180^\circ}{\pi}$$
Classify scoliosis onset strictly using Latypova et al.'s clinical threshold: $\theta_{\text{Cobb}} \ge 10^\circ$.

### 5.5 Numerical Solver & Optimal Therapeutic Control (`track_b_control.py`)

1. **Spatial Discretization:** Discretize the rod into $N_s = 60$ segments (finite differences or Chebyshev spectral collocation). At each developmental step $t_k \in [0, T_{\text{gest}}]$ ($\Delta t = 0.25$ weeks):
   - Solve the nonlinear 3D Kirchhoff rod equilibrium BVP via damped Newton-Raphson / pseudo-arclength continuation (to traverse bifurcation folds smoothly and compute all stable/unstable branches).
   - Advance the coupled PDEs/ODEs $(EI, \boldsymbol{\kappa}^0, H, V, \phi_{\text{fuse}})$ via semi-implicit Crank-Nicolson / `scipy.integrate.solve_ivp(method='BDF')`.
2. **Gene-Class Mapping onto the Phase Diagram:** Parameterize representative genotypes from all 12 Latypova Table 1 categories (e.g., *CHRNA1* LoF, *ZC4H2* LoF, *PIEZO2* GoF/LoF, *MYH3* GoF, *TNNI2* GoF, *FBN2* haploinsufficiency, *COL6A1* LoF, *FGFR3* GoF) and plot their trajectories on the $(\Pi_F, \Pi_E, \Pi_\delta)$ phase diagram.
3. **In Silico Optimal Therapeutic Control:** Solve the constrained optimization problem for prenatal/postnatal therapy timing $[t_{\text{start}}, t_{\text{end}}]$ and dose $u(t) \in [0, u_{\max}]$:
   $$\min_{u(\cdot)} \; J[u] = w_1 \max\left(0, \theta_{\text{Cobb}}(T) - 10^\circ\right)^2 + w_2 \int_0^L \phi_{\text{fuse}}(s, T)\,ds + w_3 \int_0^T u(t)^2 \, dt$$
   subject to avoiding drug-induced hypotonic collapse ($\Pi_F(t) > \Pi_{\min}$ for all $t$).
   - **Benchmark Case 1:** *MYH3* hypercontractile mutant + para-aminoblebbistatin $u_{\text{bleb}}(t)$ (reproducing Whittle et al. 2020 zebrafish normalization quantitatively).
   - **Benchmark Case 2:** *TNNI2* GoF mutant + *Hif3a* siRNA / PHD inhibitor $u_{\text{siRNA}}(t)$ (reproducing Zhu et al. 2014 / Drevytska et al. 2018 angiogenesis rescue).
   - **Benchmark Case 3:** *CHRNG* LoF mutant demonstrating **window closure** (interventions after gestational week 33 have zero effect on $\theta_{\text{Cobb}}(T)$ because the embryonic $\gamma$-subunit is replaced by the adult $\epsilon$-subunit *CHRNE*).

---

## 6. Track C: Sign-Aware Causal Network & Therapeutic Repurposing (`track_c_causal_drugs.py`)

Eliminate IPA's unsigned false positives by constructing a **mechanism-safe, time-windowed drug repurposing engine**:

1. **Signed Directed Causal Graph:** Fetch signed, directed protein-signaling and transcriptional interactions from **OmniPath** (`https://omnipathdb.org/interactions?datasets=omnipath,dorothea`) and **SIGNOR**. Assign each edge $e = (u \rightarrow v)$ an interaction sign $\sigma_e \in \{+1 \text{ (activation)}, -1 \text{ (inhibition)}\}$.
2. **Variant Mechanism Annotation:** Query ClinVar / OMIM / UniProt for all 227 AMC-SC genes and annotate known pathogenic mechanism polarity $m_g \in \{-1 \text{ (LoF)}, +1 \text{ (GoF)}, \pm 1 \text{ (mixed/dominant-negative)}\}$.
3. **Gestational Expression Window Mask:** Construct a temporal expression matrix $E_{g, w}$ across fetal gestational weeks $w \in [4, 38]$ and postnatal life (using Human Developmental Cell Atlas / BrainSpan / Evo-Devo mammalian organs dataset). Flag genes with strictly prenatal expression peaks (e.g., *CHRNG*, *MYH3*) versus sustained postnatal expression.
4. **Sign-Constrained Perturbation Reversal Scoring:** For each candidate compound $d$ (from ChEMBL / DrugBank / LINCS L1000 / Repurposing Hub) with known target action $\tau_{d, g} \in \{+1 \text{ (agonist/activator)}, -1 \text{ (antagonist/inhibitor)}\}$:
   - **Hard Safety Filter:** Immediately reject any drug-gene pair where $\operatorname{sign}(\tau_{d, g}) = \operatorname{sign}(m_g)$ (e.g., reject antagonist $\tau = -1$ for LoF $m = -1$, eliminating curarizing agents for *CHRNG*!).
   - **Network Propagation Reversal Score:** Propagate the signed drug perturbation vector $\mathbf{v}_d$ and signed disease perturbation vector $\mathbf{v}_{\text{dis}}$ across the signed OmniPath graph (via signed Katz centrality $K_{\text{signed}} = \sum_{k=1}^3 \beta^k A_{\text{signed}}^k$) and compute the negative cosine similarity:
     $$\text{Score}(d, \text{subtype}) = -\frac{(K_{\text{signed}} \mathbf{v}_d)^\top (K_{\text{signed}} \mathbf{v}_{\text{dis}})}{\|K_{\text{signed}} \mathbf{v}_d\|_2 \, \|K_{\text{signed}} \mathbf{v}_{\text{dis}}\|_2}$$
   - Output ranked candidates annotated with: target gene, mechanism match verified (`SAFE`), intervention window (`Prenatal <W33`, `Prenatal Any`, `Postnatal`), teratogenicity/pregnancy category flag, and predicted Track B parameter shift $(\Delta \Pi_F, \Delta \Pi_E, \Delta H)$.

---

## 7. Autonomous AI Agent Execution Protocol (End-to-End DAG)

Execute the following 7 milestones sequentially (with parallel execution permitted between Track A and Track B after Milestone M1). Do **not** skip verification gates.

### Milestone M0: Workspace & Data Ingestion
- **Actions:**
  1. Scaffold directory tree and install pinned dependencies.
  2. Digitize the exact 908 / 444 / 227 / 217 / 681 gene lists from Latypova et al. Figure 2 and the 12 functional classes from Table 1 into `data/raw/latypova_2021_genes_raw.json`.
  3. Run `phase0_harmonization.py` to sanitize ASCII homoglyphs, resolve all symbols via HGNC REST API, and export `harmonized_gene_sets.parquet` + `harmonization_audit.csv`.
- **Verification Gate (`pytest tests/test_harmonization.py`):**
  - 100% of raw symbols accounted for (mapped to approved HGNC symbol or explicitly documented as withdrawn/artifact).
  - Exact disjointness: $(A \cap S) \cap (A \setminus S) = \emptyset$, $(A \cap S) \cap (S \setminus A) = \emptyset$, $(A \setminus S) \cap (S \setminus A) = \emptyset$.
  - `MEGF10`, `ZC4H2`, `FBN2`, `PITX1`, `MYH3`, `TNNI2`, `CHRNG`, `MYOD1`, `IGF2`, `PIEZO2` all verified in expected sets.

### Milestone M1: Bias-Corrected Statistical Analysis
- **Actions:**
  1. Run `phase0_statistics.py`: hypergeometric enrichment, confounder-adjusted logistic regression ($A \cap S$ vs. $A \setminus S$ controlling for CDS length, PubMed citations, GTEx $\tau$, gnomAD LOEUF), and 2-source + 3-source capture-recapture estimates.
  2. Implement and unit-test the Fine-Gray competing-risks survival module on simulated AMC cohort data.
- **Verification Gate:**
  - Hypergeometric fold-enrichment $\approx 10\text{--}12\times$ with $p < 10^{-150}$.
  - Publication-ready forest plot comparing naive vs. citation-bias-adjusted pathway odds ratios (`reports/figures/fig1_bias_adjusted_enrichment.png`).

### Milestone M2: Track A — Graph Diffusion & Chr5 CNV Dissection
- **Actions:**
  1. Download STRING v12 (recompute no-textmining score) + GTEx/fetal expression weights; build sparse $\mathcal{L}_{\text{sym}}$ (`track_a_network.py`).
  2. Execute Heat Kernel, RWR, and Signed Contrastive Diffusion with $B = 1{,}000$ degree-matched permutations (`track_a_diffusion.py`).
  3. Run 5-fold stratified cross-validation and export ROC/PR curves (`track_a_validation.py`).
  4. Query Ensembl for all genes in DECIPHER Patient `#260667` Chr5 deletion; compute composite scores and epistatic multi-module synergy $p$-values (`track_a_cnv_dissection.py`).
- **Verification Gate (`pytest tests/test_diffusion_math.py`):**
  - Verify $\mathcal{L}_{\text{sym}}$ is symmetric positive semidefinite with smallest eigenvalue $\lambda_0 = 0$ (within $10^{-12}$).
  - Verify probability conservation: $\sum_i f_i^* = \sum_i (f_0)_i$ for stochastic RWR ($P^\top$) and $\mathbf{1}^\top \mathbf{f}_0^{(\pm)} = 0$.
  - Verify 5-fold CV $\text{AUROC} \ge 0.78$ (target $\ge 0.80$) and superior performance over degree-only baseline ($p < 0.01$).
  - Verify `FBN2` ranks in top 5% of the 133 Chr5 CNV genes and report exact ranking of `MEGF10`, `PITX1`, and top novel co-deleted candidates.

### Milestone M3: Track A — Persistent Homology, PDS & AIS GWAS Bridge
- **Actions:**
  1. Compute Vietoris-Rips persistence diagrams ($H_0, H_1, H_2$) on diffusion-distance metric spaces for $A \cap S$ vs. $A \setminus S$ vs. 500 degree-matched nulls (`track_a_topology.py`).
  2. Solve the $\mathbb{F}_2$ and $\mathbb{F}_3$ Polynomial Dynamical Systems for the *MYOD1*/*IGF2* and *GDF5*/*FGFR3*/*HIF3A* switches (`track_a_pds.py`), enumerating all wild-type/mutant attractors and minimal rescue sets.
  3. Run AIS GWAS gene-level enrichment test (`track_a_validation.py`).
- **Verification Gate (`pytest tests/test_topology_pds.py`):**
  - Exact algebraic verification: every enumerated fixed point $\mathbf{x}^*$ satisfies $f(\mathbf{x}^*) \equiv \mathbf{x}^* \pmod p$.
  - Persistence diagrams, Betti curves, and Wasserstein null distributions saved to `data/results/track_a/`.

### Milestone M4: Track B — Coupled Mechanochemical Elastic-Rod Simulator
- **Actions:**
  1. Implement the 3D growing Kirchhoff rod solver (`track_b_rod_model.py`) and coupled Piezo2/ECM + Hif3a/Vegf + Synostosis kinetics (`track_b_mechanochem.py`).
  2. Validate numerical rod physics against exact analytical Euler buckling loads ($P_{\text{crit}} = \frac{\pi^2 EI}{L^2}$) and Winkler foundation mode-switching thresholds ($\bar{k} = 4$).
  3. Sweep $(\Pi_F, \Pi_E, \Pi_\delta, \bar{k})$ to generate the unified 2D/3D **AMC-SC Mechanobiological Phase Diagram** mapping Hypotonic Paralytic, Wild-Type Homeostatic, Idiopathic-Like Double Curve, and Hypercontractile Synostosis regimes (`track_b_bifurcation.py`).
  4. Map all 12 Latypova Table 1 functional categories onto the phase diagram and simulate the three optimal therapeutic control benchmarks (`track_b_control.py`): *MYH3* + para-aminoblebbistatin, *TNNI2* + *Hif3a* siRNA, and *CHRNG* gestational week-33 window closure.
- **Verification Gate (`pytest tests/test_mechanobiology_physics.py`):**
  - Numerical critical buckling load matches analytical $\Pi_{F,\text{crit}}(n) = \Pi_E(n^2 + \bar{k}/n^2)$ within $< 1\%$ relative error.
  - Mode transition from $n=1$ (C-curve) to $n=2$ (S-curve) occurs at $\bar{k} = 4 \pm 0.1$.
  - Wild-type baseline maintains $\theta_{\text{Cobb}}(T) < 5^\circ$ and $\phi_{\text{fuse}} < 0.05$.
  - Uncontrolled *MYH3* GoF and *CHRNA1* LoF both exceed $\theta_{\text{Cobb}}(T) \ge 20^\circ$ via distinct mechanisms; optimal para-aminoblebbistatin reduces *MYH3* $\theta_{\text{Cobb}}(T) < 10^\circ$ and $\phi_{\text{fuse}} < 0.10$.

### Milestone M5: Track C — Sign-Aware Causal Drug Repurposing
- **Actions:**
  1. Integrate OmniPath/SIGNOR signed networks, ClinVar GoF/LoF annotations, fetal expression windows, and ChEMBL/L1000 drug signatures (`track_c_causal_drugs.py`).
  2. Generate the ranked, mechanism-safe therapeutic candidate table and verify zero same-sign contradictions.
- **Verification Gate:**
  - Automated regression test confirming curarizing agents / neuromuscular blockers are **hard-rejected** for *CHRNG*/*CHRNA1* LoF, while myosin ATPase inhibitors are **positively scored** for *MYH3* GoF and PHD/HIF3A modulators for *TNNI2* GoF.

### Milestone M6: Synthesis & Final Report Generation
- **Actions:**
  1. Execute `scripts/run_all.py` from a clean state with fixed random seed (`SEED = 42`) to verify full end-to-end determinism.
  2. Run `scripts/generate_report.py` to compile `reports/final_technical_report.md` embedding all summary statistics, novel gene rankings, Chr5 CNV dissection, topological signatures, PDS control sets, mechanobiological phase diagrams, and safe drug candidates.

---

## 8. Scientific Integrity & Agent Guardrails

1. **Zero Fabricated Biological Data:** Every gene symbol, edge weight, ClinVar mechanism, Ensembl coordinate, and GWAS summary statistic must be fetched from live/cached authoritative public databases with exact database versions and retrieval timestamps logged in `data/provenance.json`.
2. **Explicit API Fallback Handling:** If a REST API (e.g., Ensembl, HGNC, OmniPath, STRING) rate-limits or times out, implement exponential backoff retries and support bulk-file downloads (`hgnc_complete_set.txt`, STRING `.txt.gz`, Ensembl GTF) rather than silently dropping genes.
3. **Strict Leakage Prevention:** Remove STRING text-mining channels prior to diffusion; never leak test-fold labels into tissue reweighting or hyperparameter selection during cross-validation.
4. **Separation of Empirical vs. Simulated Results:** Clearly label Track A empirical genomic findings separately from Track B dimensionless biophysical model predictions; report sensitivity bands over plausible fetal biomechanical parameter ranges ($EI_{\text{WT}}$, $L(t)$, $k_{\text{tissue}}$).
5. **Reproducibility:** Pin random seeds across `numpy`, `scipy`, `random`, and permutation samplers; log package versions (`pip freeze`) alongside final outputs.

---

## 9. Deliverables Checklist (Definition of Done)

- [ ] `data/processed/harmonized_gene_sets.parquet` & `harmonization_audit.csv` (100% HGNC reconciled).
- [ ] `data/results/track_a/bias_adjusted_enrichment.csv` & capture-recapture bounds.
- [ ] `data/results/track_a/genome_wide_amc_sc_diffusion_ranks.parquet` (Heat Kernel, RWR, Signed Contrastive, permutation $z$-scores & FDR $q$-values).
- [ ] `data/results/track_a/chr5_cnv_dissection.csv` (all ~133 genes ranked + epistatic synergy $p$-values).
- [ ] `data/results/track_a/persistent_homology_summary.json` & top $H_1$ loop gene generators.
- [ ] `data/results/track_a/pds_attractors_and_control.json` (exact $\mathbb{F}_2 / \mathbb{F}_3$ steady states and minimal intervention sets).
- [ ] `data/results/track_a/ais_gwas_enrichment.json` (rare-to-common convergence test).
- [ ] `data/results/track_b/mechanobiological_phase_diagram.parquet` & `optimal_control_trajectories.parquet`.
- [ ] `data/results/track_c/safe_repurposed_drugs.csv` (sign-verified, time-windowed therapeutic rankings).
- [ ] `reports/figures/` (minimum 6 publication-grade figures covering bias-adjusted enrichment, CV ROC/PR + Chr5 CNV profile, persistence diagrams, 3D buckled rod morphologies, 2D/3D mechanobiological phase diagram, and optimal drug control trajectories).
- [ ] `reports/final_technical_report.md` & 100% passing `pytest` suite.