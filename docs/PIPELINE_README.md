# AMC-SC MechanoGenomics

A gated computational re-analysis of the gene catalogue in Latypova et al. (2021), *Genes* 12:1052
(doi:10.3390/genes12071052), on genes shared between arthrogryposis multiplex congenita (AMC) and scoliosis.

The repository executes seven milestones (M0-M6). Every milestone has a pytest gate that must pass with
zero failures, zero errors and zero skipped tests before the next milestone starts. Performance numbers named
in the specification are *targets*: they are recorded as met, unmet or not assessed and were never tuned for.

> Research software. The drug-filter outputs of M5 and the rod-model outputs of M4 are computational
> hypotheses, not validated findings and not treatment recommendations.

## What is in the repository

| Path | Content |
|---|---|
| `data/raw/` | Project inputs (`latypova_2021_genes_raw.json`, `amc_sc_agent_blueprint.md`, the paper's full text) and `MANIFEST.json` (URL, retrieval time, bytes, SHA-256 of every downloaded file) |
| `data/raw/external/` | Cached public downloads (not under version control; restored from the cache archives, see below) |
| `data/processed/` | Intermediates (harmonized gene sets, covariates, interactome, gene-level GWAS tables) |
| `results/m0` … `results/m5` | Result tables (CSV / Parquet / JSON) of each milestone; `results/gates/` gate records; `results/m6/reproducibility.json` |
| `figures/` | Six figures, PDF and PNG |
| `paper/` | `manuscript.md`, `manuscript.tex`, `manuscript.pdf` — generated from the result files by `scripts/generate_report.py` |
| `CHANGELOG_RESEARCH.md` | Every decision, hyper-parameter, caveat, failure and target outcome (M0-M6). `CHANGELOG_m2.md` … `CHANGELOG_m5.md` are the original track logs, also included verbatim in the main changelog |
| `configs/m4_rod_params.yaml` | Parameters of the rod model with their status (assumption / calibrated / sourced) |
| `tests/` | `test_m0.py` … `test_m6.py`; synthetic fixtures are labelled SYNTHETIC and never written to `results/` |

## Milestones and modules

The project instructions name the stages M0-M6; module names follow the work, not the wording of the prompt.

| Milestone | Runner | Modules |
|---|---|---|
| M0 Data hygiene, overlap, contrast, capture-recapture | `amc_sc.m0` | `hygiene`, `covariates`, `annotations`, `stats`, `survival` (competing-risks code, validated on synthetic cohorts only; no registry data exist) |
| M1 Graph diffusion and chr5 deletion | `amc_sc.m1` | `network`, `diffusion`, `validation`, `cnv` |
| M2 Persistent homology and polynomial dynamical systems | `amc_sc.m2` | `topology`, `pds`, `literature` |
| M3 ClinVar variants on AlphaFold models; AIS GWAS | `amc_sc.m3` | `clinvar`, `structure3d`, `gwas`, `remote` |
| M4 Growing elastic-rod model | `amc_sc.m4` | `rod_model`, `rod_kinetics`, `rod_phase`, `rod_control`, `rod_verify` |
| M5 Sign-aware drug filter | `amc_sc.m5` | `causal`, `mechanism`, `chembl`, `drugs`, `m5_fetch` |
| M6 Integration, figures, manuscript | — | `plotting`, `scripts/make_figures.py`, `scripts/generate_report.py`, `tests/test_m6.py` |

`fetch.py` is the shared fetch/cache adapter (retry with back-off, manifest, failure log).

## How to run

```bash
python -m venv .venv && . .venv/bin/activate
pip install -r requirements.txt          # pinned versions; Python >= 3.11
bash run_all.sh                          # runners M0-M5, gates M0-M5, figures, manuscript sources, gate M6
```

Single steps:

```bash
python scripts/run_milestone.py m1       # one runner
python scripts/gate.py m1                # one gate; exit code 0 only with 0 failures, 0 errors, 0 skips
python scripts/make_figures.py           # figures/*.pdf, *.png
python scripts/generate_report.py        # paper/manuscript.md and .tex
```

The package is used from the checkout (`tests/conftest.py` and the scripts add `src/` to the path); installing it is not required.
Approximate run times on a 14-core laptop: M0 0.5 min, M1 15 min, M2 12 min, M3 1 min, M4 21 min, M5 0.2 min.
The manuscript PDF was compiled from `paper/manuscript.tex` with Tectonic 0.17.0 (`tectonic manuscript.tex` inside `paper/`).

### Required data

Runners read cached public files under `data/raw/external/` and download a file only when it is missing.
The cache is delivered as one archive next to this repository, `amc_sc_raw_cache.tar` (about 0.7 GB); extract it
into the repository root so that its files land in `data/raw/external/`. M4 needs no data.
168 of 173 manifest entries are present in this build and match their recorded SHA-256 (checked by the M6 gate).

Files that are **not** in the cache bundles:

| File (under `data/raw/external/`) | Bytes | SHA-256 | Source |
|---|---|---|---|
| `clinvar/variant_summary.txt.gz` | 458,570,768 | `1d910abfb5b576d9…` | https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz |
| `gwas/GCST006902/Genomewide_Summmary_Stats_TSRH.tsv.valid.gz` | 55,486,840 | `216afc1f2b8fe034…` | https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST006001-GCST007000/GCST006902/Genomewide_Summmary_Stats_TSRH.tsv.valid.gz |
| `gwas/GCST008789/AIS_ImputationMETA.RSQR03_MAF005.txt.gz` | 217,991,744 | `684519c2af37f297…` | https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST008001-GCST009000/GCST008789/AIS_ImputationMETA.RSQR03_MAF005.txt.gz |
| `gwas/GCST90179478/GCST90179478_buildGRCh37.tsv.gz` | 122,437,859 | `4fbcde429a98ed02…` | https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90179001-GCST90180000/GCST90179478/GCST90179478_buildGRCh37.tsv.gz |

The AlphaFold proteome archive (`alphafold/UP000005640_9606_HUMAN_v6.tar`, 5.2 GB) is also listed in the manifest but
was never stored: the 37 fragment models of RYR1, FBN2 and PIEZO2 were read from it by byte-range requests and are
in the cache, hashed individually.

M3 runs without these four files, from the ClinVar extract in the cache and from the gene-level GWAS tables in
`data/processed/gwas_gene_level_<accession>.parquet`. `amc_sc.m3.build_gene_level` rebuilds those tables when the
raw files are present. Upstream files that M5 stream-filtered are likewise kept only as gene-filtered extracts; the
hash of the complete upstream body is in the manifest.

The HGNC complete set (`data/raw/external/hgnc/hgnc_complete_set.txt`, release last modified 2026-11-20) was
supplied by the user from genenames.org; its hash is in the manifest. Public databases change: a re-download at a
later date can change counts. The manifest hashes identify the exact files used here.

## Gates

| Gate | Tests | Failures | Errors | Skipped | Status |
|---|---|---|---|---|---|
| M0 | 21 | 0 | 0 | 0 | passed |
| M1 | 27 | 0 | 0 | 0 | passed |
| M2 | 40 | 0 | 0 | 0 | passed |
| M3 | 44 | 0 | 0 | 0 | passed |
| M4 | 62 | 0 | 0 | 0 | passed |
| M5 | 27 | 0 | 0 | 0 | passed |
| M6 | 23 | 0 | 0 | 0 | passed |

Invariants named in the project instructions and the test that checks each:

| Invariant | Test |
|---|---|
| Laplacian positive semi-definiteness | `tests/test_m1.py::test_laplacian_positive_semidefinite` |
| Probability conservation | `tests/test_m1.py::test_probability_conservation_stochastic_rwr` |
| HGNC bijection | `tests/test_m0.py::test_hgnc_bijection` |
| Sign-filter rejection of curarizing agents on CHRNG | `tests/test_m5.py::test_negative_control_curarizing_agents_rejected` |
| Bifurcation threshold convergence | `tests/test_m4.py::test_bifurcation_threshold_converges_to_analytic_value` |

## Reproducibility

Seed 42 throughout. In a re-run of all six runners with `results/` and `data/processed/` emptied,
76 of 76 regenerated files were byte-identical to the previous build.
7 files were reused, not regenerated: the gene-level GWAS tables and their QC records (their raw files are
not in the repository) and the recorded outcome of the LD-score download probe. Details: `results/m6/reproducibility.json`.

## Pre-stated targets

| Target | Observed | Outcome |
|---|---|---|
| Overlap about 10-12 fold, p < 1e-150 | 11.2 fold, log10 p = -190 | met |
| AUROC >= 0.78, shared genes vs background | 0.749 | unmet |
| Diffusion better than degree, p < 0.01 | p = 1e-11 | met |
| Signed contrast better than chance, p < 0.01 | p = 0.0001 | met |
| FBN2 in top 5% of scored chr5 genes | rank 4 of 65 | unmet |
| DECIPHER count of 133 genes reproduced | 268 or 280 Ensembl genes | unmet |
| More loop persistence in shared than AMC-only genes | p = 0.47 | unmet |
| Spatial separation of allele classes in a hub protein | no contracture-only class | not assessed |
| AIS association higher in shared than AMC-only genes | p = 0.49 | unmet |
| AIS association higher in top diffusion candidates | p = 0.25 | unmet |
| Heritability enrichment (stratified LD-score regression) | LD scores unobtainable | not assessed |
| Buckling loads within 1% of analytical values | max error 0.0021 | met |
| Mode switch at foundation stiffness 4 +/- 0.1 | 3.995 | met |
| Rod-model behavioural targets (calibration) | wild type, two mutant classes, control case | met by calibration |
| Double-curve regime without fusion exists | 0 sweep points | unmet |
| Curarizing agents rejected for CHRNG and CHRNA1 loss | 24 of 24 pairs rejected | met |
| Myosin inhibitor scored positively for MYH3 gain | score undefined | unmet |
| HIF modulator scored positively for TNNI2 gain | positive, near zero, via curated edges | met |

## Not done, and why

- Cross-validation on the unweighted and the 0.70-threshold networks (`amc_sc.m1.run(sensitivity=True)`) was not run: the run was held by a platform check that needed the user's approval.
- Stratified LD-score regression: the LD-score files could not be obtained; gene-level statistics are not LD-aware.
- Three-source capture-recapture: the paper gives list sizes, not per-gene list membership.
- The structural allele-class test: no contracture-only allele class exists under disease-level annotation.
- L1000 perturbation signatures and Open Targets were not used in M5; fetal single-cell expression was not used in M1.
- `pymc` and `gudhi`, permitted by the instructions, were not needed; persistence uses `ripser`.
- Symbols AS1, PTLAH and CACNA1 are unresolved, and HWE1 -> HUWE1 is a probable correction: the source list of Kiefer and Hall (2019) was not accessible.

See `paper/manuscript.md` (Section 5) and `CHANGELOG_RESEARCH.md` for the full list of limitations and deviations.

## Extension M7-M14 (approved roadmap `NEXT_STEPS_POST_M6.md`)

Seven further steps, each with a design and exactly one primary test logged with a time stamp before outcome data were
read (`CHANGELOG_m7.md` … `CHANGELOG_m13.md`). The seven primary tests are one Benjamini-Hochberg family of fixed size 7
(`scripts/primary_tests.py`, `results/m14/primary_tests_m7_m13.csv`).

| Step | Primary test | Effect (95% interval) | Raw p | BH q | Outcome after correction |
|---|---|---|---|---|---|
| M7 | Gain-of-function or dominant-negative evidence predicts shared-set membership | 1.53 (0.80 to 3.01) | 0.20 | 0.48 | not supported |
| M8 | Fetal cell-type specificity differs between shared and AMC-only genes (omnibus, 5 of 8 cell types) | 1.59 (1.34 to 2.11) | 0.0027 | 0.019 | supported |
| M9 | AMC genes over-represented among genes linked to AIS-variant regulatory elements | 1.42 (0.28 to 7.15) | 0.69 | 0.96 | not supported |
| M10 | Scoliosis more frequent when SMAD5, TGFBI or P4HA2 is co-deleted with FBN2 | - | - | - | not assessable |
| M11 | Shared genes bridge network modules (participation coefficient) | 0.018 (-0.012 to 0.049) | 0.11 | 0.37 | not supported |
| M12 | MYH3 fusion and distal-arthrogryposis alleles separated in 3D | 0.19 (-11.76 to 12.15) | 0.41 | 0.72 | not supported |
| M13 | Imprinted genes enriched in the shared set | - | - | - | not assessable |

Effects: odds ratios for M7, M8 (composite, at least 1 by construction) and M9; difference in mean participation coefficient for M11; residual 3D separation in angstrom for M12.
The supported M8 result is an association with a curated annotation, was assessed on five of eight planned cell types, and has no independent replication.

| Step | Runner | Modules |
|---|---|---|
| M7 Allele mechanism | `amc_sc.m7` | `firthx`, `inheritance` |
| M8 Cell type and developmental window | `amc_sc.m8` | `celltype_atlas`, `devwindow`, `m8_fetch` |
| M9 Regulatory DNA at AIS loci | `amc_sc.m9` | `regulatory` |
| M10 Structural variants | `amc_sc.m10` | `sv_sources`, `sv_domains`, `sv_cases` |
| M11 Physical modules, mechanical coupling | `amc_sc.m11` | `bridging`, `complexes`, `hubvariants`, `mechlayer`, `m11_sources` |
| M12 Allele classes in MYH3 | `amc_sc.m12` | `clinvar_scv`, `uniprot_variants` |
| M13 Epigenetic regulation | `amc_sc.m13` | `epigenetics` |
| M14 Integration | — | `scripts/merge_track.py`, `scripts/primary_tests.py`, `scripts/generate_report_ext.py`, `tests/test_m14.py` |

| Gate | Tests | Failures | Errors | Skipped | Status |
|---|---|---|---|---|---|
| M7 | 22 | 0 | 0 | 0 | passed |
| M8 | 38 | 0 | 0 | 0 | passed |
| M9 | 40 | 0 | 0 | 0 | passed |
| M10 | 50 | 0 | 0 | 0 | passed |
| M11 | 58 | 0 | 0 | 0 | passed |
| M12 | 31 | 0 | 0 | 0 | passed |
| M13 | 35 | 0 | 0 | 0 | passed |
| M14 | 27 | 0 | 0 | 0 | passed |

Reproducibility of the extension: with `results/m7` … `results/m13` emptied, 102 of 102 regenerated files were byte-identical
(`results/m14/reproducibility.json`). The runners read 30 intermediates `data/processed/m<k>_*` that are built once by each step's build stage; these were not regenerated at integration.
84 raw files of M9 (872 MB: three AIS GWAS files and the activity-by-contact files) are not in the cache archive; URLs and SHA-256 values are in `data/processed/m9_files_not_in_raw_cache.csv`.

Raw cache: the M7-M13 downloads are delivered as a second archive, `amc_sc_raw_cache_ext_m7_m13.tar` (0.47 GB, 1,581 files); extract it into the repository root in addition to `amc_sc_raw_cache.tar`.

Follow-up tests of a separate session: eleven pre-registered tests run outside this pipeline (3 supported, 2 marginal, 6 not supported) are cited, not re-run, in their own table in Section 9 of the manuscript (Section 7.9 discusses tests 1-8); their reports are copied unchanged to `data/external/followup/` with SHA-256 values in `SOURCES.csv`, and they are not part of either correction family. The GCST006902 summary-statistics file has inverted allele labels; this pipeline uses it only through p-values and positions. They show that the M8 cell-type result does not generalise beyond the AMC lists, and that a missing scoliosis annotation is predictable, so AMC-only genes are imperfect negatives.
Two M10 inputs are hand-curated (`data/processed/m10_epmc_screening_decisions.csv`, `m10_literature_cases_curated.csv`). M11 imports `certifi` and `joblib`, which are installed as dependencies of pinned packages (`requirements_m11.txt`).

Genome build note (M10): the chromosome X coordinates of DECIPHER patient 262492 contain ZC4H2 only as GRCh38. By inference the chromosome 5 coordinates of patient 260667 are GRCh38 too; M1 reports both readings and had declared GRCh37 primary.

## Tier 3: M15-M28 (approved roadmap `NEXT_STEPS_POST_M6.md`)

Eight empirical steps with one pre-registered primary test each (second family, Benjamini-Hochberg with the family size fixed at eight), one step that bounds earlier nulls (M18), three modelling steps without a test (M19, M20, M22) and the integration step M28. **M23 was not run** (stopped by an automated content-safety refusal; not retried).

| Step | Primary test | Raw p | BH q | Outcome after correction |
|---|---|---|---|---|
| M15 | later scoliosis annotation predicted for AMC-only genes (not an unseen test) | 0.483 | 0.773 | not supported |
| M16 | abrupt expression onset marks shared genes | 0.136 | 0.272 | not supported |
| M17 | orthologue spine-curvature phenotype, shared vs AMC-only | 0.000427 | 0.00171 | supported |
| M21 | loss-type substitutions predicted more destabilising | 0.00072 | 0.00192 | supported |
| M24 | sign-filter classes vs reversal of expression signatures | - | - | not assessable |
| M25 | AMC genes in myocyte-chondrocyte ligand-receptor pairs | - | - | not assessable |
| M26 | rare-variant burden for scoliosis in AMC genes | 0.000357 | 0.00171 | supported |
| M27 | grip strength on idiopathic scoliosis (Mendelian randomisation) | - | - | not assessable |

Read the three supported entries with their limits (manuscript Sections 8.3, 8.5, 8.7, 8.9): M17 rests on a curated mouse label; M21 rests on one protein, one predictor and a label added in that step; M26 is supported only with its uncalibrated p-value. M27 is entered as not assessable by the literal rule of its design; its estimate is a secondary result. `results/m28/primary_tests_tier3_options.csv` shows the family under the varied entries, `results/m28/family_entry_decisions.json` the decisions of the lead.

| Step | Runner | New modules (src/amc_sc) | Tests |
|---|---|---|---|
| M15 Positive-unlabelled model of the scoliosis annotation | `amc_sc.m15.run()` | hpo_history, pubdate, pulearn | `tests/test_m15.py`: 40 tests, 0 failures, 0 skipped |
| M16 Onset-rate proxy | `amc_sc.m16.run()` | onset | `tests/test_m16.py`: 36 tests, 0 failures, 0 skipped |
| M17 Cross-species spine-curvature label | `amc_sc.m17.run()` | modelorg | `tests/test_m17.py`: 33 tests, 0 failures, 0 skipped |
| M18 Bounded nulls and evidence integration | `amc_sc.m18.run()` | bounds, nullinv, evidence, bayesdiag | `tests/test_m18.py`: 76 tests, 0 failures, 0 skipped |
| M19 Mathematics of the rod | `amc_sc.m19.run()` | rod_reduced, rod_tipping, rod_pontryagin, rod_stochastic, m19_text | `tests/test_m19.py`: 55 tests, 0 failures, 0 skipped |
| M20 Three-dimensional, postnatal and closed-loop rod | `amc_sc.m20.run()` | rod3d, rod_feedback, rod_postnatal, rod_postnatal_phase, rod3d_verify | `tests/test_m20.py`: 45 tests, 0 failures, 0 skipped |
| M21 Variant-level chemistry | `amc_sc.m21.run()` | stabpred, m21_predict, stabstats, pocket | `tests/test_m21.py`: 28 tests, 0 failures, 0 skipped |
| M22 Cross-bridge model and the variant-to-spine chain | `amc_sc.m22.run()` | xb_chain, xb_sources, xbridge | `tests/test_m22.py`: 56 tests, 0 failures, 0 skipped |
| M24 RNA sequencing re-analysis and signature reversal | `amc_sc.m24.run()` | dexpr, reversal, m24_sources, m24_signatures, m24_registry | `tests/test_m24.py`: 45 tests, 0 failures, 0 skipped |
| M25 Signed pathway reasoning and cell-cell signalling | `amc_sc.m25.run()` | ligrec, signreason | `tests/test_m25.py`: 41 tests, 0 failures, 0 skipped |
| M26 Rare-variant burden for scoliosis | `amc_sc.m26.run()` | burden, burden_sources | `tests/test_m26.py`: 33 tests, 0 failures, 0 skipped |
| M27 Mendelian randomisation and colocalisation | `amc_sc.m27.run()` | mr, ldpanel, coloc, mr_sources, mr_data | `tests/test_m27.py`: 42 tests, 0 failures, 0 skipped |
| M28 Integration | — | `scripts/primary_tests.py tier3`, `scripts/generate_report_tier3.py`, `scripts/lead_audit.py`, `scripts/rerun_check.py` | `tests/test_m28.py`: 46 tests, 0 failures, 0 skipped |

Reproducibility: 12 Tier 3 runners were re-run with their result folders moved away; 175 of 175 regenerated files are byte-identical (`results/m28/reproducibility.json`). Build stages are not part of the runners: posterior sampling (M18, environment `amcsc-bayes`), stability predictors (M21, environment `m21-stab` and a compiled EvoEF2), the L1000 extract (M24), GWAS extracts and LD-panel subsets (M27). M19 takes about one hour, M20 about 20 minutes with `AMC_SC_JOBS=6`.

Raw cache for Tier 3: extract, in addition to the two earlier archives, `amc_sc_raw_cache_tier3_a.tar` (M15, M17) and the step archives `m20_raw_cache.tar`, `m21_raw_cache.tar`, `m24_raw_cache.tar`, `m25_raw_cache.tar`, `m26_raw_cache.tar`, `m27_raw_cache.tar`, `m22_raw_cache.tar` into the repository root (all are project artifacts). The GWAS files of M27 (3.1 GB) are not cached; `data/processed/m27_files_not_in_raw_cache.csv` lists URL and SHA-256, and the runner uses the cached row extracts.

Modelling outputs (M19, M20, M22) are predictions of a dimensionless model whose parameters are assumptions; drug-related outputs are research hypotheses. Nothing here is treatment guidance.

## Licence and data terms

Code in this repository is the project's own. Downloaded data remain under the terms of their providers
(HGNC, NCBI, gnomAD, GTEx, Gene Ontology, STRING, Ensembl, ClinVar, HPO, AlphaFold DB, GWAS Catalog, OmniPath,
SIGNOR, Gene2Phenotype, ChEMBL, Expression Atlas); see `data/raw/MANIFEST.json` for the URLs.
