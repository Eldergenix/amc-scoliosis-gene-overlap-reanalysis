# AMC–scoliosis gene overlap: a pre-specified re-analysis

Code, test suites, derived tables, design files and frozen predictions for the paper

> Creadore, S.G. *Most of the Reported Gene Overlap between Arthrogryposis Multiplex Congenita and
> Scoliosis Reflects Disease-Gene Ascertainment: A Pre-Specified Re-Analysis.* 2026. Preprint on arXiv.

The paper re-analyses the gene catalogue of Latypova et al. (2021), *Genes* 12:1052
(https://doi.org/10.3390/genes12071052). After harmonisation to current HGNC records, 229 of 441 AMC genes
are shared with 904 scoliosis genes. The overlap is 11.2-fold enriched against all protein-coding genes but
3.7-fold among curated disease genes. Of 29 primary tests, 7 met their pre-stated decision rule.

The paper and its Supplementary Materials are in [`paper/`](paper/).

## Layout

| Path | Content |
|---|---|
| `src/amc_sc/` | Analysis package, one module per step (M0–M31; M23 was not run) |
| `scripts/` | Step runners (`run_milestone.py`), gates (`gate.py`), primary-test tables, figures |
| `tests/` | pytest suites, one per step; synthetic fixtures are labelled SYNTHETIC and never written to `results/` |
| `results/m<k>/` | Result tables of each step; `results/gates/` holds the gate record of each step |
| `results/m29/` | Registration package of the four frozen forward predictions, with scoring rules and SHA-256 hashes |
| `data/raw/` | Project inputs and `MANIFEST*.json`: URL, retrieval time, size and SHA-256 of every downloaded file |
| `data/processed/` | Intermediates (harmonised gene sets, covariates, interactome, gene-level GWAS tables, expression panels) |
| `followup/` | Parallel analysis stream (status-check tracks) and the Evo 2 tracks: scripts, design files, results |
| `CHANGELOG_RESEARCH.md`, `CHANGELOG_m*.md` | Every analytical decision, hyper-parameter, caveat and failure, step by step |
| `GIT_LOG.txt` | Commit history of the original working repository |
| `paper/` | Manuscript and Supplementary Materials (PDF) and their LaTeX/Markdown build (`paper/source/`) |
| `docs/PIPELINE_README.md` | The pipeline's original README, with gate details and pre-stated targets |

## Pre-specification

For each step, the question, data, statistic, direction, minimum counts and decision rule of one primary
test were written to a time-stamped design record before outcome and predictor tables were joined: the design
sections of `CHANGELOG_RESEARCH.md` and `CHANGELOG_m*.md`, with the design time in each step's
`results/m<k>/m<k>_primary_test.json` (`design_logged_utc`), and `followup/**/*_preregistration.md` for the
parallel stream. These records were not deposited in an external registry before the analyses ran. The forward predictions in `results/m29/` are also deposited as
ancillary files of the arXiv record.

## Reproducing

```bash
pip install -r requirements.txt   # pinned versions; Python >= 3.11
python -m pytest tests            # step suites
bash run_all.sh                   # re-runs every step from the cached public downloads
```

`run_all.sh` needs the public downloads under `data/raw/external/`. They are not redistributed here; every
file is listed with its source URL and SHA-256 in `data/raw/MANIFEST*.json`, so it can be fetched and checked.
Steps with extra dependencies have their own `requirements_m<k>.txt`.

## Use of generative AI

The analysis code was written and run, and the manuscript drafted, with Claude Science (Anthropic) under the
author's direction; Claude Code (Anthropic) typeset the paper and assembled this release. Section 2.10 of the
paper describes the safeguards.

## Licence

Code: MIT ([`LICENSE`](LICENSE)). Text, figures and result tables: CC BY 4.0
([`LICENSE-CC-BY-4.0.md`](LICENSE-CC-BY-4.0.md)). Third-party inputs keep their own licences and terms of use;
the sources are listed in Section S13 of the Supplementary Materials.

## Contact

Stefan Giovanni Creadore, stefan@praxa.io
