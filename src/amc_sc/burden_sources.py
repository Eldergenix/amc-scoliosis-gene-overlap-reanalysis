"""Sources of gene-based rare-variant burden summaries for scoliosis phenotypes (M26).

Only openly served summary statistics are used.  The one source that returns a statistic for EVERY tested gene is the
Genebass API (UK Biobank exomes, SAIGE-GENE; Karczewski et al. 2022).  Two thresholded sources are read as look-ups only
(FinnGen R12 LoF burden, p < 0.001; Open Targets gene-burden evidence).  Every download goes through ``amc_sc.fetch``
(cache under data/raw/external/m26/, SHA-256 in the manifest).  Nothing here merges burden data with the gene lists.
"""
from __future__ import annotations

import json
from urllib.parse import quote

import numpy as np
import pandas as pd

from . import EXTERNAL
from . import fetch as F

GENEBASS_API = "https://main.genebass.org/api"
FINNGEN_API = "https://r12.finngen.fi/api"
CACHE = EXTERNAL / "m26"

# Phenotype records fixed in CHANGELOG_m26.md section 1 (chosen from the Genebass phenotype list, metadata only).
RECORDS = {
    "M41_scoliosis": {"analysis_id": "icd_first_occurrence-131906-both_sexes--", "role": "primary",
                      "definition": "ICD-10 M41 scoliosis, UK Biobank first-occurrence field 131906"},
    "M40_kyphosis_lordosis": {"analysis_id": "icd_first_occurrence-131904-both_sexes--", "role": "secondary",
                              "definition": "ICD-10 M40 kyphosis and lordosis, UK Biobank first-occurrence field 131904"},
    "Q76_congenital_spine": {"analysis_id": "icd_first_occurrence-132562-both_sexes--", "role": "secondary",
                             "definition": "ICD-10 Q76 congenital malformations of spine and bony thorax, UK Biobank "
                                           "first-occurrence field 132562"},
    "selfreport_scoliosis": {"analysis_id": "categorical-20002-both_sexes-1535-", "role": "secondary",
                             "definition": "self-reported non-cancer illness, UK Biobank field 20002 code 1535 scoliosis"},
}
MASKS = ("pLoF", "missense|LC", "synonymous")
# (record, mask) pairs that the runner reads
PAIRS = [("M41_scoliosis", m) for m in MASKS] + [(r, "pLoF") for r in RECORDS if r != "M41_scoliosis"]
GENE_FIELDS = ["gene_id", "gene_symbol", "chrom", "pos", "Pvalue", "Pvalue_Burden", "Pvalue_SKAT", "BETA_Burden"]
FINNGEN_ENDPOINT = "M13_SCOLIOSIS"
# POST HOC phenotype calibration (CHANGELOG_m26.md section 2): other first-occurrence ICD-10 records of similar size
CALIBRATION_N = 40
CALIBRATION_EXCLUDED_FIELDS = ("131904", "131906", "131910", "132562")   # M40, M41, M43, Q76
CALIBRATION_MASK = "pLoF"


def _safe(text: str) -> str:
    return "".join(ch if ch.isalnum() else "_" for ch in text).strip("_")


def gene_file(record: str, mask: str) -> str:
    return f"m26/genebass_gene_manhattan_{record}_{_safe(mask)}.json"


def gene_url(record: str, mask: str) -> str:
    aid = RECORDS[record]["analysis_id"]
    return f"{GENEBASS_API}/analysis/{quote(aid)}/gene-manhattan?burdenSet={quote(mask)}"


def fetch_all(force: bool = False) -> dict:
    """Download (or reuse from the cache) every file the runner reads.  Returns {cache name: path}."""
    out = {"m26/genebass_phenotypes.json": F.fetch(f"{GENEBASS_API}/phenotypes", "m26/genebass_phenotypes.json",
                                                    force=force),
           "m26/genebass_gene_qc_pLoF.json": F.fetch(f"{GENEBASS_API}/gene-qc/burden-set/pLoF",
                                                      "m26/genebass_gene_qc_pLoF.json", force=force),
           "m26/finngen_r12_phenos.json": F.fetch(f"{FINNGEN_API}/phenos", "m26/finngen_r12_phenos.json", force=force),
           "m26/finngen_r12_lof.json": F.fetch(f"{FINNGEN_API}/lof", "m26/finngen_r12_lof.json", force=force)}
    for record, mask in PAIRS:
        name = gene_file(record, mask)
        out[name] = F.fetch(gene_url(record, mask), name, force=force)
    out.update({calibration_file(k): v for k, v in fetch_calibration(force=force).items()})
    return out


def calibration_records() -> pd.DataFrame:
    """The 40 Genebass first-occurrence ICD-10 records (both sexes) whose case count is nearest to that of the primary
    record on the log scale; fields M40, M41, M43 and Q76 excluded.  Deterministic function of the cached phenotype list."""
    ph = pd.DataFrame(json.loads((CACHE / "genebass_phenotypes.json").read_text()))
    n0 = float(ph.loc[ph["analysis_id"] == RECORDS["M41_scoliosis"]["analysis_id"], "n_cases"].iloc[0])
    c = ph[(ph["trait_type"] == "icd_first_occurrence") & (ph["pheno_sex"] == "both_sexes")
           & ~ph["phenocode"].astype(str).isin(CALIBRATION_EXCLUDED_FIELDS)].copy()
    c["log_ratio_cases"] = np.log(c["n_cases"].astype(float) / n0)
    c["dist"] = c["log_ratio_cases"].abs()
    c = c.sort_values(["dist", "analysis_id"]).head(CALIBRATION_N)
    c["icd10"] = c["description"].str.extract(r"Date ([A-Z]\d\d) first reported")[0]
    c["icd_chapter_letter"] = c["icd10"].str[0]
    c["phenocode"] = c["phenocode"].astype(str)
    c["n_cases"] = c["n_cases"].astype(int)
    c["n_controls"] = c["n_controls"].astype(int)
    return c[["analysis_id", "phenocode", "icd10", "icd_chapter_letter", "description", "n_cases", "n_controls"]] \
        .sort_values("analysis_id").reset_index(drop=True)


def calibration_file(phenocode: str) -> str:
    return f"m26/genebass_calibration_{phenocode}_{_safe(CALIBRATION_MASK)}.json"


def fetch_calibration(force: bool = False) -> dict:
    out = {}
    for _, r in calibration_records().iterrows():
        url = f"{GENEBASS_API}/analysis/{quote(r['analysis_id'])}/gene-manhattan?burdenSet={quote(CALIBRATION_MASK)}"
        out[r["phenocode"]] = F.fetch(url, calibration_file(r["phenocode"]), force=force)
    return out


def load_calibration(phenocode: str) -> pd.DataFrame:
    return parse_gene_results(json.loads((EXTERNAL / calibration_file(phenocode)).read_text()))


def phenotype_records() -> pd.DataFrame:
    """Metadata of the fixed records, read from the cached Genebass phenotype list."""
    ph = pd.DataFrame(json.loads((CACHE / "genebass_phenotypes.json").read_text())).set_index("analysis_id")
    rows = []
    for name, rec in RECORDS.items():
        m = ph.loc[rec["analysis_id"]]
        rows.append({"record": name, "role": rec["role"], "analysis_id": rec["analysis_id"],
                     "definition": rec["definition"], "genebass_description": m["description"],
                     "coding_description": m["coding_description"], "trait_type": m["trait_type"],
                     "n_cases": int(m["n_cases"]), "n_controls": int(m["n_controls"]),
                     "saige_version": m["saige_version"]})
    return pd.DataFrame(rows)


def parse_gene_results(records: list[dict]) -> pd.DataFrame:
    """Gene-level Genebass response -> typed frame, one row per Ensembl gene."""
    df = pd.DataFrame(records)
    missing = [c for c in GENE_FIELDS if c not in df.columns]
    if missing:
        raise ValueError(f"Genebass gene-level response lacks fields {missing}")
    df = df[GENE_FIELDS].rename(columns={"gene_id": "ensembl_gene_id"})
    df["ensembl_gene_id"] = df["ensembl_gene_id"].astype(str).str.split(".").str[0]
    for c in ("Pvalue", "Pvalue_Burden", "Pvalue_SKAT", "BETA_Burden"):
        df[c] = pd.to_numeric(df[c], errors="coerce")
    if not df["ensembl_gene_id"].is_unique:
        raise ValueError("Genebass gene-level response has duplicated Ensembl gene IDs")
    return df.sort_values("ensembl_gene_id").reset_index(drop=True)


def load_gene_results(record: str, mask: str) -> pd.DataFrame:
    path = EXTERNAL / gene_file(record, mask)
    return parse_gene_results(json.loads(path.read_text()))


def load_gene_qc(mask: str = "pLoF") -> pd.DataFrame:
    """Per-gene QC of one mask: cumulative allele frequency and the three keep flags."""
    df = pd.DataFrame(json.loads((CACHE / f"genebass_gene_qc_{_safe(mask)}.json").read_text()))
    df = df[df["annotation"] == mask].rename(columns={"gene_id": "ensembl_gene_id"})
    df["ensembl_gene_id"] = df["ensembl_gene_id"].astype(str).str.split(".").str[0]
    df["CAF"] = pd.to_numeric(df["CAF"], errors="coerce")
    for c in ("keep_gene_coverage", "keep_gene_n_var", "keep_gene_burden"):
        df[c] = df[c].map(lambda v: bool(v) if v is not None and v == v else False)
    df = df.drop_duplicates("ensembl_gene_id")
    return df[["ensembl_gene_id", "CAF", "keep_gene_coverage", "keep_gene_n_var", "keep_gene_burden"]] \
        .sort_values("ensembl_gene_id").reset_index(drop=True)


def load_finngen_lof() -> pd.DataFrame:
    """FinnGen R12 LoF burden rows (the endpoint serves only p < 0.001; genes by symbol)."""
    rows = [r["gene_data"] for r in json.loads((CACHE / "finngen_r12_lof.json").read_text())]
    return pd.DataFrame(rows)
