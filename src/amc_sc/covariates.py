"""Gene-level covariates for the bias-controlled contrast (M0) and network weighting (M1).

Sources (all cached through amc_sc.fetch):
  * NCBI gene2pubmed      -> publication counts per Entrez GeneID (human, tax_id 9606)
  * gnomAD v4.1 constraint -> CDS length, pLI, LOEUF on the MANE Select (else canonical) transcript
  * GTEx v8 median TPM     -> Yanai tissue-specificity index tau and tissue expression
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from . import EXTERNAL

PUBMED_MAX_GENES_PER_PAPER = 100  # papers linked to more human genes than this are large-scale screens


def pubmed_counts(path=EXTERNAL / "ncbi/gene2pubmed.gz") -> pd.DataFrame:
    """Publications per human gene: raw, and excluding papers linked to > 100 genes."""
    chunks = []
    for ch in pd.read_csv(path, sep="\t", chunksize=5_000_000, dtype={"#tax_id": "int32"}):
        chunks.append(ch.loc[ch["#tax_id"] == 9606, ["GeneID", "PubMed_ID"]])
    g2p = pd.concat(chunks, ignore_index=True).drop_duplicates()
    per_paper = g2p.groupby("PubMed_ID")["GeneID"].transform("size")
    out = pd.DataFrame({
        "pubmed_count_raw": g2p.groupby("GeneID").size(),
        "pubmed_count": g2p[per_paper <= PUBMED_MAX_GENES_PER_PAPER].groupby("GeneID").size(),
    }).fillna(0).astype(int)
    out.index.name = "entrez_id"
    return out.reset_index()


def gnomad_constraint(path=EXTERNAL / "gnomad/gnomad.v4.1.constraint_metrics.tsv") -> pd.DataFrame:
    """One row per Ensembl gene: MANE Select transcript if present, otherwise canonical."""
    cols = ["gene", "gene_id", "transcript", "canonical", "mane_select", "cds_length",
            "lof.pLI", "lof.oe_ci.upper", "constraint_flags"]
    df = pd.read_csv(path, sep="\t", usecols=cols, low_memory=False)
    df = df[df["gene_id"].astype(str).str.startswith("ENSG")].copy()
    for c in ("canonical", "mane_select"):
        df[c] = df[c].astype(str).str.lower().eq("true")
    df["prio"] = np.where(df["mane_select"], 0, np.where(df["canonical"], 1, 2))
    df = df[df["prio"] < 2].sort_values(["gene_id", "prio"]).drop_duplicates("gene_id")
    return df.rename(columns={"gene_id": "ensembl_gene_id", "gene": "gnomad_symbol",
                              "lof.pLI": "pLI", "lof.oe_ci.upper": "LOEUF"})[
        ["ensembl_gene_id", "gnomad_symbol", "transcript", "mane_select", "cds_length",
         "pLI", "LOEUF", "constraint_flags"]].reset_index(drop=True)


def gnomad_constraint_v2(path=EXTERNAL / "gnomad/gnomad.v2.1.1.lof_metrics.by_gene.txt.bgz") -> pd.DataFrame:
    """gnomAD v2.1.1 gene constraint (canonical transcript). Unlike v4.1 it includes chrX,
    so it is the primary source for CDS length, LOEUF and pLI."""
    df = pd.read_csv(path, sep="\t", compression="gzip", low_memory=False,
                     usecols=["gene", "gene_id", "transcript", "chromosome", "cds_length",
                              "pLI", "oe_lof_upper"])
    df = df.drop_duplicates("gene_id")
    return df.rename(columns={"gene_id": "ensembl_gene_id", "gene": "gnomad_symbol",
                              "oe_lof_upper": "LOEUF"}).reset_index(drop=True)


def yanai_tau(x: np.ndarray) -> np.ndarray:
    """Yanai tau over rows of a non-negative matrix; NaN where a row is all zero."""
    mx = x.max(axis=1, keepdims=True)
    with np.errstate(invalid="ignore", divide="ignore"):
        tau = (1.0 - x / mx).sum(axis=1) / (x.shape[1] - 1)
    tau[mx[:, 0] <= 0] = np.nan
    return tau


NMS_TISSUES = ["Muscle - Skeletal", "Brain - Spinal cord (cervical c-1)", "Nerve - Tibial",
               "Cells - Cultured fibroblasts"]


def gtex_expression(path=EXTERNAL / "gtex/GTEx_v8_gene_median_tpm.gct.gz") -> pd.DataFrame:
    """Per Ensembl gene: tau on log2(TPM+1) across 54 GTEx v8 tissues, plus adult
    neuromuscular/skeletal proxy tissues (NMS_TISSUES) as log2(TPM+1)."""
    df = pd.read_csv(path, sep="\t", skiprows=2)
    df["ensembl_gene_id"] = df["Name"].str.split(".").str[0]
    df = df[~df["Name"].str.contains("_PAR_Y")].drop_duplicates("ensembl_gene_id")
    tissues = [c for c in df.columns if c not in ("Name", "Description", "ensembl_gene_id")]
    logx = np.log2(df[tissues].to_numpy(float) + 1.0)
    out = pd.DataFrame({"ensembl_gene_id": df["ensembl_gene_id"].to_numpy(),
                        "gtex_tau": yanai_tau(logx),
                        "gtex_max_log2tpm": logx.max(axis=1)})
    for t in NMS_TISSUES:
        out["log2tpm::" + t] = logx[:, tissues.index(t)]
    out["nms_log2tpm"] = out[["log2tpm::" + t for t in NMS_TISSUES]].max(axis=1)
    return out
