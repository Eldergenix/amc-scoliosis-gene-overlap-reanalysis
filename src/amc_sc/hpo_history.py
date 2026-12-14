"""M15: dated HPO gene-to-phenotype releases and the scoliosis annotation status of genes in each.

The closure rule is the one of M3 (``amc_sc.clinvar``): HP:0002650 and its is_a descendants among non-obsolete
terms; rows whose frequency states absence are dropped. Term IDs are mapped through the alt_id lines of the
release's own ontology first. Genes are identified by NCBI Gene ID, never by symbol.
"""
from __future__ import annotations

import pandas as pd

from . import EXTERNAL
from . import clinvar as CV
from . import fetch as F

GH = "https://github.com/obophenotype/human-phenotype-ontology/releases/download/"
RAWGH = "https://raw.githubusercontent.com/obophenotype/human-phenotype-ontology/"
BASELINE, ENDPOINT = "v2022-02-14", "v2026-09-01"
FILES = {
    "baseline_g2p": (f"{GH}{BASELINE}/genes_to_phenotype.txt", f"hpo/{BASELINE}/genes_to_phenotype.txt"),
    "baseline_obo": (f"{RAWGH}{BASELINE}/hp.obo", f"hpo/{BASELINE}/hp.obo"),
    "endpoint_g2p": (f"{GH}{ENDPOINT}/genes_to_phenotype.txt", f"hpo/{ENDPOINT}/genes_to_phenotype.txt"),
}
ENDPOINT_OBO = EXTERNAL / "hpo" / "hp.obo"          # M3 cache, release v2026-09-01
BRANCHES = {"skel": "HP:0000924", "muscle": "HP:0003011", "neuro": "HP:0000707"}


def paths(download: bool = False) -> dict:
    out = {}
    for key, (url, name) in FILES.items():
        out[key] = F.fetch(url, name) if download else EXTERNAL / name
    out["endpoint_obo"] = ENDPOINT_OBO
    return out


def obo_data_version(path) -> str:
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("data-version:"):
                return line.split(":", 1)[1].strip()
            if line.startswith("[Term]"):
                break
    return ""


def parse_alt_ids(path) -> dict[str, str]:
    """{alt_id: primary id} for non-obsolete terms of an hp.obo file."""
    alt, cur, pend, obsolete, in_term = {}, None, [], False, False

    def flush():
        if in_term and cur and not obsolete:
            for a in pend:
                alt[a] = cur
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("["):
                flush()
                in_term, cur, pend, obsolete = line == "[Term]", None, [], False
                continue
            if not in_term:
                continue
            if line.startswith("id: "):
                cur = line[4:].strip()
            elif line.startswith("alt_id: "):
                pend.append(line[8:].strip())
            elif line.startswith("is_obsolete: true"):
                obsolete = True
    flush()
    return alt


def read_g2p(path) -> pd.DataFrame:
    """Read genes_to_phenotype.txt of either layout into columns entrez_id, hpo_id, frequency fields, disease_id.

    Old layout (2022): one comment line '#Format: entrez-gene-id<tab>entrez-gene-symbol<tab>HPO-Term-ID<tab>...'
    and no header row. New layout: header row ncbi_gene_id, gene_symbol, hpo_id, hpo_name, frequency, disease_id.
    """
    with open(path, encoding="utf-8") as fh:
        first = fh.readline().rstrip("\n")
    if first.startswith("#"):
        cols = [c.strip() for c in first.split(":", 1)[1].split("<tab>")]
        df = pd.read_csv(path, sep="\t", comment="#", header=None, dtype=str, keep_default_na=False)
        if df.shape[1] != len(cols):
            raise ValueError(f"{path}: {df.shape[1]} columns, format line names {len(cols)}")
        df.columns = cols
        ren = {"entrez-gene-id": "entrez_id", "entrez-gene-symbol": "symbol", "HPO-Term-ID": "hpo_id",
               "Frequency-Raw": "frequency_raw", "Frequency-HPO": "frequency_hpo", "disease-ID for link": "disease_id"}
        df = df.rename(columns=ren)
        freq_cols = ["frequency_raw", "frequency_hpo"]
    else:
        df = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
        df = df.rename(columns={"ncbi_gene_id": "entrez_id", "gene_symbol": "symbol"})
        freq_cols = ["frequency"]
    need = {"entrez_id", "hpo_id", "disease_id"} | set(freq_cols)
    if not need <= set(df.columns):
        raise ValueError(f"{path}: columns {sorted(df.columns)} lack {sorted(need - set(df.columns))}")
    df["entrez_id"] = df["entrez_id"].str.strip()
    df.attrs["freq_cols"] = freq_cols
    return df


def retained(df: pd.DataFrame, alt: dict[str, str], freq_cols=None) -> pd.DataFrame:
    """Rows kept under the M3 rule (absence frequencies dropped), term IDs mapped to primary IDs."""
    freq_cols = freq_cols or df.attrs.get("freq_cols") or [c for c in df.columns if c.startswith("frequency")]
    drop = pd.Series(False, index=df.index)
    for c in freq_cols:
        drop |= df[c].map(CV._excluded_frequency)
    out = df.loc[~drop].copy()
    out["hpo_id"] = out["hpo_id"].map(lambda t: alt.get(t, t))
    out.attrs["n_dropped_absent"] = int(drop.sum())
    return out


def scoliosis_closure(parents_list) -> set[str]:
    """Union over ontologies of HP:0002650 and its descendants."""
    out: set[str] = set()
    for parents in parents_list:
        out |= CV.descendants(parents, CV.SCOLIOSIS_ROOTS)
    return out


def gene_status(rows: pd.DataFrame, closure: set[str]) -> pd.DataFrame:
    """Per NCBI Gene ID: number of retained rows, of distinct terms, and whether a closure term is annotated."""
    g = rows.groupby("entrez_id")
    out = pd.DataFrame({"n_rows": g.size(), "n_terms": g["hpo_id"].nunique(),
                        "scoliosis": g["hpo_id"].agg(lambda s: bool(set(s) & closure)),
                        "scoliosis_terms": g["hpo_id"].agg(lambda s: "|".join(sorted(set(s) & closure)))})
    return out


def profile_features(rows: pd.DataFrame, parents: dict[str, set[str]], closure: set[str]) -> pd.DataFrame:
    """Baseline phenotype profile per gene from non-scoliosis terms (direct annotations)."""
    import numpy as np
    r = rows[~rows["hpo_id"].isin(closure)]
    g = r.groupby("entrez_id")
    out = pd.DataFrame({"h_log_nterms": np.log10(1 + g["hpo_id"].nunique()),
                        "h_log_ndis": np.log10(1 + g["disease_id"].nunique())})
    for name, root in BRANCHES.items():
        br = CV.descendants(parents, (root,)) - closure
        out[f"h_log_{name}"] = np.log10(1 + r[r["hpo_id"].isin(br)].groupby("entrez_id")["hpo_id"].nunique()
                                        .reindex(out.index).fillna(0))
    return out
