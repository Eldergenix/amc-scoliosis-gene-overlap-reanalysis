"""M7: gene-level inheritance mode from GenCC, ClinGen and Gene2Phenotype (joined by HGNC ID).

All three files are complete public downloads cached through the fetch adapter.  Mapping rules and the sets of
admitted classifications are fixed in CHANGELOG_m7.md (design section) and are constants here.
"""
from __future__ import annotations

import gzip
import io
import json
import os
from pathlib import Path

import pandas as pd

from . import EXTERNAL, RAW
from .fetch import _record, sha256_file
from .m5_fetch import _cached, fetch_gz
from .mechanism import G2P_URL

GENCC_URL = "https://search.thegencc.org/download/action/submissions-export-tsv"
GENCC_NAME = "gencc/gencc_submissions.tsv.gz"
CLINGEN_URL = "https://search.clinicalgenome.org/kb/gene-validity/download"
CLINGEN_NAME = "clingen/clingen_gene_validity.csv.gz"
G2P_NAME = "g2p/G2P_all_panels.csv.gz"
M7_ENTRIES = RAW / "MANIFEST_m7_entries.json"

# admitted evidence levels (design 1.3)
GENCC_CLASS_OK = ("Definitive", "Strong", "Moderate")
GENCC_CLASS_SUPPORTIVE = "Supportive"
CLINGEN_CLASS_OK = ("Definitive", "Strong", "Moderate")
G2P_CONFIDENCE_OK = ("definitive", "strong", "moderate")

# term -> set of flags (design 1.3).  Terms that are absent set nothing.
GENCC_MOI = {
    "HP:0000007": ("AR",),                # autosomal recessive
    "HP:0000006": ("AD",),                # autosomal dominant
    "HP:0001417": ("XL",),                # X-linked
    "HP:0001419": ("XL",),                # X-linked recessive
    "HP:0001423": ("XL",),                # X-linked dominant
    "HP:0032113": ("AD", "AR"),           # semidominant
}
CLINGEN_MOI = {"AR": ("AR",), "AD": ("AD",), "XL": ("XL",), "SD": ("AD", "AR")}
G2P_MOI = {"biallelic_autosomal": ("AR",), "monoallelic_autosomal": ("AD",),
           "monoallelic_X_hemizygous": ("XL",), "monoallelic_X_heterozygous": ("XL",), "monoallelic_X": ("XL",)}
FLAGS = ("AD", "AR", "XL")
CLASSES = ("AR", "AD", "AD_AR", "XL", "unknown")


def classify(ad: bool, ar: bool, xl: bool) -> str:
    """XL if any X-linked flag; else AD_AR ('both'); else AD; else AR; else unknown."""
    if xl:
        return "XL"
    if ad and ar:
        return "AD_AR"
    if ad:
        return "AD"
    if ar:
        return "AR"
    return "unknown"


# ----------------------------------------------------------------------------------------------------------------
# cache
# ----------------------------------------------------------------------------------------------------------------
def _local(name: str) -> Path | None:
    """Cached file if its hash matches MANIFEST.json, or matches the M7 entries shipped with the track bundle
    (the entry is then registered in MANIFEST.json through the adapter)."""
    hit = _cached(name)
    if hit is not None:
        return hit
    p = EXTERNAL / name
    if p.exists() and M7_ENTRIES.exists():
        ent = json.loads(M7_ENTRIES.read_text()).get(name)
        if ent and ent.get("sha256") == sha256_file(p):
            _record(name, ent)
            return p
    return None


def fetch_gencc() -> Path:
    return _local(GENCC_NAME) or fetch_gz(GENCC_URL, GENCC_NAME, timeout=180)


def fetch_clingen() -> Path:
    """search.clinicalgenome.org does not verify against the sandbox CA bundle; the download verifies the
    certificate against the certifi root store instead (verification is never switched off)."""
    hit = _local(CLINGEN_NAME)
    if hit is not None:
        return hit
    import certifi
    old = os.environ.get("REQUESTS_CA_BUNDLE")
    os.environ["REQUESTS_CA_BUNDLE"] = certifi.where()
    try:
        return fetch_gz(CLINGEN_URL, CLINGEN_NAME, timeout=180)
    finally:
        if old is None:
            os.environ.pop("REQUESTS_CA_BUNDLE", None)
        else:
            os.environ["REQUESTS_CA_BUNDLE"] = old


def fetch_g2p() -> Path:
    return _local(G2P_NAME) or fetch_gz(G2P_URL, G2P_NAME, timeout=180)


# ----------------------------------------------------------------------------------------------------------------
# parsers -> long records: source, hgnc_id, disease, submitter, classification, moi_raw, flags, qualifies...
# ----------------------------------------------------------------------------------------------------------------
REC_COLS = ["source", "hgnc_id", "record_id", "disease", "submitter", "classification", "moi_raw", "moi_flags",
            "qualifies", "qualifies_incl_supportive"]


def _records(source, hgnc, rid, disease, submitter, cls, moi_raw, mapping, ok, supportive=()) -> pd.DataFrame:
    out = pd.DataFrame({"source": source, "hgnc_id": hgnc.to_numpy(), "record_id": rid.to_numpy(),
                        "disease": disease.to_numpy(), "submitter": submitter,
                        "classification": cls.to_numpy(), "moi_raw": moi_raw.to_numpy()})
    out["moi_flags"] = out["moi_raw"].map(lambda t: "+".join(mapping.get(t, ())))
    out["qualifies"] = out["classification"].isin(ok)
    out["qualifies_incl_supportive"] = out["classification"].isin(tuple(ok) + tuple(supportive))
    return out[REC_COLS]


def parse_gencc(table: pd.DataFrame) -> pd.DataFrame:
    return _records("GenCC", table["gene_curie"], table["uuid"], table["disease_title"],
                    table["submitter_title"].to_numpy(), table["classification_title"], table["moi_curie"],
                    GENCC_MOI, GENCC_CLASS_OK, (GENCC_CLASS_SUPPORTIVE,))


def read_clingen_csv(text: str) -> pd.DataFrame:
    """The ClinGen export has a preamble; the column header is the line starting with "GENE SYMBOL" and is
    followed by one separator line of '+' characters."""
    lines = text.splitlines()
    i = next(k for k, ln in enumerate(lines) if ln.startswith('"GENE SYMBOL"'))
    body = [ln for ln in lines[i + 1:] if not ln.startswith('"+')]
    return pd.read_csv(io.StringIO("\n".join([lines[i]] + body)), dtype=str)


def parse_clingen(table: pd.DataFrame) -> pd.DataFrame:
    return _records("ClinGen", table["GENE ID (HGNC)"], table["ONLINE REPORT"], table["DISEASE LABEL"],
                    table["GCEP"].to_numpy(), table["CLASSIFICATION"], table["MOI"], CLINGEN_MOI, CLINGEN_CLASS_OK)


def parse_g2p(table: pd.DataFrame) -> pd.DataFrame:
    t = table[table["hgnc id"].notna()]
    return _records("G2P", "HGNC:" + t["hgnc id"], t["g2p id"], t["disease name"], t["panel"].to_numpy(),
                    t["confidence"], t["allelic requirement"], G2P_MOI, G2P_CONFIDENCE_OK)


def load_records() -> tuple[pd.DataFrame, dict]:
    """All records of the three sources (genome-wide) and file-level metadata."""
    pg, pc, p2 = fetch_gencc(), fetch_clingen(), fetch_g2p()
    gencc = pd.read_csv(pg, sep="\t", dtype=str)
    with gzip.open(pc, "rt") as fh:
        text = fh.read()
    clingen = read_clingen_csv(text)
    created = next((ln.split('"')[1].split(": ", 1)[1] for ln in text.splitlines()[:5] if "FILE CREATED" in ln), None)
    g2p = pd.read_csv(p2, dtype=str)
    rec = pd.concat([parse_gencc(gencc), parse_clingen(clingen), parse_g2p(g2p)], ignore_index=True)
    meta = {"gencc_rows": int(len(gencc)), "gencc_latest_submitted_run_date": str(gencc["submitted_run_date"].max()),
            "clingen_rows": int(len(clingen)), "clingen_file_created": created, "g2p_rows": int(len(g2p)),
            "g2p_rows_without_hgnc_id": int(g2p["hgnc id"].isna().sum())}
    return rec, meta


# ----------------------------------------------------------------------------------------------------------------
# gene level
# ----------------------------------------------------------------------------------------------------------------
def gene_inheritance(records: pd.DataFrame, hgnc_ids: list[str]) -> pd.DataFrame:
    """One row per requested HGNC ID: per-source flags (qualifying records), union flags, classes, source lists."""
    out = pd.DataFrame({"hgnc_id": list(hgnc_ids)})
    rec = records[records["hgnc_id"].isin(set(hgnc_ids))]
    union = {f: pd.Series(False, index=out.index) for f in FLAGS}
    union_s = {f: pd.Series(False, index=out.index) for f in FLAGS}
    informative = {}
    for src, tag in (("GenCC", "gencc"), ("ClinGen", "clingen"), ("G2P", "g2p")):
        r = rec[rec["source"] == src]
        q = r[r["qualifies"]]
        out[f"{tag}_n_records"] = out["hgnc_id"].map(q.groupby("hgnc_id").size()).fillna(0).astype(int)
        terms = q.groupby("hgnc_id")["moi_raw"].agg(lambda s: ";".join(sorted(set(s.dropna()))))
        out[f"{tag}_moi_terms"] = out["hgnc_id"].map(terms).fillna("")
        for f in FLAGS:
            has = lambda d: set(d.loc[d["moi_flags"].str.split("+").map(lambda x: f in x), "hgnc_id"])
            out[f"{tag}_{f.lower()}"] = out["hgnc_id"].isin(has(q))
            union[f] |= out[f"{tag}_{f.lower()}"]
            union_s[f] |= out["hgnc_id"].isin(has(r[r["qualifies_incl_supportive"]]))
        informative[tag] = out[[f"{tag}_{f.lower()}" for f in FLAGS]].any(axis=1)
    gq = rec[(rec["source"] == "GenCC") & rec["qualifies"] & (rec["moi_flags"] != "")]
    out["gencc_submitters"] = out["hgnc_id"].map(
        gq.groupby("hgnc_id")["submitter"].agg(lambda s: ";".join(sorted(set(s))))).fillna("")
    for f in FLAGS:
        out[f"inh_{f.lower()}"] = union[f]
    out["inheritance_class"] = [classify(a, r, x) for a, r, x in zip(union["AD"], union["AR"], union["XL"])]
    out["inheritance_class_incl_supportive"] = [classify(a, r, x) for a, r, x in
                                                zip(union_s["AD"], union_s["AR"], union_s["XL"])]
    out["inheritance_sources"] = [";".join(n for n, t in (("GenCC", "gencc"), ("ClinGen", "clingen"), ("G2P", "g2p"))
                                           if informative[t].iloc[i]) for i in range(len(out))]
    out["n_inheritance_sources"] = sum(informative[t].astype(int) for t in informative)
    return out
