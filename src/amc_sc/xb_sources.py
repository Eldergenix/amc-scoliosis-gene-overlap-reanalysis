"""Step M22: literature sources of variant kinetics - cached text, verbatim-quote verification, screening table.

Everything here reads files cached by amc_sc.fetch under data/raw/external/m22/ (offline).  The curated table
data/processed/m22_variant_kinetics_curated.csv was typed by hand from those files; `verify` checks every quote
against the cached source text.
"""
from __future__ import annotations

import html
import json
import re
from pathlib import Path

import pandas as pd

from . import EXTERNAL, PROCESSED

M22_RAW = EXTERNAL / "m22"
CURATED = PROCESSED / "m22_variant_kinetics_curated.csv"
PHENO_CURATED = PROCESSED / "m22_variant_phenotype_curated.csv"
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest"
QUERIES = {
    "K1": '(MYH3 OR "embryonic myosin") AND (ATPase OR kinetics OR "cross-bridge" OR relaxation OR "force") AND '
          '(mutation OR variant OR "Freeman-Sheldon" OR arthrogryposis)',
    "K2": 'TNNI2 AND (arthrogryposis OR mutation) AND ("calcium sensitivity" OR ATPase OR force OR contractility)',
    "P1": 'MYH3 AND scoliosis AND (genotype OR phenotype OR cohort OR "natural history" OR "case series")',
    "P2": 'TNNI2 AND scoliosis AND (genotype OR phenotype OR cohort OR family)',
}
_GENE = {"K1": r"myh3|embryonic myosin|myhc-emb|myosin heavy chain 3|embryonic myhc|smyhc", "K2": r"tnni2|troponin i",
         "P1": r"myh3|embryonic myosin", "P2": r"tnni2|troponin i"}
_KIN = (r"atpase|kinetic|relaxation|cross-?bridge|specific force|isometric|calcium sensitiv|ca\(?2\+\)?.sensitiv|"
        r"sliding velocity|motility|contractil|stopped-flow|myofibril")
_VAR = (r"\b[A-Z]\d{2,4}[A-Z]\b|\b(?:Arg|Thr|Tyr|Lys|Glu|Asp|Gly|Ala|Val|Leu|Ser|Pro|His|Phe|Met|Ile|Cys|Trp|Asn|Gln)"
        r"\d{2,4}|mutation|mutant|variant|del\b")
_DIS = r"freeman|sheldon|arthrogrypos|synostosis|contracture"


def normalize(s: str) -> str:
    return re.sub(r"\s+", " ", s).strip()


def source_text(name: str) -> str:
    """Plain text of a cached source (JATS XML, HTML page or text file); table cells separated by ' | '."""
    s = (M22_RAW / name).read_text(errors="replace")
    if name.endswith((".xml", ".html")):
        s = re.sub(r"</(p|title|tr|caption|sec|th|td|label)>", lambda m: " | " if m.group(1) in ("td", "th") else "\n", s)
        s = re.sub(r"<[^>]+>", "", s)
        s = html.unescape(s)
    return normalize(s)


def search_pages(tag: str) -> list:
    """Records of one cached Europe PMC query (all pages), in the order returned."""
    out, i = [], 0
    while (M22_RAW / "europepmc" / f"search_{tag}_p{i}.json").exists():
        out += json.loads((M22_RAW / "europepmc" / f"search_{tag}_p{i}.json").read_text())["resultList"]["result"]
        i += 1
    return out


def screening_table(tags=("K1", "K2")) -> pd.DataFrame:
    """Regular-expression pre-filter of the cached search records (title + abstract)."""
    rows = []
    for tag in tags:
        for r in search_pages(tag):
            ta = (r.get("title") or "") + " " + (r.get("abstractText") or "")
            tl = ta.lower()
            rows.append({"query": tag, "source": r.get("source"), "id": r.get("id"), "pmid": r.get("pmid"),
                         "pmcid": r.get("pmcid"), "doi": r.get("doi"), "year": r.get("pubYear"),
                         "first_author": (r.get("authorString") or "").split(",")[0],
                         "title": normalize(re.sub(r"<[^>]+>", "", html.unescape(r.get("title") or "")))[:300],
                         "is_open_access": r.get("isOpenAccess"), "has_abstract": bool(r.get("abstractText")),
                         "gene_term": bool(re.search(_GENE[tag], tl)), "kinetic_term": bool(re.search(_KIN, tl)),
                         "variant_term": bool(re.search(_VAR, ta)), "disease_term": bool(re.search(_DIS, tl)),
                         "scoliosis_term": bool(re.search(r"scolio|spin(e|al)|kyphosis|vertebra", tl))})
    d = pd.DataFrame(rows)
    d["duplicate_of_earlier_record"] = d.duplicated(["source", "id"])
    kin = (d.gene_term | d.disease_term) & d.kinetic_term & d.variant_term
    phe = d.gene_term & d.scoliosis_term
    d["passes_prefilter"] = d["query"].str.startswith("K").where(d["query"].str.startswith("K"), False) & kin \
        | (d["query"].str.startswith("P") & phe)
    d["passes_prefilter"] &= ~d["duplicate_of_earlier_record"]
    return d


def load_curated(path=CURATED) -> pd.DataFrame:
    return pd.read_csv(path, dtype={"pmid": str}, keep_default_na=False, na_values=[""])


def _has_number(quote: str, value) -> bool:
    if value is None or (isinstance(value, float) and pd.isna(value)):
        return True
    q = quote.replace(",", "")
    v = float(value)
    cands = {repr(v), f"{v:g}", f"{v:.1f}", f"{v:.2f}", f"{v:.3f}", str(int(v)) if v == int(v) else f"{v:g}"}
    return any(re.search(r"(?<![\d.])" + re.escape(c) + r"(?![\d])", q) for c in cands)


def verify(df: pd.DataFrame, quote_cols=("quote_mut", "quote_wt")) -> pd.DataFrame:
    """Check every quote against the cached source.  For rows read from a table image the stored cell cannot be
    checked against text; the corroborating quote is checked instead.  Returns one row per (row, column)."""
    cache = {}
    out = []
    for _, r in df.iterrows():
        text = cache.setdefault(r["source_file"], source_text(r["source_file"]))
        for col, vcol, ncol in zip(quote_cols, ("value_mut", "value_wt"), ("quote_number_mut", "quote_number_wt")):
            q = r.get(col)
            num = r.get(ncol) if ncol in r.index and not pd.isna(r.get(ncol)) else r.get(vcol)
            if not isinstance(q, str) or not q:
                continue
            image = r["source_form"] == "table_image"
            if image:
                img = M22_RAW / r["image_file"]
                found = img.exists()
                cq = r.get("corroborating_quote")
                found_c = isinstance(cq, str) and bool(cq) and normalize(cq) in text
                out.append({"measurement_id": r["measurement_id"], "column": col, "source_form": "table_image",
                            "quote_in_cached_text": found_c, "value_in_quote": _has_number(q, num),
                            "image_cached": found})
            else:
                out.append({"measurement_id": r["measurement_id"], "column": col, "source_form": r["source_form"],
                            "quote_in_cached_text": normalize(q) in text, "value_in_quote": _has_number(q, num),
                            "image_cached": True})
    return pd.DataFrame(out)
