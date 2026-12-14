"""M24 dataset registry: search terms, cached search results and the curated screening decisions.

The searches were run once on 2026-11-30 through the fetch adapter (cache: data/raw/external/m24/geo_search/,
biostudies_search/).  The screening decisions below were made by reading GEO type, title and (for candidates) the
series and sample records, against the inclusion rule of CHANGELOG_m24.md section 0.3.
"""
from __future__ import annotations

import json

import pandas as pd

from . import PROCESSED
from . import m24_sources as S

HUBS = ["MYH3", "PIEZO2", "RYR1", "FBN2", "TNNI2", "CHRNG", "ZC4H2"]
_PERT = ("(knockout OR knock-out OR mutant OR mutation OR knockdown OR deficient OR null OR patient OR myopathy "
         "OR arthrogryposis)")
GEO_QUERIES = {
    "ais_1": '"idiopathic scoliosis"[All Fields] AND gse[Entry Type]',
    "ais_2": "scoliosis[All Fields] AND gse[Entry Type]",
    **{f"hub_{g}": f"{g}[All Fields] AND gse[Entry Type] AND {_PERT}" for g in HUBS},
    "ais_3": '(paraspinal[All Fields] OR paravertebral[All Fields]) AND muscle[All Fields] AND gse[Entry Type] '
             'AND "Homo sapiens"[Organism]',
    "hub_syn_arthrogryposis": "arthrogryposis[All Fields] AND gse[Entry Type]",
    "hub_syn_RYR1": '("ryanodine receptor 1"[All Fields] OR dyspedic[All Fields] OR "central core"[All Fields] OR '
                    '"RYR1-related"[All Fields]) AND gse[Entry Type]',
    "hub_syn_FBN2": '("fibrillin-2"[All Fields] OR "fibrillin 2"[All Fields] OR "contractural arachnodactyly"'
                    '[All Fields]) AND gse[Entry Type]',
    "hub_syn_MYH3": '("embryonic myosin"[All Fields] OR "Freeman-Sheldon"[All Fields] OR "MyHC-emb"[All Fields] OR '
                    '"myosin heavy chain-embryonic"[All Fields]) AND gse[Entry Type]',
    "hub_syn_ZC4H2": '("Wieacker-Wolff"[All Fields] OR "Wieacker Wolff"[All Fields]) AND gse[Entry Type]',
    "hub_syn_CHRNG": '("Escobar syndrome"[All Fields] OR "multiple pterygium"[All Fields] OR "acetylcholine receptor '
                     'gamma"[All Fields]) AND gse[Entry Type]',
}
BIOSTUDIES_QUERIES = {"ais": '"idiopathic scoliosis"', "scoliosis": "scoliosis", "paraspinal": "paraspinal muscle",
                      **{g: g for g in HUBS}}

# accession -> (scope, tissue, design, data type, processed data, decision, reason)
CURATED = {
    "GSE110359": ("AIS", "bone-marrow stromal cells", "AIS 12 vs healthy 5", "array (Affymetrix HTA 2.0)",
                  "series matrix", "included", "role P"),
    "GSE311180": ("AIS", "paraspinal muscle", "AIS concave 8, convex 8 (10 patients), adult control 5",
                  "RNA-seq", "TPM table (gene symbols); no counts", "included",
                  "role P; convex columns of the deposited table are not aligned with the gene names and are not "
                  "used; asymmetry contrast not computed"),
    "GSE324067": ("AIS", "facet-joint osteoblasts (primary culture)", "convex, concave, non-curved region x 6 patients",
                  "RNA-seq", "per-sample count tables (gene symbols)", "included",
                  "role P (apex vs non-curved) and A (4 patients with consistent side labels)"),
    "GSE254300": ("AIS", "paraspinal muscle", "idiopathic 5 pairs, congenital 5 pairs (concave, convex); no control",
                  "RNA-seq", "NCBI-generated counts; author counts (xlsx)", "included",
                  "role A (idiopathic) and comparator (congenital); no AIS vs reference contrast possible"),
    "GSE209825": ("scoliosis", "whole blood", "adult degenerative scoliosis 3 vs 3", "RNA-seq (lncRNA)",
                  "author test tables", "excluded", "rule 1: degenerative scoliosis, blood"),
    "GSE131065": ("scoliosis", "nucleus pulposus", "scoliosis 3 samples (2 patients) vs fracture 1", "RNA-seq",
                  "FPKM table", "excluded", "rule 2: fewer than 3 units in the reference group"),
    "GSE316849": ("AIS", "reporter assay", "1 sample", "RNA-seq (reporter assay)", "TSV", "excluded",
                  "rule 1: not tissue expression"),
    "E-MTAB-980": ("AIS", "paravertebral muscle", "juvenile and adolescent idiopathic scoliosis (14 arrays)",
                   "array (Affymetrix)", "raw CEL only", "excluded", "rule 4: raw array files only"),
    "GSE100331": ("hub MYH3", "neonatal mouse muscles (quadriceps, tibialis anterior, gastrocnemius, diaphragm)",
                  "Myh3 knockout 6 vs wild type 6 per muscle", "RNA-seq", "author counts (xlsx, Ensembl IDs)",
                  "included", "role H"),
    "GSE103853": ("hub RYR1", "mouse soleus and EDL", "Ryr1 I4898T 3 vs wild type 3 per muscle",
                  "array (Agilent)", "series matrix", "excluded",
                  "integrity rule (a): deposited matrix has number-format corruption (median pairwise sample "
                  "correlation below 0.5); raw files not re-processed"),
    "GSE103854": ("hub RYR1", "human skeletal muscle biopsy", "RYR1 core myopathy 5 vs control 3 (technical "
                  "replicates)", "array (Agilent)", "series matrix", "included", "role H"),
    "GSE103855": ("hub RYR1", "super-series of GSE103853 and GSE103854", "", "array", "", "excluded",
                  "super-series; members listed separately"),
    "GSE32401": ("hub TNNI2", "newborn mouse bone", "Tnni2 K175del 3 vs wild type 3", "array (Affymetrix)",
                 "series matrix (8,997 probe sets)", "included", "role H"),
    "GSE208171": ("hub ZC4H2", "human neural stem cells", "ZC4H2 knockdown 3 vs control 3", "RNA-seq",
                  "NCBI-generated counts; author counts", "included", "role H"),
    "GSE202639": ("hub ZC4H2", "whole zebrafish embryo", "single-cell perturbation atlas", "sci-RNA-seq3",
                  "serialised R objects (1.1 to 3.9 GB)", "excluded", "rule 4: single-cell atlas as R objects"),
    "GSE256369": ("hub PIEZO2", "mouse soleus and gastrocnemius", "PVCre;Piezo2 fl/fl 5 vs Piezo2 fl/fl 4 per muscle "
                  "(1 heterozygote excluded)", "RNA-seq", "author counts (xlsx, gene symbols)", "included", "role H"),
    "GSE286424": ("hub PIEZO2", "mouse inguinal adipose tissue", "Piezo2 knockout or gain of function in "
                  "fat-innervating neurons", "RNA-seq", "tar archives", "excluded", "rule 1: adipose tissue"),
    "GSE149900": ("hub RYR1", "mouse striatum", "heterozygous knockouts of 52 genes", "RNA-seq", "counts", "excluded",
                  "rule 1: striatum"),
    "GSE299627": ("hub FBN2", "human myoblasts (paravertebral)", "DMD 3 vs healthy 3", "RNA-seq", "RAW.tar",
                  "excluded", "rule 1: not a perturbation of a hub gene"),
    "GSE160827": ("arthrogryposis", "mouse muscle", "Mybpc2 knockout", "RNA-seq", "TXT", "excluded",
                  "rule 1: not a hub gene"),
    "E-MTAB-5755": ("hub RYR1", "mouse embryonic limb muscle (E14.5, E18.5)", "Ryr1 or Cacna1s null (36 arrays)",
                    "array (Affymetrix)", "raw CEL only", "excluded", "rule 4: raw array files only"),
    "E-MTAB-3608": ("hub RYR1", "mouse embryonic skeletal muscle", "Ryr1-deficient (8 arrays)", "array (Affymetrix)",
                    "raw CEL only", "excluded", "rule 4: raw array files only"),
    "E-ERAD-374": ("zebrafish muscle mutants", "zebrafish", "not read", "RNA-seq", "no processed table (IDF and "
                   "SDRF only)", "excluded", "rule 4: no processed table; hub-gene involvement not verified"),
}


def _probe_outcomes() -> dict[str, str]:
    out: dict[str, str] = {}
    path = PROCESSED / "m24_source_probes.jsonl"
    if path.exists():
        for ln in path.read_text().splitlines():
            rec = json.loads(ln)
            out[rec["label"]] = rec["outcome"]
    return out


def _find(obj, name: str) -> list[str]:
    """All values of attributes called ``name`` in a BioStudies study record."""
    out: list[str] = []
    if isinstance(obj, dict):
        if obj.get("name") == name and isinstance(obj.get("value"), str):
            out.append(obj["value"])
        for v in obj.values():
            out += _find(v, name)
    elif isinstance(obj, list):
        for v in obj:
            out += _find(v, name)
    return out


def search_hits() -> pd.DataFrame:
    """Every hit of the registry searches with its screening decision."""
    base = S.M24 / "geo_search"
    hits: dict[str, list[str]] = {}
    for k in GEO_QUERIES:
        hits[k] = json.loads((base / f"esearch_{k}.json").read_text())["esearchresult"]["idlist"]
    summ: dict[str, dict] = {}
    for f in sorted(base.glob("esummary_*.json")):
        res = json.loads(f.read_text())["result"]
        for u in res["uids"]:
            summ[u] = res[u]
    rows = []
    for u in sorted(summ, key=lambda x: summ[x]["accession"]):
        s = summ[u]
        acc = s["accession"]
        cur = CURATED.get(acc)
        if cur:
            decision, reason = ("candidate: " + cur[5]), cur[6]
        elif "Expression profiling" not in s["gdstype"]:
            decision, reason = "screened out", "not an expression-profiling series"
        else:
            decision, reason = "screened out", ("title screened: neither AIS musculoskeletal tissue nor a "
                                                "perturbation of a hub gene")
        rows.append({"source": "GEO DataSets", "accession": acc, "title": s["title"], "organism": s["taxon"],
                     "type": s["gdstype"], "n_samples": int(s["n_samples"]),
                     "queries": ";".join(k for k in GEO_QUERIES if u in hits[k]),
                     "screening": decision, "reason": reason})
    seen = set()
    for k in BIOSTUDIES_QUERIES:
        j = json.loads((S.M24 / "biostudies_search" / f"arrayexpress_{k}.json").read_text())
        for h in j.get("hits", []):
            acc = h["accession"]
            if acc in seen:
                continue
            seen.add(acc)
            cur = CURATED.get(acc)
            total = j.get("totalHits", 0)
            if cur:
                decision, reason = ("candidate: " + cur[5]), cur[6]
            elif acc.startswith("E-GEOD-"):
                decision, reason = "screened out", "GEO import (covered by the GEO search or outside the scope)"
            else:
                decision, reason = "screened out", ("title screened: neither AIS musculoskeletal tissue nor a "
                                                    "perturbation of a hub gene")
            rows.append({"source": "BioStudies ArrayExpress", "accession": acc, "title": h.get("title", ""),
                         "organism": "", "type": h.get("type", ""), "n_samples": -1,
                         "queries": f"{k} (first {len(j.get('hits', []))} of {total} hits)",
                         "screening": decision, "reason": reason})
    return pd.DataFrame(rows)


def queries_table() -> pd.DataFrame:
    rows = []
    for k, q in GEO_QUERIES.items():
        j = json.loads((S.M24 / "geo_search" / f"esearch_{k}.json").read_text())["esearchresult"]
        rows.append({"repository": "GEO DataSets (esearch db=gds)", "query_id": k, "term": q,
                     "n_hits": int(j["count"]), "n_retrieved": len(j["idlist"])})
    for k, q in BIOSTUDIES_QUERIES.items():
        j = json.loads((S.M24 / "biostudies_search" / f"arrayexpress_{k}.json").read_text())
        rows.append({"repository": "BioStudies, collection ArrayExpress", "query_id": k, "term": q,
                     "n_hits": int(j.get("totalHits", 0)), "n_retrieved": len(j.get("hits", []))})
    return pd.DataFrame(rows)


def registry() -> pd.DataFrame:
    probes = _probe_outcomes()
    rows = []
    for acc, (scope, tissue, design, dtype, processed, decision, reason) in CURATED.items():
        if acc.startswith("GSE"):
            organism = ""
            p = S.M24 / "geo_meta" / f"{acc}_self.txt"
            if p.exists():
                s = S.parse_soft(p.read_text(encoding="utf8", errors="replace"))[0]
                tax = {"9606": "Homo sapiens", "10090": "Mus musculus", "7955": "Danio rerio"}
                organism = "; ".join(tax.get(t, t) for t in s.get("Series_sample_taxid", []))
                has_gsm = (S.M24 / "geo_meta" / f"{acc}_gsm.txt").exists()
                reach = "series and sample records retrieved" if has_gsm else "series record retrieved"
                ls = probes.get(f"geo_ls_{acc}_suppl")
                if ls:
                    reach += f"; file listing {ls}"
            else:
                reach = "summary record only (not a candidate after screening)"
        else:
            meta_p = S.M24 / "biostudies_meta" / f"{acc}.json"
            organism = "; ".join(sorted(set(_find(json.loads(meta_p.read_text()), "Organism")))) if meta_p.exists() \
                else ""
            reach = "BioStudies study record and file list retrieved" if meta_p.exists() else "search record only"
        rows.append({"accession": acc, "scope": scope, "organism": organism, "tissue": tissue, "design_n_per_group":
                     design, "data_type": dtype, "processed_data_available": processed, "reachability": reach,
                     "decision": decision, "reason": reason})
    return pd.DataFrame(rows)
