"""M10 primary test: chr5 deletions that include FBN2, with or without SMAD5 / TGFBI / P4HA2.
Record selection, gene content, reading of phenotype terms, de-duplication and the 2 x 2 test.
All rules are those of CHANGELOG_m10.md section 1.2 (fixed before any record was retrieved)."""
from __future__ import annotations

import re
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd
from scipy import stats as st
from scipy.stats import contingency

ANCHOR = "FBN2"
CLUSTER = ("SMAD5", "TGFBI", "P4HA2")
LOSS_TYPES = ("copy number loss", "Deletion")
MIN_LEN, MAX_LEN = 1_000, 30_000_000
MIN_PER_GROUP = 5
DEDUP_TOL = 1_000
INDEX_TOL = 10_000
INDEX_INTERVAL = (125286403, 136102246)        # DECIPHER 260667, either build
INDEX_PMID = "34356068"                        # Latypova et al. 2021
SCOLIOSIS_ROOT = "HP:0002650"
PLACEHOLDERS = frozenset({"", "not provided", "not specified", "see cases",
                          "developmental delay and/or other significant developmental or morphological phenotypes"})
STATUS_RANK = {"no_phenotype_data": 0, "no_scoliosis_term": 1, "scoliosis": 2}


# ----------------------------------------------------------------------------- HPO
def hpo_descendants(root_id: str, obo_path) -> set[str]:
    """``root_id`` and every term below it (is_a) in an OBO file."""
    children: dict[str, set[str]] = {}
    cur, in_term = None, False
    with open(obo_path, encoding="utf8") as fh:
        for ln in fh:
            ln = ln.rstrip("\n")
            if ln.startswith("["):
                cur, in_term = None, ln == "[Term]"
            elif ln.startswith("id: ") and in_term:
                cur = ln[4:].strip()
            elif ln.startswith("is_a: ") and cur:
                children.setdefault(ln[6:].split("!")[0].strip(), set()).add(cur)
    out, stack = {root_id}, [root_id]
    while stack:
        for c in children.get(stack.pop(), ()):
            if c not in out:
                out.add(c)
                stack.append(c)
    return out


# ----------------------------------------------------------------------------- ClinVar record XML
def trait_terms(root: ET.Element) -> list[dict]:
    """Every Trait of a ClinVar record: where it sits, its type (Finding, Disease, ...), preferred name, HPO IDs."""
    out = []

    def collect(node, loc):
        for tr in node.iter("Trait"):
            pref = [ev.text.strip() for ev in tr.iter("ElementValue") if ev.text and ev.attrib.get("Type") == "Preferred"]
            anyn = [ev.text.strip() for ev in tr.iter("ElementValue") if ev.text]
            hpo = sorted({x.attrib["ID"] for x in tr.iter("XRef")
                          if x.attrib.get("DB") in ("HP", "HPO", "Human Phenotype Ontology") and x.attrib.get("ID", "").startswith("HP:")})
            out.append({"location": loc, "trait_type": tr.attrib.get("Type"), "name": (pref or anyn or [""])[0], "hpo": "|".join(hpo)})

    for cl in root.iter("ConditionList"):
        collect(cl, "aggregate_condition")
    for ca in root.iter("ClinicalAssertion"):
        for ts in ca.findall("TraitSet"):
            collect(ts, "submitted_condition")
        for oi in ca.iter("ObservedIn"):
            for ts in oi.findall("TraitSet"):
                collect(ts, "observed_feature")
    return out


def record_meta(root: ET.Element) -> dict:
    subs = sorted({ca.find("ClinVarAccession").attrib.get("SubmitterName", "") for ca in root.iter("ClinicalAssertion")
                   if ca.find("ClinVarAccession") is not None})
    pmids = sorted({i.text for c in root.iter("Citation") for i in c.findall("ID") if i.attrib.get("Source") == "PubMed" and i.text},
                   key=lambda v: (len(v), v))
    return {"submitters": "|".join(subs), "pmids": "|".join(pmids)}


def read_phenotype(terms: list[dict], scoliosis_ids: set[str]) -> dict:
    """Design 1.2: scoliosis if any term or condition name matches 'scolio' or carries a scoliosis HPO ID;
    otherwise 'no_scoliosis_term' if at least one informative finding-type term; otherwise 'no_phenotype_data'."""
    informative, positive = [], []
    for t in terms:
        name = (t.get("name") or "").strip()
        ids = [h for h in (t.get("hpo") or "").split("|") if h]
        if re.search("scolio", name, re.I) or any(h in scoliosis_ids for h in ids):
            positive.append(name or "|".join(ids))
        if t.get("trait_type") == "Finding" and name.lower() not in PLACEHOLDERS:
            informative.append(name)
    status = "scoliosis" if positive else "no_scoliosis_term" if informative else "no_phenotype_data"
    return {"status": status, "informative_terms": "; ".join(dict.fromkeys(informative)),
            "scoliosis_terms": "; ".join(dict.fromkeys(positive))}


# ----------------------------------------------------------------------------- selection and gene content
def one_row_per_variation(cv: pd.DataFrame, chrom: str) -> pd.DataFrame:
    """One coordinate row per VariationID: GRCh37 if ClinVar gives it, else GRCh38, else NCBI36 (file order kept)."""
    c = cv[cv["Chromosome"] == chrom].copy()
    c["_o"] = c["Assembly"].map({"GRCh37": 0, "GRCh38": 1, "NCBI36": 2}).fillna(9)
    c = c.sort_values("_o", kind="stable").drop_duplicates("VariationID").drop(columns="_o")
    c["length"] = c["Stop"] - c["Start"] + 1
    return c.sort_values("VariationID", key=lambda s: s.astype(int)).reset_index(drop=True)


def gene_content(start: int, end: int, spans: dict[str, tuple[int, int]], full: bool = False) -> dict[str, bool]:
    """Deleted genes: overlap of >= 1 bp (default) or full containment of the gene span."""
    if full:
        return {g: bool(start <= a and end >= b) for g, (a, b) in spans.items()}
    return {g: bool(start <= b and end >= a) for g, (a, b) in spans.items()}


def is_index_patient(start: int, end: int, tol: int = INDEX_TOL) -> bool:
    return abs(start - INDEX_INTERVAL[0]) <= tol and abs(end - INDEX_INTERVAL[1]) <= tol


def exclusion_reason(rtype: str, length: int, origin: str, anchor_deleted: bool) -> str:
    """'' if eligible, else the first rule that excludes the record (order fixed)."""
    if not anchor_deleted:
        return f"does not overlap {ANCHOR}"
    if rtype not in LOSS_TYPES:
        return "not a deletion (gain, duplication or other type)"
    if length < MIN_LEN:
        return "shorter than 1 kb"
    if length > MAX_LEN:
        return "longer than 30 Mb"
    if origin == "somatic":
        return "somatic only"
    return ""


# ----------------------------------------------------------------------------- de-duplication
def cluster_units(starts, ends, tol: int = DEDUP_TOL, links: list[tuple[int, int]] | None = None) -> np.ndarray:
    """Connected components of the graph in which two records are joined when both their start and their
    end differ by <= tol (same build), or when they are explicitly linked. Labels 0..k-1 in order of
    first appearance."""
    s, e = np.asarray(starts, dtype=np.int64), np.asarray(ends, dtype=np.int64)
    n = len(s)
    parent = list(range(n))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    for i in range(n):
        for j in range(i + 1, n):
            if abs(s[i] - s[j]) <= tol and abs(e[i] - e[j]) <= tol:
                parent[find(j)] = find(i)
    for i, j in links or []:
        parent[find(j)] = find(i)
    lab, out = {}, np.empty(n, dtype=int)
    for i in range(n):
        out[i] = lab.setdefault(find(i), len(lab))
    return out


def merge_units(rec: pd.DataFrame) -> pd.DataFrame:
    """One row per independent deletion. ``rec`` needs: record_id, source, start37, end37, exposed, status,
    unit. Phenotype terms are pooled: the unit status is the highest of scoliosis > no_scoliosis_term >
    no_phenotype_data; group and coordinates are those of the first record."""
    rows = []
    for u, g in rec.groupby("unit", sort=True):
        rows.append({"unit": int(u), "record_ids": "|".join(g["record_id"]), "sources": "|".join(dict.fromkeys(g["source"])),
                     "n_records": len(g), "start37": int(g["start37"].iloc[0]), "end37": int(g["end37"].iloc[0]),
                     "length": int(g["length"].iloc[0]), "exposed": bool(g["exposed"].iloc[0]),
                     "group_consistent": bool(g["exposed"].nunique() == 1),
                     "status": max(g["status"], key=STATUS_RANK.get)})
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------- 2 x 2 table and test
def two_by_two(units: pd.DataFrame, missing_as_negative: bool = False) -> dict:
    """a = exposed with scoliosis, b = exposed without, c = control with, d = control without."""
    u = units if missing_as_negative else units[units["status"] != "no_phenotype_data"]
    pos = u["status"] == "scoliosis"
    ex = u["exposed"].astype(bool)
    return {"a": int((ex & pos).sum()), "b": int((ex & ~pos).sum()), "c": int((~ex & pos).sum()), "d": int((~ex & ~pos).sum())}


def fisher_one_sided(a: int, b: int, c: int, d: int) -> dict:
    """Fisher exact test, alternative: odds of scoliosis higher in the exposed group; conditional MLE odds
    ratio with the exact two-sided 95% interval."""
    tab = np.array([[a, b], [c, d]])
    p = float(st.fisher_exact(tab, alternative="greater")[1])
    r = contingency.odds_ratio(tab, kind="conditional")
    ci = r.confidence_interval(0.95)
    f = lambda v: None if np.isnan(v) else ("inf" if np.isinf(v) else float(v))
    return {"p_one_sided": p, "odds_ratio_conditional_mle": f(r.statistic), "ci95": [f(ci.low), f(ci.high)]}


def wilson(k: int, n: int, z: float = 1.959963984540054) -> tuple[float, float]:
    ph = k / n
    den = 1 + z * z / n
    mid = (ph + z * z / (2 * n)) / den
    half = z * np.sqrt(ph * (1 - ph) / n + z * z / (4 * n * n)) / den
    return float(mid - half), float(mid + half)


def newcombe_rd(a: int, b: int, c: int, d: int) -> dict:
    """Risk difference exposed - control with the Newcombe hybrid-score interval (method 10)."""
    n1, n2 = a + b, c + d
    p1, p2 = a / n1, c / n2
    l1, u1 = wilson(a, n1)
    l2, u2 = wilson(c, n2)
    rd = p1 - p2
    return {"risk_exposed": p1, "risk_control": p2, "risk_difference": rd,
            "ci95": [float(rd - np.sqrt((p1 - l1) ** 2 + (u2 - p2) ** 2)), float(rd + np.sqrt((u1 - p1) ** 2 + (p2 - l2) ** 2))]}


def primary_test(tab: dict, min_per_group: int = MIN_PER_GROUP) -> dict:
    """Outcome under the pre-registered rule. Below the minimum per group nothing is tested."""
    n_e, n_c = tab["a"] + tab["b"], tab["c"] + tab["d"]
    out = {"table": tab, "n_exposed_informative": n_e, "n_control_informative": n_c, "min_per_group": min_per_group}
    if n_e < min_per_group or n_c < min_per_group:
        short = [g for g, n in (("exposed", n_e), ("control", n_c)) if n < min_per_group]
        return {**out, "outcome": "not assessable", "p_value": None, "effect": None, "ci95": [None, None],
                "reason_if_not_assessable": (f"fewer than {min_per_group} independent deletions with informative phenotype data in the "
                                             f"{' and the '.join(short)} group (exposed {n_e}, control {n_c})")}
    f = fisher_one_sided(**tab)
    orv = f["odds_ratio_conditional_mle"]
    sup = f["p_one_sided"] < 0.05 and (orv == "inf" or (orv is not None and orv > 1))
    return {**out, "outcome": "supported" if sup else "not supported", "p_value": f["p_one_sided"], "effect": orv,
            "ci95": f["ci95"], "reason_if_not_assessable": ""}
