"""ClinVar submission-level (SCV) records and allele classes (step M12).

Source: full ClinVar records (VCV XML) through NCBI E-utilities efetch, cached as gzipped JSON lines.
Classes are ENTITY-LEVEL: "this allele was submitted, with a pathogenic / likely pathogenic classification of the
submitter, under a condition of class X".  They are not examined phenotypes of carriers.  The identifier lists
below were fixed in CHANGELOG_m12.md section 1 before any allele-level label was built.
"""
from __future__ import annotations

import gzip
import io
import json
import re
import time
import xml.etree.ElementTree as ET
from datetime import datetime, timezone

import pandas as pd

from . import EXTERNAL
from . import clinvar as CV
from . import fetch as F

EUTILS = CV.EUTILS
VCV_NAME = "clinvar/m12_vcv_hub_alleles.jsonl.gz"
VCV_META = "clinvar/m12_vcv_hub_alleles.meta.json"

# ----------------------------------------------------------------------------- class definitions (CHANGELOG_m12 1.2)
FUSION_IDS_CPSFS = frozenset({
    "OMIM:178110", "ORPHA:65743", "MedGen:C1867440", "MONDO:0008338",        # CPSFS1A (= DA8, formerly)
    "OMIM:618469", "MedGen:C5193114", "MONDO:0020746"})                      # CPSFS1B
FUSION_IDS_SCT = frozenset({"OMIM:272460", "ORPHA:3275", "MedGen:C1848934", "MONDO:0010094"})
FUSION_IDS = FUSION_IDS_CPSFS | FUSION_IDS_SCT
FUSION_IDS_DOMINANT = frozenset({"OMIM:178110", "ORPHA:65743", "MedGen:C1867440", "MONDO:0008338"})
FUSION_NAMES = frozenset({
    "contractures, pterygia, and spondylocarpotarsal fusion syndrome 1a",
    "contractures, pterygia, and spondylocarpotarsal fusion syndrome 1b",
    "contractures, pterygia, and variable skeletal fusions syndrome 1a",
    "contractures, pterygia, and variable skeletal fusions syndrome 1b",
    "spondylocarpotarsal fusion syndrome 1a", "spondylocarpotarsal fusion syndrome 1b",
    "spondylocarpotarsal synostosis syndrome", "arthrogryposis, distal, type 8", "distal arthrogryposis type 8",
    "multiple pterygium syndrome, autosomal dominant", "autosomal dominant multiple pterygium syndrome"})
FUSION_NAMES_SCT = frozenset({"spondylocarpotarsal synostosis syndrome"})
FUSION_NAMES_DOMINANT = frozenset({
    "contractures, pterygia, and spondylocarpotarsal fusion syndrome 1a",
    "contractures, pterygia, and variable skeletal fusions syndrome 1a", "spondylocarpotarsal fusion syndrome 1a",
    "arthrogryposis, distal, type 8", "distal arthrogryposis type 8",
    "multiple pterygium syndrome, autosomal dominant", "autosomal dominant multiple pterygium syndrome"})
DA_IDS = frozenset({
    "OMIM:193700", "ORPHA:2053", "MedGen:C0265224", "MONDO:0008675",         # Freeman-Sheldon, DA2A
    "OMIM:618436", "MedGen:C5193098", "MONDO:0032751",                       # DA2B3
    "OMIM:601680", "ORPHA:1147", "MedGen:C5193014", "MONDO:0020820",         # DA2B1
    "MedGen:C1834523", "MONDO:0011128",                                      # Sheldon-Hall syndrome
    "OMIM:108120", "ORPHA:1146", "MedGen:C6022280", "MONDO:0007157"})        # DA1A
DA_NAMES = frozenset({
    "freeman-sheldon syndrome", "arthrogryposis, distal, type 2a", "distal arthrogryposis type 2a",
    "sheldon-hall syndrome", "arthrogryposis, distal, type 2b", "distal arthrogryposis type 2b",
    "arthrogryposis, distal, type 2b3", "distal arthrogryposis type 2b3", "distal arthrogryposis type 2b1",
    "arthrogryposis, distal, type 2b1", "arthrogryposis, distal, type 1a", "distal arthrogryposis type 1a"})
DA_GROUP_IDS = frozenset({"ORPHA:97120", "MedGen:C0265213", "MONDO:0019942", "HP:0005684"})   # "Distal arthrogryposis"
DA_GROUP_NAMES = frozenset({"distal arthrogryposis"})
# S5, PIEZO2 entity-level analogue
PIEZO2_RECESSIVE_IDS = frozenset({"OMIM:617146", "MedGen:C4310692", "MONDO:0014941"})
PIEZO2_DOMINANT_IDS = frozenset({
    "OMIM:114300", "MedGen:C0220666", "MONDO:0007252", "ORPHA:376",          # DA3, Gordon syndrome
    "OMIM:108145", "MedGen:C1862472", "MONDO:0007158", "ORPHA:1154",         # DA5
    "OMIM:248700", "MedGen:C0796033", "MONDO:0009564", "ORPHA:2461"})        # Marden-Walker syndrome

SCV_PATHOGENIC = frozenset(s.lower() for s in CV.PATHOGENIC)
SCV_BENIGN = frozenset({"benign", "likely benign", "benign/likely benign"})
ZYGOSITY_ATTRS = ("Homozygote", "SingleHeterozygote", "CompoundHeterozygote", "Hemizygote", "VariantAlleles")
SCOLIOSIS_ROOTS = CV.SCOLIOSIS_ROOTS
CONTRACTURE_ROOTS = CV.CONTRACTURE_ROOTS
FUSION_TERM_ROOTS = ("HP:0002948",)                                          # Vertebral fusion


# ----------------------------------------------------------------------------- identifiers
def norm_xref(db: str | None, ident: str | None, xtype: str | None = None) -> str | None:
    """Normalise a ClinVar cross-reference to 'OMIM:<n>', 'ORPHA:<n>', 'MedGen:<CUI>', 'MONDO:<n>' or 'HP:<n>'."""
    if not db or not ident:
        return None
    db, ident = db.strip(), ident.strip()
    if db == "OMIM":
        if xtype not in (None, "MIM") or not ident.isdigit():
            return None                                      # allelic variants, phenotypic series (PSnnnnnn)
        return f"OMIM:{ident}"
    if db == "Orphanet":
        v = ident.split(":")[-1].upper().replace("ORPHA", "")
        return f"ORPHA:{v}" if v.isdigit() else None
    if db == "MedGen":
        return f"MedGen:{ident}"
    if db == "MONDO":
        v = ident.split(":")[-1]
        return f"MONDO:{v}" if v.isdigit() else None
    if db in ("HP", "Human Phenotype Ontology", "HPO"):
        v = ident.split(":")[-1]
        return f"HP:{v}" if v.isdigit() else None
    return None


def medgen_xref_map(raw: pd.DataFrame) -> dict[str, frozenset[str]]:
    """MedGen CUI -> identifiers ClinVar lists in the same condition group (variant_summary PhenotypeIDS)."""
    out: dict[str, set[str]] = {}
    for s in pd.unique(raw["PhenotypeIDS"]):
        if not isinstance(s, str):
            continue
        for group in re.split(r"[|;]", s):
            ids = set()
            for x in group.split(","):
                x = x.strip()
                if ":" not in x:
                    continue
                db, ident = x.split(":", 1)
                n = norm_xref(db, ident)
                if n:
                    ids.add(n)
            for cui in [i for i in ids if i.startswith("MedGen:")]:
                out.setdefault(cui, set()).update(ids)
    return {k: frozenset(v) for k, v in out.items()}


# ----------------------------------------------------------------------------- fetch (network; not used by run())
def _efetch(ids: list[str], retries: int = 12) -> bytes:
    import requests
    last = "unknown"
    for attempt in range(retries):
        try:
            r = requests.post(EUTILS + "efetch.fcgi", timeout=(30, 300),
                              data={"db": "clinvar", "rettype": "vcv", "is_variationid": "true", "id": ",".join(ids)})
            if F._is_block(None, r):
                F._log_failure(EUTILS + "efetch.fcgi", VCV_NAME, f"blocked by network policy (HTTP {r.status_code})")
                raise F.NetworkBlocked(f"{EUTILS}efetch.fcgi: blocked by network policy")
            if r.status_code == 200 and r.content.rstrip().endswith(b"</ClinVarResult-Set>"):
                return r.content
            last = f"HTTP {r.status_code}, {len(r.content)} bytes"
        except F.NetworkBlocked:
            raise
        except requests.exceptions.RequestException as exc:
            if F._is_block(exc, None):
                F._log_failure(EUTILS + "efetch.fcgi", VCV_NAME, f"blocked by proxy: {exc!r}"[:400])
                raise F.NetworkBlocked(f"{EUTILS}efetch.fcgi: {exc!r}"[:400]) from exc
            last = repr(exc)[:200]
        time.sleep(min(20.0, 1.0 + attempt))
    F._log_failure(EUTILS + "efetch.fcgi", VCV_NAME, last)
    raise F.FetchError(f"{EUTILS}efetch.fcgi: failed after {retries} attempts ({last})")


def build_vcv_cache(variation_ids, batch: int = 50, description: str = "") -> dict:
    """Download one VCV XML record per VariationID and store them as gzipped JSON lines (sorted by VariationID)."""
    ids = sorted({str(int(i)) for i in variation_ids}, key=int)
    parts = EXTERNAL / "clinvar" / "m12_vcv_parts"
    parts.mkdir(parents=True, exist_ok=True)
    records: dict[str, str] = {}
    for k in range(0, len(ids), batch):
        chunk = ids[k:k + batch]
        bp = parts / f"vcv_{k:06d}.json"
        if not bp.exists():
            root = ET.fromstring(_efetch(chunk))
            got = {va.get("VariationID"): ET.tostring(va, encoding="unicode") for va in root.findall("VariationArchive")}
            tmp = bp.with_suffix(".part")
            tmp.write_text(json.dumps({"requested": chunk, "records": got}))
            tmp.replace(bp)
            time.sleep(0.34)
        records.update(json.loads(bp.read_text())["records"])
    missing = [i for i in ids if i not in records]
    out = io.BytesIO()
    with gzip.GzipFile(fileobj=out, mode="wb", mtime=0) as gz:
        for i in sorted(records, key=int):
            gz.write((json.dumps({"variation_id": int(i), "xml": records[i]}, sort_keys=True) + "\n").encode())
    dest = EXTERNAL / VCV_NAME
    dest.write_bytes(out.getvalue())
    meta = {"source": "NCBI E-utilities efetch, db=clinvar, rettype=vcv, is_variationid=true",
            "source_url": EUTILS + "efetch.fcgi", "requested": len(ids), "returned": len(records),
            "not_returned": [int(i) for i in missing], "selection": description,
            "retrieved_utc": datetime.now(timezone.utc).isoformat(timespec="seconds")}
    (EXTERNAL / VCV_META).write_text(json.dumps(meta, indent=2, sort_keys=True))
    F.register_local(dest, VCV_NAME, f"{EUTILS}efetch.fcgi?db=clinvar&rettype=vcv&is_variationid=true "
                                     f"({len(records)} VariationIDs; {description})")
    F.register_local(EXTERNAL / VCV_META, VCV_META, "metadata of the ClinVar VCV extract of step M12")
    for f in parts.iterdir():
        f.unlink()
    parts.rmdir()
    return meta


def load_vcv_cache() -> dict[int, str]:
    out = {}
    with gzip.open(EXTERNAL / VCV_NAME, "rt", encoding="utf-8") as fh:
        for line in fh:
            r = json.loads(line)
            out[int(r["variation_id"])] = r["xml"]
    return out


# ----------------------------------------------------------------------------- parsing
def _text(e) -> str:
    return (e.text or "").strip() if e is not None else ""


def _trait(t) -> dict:
    names = [_text(n) for n in t.findall("Name/ElementValue") if _text(n)]
    ids = sorted({x for x in (norm_xref(r.get("DB"), r.get("ID"), r.get("Type")) for r in t.findall("XRef")) if x})
    raw_x = sorted({f"{r.get('DB')}:{r.get('ID')}" for r in t.findall("XRef")})
    return {"type": t.get("Type", ""), "names": names, "ids": ids, "raw_xrefs": raw_x}


def parse_vcv(xml: str) -> dict:
    """One VCV record -> {'variation_id', 'accession', 'version', ..., 'scvs': [per-submission dict]}."""
    va = ET.fromstring(xml)
    rec = va.find("ClassifiedRecord")
    out = {"variation_id": int(va.get("VariationID")), "accession": va.get("Accession"),
           "version": int(va.get("Version") or 0), "date_last_updated": va.get("DateLastUpdated"),
           "variation_name": va.get("VariationName"), "record_type": va.get("RecordType"),
           "aggregate_classification": "", "aggregate_review_status": "", "scvs": []}
    if rec is None:
        return out
    g = rec.find("Classifications/GermlineClassification")
    if g is not None:
        out["aggregate_classification"] = _text(g.find("Description"))
        out["aggregate_review_status"] = _text(g.find("ReviewStatus"))
    mappings: dict[str, list[dict]] = {}
    for tm in rec.findall("TraitMappingList/TraitMapping"):
        mg = tm.find("MedGen")
        if mg is None or not mg.get("CUI") or mg.get("CUI") == "None":
            continue
        mappings.setdefault(tm.get("ClinicalAssertionID"), []).append(
            {"trait_type": tm.get("TraitType"), "mapping_type": tm.get("MappingType"),
             "mapping_value": tm.get("MappingValue"), "cui": f"MedGen:{mg.get('CUI')}", "name": mg.get("Name", "")})
    for ca in rec.findall("ClinicalAssertionList/ClinicalAssertion"):
        acc = ca.find("ClinVarAccession")
        traits = [_trait(t) for t in ca.findall("TraitSet/Trait")]
        obs = []
        for o in ca.findall("ObservedInList/ObservedIn"):
            attrs = {}
            for a in o.findall("ObservedData/Attribute"):
                if a.get("Type") in ZYGOSITY_ATTRS and (a.get("integerValue") or "").lstrip("-").isdigit():
                    attrs[a.get("Type")] = attrs.get(a.get("Type"), 0) + int(a.get("integerValue"))
            obs.append({"origin": _text(o.find("Sample/Origin")), "affected_status": _text(o.find("Sample/AffectedStatus")),
                        "zygosity": attrs, "findings": [_trait(t) for t in o.findall("TraitSet/Trait")]})
        pmids = sorted({_text(i) for i in ca.iter("ID") if i.get("Source") == "PubMed" and _text(i).isdigit()}, key=int)
        out["scvs"].append({
            "assertion_id": ca.get("ID"), "scv": acc.get("Accession") if acc is not None else "",
            "scv_version": acc.get("Version") if acc is not None else "",
            "submitter": acc.get("SubmitterName", "") if acc is not None else "",
            "record_status": _text(ca.find("RecordStatus")),
            "classification": _text(ca.find("Classification/GermlineClassification")),
            "review_status": _text(ca.find("Classification/ReviewStatus")),
            "mode_of_inheritance": sorted({_text(a) for a in ca.findall("AttributeSet/Attribute")
                                           if a.get("Type") == "ModeOfInheritance" and _text(a)}),
            "traits": traits, "trait_mappings": mappings.get(ca.get("ID"), []), "observations": obs, "pmids": pmids})
    return out


def scv_conditions(scv: dict, xmap: dict[str, frozenset[str]]) -> list[dict]:
    """Disease-type conditions of one SCV: per trait the identifier set (submitted + ClinVar mapping + cross-refs)."""
    conds, used = [], set()
    disease_maps = [m for m in scv["trait_mappings"] if m["trait_type"] != "Finding"]
    for t in scv["traits"]:
        if t["type"] == "Finding":
            continue
        ids = set(t["ids"])
        keys = {n.lower() for n in t["names"]} | {x.split(":", 1)[1].lower() for x in t["raw_xrefs"]}
        mapped_names = []
        for j, m in enumerate(disease_maps):
            if (m["mapping_value"] or "").lower() in keys:
                ids.add(m["cui"])
                used.add(j)
                if m["name"]:
                    mapped_names.append(m["name"])
        for cui in [i for i in ids if i.startswith("MedGen:")]:
            ids |= xmap.get(cui, frozenset())
        # "names" are the submitter's own; "display" falls back to ClinVar's MedGen name (never used for matching)
        conds.append({"names": t["names"], "ids": sorted(ids), "display": (t["names"] or mapped_names)[:1]})
    for j, m in enumerate(disease_maps):                     # mappings that matched no trait still count
        if j not in used:
            ids = {m["cui"]} | set(xmap.get(m["cui"], frozenset()))
            conds.append({"names": [], "ids": sorted(ids), "display": [m["name"]] if m["name"] else []})
    return conds


def condition_in(cond: dict, ids: frozenset[str], names: frozenset[str] = frozenset()) -> bool:
    """Identifier match; the name is used only when the condition has no identifier at all."""
    if cond["ids"]:
        return bool(set(cond["ids"]) & ids)
    return any(n.strip().lower() in names for n in cond["names"])


def scv_counts(scv: dict, rule: str = "pathogenic") -> bool:
    """Does this submission count?  'pathogenic': own P/LP classification; 'any'; 'not_benign'."""
    if scv["record_status"] and scv["record_status"].lower() != "current":
        return False
    c = scv["classification"].strip().lower()
    if rule == "pathogenic":
        return c in SCV_PATHOGENIC
    if rule == "not_benign":
        return c not in SCV_BENIGN
    if rule == "any":
        return True
    raise ValueError(rule)


def two_class_label(flags_a: list[bool], flags_b: list[bool], name_a: str, name_b: str) -> str:
    a, b = any(flags_a), any(flags_b)
    if a and b:
        return "both"
    if a:
        return name_a
    if b:
        return name_b
    return "unlabelled"


def scv_hpo_terms(scv: dict, hpo_names: dict[str, str]) -> set[str]:
    """HPO identifiers on Finding-type traits (observations and the SCV's own trait set) + exact-name matches."""
    terms: set[str] = set()
    finds = [t for t in scv["traits"] if t["type"] == "Finding"]
    for o in scv["observations"]:
        finds += [t for t in o["findings"] if t["type"] == "Finding"]
    for t in finds:
        hp = {i for i in t["ids"] if i.startswith("HP:")}
        terms |= hp
        if not hp:
            for n in t["names"]:
                h = hpo_names.get(n.strip().lower())
                if h:
                    terms.add(h)
    return terms


def phenotype_term_class(term_sets: list[set[str]], scol: set[str], contr: set[str]) -> str:
    """Allele class from the HPO term sets of its counting SCVs (CHANGELOG_m12 1.4, S4)."""
    has_s = any(ts & scol for ts in term_sets)
    has_c = any(ts & contr for ts in term_sets)
    if has_s:
        return "scoliosis_recorded"
    if has_c:
        return "contracture_without_scoliosis"
    return "no_terms"


def hpo_name_index(obo_path) -> dict[str, str]:
    """Lower-case primary term name -> HPO id (non-obsolete terms)."""
    out, cur, name, obs = {}, None, None, False
    with open(obo_path, encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("["):
                if cur and name and not obs:
                    out.setdefault(name.lower(), cur)
                cur, name, obs = None, None, False
            elif line.startswith("id: HP:"):
                cur = line[4:].strip()
            elif line.startswith("name: "):
                name = line[6:].strip()
            elif line.startswith("is_obsolete: true"):
                obs = True
    if cur and name and not obs:
        out.setdefault(name.lower(), cur)
    return out
