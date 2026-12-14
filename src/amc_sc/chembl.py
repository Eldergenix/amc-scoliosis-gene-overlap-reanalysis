"""ChEMBL web-service retrieval for M5 (mechanisms, targets, molecules, drug warnings), cached via m5_fetch."""
from __future__ import annotations

import gzip
import hashlib
import json

import pandas as pd

from . import EXTERNAL
from .m5_fetch import fetch_gz

API = "https://www.ebi.ac.uk/chembl/api/data"
PAGE = 1000
BATCH = 100
# genes whose drugs are needed besides the AMC genes: the HIF axis of the TNNI2 case (HGNC symbols, mapped by ID)
HIF_AXIS_SYMBOLS = ("EGLN1", "EGLN2", "EGLN3", "HIF1A", "EPAS1", "HIF3A", "VHL")


def _load(path) -> dict:
    with gzip.open(path, "rt") as fh:
        return json.load(fh)


def _paged(resource: str, key: str) -> list[dict]:
    out, off, total = [], 0, None
    while total is None or off < total:
        p = fetch_gz(f"{API}/{resource}.json?limit={PAGE}&offset={off}", f"chembl/{resource}_offset{off:05d}.json.gz")
        d = _load(p)
        total = d["page_meta"]["total_count"]
        out.extend(d[key])
        off += PAGE
    return out


def status() -> dict:
    return _load(fetch_gz(f"{API}/status.json", "chembl/status.json.gz"))


def mechanisms() -> pd.DataFrame:
    return pd.DataFrame(_paged("mechanism", "mechanisms"))


def drug_warnings() -> pd.DataFrame:
    return pd.DataFrame(_paged("drug_warning", "drug_warnings"))


def _batched(resource: str, key: str, field: str, ids: list[str], tag: str) -> list[dict]:
    """Records for a sorted ID list, in batches; cache names carry a hash of the batch so they are stable."""
    ids = sorted(set(ids))
    out = []
    for i in range(0, len(ids), BATCH):
        chunk = ids[i:i + BATCH]
        hsh = hashlib.sha256(",".join(chunk).encode()).hexdigest()[:12]
        url = f"{API}/{resource}.json?limit={BATCH}&{field}__in={','.join(chunk)}"
        d = _load(fetch_gz(url, f"chembl/{resource}_{tag}_{hsh}.json.gz"))
        out.extend(d[key])
    return out


def targets(target_ids: list[str]) -> pd.DataFrame:
    """One row per (target, protein component): target type, organism, UniProt accession."""
    rows = []
    for t in _batched("target", "targets", "target_chembl_id", target_ids, "batch"):
        comps = t.get("target_components") or []
        if not comps:
            rows.append({"target_chembl_id": t["target_chembl_id"], "target_pref_name": t.get("pref_name"),
                         "target_type": t.get("target_type"), "target_organism": t.get("organism"),
                         "accession": None, "component_type": None})
        for c in comps:
            rows.append({"target_chembl_id": t["target_chembl_id"], "target_pref_name": t.get("pref_name"),
                         "target_type": t.get("target_type"), "target_organism": t.get("organism"),
                         "accession": c.get("accession"), "component_type": c.get("component_type")})
    return pd.DataFrame(rows)


def molecules(molecule_ids: list[str]) -> pd.DataFrame:
    rows = []
    for m in _batched("molecule", "molecules", "molecule_chembl_id", molecule_ids, "batch"):
        rows.append({"molecule_chembl_id": m["molecule_chembl_id"], "pref_name": m.get("pref_name"),
                     "molecule_max_phase": m.get("max_phase"), "molecule_type": m.get("molecule_type"),
                     "first_approval": m.get("first_approval"), "withdrawn_flag": m.get("withdrawn_flag"),
                     "black_box_warning": m.get("black_box_warning"),
                     "atc_codes": ";".join(sorted(m.get("atc_classifications") or []))})
    return pd.DataFrame(rows)


def search_molecule(query: str, tag: str) -> list[dict]:
    """Free-text molecule search (used to look up literature-curated compounds); returns id / name / synonyms."""
    d = _load(fetch_gz(f"{API}/molecule/search.json?q={query}&limit=25", f"chembl/molecule_search_{tag}.json.gz"))
    out = []
    for m in d.get("molecules", []):
        syn = sorted({x.get("molecule_synonym", "") for x in (m.get("molecule_synonyms") or [])})
        out.append({"molecule_chembl_id": m["molecule_chembl_id"], "pref_name": m.get("pref_name"), "synonyms": syn})
    return out
