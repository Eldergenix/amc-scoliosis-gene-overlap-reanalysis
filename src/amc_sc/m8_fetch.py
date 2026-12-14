"""M8 fetch layer: fetal single-cell atlases at cell-type level (author or portal aggregates only).

Sources
-------
* Cao et al. 2020 (Science 370:eaba7721), GEO GSE156793 supplementary tables S2/S6/S7: author-provided
  aggregates per organ-specific cell type (172 columns), complete files.
* CZ CELLxGENE Discover gene-expression summary API (``/wmg/v2``): per tissue x Cell Ontology term aggregates.
  Only the default query (no secondary filter, ontology roll-up on) is answered by the server (every filtered or
  un-rolled query returned HTTP 500 when probed), so a response covers all 64 human tissues (~0.54 MB per gene).
  Each response is hashed in full and reduced to the tissues ``forelimb`` and ``hindlimb``, which contain
  exactly one dataset (human embryonic limb cell atlas, dataset e595c979-c2de-4dad-8c02-8334a8e56de6).
* Cell Ontology ancestor table (CL release v2024-04-05) extracted from the PyPI wheel cellxgene-ontology-guide 1.2.0.

Nothing here computes a statistic. All files go through the manifest (data/raw/MANIFEST.json) with SHA-256.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import time
from datetime import datetime, timezone
from pathlib import Path

import requests

from . import EXTERNAL
from . import fetch as F

GEO_BASE = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE156nnn/GSE156793/suppl/"
CAO_FILES = {"genes": "GSE156793_S2_Metadata_genes.txt.gz",
             "expression": "GSE156793_S6_gene_expression_celltype.txt.gz",
             "fraction": "GSE156793_S7_gene_fraction_celltype.txt.gz"}

WMG_API = "https://api.cellxgene.cziscience.com/wmg/v2/"
ORGANISM = "NCBITaxon:9606"
LIMB_TISSUES = {"UBERON:0002102": "forelimb", "UBERON:0002103": "hindlimb"}
LIMB_DATASET_ID = "e595c979-c2de-4dad-8c02-8334a8e56de6"
WMG_DIR = "cellxgene"
BATCH = 100
WMG_FILTER = ("JSON response reduced to expression_summary[gene][tissue] and term_id_labels.cell_types[tissue] for "
              "tissue in {UBERON:0002102 forelimb, UBERON:0002103 hindlimb}; snapshot_id kept")
CL_VERSION = "v2024-04-05"
CL_MEMBER = f"cellxgene_ontology_guide/data/CL-ontology-{CL_VERSION}.json.gz"


def cao_paths(download: bool = True) -> dict[str, Path]:
    out = {}
    for key, fname in CAO_FILES.items():
        name = f"cao2020/{fname}"
        out[key] = F.fetch(GEO_BASE + fname, name, timeout=900) if download else EXTERNAL / name
    return out


def _filters_body(tissue: str | None) -> dict:
    return {"filter": {"dataset_ids": [], "development_stage_ontology_term_ids": [], "disease_ontology_term_ids": [],
                       "organism_ontology_term_id": ORGANISM, "self_reported_ethnicity_ontology_term_ids": [],
                       "sex_ontology_term_ids": [], "publication_citations": [],
                       "tissue_ontology_term_ids": [tissue] if tissue else [], "cell_type_ontology_term_ids": []}}


def wmg_metadata() -> dict[str, Path]:
    """Primary dimensions (snapshot id, gene and tissue terms) and, per limb tissue, the filter dimensions
    (datasets and annotated cell types present in that tissue)."""
    out = {"primary": F.fetch(WMG_API + "primary_filter_dimensions", f"{WMG_DIR}/wmg_primary_filter_dimensions.json")}
    for tid, tname in LIMB_TISSUES.items():
        out[tname] = F.fetch(WMG_API + "filters", f"{WMG_DIR}/wmg_filters_{tname}.json", method="POST",
                             data=json.dumps(_filters_body(tid)), headers={"Content-Type": "application/json"})
    return out


def reduce_wmg(payload: dict, tissues=tuple(LIMB_TISSUES)) -> dict:
    """Keep the listed tissues only (pure function; tested on a SYNTHETIC payload)."""
    es = {g: {t: d[t] for t in tissues if t in d} for g, d in payload["expression_summary"].items()}
    labels = {t: v for t, v in payload["term_id_labels"]["cell_types"].items() if t in tissues}
    return {"snapshot_id": payload["snapshot_id"], "expression_summary": es, "cell_type_labels": labels}


def wmg_batch_name(i: int) -> str:
    return f"{WMG_DIR}/wmg_limb/batch_{i:04d}.json.gz"


def wmg_fetch_batch(genes: list[str], i: int, *, retries: int = 6, backoff: float = 3.0, timeout: float = 900.0) -> Path:
    """One default WMG query for ``genes``; the complete body is hashed, the limb tissues are kept."""
    name = wmg_batch_name(i)
    dest = EXTERNAL / name
    dest.parent.mkdir(parents=True, exist_ok=True)
    manifest = F._load_manifest()
    req = {"filter": {"gene_ontology_term_ids": list(genes), "organism_ontology_term_id": ORGANISM}, "is_rollup": True}
    req_sha = hashlib.sha256(json.dumps(req, sort_keys=True).encode()).hexdigest()
    if dest.exists() and name in manifest and manifest[name]["sha256"] == F.sha256_file(dest) \
            and manifest[name].get("request_sha256") == req_sha:
        return dest
    url, last = WMG_API + "query", "unknown"
    for attempt in range(retries):
        try:
            resp = requests.post(url, json=req, timeout=timeout)
            if F._is_block(None, resp):
                F._log_failure(url, name, f"blocked by network policy (HTTP {resp.status_code})")
                raise F.NetworkBlocked(f"{url}: blocked by network policy")
            if resp.status_code != 200:
                last = f"HTTP {resp.status_code}: {resp.text[:200]}"
                time.sleep(backoff * (attempt + 1))
                continue
            body = resp.content
            payload = json.loads(body)
            missing = [g for g in genes if g not in payload["expression_summary"]]
            red = reduce_wmg(payload)
            tmp = dest.with_suffix(".part")
            with open(tmp, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as fh:
                fh.write(json.dumps(red, sort_keys=True, separators=(",", ":")).encode())
            tmp.replace(dest)
            F._record(name, {"url": url, "method": "POST", "request_sha256": req_sha, "n_genes_requested": len(genes),
                             "first_gene": genes[0], "last_gene": genes[-1],
                             "n_genes_absent_from_response": len(missing),
                             "snapshot_id": payload["snapshot_id"], "upstream_bytes": len(body),
                             "upstream_sha256": hashlib.sha256(body).hexdigest(), "filter": WMG_FILTER,
                             "stored_as": "gzip of the reduced JSON", "sha256": F.sha256_file(dest),
                             "bytes": dest.stat().st_size, "http_status": 200,
                             "retrieved_utc": datetime.now(timezone.utc).isoformat()})
            return dest
        except F.NetworkBlocked:
            raise
        except (requests.exceptions.RequestException, ValueError) as exc:
            if isinstance(exc, requests.exceptions.RequestException) and F._is_block(exc, None):
                F._log_failure(url, name, f"blocked by proxy: {exc!r}"[:400])
                raise F.NetworkBlocked(f"{url}: {exc!r}"[:400]) from exc
            last = repr(exc)[:300]
            time.sleep(backoff * (attempt + 1))
    F._log_failure(url, name, last)
    raise F.FetchError(f"{url} batch {i}: failed after {retries} attempts ({last})")


def gene_batches(catalogue_ids: list[str], other_ids: list[str], available: set[str]) -> list[list[str]]:
    """Catalogue genes first (sorted), then the other genes (sorted), in batches of BATCH; only IDs known to the API."""
    cat = sorted(set(catalogue_ids) & available)
    oth = sorted((set(other_ids) & available) - set(cat))
    order = cat + oth
    return [order[k:k + BATCH] for k in range(0, len(order), BATCH)]


def register_cl(wheel: Path) -> Path:
    """Extract the Cell Ontology ancestor table from the downloaded wheel and record it in the manifest."""
    import zipfile
    name = f"{WMG_DIR}/CL-ontology-{CL_VERSION}.json.gz"
    dest = EXTERNAL / name
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_bytes(zipfile.ZipFile(wheel).read(CL_MEMBER))
    F.register_local(dest, name, f"member {CL_MEMBER} of PyPI wheel cellxgene-ontology-guide 1.2.0 "
                                 f"(wheel sha256 {F.sha256_file(wheel)}, {wheel.stat().st_size} bytes; pip download)")
    return dest
