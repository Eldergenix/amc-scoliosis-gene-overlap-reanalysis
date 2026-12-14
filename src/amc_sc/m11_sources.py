"""M11 data sources: physical complexes and interactions, fetal proteome map, AlphaMissense, PDBe-KB interfaces,
Europe PMC documents. Every file goes through the fetch/cache adapter (SHA-256 in data/raw/MANIFEST.json);
parsers return HGNC-keyed tables (joins by UniProt accession, Entrez ID or Ensembl gene ID, never by symbol).
"""
from __future__ import annotations

import contextlib
import gzip
import hashlib
import io
import json
import os
import re

import numpy as np
import pandas as pd

from . import EXTERNAL, RAW
from . import fetch as F
from . import m5_fetch as MF

CORUM_URL = ("https://mips.helmholtz-muenchen.de/fastapi-corum/public/file/download_current_file"
             "?file_id=human&file_format=txt")
CORUM_NAME = "corum/corum_humanComplexes.txt.gz"
COMPLEX_PORTAL_URL = "https://ftp.ebi.ac.uk/pub/databases/intact/complex/current/complextab/9606.tsv"
COMPLEX_PORTAL_NAME = "complexportal/9606.tsv.gz"
BIOPLEX = {"293T": ("https://bioplex.hms.harvard.edu/data/BioPlex_293T_Network_10K_Dec_2019.tsv",
                    "bioplex/BioPlex_293T_Network_10K_Dec_2019.tsv.gz"),
           "HCT116": ("https://bioplex.hms.harvard.edu/data/BioPlex_HCT116_Network_5.5K_Dec_2019.tsv",
                      "bioplex/BioPlex_HCT116_Network_5.5K_Dec_2019.tsv.gz")}
PSICQUIC = "https://www.ebi.ac.uk/Tools/webservices/psicquic/intact/webservices/current/search/query/"
HURI_PMID = "32296183"                      # Luck et al. 2020, Nature 580:402 (IMEx IM-25472)
HURI_PAGE = 3000
HURI_REDUCTION = ("per row the MITAB 2.5 columns 1 (interactor A), 2 (interactor B), 7 (detection method), "
                  "10, 11 (taxa), 12 (interaction type), 14 (interaction identifiers); columns 3-6, 8, 9, 13, 15 "
                  "(aliases, authors, publication, source database, confidence) are dropped")
ATLAS = "https://ftp.ebi.ac.uk/pub/databases/microarray/data/atlas/experiments/E-PROT-1/"
HPM_NAME = "hpm/E-PROT-1.tsv.gz"
HPM_CONFIG_NAME = "hpm/E-PROT-1-configuration.xml.gz"
AFDB_AM = "https://alphafold.ebi.ac.uk/files/AF-{acc}-F1-aa-substitutions.csv"
PROTVAR = "https://www.ebi.ac.uk/ProtVar/api/score/{acc}/{pos}"
PDBE_IFACE = "https://www.ebi.ac.uk/pdbe/graph-api/uniprot/interface_residues/{acc}"
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest"
HUBS = {"MYH3": "P11055", "PIEZO2": "Q9H5I5", "RYR1": "P21817", "FBN2": "P35556", "TNNI2": "P48788"}


@contextlib.contextmanager
def certifi_roots():
    """Verify TLS against the certifi root store for hosts whose chain the sandbox CA bundle does not contain.
    Verification stays ON; only the trust store is switched for the duration of the call."""
    import certifi
    old = os.environ.get("REQUESTS_CA_BUNDLE")
    os.environ["REQUESTS_CA_BUNDLE"] = certifi.where()
    try:
        yield
    finally:
        if old is None:
            os.environ.pop("REQUESTS_CA_BUNDLE", None)
        else:
            os.environ["REQUESTS_CA_BUNDLE"] = old


MANIFEST_ENTRIES = RAW / "MANIFEST_m11_entries.json"


def ensure_manifest_entries() -> int:
    """Register the M11 manifest entries (data/raw/MANIFEST_m11_entries.json, delivered with the track bundle)
    in data/raw/MANIFEST.json when they are missing there and the cached file matches the recorded SHA-256.
    Returns the number of entries added. Nothing is downloaded and no existing entry is changed."""
    if not MANIFEST_ENTRIES.exists():
        return 0
    have = F._load_manifest()
    added = 0
    for name, entry in json.loads(MANIFEST_ENTRIES.read_text()).items():
        path = EXTERNAL / name
        if name not in have and path.exists() and F.sha256_file(path) == entry.get("sha256"):
            F._record(name, entry)
            added += 1
    return added


def read_gz_text(path) -> str:
    with gzip.open(path, "rt", errors="replace") as fh:
        return fh.read()


# ----------------------------------------------------------------------------------------------------------------
# Downloads
# ----------------------------------------------------------------------------------------------------------------
def corum_path():
    if (hit := MF._cached(CORUM_NAME)) is not None:
        return hit
    with certifi_roots():
        return MF.fetch_gz(CORUM_URL, CORUM_NAME, timeout=300)


def complex_portal_path():
    return MF.fetch_gz(COMPLEX_PORTAL_URL, COMPLEX_PORTAL_NAME, timeout=300)


def bioplex_path(cell: str):
    url, name = BIOPLEX[cell]
    return MF.fetch_gz(url, name, timeout=600)


def reduce_mitab(line: str) -> str:
    f = line.rstrip("\n").split("\t")
    return "\t".join([f[0], f[1], f[6], f[9], f[10], f[11], f[13]])


def _huri_page_name(k: int) -> str:
    return f"intact/huri_pubid{HURI_PMID}_tab25_page{k:03d}.reduced.tsv.gz"


def fetch_huri_page(k: int):
    """One PSICQUIC page of the IntAct records of the HuRI publication, reduced to the needed columns.
    The manifest records SHA-256 and size of the complete upstream page."""
    name = _huri_page_name(k)
    if (hit := MF._cached(name)) is not None:
        return hit

    def sink(resp, tmp):
        h, n, rows = hashlib.sha256(), 0, 0
        buf = b""
        with open(tmp, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0, compresslevel=6) as gz:
            for chunk in resp.iter_content(1 << 20):
                h.update(chunk)
                n += len(chunk)
                buf += chunk
                *lines, buf = buf.split(b"\n")
                for ln in lines:
                    if ln.strip():
                        gz.write((reduce_mitab(ln.decode("utf-8", "replace")) + "\n").encode())
                        rows += 1
            if buf.strip():
                gz.write((reduce_mitab(buf.decode("utf-8", "replace")) + "\n").encode())
                rows += 1
        return {"upstream_sha256": h.hexdigest(), "upstream_bytes": n, "rows": rows,
                "stored_as": "gzip of a column-reduced extract", "reduction": HURI_REDUCTION}

    return MF._stream(PSICQUIC + f"pubid:{HURI_PMID}", name, sink, retries=6, backoff=2.0, timeout=600,
                      params={"format": "tab25", "firstResult": k * HURI_PAGE, "maxResults": HURI_PAGE},
                      headers=None)


def huri_count_path():
    return MF.fetch_gz(PSICQUIC + f"pubid:{HURI_PMID}", f"intact/huri_pubid{HURI_PMID}_count.txt.gz",
                       params={"format": "count"})


def huri_pages() -> list:
    n = int(read_gz_text(huri_count_path()).strip())
    return [fetch_huri_page(k) for k in range(int(np.ceil(n / HURI_PAGE)))]


def hpm_paths():
    return (MF.fetch_gz(ATLAS + "E-PROT-1.tsv", HPM_NAME, timeout=600),
            MF.fetch_gz(ATLAS + "E-PROT-1-configuration.xml", HPM_CONFIG_NAME))


def alphamissense_afdb_path(acc: str):
    return MF.fetch_gz(AFDB_AM.format(acc=acc), f"alphamissense/AF-{acc}-F1-aa-substitutions.csv.gz", timeout=300)


def protvar_path(acc: str, pos: int, alt: str):
    """ProtVar scores of one substitution (accession, UniProt position, mutant residue)."""
    return MF.fetch_gz(PROTVAR.format(acc=acc, pos=int(pos)), f"protvar/score_{acc}_{int(pos)}_{alt}.json.gz",
                       params={"mt": alt}, timeout=120)


def pdbe_interface_path(acc: str):
    """PDBe-KB interface residues of one accession; HTTP 404 means 'no data' and is cached as such."""
    name = f"pdbe/interface_residues_{acc}.json.gz"
    if (hit := MF._cached(name)) is not None:
        return hit
    none = EXTERNAL / f"pdbe/interface_residues_{acc}.nodata.json"
    if none.exists() and none.name in {k.split("/")[-1] for k in F._load_manifest()}:
        return none
    try:
        return MF.fetch_gz(PDBE_IFACE.format(acc=acc), name, timeout=300, retries=3)
    except F.FetchError as exc:
        if "HTTP 404" not in str(exc):
            raise
        none.parent.mkdir(parents=True, exist_ok=True)
        none.write_text(json.dumps({"accession": acc, "http_status": 404,
                                    "message": "Requested endpoint does not contain any data"}))
        F.register_local(none, f"pdbe/{none.name}", PDBE_IFACE.format(acc=acc) + " (HTTP 404: no data)")
        return none


def epmc_fulltext_path(pmcid: str):
    return MF.fetch_gz(f"{EPMC}/{pmcid}/fullTextXML", f"literature/{pmcid}.xml.gz", timeout=180)


def epmc_record_path(pmid: str):
    return MF.fetch_gz(f"{EPMC}/search", f"literature/epmc_record_pmid{pmid}.json.gz",
                       params={"query": f"EXT_ID:{pmid} AND SRC:MED", "format": "json", "resultType": "core"},
                       timeout=120)


# ----------------------------------------------------------------------------------------------------------------
# Identifier maps
# ----------------------------------------------------------------------------------------------------------------
def strip_isoform(acc: str) -> str:
    return acc.split("-")[0]


def entrez_to_hgnc(hgnc: pd.DataFrame) -> dict:
    h = hgnc[(hgnc["status"] == "Approved") & hgnc["entrez_id"].notna()]
    return dict(zip(h["entrez_id"].astype(str), h["hgnc_id"]))


def ensembl_to_hgnc(hgnc: pd.DataFrame) -> dict:
    h = hgnc[(hgnc["status"] == "Approved") & hgnc["ensembl_gene_id"].notna()]
    return dict(zip(h["ensembl_gene_id"], h["hgnc_id"]))


# ----------------------------------------------------------------------------------------------------------------
# Parsers
# ----------------------------------------------------------------------------------------------------------------
def parse_corum(text: str, up2hgnc: dict) -> tuple[pd.DataFrame, dict]:
    """Long table (complex_id, complex_name, hgnc_id) of human CORUM complexes."""
    t = pd.read_csv(io.StringIO(text), sep="\t", dtype=str)
    counts = {"complexes_in_file": int(len(t)), "organisms": t["organism"].value_counts().to_dict()}
    t = t[t["organism"] == "Human"]
    rows, unmapped = [], 0
    for cid, name, subs in zip(t["complex_id"], t["complex_name"], t["subunits_uniprot_id"].fillna("")):
        for acc in {strip_isoform(a.strip()) for a in subs.split(";") if a.strip() and a.strip() != "None"}:
            h = up2hgnc.get(acc)
            if h is None:
                unmapped += 1
            else:
                rows.append((f"CORUM:{cid}", name, h))
    long = pd.DataFrame(rows, columns=["complex_id", "complex_name", "hgnc_id"]).drop_duplicates()
    counts.update(human_complexes=int(len(t)), subunit_accessions_unmapped=int(unmapped),
                  complexes_with_mapped_subunit=int(long["complex_id"].nunique()),
                  genes=int(long["hgnc_id"].nunique()))
    return long, counts


_CP_ID = re.compile(r"^([A-Z0-9]+)(?:-\d+|-PRO_\d+)?\(\d+\)$")


def parse_complex_portal(text: str, up2hgnc: dict) -> tuple[pd.DataFrame, dict]:
    """Long table for EBI Complex Portal (expanded participant list; non-protein participants are skipped)."""
    t = pd.read_csv(io.StringIO(text), sep="\t", dtype=str)
    col = [c for c in t.columns if c.lower().startswith("expanded participant list")][0]
    rows, unmapped, nonprot = [], 0, 0
    for cid, name, parts in zip(t.iloc[:, 0], t["Recommended name"], t[col].fillna("")):
        for p in parts.split("|"):
            m = _CP_ID.match(p.strip())
            if not m or not re.fullmatch(r"[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2}",
                                         m.group(1)):
                nonprot += 1
                continue
            h = up2hgnc.get(m.group(1))
            if h is None:
                unmapped += 1
            else:
                rows.append((cid, name, h))
    long = pd.DataFrame(rows, columns=["complex_id", "complex_name", "hgnc_id"]).drop_duplicates()
    return long, {"complexes_in_file": int(len(t)), "participants_not_uniprot_protein": int(nonprot),
                  "participant_accessions_unmapped": int(unmapped),
                  "complexes_with_mapped_subunit": int(long["complex_id"].nunique()),
                  "genes": int(long["hgnc_id"].nunique())}


def _pairs(a: pd.Series, b: pd.Series) -> pd.DataFrame:
    ok = a.notna() & b.notna() & (a != b)
    a, b = a[ok].to_numpy(), b[ok].to_numpy()
    lo, hi = np.where(a < b, a, b), np.where(a < b, b, a)
    return pd.DataFrame({"g1": lo, "g2": hi}).drop_duplicates().reset_index(drop=True)


def parse_bioplex(text: str, e2h: dict, up2hgnc: dict) -> tuple[pd.DataFrame, dict]:
    """Gene pairs of one BioPlex network: Entrez ID first, UniProt accession (isoform suffix removed) as fallback."""
    t = pd.read_csv(io.StringIO(text), sep="\t", dtype=str)
    a = t["GeneA"].map(e2h).fillna(t["UniprotA"].map(strip_isoform).map(up2hgnc))
    b = t["GeneB"].map(e2h).fillna(t["UniprotB"].map(strip_isoform).map(up2hgnc))
    p = _pairs(a, b)
    return p, {"rows": int(len(t)), "rows_unmapped": int((a.isna() | b.isna()).sum()),
               "self_pairs": int((a.notna() & (a == b)).sum()), "gene_pairs": int(len(p))}


def parse_huri(pages: list[str], up2hgnc: dict) -> tuple[pd.DataFrame, dict]:
    """Gene pairs from the reduced MITAB pages (both interactors human UniProt proteins)."""
    t = pd.read_csv(io.StringIO("".join(pages)), sep="\t", header=None, dtype=str,
                    names=["a", "b", "method", "taxa", "taxb", "itype", "iid"])
    n_rows = len(t)
    t = t.drop_duplicates()
    human = t["taxa"].str.contains("taxid:9606(", regex=False) & t["taxb"].str.contains("taxid:9606(", regex=False)
    up = t["a"].str.startswith("uniprotkb:") & t["b"].str.startswith("uniprotkb:")
    s = t[human & up]
    acc = lambda x: x.str.split(":").str[1].map(strip_isoform)
    a, b = acc(s["a"]).map(up2hgnc), acc(s["b"]).map(up2hgnc)
    p = _pairs(a, b)
    return p, {"rows": int(n_rows), "rows_distinct": int(len(t)), "rows_not_human_uniprot_pair": int((~(human & up)).sum()),
               "rows_unmapped": int((a.isna() | b.isna()).sum()), "gene_pairs": int(len(p)),
               "detection_methods": s["method"].value_counts().to_dict()}


def hpm_groups(config_xml: str) -> pd.DataFrame:
    rows = [{"group": gid, "label": lab} for gid, lab in
            re.findall(r'<assay_group id="(g\d+)"[^>]*label="([^"]+)"', config_xml)]
    g = pd.DataFrame(rows)
    g["fetal"] = g["label"].str.contains("fetus|fetal", case=False)
    return g


def parse_hpm(text: str, groups: pd.DataFrame, ens2hgnc: dict) -> tuple[pd.DataFrame, dict]:
    """HGNC x assay-group matrix of the Human Proteome Map as distributed by Expression Atlas (E-PROT-1).
    A gene is 'detected' in a group if its value is > 0; empty cells are 'not detected'."""
    t = pd.read_csv(io.StringIO(text), sep="\t", dtype=str)
    kinds = sorted({c.split(".", 1)[1] for c in t.columns if re.fullmatch(r"g\d+\..+", c)})
    cols = {c: c.split(".")[0] for c in t.columns if re.fullmatch(r"g\d+\.SpectralCount", c)}
    val = t[list(cols)].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    val.columns = [cols[c] for c in val.columns]
    val.insert(0, "hgnc_id", t.iloc[:, 0].map(ens2hgnc))
    n_unmapped = int(val["hgnc_id"].isna().sum())
    val = val.dropna(subset=["hgnc_id"]).groupby("hgnc_id", sort=True).max()
    missing = sorted(set(groups["group"]) - set(val.columns))
    return val, {"rows": int(len(t)), "rows_unmapped_ensembl": n_unmapped, "genes": int(len(val)),
                 "value_kinds": kinds, "groups_in_config_missing_from_table": missing}


def parse_alphamissense_afdb(text: str) -> pd.DataFrame:
    t = pd.read_csv(io.StringIO(text))
    v = t["protein_variant"].str.extract(r"^([A-Z])(\d+)([A-Z])$")
    return pd.DataFrame({"ref": v[0], "position": v[1].astype(int), "alt": v[2],
                         "am_pathogenicity": t["am_pathogenicity"].astype(float), "am_class": t["am_class"]})


def parse_protvar(text: str) -> dict:
    """The AlphaMissense row (type 'AM') of a ProtVar single-substitution response; empty dict if there is none.
    More than one distinct AM row is an error (the query names one mutant residue)."""
    rows = {(r.get("amPathogenicity"), r.get("amClass")) for r in json.loads(text) if r.get("type") == "AM"}
    if len(rows) > 1:
        raise ValueError("ProtVar returned several AlphaMissense rows for one substitution")
    if not rows:
        return {}
    score, cls = next(iter(rows))
    return {"am_pathogenicity": float(score), "am_class": str(cls)}


def parse_pdbe_interfaces(text: str, acc: str) -> pd.DataFrame:
    """Residue-level interface table: position, number of partner entries, PDB entries observing it."""
    j = json.loads(text)
    if acc not in j:
        return pd.DataFrame(columns=["position", "n_partners", "partners"])
    agg: dict[int, set] = {}
    for part in j[acc].get("data", []):
        for res in part.get("residues", []):
            for pos in range(int(res["startIndex"]), int(res["endIndex"]) + 1):
                agg.setdefault(pos, set()).add(str(part.get("accession")))
    return pd.DataFrame([{"position": p, "n_partners": len(s), "partners": ";".join(sorted(s))}
                         for p, s in sorted(agg.items())], columns=["position", "n_partners", "partners"])
