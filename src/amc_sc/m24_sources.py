"""Readers for the public files used by M24 (GEO records, series matrices, platform tables, xlsx, ID maps).

All files live under data/raw/external/ and were downloaded through ``amc_sc.fetch`` (SHA-256 in MANIFEST.json).
Nothing here touches the network.
"""
from __future__ import annotations

import glob
import gzip
import hashlib
import json
import re
import tarfile
import zipfile
from functools import lru_cache
from pathlib import Path
from xml.etree import ElementTree as ET

import numpy as np
import pandas as pd

from . import EXTERNAL

M24 = EXTERNAL / "m24"
GEO = M24 / "geo"
HGNC_FILE = EXTERNAL / "hgnc" / "hgnc_complete_set.txt"
HOMOLOGY_FILE = EXTERNAL / "mgi" / "HGNC_AllianceHomology.rpt"
_NS = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}


# --------------------------------------------------------------------------------------------- GEO text records
def parse_soft(text: str) -> list[dict]:
    """Entities of a GEO SOFT text record: [{'_entity', '_id', key: [values...]}]."""
    ents: list[dict] = []
    cur = None
    for ln in text.splitlines():
        if ln.startswith("^"):
            cur = {"_entity": ln[1:].split(" = ")[0].strip(), "_id": ln.split(" = ")[-1].strip()}
            ents.append(cur)
        elif ln.startswith("!") and " = " in ln and cur is not None:
            k, v = ln[1:].split(" = ", 1)
            cur.setdefault(k.strip(), []).append(v.strip())
    return ents


def geo_series(acc: str) -> tuple[dict, list[dict]]:
    """(series record, sample records) from the cached GEO text records."""
    s = parse_soft((M24 / "geo_meta" / f"{acc}_self.txt").read_text(encoding="utf8", errors="replace"))[0]
    g = parse_soft((M24 / "geo_meta" / f"{acc}_gsm.txt").read_text(encoding="utf8", errors="replace"))
    return s, [e for e in g if e["_entity"] == "SAMPLE"]


def series_matrix(path: Path) -> pd.DataFrame:
    """Data table of a GEO series matrix file (index = ID_REF as str, columns = GSM)."""
    rows, header = [], None
    with gzip.open(path, "rt", errors="replace") as fh:
        for ln in fh:
            if ln.startswith("!series_matrix_table_begin"):
                header = next(fh).rstrip("\n").replace('"', "").split("\t")
                break
        for ln in fh:
            if ln.startswith("!series_matrix_table_end"):
                break
            rows.append(ln.rstrip("\n").replace('"', "").split("\t"))
    df = pd.DataFrame(rows, columns=header).set_index("ID_REF")
    return df.apply(pd.to_numeric, errors="coerce")


def platform_table(gpl: str, columns: list[str]) -> pd.DataFrame:
    """Selected columns of a cached GEO platform table (all values str)."""
    with gzip.open(M24 / "geo_platform" / f"{gpl}_full.txt.gz", "rt", errors="replace") as fh:
        for ln in fh:
            if ln.startswith("!platform_table_begin"):
                break
        header = next(fh).rstrip("\n").split("\t")
        idx = [header.index(c) for c in columns]
        rows = []
        for ln in fh:
            if ln.startswith("!platform_table_end"):
                break
            parts = ln.rstrip("\n").split("\t")
            rows.append([parts[i] if i < len(parts) else "" for i in idx])
    return pd.DataFrame(rows, columns=columns)


def entrez_from_gene_assignment(field: str) -> str | None:
    """Single Entrez ID from an Affymetrix ``gene_assignment`` field; None if absent or several genes."""
    if not field or field.strip() == "---":
        return None
    ids = set()
    for item in field.split(" /// "):
        parts = [p.strip() for p in item.split(" // ")]
        if len(parts) >= 5 and parts[4].isdigit():
            ids.add(parts[4])
    return ids.pop() if len(ids) == 1 else None


# ------------------------------------------------------------------------------------------------------- xlsx
def _col_index(ref: str) -> int:
    n = 0
    for ch in ref:
        if ch.isalpha():
            n = n * 26 + (ord(ch.upper()) - 64)
    return n - 1


def xlsx_sheets(path: Path) -> list[str]:
    with zipfile.ZipFile(path) as z:
        root = ET.fromstring(z.read("xl/workbook.xml"))
    return [s.get("name") for s in root.find("m:sheets", _NS)]


def read_xlsx(path: Path, sheet: int = 0, max_rows: int | None = None) -> list[list]:
    """Minimal reader of one worksheet of an .xlsx file (standard library only): list of rows of str / None.

    Handles shared strings, inline strings and plain values; no dates, formulas are read as their cached value.
    """
    with zipfile.ZipFile(path) as z:
        names = z.namelist()
        shared: list[str] = []
        if "xl/sharedStrings.xml" in names:
            for _, el in ET.iterparse(z.open("xl/sharedStrings.xml")):
                if el.tag == f"{{{_NS['m']}}}si":
                    shared.append("".join(t.text or "" for t in el.iter(f"{{{_NS['m']}}}t")))
                    el.clear()
        sheets = sorted((n for n in names if re.fullmatch(r"xl/worksheets/sheet\d+\.xml", n)),
                        key=lambda s: int(re.search(r"(\d+)\.xml", s).group(1)))
        rows: list[list] = []
        tag_row, tag_c = f"{{{_NS['m']}}}row", f"{{{_NS['m']}}}c"
        tag_v, tag_t = f"{{{_NS['m']}}}v", f"{{{_NS['m']}}}t"
        for _, el in ET.iterparse(z.open(sheets[sheet])):
            if el.tag != tag_row:
                continue
            row: list = []
            for c in el.iter(tag_c):
                i = _col_index(c.get("r", "")) if c.get("r") else len(row)
                while len(row) <= i:
                    row.append(None)
                typ = c.get("t")
                v = c.find(tag_v)
                if typ == "s" and v is not None:
                    row[i] = shared[int(v.text)]
                elif typ == "inlineStr":
                    row[i] = "".join(t.text or "" for t in c.iter(tag_t))
                elif v is not None:
                    row[i] = v.text
            rows.append(row)
            el.clear()
            if max_rows is not None and len(rows) >= max_rows:
                break
    return rows


def xlsx_frame(path: Path, sheet: int = 0) -> pd.DataFrame:
    rows = read_xlsx(path, sheet)
    width = max(len(r) for r in rows)
    rows = [r + [None] * (width - len(r)) for r in rows]
    return pd.DataFrame(rows[1:], columns=[str(c) for c in rows[0]])


# ---------------------------------------------------------------------------------------------------- ID maps
@lru_cache(maxsize=1)
def hgnc_table() -> pd.DataFrame:
    df = pd.read_csv(HGNC_FILE, sep="\t", dtype=str, low_memory=False,
                     usecols=["hgnc_id", "symbol", "status", "entrez_id", "ensembl_gene_id"])
    return df[df["status"] == "Approved"].reset_index(drop=True)


def human_map(kind: str) -> dict[str, str]:
    """Map human Entrez ID ('entrez'), Ensembl gene ID ('ensembl') or approved symbol ('symbol') to HGNC ID.

    Keys that point to more than one HGNC ID are dropped.
    """
    col = {"entrez": "entrez_id", "ensembl": "ensembl_gene_id", "symbol": "symbol"}[kind]
    df = hgnc_table()[[col, "hgnc_id"]].dropna().drop_duplicates()
    df = df[~df[col].duplicated(keep=False)]
    return dict(zip(df[col], df["hgnc_id"]))


@lru_cache(maxsize=1)
def _homology() -> pd.DataFrame:
    df = pd.read_csv(HOMOLOGY_FILE, sep="\t", dtype=str, index_col=False)
    df = df.rename(columns={"MGI Accession ID": "mgi_id", "Marker Symbol": "mouse_symbol",
                            "EntrezGene ID": "mouse_entrez", "Ensembl Gene ID": "mouse_ensembl",
                            "HGNC ID": "hgnc_id"})[["mgi_id", "mouse_symbol", "mouse_entrez", "mouse_ensembl",
                                                    "hgnc_id"]]
    df = df.dropna(subset=["hgnc_id"])
    df["hgnc_id"] = df["hgnc_id"].str.split("|")
    df = df.explode("hgnc_id")
    df["hgnc_id"] = df["hgnc_id"].str.strip()
    df = df[df["hgnc_id"].str.fullmatch(r"HGNC:\d+")].drop_duplicates(["mgi_id", "hgnc_id"])
    one_h = ~df["mgi_id"].duplicated(keep=False)           # mouse gene with exactly one human gene
    one_m = ~df["hgnc_id"].duplicated(keep=False)          # human gene with exactly one mouse gene
    return df[one_h & one_m].reset_index(drop=True)


def mouse_map(kind: str) -> dict[str, str]:
    """One-to-one mouse -> human HGNC map keyed by mouse 'entrez', 'ensembl', 'mgi' or 'symbol' (MGI symbol)."""
    col = {"entrez": "mouse_entrez", "ensembl": "mouse_ensembl", "mgi": "mgi_id", "symbol": "mouse_symbol"}[kind]
    df = _homology()[[col, "hgnc_id"]].dropna()
    df = df[~df[col].duplicated(keep=False)]
    return dict(zip(df[col], df["hgnc_id"]))


def tar_members(path: Path) -> dict[str, bytes]:
    with tarfile.open(path) as tf:
        return {m.name: tf.extractfile(m).read() for m in tf.getmembers() if m.isfile()}


# ------------------------------------------------------------------------------------------ drugs and L1000
LINCS = M24 / "lincs"
LINCS_EXTRACT = LINCS / "GSE70138_level5_landmark_trt_cp_float16.npz"
LINCS_UPSTREAM = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE70nnn/GSE70138/suppl/"
                  "GSE70138_Broad_LINCS_Level5_COMPZ_n118050x12328_2017-03-06.gctx.gz")


def chembl_inchikeys() -> dict[str, str]:
    """ChEMBL ID -> standard InChIKey from the molecule records cached by M5 (molecules without a structure omitted)."""
    out: dict[str, str] = {}
    for f in sorted(glob.glob(str(EXTERNAL / "chembl" / "molecule_batch_*.json.gz"))):
        for m in json.load(gzip.open(f))["molecules"]:
            key = (m.get("molecule_structures") or {}).get("standard_inchi_key")
            if key:
                out[m["molecule_chembl_id"]] = key
    return out


def lincs_table(kind: str) -> pd.DataFrame:
    """GSE70138 metadata table: 'sig_info', 'pert_info', 'gene_info', 'sig_metrics' or 'cell_info'."""
    hit = sorted(LINCS.glob(f"GSE70138_Broad_LINCS_{kind}_*.txt.gz"))
    return pd.read_csv(hit[0], sep="\t", dtype=str)


def publisher_sha512(filename: str) -> str:
    for ln in gzip.open(LINCS / "GSE70138_SHA512SUMS.txt.gz", "rt"):
        digest, name = ln.split()
        if name == filename:
            return digest
    raise KeyError(filename)


def build_lincs_extract(gctx_gz: Path, scratch_gctx: Path) -> dict:
    """One-off: hash and decompress the upstream level-5 file, keep landmark genes x trt_cp signatures (float16).

    Needs h5py (not needed by the runner).  Returns the manifest fields for the extract; the caller records them.
    The matrix of a GCTX file is stored as signatures x genes under /0/DATA/0/matrix.
    """
    import h5py
    sha256, sha512, n = hashlib.sha256(), hashlib.sha512(), 0
    with open(gctx_gz, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 22), b""):
            sha256.update(block)
            sha512.update(block)
            n += len(block)
    expected = publisher_sha512(LINCS_UPSTREAM.rsplit("/", 1)[1])
    if sha512.hexdigest() != expected:
        raise ValueError("SHA-512 of the downloaded level-5 file differs from the publisher's checksum")
    with gzip.open(gctx_gz, "rb") as fi, open(scratch_gctx, "wb") as fo:
        for block in iter(lambda: fi.read(1 << 22), b""):
            fo.write(block)
    gene = lincs_table("gene_info")
    lm = set(gene.loc[gene["pr_is_lm"] == "1", "pr_gene_id"])
    sig = lincs_table("sig_info")
    cp = set(sig.loc[sig["pert_type"] == "trt_cp", "sig_id"])
    with h5py.File(scratch_gctx, "r") as h5:
        rid = np.array([x.decode() for x in h5["0/META/ROW/id"][:]])
        cid = np.array([x.decode() for x in h5["0/META/COL/id"][:]])
        mat = h5["0/DATA/0/matrix"]
        assert mat.shape == (cid.size, rid.size), mat.shape
        gsel = np.flatnonzero(np.isin(rid, list(lm)))
        ssel = np.flatnonzero(np.isin(cid, list(cp)))
        out = np.empty((ssel.size, gsel.size), np.float16)
        clipped = 0
        for a in range(0, ssel.size, 4000):
            rows = ssel[a:a + 4000]
            blockv = mat[rows[0]:rows[-1] + 1][rows - rows[0]][:, gsel]
            clipped += int((np.abs(blockv) > 60000).sum())
            out[a:a + 4000] = blockv.astype(np.float16)
    LINCS_EXTRACT.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(LINCS_EXTRACT, z=out, sig_id=cid[ssel], gene_id=rid[gsel])
    return {"url": LINCS_UPSTREAM, "upstream_sha256": sha256.hexdigest(), "upstream_sha512": sha512.hexdigest(),
            "upstream_sha512_verified_against_publisher": True, "upstream_bytes": n,
            "filter": "rows = 978 landmark genes (pr_is_lm == 1), columns = signatures with pert_type == trt_cp; "
                      "values stored as float16",
            "n_signatures": int(ssel.size), "n_genes": int(gsel.size), "n_values_beyond_float16": clipped}


def load_lincs_extract() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """(z float16 signatures x landmark genes, sig_id, Entrez gene_id) of the cached extract."""
    with np.load(LINCS_EXTRACT, allow_pickle=False) as f:
        return f["z"], f["sig_id"].astype(str), f["gene_id"].astype(str)


# ------------------------------------------------------------------------- Enrichr LINCS consensus gene sets (S7)
ENRICHR_LIB = M24 / "enrichr" / "LINCS_L1000_Chem_Pert_Consensus_Sigs.gmt"


def enrichr_consensus() -> dict[str, dict[str, set[str]]]:
    """Compound name -> {'up': HGNC IDs, 'down': HGNC IDs} from the Enrichr library (gene symbols -> HGNC).

    The library carries gene symbols only; symbols that are not approved HGNC symbols are dropped.
    """
    s2h = human_map("symbol")
    out: dict[str, dict[str, set[str]]] = {}
    for ln in ENRICHR_LIB.read_text().split("\n"):
        parts = ln.rstrip("\r").split("\t")
        if len(parts) < 3 or not parts[0].strip():
            continue
        term = parts[0].strip()
        if term.endswith(" Up"):
            name, direction = term[:-3], "up"
        elif term.endswith(" Down"):
            name, direction = term[:-5], "down"
        else:
            continue
        genes = {s2h[g] for g in (x.strip() for x in parts[2:]) if g in s2h}
        out.setdefault(name, {"up": set(), "down": set()})[direction] |= genes
    return out


def chembl_names() -> dict[str, set[str]]:
    """ChEMBL ID -> lower-case preferred name and synonyms (molecule records cached by M5)."""
    out: dict[str, set[str]] = {}
    for f in sorted(glob.glob(str(EXTERNAL / "chembl" / "molecule_batch_*.json.gz"))):
        for m in json.load(gzip.open(f))["molecules"]:
            names = {m["pref_name"]} if m.get("pref_name") else set()
            for syn in m.get("molecule_synonyms") or []:
                for key in ("molecule_synonym", "synonyms"):
                    if syn.get(key):
                        names.add(syn[key])
            out[m["molecule_chembl_id"]] = {n.strip().lower() for n in names if n and n.strip()}
    return out
