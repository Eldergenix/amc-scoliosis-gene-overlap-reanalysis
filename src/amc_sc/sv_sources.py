"""M10 data access: contact domains (Rao et al. 2014, GEO GSE63525), ClinGen dosage sensitivity, ClinVar
copy-number records (bulk table extract and record XML), Ensembl coordinates, Evo-Devo expression and
Europe PMC. Every download goes through the fetch/cache adapters (SHA-256 in data/raw/MANIFEST.json);
with a warm cache nothing here touches the network."""
from __future__ import annotations

import contextlib
import gzip
import io
import json
import os
import re
import xml.etree.ElementTree as ET

import pandas as pd

from . import EXTERNAL
from .fetch import fetch
from .m5_fetch import fetch_filtered, fetch_gz

GEO_RAO = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE63nnn/GSE63525/suppl/"
RAO_FILES = {"GM12878": "GSE63525_GM12878_primary+replicate_Arrowhead_domainlist.txt.gz",
             "HMEC": "GSE63525_HMEC_Arrowhead_domainlist.txt.gz",
             "HUVEC": "GSE63525_HUVEC_Arrowhead_domainlist.txt.gz",
             "IMR90": "GSE63525_IMR90_Arrowhead_domainlist.txt.gz",
             "K562": "GSE63525_K562_Arrowhead_domainlist.txt.gz",
             "KBM7": "GSE63525_KBM7_Arrowhead_domainlist.txt.gz",
             "NHEK": "GSE63525_NHEK_Arrowhead_domainlist.txt.gz"}
PRIMARY_CELL = "IMR90"
CLINGEN = "https://ftp.clinicalgenome.org/"
CLINVAR_SUMMARY = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz"
CLINVAR_EXTRACT = "clinvar/variant_summary.chr5_chrX_ge1kb_extract.tsv.gz"
CLINVAR_FILTER = ("header line, and rows with Chromosome in {5, X} and Stop - Start + 1 >= 1000 "
                  "(all variant types, all assemblies)")
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
ENSEMBL = "https://rest.ensembl.org"
EVODEVO_BASE = "https://ftp.ebi.ac.uk/pub/databases/microarray/data/atlas/experiments/E-MTAB-6814/"
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/"


@contextlib.contextmanager
def certifi_trust():
    """ClinGen's certificate chains to GlobalSign Root R46, which the CA bundle injected into this
    sandbox lacks; the environment's own certifi bundle has it. Verification stays on."""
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


# ----------------------------------------------------------------------------- contact domains
def rao_domains(cell: str) -> pd.DataFrame:
    """Arrowhead contact domains of one cell type (b37 coordinates): chrom, start, end."""
    fn = RAO_FILES[cell]
    p = fetch(GEO_RAO + fn, f"hic/{fn}")          # literal '+': the URL recorded in the manifest (the %2B form got HTTP 403)
    t = pd.read_csv(p, sep="\t", compression="gzip", dtype={"chr1": str, "chr2": str})
    if not (t["chr1"] == t["chr2"]).all() or not (t["x1"] == t["y1"]).all() or not (t["x2"] == t["y2"]).all():
        raise RuntimeError(f"{fn}: not a list of on-diagonal domains")
    out = t[["chr1", "x1", "x2"]].rename(columns={"chr1": "chrom", "x1": "start", "x2": "end"})
    return out.astype({"start": int, "end": int}).drop_duplicates().sort_values(["chrom", "start", "end"]).reset_index(drop=True)


# ----------------------------------------------------------------------------- ClinGen
def clingen_gene_dosage() -> pd.DataFrame:
    with certifi_trust():
        p = fetch_gz(CLINGEN + "ClinGen_gene_curation_list_GRCh37.tsv", "clingen/ClinGen_gene_curation_list_GRCh37.tsv.gz")
    return _clingen_table(p)


def clingen_region_dosage() -> pd.DataFrame:
    with certifi_trust():
        p = fetch_gz(CLINGEN + "ClinGen_region_curation_list_GRCh37.tsv", "clingen/ClinGen_region_curation_list_GRCh37.tsv.gz")
    return _clingen_table(p)


def _clingen_table(p) -> pd.DataFrame:
    with gzip.open(p, "rt") as fh:
        lines = fh.read().splitlines()
    k = next(i for i, ln in enumerate(lines) if ln.startswith("#Gene Symbol") or ln.startswith("#ISCA ID"))
    meta = [ln for ln in lines[:k] if ln.startswith("#")]
    t = pd.read_csv(io.StringIO("\n".join(lines[k:])), sep="\t", dtype=str)
    t.columns = [c.lstrip("#") for c in t.columns]
    t.attrs["file_header"] = meta
    return t


# ----------------------------------------------------------------------------- ClinVar bulk extract
def _clinvar_keep():
    idx = {}

    def keep(line: str) -> bool:
        if line.startswith("#AlleleID"):
            cols = line.lstrip("#").split("\t")
            idx.update({c: i for i, c in enumerate(cols)})
            return True
        f = line.split("\t")
        if f[idx["Chromosome"]] not in ("5", "X"):
            return False
        try:
            return int(f[idx["Stop"]]) - int(f[idx["Start"]]) + 1 >= 1000
        except ValueError:
            return False
    return keep


def clinvar_extract() -> pd.DataFrame:
    p = fetch_filtered(CLINVAR_SUMMARY, CLINVAR_EXTRACT, _clinvar_keep(), CLINVAR_FILTER, upstream_gzip=True,
                       retries=30)
    t = pd.read_csv(p, sep="\t", dtype=str, compression="gzip", keep_default_na=False)
    t.columns = [c.lstrip("#") for c in t.columns]
    for c in ("Start", "Stop"):
        t[c] = t[c].astype(int)
    return t


def clinvar_vcv_xml(variation_ids: list[str]) -> dict[str, ET.Element]:
    """ClinVar record XML (rettype=vcv) per VariationID, one cached file per ID."""
    out = {}
    for vid in variation_ids:
        p = fetch_gz(EUTILS + "efetch.fcgi", f"clinvar/vcv/vcv_{vid}.xml.gz",
                     params={"db": "clinvar", "rettype": "vcv", "is_variationid": "true", "id": vid}, retries=6)
        with gzip.open(p, "rb") as fh:
            out[vid] = ET.parse(fh).getroot()
    return out


# ----------------------------------------------------------------------------- Ensembl
def _ens(path: str, name: str):
    p = fetch(ENSEMBL + path, name, headers={"Content-Type": "application/json"}, retries=5, timeout=60)
    return json.loads(p.read_text())


def ensembl_map(chrom: str, start: int, end: int, src: str, dst: str) -> list[dict]:
    """Assembly mapping segments of chrom:start-end from ``src`` to ``dst`` (same chromosome only)."""
    mp = _ens(f"/map/human/{src}/{chrom}:{start}..{end}:1/{dst}?", f"ensembl/map_chr{chrom}_{start}_{end}_{src}_to_{dst}.json")
    return [m for m in mp["mappings"] if m["mapped"]["seq_region_name"] == chrom]


def ensembl_overlap(chrom: str, start: int, end: int) -> pd.DataFrame:
    """Current Ensembl (GRCh38) genes overlapping chrom:start-end; the endpoint allows <= 5 Mb per call."""
    rows = []
    for a in range(start, end + 1, 4_000_000):
        b = min(a + 4_000_000 - 1, end)
        rows += _ens(f"/overlap/region/human/{chrom}:{a}-{b}?feature=gene", f"ensembl/overlap_grch38_chr{chrom}_{a}_{b}.json")
    cols = ["gene_id", "external_name", "biotype", "start", "end", "strand"]
    if not rows:
        return pd.DataFrame(columns=cols)
    t = pd.DataFrame(rows).drop_duplicates("gene_id")
    if "external_name" not in t:
        t["external_name"] = None
    return t[cols].sort_values(["start", "gene_id"]).reset_index(drop=True)


def ensembl_lookup(gene_id: str) -> dict:
    return _ens(f"/lookup/id/{gene_id}?", f"ensembl/lookup_{gene_id}.json")


# ----------------------------------------------------------------------------- Evo-Devo
def evodevo_tpm(ensembl_ids: set[str], tag: str, filter_description: str) -> pd.DataFrame:
    """Rows of the Evo-Devo TPM table for the requested genes, with the header of the source file."""
    url = EVODEVO_BASE + "E-MTAB-6814-tpms.tsv"
    ph = fetch_gz(url, "evodevo/E-MTAB-6814-tpms_first16kB.tsv.gz",
                  headers={"Range": "bytes=0-16383", "Accept-Encoding": "identity"})
    with gzip.open(ph, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
    p = fetch_filtered(url, f"evodevo/E-MTAB-6814-tpms_{tag}.tsv.gz", lambda ln: ln.split("\t", 1)[0] in ensembl_ids,
                       filter_description, upstream_gzip=False, retries=20)
    if p.stat().st_size <= 30:          # empty gzip: no requested gene has a row
        return pd.DataFrame(columns=header)
    t = pd.read_csv(p, sep="\t", header=None, dtype=str)
    if t.shape[1] != len(header) or header[0] != "GeneID":
        raise RuntimeError("Evo-Devo TPM extract does not match the header of the source file")
    t.columns = header
    return t


# ----------------------------------------------------------------------------- Europe PMC
def epmc_search(query: str, tag: str) -> list[dict]:
    """All hits of a Europe PMC query (resultType=core), paged with cursorMark; one cached file per page."""
    out, cursor, page = [], "*", 0
    while True:
        p = fetch_gz(EPMC + "search", f"europepmc/m10_search_{tag}_p{page:02d}.json.gz",
                     params={"query": query, "format": "json", "pageSize": 100, "resultType": "core",
                             "cursorMark": cursor})
        with gzip.open(p, "rt") as fh:
            js = json.load(fh)
        res = js.get("resultList", {}).get("result", [])
        out += res
        nxt = js.get("nextCursorMark")
        if not res or not nxt or nxt == cursor:
            break
        cursor, page = nxt, page + 1
    return out


def epmc_fulltext(pmcid: str) -> str:
    p = fetch_gz(EPMC + f"{pmcid}/fullTextXML", f"europepmc/m10_{pmcid}_fulltext.xml.gz", retries=3)
    with gzip.open(p, "rt") as fh:
        return fh.read()
