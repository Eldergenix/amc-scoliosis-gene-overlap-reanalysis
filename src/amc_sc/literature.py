"""Evidence retrieval for the M2 regulatory-module wiring.

Each primary paper cited in results/m2/pds_edge_evidence.csv is retrieved from Europe PMC
(metadata + abstract by DOI; open-access full text where Europe PMC has it) through the
fetch/cache adapter, so every citation can be re-verified from data/raw/external/europepmc/.
"""
from __future__ import annotations

import json

from . import EXTERNAL
from . import fetch as F

EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest"

# key -> DOI of every primary paper used as edge evidence
PAPERS = {
    "Gong2015": "10.1016/j.devcel.2015.05.009",
    "Dai2011": "10.1101/gad.2042311",
    "Wilson2003": "10.1074/jbc.C300299200",
    "WilsonRotwein2007": "10.1074/jbc.C600315200",
    "Millay2013": "10.1038/nature12343",
    "Millay2014": "10.1101/gad.247205.114",
    "Gicquel2005": "10.1038/ng1629",
    "Nishitoh1996": "10.1074/jbc.271.35.21345",
    "Seemann2009": "10.1371/journal.pgen.1000747",
    "Gazzerro1998": "10.1172/JCI3459",
    "Yoon2005": "10.1073/pnas.0500031102",
    "Deng1996": "10.1016/S0092-8674(00)81069-7",
    "Akiyama2002": "10.1101/gad.1017802",
    "Zhu2014": "10.1371/journal.pgen.1004589",
    "Gerber1999": "10.1038/9467",
    "Watson2016": "10.1136/jmedgenet-2015-103620",
}


def _safe(doi: str) -> str:
    return doi.replace("/", "_").replace("(", "_").replace(")", "_")


def record(key: str) -> dict:
    """Europe PMC core record (title, journal, year, PMID, PMCID, abstract) for one paper."""
    doi = PAPERS[key]
    p = F.fetch(f"{EPMC}/search", f"europepmc/{_safe(doi)}.json",
                params={"query": f'DOI:"{doi}"', "resultType": "core", "format": "json"})
    res = json.loads(p.read_text())["resultList"]["result"]
    res = [r for r in res if r.get("doi", "").lower() == doi.lower()]
    if len(res) != 1:
        raise F.FetchError(f"Europe PMC returned {len(res)} records for DOI {doi}")
    r = res[0]
    return {"key": key, "doi": doi, "pmid": r.get("pmid"), "pmcid": r.get("pmcid"),
            "title": r.get("title"), "journal": (r.get("journalInfo") or {}).get("journal", {}).get("title"),
            "year": r.get("pubYear"), "first_author": (r.get("authorString") or "").split(",")[0],
            "is_open_access": r.get("isOpenAccess") == "Y", "abstract": r.get("abstractText") or ""}


def fulltext_xml(key: str):
    """Open-access full text (JATS XML) from Europe PMC, or None if the paper is not in the OA subset."""
    r = record(key)
    if not r["pmcid"]:
        return None
    try:
        return F.fetch(f"{EPMC}/{r['pmcid']}/fullTextXML", f"europepmc/{r['pmcid']}_fulltext.xml", retries=2)
    except F.NetworkBlocked:
        raise
    except F.FetchError:
        return None


def all_records() -> dict:
    return {k: record(k) for k in PAPERS}
