"""Literature-derived allele labels from UniProtKB 'Natural variant' features, with full-text verification (step M12).

UniProt curators annotate a variant as "in <ACRONYM>" from the cited case reports; the acronym is resolved to a MIM
number through the DISEASE comments of the same entry.  Nothing is added by hand or from memory.  For a chosen set
of alleles the cited PubMed IDs are looked up in Europe PMC and, where an open-access full text is retrievable,
the presence of the protein change in the text is recorded.
"""
from __future__ import annotations

import json
import re
from datetime import datetime, timezone

import pandas as pd

from . import EXTERNAL
from . import fetch as F

EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest"
EPMC_INDEX = "europepmc/m12_fulltext_index.json"
AA1TO3 = {"A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln", "E": "Glu", "G": "Gly", "H": "His",
          "I": "Ile", "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe", "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp",
          "Y": "Tyr", "V": "Val"}
VARIANT_COLUMNS = ["gene", "uniprot_acc", "feature_id", "position", "ref", "alt", "description", "acronyms",
                   "omim_ids", "unresolved_tokens", "pmids"]


def disease_map(entry: dict) -> dict[str, str]:
    """Acronym -> 'OMIM:<MIM number>' from the DISEASE comments of a UniProtKB entry."""
    out = {}
    for c in entry.get("comments", []):
        d = c.get("disease") if c.get("commentType") == "DISEASE" else None
        if d and d.get("acronym") and (d.get("diseaseCrossReference") or {}).get("database") == "MIM":
            out[d["acronym"]] = f"OMIM:{d['diseaseCrossReference']['id']}"
    return out


def parse_description(description: str, acronyms) -> tuple[list[str], list[str]]:
    """'in DA2A and DA2B3; dbSNP:rs1' -> (['DA2A', 'DA2B3'], []); tokens that are no acronym are returned second."""
    first = (description or "").split(";")[0].strip()
    if not first.startswith("in "):
        return [], [first] if first else []
    toks = [t.strip() for t in re.split(r",\s*|\s+and\s+", first[3:]) if t.strip()]
    return [t for t in toks if t in acronyms], [t for t in toks if t not in acronyms]


def variants(entry: dict, gene: str, sequence: str) -> pd.DataFrame:
    """Single amino-acid substitutions among the Natural variant features; reference residue checked."""
    acc = entry["primaryAccession"]
    dmap = disease_map(entry)
    rows = []
    for f in entry.get("features", []):
        if f.get("type") != "Natural variant":
            continue
        loc, alt = f.get("location", {}), f.get("alternativeSequence") or {}
        try:
            s, e = int(loc["start"]["value"]), int(loc["end"]["value"])
        except (KeyError, TypeError, ValueError):
            continue
        ref, alts = alt.get("originalSequence", ""), alt.get("alternativeSequences") or []
        if s != e or len(ref) != 1 or len(alts) != 1 or len(alts[0]) != 1 or ref == alts[0]:
            continue
        if ref not in AA1TO3 or alts[0] not in AA1TO3 or s > len(sequence) or sequence[s - 1] != ref:
            continue
        acr, other = parse_description(f.get("description", ""), dmap)
        pm = sorted({ev["id"] for ev in f.get("evidences", []) if ev.get("source") == "PubMed" and ev.get("id")}, key=int)
        rows.append({"gene": gene, "uniprot_acc": acc, "feature_id": f.get("featureId", ""), "position": s, "ref": ref,
                     "alt": alts[0], "description": f.get("description", ""), "acronyms": "|".join(acr),
                     "omim_ids": "|".join(dmap[a] for a in acr), "unresolved_tokens": "|".join(other),
                     "pmids": "|".join(pm)})
    return pd.DataFrame(rows, columns=VARIANT_COLUMNS).sort_values(["position", "alt"]).reset_index(drop=True)


# ----------------------------------------------------------------------------- Europe PMC (network; not used by run())
def build_fulltext_index(pmids) -> dict:
    """Europe PMC record and, where available, open-access full text for each PubMed ID; writes an index file."""
    index = {}
    for pmid in sorted({str(p) for p in pmids}, key=int):
        rec = {"pmid": pmid, "record_file": None, "pmcid": None, "is_open_access": None, "fulltext_file": None,
               "fulltext_status": "not attempted"}
        try:
            p = F.fetch(f"{EPMC}/search", f"europepmc/m12_pmid_{pmid}.json",
                        params={"query": f"EXT_ID:{pmid} AND SRC:MED", "resultType": "core", "format": "json"})
            res = [r for r in json.loads(p.read_text())["resultList"]["result"] if r.get("pmid") == pmid]
            rec["record_file"] = f"europepmc/m12_pmid_{pmid}.json"
            if len(res) == 1:
                r = res[0]
                rec.update({"pmcid": r.get("pmcid"), "is_open_access": r.get("isOpenAccess") == "Y",
                            "title": r.get("title"), "year": r.get("pubYear"), "doi": r.get("doi"),
                            "first_author": (r.get("authorString") or "").split(",")[0]})
                if rec["pmcid"]:
                    try:
                        F.fetch(f"{EPMC}/{rec['pmcid']}/fullTextXML", f"europepmc/{rec['pmcid']}_fulltext.xml", retries=2)
                        rec["fulltext_file"] = f"europepmc/{rec['pmcid']}_fulltext.xml"
                        rec["fulltext_status"] = "retrieved"
                    except F.NetworkBlocked:
                        raise
                    except F.FetchError as exc:
                        rec["fulltext_status"] = f"not retrievable ({str(exc)[-60:]})"
                else:
                    rec["fulltext_status"] = "no PMC full text"
            else:
                rec["fulltext_status"] = f"Europe PMC returned {len(res)} records"
        except F.NetworkBlocked:
            raise
        except F.FetchError as exc:
            rec["fulltext_status"] = f"record not retrievable ({str(exc)[-60:]})"
        index[pmid] = rec
    dest = EXTERNAL / EPMC_INDEX
    dest.write_text(json.dumps({"retrieved_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
                                "records": index}, indent=2, sort_keys=True))
    F.register_local(dest, EPMC_INDEX, f"index of Europe PMC lookups ({EPMC}) for {len(index)} PubMed IDs, step M12")
    return index


def load_fulltext_index() -> dict:
    return json.loads((EXTERNAL / EPMC_INDEX).read_text())["records"]


def xml_text(xml: str) -> tuple[str, str]:
    """Tag-stripped text twice: tags replaced by a space, and tags removed (inline formatting inside a token)."""
    return re.sub(r"<[^>]+>", " ", xml), re.sub(r"<[^>]+>", "", xml)


def change_in_text(ref: str, pos: int, alt: str, texts: tuple[str, str]) -> bool:
    """Is the substitution printed in the text, in three-letter (Thr178Ile) or one-letter (T178I) notation?"""
    three = re.compile(rf"(?<![A-Za-z]){AA1TO3[ref]}\s?{pos}\s?{AA1TO3[alt]}(?![a-z])")
    one = re.compile(rf"(?<![A-Za-z0-9]){ref}{pos}{alt}(?![A-Za-z0-9])")
    return any(three.search(t) or one.search(t) for t in texts)
