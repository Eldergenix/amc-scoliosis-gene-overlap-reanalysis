"""M30 sources: PUBLIC study metadata of controlled-access cohorts (dbGaP), retrieved through the fetch adapter.

Nothing here touches controlled-access data.  Every file is a public NCBI page or file (E-utilities db=gap, the dbGaP
study directories of ftp.ncbi.nlm.nih.gov served over HTTPS: GapExchange XML, Study Report PDF, release notes PDF,
public variable summaries).  ``fetch_all()`` downloads (cached, SHA-256 in data/raw/MANIFEST.json); the parsers read the
cache only, so the runner works offline.
"""
from __future__ import annotations

import json
import re
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from html import unescape
from pathlib import Path

from . import EXTERNAL, PROCESSED
from . import fetch as F

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
FTP = "https://ftp.ncbi.nlm.nih.gov/dbgap/studies/"
STUDY_PAGE = "https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id="
CACHE = EXTERNAL / "m30"
PROBE_LOG = PROCESSED / "m30_probe_log.jsonl"

NAMED = ["phs001410", "phs001677", "phs000693", "phs000711", "phs003047"]
SEARCH_TERMS = ["scoliosis", "idiopathic scoliosis", "kyphoscoliosis", "arthrogryposis", "distal arthrogryposis",
                "contracture", "contractures", "clubfoot", "talipes", "Mendelian genomics"]
PHENO_VAR_RE = re.compile(r"affect|status|diagnos|scolio|arthrogryp|contract|clubfoot|talipes|case|disease",
                          re.IGNORECASE)


# ------------------------------------------------------------------------------------------------ fetching
def _log(url: str, name: str, ok: bool, note: str = "") -> None:
    PROBE_LOG.parent.mkdir(parents=True, exist_ok=True)
    rec = {"utc": datetime.now(timezone.utc).isoformat(timespec="seconds"), "url": url, "cache_name": name,
           "ok": ok, "note": note}
    with open(PROBE_LOG, "a") as fh:
        fh.write(json.dumps(rec, sort_keys=True) + "\n")


def _get(url: str, name: str, params: dict | None = None) -> Path | None:
    try:
        p = F.fetch(url, name, params=params, retries=3)
        _log(url if not params else url + "?" + "&".join(f"{k}={v}" for k, v in params.items()), name, True)
        return p
    except F.FetchError as exc:
        _log(url, name, False, repr(exc)[:300])
        return None


def _slug(s: str) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "_", s).strip("_")


def _links(path: Path | None) -> list[str]:
    if path is None or not path.exists():
        return []
    return re.findall(r'href="([^"]+)"', path.read_text(errors="replace"))


def version_key(acc: str) -> tuple[int, int]:
    m = re.match(r"phs\d+\.v(\d+)\.p(\d+)", acc)
    if not m:
        raise ValueError(f"not a versioned dbGaP accession: {acc}")
    return int(m.group(1)), int(m.group(2))


def latest_version(phs: str) -> str | None:
    vers = [h.strip("/") for h in _links(CACHE / "dbgap_ftp" / f"{phs}_index.html") if h.startswith(phs + ".v")]
    return max(vers, key=version_key) if vers else None


def fetch_study(phs: str) -> None:
    """Public FTP files of the latest version of one study, plus its E-utilities study record."""
    _get(f"{FTP}{phs}/", f"m30/dbgap_ftp/{phs}_index.html")
    acc = latest_version(phs)
    if acc is None:
        return
    base = f"{FTP}{phs}/{acc}/"
    top = _get(base, f"m30/dbgap_ftp/{acc}_index.html")
    links = _links(top)
    for h in links:
        if h.startswith("GapExchange_") and h.endswith(".xml"):
            _get(base + h, f"m30/dbgap_ftp/{h}")
    for sub in ("manifest/", "release_notes/", "pheno_variable_summaries/"):
        if sub not in links:
            continue
        lp = _get(base + sub, f"m30/dbgap_ftp/{acc}_{sub.strip('/')}_index.html")
        for h in _links(lp):
            want = (sub == "manifest/" and h.startswith("Study_Report") and h.endswith(".pdf")) or \
                   (sub == "release_notes/" and h.endswith(".pdf")) or \
                   (sub == "pheno_variable_summaries/" and h.endswith(".var_report.xml")
                    and ("Subject_Phenotypes" in h or "Sample_Attributes" in h))
            if want:
                _get(base + sub + h, f"m30/dbgap_ftp/{h}")
    esearch(phs)


def esearch(term: str, all_pages: bool = False) -> dict | None:
    """esearch db=gap, 500 ids per page.  With ``all_pages`` every page is fetched (deviation 1 of CHANGELOG_m30.md:
    the design's single page of 500 truncated two terms); page k > 0 is cached as esearch_<term>_p<k>.json."""
    p = _get(EUTILS + "esearch.fcgi", f"m30/eutils/esearch_{_slug(term)}.json",
             params={"db": "gap", "term": term, "retmode": "json", "retmax": "500"})
    if p is None:
        return None
    d = json.loads(p.read_text())
    n = int(d["esearchresult"]["count"])
    if all_pages:
        for k in range(1, (n + 499) // 500):
            q = _get(EUTILS + "esearch.fcgi", f"m30/eutils/esearch_{_slug(term)}_p{k}.json",
                     params={"db": "gap", "term": term, "retmode": "json", "retmax": "500", "retstart": str(500 * k)})
            if q is None:
                return None
    return load_esearch(term)


def esummary(ids: list[str], tag: str) -> dict | None:
    out: dict = {"result": {"uids": []}}
    for i in range(0, len(ids), 150):
        chunk = ids[i:i + 150]
        p = _get(EUTILS + "esummary.fcgi", f"m30/eutils/esummary_{_slug(tag)}_{i:05d}-{i + len(chunk) - 1:05d}.json",
                 params={"db": "gap", "id": ",".join(chunk), "retmode": "json"})
        if p is None:
            return None
        r = json.loads(p.read_text())["result"]
        out["result"]["uids"] += r.get("uids", [])
        out["result"].update({u: r[u] for u in r.get("uids", [])})
    return out


def fetch_all() -> None:
    for phs in NAMED:
        fetch_study(phs)
        d = load_esearch(phs)
        if d:
            esummary(d["esearchresult"]["idlist"], f"named_{phs}")
    for term in SEARCH_TERMS:
        d = esearch(term, all_pages=True)
        if d:
            esummary(d["esearchresult"]["idlist"], f"term_{term}")


# ------------------------------------------------------------------------------------------------ parsing (cache only)
def load_esearch(term: str) -> dict | None:
    """Cached esearch result of a term; ids of all cached pages are concatenated (page order)."""
    p = CACHE / "eutils" / f"esearch_{_slug(term)}.json"
    if not p.exists():
        return None
    d = json.loads(p.read_text())
    k = 1
    while (q := CACHE / "eutils" / f"esearch_{_slug(term)}_p{k}.json").exists():
        d["esearchresult"]["idlist"] += json.loads(q.read_text())["esearchresult"]["idlist"]
        k += 1
    return d


def load_esummary(tag: str) -> dict:
    res: dict = {}
    for p in sorted((CACHE / "eutils").glob(f"esummary_{_slug(tag)}_*.json")):
        r = json.loads(p.read_text())["result"]
        res.update({u: r[u] for u in r.get("uids", [])})
    return res


def study_records(summ: dict) -> list[dict]:
    """Study-level E-utilities records (d_object_type 'study') of an esummary result."""
    out = []
    for uid in sorted(summ):
        r = summ[uid]
        if r.get("d_object_type") != "study":
            continue
        s = r["d_study_results"]
        out.append({"uid": uid, "accession": s.get("d_study_id", ""), "title": s.get("d_study_name", ""),
                    "platforms": "; ".join(f"{x.get('d_genotype_vendor', '')} {x.get('d_genotype_platform', '')}".strip()
                                           for x in s.get("d_study_genotype_platform_list", [])),
                    "molecular_data_types": "; ".join(str(x.get("d_molecular_data_type", x))
                                                      for x in s.get("d_study_molecular_data_type_list", [])),
                    "n_participants_eutils": (s.get("d_num_participants_in_subtree") or "").strip(),
                    "diseases": "; ".join(sorted({x.get("d_disease_name", "") for x in s.get("d_study_disease_list", [])})),
                    "has_sra": s.get("d_study_has_sra", ""), "release_date": (s.get("d_study_release_date") or "").strip(),
                    "study_design": s.get("d_study_design", ""),
                    "parent": "; ".join(str(x) for x in s.get("d_study_ancestor", []))})
    return out


def _strip_html(s: str | None) -> str:
    s = re.sub(r"<[^>]+>", " ", unescape(s or ""))
    return re.sub(r"\s+", " ", s).strip()


def parse_gapexchange(path: Path) -> dict:
    root = ET.fromstring(path.read_text(errors="replace"))
    st = root.find("./Studies/Study")
    cfg = st.find("Configuration")
    pis = [h.findtext("AttName", "").strip() + " (" + h.findtext("Institution", "").strip() + ")"
           for h in cfg.iter("Header") if "principal investigator" in (h.get("title") or "").lower()]
    groups = {g.get("groupNum"): {"group": g.get("groupNum"), "code": g.get("shortName"), "name": g.get("longName"),
                                  "use_limitation": "", "irb_required": ""}
              for g in cfg.iter("ConsentGroup")}
    aa = st.find("AuthorizedAccess")
    if aa is not None:
        for ps in aa.iter("ParticipantSet"):
            g = groups.setdefault(ps.get("groupNum-REF"), {"group": ps.get("groupNum-REF"),
                                                           "code": ps.findtext("ConsentAbbrev"),
                                                           "name": ps.findtext("ConsentName")})
            g["use_limitation"] = re.sub(r"\s+", " ", ps.findtext("UseLimitation", "")).strip()
            g["irb_required"] = ps.findtext("IrbRequired", "")
    dac = aa.findtext("./DacInfo/DacName", "") if aa is not None else ""
    return {"accession": st.get("accession"), "parent_study": st.get("parentStudy"),
            "create_date": st.get("createDate"), "mod_date": st.get("modDate"),
            "title": (cfg.findtext("StudyNameEntrez") or "").strip(),
            "study_types": "; ".join(t.text or "" for t in cfg.iter("StudyType")),
            "description": _strip_html(cfg.findtext("Description")),
            "inclusion": _strip_html(cfg.findtext("StudyInEx")),
            "history": _strip_html(cfg.findtext("StudyHistory")),
            "pis": pis, "dac": dac, "consent_groups": [groups[k] for k in sorted(groups, key=lambda x: int(x))],
            "urls": [u.get("url") for u in cfg.iter("Url")]}


def pdf_text(path: Path) -> str:
    import pypdf
    r = pypdf.PdfReader(str(path))
    return "\n".join((pg.extract_text() or "") for pg in r.pages)


def parse_study_report(path: Path) -> dict:
    """dbGaP study configuration report: total individuals, DAC, participants and full restriction text per consent
    group (c#).  Page headers that interrupt a restriction text are removed."""
    t = pdf_text(path)
    t = re.sub(r"dbGaP Study Configuration Report\n[^\n]*\nThis dbGaP study configuration report was prepared on [^\n]*\n",
               "", t)
    tot = re.search(r"Total individuals\s+(\d+)", t)
    dac = re.search(r"NIH sponsor IC / DAC\s+([^\n]+)", t)
    sets = {}
    for m in re.finditer(r"\((phs\d+\.v\d+\.p\d+)\.c(\d+)\)\s+is\s+collected\s+from\s+(\d+)\s+participants", t):
        sets[m.group(2)] = int(m.group(3))
    restr = {}
    for m in re.finditer(r"Restriction label (.+?) \( Consent code: c(\d+) \)\s*\nFull restriction text\s*(.*?)"
                         r"\nIRB approval required to\s*\nuse the data\s+(\w+)", t, re.S):
        restr[m.group(2)] = {"label": m.group(1).strip(), "text": re.sub(r"\s+", " ", m.group(3)).strip(),
                             "irb_required": m.group(4)}
    return {"total_individuals": int(tot.group(1)) if tot else None, "dac": dac.group(1).strip() if dac else "",
            "participants_by_consent": sets, "restrictions": restr}


SEQ_PATTERNS = {"WGS": r"whole[- ]genome|\bWGS\b|(?:short|long)-read genome|genome (?:and exome )?sequenc", "WES": r"whole[- ]exome|\bexome|\bWES\b|\bWXS\b",
                "SNP array": r"SNP array|genotyping array|\barrays?\b|Affymetrix|Illumina (?:Human|Omni|Infinium)"}


def data_type_evidence(text: str) -> dict:
    out = {}
    for k, pat in SEQ_PATTERNS.items():
        m = re.search(pat, text, re.IGNORECASE)
        if m:
            out[k] = re.sub(r"\s+", " ", text[max(0, m.start() - 120): m.end() + 120]).strip()
    return out


def parse_var_report(path: Path) -> list[dict]:
    """Totals of enumerated phenotype variables (public summary counts) whose name or description matches
    PHENO_VAR_RE.  Only the first ('total') block of each variable is read."""
    root = ET.fromstring(path.read_text(errors="replace"))
    out, seen = [], set()
    for v in root.iter("variable"):
        name = v.get("var_name") or ""
        desc = v.findtext("description", "") or ""
        if name in seen or not PHENO_VAR_RE.search(name + " " + desc):
            continue
        seen.add(name)
        tot = v.find("total")
        enums = [(e.text or "", int(e.get("count", "0"))) for e in (tot.iter("enum") if tot is not None else [])]
        stats = tot.find("stats/stat") if tot is not None else None
        out.append({"variable": name, "description": re.sub(r"\s+", " ", desc).strip()[:200],
                    "n": int(stats.get("n")) if stats is not None and stats.get("n") else None,
                    "counts": "; ".join(f"{a}={b}" for a, b in enums)})
    return out


# ------------------------------------------------------------------------------------------------ policy / route pages
POLICY_PAGES = {
    "dbgap_faq_dar": "https://dbgap.ncbi.nlm.nih.gov/beta/FAQs/data-access-requests/",
    "dbgap_faq_archive_dar": "https://www.ncbi.nlm.nih.gov/books/NBK570242/",
    "nih_tips_dar_pdf": "https://grants.nih.gov/sites/default/files/flmngr/Tips%20for%20Preparing%20a%20Successful%20DAR.pdf",
    "nih_not_od_24_157": "https://grants.nih.gov/grants/guide/notice-files/NOT-OD-24-157.html",
    "nih_duc_agreement": "https://grants.nih.gov/policy-and-compliance/policy-topics/sharing-policies/accessing-data/"
                         "certification-agreement",
    "kidsfirst_dbgap_access": "https://kidsfirstdrc.org/help-center/accessing-controlled-data-via-dbgap/",
    "kidsfirst_security": "https://kidsfirstdrc.org/help-center/security/",
    "anvil_cadr_news": "https://anvilproject.org/news/2025/11/05/anvil-is-a-cadr",
    "anvil_help_gds": "https://help.anvilproject.org/t/using-nih-controlled-access-data-on-anvil-under-the-updated-"
                      "nih-gds-policy/329",
    "nist_sp800_171_r3": "https://csrc.nist.gov/pubs/sp/800/171/r3/final",
    "nih_security_bp_users_pdf": "https://grants.nih.gov/sites/default/files/flmngr/NIH-Security-BPs-for-Users-of-"
                                 "Controlled-Access-Data.pdf",
    "nih_sharing_how_to_request": "https://sharing.nih.gov/accessing-data/accessing-genomic-data/how-to-request-and-"
                                  "access-datasets-from-dbgap",
}


def policy_name(key: str) -> str:
    url = POLICY_PAGES[key]
    ext = ".pdf" if url.lower().endswith(".pdf") else ".html"
    return f"m30/policy/{key}{ext}"


def fetch_policy(keys: list[str] | None = None) -> dict:
    out = {}
    for k in keys or list(POLICY_PAGES):
        out[k] = _get(POLICY_PAGES[k], policy_name(k)) is not None
    return out


def policy_text(key: str) -> str | None:
    p = EXTERNAL / policy_name(key)
    if not p.exists():
        return None
    if p.suffix == ".pdf":
        return pdf_text(p)
    t = re.sub(r"(?is)<(script|style)[^>]*>.*?</\1>", " ", p.read_text(errors="replace"))
    return re.sub(r"\s+", " ", unescape(re.sub(r"<[^>]+>", " ", t))).strip()
