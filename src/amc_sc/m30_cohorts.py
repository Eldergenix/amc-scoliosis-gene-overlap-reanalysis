"""M30 cohort screening and the verified cohort table (public metadata only; reads the cache of m30_sources).

Rules: CHANGELOG_m30.md sections 0.2, 0.3 and 1.  Every field carries the URL of the official file it came from.
"""
from __future__ import annotations

import re

import pandas as pd

from . import m30_sources as MS

PHENO_RE = re.compile(r"scolio|kyphoscolio|arthrogryp|contracture|clubfoot|talipes|pterygium|Freeman.?Sheldon|"
                      r"Sheldon.?Hall", re.IGNORECASE)
SEQUENCER_RE = re.compile(r"HiSeq|NovaSeq|NextSeq|Genome Analyzer|Complete Genomics|BGISEQ|DNBSEQ", re.IGNORECASE)
EXOME_KIT_RE = re.compile(r"Exome|All Exon|VCRome", re.IGNORECASE)
EXOME_KIT_EXCLUDE_RE = re.compile(r"BeadChip|Chip|Custom", re.IGNORECASE)
NAMED_CENTRES = {"phs000693", "phs000711", "phs003047"}


def is_sequencing(platforms: str, molecular_types: str) -> bool:
    """Sequencing criterion of section 1."""
    if re.search(r"\bWXS\b|\bWGS\b", molecular_types or ""):
        return True
    for p in [x.strip() for x in (platforms or "").split(";") if x.strip()]:
        if SEQUENCER_RE.search(p):
            return True
        if EXOME_KIT_RE.search(p) and not EXOME_KIT_EXCLUDE_RE.search(p):
            return True
    return False


def phenotype_match(title: str, diseases: str) -> str:
    """Matched phenotype terms (title or E-utilities disease list), '' if none."""
    hits = sorted({m.group(0).lower() for m in PHENO_RE.finditer(f"{title} ; {diseases}")})
    return "; ".join(hits)


def search_hits() -> pd.DataFrame:
    """One row per study (phs) among the study-level records of all cached search terms; the record with the highest
    version is kept; matching terms are collected."""
    rows = []
    for term in MS.SEARCH_TERMS:
        e = MS.load_esearch(term)
        summ = MS.load_esummary(f"term_{term}")
        for r in MS.study_records(summ):
            rows.append({**r, "phs": r["accession"].split(".")[0], "term": term,
                         "term_hit_count": int(e["esearchresult"]["count"]) if e else None})
    df = pd.DataFrame(rows)
    terms = df.groupby("phs")["term"].apply(lambda s: "; ".join(sorted(set(s))))
    df["vkey"] = df["accession"].map(MS.version_key)
    best = df.sort_values(["phs", "vkey"]).groupby("phs").tail(1).set_index("phs")
    best["search_terms"] = terms
    return best.drop(columns=["term", "vkey", "term_hit_count"]).reset_index().sort_values("phs").reset_index(drop=True)


def screen(hits: pd.DataFrame) -> pd.DataFrame:
    out = hits.copy()
    out["phenotype_match"] = [phenotype_match(t, d) for t, d in zip(out["title"], out["diseases"])]
    out["sequencing"] = [is_sequencing(p, m) for p, m in zip(out["platforms"], out["molecular_data_types"])]
    named = out["phs"].isin(MS.NAMED)
    out["candidate_status"] = ["named in task" if n else "found by search" for n in named]
    inc, why = [], []
    for _, r in out.iterrows():
        if r["phs"] in MS.NAMED:
            inc.append(True); why.append("named in task")
        elif r["phenotype_match"] and r["sequencing"]:
            inc.append(True); why.append("phenotype term in title/disease list and exome/genome sequencing")
        elif r["phenotype_match"]:
            inc.append(False); why.append("phenotype term matches but no exome/genome sequencing in the record")
        elif r["sequencing"]:
            inc.append(False); why.append("sequencing but no phenotype term in title/disease list "
                                          "(term matched only variables/documents)")
        else:
            inc.append(False); why.append("neither criterion")
    out["included"] = inc
    out["reason"] = why
    out["eutils_url"] = [f"{MS.EUTILS}esummary.fcgi?db=gap&id={u}" for u in out["uid"]]
    return out


# ------------------------------------------------------------------------------------------------ consent fit (0.3)
# Coverage of DS-<disease> groups, fixed in CHANGELOG_m30.md section 2 (deviation 2) before cohorts.csv was written.
# Values: (covers scoliosis, covers arthrogryposis/contractures); None = uncertain, the DAC decides.
DISEASE_COVERAGE = {
    "musculoskeletal diseases": (True, True),          # MeSH: Scoliosis and Arthrogryposis lie under Musculoskeletal Diseases
    "inherited musculoskeletal disorders": (True, True),  # restriction text names scoliosis and spine, muscle, connective tissue
    "scoliosis, idiopathic": (True, False),
    "neuromuscular disease": (None, None),            # AMC is often neuromuscular; not stated in the restriction text
}
AIM_NAMES = {"aim1": "replication of M26 burden statistic", "aim2": "intersection vs AMC-only genes",
             "aim3": "allelic series within hub genes"}


def parse_consent_name(name: str, code: str) -> tuple[str, str, list[str]]:
    """(base, disease, modifiers) from the long consent name, e.g. 'Disease-Specific (Musculoskeletal Diseases, IRB)'
    -> ('DS', 'Musculoskeletal Diseases', ['IRB'])."""
    name = name or ""
    m = re.match(r"\s*([^()]+?)\s*(?:\((.*)\))?\s*$", name)
    head, inner = (m.group(1), m.group(2) or "") if m else (name, "")
    if head.lower().startswith("disease-specific"):
        for known in sorted(DISEASE_COVERAGE, key=len, reverse=True):   # disease names may contain a comma
            if inner.lower().startswith(known):
                rest = inner[len(known):]
                return "DS", inner[:len(known)], [x.strip() for x in rest.split(",") if x.strip()]
        parts = [x.strip() for x in inner.split(",") if x.strip()]
        return "DS", (parts[0] if parts else ""), parts[1:]
    parts = [x.strip() for x in inner.split(",") if x.strip()]
    base = {"general research use": "GRU", "health/medical/biomedical": "HMB"}.get(head.strip().lower(), code or head)
    if (code or "").upper() == "NRUP" or head.lower().startswith("subjects did not participate"):
        base = "NRUP"
    return base, "", parts


def consent_fit(name: str, code: str) -> dict:
    base, disease, mods = parse_consent_name(name, code)
    cond = ", ".join(mods)
    if base == "NRUP":
        return {a: "not available" for a in AIM_NAMES} | {"conditions": "", "base": base, "disease": ""}
    if base in ("GRU", "HMB"):
        val = {a: "fits" for a in AIM_NAMES}
    elif base == "DS":
        cov = DISEASE_COVERAGE.get(disease.lower())
        if cov is None:
            val = {a: "does not fit" for a in AIM_NAMES}
        else:
            sc, ar = cov
            f13 = "fits" if sc else ("uncertain (DAC decides)" if sc is None else "does not fit")
            f3 = "fits" if (sc or ar) else ("uncertain (DAC decides)" if (sc is None or ar is None) else "does not fit")
            val = {"aim1": f13, "aim2": f13, "aim3": f3}
    else:
        val = {a: "not determinable" for a in AIM_NAMES}
    if cond:
        val = {a: (v + f" [conditions: {cond}]" if v.startswith(("fits", "uncertain")) else v) for a, v in val.items()}
    return val | {"conditions": cond, "base": base, "disease": disease}


# ------------------------------------------------------------------------------------------------ cohort table
def _ftp_url(acc: str, name: str, sub: str = "") -> str:
    return f"{MS.FTP}{acc.split('.')[0]}/{acc}/{sub}{name}"


ROUTE_PATTERNS = [
    (r"anvilproject\.org", "dbGaP data access request; individual-level data on AnVIL"),
    (r"kidsfirstdrc\.org|Kids First Data Resource", "dbGaP data access request; sequence data through the Kids First "
                                                    "Data Resource Portal (analysis on CAVATICA)"),
    (r"dbGaP\s+Authorized\s+Access", "dbGaP data access request; download through dbGaP Authorized Access"),
    (r"brokered\s+(?:through|by)\s+the\s+(?:SRA|Sequence\s+Read\s+Archive)|W[EG]S-SRA",
     "dbGaP data access request; sequence data brokered through the SRA (dbGaP Authorized Access)"),
]


def _files(prefix: str, phs: str, acc: str) -> list[str]:
    d = MS.CACHE / "dbgap_ftp"
    return sorted(p.name for p in d.iterdir() if p.name.startswith(prefix) and (phs in p.name or acc in p.name))


def cohort_record(phs: str, screen_row: dict | None) -> tuple[dict, list[dict]]:
    acc = MS.latest_version(phs)
    gx = MS.parse_gapexchange(MS.CACHE / "dbgap_ftp" / f"GapExchange_{acc}.xml")
    gx_url = _ftp_url(acc, f"GapExchange_{acc}.xml")
    sr_name = _files("Study_Report", phs, acc)
    sr = MS.parse_study_report(MS.CACHE / "dbgap_ftp" / sr_name[0]) if sr_name else None
    sr_url = _ftp_url(acc, sr_name[0], "manifest/") if sr_name else ""
    rn_name = _files("Release_Notes", phs, acc)
    rn_text = MS.pdf_text(MS.CACHE / "dbgap_ftp" / rn_name[0]) if rn_name else ""
    rn_url = _ftp_url(acc, rn_name[0], "release_notes/") if rn_name else ""
    summ = MS.load_esummary(f"named_{phs}")
    eu = [r for r in MS.study_records(summ) if r["accession"].startswith(phs)]
    if not eu and screen_row is not None:
        eu = [screen_row]
    eu = eu[0] if eu else {}
    eu_url = f"{MS.EUTILS}esummary.fcgi?db=gap&id={eu['uid']}" if eu else ""
    # data types
    types, type_src = set(), []
    if eu:
        if re.search(r"\bWXS\b", eu.get("molecular_data_types", "")):
            types.add("WES")
        if re.search(r"\bWGS\b", eu.get("molecular_data_types", "")):
            types.add("WGS")
        plats = eu.get("platforms", "")
        if re.search(r"Affy|Mapping|Omni|BeadChip|Human\d", plats, re.I):
            types.add("SNP array")
        if re.search(r"exome|all exon|vcrome", plats, re.I) and not re.search(r"beadchip", plats, re.I):
            types.add("WES")
        if types:
            type_src.append(eu_url)
    ev = MS.data_type_evidence(" ".join([rn_text, gx["description"], gx["history"]]))
    for k in ev:
        types.add(k)
    if ev:
        type_src.append(rn_url if rn_text else gx_url)
    # access route
    route = [lab for pat, lab in ROUTE_PATTERNS[:2] if re.search(pat, rn_text + " " + gx["description"], re.I)]
    if not route:   # dbGaP download only when no external platform (AnVIL, Kids First) holds the data
        route = [lab for pat, lab in ROUTE_PATTERNS[2:] if re.search(pat, rn_text + " " + gx["description"], re.I)][:1]
    # phenotype summaries (public counts)
    pheno = []
    for f in _files(acc.split(".p")[0], phs, acc):
        if f.endswith(".var_report.xml"):
            for v in MS.parse_var_report(MS.CACHE / "dbgap_ftp" / f):
                if v["variable"].upper() in ("IS_TUMOR",) or not v["counts"] or v["counts"].startswith("="):
                    continue
                pheno.append(f"{v['variable']}: {v['counts']}")
    pheno_urls = [_ftp_url(acc, f, "pheno_variable_summaries/") for f in _files(acc.split(".p")[0], phs, acc)
                  if f.endswith(".var_report.xml")]
    by_c = sr["participants_by_consent"] if sr else {}
    total = sr["total_individuals"] if sr and sr["total_individuals"] is not None else None
    all_zero = bool(by_c) and not any(by_c.values())
    groups = []
    for g in gx["consent_groups"]:
        r = (sr or {}).get("restrictions", {}).get(str(g["group"]), {})
        fit = consent_fit(g["name"], g["code"])
        groups.append({"phs": phs, "accession": acc, "consent_group": f"c{g['group']}", "code": g["code"],
                       "name": g["name"], "restriction_text": r.get("text") or g.get("use_limitation", ""),
                       "irb_required": r.get("irb_required") or g.get("irb_required", ""),
                       "participants": by_c.get(str(g["group"])), "fit_aim1": fit["aim1"], "fit_aim2": fit["aim2"],
                       "fit_aim3": fit["aim3"], "conditions": fit["conditions"],
                       "source_url": "; ".join(u for u in (gx_url, sr_url) if u)})
    rec = {"phs": phs, "accession_latest": acc, "accession_eutils_index": eu.get("accession", ""),
           "candidate_status": "named in task" if phs in MS.NAMED else "found by search",
           "title": gx["title"], "study_types": gx["study_types"], "dac": (sr or {}).get("dac") or gx["dac"],
           "pis": "; ".join(gx["pis"]),
           "n_participants": total if total is not None else (None if all_zero or not by_c else sum(by_c.values())),
           "n_participants_field": ("Study Report 'Total individuals'" if total is not None
                                    else "not stated: every distribution set of the current configuration lists 0"
                                         if all_zero else "sum of Study Report distribution sets" if by_c
                                    else "not stated"),
           "n_participants_eutils_record": eu.get("n_participants_eutils", ""),
           "participants_by_consent": ("every consent group lists 0 participants in the current configuration"
                                       if all_zero else "; ".join(f"{g['consent_group']} {g['code']}={g['participants']}"
                                                                  for g in groups if g["participants"] is not None)),
           "consent_groups": "; ".join(f"{g['consent_group']} {g['code']}" for g in groups),
           "data_types": "; ".join(sorted(types)), "platforms_eutils": eu.get("platforms", ""),
           "access_route": " | ".join(route) if route else "dbGaP data access request (route not stated in files)",
           "phenotype_counts_public": " | ".join(pheno), "diseases_eutils": eu.get("diseases", ""),
           "url_study_page": MS.STUDY_PAGE + acc, "url_gapexchange": gx_url, "url_study_report": sr_url,
           "url_release_notes": rn_url, "url_eutils_record": eu_url, "url_data_types": "; ".join(dict.fromkeys(type_src)),
           "url_variable_summaries": "; ".join(pheno_urls)}
    return rec, groups


# Notes and unverified items per cohort.  Every number is copied from the official file named in brackets (parsed in
# this step); nothing is from memory.  RN = release notes PDF, SR = Study Report PDF, GX = GapExchange XML,
# EU = E-utilities esummary record, VS = public variable summary (var_report XML).
CURATED = {
    "phs001410": {
        "notes": "Families with inherited adolescent idiopathic scoliosis (curves >= 20 degrees) and relatives [GX]. "
                 "Trusted-partner study: limited phenotype data in dbGaP; all whole-genome sequence and phenotype data "
                 "through the Kids First Data Resource Center [RN]. Affection status: 281 affected, 104 non-affected, "
                 "213 unknown; 167 probands [VS]. The E-utilities index still holds v1.p1 with 300 participants [EU]; "
                 "the study files hold v2.p2 with 598 [SR].",
        "not_verified": "Number of participants with WGS on the Kids First portal (portal not read; login-gated); "
                        "whether the portal applies the same consent groups; whether SNP-array data (AFFY 6.0 in the "
                        "v1 E-utilities record) are part of v2. Aim 1: 281 affected is below the M26 minimum of 1,000 "
                        "cases; a family-based design would be needed and is not part of the M26 statistic."},
    "phs001677": {
        "notes": "Case Set: unrelated Caucasian individuals with moderate or severe spinal curvature having onset in "
                 "childhood or adolescence, no congenital scoliosis or known underlying disorder [GX]. SCOLIOSIS_TYPE "
                 "severe 881, moderate 212 [VS]. Exome capture IDT xGen Exome Research Panel v1.0 [EU]. Genotype VCFs "
                 "and SRA exomes in dbGaP for 668 (c2) and 425 (c3) subjects [RN].",
        "not_verified": "The study has NO controls: Aim 1 needs an external control exome set with a compatible "
                        "consent, ideally the same capture kit and joint calling (not identified here). Number of "
                        "exomes passing QC. DS-SCOID-IRB (425) is limited to idiopathic-scoliosis research; whether the "
                        "DAC accepts the AMC-gene framing under DS-IMD-IRB and DS-SCOID-IRB is the DAC's decision."},
    "phs000693": {
        "notes": "Mendelian-genomics centre. Current configuration v7.p3 lists 0 participants in every distribution "
                 "set; individual-level data (raw sequence, VCF, phenotypes) are available on AnVIL [RN, SR]. The v5 "
                 "release added whole-exome data for a total of 1,439 subjects [RN]. E-utilities disease list (v5.p1) "
                 "names Arthrogryposis, Distal arthrogryposis type 2B, Freeman-Sheldon Syndrome, Multiple Pterygium "
                 "Syndrome, Autosomal Dominant, and Marden-Walker Syndrome [EU].",
        "not_verified": "Current participant numbers per consent group (on AnVIL; AnVIL dataset pages not read); number "
                        "of arthrogryposis families and whether scoliosis is annotated per participant; whether WGS "
                        "exists in addition to WES."},
    "phs000711": {
        "notes": "Mendelian-genomics centre. Whole-exome data: 954 subjects in c2 HMB-NPU and 468 in c3 HMB-IRB-NPU; "
                 "phenotype subjects 1,665 and 780 [RN]. AFFECTION_STATUS affected 1,429, unaffected 906, unknown 109 "
                 "[VS]. NPU: use limited to not-for-profit organisations [SR].",
        "not_verified": "Number of arthrogryposis families: the draft's '89-family arthrogryposis cohort' comes from a "
                        "paper's accession statement and is not stated in any official file read here; the only "
                        "arthrogryposis term in the E-utilities disease list is 'Arthrogryposis, Renal Dysfunction, And "
                        "Cholestasis' [EU]. Scoliosis annotation per participant."},
    "phs003047": {
        "notes": "GREGoR. Absent from the E-utilities db=gap index (esearch count 0), present in the dbGaP study files "
                 "as v5.p4 (version 5 released 2026-05-05) [RN]: this resolves the draft's 'not found, unverified'. "
                 "Subjects/samples: HMB 3,073/3,180; GRU 9,219/12,003 [RN]. Short- and long-read genome and exome "
                 "sequencing, transcriptomics and other data on AnVIL via dbGaP application [GX].",
        "not_verified": "Number of participants with arthrogryposis or scoliosis (not in public dbGaP files; the GREGoR "
                        "data webpage was not read); per-participant phenotype coding (HPO) on AnVIL."},
    "phs000204": {
        "notes": "Exome sequences of individuals with Freeman-Sheldon syndrome (distal arthrogryposis) [GX]; 3 subjects "
                 "[SR, RN].",
        "not_verified": "Too small for any aim (3 participants); listed for completeness."},
    "phs000655": {
        "notes": "Neuromuscular disorders including congenital myopathy, muscular dystrophies and arthrogryposis, with "
                 "some unaffected parents and siblings [GX]. Version 3: whole-exome, whole-genome and RNA sequencing "
                 "(SRA) and VCFs [RN]. Participants: GRU 420, DS-NMD 109, HMB 179 [SR].",
        "not_verified": "Number of arthrogryposis patients; scoliosis annotation; whether data have moved to AnVIL "
                        "(not stated in the files read)."},
}


def build_tables() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """(cohorts, consent_groups, search_screen) from the cache."""
    sc = screen(search_hits())
    inc = sc[sc["included"]].set_index("phs")
    order = MS.NAMED + sorted(set(inc.index) - set(MS.NAMED))
    recs, groups = [], []
    for phs in order:
        r, g = cohort_record(phs, inc.loc[phs].to_dict() if phs in inc.index else None)
        r.update(CURATED.get(phs, {"notes": "", "not_verified": ""}))
        recs.append(r)
        groups += g
    coh = pd.DataFrame(recs)
    coh["n_participants"] = coh["n_participants"].astype("Int64")
    cg = pd.DataFrame(groups)
    cg["participants"] = cg["participants"].astype("Int64")
    for a in ("aim1", "aim2", "aim3"):
        fits = cg[cg[f"fit_{a}"].str.startswith("fits")].groupby("phs")["consent_group"].apply(lambda s: ", ".join(s))
        coh[f"consent_groups_fitting_{a}"] = coh["phs"].map(fits).fillna("none")
    keep = ["phs", "accession", "title", "search_terms", "diseases", "platforms", "molecular_data_types",
            "phenotype_match", "sequencing", "candidate_status", "included", "reason", "eutils_url"]
    return coh, cg, sc[keep]
