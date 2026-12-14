"""ClinVar missense selection and disease-level allele labels (track M3, part A).

Labels are DISEASE-LEVEL annotations: an allele is "scoliosis_positive" when it was submitted to ClinVar under
a condition whose HPO disease annotation includes Scoliosis (HP:0002650 or a descendant); it is not a
per-patient phenotype.  See CHANGELOG_m3.md section 1 for the rule, fixed before any result was inspected.
"""
from __future__ import annotations

import gzip
import io
import json
import re

import pandas as pd

from . import EXTERNAL
from . import fetch as F
from . import remote as R

CLINVAR_BASE = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/"
FULL_NAME = "clinvar/variant_summary.txt.gz"
EXTRACT_NAME = "clinvar/variant_summary.hub_genes_extract.tsv.gz"
EXTRACT_META = "clinvar/variant_summary.hub_genes_extract.meta.json"
HPO_RELEASE = "v2026-09-01"
HPO_BASE = f"https://github.com/obophenotype/human-phenotype-ontology/releases/download/{HPO_RELEASE}/"

HUBS = ("MYH3", "PIEZO2", "RYR1", "FBN2", "TNNI2")
PATHOGENIC = {"Pathogenic", "Likely pathogenic", "Pathogenic/Likely pathogenic"}
AA3 = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E", "Gly": "G",
       "His": "H", "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S",
       "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V"}
_PCHANGE = re.compile(r"\(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)\s*$")
SCOLIOSIS_ROOTS = ("HP:0002650",)
CONTRACTURE_ROOTS = ("HP:0002804", "HP:0001371")
REVIEW_OK = ("criteria provided", "reviewed by expert panel", "practice guideline")


# ----------------------------------------------------------------------------- parsing
def parse_protein_change(name: str):
    """Return (ref1, position, alt1) for a single amino-acid substitution at the end of a ClinVar Name, else None."""
    if not isinstance(name, str):
        return None
    m = _PCHANGE.search(name)
    if not m:
        return None
    ref, pos, alt = m.group(1), int(m.group(2)), m.group(3)
    if ref not in AA3 or alt not in AA3 or ref == alt or pos < 1:
        return None
    return AA3[ref], pos, AA3[alt]


def is_pathogenic(sig: str) -> bool:
    if not isinstance(sig, str):
        return False
    return any(part.strip() in PATHOGENIC for part in sig.split(";"))


def review_criteria_provided(status: str) -> bool:
    s = (status or "").lower()
    if "no assertion criteria" in s or "no classification" in s or "no assertion provided" in s:
        return False
    return any(k in s for k in REVIEW_OK)


def parse_conditions(phenotype_ids: str, phenotype_list: str = "") -> list[dict]:
    """Split ClinVar PhenotypeIDS into conditions; each is {'omim': [...], 'orpha': [...], 'mondo': [...], 'name'}."""
    out = []
    if not isinstance(phenotype_ids, str) or phenotype_ids in ("", "-", "na"):
        return out
    ids = re.split(r"[|;]", phenotype_ids)
    names = re.split(r"[|;]", phenotype_list) if isinstance(phenotype_list, str) else []
    for i, cond in enumerate(ids):
        d = {"omim": [], "orpha": [], "mondo": [], "name": names[i] if len(names) == len(ids) else ""}
        for xref in cond.split(","):
            xref = xref.strip()
            if xref.startswith("OMIM:"):
                v = xref.split(":")[-1]
                if v.isdigit():                      # skip OMIM phenotypic-series / allelic-variant style IDs
                    d["omim"].append(f"OMIM:{v}")
            elif xref.startswith("Orphanet:"):
                v = xref.split(":")[-1].replace("ORPHA", "")
                if v.isdigit():
                    d["orpha"].append(f"ORPHA:{v}")
            elif xref.startswith("MONDO:"):
                d["mondo"].append("MONDO:" + xref.split(":")[-1])
        out.append(d)
    return out


# ----------------------------------------------------------------------------- HPO
def parse_hp_obo(path) -> dict[str, set[str]]:
    """Return {term: set(is_a parents)} for non-obsolete HPO terms."""
    parents: dict[str, set[str]] = {}
    cur, obsolete, in_term = None, False, False
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("["):
                if in_term and cur and not obsolete:
                    parents.setdefault(cur, set())
                in_term = line == "[Term]"
                cur, obsolete = None, False
                if in_term:
                    pending: set[str] = set()
                continue
            if not in_term:
                continue
            if line.startswith("id: "):
                cur = line[4:].strip()
                parents[cur] = pending
            elif line.startswith("is_a: "):
                pending.add(line[6:].split("!")[0].strip())
            elif line.startswith("is_obsolete: true"):
                obsolete = True
                parents.pop(cur, None)
    return parents


def descendants(parents: dict[str, set[str]], roots) -> set[str]:
    children: dict[str, set[str]] = {}
    for t, ps in parents.items():
        for p in ps:
            children.setdefault(p, set()).add(t)
    seen, stack = set(roots), list(roots)
    while stack:
        for c in children.get(stack.pop(), ()):
            if c not in seen:
                seen.add(c)
                stack.append(c)
    return seen


def load_hpoa(path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", comment="#", dtype=str, keep_default_na=False)
    df.columns = [c.strip() for c in df.columns]
    return df


def hpoa_version(path) -> dict:
    meta = {}
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith("#"):
                break
            if ":" in line:
                k, v = line[1:].split(":", 1)
                meta[k.strip()] = v.strip()
    return meta


def _excluded_frequency(freq: str) -> bool:
    freq = (freq or "").strip()
    if freq == "HP:0040285":
        return True
    m = re.fullmatch(r"0+/(\d+)", freq)
    return bool(m)


def disease_classes(hpoa: pd.DataFrame, parents: dict[str, set[str]]) -> pd.DataFrame:
    """Per HPOA disease: has_scoliosis, has_contracture (after dropping NOT / excluded-frequency annotations)."""
    scol = descendants(parents, SCOLIOSIS_ROOTS)
    contr = descendants(parents, CONTRACTURE_ROOTS)
    ok = hpoa[(hpoa["qualifier"].str.upper() != "NOT") & ~hpoa["frequency"].map(_excluded_frequency)]
    g = ok.groupby("database_id")["hpo_id"].agg(set)
    out = pd.DataFrame({"n_hpo": g.map(len),
                        "has_scoliosis": g.map(lambda s: bool(s & scol)),
                        "has_contracture": g.map(lambda s: bool(s & contr))})
    names = ok.drop_duplicates("database_id").set_index("database_id")["disease_name"]
    out["disease_name"] = names
    return out


def classify_condition(cond: dict, dclass: pd.DataFrame) -> str:
    ids = [i for i in cond["omim"] + cond["orpha"] if i in dclass.index]
    if not ids:
        return "uninformative"
    sub = dclass.loc[ids]
    if sub["has_scoliosis"].any():
        return "scoliosis_positive"
    if sub["has_contracture"].any():
        return "contracture_only"
    return "other"


def allele_label(condition_classes: list[str]) -> str:
    s = "scoliosis_positive" in condition_classes
    c = "contracture_only" in condition_classes
    if s and c:
        return "mixed"
    if s:
        return "scoliosis_positive"
    if c:
        return "contracture_only"
    return "unlabelled"


# ----------------------------------------------------------------------------- extraction
def hub_gene_ids(harm: pd.DataFrame) -> dict[str, int]:
    sub = harm[harm["approved_symbol"].isin(HUBS)]
    return {r.approved_symbol: int(r.entrez_id) for r in sub.itertuples()}


def build_extract(gene_ids: set[int]) -> dict:
    """Download ClinVar variant_summary (0.46 GB) and keep header + rows whose GeneID is in ``gene_ids``."""
    md5_path = F.fetch(CLINVAR_BASE + "variant_summary.txt.gz.md5", "clinvar/variant_summary.txt.gz.md5", force=True)
    md5 = md5_path.read_text().split()[0]
    full = R.fetch_ranged(CLINVAR_BASE + "variant_summary.txt.gz", FULL_NAME, md5=md5)
    keep = {str(g) for g in gene_ids}
    n_rows = 0
    out = io.BytesIO()
    with gzip.GzipFile(fileobj=out, mode="wb", mtime=0) as gz, gzip.open(full, "rb") as src:
        header = src.readline()
        cols = header.decode().lstrip("#").rstrip("\n").split("\t")
        gi = cols.index("GeneID")
        gz.write(header)
        for line in src:
            n_rows += 1
            if line.split(b"\t", gi + 1)[gi].decode() in keep:
                gz.write(line)
    dest = EXTERNAL / EXTRACT_NAME
    dest.write_bytes(out.getvalue())
    man = F._load_manifest()[FULL_NAME]
    meta = {"source_url": man["url"], "source_sha256": man["sha256"], "source_md5": man["md5"],
            "source_bytes": man["bytes"], "source_last_modified": man.get("last_modified"),
            "source_rows": n_rows, "gene_ids": sorted(int(g) for g in gene_ids),
            "filter": "header line + every row whose GeneID is one of gene_ids (all assemblies, all classifications)"}
    (EXTERNAL / EXTRACT_META).write_text(json.dumps(meta, indent=2, sort_keys=True))
    F.register_local(dest, EXTRACT_NAME, f"derived from {man['url']} (sha256 {man['sha256']}): rows with GeneID in "
                                         f"{sorted(int(g) for g in gene_ids)}")
    F.register_local(EXTERNAL / EXTRACT_META, EXTRACT_META, "metadata of the ClinVar extract")
    return meta


# ----------------------------------------------------------------------------- E-utilities route
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
EUTILS_NAME = "clinvar/eutils_esummary_hub_genes.jsonl.gz"
EUTILS_META = "clinvar/eutils_esummary_hub_genes.meta.json"
_XREF_PREFIX = {"OMIM": "OMIM:", "Orphanet": "Orphanet:", "MONDO": "MONDO:", "MedGen": "MedGen:"}


def _eutils(endpoint: str, params: dict, retries: int = 40) -> dict:
    """POST to NCBI E-utilities with retries; returns parsed JSON.  Failures are logged and raised."""
    import time

    import requests
    last = "unknown"
    for attempt in range(retries):
        try:
            r = requests.post(EUTILS + endpoint, data={**params, "retmode": "json"}, timeout=(30, 120))
            if F._is_block(None, r):
                raise F.NetworkBlocked(f"{EUTILS}{endpoint}: blocked by network policy")
            if r.status_code == 200:
                j = r.json()
                if "error" not in j and "esummaryresult" not in j:
                    return j
                last = str(j.get("error") or j.get("esummaryresult"))[:200]
            else:
                last = f"HTTP {r.status_code}"
        except F.NetworkBlocked:
            raise
        except (requests.exceptions.RequestException, ValueError) as exc:
            last = repr(exc)[:200]
        time.sleep(min(20.0, 1.0 + attempt))
    F._log_failure(EUTILS + endpoint, EUTILS_NAME, last)
    raise F.FetchError(f"{EUTILS}{endpoint}: failed after {retries} attempts ({last})")


def build_extract_eutils(gene_ids: set[int], batch: int = 200) -> dict:
    """All ClinVar variation records of the genes through esearch + esummary (complete records, gzipped JSONL).

    Used when the bulk file variant_summary.txt.gz cannot be downloaded.  Batches are kept on disk until the
    extract is complete, so an interrupted run resumes.
    """
    import time
    from datetime import datetime, timezone
    parts = EXTERNAL / "clinvar" / "eutils_parts"
    parts.mkdir(parents=True, exist_ok=True)
    info = _eutils("einfo.fcgi", {"db": "clinvar"})["einforesult"]["dbinfo"]
    info = info[0] if isinstance(info, list) else info
    counts, records = {}, []
    for gid in sorted(gene_ids):
        sp = parts / f"esearch_{gid}.json"
        if not sp.exists():
            res = _eutils("esearch.fcgi", {"db": "clinvar", "term": f"{gid}[Gene ID]", "retmax": 100000})["esearchresult"]
            if int(res["count"]) != len(res["idlist"]):
                raise F.FetchError(f"esearch {gid}: {len(res['idlist'])} of {res['count']} ids returned")
            sp.write_text(json.dumps(res))
        ids = sorted(json.loads(sp.read_text())["idlist"], key=int)
        counts[str(gid)] = len(ids)
        for k in range(0, len(ids), batch):
            bp = parts / f"esummary_{gid}_{k:06d}.json"
            if not bp.exists():
                chunk = ids[k:k + batch]
                res = _eutils("esummary.fcgi", {"db": "clinvar", "id": ",".join(chunk)})["result"]
                if sorted(res["uids"], key=int) != chunk:
                    raise F.FetchError(f"esummary {gid} batch {k}: uid set differs from request")
                tmp = bp.with_suffix(".part")
                tmp.write_text(json.dumps([res[u] for u in chunk]))
                tmp.replace(bp)
                time.sleep(0.34)
            for rec in json.loads(bp.read_text()):
                rec["_query_gene_id"] = str(gid)
                records.append(rec)
    out = io.BytesIO()
    with gzip.GzipFile(fileobj=out, mode="wb", mtime=0) as gz:
        for rec in records:
            gz.write((json.dumps(rec, sort_keys=True) + "\n").encode())
    dest = EXTERNAL / EUTILS_NAME
    dest.write_bytes(out.getvalue())
    meta = {"source": "NCBI E-utilities esearch + esummary, db=clinvar", "source_url": EUTILS,
            "query": "<GeneID>[Gene ID], all records", "gene_ids": sorted(int(g) for g in gene_ids),
            "records_per_gene_id": counts, "records": len(records),
            "clinvar_db_build": info.get("dbbuild"), "clinvar_db_last_update": info.get("lastupdate"),
            "retrieved_utc": datetime.now(timezone.utc).isoformat()}
    (EXTERNAL / EUTILS_META).write_text(json.dumps(meta, indent=2, sort_keys=True))
    F.register_local(dest, EUTILS_NAME, f"{EUTILS}esummary.fcgi?db=clinvar (all records with Gene ID in "
                                        f"{sorted(int(g) for g in gene_ids)}; db build {info.get('dbbuild')})")
    F.register_local(EXTERNAL / EUTILS_META, EUTILS_META, "metadata of the ClinVar E-utilities extract")
    for f in parts.iterdir():
        f.unlink()
    parts.rmdir()
    return meta


def eutils_to_frame(records: list[dict]) -> pd.DataFrame:
    """Lay esummary records out in the variant_summary column layout used by ``select_and_label``."""
    rows = []
    for r in records:
        gids = {g.get("geneid") for g in r.get("genes", [])}
        q = r["_query_gene_id"]
        vs = r.get("variation_set", [])
        loc = [l for v in vs for l in v.get("variation_loc", []) if l.get("assembly_name") == "GRCh38"]
        gc = r.get("germline_classification", {}) or {}
        ids, names = [], []
        for t in gc.get("trait_set", []) or []:
            x = []
            for xr in t.get("trait_xrefs", []) or []:
                pre = _XREF_PREFIX.get(xr.get("db_source"))
                if pre:
                    x.append(pre + str(xr.get("db_id")))
            ids.append(",".join(x) if x else "na")
            names.append(str(t.get("trait_name", "")).replace("|", "/").replace(";", ","))
        rows.append({"GeneID": q if gids == {q} else "-1", "Assembly": "GRCh38", "VariationID": r["uid"],
                     "AlleleID": vs[0].get("measure_id", "-1") if len(vs) == 1 else "-1",
                     "Name": r.get("title", ""), "Type": r.get("obj_type", ""),
                     "ClinicalSignificance": gc.get("description", ""), "ReviewStatus": gc.get("review_status", ""),
                     "PhenotypeIDS": "|".join(ids), "PhenotypeList": "|".join(names),
                     "Chromosome": loc[0].get("chr", "na") if loc else "na",
                     "Start": loc[0].get("start", "na") if loc else "na",
                     "ReferenceAlleleVCF": "na", "AlternateAlleleVCF": "na",
                     "canonical_spdi": vs[0].get("canonical_spdi", "") if len(vs) == 1 else ""})
    return pd.DataFrame(rows)


def load_extract(gene_ids: set[int], source: str = "auto") -> tuple[pd.DataFrame, dict]:
    """ClinVar rows of the hub genes in variant_summary layout, plus source metadata.

    ``source``: 'variant_summary' (bulk file extract), 'eutils' (E-utilities extract) or 'auto'
    (the bulk extract if it is cached, else the E-utilities extract if cached, else build the bulk extract).
    """
    want = {int(g) for g in gene_ids}
    vs, vs_meta = EXTERNAL / EXTRACT_NAME, EXTERNAL / EXTRACT_META
    eu, eu_meta = EXTERNAL / EUTILS_NAME, EXTERNAL / EUTILS_META
    have_vs = vs.exists() and vs_meta.exists() and set(json.loads(vs_meta.read_text())["gene_ids"]) == want
    have_eu = eu.exists() and eu_meta.exists() and set(json.loads(eu_meta.read_text())["gene_ids"]) == want
    if source == "auto":
        source = "variant_summary" if have_vs or not have_eu else "eutils"
    if source == "variant_summary":
        if not have_vs:
            build_extract(gene_ids)
        meta = json.loads(vs_meta.read_text())
        df = pd.read_csv(vs, sep="\t", dtype=str, keep_default_na=False)
        df.columns = [c.lstrip("#") for c in df.columns]
        meta["route"] = "variant_summary.txt.gz"
        return df, meta
    if not have_eu:
        build_extract_eutils(gene_ids)
    meta = json.loads(eu_meta.read_text())
    meta["route"] = "E-utilities esummary"
    with gzip.open(eu, "rt") as fh:
        records = [json.loads(line) for line in fh]
    return eutils_to_frame(records), meta


def hpo_files():
    return (F.fetch(HPO_BASE + "phenotype.hpoa", "hpo/phenotype.hpoa"),
            F.fetch(HPO_BASE + "hp.obo", "hpo/hp.obo"))


# ----------------------------------------------------------------------------- selection + labels
def select_and_label(raw: pd.DataFrame, gene_ids: dict[str, int], dclass: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    """Apply the M3 filters in order; return (variant table, counts at every filter per gene)."""
    id2sym = {str(v): k for k, v in gene_ids.items()}
    counts: dict[str, dict] = {}
    rows = []
    for gid, sym in sorted(id2sym.items(), key=lambda kv: kv[1]):
        c: dict = {}
        d = raw[raw["GeneID"] == gid]
        c["rows_geneid_all_assemblies"] = int(len(d))
        d = d[d["Assembly"] == "GRCh38"]
        c["rows_grch38"] = int(len(d))
        c["unique_variation_ids_grch38"] = int(d["VariationID"].nunique())
        d = d[d["ClinicalSignificance"].map(is_pathogenic)]
        c["pathogenic_or_likely_pathogenic"] = int(len(d))
        c["clinical_significance_labels"] = d["ClinicalSignificance"].value_counts().to_dict()
        parsed = d["Name"].map(parse_protein_change)
        d = d[parsed.notna()].copy()
        c["single_amino_acid_substitution"] = int(len(d))
        c["variant_types"] = d["Type"].value_counts().to_dict()
        p = parsed[parsed.notna()]
        d["ref"] = [x[0] for x in p]
        d["position"] = [x[1] for x in p]
        d["alt"] = [x[2] for x in p]
        d = d.sort_values(["position", "VariationID"]).drop_duplicates("VariationID")
        c["unique_variation_ids_missense"] = int(len(d))
        d["gene"] = sym
        counts[sym] = c
        rows.append(d)
    v = pd.concat(rows, ignore_index=True)
    conds = [parse_conditions(a, b) for a, b in zip(v["PhenotypeIDS"], v["PhenotypeList"])]
    cls = [[classify_condition(c, dclass) for c in cs] for cs in conds]
    v["condition_classes"] = ["|".join(c) for c in cls]
    v["label"] = [allele_label(c) for c in cls]
    v["conditions"] = v["PhenotypeList"]
    v["condition_ids"] = v["PhenotypeIDS"]
    v["protein_change"] = "p." + v["ref"] + v["position"].astype(str) + v["alt"]
    v["review_criteria_provided"] = v["ReviewStatus"].map(review_criteria_provided)
    for sym in counts:
        sub = v[v["gene"] == sym]
        counts[sym]["labels"] = sub["label"].value_counts().to_dict()
        counts[sym]["review_status"] = sub["ReviewStatus"].value_counts().to_dict()
    keep = ["gene", "GeneID", "VariationID", "AlleleID", "Name", "protein_change", "position", "ref", "alt",
            "label", "condition_classes", "conditions", "condition_ids", "ClinicalSignificance", "ReviewStatus",
            "review_criteria_provided", "Type", "Chromosome", "Start", "ReferenceAlleleVCF", "AlternateAlleleVCF"]
    v = v[keep].rename(columns={"GeneID": "entrez_id", "VariationID": "clinvar_variation_id",
                                "AlleleID": "clinvar_allele_id", "Name": "clinvar_name",
                                "ClinicalSignificance": "clinical_significance", "ReviewStatus": "review_status",
                                "Type": "variant_type", "Chromosome": "chromosome", "Start": "start_grch38",
                                "ReferenceAlleleVCF": "ref_allele", "AlternateAlleleVCF": "alt_allele"})
    v["entrez_id"] = v["entrez_id"].astype(int)
    v["clinvar_variation_id"] = v["clinvar_variation_id"].astype(int)
    v["clinvar_allele_id"] = v["clinvar_allele_id"].astype(int)
    v["position"] = v["position"].astype(int)
    return v.reset_index(drop=True), counts
