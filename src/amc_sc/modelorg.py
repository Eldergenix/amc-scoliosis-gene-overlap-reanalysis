"""Model-organism phenotype sources for M17 (mouse: MGI, IMPC; zebrafish: ZFIN; ontologies: MP, ZFA, PATO).

``fetch_all()`` downloads every file through the project's fetch/cache adapter (SHA-256 in data/raw/MANIFEST.json).
Everything else in this module parses the cached files and is offline.

zfin.org presents a certificate chain whose root (SSL.com TLS RSA Root CA 2022) is missing from the sandbox CA bundle;
verification is done against a combined bundle (sandbox bundle + the environment's certifi bundle). Verification is
never disabled.
"""
from __future__ import annotations

import json
import os
import tempfile
from contextlib import contextmanager
from pathlib import Path

from . import EXTERNAL, RAW
from . import fetch as F

MGI_BASE = "https://www.informatics.jax.org/downloads/reports/"
IMPC_RELEASE = "release-25.0"
IMPC_BASE = f"https://ftp.ebi.ac.uk/pub/databases/impc/all-data-releases/{IMPC_RELEASE}/results/"
ZFIN_BASE = "https://zfin.org/downloads/"
PATO_TAG = "v2026-10-01"
PATO_URL = f"https://raw.githubusercontent.com/pato-ontology/pato/{PATO_TAG}/pato.obo"

SOURCES = {
    # ---- mouse, MGI
    "mgi/MGI_GenePheno.rpt": MGI_BASE + "MGI_GenePheno.rpt",
    "mgi/MGI_PhenotypicAllele.rpt": MGI_BASE + "MGI_PhenotypicAllele.rpt",
    "mgi/HGNC_AllianceHomology.rpt": MGI_BASE + "HGNC_AllianceHomology.rpt",
    "mgi/HMD_HumanPhenotype.rpt": MGI_BASE + "HMD_HumanPhenotype.rpt",
    "mgi/MPheno_OBO.ontology": MGI_BASE + "MPheno_OBO.ontology",
    "mgi/reports_index.html": MGI_BASE + "index.html",
    # ---- mouse, IMPC systematic screen
    "impc/README.md": IMPC_BASE + "README.md",
    "impc/genotype-phenotype-assertions-ALL.csv.gz": IMPC_BASE + "genotype-phenotype-assertions-ALL.csv.gz",
    "impc/procedureCompletenessAndPhenotypeHits.csv.gz": IMPC_BASE + "procedureCompletenessAndPhenotypeHits.csv.gz",
    # ---- zebrafish, ZFIN
    "zfin/human_orthos.txt": ZFIN_BASE + "human_orthos.txt",
    "zfin/phenoGeneCleanData_fish.txt": ZFIN_BASE + "phenoGeneCleanData_fish.txt",
    "zfin/fish_components_fish.txt": ZFIN_BASE + "fish_components_fish.txt",
    "zfin/anatomy_item.txt": ZFIN_BASE + "anatomy_item.txt",
    "zfin/anatomy_relationship.txt": ZFIN_BASE + "anatomy_relationship.txt",
    "zfin/stage_ontology.txt": ZFIN_BASE + "stage_ontology.txt",
    "zfin/downloads_index.html": "https://zfin.org/downloads",
    # ---- quality ontology
    "pato/pato.obo": PATO_URL,
}


@contextmanager
def combined_ca_bundle():
    """Temporarily point requests at sandbox CA bundle + certifi bundle (needed for zfin.org)."""
    import certifi
    parts = []
    for p in (os.environ.get("SSL_CERT_FILE"), certifi.where()):
        if p and Path(p).exists():
            parts.append(Path(p).read_text())
    old = os.environ.get("REQUESTS_CA_BUNDLE")
    with tempfile.NamedTemporaryFile("w", suffix=".pem", delete=False) as fh:
        fh.write("\n".join(parts))
        tmp = fh.name
    os.environ["REQUESTS_CA_BUNDLE"] = tmp
    try:
        yield tmp
    finally:
        if old is None:
            os.environ.pop("REQUESTS_CA_BUNDLE", None)
        else:
            os.environ["REQUESTS_CA_BUNDLE"] = old
        os.unlink(tmp)


def path(name: str) -> Path:
    return EXTERNAL / name


def fetch_all(force: bool = False) -> dict:
    """Download every M17 source (cached). Returns {name: manifest entry}. Raises on failure (nothing is substituted)."""
    with combined_ca_bundle():
        for name, url in SOURCES.items():
            F.fetch(url, name, force=force, timeout=300)
    man = json.loads(F.MANIFEST.read_text())
    return {k: man[k] for k in SOURCES}


def manifest_entries() -> dict:
    """Manifest entries of the M17 sources; falls back to data/raw/MANIFEST_m17_entries.json after a merge."""
    man = json.loads(F.MANIFEST.read_text()) if F.MANIFEST.exists() else {}
    side = RAW / "MANIFEST_m17_entries.json"
    extra = json.loads(side.read_text()) if side.exists() else {}
    return {k: man.get(k, extra.get(k)) for k in SOURCES}


# =====================================================================================================================
# Parsing and labels (offline). Definitions: CHANGELOG_m17.md, section 1 (fixed before any join with the gene lists).
# =====================================================================================================================
import gzip  # noqa: E402
import re  # noqa: E402

import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

MP_SPINE_ROOT = "MP:0004174"            # abnormal spine curvature (name verified against the cached ontology)
MP_NO_ABNORMAL = "MP:0002169"           # no abnormal phenotype detected
MP_SPINE_EXPECTED = {"MP:0004174": "abnormal spine curvature", "MP:0000160": "kyphosis", "MP:0000161": "scoliosis",
                     "MP:0000162": "lordosis", "MP:0000069": "kyphoscoliosis", "MP:0031253": "lordokyphosis"}

# Curvature qualities (PATO releases/2026-10-01), design 1.6. Name next to each ID is checked by verify_term_names().
PATO_CURVATURE = {
    "PATO:0000406": "curved", "PATO:0001466": "curved rostral", "PATO:0001467": "curved caudal",
    "PATO:0001468": "curved dorsal", "PATO:0001469": "curved ventral", "PATO:0001649": "curved lateral",
    "PATO:0002164": "curved medial", "PATO:0001592": "increased curvature", "PATO:0001848": "asymmetrically curved",
    "PATO:0002211": "recurved", "PATO:0001591": "curvature", "PATO:0001787": "rotational curvature",
    "PATO:0002049": "lateral and rotional curvature", "PATO:0001989": "sinuous", "PATO:0000617": "bent",
    "PATO:0001798": "kinked", "PATO:0104353": "reflexed", "PATO:0000967": "undulate", "PATO:0001878": "sigmoid",
    "PATO:0000405": "curled",
}
PATO_EXCLUDED = {"PATO:0001593": "decreased curvature", "PATO:0045013": "normal curvature", "PATO:0002180": "straight",
                 "PATO:0000407": "flat", "PATO:0002254": "flattened", "PATO:0001785": "splayed", "PATO:0001789": "domed",
                 "PATO:0002031": "upturned", "PATO:0000404": "coiled"}

ZFA_VERTEBRAL_COLUMN = "ZFA:0001559"
ZFA_VERTEBRA = "ZFA:0001189"
ZFA_CENTRUM = "ZFA:0000126"
ZFA_NOTOCHORD = "ZFA:0000135"
ZFA_AXIS = "ZFA:0000092"
ZFA_BODY = {"ZFA:0001094": "whole organism", "ZFA:0000092": "axis", "ZFA:0001115": "trunk",
            "ZFA:0001117": "post-vent region"}
ZFA_EXPECTED = {ZFA_VERTEBRAL_COLUMN: "vertebral column", ZFA_VERTEBRA: "vertebra", ZFA_CENTRUM: "centrum",
                ZFA_NOTOCHORD: "notochord", **ZFA_BODY}
STAGE_UNKNOWN = "ZDB-STAGE-050211-1"
VERTEBRAL_PERIOD_H = 168.0             # begin of 'Larval:Days 7-13' (design 1.6)
STAGE_VARIANTS_H = (72.0, 168.0, 720.0)

PG_COLS = ["id", "gene_symbol", "gene_id", "e1_sub_id", "e1_sub_name", "e1_rel_id", "e1_rel_name", "e1_super_id",
           "e1_super_name", "q_id", "q_name", "tag", "e2_sub_id", "e2_sub_name", "e2_rel_id", "e2_rel_name",
           "e2_super_id", "e2_super_name", "fish_id", "fish_name", "start_stage_id", "end_stage_id", "env_id", "pub_id",
           "fig_id"]
FC_COLS = ["fish_id", "fish_name", "gene_id", "gene_symbol", "affector_id", "affector_symbol", "construct_id",
           "construct_symbol", "background_id", "background_name", "genotype_id", "genotype_name"]
HO_COLS = ["zfin_id", "zfin_symbol", "zfin_name", "human_symbol", "human_name", "omim_id", "entrez_id", "hgnc_num",
           "evidence", "pub_id", "zfin_abbrev", "eco_id", "eco_term"]
GP_COLS = ["allelic_composition", "allele_symbols", "allele_ids", "background", "mp_id", "pmid", "mgi_id",
           "genotype_id"]
STATEMENT_KEY = ["fish_id", "e1_sub_id", "e1_super_id", "q_id", "e2_sub_id", "e2_super_id", "start_stage_id",
                 "end_stage_id"]


# ------------------------------------------------------------------------------------------------------- ontologies
def parse_obo(path) -> tuple[dict, dict]:
    """Minimal OBO 1.2 reader: (header, {id: {name, is_a[list], obsolete}}) for [Term] stanzas."""
    header: dict[str, str] = {}
    terms: dict[str, dict] = {}
    cur = None
    in_header = True
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("["):
                in_header = False
                cur = {"is_a": [], "obsolete": False} if line == "[Term]" else None
                continue
            if in_header:
                if ": " in line:
                    k, v = line.split(": ", 1)
                    header.setdefault(k, v)
                continue
            if cur is None:
                continue
            if line.startswith("id: "):
                cur["id"] = line[4:].strip()
                terms[cur["id"]] = cur
            elif line.startswith("name: "):
                cur["name"] = line[6:].strip()
            elif line.startswith("is_a: "):
                cur["is_a"].append(line[6:].split("!")[0].strip())
            elif line.startswith("is_obsolete: true"):
                cur["obsolete"] = True
    return header, terms


def closure(children: dict[str, list[str]], roots) -> set[str]:
    """Reflexive-transitive closure of ``roots`` under the child map (iterative; cycle-safe)."""
    out: set[str] = set()
    stack = list(roots)
    while stack:
        x = stack.pop()
        if x in out:
            continue
        out.add(x)
        stack.extend(children.get(x, ()))
    return out


def obo_children(terms: dict) -> dict[str, list[str]]:
    ch: dict[str, list[str]] = {}
    for t in terms.values():
        if t["obsolete"]:
            continue
        for p in t["is_a"]:
            ch.setdefault(p, []).append(t["id"])
    return ch


def mp_spine_terms(terms: dict | None = None) -> dict[str, str]:
    """{MP id: name} for the is_a closure of MP:0004174 in the cached MP ontology."""
    if terms is None:
        terms = parse_obo(path("mgi/MPheno_OBO.ontology"))[1]
    ids = closure(obo_children(terms), [MP_SPINE_ROOT])
    return {i: terms[i]["name"] for i in sorted(ids)}


def load_zfa() -> tuple[pd.DataFrame, pd.DataFrame]:
    items = pd.read_csv(path("zfin/anatomy_item.txt"), sep="\t", header=None, dtype=str, quoting=3,
                        names=["zfa_id", "name", "start_stage_id", "end_stage_id"])
    rel = pd.read_csv(path("zfin/anatomy_relationship.txt"), sep="\t", header=None, dtype=str, quoting=3,
                      names=["parent", "child", "rel"])
    return items, rel


def zfa_spine_entities(rel: pd.DataFrame) -> dict[str, set[str]]:
    """Entity sets of design 1.6: vertebral (column + is_a closure of vertebra and centrum) and notochord
    (is_a / part-of closure)."""
    isa = rel[rel["rel"] == "is_a"].groupby("parent")["child"].agg(list).to_dict()
    isa_part = rel[rel["rel"].isin(["is_a", "part of"])].groupby("parent")["child"].agg(list).to_dict()
    vertebral = {ZFA_VERTEBRAL_COLUMN} | closure(isa, [ZFA_VERTEBRA, ZFA_CENTRUM])
    notochord = closure(isa_part, [ZFA_NOTOCHORD])
    return {"vertebral": vertebral, "notochord": notochord}


def load_stages() -> pd.DataFrame:
    return pd.read_csv(path("zfin/stage_ontology.txt"), sep="\t", header=None, quoting=3,
                       names=["stage_id", "zfs_id", "stage_name", "begin_h", "end_h"],
                       dtype={"stage_id": str, "zfs_id": str, "stage_name": str})


def verify_term_names(mp: dict, pato: dict, zfa_items: pd.DataFrame, stages: pd.DataFrame) -> dict:
    """Check every hard-coded ontology ID against the cached files (ID exists, not obsolete, name as expected).
    Returns {'ok': bool, 'problems': [...]}; the runner refuses to continue if not ok."""
    problems = []
    for i, n in MP_SPINE_EXPECTED.items():
        if i not in mp or mp[i]["obsolete"] or mp[i].get("name") != n:
            problems.append(f"{i}: expected '{n}', found {mp.get(i, {}).get('name')!r}")
    for i, n in {**PATO_CURVATURE, **PATO_EXCLUDED}.items():
        if i not in pato or pato[i]["obsolete"] or pato[i].get("name") != n:
            problems.append(f"{i}: expected '{n}', found {pato.get(i, {}).get('name')!r}")
    zn = dict(zip(zfa_items["zfa_id"], zfa_items["name"]))
    for i, n in ZFA_EXPECTED.items():
        if zn.get(i) != n:
            problems.append(f"{i}: expected '{n}', found {zn.get(i)!r}")
    st = stages.set_index("stage_id")
    if STAGE_UNKNOWN not in st.index or st.loc[STAGE_UNKNOWN, "stage_name"] != "Unknown":
        problems.append("stage 'Unknown' ID mismatch")
    d713 = st[st["stage_name"] == "Larval:Days 7-13"]
    if len(d713) != 1 or float(d713["begin_h"].iloc[0]) != VERTEBRAL_PERIOD_H:
        problems.append("'Larval:Days 7-13' does not begin at 168 h")
    return {"ok": not problems, "problems": problems}


# ------------------------------------------------------------------------------------------------------------ mouse
def load_mouse_orthology() -> pd.DataFrame:
    """Distinct (mgi_id, hgnc_id) pairs from MGI HGNC_AllianceHomology.rpt."""
    df = pd.read_csv(path("mgi/HGNC_AllianceHomology.rpt"), sep="\t", dtype=str, index_col=False)
    df = df.rename(columns={"MGI Accession ID": "mgi_id", "HGNC ID": "hgnc_id"})[["mgi_id", "hgnc_id"]].dropna()
    df["hgnc_id"] = df["hgnc_id"].str.split("|")
    df = df.explode("hgnc_id")
    df["hgnc_id"] = df["hgnc_id"].str.strip()
    df = df[df["hgnc_id"].str.fullmatch(r"HGNC:\d+") & df["mgi_id"].str.fullmatch(r"MGI:\d+")]
    return df.drop_duplicates().sort_values(["hgnc_id", "mgi_id"]).reset_index(drop=True)


def load_mgi_genepheno() -> pd.DataFrame:
    """MGI_GenePheno.rpt, one row per (annotation row, marker)."""
    df = pd.read_csv(path("mgi/MGI_GenePheno.rpt"), sep="\t", header=None, dtype=str, quoting=3, index_col=False,
                     names=GP_COLS, usecols=range(8))
    df["mgi_id"] = df["mgi_id"].str.split("|")
    df = df.explode("mgi_id")
    df["mgi_id"] = df["mgi_id"].str.strip()
    return df.reset_index(drop=True)


def mouse_gene_labels(gp: pd.DataFrame, spine_ids, pmid_only: bool = False) -> pd.DataFrame:
    """Per mouse marker: characterised (>= 1 row), n_annotations (distinct genotype x MP), spine flag and terms."""
    spine_ids = set(spine_ids)
    g = gp[gp["pmid"].notna() & (gp["pmid"].str.strip() != "")] if pmid_only else gp
    g = g[["mgi_id", "genotype_id", "mp_id"]].drop_duplicates()
    n = g.groupby("mgi_id").size().rename("n_annotations")
    sp = g[g["mp_id"].isin(spine_ids)]
    terms = sp.groupby("mgi_id")["mp_id"].agg(lambda s: "|".join(sorted(set(s)))).rename("spine_terms")
    out = pd.concat([n, terms], axis=1).reset_index()
    out["characterised"] = True
    out["spine"] = out["spine_terms"].notna()
    out["spine_terms"] = out["spine_terms"].fillna("")
    return out[["mgi_id", "characterised", "n_annotations", "spine", "spine_terms"]]


def _is_xray(name) -> bool:
    return isinstance(name, str) and name.strip().lower().startswith("x-ray")


def load_impc(spine_ids) -> pd.DataFrame:
    """Per mouse marker from IMPC release files: xray_done (successful X-ray procedure in >= 1 colony) and
    spine (significant X-ray call with an MP term of the spine-curvature set)."""
    spine_ids = set(spine_ids)
    pc = pd.read_csv(path("impc/procedureCompletenessAndPhenotypeHits.csv.gz"), dtype=str,
                     usecols=["Gene Accession Id", "Procedure Name: Successful"])
    return impc_gene_labels(pc, pd.read_csv(path("impc/genotype-phenotype-assertions-ALL.csv.gz"), dtype=str,
                                            usecols=["marker_accession_id", "procedure_name", "mp_term_id"]),
                            spine_ids)


def impc_gene_labels(completeness: pd.DataFrame, assertions: pd.DataFrame, spine_ids) -> pd.DataFrame:
    done = completeness["Procedure Name: Successful"].fillna("").map(
        lambda s: any(_is_xray(x) for x in s.split("|")))
    xray = set(completeness.loc[done, "Gene Accession Id"].dropna())
    a = assertions[assertions["procedure_name"].map(_is_xray) & assertions["mp_term_id"].isin(set(spine_ids))]
    terms = a.groupby("marker_accession_id")["mp_term_id"].agg(lambda s: "|".join(sorted(set(s))))
    ids = sorted(xray | set(terms.index))
    out = pd.DataFrame({"mgi_id": ids})
    out["xray_done"] = out["mgi_id"].isin(xray)
    out["spine_terms"] = out["mgi_id"].map(terms).fillna("")
    out["spine"] = out["spine_terms"] != ""
    return out


# -------------------------------------------------------------------------------------------------------- zebrafish
def load_zfin_orthology() -> pd.DataFrame:
    """Distinct (zfin_id, hgnc_id) pairs from ZFIN human_orthos.txt (HGNC ID is given as a bare number)."""
    df = pd.read_csv(path("zfin/human_orthos.txt"), sep="\t", header=None, names=HO_COLS, dtype=str, quoting=3)
    df = df[df["hgnc_num"].notna() & df["hgnc_num"].str.fullmatch(r"\d+")]
    df = pd.DataFrame({"zfin_id": df["zfin_id"], "hgnc_id": "HGNC:" + df["hgnc_num"]})
    return df.drop_duplicates().sort_values(["hgnc_id", "zfin_id"]).reset_index(drop=True)


def load_zfin_phenotype() -> pd.DataFrame:
    return pd.read_csv(path("zfin/phenoGeneCleanData_fish.txt"), sep="\t", header=None, names=PG_COLS, dtype=str,
                       quoting=3)


def load_fish_components() -> pd.DataFrame:
    return pd.read_csv(path("zfin/fish_components_fish.txt"), sep="\t", header=None, names=FC_COLS, dtype=str,
                       quoting=3)


def fish_evidence_class(fc: pd.DataFrame) -> pd.Series:
    """fish_id -> 'stable_mutant' (every affector is ZDB-ALT-) or 'knockdown_or_f0' (any MRPHLNO / CRISPR / TALEN)
    or 'other' (any affector of another or missing type)."""
    typ = fc["affector_id"].fillna("").str.extract(r"^ZDB-([A-Z]+)-")[0].fillna("NA")
    g = typ.groupby(fc["fish_id"]).agg(lambda s: frozenset(s))

    def cls(s: frozenset) -> str:
        if s == {"ALT"}:
            return "stable_mutant"
        if s & {"MRPHLNO", "CRISPR", "TALEN"}:
            return "knockdown_or_f0"
        return "other"
    return g.map(cls).rename("evidence_class")


def classify_statements(pg: pd.DataFrame, spine_sets: dict[str, set[str]], stages: pd.DataFrame) -> pd.DataFrame:
    """Add to each ZFIN statement: is_q (curvature quality, tag abnormal), entity_class ('vertebral', 'notochord',
    'body', 'other') and end_begin_h (begin hours of the END stage; NaN if start or end stage is 'Unknown')."""
    out = pg.copy()
    sup, sub = out["e1_super_id"].fillna(""), out["e1_sub_id"].fillna("")
    vert = sup.isin(spine_sets["vertebral"]) | sub.isin(spine_sets["vertebral"])
    noto = (sup.isin(spine_sets["notochord"]) | sub.isin(spine_sets["notochord"])) & ~vert
    body = (~vert & ~noto & sup.isin(set(ZFA_BODY))
            & ((sub == "") | sub.str.startswith("BSPO:") | (sub == ZFA_AXIS)))
    out["entity_class"] = np.select([vert, noto, body], ["vertebral", "notochord", "body"], default="other")
    out["is_q"] = out["q_id"].isin(set(PATO_CURVATURE)) & (out["tag"] == "abnormal")
    begin = dict(zip(stages["stage_id"], stages["begin_h"].astype(float)))
    known = (out["start_stage_id"] != STAGE_UNKNOWN) & (out["end_stage_id"] != STAGE_UNKNOWN) \
        & out["start_stage_id"].isin(begin) & out["end_stage_id"].isin(begin)
    out["end_begin_h"] = out["end_stage_id"].map(begin).where(known)
    return out


def statement_flags(cs: pd.DataFrame) -> pd.DataFrame:
    """Boolean label columns per classified statement (design 1.6)."""
    q, ec, h = cs["is_q"], cs["entity_class"], cs["end_begin_h"]
    spine_type = ec.isin(["vertebral", "notochord"])
    body = ec == "body"
    f = pd.DataFrame(index=cs.index)
    f["strict"] = q & (spine_type | (body & (h >= VERTEBRAL_PERIOD_H)))
    f["broad"] = q & (spine_type | body)
    f["strict_72h"] = q & (spine_type | (body & (h >= 72.0)))
    f["strict_720h"] = q & (spine_type | (body & (h >= 720.0)))
    f["vertebral_only"] = q & ((ec == "vertebral") | (body & (h >= VERTEBRAL_PERIOD_H)))
    return f


ZF_LABELS = ["strict", "broad", "strict_72h", "strict_720h", "vertebral_only"]


def zfish_gene_labels(cs: pd.DataFrame, fish_class: pd.Series, stable_only: bool = True) -> pd.DataFrame:
    """Per zebrafish gene: characterised, n_annotations (distinct statement tuples), label flags and strict terms.
    ``cs`` = classified statements; ``fish_class`` = fish_id -> evidence class."""
    d = cs.join(statement_flags(cs))
    d["evidence_class"] = d["fish_id"].map(fish_class).fillna("other")
    d = d[d["evidence_class"] == "stable_mutant"] if stable_only else d
    if d.empty:
        return pd.DataFrame(columns=["zfin_id", "characterised", "n_annotations", *ZF_LABELS, "strict_terms"])
    key = d[STATEMENT_KEY].fillna("")
    n = (~key.assign(g=d["gene_id"]).duplicated()).groupby(d["gene_id"]).sum().rename("n_annotations")
    flags = d.groupby("gene_id")[ZF_LABELS].any()
    ent = d["e1_super_id"].fillna("") + np.where(d["e1_sub_id"].fillna("") != "", "^" + d["e1_sub_id"].fillna(""), "")
    term = (ent + "|" + d["q_id"].fillna(""))[d["strict"]]
    terms = term.groupby(d.loc[d["strict"], "gene_id"]).agg(lambda s: ";".join(sorted(set(s)))).rename("strict_terms")
    out = pd.concat([n, flags, terms], axis=1).reset_index().rename(columns={"gene_id": "zfin_id", "index": "zfin_id"})
    out["characterised"] = True
    out["strict_terms"] = out["strict_terms"].fillna("")
    out["n_annotations"] = out["n_annotations"].astype(int)
    return out[["zfin_id", "characterised", "n_annotations", *ZF_LABELS, "strict_terms"]]


# ------------------------------------------------------------------------------------------- model gene -> human
def to_human(gene_labels: pd.DataFrame, pairs: pd.DataFrame, id_col: str, flag_cols: list[str],
             count_cols: list[str], term_cols: list[str], term_sep: str = "|") -> pd.DataFrame:
    """Aggregate model-organism gene labels to human genes over ALL orthologues (design 1.3): flags = logical OR,
    counts = sum, terms = sorted union.  Returns one row per hgnc_id present in ``pairs`` with n_orthologues and
    one_to_one (exactly one orthologue which has exactly one human partner)."""
    p = pairs[[id_col, "hgnc_id"]].drop_duplicates()
    n_h = p.groupby(id_col)["hgnc_id"].transform("size")
    n_m = p.groupby("hgnc_id")[id_col].transform("size")
    p = p.assign(_one=(n_h == 1) & (n_m == 1))
    m = p.merge(gene_labels, on=id_col, how="left")
    for c in flag_cols:
        m[c] = m[c].eq(True)
    for c in count_cols:
        m[c] = m[c].fillna(0).astype(int)
    for c in term_cols:
        m[c] = m[c].fillna("")
    g = m.groupby("hgnc_id", sort=True)
    out = pd.DataFrame({"n_orthologues": g[id_col].nunique(), "one_to_one": g["_one"].all()})
    out["orthologue_ids"] = g[id_col].agg(lambda s: "|".join(sorted(set(s))))
    for c in flag_cols:
        out[c] = g[c].any()
    for c in count_cols:
        out[c] = g[c].sum()
    for c in term_cols:
        out[c] = g[c].agg(lambda s: term_sep.join(sorted({t for v in s for t in v.split(term_sep) if t})))
    return out.reset_index()
