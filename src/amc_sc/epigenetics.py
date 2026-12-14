"""M13 helpers: epigenetic catalogues (Geneimprint, EpiFactors, Levy et al. 2022 episignatures), their mapping
to HGNC IDs, and the exact tests used by the M13 runner.

All catalogue files are read from the cache (data/raw/external/); ``fetch_all`` downloads them through the
fetch adapter. Geneimprint and the episignature table carry gene symbols only, so the symbol is used once, to
obtain an HGNC ID; every later join is by HGNC ID.
"""
from __future__ import annotations

import html
import re
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats as st

from . import EXTERNAL, RAW
from . import hygiene as H

GENEIMPRINT_URL = "https://www.geneimprint.com/site/genes-by-species.Homo+sapiens"
GENEIMPRINT_FILE = EXTERNAL / "geneimprint" / "genes_by_species_Homo_sapiens.html"
EPIFACTORS_BASE = "https://epifactors.autosome.org/public_data/v2.1/"
EPIFACTORS_VERSION = "2.1"
EPIFACTORS_FILES = {"main": "EpiGenes_main.csv", "histones": "EpiGenes_histones.csv",
                    "lncrnas": "EpiGenes_lncrnas.csv"}
LEVY_URL = "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC8756545/fullTextXML"
LEVY_FILE = EXTERNAL / "europepmc" / "PMC8756545_levy2022_fulltext.xml"
LEVY_CITATION = ("Levy MA et al. Novel diagnostic DNA methylation episignatures expand and refine the epigenetic "
                 "landscapes of Mendelian disorders. HGG Adv 2022;3:100075. doi:10.1016/j.xhgg.2021.100075 "
                 "(PMC8756545), Table 1")
FAILURES_M13 = RAW / "fetch_failures_m13.jsonl"
GENEIMPRINT_STATUSES = ("Imprinted", "Predicted", "Not Imprinted", "Unknown", "Conflicting Data",
                        "Provisional Data", "Tissue Dependent")
CHR_RE = re.compile(r"^(?:chr)?(\d{1,2}|X|Y)(?=$|[pq\s.,;:-]|cen)", re.I)


def epifactors_path(kind: str) -> Path:
    return EXTERNAL / "epifactors" / f"v{EPIFACTORS_VERSION}_{EPIFACTORS_FILES[kind]}"


# ----------------------------------------------------------------------------------- fetch
def fetch_all() -> dict:
    """Download the three catalogues through the fetch adapter (cached, hashed in MANIFEST.json).

    Failures are logged to data/raw/fetch_failures_m13.jsonl (the M0-M6 failure log is left untouched)."""
    from . import fetch as F
    old = F.FAILURES
    F.FAILURES = FAILURES_M13
    try:
        out = {"geneimprint": F.fetch(GENEIMPRINT_URL, str(GENEIMPRINT_FILE.relative_to(EXTERNAL))),
               "levy2022": F.fetch(LEVY_URL, str(LEVY_FILE.relative_to(EXTERNAL)))}
        for kind, fname in EPIFACTORS_FILES.items():
            out[f"epifactors_{kind}"] = F.fetch(EPIFACTORS_BASE + fname,
                                                str(epifactors_path(kind).relative_to(EXTERNAL)))
    finally:
        F.FAILURES = old
    return out


# ----------------------------------------------------------------------------- Geneimprint
def _cell_text(fragment: str) -> str:
    return " ".join(html.unescape(re.sub(r"<[^>]+>", " ", fragment)).replace("\xa0", " ").split())


def parse_geneimprint(text: str) -> pd.DataFrame:
    """Rows of the Geneimprint species table: gene, aliases, location, status, expressed_allele."""
    rows = []
    for tr in re.findall(r"<tr[^>]*>(.*?)</tr>", text, flags=re.S | re.I):
        cells = dict(re.findall(r'<td class="(gene|aliases|location|status|allele)"[^>]*>(.*?)</td>', tr,
                                flags=re.S | re.I))
        if len(cells) != 5:
            continue
        rows.append({"gene": _cell_text(cells["gene"]), "aliases": _cell_text(cells["aliases"]),
                     "location": _cell_text(cells["location"]), "status": _cell_text(cells["status"]),
                     "expressed_allele": _cell_text(cells["allele"])})
    df = pd.DataFrame(rows, columns=["gene", "aliases", "location", "status", "expressed_allele"])
    bad = set(df["status"]) - set(GENEIMPRINT_STATUSES)
    if bad:
        raise ValueError(f"unexpected Geneimprint status values: {sorted(bad)}")
    return df


def chromosome(location) -> str | None:
    """Chromosome of a cytoband string ('11p15.5', 'Xq28', '15q11-q13 AS'); None if not parseable."""
    if location is None or (isinstance(location, float) and np.isnan(location)):
        return None
    m = CHR_RE.match(str(location).strip())
    return m.group(1).upper() if m else None


def map_symbol_entry(gene: str, aliases: list[str], location: str, approved: dict, prev: dict, alias: dict,
                     hgnc_chr: dict) -> dict:
    """Pre-registered mapping of one symbol-only catalogue entry to an HGNC ID (design section 1.3).

    Rules in order: approved symbol; unique previous symbol; unique alias symbol; the entry's aliases hit
    exactly one record by approved symbol. A candidate is accepted only if its chromosome equals the entry's
    chromosome (accepted and flagged when the entry's location cannot be parsed)."""
    chrom = chromosome(location)
    tried = []

    def ok(hid):
        if chrom is None:
            return True
        return hgnc_chr.get(hid) == chrom

    cands = []
    if gene in approved:
        cands.append(("approved_symbol", approved[gene]))
    for rule, idx in (("previous_symbol", prev), ("alias_symbol", alias)):
        hits = idx.get(gene, set())
        if len(hits) == 1:
            cands.append((rule, next(iter(hits))))
        elif len(hits) > 1:
            tried.append(f"{rule}: ambiguous ({len(hits)} records)")
    ahits = {approved[a] for a in aliases if a in approved}
    if len(ahits) == 1:
        cands.append(("catalogue_alias_is_approved_symbol", next(iter(ahits))))
    elif len(ahits) > 1:
        tried.append(f"catalogue aliases: ambiguous ({len(ahits)} records)")
    for rule, hid in cands:
        if ok(hid):
            return {"hgnc_id": hid, "mapping_rule": rule, "location_unparsed": chrom is None,
                    "mapping_note": "; ".join(tried)}
        tried.append(f"{rule}: {hid} on chr{hgnc_chr.get(hid)} != chr{chrom}")
    return {"hgnc_id": None, "mapping_rule": "unmapped", "location_unparsed": chrom is None,
            "mapping_note": "; ".join(tried) if tried else "no approved, previous or alias symbol in HGNC"}


def hgnc_tables(hgnc: pd.DataFrame | None = None):
    hgnc = H.load_hgnc() if hgnc is None else hgnc
    approved, prev, alias = H.build_indexes(hgnc)
    hgnc_chr = {h: chromosome(loc) for h, loc in zip(hgnc["hgnc_id"], hgnc["location"])}
    return hgnc, approved, prev, alias, hgnc_chr


def map_geneimprint(gi: pd.DataFrame, hgnc: pd.DataFrame | None = None, lenient: bool = False) -> pd.DataFrame:
    """Entry-level mapping audit.

    ``lenient=False`` is the pre-registered mapping (one row per Geneimprint row). ``lenient=True`` is the
    post hoc sensitivity mapping of deviation D1 (CHANGELOG_m13.md): trailing '*' / '@' are stripped from
    the Geneimprint symbol before the same rules are applied, and an entry that is still unmapped but whose
    stripped symbol S is the stem of approved symbols 'S-<number>' on the same chromosome is treated as a
    cluster-level entry and expanded to one row per member (mapping_rule 'cluster_member')."""
    hgnc, approved, prev, alias, hgnc_chr = hgnc_tables(hgnc)
    sym = dict(zip(hgnc["hgnc_id"], hgnc["symbol"]))
    out = []
    for r in gi.itertuples(index=False):
        al = [a.strip() for a in r.aliases.split(",") if a.strip()]
        g = r.gene.strip()
        if lenient:
            g = re.sub(r"[*@]+$", "", g)
        m = map_symbol_entry(g, al, r.location, approved, prev, alias, hgnc_chr)
        if lenient and m["hgnc_id"] is None:
            chrom = chromosome(r.location)
            pat = re.compile(re.escape(g) + r"-\d+$")
            members = sorted((s, h) for s, h in approved.items()
                             if pat.fullmatch(s) and (chrom is None or hgnc_chr.get(h) == chrom))
            if members:
                for s, h in members:
                    out.append({**r._asdict(), "hgnc_id": h, "mapping_rule": "cluster_member",
                                "location_unparsed": chrom is None,
                                "mapping_note": f"cluster-level entry {r.gene} expanded to {len(members)} members",
                                "approved_symbol": s})
                continue
        out.append({**r._asdict(), **m, "approved_symbol": sym.get(m["hgnc_id"])})
    return pd.DataFrame(out)


def geneimprint_gene_level(audit: pd.DataFrame) -> pd.DataFrame:
    """One row per HGNC ID: imprinted (any row 'Imprinted'), predicted (any row 'Predicted', not imprinted)."""
    m = audit.dropna(subset=["hgnc_id"])
    g = m.groupby("hgnc_id").agg(
        geneimprint_statuses=("status", lambda s: "|".join(sorted(set(s)))),
        geneimprint_alleles=("expressed_allele", lambda s: "|".join(sorted(set(x for x in s if x)))),
        geneimprint_location=("location", "first"),
        n_geneimprint_rows=("status", "size")).reset_index()
    st_sets = m.groupby("hgnc_id")["status"].agg(set)
    g["imprinted"] = g["hgnc_id"].map(lambda h: "Imprinted" in st_sets[h])
    g["imprint_predicted"] = g["hgnc_id"].map(lambda h: "Predicted" in st_sets[h]) & ~g["imprinted"]
    return g.sort_values("hgnc_id").reset_index(drop=True)


# ------------------------------------------------------------------------------- EpiFactors
def _only_rna_modification(function) -> bool:
    if not isinstance(function, str) or not function.strip() or function.strip() == "#":
        return False
    terms = [t.strip() for t in function.split(",") if t.strip()]
    return all(t.lower().startswith("rna modification") for t in terms)


def map_epifactors(tables: dict[str, pd.DataFrame], hgnc: pd.DataFrame | None = None) -> pd.DataFrame:
    """Entry-level table for the three EpiFactors files with an HGNC ID (ID-based mapping).

    ``tables`` maps 'main' / 'histones' / 'lncrnas' to the CSV contents read as strings."""
    hgnc = H.load_hgnc() if hgnc is None else hgnc
    valid = set(hgnc["hgnc_id"])
    by_entrez = {e: h for h, e in zip(hgnc["hgnc_id"], hgnc["entrez_id"]) if isinstance(e, str)}
    entrez_of = {h: e for e, h in by_entrez.items()}
    colmap = {"main": ("HGNC_ID", "GeneID", "HGNC_symbol", "Function"),
              "histones": ("HGNC_ID", "GeneID", "HGNC_Symbol", None),
              "lncrnas": ("HGNC ID", "Entrez gene ID", "HGNC approved symbol", "Function")}
    out = []
    for kind, df in tables.items():
        c_h, c_e, c_s, c_f = colmap[kind]
        for r in df.to_dict("records"):
            raw_h = str(r.get(c_h, "")).strip()
            raw_e = str(r.get(c_e, "")).strip()
            hid = f"HGNC:{raw_h}" if re.fullmatch(r"\d+", raw_h) else (
                raw_h if re.fullmatch(r"HGNC:\d+", raw_h) else None)
            if hid in valid:
                rule = "hgnc_id"
            elif re.fullmatch(r"\d+", raw_e) and raw_e in by_entrez:
                hid, rule = by_entrez[raw_e], "entrez_id"
            else:
                hid, rule = None, "unmapped"
            fn = r.get(c_f) if c_f else None
            out.append({"epifactors_table": kind, "epifactors_symbol": r.get(c_s), "epifactors_hgnc_id": raw_h,
                        "epifactors_entrez_id": raw_e, "function": fn if isinstance(fn, str) else None,
                        "only_rna_modification": _only_rna_modification(fn) if kind == "main" else False,
                        "hgnc_id": hid, "mapping_rule": rule,
                        # upstream inconsistency: the row's HGNC ID and Entrez ID point to different genes
                        "id_discordant": bool(rule == "hgnc_id" and re.fullmatch(r"\d+", raw_e)
                                              and entrez_of.get(hid) not in (None, raw_e))})
    return pd.DataFrame(out)


def epifactors_gene_level(ent: pd.DataFrame) -> pd.DataFrame:
    m = ent.dropna(subset=["hgnc_id"])
    main = m[m["epifactors_table"] == "main"]
    s1a = set(main["hgnc_id"])
    # S1b: drop genes all of whose main rows are RNA-modification-only
    only_rna = main.groupby("hgnc_id")["only_rna_modification"].all()
    s1b = s1a - set(only_rna[only_rna].index)
    s1c = set(m["hgnc_id"])
    fn = main.dropna(subset=["function"]).groupby("hgnc_id")["function"].agg(lambda s: " | ".join(sorted(set(s))))
    tabs = m.groupby("hgnc_id")["epifactors_table"].agg(lambda s: "|".join(sorted(set(s))))
    g = pd.DataFrame({"hgnc_id": sorted(s1c)})
    g["chromatin_regulator"] = g["hgnc_id"].isin(s1a)
    g["chromatin_regulator_no_rna_mod"] = g["hgnc_id"].isin(s1b)
    g["chromatin_regulator_incl_histone_lncrna"] = True
    g["epifactors_tables"] = g["hgnc_id"].map(tabs)
    g["epifactors_function"] = g["hgnc_id"].map(fn)
    return g


# ----------------------------------------------------------------------------- episignatures
def parse_levy_table1(xml_text: str) -> tuple[pd.DataFrame, dict]:
    """Table 1 of Levy et al. 2022 from the JATS XML. Returns (rows, verification info)."""
    root = ET.fromstring(xml_text)
    tw = [t for t in root.iter("table-wrap") if t.get("id") == "tbl1"]
    if len(tw) != 1:
        raise ValueError("Table 1 (table-wrap id=tbl1) not found exactly once")

    def txt(el):
        return " ".join("".join(el.itertext()).split())
    rows = [[txt(c) for c in tr] for tr in tw[0].iter("tr")]
    header, body = rows[0], rows[1:]
    expect = ["Syndrome", "Signature abbreviation", "Underlying gene or region", "OMIM", "Samples",
              "In EpiSign V2 classifier"]
    if header != expect or any(len(r) != 6 for r in body):
        raise ValueError(f"unexpected layout of Levy 2022 Table 1: header {header}")
    df = pd.DataFrame(body, columns=["syndrome", "signature", "gene_or_region", "omim", "n_samples",
                                     "in_episign_v2"])
    ab = root.find(".//abstract")
    abstract = txt(ab) if ab is not None else ""
    m = re.search(r"total of (\d+) episignatures associated with (\d+) genetic syndromes", abstract)
    info = {"n_table_rows": int(len(df)),
            "n_episignatures_stated_in_abstract": int(m.group(1)) if m else None,
            "n_syndromes_stated_in_abstract": int(m.group(2)) if m else None,
            "article_title": txt(root.find(".//article-title"))}
    return df, info


def split_gene_tokens(cell: str) -> list[str]:
    toks = re.split(r"\s*(?:[;,/]|\band\b)\s*", cell)
    return [t.strip() for t in toks if t.strip()]


def map_episignatures(tab: pd.DataFrame, hgnc: pd.DataFrame | None = None) -> pd.DataFrame:
    """One row per (table row, token). Tokens are mapped by approved symbol, unique previous symbol, unique
    alias; region tokens ('Chr...') and unmapped tokens keep hgnc_id = None."""
    hgnc, approved, prev, alias, _ = hgnc_tables(hgnc)
    sym = dict(zip(hgnc["hgnc_id"], hgnc["symbol"]))
    out = []
    for i, r in enumerate(tab.itertuples(index=False)):
        for tok in split_gene_tokens(r.gene_or_region):
            if re.match(r"(?i)^chr", tok) or " " in tok:
                hid, rule = None, "region_not_gene"
            elif tok in approved:
                hid, rule = approved[tok], "approved_symbol"
            elif len(prev.get(tok, ())) == 1:
                hid, rule = next(iter(prev[tok])), "previous_symbol"
            elif len(alias.get(tok, ())) == 1:
                hid, rule = next(iter(alias[tok])), "alias_symbol"
            else:
                hid, rule = None, "unmapped"
            out.append({"table_row": i + 1, "syndrome": r.syndrome, "signature": r.signature,
                        "gene_or_region": r.gene_or_region, "token": tok, "omim": r.omim,
                        "n_samples": r.n_samples, "in_episign_v2": r.in_episign_v2,
                        "hgnc_id": hid, "approved_symbol": sym.get(hid), "mapping_rule": rule})
    return pd.DataFrame(out)


# ------------------------------------------------------------------------------- statistics
def fisher_2x2(a: int, b: int, c: int, d: int) -> dict:
    """Two-sided Fisher exact test of [[a, b], [c, d]] with conditional-MLE odds ratio and exact 95% CI.

    Rows: group 1 / group 2; columns: flagged / not flagged."""
    table = np.array([[a, b], [c, d]], dtype=int)
    if (table < 0).any():
        raise ValueError("negative cell count")
    p = float(st.fisher_exact(table, alternative="two-sided")[1])
    if table[:, 0].sum() == 0 or table[:, 1].sum() == 0 or table[0].sum() == 0 or table[1].sum() == 0:
        return {"a": a, "b": b, "c": c, "d": d, "odds_ratio": np.nan, "ci_low": np.nan, "ci_high": np.nan,
                "p_fisher": p}
    orr = st.contingency.odds_ratio(table, kind="conditional")
    ci = orr.confidence_interval(0.95)
    return {"a": a, "b": b, "c": c, "d": d, "odds_ratio": float(orr.statistic), "ci_low": float(ci.low),
            "ci_high": float(ci.high), "p_fisher": p}


def fisher_p_by_k(n1: int, n2: int, m: int) -> np.ndarray:
    """Two-sided Fisher p-value for every possible count k of flagged genes in group 1 (index k - k_min)."""
    lo, hi = max(0, m - n2), min(m, n1)
    return np.array([st.fisher_exact([[k, n1 - k], [m - k, n2 - m + k]])[1] for k in range(lo, hi + 1)])


def min_m_for_support(n1: int, n2: int, alpha: float = 0.05, m_max: int = 200) -> int:
    """Smallest number m of flagged genes for which the table with all m in group 1 has two-sided p < alpha."""
    for m in range(1, min(m_max, n1) + 1):
        if st.fisher_exact([[m, n1 - m], [0, n2]])[1] < alpha:
            return m
    raise ValueError("no m up to m_max reaches significance")


def fisher_power(n1: int, n2: int, m: int, odds_ratio: float, alpha: float = 0.05) -> float:
    """Power of the two-sided Fisher exact test conditional on the margins (n1, n2, m), under Fisher's
    non-central hypergeometric distribution with the given odds ratio (group 1 over group 2)."""
    lo, hi = max(0, m - n2), min(m, n1)
    ks = np.arange(lo, hi + 1)
    reject = fisher_p_by_k(n1, n2, m) < alpha
    pmf = st.nchypergeom_fisher.pmf(ks, n1 + n2, n1, m, odds_ratio)
    return float(pmf[reject].sum())


def min_detectable_or(n1: int, n2: int, m: int, alpha: float = 0.05, power: float = 0.80,
                      direction: str = "greater", bound: float = 1e6, tol: float = 1e-6) -> float:
    """Smallest OR > 1 (direction 'greater') or largest OR < 1 ('less') with power >= ``power``;
    np.inf (or 0.0) when the target is not reached at the bound."""
    sgn = 1.0 if direction == "greater" else -1.0
    f = lambda t: fisher_power(n1, n2, m, float(np.exp(sgn * t)), alpha)   # t = |log OR|
    hi = float(np.log(bound))
    if f(hi) < power:
        return float("inf") if sgn > 0 else 0.0
    lo = 0.0
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        if f(mid) >= power:
            hi = mid
        else:
            lo = mid
    return float(np.exp(sgn * hi))


def set_vs_universe(set_ids: set, flagged: set, universe: set) -> dict:
    """Flagged-gene content of a set inside a universe versus the rest of the universe."""
    t = set_ids & universe
    a = len(t & flagged)
    b = len(t) - a
    c = len((universe - t) & flagged)
    d = len(universe) - len(t) - c
    r = fisher_2x2(a, b, c, d)
    K = a + c
    exp = len(t) * K / len(universe) if universe else np.nan
    return {"n_universe": len(universe), "n_flagged_in_universe": K, "n_set_in_universe": len(t),
            "n_flagged_in_set": a, "expected": exp, "fold_enrichment": (a / exp) if exp else np.nan,
            "odds_ratio": r["odds_ratio"], "ci_low": r["ci_low"], "ci_high": r["ci_high"],
            "p_fisher": r["p_fisher"]}
