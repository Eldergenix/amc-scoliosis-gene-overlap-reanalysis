"""M0 data hygiene: harmonize the Latypova et al. (2021) symbols to current HGNC records.

Resolution order for each printed symbol (after ASCII sanitation):
  1. curated correction (typos / unresolvable artifacts catalogued in CURATED), then
  2. exact match to an Approved HGNC symbol, else
  3. unique match among HGNC previous symbols, else
  4. unique match among HGNC alias symbols, else
  5. unresolved (documented, excluded from harmonized sets).
Set membership is then RECOMPUTED per HGNC ID from the raw sets
(in_A = printed in amc_only or amc_sc_intersection; in_S = printed in scoliosis_only or
amc_sc_intersection), which is what moves alias collisions into the intersection.
"""
from __future__ import annotations

import json
import re
import unicodedata
from pathlib import Path

import pandas as pd

from . import EXTERNAL, PROCESSED, RAW

HGNC_FILE = EXTERNAL / "hgnc" / "hgnc_complete_set.txt"
RAW_JSON = RAW / "latypova_2021_genes_raw.json"
SYMBOL_RE = re.compile(r"^[A-Za-z0-9-]+$")
RAW_SETS = ("scoliosis_only", "amc_sc_intersection", "amc_only")
GENE_LOCUS_GROUPS = {"protein-coding gene", "non-coding RNA", "pseudogene"}

# Curated adjudications. confidence: confirmed | probable | unresolved.
# 'target' None means the printed token cannot be assigned to one gene and is excluded.
CURATED = {
    "KHL7": {"target": "KLHL7", "confidence": "confirmed",
             "evidence": "Latypova et al. reference list cites the KLHL7 recessive-disease paper "
                         "(Eur J Med Genet 2019;62:103551); no HGNC symbol KHL7 exists."},
    "BCN2": {"target": "BNC2", "confidence": "probable",
             "evidence": "Letter transposition; BNC2 is an AIS locus in Perez-Machado et al. 2020, "
                         "the paper's literature source for scoliosis genes. Not verified against "
                         "that source's table."},
    "HWE1": {"target": "HUWE1", "confidence": "probable",
             "evidence": "Printed between HOXD13 and IBA57 in the alphabetical AMC-only list, the "
                         "position HUWE1 would occupy. Kiefer & Hall 2019 (closed access) could "
                         "not be consulted, so this is not confirmed."},
    "PTLAH": {"target": None, "confidence": "unresolved",
              "evidence": "Printed immediately after PTHLH; either a duplicate misspelling of PTHLH "
                          "or another gene (alphabetical position also fits the legacy symbol "
                          "PTPLA, now HACD1). Source list not available; excluded."},
    "CACNA1": {"target": None, "confidence": "unresolved",
               "evidence": "Incomplete symbol printed before CACNA1E; candidates include CACNA1A "
                           "and CACNA1S. Source list not available; excluded."},
    "AS1": {"target": None, "confidence": "unresolved",
            "evidence": "Not a gene symbol on its own (antisense suffix); intended locus cannot "
                        "be determined from the paper; excluded."},
}

# Explanations attached to symbols whose outcome is decided by the HGNC lookup itself.
EXPLAIN = {
    "WHCR": "Wolf-Hirschhorn syndrome chromosome region (4p16.3): a cytogenetic region, not a gene; "
            "HGNC has no record for it.",
    "TARP": "No HGNC record under this symbol. TARP is the name of a syndrome (talipes equinovarus, "
            "atrial septal defect, Robin sequence, persistent left superior vena cava) caused by "
            "RBM10, which is already listed in the intersection; the printed token is most likely "
            "the syndrome name entered as a gene.",
    "MKRN3-AS1": "A long non-coding RNA symbol in use in 2021 that is absent from the approved "
                 "records of the HGNC release used here; whether it was withdrawn or merged cannot "
                 "be determined from the approved-only table.",
    "MHS3": "Malignant hyperthermia susceptibility locus 3 (7q21-q22). HGNC lists MHS3 as a previous "
            "symbol of CACNA2D1, so the lookup maps it to that gene; whether the source list meant "
            "the linkage locus or the gene is not known.",
}


def sanitize(symbol: str) -> str:
    """NFKC-normalize and strip; raise if anything outside [A-Za-z0-9-] remains."""
    s = unicodedata.normalize("NFKC", symbol).strip()
    if not SYMBOL_RE.match(s):
        raise ValueError(f"non-ASCII or malformed gene symbol: {symbol!r}")
    return s


def load_hgnc(path: Path = HGNC_FILE) -> pd.DataFrame:
    cols = ["hgnc_id", "symbol", "name", "locus_group", "locus_type", "status", "location",
            "alias_symbol", "prev_symbol", "entrez_id", "ensembl_gene_id"]
    df = pd.read_csv(path, sep="\t", dtype=str, usecols=lambda c: c in cols, low_memory=False)
    missing = set(cols) - set(df.columns)
    if missing:
        raise ValueError(f"HGNC table lacks expected columns: {sorted(missing)}")
    return df[df["status"] == "Approved"].reset_index(drop=True)


def build_indexes(hgnc: pd.DataFrame):
    approved = dict(zip(hgnc["symbol"], hgnc["hgnc_id"]))

    def multi(col):
        idx: dict[str, set] = {}
        sub = hgnc.loc[hgnc[col].notna(), ["hgnc_id", col]]
        for hid, val in zip(sub["hgnc_id"], sub[col]):
            for tok in str(val).split("|"):
                tok = tok.strip().strip('"')
                if tok:
                    idx.setdefault(tok, set()).add(hid)
        return idx
    return approved, multi("prev_symbol"), multi("alias_symbol")


def resolve(symbol: str, approved: dict, prev: dict, alias: dict) -> dict:
    """Resolve one printed symbol; returns resolution type, HGNC ID (or None) and notes."""
    s = sanitize(symbol)
    note = ""
    lookup = s
    rtype_prefix = ""
    if s in CURATED:
        cur = CURATED[s]
        if s in approved:
            raise ValueError(f"curated token {s} is a current approved HGNC symbol; review CURATED")
        if cur["target"] is None:
            cands = sorted(prev.get(s, set()) | alias.get(s, set()))
            return {"resolution": "unresolved_artifact", "hgnc_id": None,
                    "confidence": cur["confidence"],
                    "notes": cur["evidence"] + (f" HGNC alias/previous-symbol hits for this "
                                                f"token: {cands}." if cands else "")}
        lookup, note = cur["target"], cur["evidence"]
        rtype_prefix = "curated_typo->"
        conf = cur["confidence"]
    else:
        conf = "confirmed"
    if lookup in approved:
        extra = sorted((prev.get(lookup, set()) | alias.get(lookup, set())) - {approved[lookup]})
        if extra:
            note += f" Also a previous/alias symbol of {extra}; approved symbol takes precedence."
        return {"resolution": rtype_prefix + "approved", "hgnc_id": approved[lookup],
                "confidence": conf, "notes": note.strip()}
    for kind, idx in (("previous_symbol", prev), ("alias_symbol", alias)):
        hits = idx.get(lookup, set())
        if len(hits) == 1:
            return {"resolution": rtype_prefix + kind, "hgnc_id": next(iter(hits)),
                    "confidence": conf, "notes": note.strip()}
        if len(hits) > 1:
            return {"resolution": "unresolved_ambiguous", "hgnc_id": None, "confidence": "unresolved",
                    "notes": f"{kind} of several HGNC records: {sorted(hits)}. {note}".strip()}
    return {"resolution": "unresolved_not_in_hgnc", "hgnc_id": None, "confidence": "unresolved",
            "notes": ("No approved, previous or alias symbol in HGNC. " + note).strip()}


def harmonize(raw: dict, hgnc: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Return (audit, harmonized). ``audit`` has one row per printed (symbol, set);
    ``harmonized`` has one row per HGNC ID with recomputed membership."""
    approved, prev, alias = build_indexes(hgnc)
    info = hgnc.set_index("hgnc_id")
    rows = []
    for set_name in RAW_SETS:
        for sym in raw["gene_sets"][set_name]:
            r = resolve(sym, approved, prev, alias)
            if sym in EXPLAIN:
                r["notes"] = (r["notes"] + " " + EXPLAIN[sym]).strip()
            rows.append({"raw_symbol": sym, "raw_set": set_name, **r})
    audit = pd.DataFrame(rows)
    for c in ["symbol", "locus_group", "locus_type", "location", "entrez_id", "ensembl_gene_id"]:
        audit[c] = audit["hgnc_id"].map(info[c]) if len(info) else None
    audit = audit.rename(columns={"symbol": "approved_symbol"})
    audit["symbol_changed"] = audit["approved_symbol"].notna() & (audit["approved_symbol"] != audit["raw_symbol"])
    audit["is_gene_locus"] = audit["locus_group"].isin(GENE_LOCUS_GROUPS)

    mapped = audit[audit["hgnc_id"].notna()].copy()
    mapped["in_A_raw"] = mapped["raw_set"].isin(["amc_only", "amc_sc_intersection"])
    mapped["in_S_raw"] = mapped["raw_set"].isin(["scoliosis_only", "amc_sc_intersection"])
    order = {"confirmed": 0, "probable": 1}
    g = mapped.groupby("hgnc_id")
    harmonized = pd.DataFrame({
        "approved_symbol": g["approved_symbol"].first(),
        "in_A": g["in_A_raw"].any(), "in_S": g["in_S_raw"].any(),
        "raw_symbols": g["raw_symbol"].agg(lambda s: "|".join(sorted(set(s)))),
        "raw_sets": g["raw_set"].agg(lambda s: "|".join(sorted(set(s)))),
        "n_raw_entries": g.size(),
        "min_confidence": g["confidence"].agg(lambda s: max(s, key=lambda x: order[x])),
        "locus_group": g["locus_group"].first(), "locus_type": g["locus_type"].first(),
        "location": g["location"].first(), "entrez_id": g["entrez_id"].first(),
        "ensembl_gene_id": g["ensembl_gene_id"].first(),
        "is_gene_locus": g["is_gene_locus"].first(),
    }).reset_index()
    harmonized["partition"] = harmonized.apply(
        lambda r: "amc_sc_intersection" if r.in_A and r.in_S
        else ("amc_only" if r.in_A else "scoliosis_only"), axis=1)
    harmonized["partition_changed"] = harmonized["raw_sets"] != harmonized["partition"]
    # conservative membership: ignore raw entries whose mapping is only 'probable'
    cons = mapped[mapped["confidence"] == "confirmed"].groupby("hgnc_id")
    cA, cS = cons["in_A_raw"].any(), cons["in_S_raw"].any()
    ids = harmonized["hgnc_id"]
    harmonized["in_A_conservative"] = cA.reindex(ids, fill_value=False).to_numpy(bool)
    harmonized["in_S_conservative"] = cS.reindex(ids, fill_value=False).to_numpy(bool)
    final_set = harmonized.set_index("hgnc_id")["partition"]
    audit["final_partition"] = audit["hgnc_id"].map(final_set)
    return audit, harmonized.sort_values("approved_symbol").reset_index(drop=True)


def table1_categories(raw: dict, audit: pd.DataFrame, hgnc: pd.DataFrame) -> pd.DataFrame:
    """Table 1 categories keyed by HGNC ID; the four omitted genes get an explicit label."""
    approved, prev, alias = build_indexes(hgnc)
    sym = hgnc.set_index("hgnc_id")["symbol"]
    rows = []
    t1 = raw["table1_functional_stratification"]
    for cat, genes in t1["categories"].items():
        for gsym in genes:
            r = resolve(gsym, approved, prev, alias)
            rows.append({"raw_symbol": gsym, "table1_category": cat, "hgnc_id": r["hgnc_id"],
                         "listed_in_table1": True})
    for gsym in t1["omitted_from_table1_in_paper"]:
        r = resolve(gsym, approved, prev, alias)
        rows.append({"raw_symbol": gsym, "table1_category": "Omitted from Table 1",
                     "hgnc_id": r["hgnc_id"], "listed_in_table1": False})
    out = pd.DataFrame(rows)
    out["approved_symbol"] = out["hgnc_id"].map(sym)
    return out


def run(raw_json: Path = RAW_JSON, hgnc_path: Path = HGNC_FILE, outdir: Path = PROCESSED) -> dict:
    raw = json.loads(Path(raw_json).read_text())
    hgnc = load_hgnc(hgnc_path)
    audit, harmonized = harmonize(raw, hgnc)
    t1 = table1_categories(raw, audit, hgnc)
    outdir.mkdir(parents=True, exist_ok=True)
    audit.to_csv(outdir / "harmonization_audit.csv", index=False)
    harmonized.to_parquet(outdir / "harmonized_gene_sets.parquet", index=False)
    t1.to_parquet(outdir / "table1_categories.parquet", index=False)
    return {"audit": audit, "harmonized": harmonized, "table1": t1, "hgnc_rows": len(hgnc)}
