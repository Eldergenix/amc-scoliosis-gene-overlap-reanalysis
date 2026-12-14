"""M5: mechanism polarity (ClinVar, Gene2Phenotype, cited literature) and gestational expression windows."""
from __future__ import annotations

import gzip
import json
import re

import numpy as np
import pandas as pd

from . import EXTERNAL, RAW
from . import causal as ca
from .m5_fetch import fetch_gz

EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest"
G2P_URL = "https://www.ebi.ac.uk/gene2phenotype/api/panel/all/download/"

# ----------------------------------------------------------------------------------------------------------------
# ClinVar (GRCh38 VCF, molecular consequence field MC)
# ----------------------------------------------------------------------------------------------------------------
def clinvar_lof_rule(n_plp, n_trunc) -> np.ndarray:
    """Pre-registered rule: n_PLP >= 10 and truncating share >= 0.50."""
    n_plp, n_trunc = np.asarray(n_plp, float), np.asarray(n_trunc, float)
    share = np.divide(n_trunc, n_plp, out=np.zeros_like(n_trunc), where=n_plp > 0)
    return (n_plp >= ca.CLINVAR_MIN_PLP) & (share >= ca.CLINVAR_TRUNC_SHARE)


def clinvar_vcf_counts(lines, entrez_ids: set[str]) -> pd.DataFrame:
    """Per gene: P/LP records (>= 1 star, GENEINFO naming exactly one gene) and how many are truncating."""
    n_plp = {g: 0 for g in entrez_ids}
    n_tr = {g: 0 for g in entrez_ids}
    for ln in lines:
        if ln.startswith("#"):
            continue
        info = dict(kv.split("=", 1) for kv in ln.rstrip("\n").split("\t")[7].split(";") if "=" in kv)
        genes = [x.split(":")[-1] for x in info.get("GENEINFO", "").split("|") if x]
        if len(genes) != 1 or genes[0] not in entrez_ids:
            continue
        if info.get("CLNSIG") not in ca.CLINVAR_PLP or info.get("CLNREVSTAT") not in ca.CLINVAR_REVIEW_OK:
            continue
        n_plp[genes[0]] += 1
        terms = {t.split("|")[-1] for t in info.get("MC", "").split(",") if t}
        n_tr[genes[0]] += bool(terms.intersection(ca.CLINVAR_TRUNCATING_MC))
    out = pd.DataFrame({"entrez_id": sorted(entrez_ids, key=int)})
    out["clinvar_n_plp"] = out["entrez_id"].map(n_plp)
    out["clinvar_n_truncating"] = out["entrez_id"].map(n_tr)
    out["clinvar_lof_supported"] = clinvar_lof_rule(out["clinvar_n_plp"], out["clinvar_n_truncating"])
    return out


# ----------------------------------------------------------------------------------------------------------------
# Gene2Phenotype
# ----------------------------------------------------------------------------------------------------------------
def g2p_evidence() -> pd.DataFrame:
    """One row per usable G2P record: hgnc_id, class (LoF / GoF / DN), g2p id, disease, support, PMIDs."""
    p = fetch_gz(G2P_URL, "g2p/G2P_all_panels.csv.gz", timeout=180)
    g = pd.read_csv(p, dtype=str)
    g = g[g["confidence"].isin(ca.G2P_CONFIDENCE_OK) & g["hgnc id"].notna()].copy()
    g["evidence_class"] = g["molecular mechanism"].map(ca.G2P_MECHANISM_MAP)
    g = g[g["evidence_class"].notna()]
    return pd.DataFrame({"hgnc_id": "HGNC:" + g["hgnc id"], "evidence_class": g["evidence_class"],
                         "g2p_id": g["g2p id"], "disease": g["disease name"],
                         "allelic_requirement": g["allelic requirement"], "confidence": g["confidence"],
                         "support": g["molecular mechanism support"], "pmids": g["publications"].fillna("")
                         }).sort_values(["hgnc_id", "g2p_id"]).reset_index(drop=True)


# ----------------------------------------------------------------------------------------------------------------
# Literature-curated evidence. Every quote is checked verbatim against the retrieved, cached source text.
# ----------------------------------------------------------------------------------------------------------------
LIT_SOURCES = {
    "latypova2021": {"citation": "Latypova et al. 2021, Genes 12:1052", "pmid": "34356068",
                     "kind": "local", "path": "latypova_2021_fulltext_pmc.txt"},
    "whittle2020": {"citation": "Whittle et al. 2020, EMBO Mol Med 12:e12356", "pmid": "33016623",
                    "kind": "pmc", "pmcid": "PMC7645368"},
    "zhu2014": {"citation": "Zhu et al. 2014, PLoS Genet 10:e1004589", "pmid": "25340332",
                "kind": "pmc", "pmcid": "PMC4207604"},
    "schiaffino2015": {"citation": "Schiaffino et al. 2015, Skelet Muscle 5:22", "pmid": "26180627",
                       "kind": "pmc", "pmcid": "PMC4502549"},
    "coste2013": {"citation": "Coste et al. 2013, Proc Natl Acad Sci USA 110:4667", "pmid": "23487782",
                  "kind": "epmc_record"},
    "hoffmann2006": {"citation": "Hoffmann et al. 2006, Am J Hum Genet 79:303", "pmid": "16826520",
                     "kind": "epmc_record"},
}

LIT_MECHANISM = [
    # (symbol, hgnc_id, class, source key, verbatim quote)
    ("CHRNG", "HGNC:1967", "LoF", "latypova2021",
     "mutations of CHRNG that cause MPS are loss of function mutations"),
    ("CHRNG", "HGNC:1967", "LoF", "hoffmann2006",
     "Escobar syndrome is a prenatal myasthenia caused by disruption of the acetylcholine receptor fetal gamma subunit"),
    ("MYH3", "HGNC:7573", "GoF", "whittle2020",
     "suggesting that the mutant allele causes notochord and vertebral abnormalities through a mechanical "
     "increase in muscle tension"),
    ("MYH3", "HGNC:7573", "LoF", "whittle2020",
     "suggests that some mutations may also contribute to disease pathogenesis through a loss of function or "
     "hypomorphic mechanism"),
    ("TNNI2", "HGNC:11946", "GoF", "zhu2014",
     "The gain-of-function Tnni2 K175del mutation resulted in the enhanced ability to transactivate Hif3a and "
     "the reduced vegf expression"),
    ("PIEZO2", "HGNC:26270", "GoF", "coste2013",
     "Gain-of-function mutations in the mechanically activated ion channel PIEZO2 cause a subtype of Distal "
     "Arthrogryposis"),
]
LIT_MECHANISM_NOTES = {
    ("MYH3", "GoF"): "the source describes a hypercontractile, increased-tension effect of the dominant "
                     "missense allele; it does not use the words 'gain of function'",
}

LIT_WINDOWS = [
    # (symbol, hgnc_id, window_class, week_n, source key, quote)
    ("CHRNG", "HGNC:1967", "prenatal_only", 33, "latypova2021",
     "the CHRNG encoded protein is only expressed up to the 33rd week of pregnancy"),
    ("MYH3", "HGNC:7573", "developmental_perinatal", None, "schiaffino2015",
     "These myosin isoforms are transiently expressed during embryonic and fetal development and disappear "
     "shortly after birth when adult fast and slow myosins become prevalent"),
    ("MYH8", "HGNC:7578", "developmental_perinatal", None, "schiaffino2015",
     "These myosin isoforms are transiently expressed during embryonic and fetal development and disappear "
     "shortly after birth when adult fast and slow myosins become prevalent"),
]

LIT_EDGES = [
    # (source symbol, source hgnc, target symbol, target hgnc, sign, source key, quote)
    ("TNNI2", "HGNC:11946", "HIF3A", "HGNC:15825", 1, "zhu2014",
     "the mutant tnni2 protein had a higher capacity to transactivate Hif3a than the wild-type protein"),
    ("HIF3A", "HGNC:15825", "VEGFA", "HGNC:12680", -1, "zhu2014",
     "suggesting that hif3a counteracted hif1a-induced Vegf expression in DA2B mice"),
]

LIT_DRUGS = [
    # (drug name, target symbol, target hgnc, tau, action as stated, source key, quote)
    ("PARA-AMINOBLEBBISTATIN", "MYH3", "HGNC:7573", -1, "myosin ATPase inhibitor", "whittle2020",
     "with the myosin ATPase inhibitor, para-aminoblebbistatin, which decreases actin-myosin affinity, "
     "normalized the notochord phenotype"),
]


def _norm(text: str) -> str:
    text = re.sub(r"<[^>]+>", " ", text)
    text = re.sub(r"[\u2010\u2011\u2012\u2013\u2014\u2212]", "-", text)
    return re.sub(r"\s+", " ", text).lower()


def source_text(key: str) -> str:
    """Normalized text of a literature source (retrieved through the fetch cache)."""
    s = LIT_SOURCES[key]
    if s["kind"] == "local":
        return _norm((RAW / s["path"]).read_text(errors="replace"))
    if s["kind"] == "pmc":
        p = fetch_gz(f"{EPMC}/{s['pmcid']}/fullTextXML", f"literature/{s['pmcid']}.xml.gz", timeout=120)
        with gzip.open(p, "rt", errors="replace") as fh:
            return _norm(fh.read())
    p = fetch_gz(f"{EPMC}/search", f"literature/epmc_record_pmid{s['pmid']}.json.gz",
                 params={"query": f"EXT_ID:{s['pmid']} AND SRC:MED", "format": "json", "resultType": "core"},
                 timeout=120)
    with gzip.open(p, "rt") as fh:
        res = json.load(fh)["resultList"]["result"]
    if len(res) != 1 or str(res[0].get("pmid")) != s["pmid"]:
        raise RuntimeError(f"Europe PMC record for PMID {s['pmid']} not found")
    return _norm(res[0].get("title", "") + " " + res[0].get("abstractText", ""))


def verify_quotes() -> pd.DataFrame:
    """Check that every curated quote occurs verbatim (after whitespace / dash normalization) in its source."""
    rows = []
    texts = {k: source_text(k) for k in LIT_SOURCES}
    for kind, table, qi, si in (("mechanism", LIT_MECHANISM, 4, 3), ("window", LIT_WINDOWS, 5, 4),
                                ("edge", LIT_EDGES, 6, 5), ("drug", LIT_DRUGS, 6, 5)):
        for rec in table:
            rows.append({"kind": kind, "subject": rec[0], "source": rec[si], "pmid": LIT_SOURCES[rec[si]]["pmid"],
                         "quote": rec[qi], "found_verbatim": _norm(rec[qi]) in texts[rec[si]]})
    out = pd.DataFrame(rows)
    if not out["found_verbatim"].all():
        raise RuntimeError("curated quote not found in its source:\n" + out[~out["found_verbatim"]].to_string())
    return out


def _cite(key: str) -> str:
    s = LIT_SOURCES[key]
    return f"{s['citation']} (PMID {s['pmid']})"


# ----------------------------------------------------------------------------------------------------------------
# Combination
# ----------------------------------------------------------------------------------------------------------------
def combine_call(has_lof: bool, has_gof: bool, has_dn: bool) -> str:
    if has_dn or (has_lof and has_gof):
        return "mixed"
    if has_gof:
        return "+1"
    if has_lof:
        return "-1"
    return "unknown"


def mechanism_table(genes: pd.DataFrame, clinvar: pd.DataFrame, g2p: pd.DataFrame, table1: pd.DataFrame
                    ) -> pd.DataFrame:
    """Gene-level mechanism calls with their evidence. ``genes``: hgnc_id, approved_symbol, entrez_id, partition."""
    out = genes[["hgnc_id", "approved_symbol", "partition", "entrez_id"]].copy()
    out["entrez_id"] = out["entrez_id"].astype(float).astype("Int64").astype(str)
    out = out.merge(clinvar, on="entrez_id", how="left")
    lit = pd.DataFrame(LIT_MECHANISM, columns=["symbol", "hgnc_id", "evidence_class", "source_key", "quote"])
    rows = []
    for r in out.itertuples(index=False):
        gg = g2p[g2p["hgnc_id"] == r.hgnc_id]
        ll = lit[lit["hgnc_id"] == r.hgnc_id]
        if len(ll) and not (ll["symbol"] == r.approved_symbol).all():
            raise RuntimeError(f"curated HGNC ID / symbol mismatch for {r.hgnc_id}")
        cv = bool(r.clinvar_lof_supported) if pd.notna(r.clinvar_lof_supported) else False
        ev = {c: bool((gg["evidence_class"] == c).any()) or bool((ll["evidence_class"] == c).any())
              for c in ("LoF", "GoF", "DN")}
        ev["LoF"] = ev["LoF"] or cv
        call = combine_call(ev["LoF"], ev["GoF"], ev["DN"])
        types, src = [], []
        if cv:
            types.append("ClinVar molecular consequence")
            src.append(f"ClinVar VCF: {int(r.clinvar_n_truncating)} truncating of {int(r.clinvar_n_plp)} "
                       f"P/LP records (LoF)")
        if len(gg):
            types.append("Gene2Phenotype")
            src += [f"G2P {x.g2p_id} [{x.evidence_class}; {x.support}; {x.confidence}; {x.disease}"
                    + (f"; PMID {x.pmids.replace('; ', ',')}" if x.pmids else "") + "]"
                    for x in gg.itertuples(index=False)]
        if len(ll):
            types.append("literature_curated")
            for x in ll.itertuples(index=False):
                note = LIT_MECHANISM_NOTES.get((x.symbol, x.evidence_class))
                src.append(f"{_cite(x.source_key)} [{x.evidence_class}: \"{x.quote}\""
                           + (f"; note: {note}" if note else "") + "]")
        g2p_sup = sorted(set(gg["support"])) if len(gg) else []
        rows.append({"gene": r.approved_symbol, "hgnc_id": r.hgnc_id, "partition": r.partition, "call": call,
                     "has_lof_evidence": ev["LoF"], "has_gof_evidence": ev["GoF"], "has_dn_evidence": ev["DN"],
                     "evidence_type": "; ".join(types), "source": " | ".join(src),
                     "g2p_support": ";".join(g2p_sup), "n_g2p_records": int(len(gg)),
                     "clinvar_n_plp": r.clinvar_n_plp, "clinvar_n_truncating": r.clinvar_n_truncating,
                     "clinvar_truncating_share": r.clinvar_truncating_share,
                     "clinvar_lof_supported": cv})
    m = pd.DataFrame(rows)
    cat = table1.dropna(subset=["hgnc_id"]).drop_duplicates("hgnc_id").set_index("hgnc_id")["table1_category"]
    m["table1_category"] = m["hgnc_id"].map(cat)
    m.loc[m["table1_category"].isna() & (m["partition"] == "amc_sc_intersection"), "table1_category"] = \
        "Not in Table 1"
    m.loc[m["partition"] == "amc_only", "table1_category"] = "AMC-only"
    return m.sort_values("hgnc_id", key=lambda s: s.str[5:].astype(int)).reset_index(drop=True)


# ----------------------------------------------------------------------------------------------------------------
# Expression windows
# ----------------------------------------------------------------------------------------------------------------
def expression_windows(genes: pd.DataFrame, evodevo: pd.DataFrame | None, evodevo_status: str) -> pd.DataFrame:
    """Window class per gene. ``evodevo``: ensembl_gene_id, postnatal_max_tpm, postnatal_organs, prenatal_max_tpm,
    or None when the resource could not be retrieved (``evodevo_status`` then says why)."""
    lit = pd.DataFrame(LIT_WINDOWS, columns=["symbol", "hgnc_id", "window_class", "week_n", "source_key", "quote"])
    out = genes[["hgnc_id", "approved_symbol", "partition", "ensembl_gene_id"]].copy()
    if evodevo is not None:
        out = out.merge(evodevo, on="ensembl_gene_id", how="left")
    else:
        out["postnatal_max_tpm"] = np.nan
        out["prenatal_max_tpm"] = np.nan
        out["postnatal_organs"] = ""
    rows = []
    for r in out.itertuples(index=False):
        ll = lit[lit["hgnc_id"] == r.hgnc_id]
        if len(ll) and not (ll["symbol"] == r.approved_symbol).all():
            raise RuntimeError(f"curated HGNC ID / symbol mismatch for {r.hgnc_id}")
        ed_sustained = pd.notna(r.postnatal_max_tpm) and r.postnatal_max_tpm >= ca.TPM_EXPRESSED
        if len(ll):
            x = ll.iloc[0]
            wc, wk = x["window_class"], x["week_n"]
            src = f"{_cite(x['source_key'])}: \"{x['quote']}\""
            st = "literature_curated"
        elif ed_sustained:
            wc, wk, st = "sustained", None, "database"
            src = (f"Evo-Devo E-MTAB-6814 (Expression Atlas): postnatal median TPM {r.postnatal_max_tpm:.1f} in "
                   f"{r.postnatal_organs}")
        else:
            wc, wk, st = "unknown", None, "none"
            if evodevo is None:
                src = f"window unknown (Evo-Devo not assessed: {evodevo_status})"
            elif pd.isna(r.postnatal_max_tpm):
                src = "window unknown (gene absent from Evo-Devo table)"
            else:
                src = ("window unknown (no postnatal median TPM >= 1 in the 7 Evo-Devo organs; skeletal muscle, "
                       "bone and cartilage are not covered)")
        rows.append({"gene": r.approved_symbol, "hgnc_id": r.hgnc_id, "partition": r.partition,
                     "window_class": wc, "prenatal_until_week": wk, "source": src, "source_type": st,
                     "evodevo_postnatal_max_tpm": r.postnatal_max_tpm, "evodevo_prenatal_max_tpm": r.prenatal_max_tpm,
                     "evodevo_postnatal_organs": r.postnatal_organs if isinstance(r.postnatal_organs, str) else ""})
    w = pd.DataFrame(rows)
    w["prenatal_until_week"] = w["prenatal_until_week"].astype("Int64")
    return w.sort_values("hgnc_id", key=lambda s: s.str[5:].astype(int)).reset_index(drop=True)


EVODEVO_BASE = "https://ftp.ebi.ac.uk/pub/databases/microarray/data/atlas/experiments/E-MTAB-6814/"
EVODEVO_ORGANS_NOTE = ("forebrain, hindbrain, heart, kidney, liver, ovary, testis; prenatal samples 4-19 weeks "
                       "post conception; no skeletal muscle, bone or cartilage")
EVODEVO_FILTER = ("rows whose first field is the Ensembl gene ID of one of the 441 harmonized AMC genes (in_A); "
                  "the header line is not part of this extract")


def evodevo_groups() -> pd.DataFrame:
    """Assay groups of E-MTAB-6814 (Expression Atlas): id, developmental stage, organ, prenatal flag."""
    p = fetch_gz(EVODEVO_BASE + "E-MTAB-6814-configuration.xml", "evodevo/E-MTAB-6814-configuration.xml.gz")
    with gzip.open(p, "rt") as fh:
        xml = fh.read()
    rows = [{"group": gid, "stage": lab.split(";")[0].strip(), "organ": lab.split(";")[1].strip()}
            for gid, lab in re.findall(r'<assay_group id="(g\d+)" label="([^"]+)"', xml)]
    g = pd.DataFrame(rows)
    g["prenatal"] = g["stage"].str.contains("post conception")
    return g


def _median_value(cell) -> float:
    """Expression Atlas baseline cells are either one number or 'min,q1,median,q3,max'."""
    if cell is None or (isinstance(cell, float) and np.isnan(cell)) or cell == "":
        return np.nan
    parts = str(cell).split(",")
    return float(parts[2]) if len(parts) == 5 else float(parts[0])


def evodevo_table(tpm: pd.DataFrame, groups: pd.DataFrame) -> pd.DataFrame:
    """Per gene: maximum median TPM over prenatal and over postnatal assay groups, and the postnatal organs with
    median TPM >= 1. ``tpm``: first column Ensembl gene ID, then one column per assay group."""
    gcols = [c for c in tpm.columns if c in set(groups["group"])]
    if len(gcols) != len(groups):
        raise RuntimeError("Evo-Devo assay groups in the TPM table do not match the configuration file")
    vals = tpm[gcols].apply(lambda col: col.map(_median_value)).fillna(0.0)
    meta = groups.set_index("group").loc[gcols]
    is_pre = meta["prenatal"].to_numpy()
    pre, post = vals.loc[:, is_pre], vals.loc[:, ~is_pre]
    organs_post = meta.loc[~is_pre, "organ"].to_numpy()
    rows = []
    for i in range(len(tpm)):
        expressed = (post.iloc[i] >= ca.TPM_EXPRESSED).to_numpy()
        rows.append({"ensembl_gene_id": tpm.iloc[i, 0], "prenatal_max_tpm": float(pre.iloc[i].max()),
                     "postnatal_max_tpm": float(post.iloc[i].max()),
                     "postnatal_organs": ";".join(sorted(set(organs_post[expressed])))})
    return pd.DataFrame(rows).drop_duplicates("ensembl_gene_id")


def evodevo_summary(ensembl_ids: set[str]) -> pd.DataFrame:
    """Fetch (stream-filtered to the requested genes) and summarize the Evo-Devo TPM table.

    The column header (GeneID, Gene Name, g1 ... g119) is taken from a separate range request for the first
    16 kB of the same file, because the row filter keeps gene rows only.
    """
    from .m5_fetch import fetch_filtered
    url = EVODEVO_BASE + "E-MTAB-6814-tpms.tsv"
    ph = fetch_gz(url, "evodevo/E-MTAB-6814-tpms_first16kB.tsv.gz",
                  headers={"Range": "bytes=0-16383", "Accept-Encoding": "identity"})
    with gzip.open(ph, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
    keep = lambda ln: ln.split("\t", 1)[0] in ensembl_ids
    p = fetch_filtered(url, "evodevo/E-MTAB-6814-tpms_amc_genes.tsv.gz", keep, EVODEVO_FILTER,
                       upstream_gzip=False, retries=20)
    t = pd.read_csv(p, sep="\t", header=None, dtype=str)
    if t.shape[1] != len(header) or header[0] != "GeneID":
        raise RuntimeError("Evo-Devo TPM extract does not match the header of the source file")
    t.columns = header
    return evodevo_table(t, evodevo_groups())
