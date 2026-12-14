"""M5 runner: sign-aware, time-windowed causal drug repurposing.

``PYTHONPATH=src python -m amc_sc.m5`` regenerates every file in results/m5/ from the cache under
data/raw/external/ (downloading whatever is missing).  All outputs are computational hypotheses for research,
not treatment recommendations.
"""
from __future__ import annotations

import gzip
import json
import re

import numpy as np
import pandas as pd

from . import EXTERNAL, PROCESSED, RAW, RESULTS, SEED
from . import causal as ca
from . import chembl, drugs
from . import mechanism as mech
from .fetch import FetchError, _load_manifest
from .m5_fetch import fetch_filtered, fetch_gz

OUT = RESULTS / "m5"
OMNIPATH_URL = ("https://omnipathdb.org/interactions?datasets=omnipath,dorothea&genesymbols=1"
                "&fields=sources,references,curation_effort,dorothea_level,type,datasets&license=academic&format=tsv")
OMNIPATH_NAME = "omnipath/interactions_omnipath_dorothea.tsv.gz"
SIGNOR_URL = "https://signor.uniroma2.it/getData.php?organism=9606"
SIGNOR_NAME = "signor/signor_human_all.tsv.gz"
CLINVAR_URL = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz"
CLINVAR_NAME = "clinvar/clinvar_GRCh38_amc_genes.vcf.gz"
CLINVAR_FILTER = ("header lines plus records whose INFO/GENEINFO lists the Entrez ID of at least one of the 441 "
                  "harmonized AMC genes (in_A)")
_GENEINFO = re.compile(r"GENEINFO=([^;\t]+)")


def _dump(obj, path):
    def default(o):
        if isinstance(o, (np.integer,)):
            return int(o)
        if isinstance(o, (np.floating,)):
            return None if np.isnan(o) else float(o)
        if isinstance(o, (np.bool_,)):
            return bool(o)
        raise TypeError(type(o))
    path.write_text(json.dumps(obj, indent=2, sort_keys=True, default=default, allow_nan=False))


def _retrieved(name: str) -> str | None:
    e = _load_manifest().get(name)
    return e["retrieved_utc"] if e else None


def _nan_to_none(x):
    return None if x is None or (isinstance(x, float) and np.isnan(x)) else float(x)


# ----------------------------------------------------------------------------------------------------------------
def load_inputs():
    genes = pd.read_parquet(PROCESSED / "harmonized_gene_sets.parquet")
    genes = genes[genes["in_A"]].copy()                       # 229 intersection + 212 AMC-only
    table1 = pd.read_parquet(PROCESSED / "table1_categories.parquet")
    hgnc = pd.read_csv(EXTERNAL / "hgnc" / "hgnc_complete_set.txt", sep="\t", dtype=str)
    return genes, table1, hgnc


def build_graph(hgnc: pd.DataFrame):
    up2h, n_amb = ca.uniprot_to_hgnc(hgnc)
    symbols = dict(zip(hgnc["hgnc_id"], hgnc["symbol"]))
    p_om = fetch_gz(OMNIPATH_URL, OMNIPATH_NAME, timeout=300)
    p_sg = fetch_gz(SIGNOR_URL, SIGNOR_NAME, timeout=300)
    p_about = fetch_gz("https://omnipathdb.org/about?format=text", "omnipath/about.txt.gz")
    om, c_om = ca.parse_omnipath(p_om, up2h)
    sg, c_sg = ca.parse_signor(p_sg, up2h)
    edges, c_merge = ca.merge_edges(om, sg)
    lit = []
    for s_sym, s_id, t_sym, t_id, sign, key, quote in mech.LIT_EDGES:
        if symbols.get(s_id) != s_sym or symbols.get(t_id) != t_sym:
            raise RuntimeError("curated edge: HGNC ID / symbol mismatch")
        lit.append({"source_hgnc": s_id, "target_hgnc": t_id, "sign": sign, "databases": "", "in_omnipath": False,
                    "in_signor": False, "omnipath_dataset": "", "omnipath_resources": "", "omnipath_references": "",
                    "signor_pmids": mech.LIT_SOURCES[key]["pmid"], "source_type": "literature_curated"})
    lit = pd.DataFrame(lit)
    key_db = set(zip(edges["source_hgnc"], edges["target_hgnc"]))
    lit["already_in_database_graph"] = [(a, b) in key_db for a, b in zip(lit["source_hgnc"], lit["target_hgnc"])]
    edges["already_in_database_graph"] = False
    all_edges = pd.concat([edges, lit], ignore_index=True)
    all_edges["source_symbol"] = all_edges["source_hgnc"].map(symbols)
    all_edges["target_symbol"] = all_edges["target_hgnc"].map(symbols)
    with gzip.open(p_about, "rt") as fh:
        about = fh.read().strip()
    info = {"uniprot_accessions_mapped_to_hgnc": len(up2h), "uniprot_accessions_ambiguous_dropped": n_amb,
            "omnipath": c_om, "signor": c_sg, "merge": c_merge,
            "omnipath_server": about.split("Welcome")[0].strip(),
            "omnipath_retrieved_utc": _retrieved(OMNIPATH_NAME), "signor_retrieved_utc": _retrieved(SIGNOR_NAME),
            "literature_curated_edges": int(len(lit)),
            "literature_curated_edges_already_in_database_graph": int(lit["already_in_database_graph"].sum())}
    return all_edges, info, up2h, symbols


def clinvar_table(genes: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    entrez = set(genes["entrez_id"].dropna().astype(float).astype(int).astype(str))

    def keep(line: str) -> bool:
        if line.startswith("#"):
            return True
        m = _GENEINFO.search(line)
        return bool(m) and any(x.split(":")[-1] in entrez for x in m.group(1).split("|"))

    p = fetch_filtered(CLINVAR_URL, CLINVAR_NAME, keep, CLINVAR_FILTER, upstream_gzip=True, retries=12)
    with gzip.open(p, "rt", errors="replace") as fh:
        lines = fh.readlines()
    file_date = next((ln.strip().split("=", 1)[1] for ln in lines if ln.startswith("##fileDate=")), None)
    cv = mech.clinvar_vcf_counts(lines, entrez)
    cv["clinvar_truncating_share"] = np.where(cv["clinvar_n_plp"] > 0,
                                              cv["clinvar_n_truncating"] / cv["clinvar_n_plp"].clip(lower=1), np.nan)
    m = _load_manifest().get(CLINVAR_NAME, {})
    return cv, {"clinvar_vcf_file_date": file_date, "clinvar_retrieved_utc": m.get("retrieved_utc"),
                "clinvar_upstream_sha256": m.get("upstream_sha256"), "clinvar_upstream_bytes": m.get("upstream_bytes"),
                "clinvar_records_kept": int(sum(not ln.startswith("#") for ln in lines))}


def drug_tables(up2h: dict, symbols: dict):
    st = chembl.status()
    version = st["chembl_db_version"]
    mechs = chembl.mechanisms()
    tg = chembl.targets(mechs["target_chembl_id"].dropna().unique().tolist())
    genes, _, hgnc = load_inputs()
    want = set(genes["hgnc_id"]) | set(hgnc.loc[hgnc["symbol"].isin(chembl.HIF_AXIS_SYMBOLS), "hgnc_id"])
    tids = set(tg.loc[tg["accession"].map(up2h).isin(want), "target_chembl_id"])
    mm = mechs[mechs["target_chembl_id"].isin(tids)]
    ids = sorted(set(mm["molecule_chembl_id"].dropna()) | set(mm["parent_molecule_chembl_id"].dropna()))
    mol = chembl.molecules(ids)
    table, counts = drugs.build_drug_table(mechs, tg, mol, up2h, symbols, version)
    hits = chembl.search_molecule("aminoblebbistatin", "aminoblebbistatin")
    lookup = {}
    for h in hits:
        names = [h["pref_name"] or ""] + h["synonyms"]
        if any("aminoblebbistatin" in n.lower() and "para" in n.lower() for n in names):
            lookup["PARA-AMINOBLEBBISTATIN"] = h["molecule_chembl_id"]
    cur = drugs.curated_drug_rows(symbols, lookup)
    table = pd.concat([table, cur], ignore_index=True)
    nmj = set(hgnc.loc[hgnc["symbol"].isin(drugs.NMJ_RECEPTOR_SYMBOLS), "hgnc_id"])
    if len(nmj) != len(drugs.NMJ_RECEPTOR_SYMBOLS):
        raise RuntimeError("muscle nicotinic receptor subunits not all found in HGNC")
    table = drugs.apply_functional_overrides(table, nmj)
    table["is_curarizing"] = drugs.flag_curarizing(table)
    warn = chembl.drug_warnings()
    counts.update(chembl_version=version, chembl_release_date=st.get("chembl_release_date"),
                  chembl_retrieved_utc=_retrieved("chembl/mechanism_offset00000.json.gz"),
                  literature_curated_pairs=int(len(cur)),
                  para_aminoblebbistatin_chembl_lookup=lookup.get("PARA-AMINOBLEBBISTATIN",
                                                                  "not found in ChEMBL by name search"),
                  molecule_records_retrieved=int(len(mol)),
                  functional_override_pairs=int(table["functional_override"].sum()),
                  functional_override_drugs=sorted(table.loc[table["functional_override"], "drug"].dropna().unique()))
    return table, counts, warn


def teratogenicity(warn: pd.DataFrame, chembl_ids: pd.Series, version: str) -> pd.Series:
    """Teratogenicity warnings from ChEMBL drug_warning; 'not assessed' where no such record exists."""
    w = warn[warn["warning_class"].fillna("").str.contains("teratogen", case=False)].copy()
    w["key"] = w["parent_molecule_chembl_id"].fillna(w["molecule_chembl_id"])

    def describe(g):
        bits = sorted({f"{r.warning_type}"
                       + (f", {r.warning_country}" if isinstance(r.warning_country, str) else "")
                       + (f" {int(r.warning_year)}" if pd.notna(r.warning_year) else "") for r in g.itertuples()})
        return f"teratogenicity warning ({version} drug_warning: " + "; ".join(bits) + ")"

    desc = {k: describe(g) for k, g in w.groupby("key")}
    return chembl_ids.map(desc).fillna("not assessed")


def case_scores(table: pd.DataFrame, graphs: dict, beta: float, symbols: dict) -> pd.DataFrame:
    """Scores for the two blueprint cases: gene subtypes MYH3 GoF and TNNI2 GoF, both graphs, both operators."""
    rows = []
    myh3, tnni2 = "HGNC:7573", "HGNC:11946"
    phd = table[table["hgnc_id"].isin(drugs.PHD_HGNC) & (table["tau"] == -1)
                & (table["source_type"] == "database")]["chembl_id"].unique()
    hif_other = table[table["gene"].isin(["HIF1A", "EPAS1", "HIF3A", "VHL"]) & (table["tau"] != 0)
                      & (table["source_type"] == "database")]["chembl_id"].unique()
    myo = table[(table["source_type"] == "literature_curated") & (table["hgnc_id"] == myh3)]["chembl_id"].unique()
    cases = [("MYH3_GoF", myh3, sorted(myo), "curated myosin II ATPase inhibitor"),
             ("TNNI2_GoF", tnni2, sorted(phd), "HIF-prolyl-hydroxylase inhibitor (ChEMBL)"),
             ("TNNI2_GoF", tnni2, sorted(set(hif_other) - set(phd)), "other HIF-axis drug (ChEMBL; context)")]
    name = table.drop_duplicates("chembl_id").set_index("chembl_id")["drug"]
    for gname, (A, nodes) in graphs.items():
        idx = {n: i for i, n in enumerate(nodes)}
        for case, gene, ids, role in cases:
            if not ids:
                continue
            Vd = drugs.drug_matrix(table, ids, nodes)
            v = np.zeros((len(nodes), 1))
            v[idx[gene], 0] = 1.0
            for op, ident in (("K_k1to3", False), ("K0_k0to3", True)):
                KVd = ca.katz_apply(A, Vd, beta, include_identity=ident)
                Kv = ca.katz_apply(A, v, beta, include_identity=ident)[:, 0]
                sc = ca.reversal_score(KVd, Kv)
                for d, s, nd in zip(ids, sc, np.linalg.norm(KVd, axis=0)):
                    t = table[(table["chembl_id"] == d) & (table["tau"] != 0)]
                    rows.append({"case": case, "disease_gene": symbols[gene], "drug": name.get(d), "chembl_id": d,
                                 "role": role, "graph": gname, "operator": op, "reversal_score": s,
                                 "score_defined": bool(np.isfinite(s)),
                                 "disease_vector_propagates": bool(np.linalg.norm(Kv) > 0),
                                 "drug_vector_propagates": bool(nd > 0),
                                 "drug_directed_targets": ";".join(f"{g}({int(x):+d})" for g, x in
                                                                   zip(t["gene"], t["tau"]))})
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------------------------------------------
def run() -> dict:
    np.random.seed(SEED)                                          # no sampler is used; set for completeness
    OUT.mkdir(parents=True, exist_ok=True)
    _dump(ca.PREREGISTRATION, OUT / "m5_preregistration.json")
    genes, table1, hgnc = load_inputs()

    # 1. signed directed graph ------------------------------------------------------------------------------------
    edges, ginfo, up2h, symbols = build_graph(hgnc)
    db_edges = edges[edges["source_type"] == "database"]
    aug_edges = edges[~((edges["source_type"] == "literature_curated") & edges["already_in_database_graph"])]

    # 2. mechanism polarity and expression windows ----------------------------------------------------------------
    quotes = mech.verify_quotes()
    quotes.to_csv(OUT / "literature_quote_verification.csv", index=False)
    cv, cvinfo = clinvar_table(genes)
    g2p = mech.g2p_evidence()
    mt = mech.mechanism_table(genes, cv, g2p, table1)
    mt.to_csv(OUT / "mechanism_annotations.csv", index=False)
    try:
        ed = mech.evodevo_summary(set(genes["ensembl_gene_id"].dropna()))
        ed_status = "retrieved"
    except FetchError as exc:                                     # logged in fetch_failures.jsonl by the adapter
        ed, ed_status = None, f"retrieval failed: {str(exc)[:160]}"
    win = mech.expression_windows(genes, ed, ed_status)
    win.to_csv(OUT / "expression_windows.csv", index=False)

    # 3. drug - target actions ------------------------------------------------------------------------------------
    table, dcounts, warn = drug_tables(up2h, symbols)
    amc = set(genes["hgnc_id"])
    inter = set(genes.loc[genes["partition"] == "amc_sc_intersection", "hgnc_id"])
    table["target_in_amc"] = table["hgnc_id"].isin(amc)
    table["target_in_amc_sc_intersection"] = table["hgnc_id"].isin(inter)
    table = table.sort_values(["chembl_id", "hgnc_id"]).reset_index(drop=True)
    table.to_parquet(OUT / "drug_target_actions.parquet", index=False)

    # 4. filters (before scoring) ---------------------------------------------------------------------------------
    pairs = drugs.build_pairs(table, mt, win)
    rejected = drugs.rejected_table(pairs)
    rejected.to_csv(OUT / "rejected_pairs.csv", index=False)

    # 5. reversal score -------------------------------------------------------------------------------------------
    nodes = sorted(set(edges["source_hgnc"]) | set(edges["target_hgnc"]) | set(table["hgnc_id"]) | amc,
                   key=lambda s: int(s[5:]))
    A = ca.signed_adjacency(db_edges, nodes)
    A_aug = ca.signed_adjacency(aug_edges, nodes)
    rho, n_iter = ca.spectral_radius_abs(A)
    beta = ca.BETA_FRACTION / rho
    scored = drugs.score_pairs(pairs, table, mt, A, nodes, beta)
    sep = drugs.separation_check(scored)
    _dump(sep, OUT / "score_separation.json")
    cases = case_scores(table, {"primary_database_only": (A, nodes), "augmented_with_curated_edges": (A_aug, nodes)},
                        beta, symbols)
    cases.to_csv(OUT / "blueprint_case_scores.csv", index=False)

    out_deg = np.asarray(abs(A).sum(1)).ravel() > 0
    in_graph = np.asarray(abs(A).sum(0)).ravel() + np.asarray(abs(A).sum(1)).ravel() > 0
    idx = {n: i for i, n in enumerate(nodes)}
    cover = lambda ids: {"n": len(ids), "in_graph": int(sum(in_graph[idx[g]] for g in ids)),
                         "with_outgoing_edges": int(sum(out_deg[idx[g]] for g in ids))}
    ginfo.update(nodes_in_graph=int(in_graph.sum()), nodes_in_scoring_universe=len(nodes),
                 edges_database=int(len(db_edges)), edges_augmented=int(len(aug_edges)),
                 spectral_radius_abs=rho, spectral_radius_iterations=n_iter, beta=beta,
                 beta_times_spectral_radius=beta * rho, katz_order=ca.KATZ_ORDER,
                 coverage_intersection_genes=cover(sorted(inter)), coverage_amc_genes=cover(sorted(amc)),
                 coverage_drug_target_genes=cover(sorted(set(table.loc[table["tau"] != 0, "hgnc_id"]))),
                 hgnc_release="2026-11-20", **cvinfo, evodevo_status=ed_status,
                 evodevo_retrieved_utc=_retrieved("evodevo/E-MTAB-6814-tpms_amc_genes.tsv.gz"),
                 g2p_retrieved_utc=_retrieved("g2p/G2P_all_panels.csv.gz"), drug_table=dcounts,
                 disclaimer=ca.DISCLAIMER)
    ov = pairs[pairs["functional_override"]]
    would_be_safe = [ca.sign_filter(1, None if pd.isna(m) else float(m), c)[0] == ca.SAFE
                     for m, c in zip(ov["m"], ov["mechanism_call"])]
    lit_pairs = pairs["source_type"] == "literature_curated"
    ginfo["pipeline_counts"] = {
        "mechanism_calls_all_amc_genes": mt["call"].value_counts().to_dict(),
        "mechanism_calls_intersection": mt.loc[mt["partition"] == "amc_sc_intersection", "call"].value_counts().to_dict(),
        "mechanism_calls_with_clinvar_lof_support": int(mt["clinvar_lof_supported"].sum()),
        "mechanism_calls_resting_only_on_g2p_inferred": int(((mt["evidence_type"] == "Gene2Phenotype")
                                                             & (mt["g2p_support"] == "inferred")).sum()),
        "g2p_records_used": int(len(g2p[g2p["hgnc_id"].isin(amc)])),
        "window_classes": win["window_class"].value_counts().to_dict(),
        "drug_gene_pairs_on_amc_genes_database": int((table["target_in_amc"]
                                                      & (table["source_type"] == "database")).sum()),
        "drugs_on_amc_genes_database": int(table.loc[table["target_in_amc"] & (table["source_type"] == "database"),
                                                     "chembl_id"].nunique()),
        "amc_genes_with_a_drug_database": int(table.loc[table["target_in_amc"] & (table["source_type"] == "database"),
                                                        "hgnc_id"].nunique()),
        "pair_rows_database": {k: int(v) for k, v in pairs.loc[~lit_pairs, "filter_status"].value_counts().items()},
        "pair_rows_literature_curated": {k: int(v) for k, v in
                                         pairs.loc[lit_pairs, "filter_status"].value_counts().items()},
        "genes_with_safe_pair": int(pairs.loc[pairs["filter_status"] == ca.SAFE, "hgnc_id"].nunique()),
        "genes_with_sign_rejected_pair": int(pairs.loc[pairs["filter_status"] == ca.REJECTED, "hgnc_id"].nunique()),
        "time_window_rejections": int((rejected["rejected_by"] == "time_window").sum()),
        "safe_pairs_with_defined_category_score": int(scored.loc[scored["filter_status"] == ca.SAFE,
                                                                 "reversal_score"].notna().sum()),
        "functional_override_pair_rows": int(len(ov)),
        "functional_override_rows_that_would_have_been_SAFE_without_it": int(sum(would_be_safe)),
    }
    _dump(ginfo, OUT / "graph_summary.json")
    edges.sort_values(["source_type", "source_hgnc", "target_hgnc"]).reset_index(drop=True).to_parquet(
        OUT / "signed_graph_edges.parquet", index=False)

    # 6. candidate table ------------------------------------------------------------------------------------------
    keep = scored[scored["filter_status"] != ca.REJECTED].copy()
    keep["pregnancy_teratogenicity"] = teratogenicity(warn, keep["chembl_id"], dcounts["chembl_version"])
    keep["rank"] = keep.groupby("subtype")["reversal_score"].rank(ascending=False, method="min", na_option="bottom")
    keep.loc[keep["reversal_score"].isna(), "rank"] = np.nan
    keep["rank"] = keep["rank"].astype("Int64")
    keep["filter_status"] = keep["filter_status"].replace({ca.REVIEW: "needs manual review"})
    keep["postnatal_dosing"] = np.where(keep["postnatal_dosing_allowed"], "not rejected",
                                        "REJECTED (target prenatal only)")
    keep["disclaimer"] = ca.DISCLAIMER
    cols = ["drug", "chembl_id", "target_gene", "hgnc_id", "action", "direction", "tau", "mechanism_call",
            "allele_class", "mechanism_source", "filter_status", "filter_reason", "intervention_window",
            "postnatal_dosing", "window_class", "window_source", "clinical_phase", "subtype", "reversal_score",
            "rank", "reversal_score_gene", "reversal_score_leave_target_out", "reversal_score_off_disease_targets",
            "reversal_score_k0", "n_directed_targets_of_drug", "pregnancy_teratogenicity", "via_complex_or_family",
            "target_type", "drug_source", "source_type", "partition", "is_curarizing", "functional_override",
            "disclaimer"]
    status_order = keep["filter_status"].map({ca.SAFE: 0, "needs manual review": 1})
    keep = keep.assign(_o=status_order).sort_values(
        ["_o", "subtype", "rank", "target_gene", "chembl_id", "allele_class"], na_position="last")[cols]
    keep.reset_index(drop=True).to_csv(OUT / "safe_repurposed_drugs.csv", index=False)
    scored.drop(columns=["mechanism_source", "window_source", "drug_source"]).to_parquet(
        OUT / "all_pairs_scored.parquet", index=False)

    # 7. targets --------------------------------------------------------------------------------------------------
    cur = table[table["is_curarizing"]]
    cur_ids = sorted(cur["chembl_id"].unique())
    rej_sign = rejected[rejected["rejected_by"] == "sign_consistency"]
    ok = bool(len(cur_ids)) and all(
        ((rej_sign["chembl_id"] == d) & (rej_sign["hgnc_id"] == g) & (rej_sign["allele_class"] == "LoF")).any()
        for d in cur_ids for g in drugs.MUSCLE_NACHR)
    none_safe = not (keep["chembl_id"].isin(cur_ids) & keep["hgnc_id"].isin(drugs.MUSCLE_NACHR)).any()
    depol = table[table["functional_override"] & table["hgnc_id"].isin(drugs.MUSCLE_NACHR)]
    depol_ok = all(((rej_sign["chembl_id"] == r.chembl_id) & (rej_sign["hgnc_id"] == r.hgnc_id)
                    & (rej_sign["allele_class"] == "LoF")).any() for r in depol.itertuples())
    c1 = cases[(cases["graph"] == "primary_database_only") & (cases["operator"] == "K_k1to3")]
    c2 = cases[(cases["graph"] == "augmented_with_curated_edges") & (cases["operator"] == "K_k1to3")]
    myo = c1[c1["case"] == "MYH3_GoF"]
    myo_score = _nan_to_none(myo["reversal_score"].iloc[0]) if len(myo) else None
    phd = c2[(c2["case"] == "TNNI2_GoF") & c2["role"].str.startswith("HIF-prolyl")]
    phd_db = c1[(c1["case"] == "TNNI2_GoF") & c1["role"].str.startswith("HIF-prolyl")]
    targets = {
        "curarizing_agents_rejected_CHRNG_CHRNA1_LoF": {
            "observed": {"n_curarizing_drugs": len(cur_ids),
                         "drugs": sorted(cur["drug"].dropna().unique().tolist()),
                         "all_rejected_for_CHRNG_LoF_and_CHRNA1_LoF": ok,
                         "none_listed_in_safe_table_for_these_genes": none_safe,
                         "depolarizing_blockers_with_functional_override": sorted(depol["drug"].dropna().unique()),
                         "depolarizing_blockers_also_rejected": bool(depol_ok)},
            "met": bool(ok and none_safe)},
        "myosin_inhibitor_positive_MYH3_GoF": {
            "observed": {"reversal_score_primary_graph_K_k1to3": myo_score,
                         "score_defined": myo_score is not None,
                         "note": "undefined when MYH3 has no outgoing signed edge within three steps",
                         "sensitivity_K0_k0to3_primary": _nan_to_none(cases[(cases["case"] == "MYH3_GoF")
                             & (cases["graph"] == "primary_database_only")
                             & (cases["operator"] == "K0_k0to3")]["reversal_score"].iloc[0]) if len(myo) else None},
            "met": bool(myo_score is not None and myo_score > 0)},
        "hif_modulator_positive_TNNI2_GoF": {
            "observed": {"n_hif_prolyl_hydroxylase_inhibitors": int(len(phd)),
                         "n_with_score_gt_0_augmented_graph": int((phd["reversal_score"] > 0).sum()),
                         "scores_augmented_graph": {r.drug or r.chembl_id: _nan_to_none(r.reversal_score)
                                                    for r in phd.itertuples()},
                         "n_with_defined_score_database_only_graph": int(phd_db["score_defined"].sum())},
            "met": bool((phd["reversal_score"] > 0).any())},
    }
    _dump(targets, OUT / "m5_targets.json")
    (OUT / "README.md").write_text(
        "# results/m5 - sign-aware, time-windowed causal drug repurposing\n\n"
        f"**{ca.DISCLAIMER}**\n\n"
        "`safe_repurposed_drugs.csv` lists drug - gene - allele-class rows that were *not* rejected by the "
        "sign-consistency filter. `SAFE` means only that the drug's direction of action is opposite to the "
        "documented mechanism class of the gene in the sources used; it says nothing about efficacy, dosing, "
        "tissue exposure, placental transfer or toxicity. `needs manual review` rows were not auto-passed "
        "(mixed or unknown mechanism, or a drug action without direction).\n"
        "`rejected_pairs.csv` lists every rejection with its reason. `mechanism_annotations.csv` and "
        "`expression_windows.csv` give the source of every call. Literature-curated rows carry "
        "`source_type = literature_curated` and are excluded from database-derived counts.\n")
    return {"graph": ginfo, "targets": targets, "separation": sep}


if __name__ == "__main__":
    res = run()
    print(json.dumps({k: v["met"] for k, v in res["targets"].items()}, indent=1))
