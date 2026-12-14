"""M15 runner: positive-unlabelled model of the scoliosis annotation with an HPO time-split validation.

``build()``  needs the raw cache (STRING v11.0, gene2pubmed, HPO releases, cached E-utilities records); it writes the
             intermediates ``data/processed/m15_*`` once.
``run()``    regenerates every file under ``results/m15/`` offline from those intermediates.
Design, primary test and all definitions: CHANGELOG_m15.md, section 0 (logged before outcome data were read).
The primary test is NOT an unseen test (CHANGELOG_m15.md, 0.1).
"""
from __future__ import annotations

import json

import numpy as np
import pandas as pd
import scipy.sparse as sp

from . import EXTERNAL, PROCESSED, RESULTS, SEED
from . import celltype_atlas as CA
from . import clinvar as CV
from . import covariates as COV
from . import hpo_history as HH
from . import hygiene as H
from . import m0 as M0
from . import network as NW
from . import pubdate as PD
from . import pulearn as PU
from . import stats as S

OUT = RESULTS / "m15"
DESIGN_UTC = "2026-11-30T07:55:33Z"
TAGS = {"string110": "STRING v11.0 (2019-01), M1 construction", "string120": "M1 primary network (STRING v12.0, 2023)"}
STRING11_LINKS = EXTERNAL / "string" / "9606.protein.links.detailed.v11.0.txt.gz"
STRING11_ALIASES = EXTERNAL / "string" / "9606.protein.aliases.v11.0.txt.gz"
MIN_EVENTS = 10
FOLLOWUP = PROCESSED.parent / "external" / "followup"

COVARS = ["log_pub_cut", "log_cds", "loeuf", "tau"]
NET = ["net_rwr_int", "net_rwr_sonly", "net_log_strength", "net_absent"]
CAO = ["cao_z_myocyte", "cao_z_tenocyte", "cao_z_schwann"]
HPM = ["hpm_n_fetal", "hpm_no_row"]
P_COLS = COVARS + NET + CAO + HPM
E_EXTRA = ["m7_any_gof_or_dn", "m7_inh_ad", "m7_inh_ar", "m7_inh_xl", "limb_z_myocyte", "limb_z_tenocyte",
           "m11_participation", "m13_imprinted", "m13_chromatin_regulator", "m9_ais_locus_link"]
H_EXTRA = ["h_log_nterms", "h_log_ndis", "h_log_skel", "h_log_muscle", "h_log_neuro", "h_no_row"]
B_COLS = COVARS + NET + CAO

SEEN_NOTE = ("Not an unseen test: the outcome on a closely related model was known to the project beforehand. "
             "A separate session of this project (Track D, files gp_*, design saved 2026-11-30T04:49:05Z) ran a "
             "time-split prediction of new HPO scoliosis annotations (v2022-02-14 to v2026-09-01) on 3,677 disease "
             "genes (129 gains; AUROC 0.753 against 0.649 for publication count plus annotation depth, p 0.0005) and, "
             "as a secondary, on the AMC-list subset (181 genes, 17 gains; AUROC 0.577 against 0.435, difference "
             "+0.142, 0.043 to 0.250, p 0.004). These numbers were given to this track by the lead before the M15 "
             "design was fixed (CHANGELOG_m15.md, 0.1).")


def _w(obj, name: str) -> None:
    (OUT / name).write_text(json.dumps(obj, indent=2, sort_keys=True, default=_js) + "\n")


def _js(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return None if np.isnan(o) else float(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    raise TypeError(type(o))


def _csv(df: pd.DataFrame, name: str) -> None:
    df.to_csv(OUT / name, index=False, float_format="%.8g", lineterminator="\n")


# ------------------------------------------------------------------------------------------------------- build
def _tissue_expr(hg: pd.DataFrame) -> pd.Series:
    """Expression rank used by M1 for the tissue reweighting (``m1.build_networks``)."""
    gx = COV.gtex_expression()
    ex = hg[["hgnc_id", "ensembl_gene_id", "locus_group"]].merge(
        gx[["ensembl_gene_id", "nms_log2tpm"]], on="ensembl_gene_id", how="left")
    ex = ex[ex["locus_group"] == "protein-coding gene"].drop_duplicates("hgnc_id")
    return ex.set_index("hgnc_id")["nms_log2tpm"].rank(pct=True)


def _save_block(blk: dict, tag: str) -> None:
    blk["nodes"].to_parquet(PROCESSED / f"m15_netfeat_{tag}.parquet", index=False)
    np.savez_compressed(PROCESSED / f"m15_netkernel_{tag}.npz", K_AP=blk["K_AP"], rows=blk["rows"], cols=blk["cols"])


def load_block(tag: str) -> dict:
    z = np.load(PROCESSED / f"m15_netkernel_{tag}.npz", allow_pickle=False)
    return {"nodes": pd.read_parquet(PROCESSED / f"m15_netfeat_{tag}.parquet"),
            "K_AP": z["K_AP"], "rows": z["rows"].astype(str), "cols": z["cols"].astype(str)}


def build(download: bool = False, check_m1_edges: bool = True) -> dict:
    """Intermediates from raw files. ``download=True`` fetches what is not cached (HPO, E-utilities)."""
    hg = H.load_hgnc()
    harm = pd.read_parquet(PROCESSED / "harmonized_gene_sets.parquet")
    rep: dict = {}
    # ---- publication counts at the cut-off
    cal = PD.calibrate(download=download)
    (PROCESSED / "m15_pmid_cutoff.json").write_text(json.dumps(cal, indent=2, sort_keys=True) + "\n")
    pc = PD.counts_at_cutoff(cal["pmid_cutoff"])
    pc.to_parquet(PROCESSED / "m15_pubmed_counts_cutoff.parquet", index=False)
    rep["pubmed"] = {"pmid_cutoff": cal["pmid_cutoff"], "n_genes_with_count": int(len(pc))}
    # ---- network on STRING v11.0 with the M1 construction
    expr = _tissue_expr(hg)
    p2g = PU.protein_to_hgnc_by_value(hg, STRING11_ALIASES)
    edges, meta = PU.edges_from_links(p2g, STRING11_LINKS, 0.40)
    edges.to_parquet(PROCESSED / "m15_string110_edges_040.parquet", index=False)
    nodes, W, m = NW.assemble(edges, expr)
    nodes.to_parquet(PROCESSED / "m15_interactome_nodes_string110.parquet", index=False)
    sp.save_npz(PROCESSED / "m15_interactome_W_string110.npz", W)
    rep["string110"] = {**meta, **m}
    if check_m1_edges:      # the re-implemented edge builder reproduces the M1 edge table on the v12.0 files
        e12, _ = PU.edges_from_links(NW.protein_to_hgnc(hg), NW.STRING_LINKS, 0.40)
        ref = pd.read_parquet(PROCESSED / "string_notm_edges_040.parquet")
        rep["edge_builder_reproduces_m1_v12_edges"] = bool(
            len(e12) == len(ref) and (e12[["g1", "g2"]].to_numpy() == ref[["g1", "g2"]].to_numpy()).all()
            and np.allclose(e12["score"], ref["score"], rtol=0, atol=1e-12))
        rep["v12_alias_map_by_value_equals_m1_map"] = bool(
            PU.protein_to_hgnc_by_value(hg, NW.STRING_ALIASES).sort_index().equals(NW.protein_to_hgnc(hg).sort_index()))
    # ---- kernel blocks for both networks
    amc = harm.loc[harm["in_A"], "hgnc_id"].tolist()
    pos = harm.loc[harm["partition"] == "amc_sc_intersection", "hgnc_id"].tolist()
    son = harm.loc[harm["partition"] == "scoliosis_only", "hgnc_id"].tolist()
    n12, W12 = NW.load_network("notm040_tissue")
    for tag, (nd, Wm) in {"string110": (nodes, W), "string120": (n12, W12)}.items():
        blk = PU.network_block(nd, Wm, amc, pos, son)
        _save_block(blk, tag)
        rep[f"kernel_{tag}"] = {"n_nodes": int(len(nd)), "n_amc_in_network": int(len(blk["rows"])),
                                "n_intersection_seeds": blk["n_pos_seeds"], "n_scoliosis_only_seeds": blk["n_sonly_seeds"],
                                "alpha": blk["alpha"], "min_kernel_value": float(blk["K_AP"].min())}
    # ---- HPO releases
    p = HH.paths(download=download)
    par_b, par_e = CV.parse_hp_obo(p["baseline_obo"]), CV.parse_hp_obo(p["endpoint_obo"])
    closure = HH.scoliosis_closure([par_b, par_e])
    gb, ge = HH.read_g2p(p["baseline_g2p"]), HH.read_g2p(p["endpoint_g2p"])
    rb, re_ = HH.retained(gb, HH.parse_alt_ids(p["baseline_obo"])), HH.retained(ge, HH.parse_alt_ids(p["endpoint_obo"]))
    sb, se = HH.gene_status(rb, closure), HH.gene_status(re_, closure)
    stt = sb.add_suffix("_baseline").join(se.add_suffix("_endpoint"), how="outer")
    stt.index.name = "entrez_id"
    stt.reset_index().to_parquet(PROCESSED / "m15_hpo_gene_status.parquet", index=False)
    prof = HH.profile_features(rb, par_b, closure)
    prof.reset_index().to_parquet(PROCESSED / "m15_hpo_baseline_profile.parquet", index=False)
    cb, ce = CV.descendants(par_b, CV.SCOLIOSIS_ROOTS), CV.descendants(par_e, CV.SCOLIOSIS_ROOTS)
    alt_e = HH.parse_alt_ids(p["endpoint_obo"])
    raw_e = set(ge.loc[ge["hpo_id"].map(lambda x: alt_e.get(x, x)).isin(closure), "entrez_id"])
    lost = set(sb.index[sb["scoliosis"]]) - set(se.index[se["scoliosis"]])
    rep["hpo"] = {"baseline_release": HH.BASELINE, "endpoint_release": HH.ENDPOINT,
                  "baseline_ontology_version": HH.obo_data_version(p["baseline_obo"]),
                  "endpoint_ontology_version": HH.obo_data_version(p["endpoint_obo"]),
                  "closure_terms_baseline": len(cb), "closure_terms_endpoint": len(ce), "closure_terms_union": len(closure),
                  "closure_identical": bool(cb == ce),
                  "rows_baseline": int(len(gb)), "rows_endpoint": int(len(ge)),
                  "rows_dropped_absent_frequency_baseline": rb.attrs["n_dropped_absent"],
                  "rows_dropped_absent_frequency_endpoint": re_.attrs["n_dropped_absent"],
                  "genes_baseline": int(len(sb)), "genes_endpoint": int(len(se)),
                  "genes_scoliosis_baseline": int(sb["scoliosis"].sum()), "genes_scoliosis_endpoint": int(se["scoliosis"].sum()),
                  "genes_scoliosis_at_baseline_not_at_endpoint": len(lost),
                  "of_these_with_only_absent_frequency_scoliosis_rows_at_endpoint": len(lost & raw_e),
                  "of_these_absent_from_endpoint_file": len(lost - set(se.index))}
    # ---- genome-wide features for the exploratory background model
    caoT, _ = CA.load_cao()
    ZC, _ = CA.specificity(np.log2(1 + caoT))
    zc = ZC[[CA.PANEL_C[k] for k in ("skeletal myocyte", "tenocyte/fibroblast", "Schwann cell")]].set_axis(CAO, axis=1)
    g2 = COV.gnomad_constraint_v2()[["ensembl_gene_id", "cds_length", "LOEUF"]]
    gx = COV.gtex_expression()[["ensembl_gene_id", "gtex_tau"]]
    gw = hg.loc[hg["locus_group"] == "protein-coding gene", ["hgnc_id", "symbol", "entrez_id", "ensembl_gene_id"]].copy()
    gw = gw.merge(pc[["entrez_id", "pubmed_count_cut"]], on="entrez_id", how="left") \
           .merge(g2, on="ensembl_gene_id", how="left").merge(gx, on="ensembl_gene_id", how="left") \
           .merge(zc.reset_index(), on="ensembl_gene_id", how="left")
    gw["pubmed_count_cut"] = gw["pubmed_count_cut"].fillna(0).astype(int)
    assert gw["hgnc_id"].is_unique
    gw.to_parquet(PROCESSED / "m15_genomewide_features.parquet", index=False)
    rep["genomewide_features_rows"] = int(len(gw))
    (PROCESSED / "m15_build_report.json").write_text(json.dumps(rep, indent=2, sort_keys=True, default=_js) + "\n")
    return rep


# --------------------------------------------------------------------------------------------------- features
DATE_BASIS = [
    ("log_pub_cut", "P", "log10(1 + gene2pubmed papers with PMID <= cut-off; M0 rule)", "PubMed entry date <= 2021-04-13 (PMID cut-off calibrated with E-utilities)", True),
    ("log_cds", "P", "log10 CDS length", "gnomAD v2.1.1 (2019)", True),
    ("loeuf", "P", "LOEUF", "gnomAD v2.1.1 (2019)", True),
    ("tau", "P", "tissue-specificity tau", "GTEx v8 (2019)", True),
    ("net_rwr_int", "P", "log10 mean kernel value to intersection seeds (training fold, self excluded)", "STRING v11.0 (2019-01) + GTEx v8; seeds = Latypova 2021 intersection list", True),
    ("net_rwr_sonly", "P", "log10 mean kernel value to scoliosis-only seeds", "STRING v11.0 (2019-01) + GTEx v8; seeds = Latypova 2021 scoliosis-only list", True),
    ("net_log_strength", "P", "log10 node strength", "STRING v11.0 (2019-01) + GTEx v8", True),
    ("net_absent", "P", "gene is not a node of the network", "STRING v11.0 (2019-01)", True),
    ("cao_z_myocyte", "P", "M8 specificity z, fetal skeletal muscle cells", "Cao et al. 2020, GEO GSE156793 (2020)", True),
    ("cao_z_tenocyte", "P", "M8 specificity z, fetal muscle stromal cells", "Cao et al. 2020 (2020)", True),
    ("cao_z_schwann", "P", "M8 specificity z, fetal muscle Schwann cells", "Cao et al. 2020 (2020)", True),
    ("hpm_n_fetal", "P", "fetal tissues with protein detection (M11)", "Human Proteome Map, E-PROT-1 (Kim et al. 2014)", True),
    ("hpm_no_row", "P", "no row in the Human Proteome Map table", "Human Proteome Map (2014)", True),
    ("network features on STRING v12.0", "P_net_v12, E", "same three network features on the M1 primary network", "STRING v12.0 (2023): postdates the cut-off", False),
    ("m7_any_gof_or_dn, m7_inh_ad, m7_inh_ar, m7_inh_xl", "E", "M7 mechanism and inheritance flags", "ClinVar, GenCC, ClinGen, G2P, UniProt files of 2026: postdate the cut-off", False),
    ("limb_z_myocyte, limb_z_tenocyte", "E", "M8 limb-atlas specificity z", "limb atlas published 2024: postdates the cut-off", False),
    ("m11_participation", "E", "M11 participation coefficient", "STRING v12.0 (2023): postdates the cut-off", False),
    ("m13_imprinted, m13_chromatin_regulator", "E", "M13 flags", "Geneimprint page of 2026, EpiFactors v2.1: postdate the cut-off", False),
    ("m9_ais_locus_link", "E", "gene linked to an element at a genome-wide significant AIS locus (M9)", "one GWAS of three and the rE2G links postdate the cut-off", False),
    ("h_log_nterms, h_log_ndis, h_log_skel, h_log_muscle, h_log_neuro, h_no_row", "H", "baseline HPO profile from non-scoliosis terms", "HPO v2022-02-14: after the cut-off, before the outcome window", False),
    ("limb chondrocyte / osteoblast specificity", "none", "not used in any model, not tested against any label", "project rule R2 (stopping rule of the skeletal-lineage lead)", False),
    ("M0 publication count (current)", "comparator only", "log10(1 + gene2pubmed papers, file of 2026-11-28)", "postdates the cut-off; extra comparator, flagged", False),
]


def load_tables() -> dict:
    harm = pd.read_parquet(PROCESSED / "harmonized_gene_sets.parquet")
    cov = pd.read_parquet(PROCESSED / "gene_covariates.parquet")
    pc = pd.read_parquet(PROCESSED / "m15_pubmed_counts_cutoff.parquet").set_index("entrez_id")["pubmed_count_cut"]
    stt = pd.read_parquet(PROCESSED / "m15_hpo_gene_status.parquet").set_index("entrez_id")
    prof = pd.read_parquet(PROCESSED / "m15_hpo_baseline_profile.parquet").set_index("entrez_id")
    return {"harm": harm, "cov": cov, "pc": pc, "status": stt, "profile": prof}


def annotation_status(genes: pd.DataFrame, stt: pd.DataFrame) -> pd.DataFrame:
    """Scoliosis annotation status of genes (rows with entrez_id) in the two HPO releases."""
    e = genes["entrez_id"]
    out = genes[["hgnc_id", "approved_symbol", "entrez_id", "partition"]].copy()
    for rel in ("baseline", "endpoint"):
        out[f"in_{rel}_file"] = e.isin(stt.index[stt[f"n_rows_{rel}"].notna()]).to_numpy()
        out[f"scoliosis_{rel}"] = e.map(stt[f"scoliosis_{rel}"]).eq(True).to_numpy()
        out[f"scoliosis_terms_{rel}"] = e.map(stt[f"scoliosis_terms_{rel}"]).fillna("").to_numpy()
    out["gained_after_baseline"] = ~out["scoliosis_baseline"] & out["scoliosis_endpoint"]
    out["lost_after_baseline"] = out["scoliosis_baseline"] & ~out["scoliosis_endpoint"]
    return out


def static_features(t: dict, tag: str) -> pd.DataFrame:
    """One row per AMC gene (order of the harmonized table); every column except 'net_rwr_int' (fold-dependent)."""
    cov = t["cov"][t["cov"]["in_A"]].reset_index(drop=True)
    f = pd.DataFrame(index=pd.Index(cov["hgnc_id"], name="hgnc_id"))
    e = cov["entrez_id"].astype(str)
    f["log_pub_cut"] = np.log10(1 + e.map(t["pc"]).fillna(0).to_numpy(float))
    f["log_pub_current"] = np.log10(1 + cov["pubmed_count"].to_numpy(float))
    f["log_cds"] = np.log10(cov["cds_length"].to_numpy(float))
    f["loeuf"] = cov["LOEUF"].to_numpy(float)
    f["tau"] = cov["gtex_tau"].to_numpy(float)
    nt = pd.read_parquet(PROCESSED / f"m15_netfeat_{tag}.parquet").set_index("hgnc_id")
    f["net_rwr_sonly"] = np.log10(np.maximum(nt["k_sonly"].reindex(f.index).to_numpy(float), PU.FLOOR))
    f["net_log_strength"] = np.log10(nt["strength"].reindex(f.index).to_numpy(float))
    f["net_absent"] = (~f.index.isin(nt.index)).astype(float)
    m8 = pd.read_csv(RESULTS / "m8" / "gene_specificity_scores.csv").set_index("hgnc_id").reindex(f.index)
    f["cao_z_myocyte"] = m8["cao_z_skeletal_myocyte"].to_numpy(float)
    f["cao_z_tenocyte"] = m8["cao_z_tenocyte_fibroblast"].to_numpy(float)
    f["cao_z_schwann"] = m8["cao_z_schwann_cell"].to_numpy(float)
    f["limb_z_myocyte"] = m8["limb_z_skeletal_myocyte"].to_numpy(float)
    f["limb_z_tenocyte"] = m8["limb_z_tenocyte_fibroblast"].to_numpy(float)
    hp = pd.read_parquet(PROCESSED / "m11_fetal_protein_detection.parquet").set_index("hgnc_id").reindex(f.index)
    f["hpm_n_fetal"] = np.where(hp["has_row_in_map"].eq(True), hp["n_fetal_tissues_detected"], 0).astype(float)
    f["hpm_no_row"] = (~hp["has_row_in_map"].eq(True)).to_numpy(float)
    m7 = pd.read_parquet(PROCESSED / "m7_gene_mechanism_inheritance.parquet").set_index("hgnc_id").reindex(f.index)
    for a, b in (("m7_any_gof_or_dn", "any_gof_or_dn"), ("m7_inh_ad", "inh_ad"), ("m7_inh_ar", "inh_ar"), ("m7_inh_xl", "inh_xl")):
        f[a] = m7[b].eq(True).to_numpy(float)
    m11 = pd.read_parquet(PROCESSED / "m11_module_membership.parquet").set_index("hgnc_id")
    f["m11_participation"] = m11["participation_coefficient"].reindex(f.index).to_numpy(float)
    m13 = pd.read_parquet(PROCESSED / "m13_gene_annotations.parquet").set_index("hgnc_id").reindex(f.index)
    f["m13_imprinted"] = m13["imprinted"].eq(True).to_numpy(float)
    f["m13_chromatin_regulator"] = m13["chromatin_regulator"].eq(True).to_numpy(float)
    m9 = pd.read_parquet(PROCESSED / "m9_ais_locus_gene_links.parquet", columns=["hgnc_id", "genome_wide_significant"])
    f["m9_ais_locus_link"] = f.index.isin(m9.loc[m9["genome_wide_significant"], "hgnc_id"].dropna().unique()).astype(float)
    pr = t["profile"].reindex(e.to_numpy())
    for c in ("h_log_nterms", "h_log_ndis", "h_log_skel", "h_log_muscle", "h_log_neuro"):
        f[c] = pr[c].fillna(0.0).to_numpy(float)
    f["h_no_row"] = pr["h_log_nterms"].isna().to_numpy(float)
    f["s"] = (cov["partition"] == "amc_sc_intersection").to_numpy(int)
    f["m0_complete_case"] = cov[["cds_length", "LOEUF", "pubmed_count", "gtex_tau"]].notna().all(axis=1).to_numpy()
    return f


def decide(n1: int, n0: int, auroc: float | None, p: float | None) -> tuple[str, str | None]:
    """Pre-registered outcome rule (CHANGELOG_m15.md, 0.4 and 0.7)."""
    if n1 < MIN_EVENTS or n0 < MIN_EVENTS or auroc is None or p is None:
        return "not assessable", f"fewer than {MIN_EVENTS} genes in one outcome group ({n1} annotated later, {n0} not)"
    return ("supported" if p < 0.05 and auroc > 0.5 else "not supported"), None


def _firth_score(y: np.ndarray, x: np.ndarray, covars: pd.DataFrame | None) -> dict:
    mu, sd = float(x.mean()), float(x.std(ddof=0))
    X = pd.DataFrame({"const": 1.0}, index=np.arange(len(y)))
    if covars is not None:
        for c in covars.columns:
            X[c] = covars[c].to_numpy(float)
    X["score"] = (x - mu) / sd
    tab = S.firth_logistic(X, y.astype(float), test=["score"]).set_index("term")
    r = tab.loc["score"]
    return {"n": int(len(y)), "n_events": int(y.sum()), "or_per_sd": float(np.exp(r["beta"])),
            "ci95": [float(np.exp(r["ci_low"])), float(np.exp(r["ci_high"]))], "p_plrt": float(r["p_plrt"]),
            "intercept": float(tab.loc["const", "beta"]), "beta_per_sd": float(r["beta"]), "score_mean": mu, "score_sd": sd}


def _top_features(contrib: np.ndarray, names: list[str], k: int = 3) -> str:
    order = np.argsort(-contrib, kind="stable")[:k]
    return "; ".join(f"{names[j]} ({contrib[j]:+.2f})" for j in order if contrib[j] > 0)


# --------------------------------------------------------------------------------------------------------- run
def run() -> dict:
    OUT.mkdir(parents=True, exist_ok=True)
    if not (PROCESSED / "m15_build_report.json").exists():
        build()
    t = load_tables()
    harm = t["harm"]
    build_rep = json.loads((PROCESSED / "m15_build_report.json").read_text())
    cal = json.loads((PROCESSED / "m15_pmid_cutoff.json").read_text())
    _w(cal, "pmid_cutoff_calibration.json")
    _csv(pd.DataFrame(DATE_BASIS, columns=["feature", "model", "definition", "date_basis", "dated_on_or_before_cutoff"]),
         "feature_date_basis.csv")

    # ---- outcome tables (list genes with an NCBI Gene ID)
    lst = harm[harm["entrez_id"].notna()].copy()
    lst["entrez_id"] = lst["entrez_id"].astype(str)
    stat = annotation_status(lst, t["status"])
    _csv(stat.assign(**{c: stat[c].astype(int) for c in stat.columns if stat[c].dtype == bool}),
         "hpo_release_annotation_status.csv")
    by_part = stat.groupby("partition").agg(
        n=("hgnc_id", "size"), in_baseline_file=("in_baseline_file", "sum"), scoliosis_baseline=("scoliosis_baseline", "sum"),
        in_endpoint_file=("in_endpoint_file", "sum"), scoliosis_endpoint=("scoliosis_endpoint", "sum"),
        gained_after_baseline=("gained_after_baseline", "sum"), lost_after_baseline=("lost_after_baseline", "sum")).reset_index()
    _csv(by_part, "hpo_release_counts_by_partition.csv")

    # ---- features and models
    stt = {tag: static_features(t, tag) for tag in TAGS}
    nets = {tag: load_block(tag) for tag in TAGS}
    f0 = stt["string110"]
    ids = f0.index.to_numpy()
    s = f0["s"].to_numpy(int)
    st_amc = stat.set_index("hgnc_id").reindex(ids)
    unl = s == 0
    scol_b, scol_e = st_amc["scoliosis_baseline"].to_numpy(bool), st_amc["scoliosis_endpoint"].to_numpy(bool)
    at_risk = unl & ~scol_b
    models = {
        "P": (P_COLS, "string110"),
        "P_no_network": (COVARS + CAO + HPM, None),
        "P_no_pub": ([c for c in P_COLS if c != "log_pub_cut"], "string110"),
        "P_net_v12": (P_COLS, "string120"),
        "E_all_layers_date_rule_relaxed": (P_COLS + E_EXTRA, "string120"),
        "H_plus_baseline_hpo_profile": (P_COLS + H_EXTRA, "string110"),
        "B_genomewide_reduced": (B_COLS, "string110"),
    }
    oof, g = {}, {}
    for name, (cols, tag) in models.items():
        fr = stt[tag or "string110"]
        oof[name] = PU.oof_scores(fr, cols, s, nets[tag] if tag else None)
        g[name] = oof[name].mean(axis=0)
    pub_cut, pub_cur = f0["log_pub_cut"].to_numpy(), f0["log_pub_current"].to_numpy()

    # ---- evaluation sets
    sets = {"primary: at risk (AMC-only, no scoliosis annotation at baseline), y = annotated at endpoint": (at_risk, scol_e),
            "S3a: all AMC-only, y = annotated at endpoint": (unl, scol_e),
            "S3b: all AMC-only, y = annotated at baseline": (unl, scol_b),
            "S3c: at risk with a row in the baseline file, y = annotated at endpoint":
                (at_risk & st_amc["in_baseline_file"].to_numpy(bool), scol_e),
            "S3d: at risk, M0 complete cases, y = annotated at endpoint": (at_risk & f0["m0_complete_case"].to_numpy(bool), scol_e)}
    pkey = next(iter(sets))
    n1, n0 = int(scol_e[at_risk].sum()), int((~scol_e[at_risk]).sum())
    assessable = n1 >= MIN_EVENTS and n0 >= MIN_EVENTS
    rows = []

    def add(model, set_name, score, comp, comp_name, role):
        m, y = sets[set_name]
        yy = y[m].astype(int)
        if yy.sum() < 2 or (1 - yy).sum() < 2:
            rows.append({"model": model, "evaluation_set": set_name, "role": role, "n": int(m.sum()), "n_events": int(yy.sum())})
            return None
        ev = PU.evaluate(score[m], yy, None if comp is None else comp[m])
        rows.append({"model": model, "evaluation_set": set_name, "role": role, "n": ev["n"], "n_events": ev["n_events"],
                     "auroc": ev["auroc"], "auroc_ci_low": ev["ci95"][0], "auroc_ci_high": ev["ci95"][1],
                     "p_perm_one_sided_uncorrected": ev["p_perm_one_sided"], "comparator": comp_name,
                     "auroc_comparator": ev.get("auroc_comparator"), "difference": ev.get("difference"),
                     "difference_ci_low": (ev.get("difference_ci95") or [None, None])[0],
                     "difference_ci_high": (ev.get("difference_ci95") or [None, None])[1],
                     "p_difference_two_sided_uncorrected": ev.get("p_difference_two_sided"),
                     "p_difference_one_sided_uncorrected": ev.get("p_difference_one_sided")})
        return ev

    prim = add("P", pkey, g["P"], pub_cut, "log_pub_cut", "primary (not an unseen test)") if assessable else None
    if assessable:
        add("P", pkey, g["P"], pub_cur, "log_pub_current (postdates cut-off)", "secondary S1")
        add("log_pub_cut alone", pkey, pub_cut, None, None, "comparator")
        add("log_pub_current alone (postdates cut-off)", pkey, pub_cur, None, None, "comparator")
        for name in list(models)[1:]:
            add(name, pkey, g[name], pub_cut, "log_pub_cut", "secondary S4")
            add(name, pkey, g[name], g["P"], "model P", "secondary S4 (against model P)")
    for sn in list(sets)[1:]:
        add("P", sn, g["P"], pub_cut, "log_pub_cut", "secondary S3")
    comp = pd.DataFrame(rows)
    _csv(comp, "model_comparison.csv")

    # ---- single features of P (exploratory)
    full_mask = np.ones(len(ids), bool)
    XP = PU.assemble(f0, P_COLS, nets["string110"], full_mask)
    sf = []
    if assessable:
        yy = scol_e[at_risk].astype(int)
        for j, c in enumerate(P_COLS):
            x = XP[at_risk, j]
            x = np.where(np.isnan(x), np.nanmedian(XP[:, j]), x)
            a, lo, hi = PU.delong_ci(x, yy)
            sf.append({"feature": c, "n": int(len(yy)), "n_events": int(yy.sum()), "n_missing_imputed": int(np.isnan(XP[at_risk, j]).sum()),
                       "auroc_exploratory": a, "ci_low": lo, "ci_high": hi})
    _csv(pd.DataFrame(sf), "single_feature_auroc_exploratory.csv")

    # ---- full fit of model P: coefficients, contributions, rule-6 contrasts
    fit = PU.fit_logistic(XP, s)
    Z = PU._apply(XP, fit["med"], fit["mu"], fit["sd"])
    contrib = Z * fit["coef"]
    _csv(pd.DataFrame({"feature": P_COLS, "coefficient_per_sd": fit["coef"], "mean": fit["mu"], "sd": fit["sd"],
                       "imputation_median": fit["med"], "n_missing": np.isnan(XP).sum(axis=0)}), "model_P_coefficients.csv")
    covA = t["cov"][t["cov"]["in_A"]].reset_index(drop=True)
    d = M0.design(covA)                                    # M0 transformation and complete-case rule, current publication count
    pos_in = d.index.to_numpy()
    yA = d["in_S"].to_numpy(float)
    r6 = []
    for j, c in enumerate(P_COLS):
        if c in COVARS:
            continue
        x = XP[pos_in, j]
        ok = ~np.isnan(x)
        if np.unique(x[ok]).size < 2:
            continue
        z = (x[ok] - x[ok].mean()) / x[ok].std(ddof=0)
        dd = d.iloc[np.where(ok)[0]]
        X0 = pd.DataFrame({"const": 1.0, "x": z}, index=dd.index)
        X1 = dd[["const"] + M0.COVARS].assign(x=z)
        a0 = S.firth_logistic(X0, yA[ok], test=["x"]).set_index("term").loc["x"]
        a1 = S.firth_logistic(X1, yA[ok], test=["x"]).set_index("term").loc["x"]
        r6.append({"feature": c, "n_genes": int(ok.sum()), "n_intersection": int(yA[ok].sum()),
                   "or_per_sd_naive": float(np.exp(a0["beta"])), "or_naive_ci_low": float(np.exp(a0["ci_low"])),
                   "or_naive_ci_high": float(np.exp(a0["ci_high"])), "p_naive_uncorrected": float(a0["p_plrt"]),
                   "or_per_sd_adjusted": float(np.exp(a1["beta"])), "or_adj_ci_low": float(np.exp(a1["ci_low"])),
                   "or_adj_ci_high": float(np.exp(a1["ci_high"])), "p_adjusted_uncorrected": float(a1["p_plrt"])})
    _csv(pd.DataFrame(r6), "feature_contrasts_intersection_vs_amc_only.csv")

    # ---- S2: Firth, with and without the M0 covariates (publication count at the cut-off)
    s2 = {}
    if assessable:
        idx = np.where(at_risk)[0]
        s2["unadjusted"] = _firth_score(scol_e[idx], g["P"][idx], None)
        dA = M0.design(covA.assign(pubmed_count_cut=covA["entrez_id"].astype(str).map(t["pc"]).fillna(0)).iloc[idx],
                       pubmed="pubmed_count_cut")
        keep = dA.index.to_numpy()
        s2["adjusted_m0_covariates"] = _firth_score(scol_e[keep], g["P"][keep], dA[M0.COVARS])
    _w(s2, "score_association_firth.json")

    # ---- positive-unlabelled quantities
    en = PU.elkan_noto(g["P"], s)
    boot = PU.elkan_noto_bootstrap(g["P"], s)
    p = en["p"]
    # post hoc addition (CHANGELOG_m15.md, deviations): fitted probability of the unadjusted S2 model, i.e. the share of
    # at-risk genes annotated by 2026 as a function of the score (in-sample; NaN for genes annotated at baseline)
    p_emp = np.full(len(ids), np.nan)
    if assessable:
        u = s2["unadjusted"]
        p_emp[at_risk] = 1 / (1 + np.exp(-(u["intercept"] + u["beta_per_sd"] * (g["P"][at_risk] - u["score_mean"]) / u["score_sd"])))
    order = np.argsort(-g["P"][unl], kind="stable")
    rank = np.empty(unl.sum(), int)
    rank[order] = np.arange(1, unl.sum() + 1)
    n_top = int(np.ceil(unl.sum() / 10))
    pubrank = pd.Series(-pub_cut[unl]).rank(method="min").astype(int).to_numpy()
    status_label = np.where(scol_b[unl], "annotated at baseline (HPO v2022-02-14)",
                            np.where(scol_e[unl], "annotated later (by HPO v2026-09-01)", "not annotated by HPO v2026-09-01"))
    pred = pd.DataFrame({
        "rank": rank, "hgnc_id": ids[unl], "approved_symbol": st_amc["approved_symbol"].to_numpy()[unl],
        "entrez_id": st_amc["entrez_id"].to_numpy()[unl], "score_g_out_of_fold": g["P"][unl],
        "score_sd_over_repeats": oof["P"][:, unl].std(axis=0, ddof=1), "pu_probability": p[unl],
        "p_annotated_by_2026_given_score_posthoc": p_emp[unl], "top_decile": (rank <= n_top).astype(int),
        "top_features": [_top_features(contrib[i], P_COLS) for i in np.where(unl)[0]],
        "in_baseline_file": st_amc["in_baseline_file"].to_numpy(bool)[unl].astype(int),
        "scoliosis_annotated_baseline_2022": scol_b[unl].astype(int),
        "scoliosis_annotated_endpoint_2026": scol_e[unl].astype(int),
        "annotated_later_flag": (at_risk & scol_e)[unl].astype(int), "annotation_status": status_label,
        "scoliosis_terms_endpoint": st_amc["scoliosis_terms_endpoint"].to_numpy()[unl],
        "log_pub_cut": pub_cut[unl], "rank_by_publication_count": pubrank,
        "in_network_string110": (f0["net_absent"].to_numpy()[unl] == 0).astype(int)}).sort_values("rank")
    _csv(pred, "predicted_scoliosis_genes.csv")
    cal_rows = []
    for label, mask, y in (("at risk, y = annotated later", at_risk, scol_e), ("all AMC-only, y = annotated at baseline or later", unl, scol_e | scol_b)):
        pp, yy = p[mask], y[mask].astype(int)
        q = pd.qcut(pd.Series(pp).rank(method="first"), 3, labels=["low", "middle", "high"])
        for lev in ("low", "middle", "high"):
            k = (q == lev).to_numpy()
            cal_rows.append({"set": label, "tertile_of_pu_probability": lev, "n": int(k.sum()), "mean_pu_probability": float(pp[k].mean()),
                             "n_annotated": int(yy[k].sum()), "observed_share_annotated_lower_bound": float(yy[k].mean())})
    _csv(pd.DataFrame(cal_rows), "pu_probability_vs_observed.csv")
    pu = {"method": "Elkan & Noto 2008 non-traditional classifier (L2 logistic regression, C = 1.0), out-of-fold scores, "
                    "20 x stratified 5-fold; class prior by estimator e1",
          "n_labelled": int(s.sum()), "n_unlabelled": int(unl.sum()), "c_label_frequency": en["c"], "c_ci95": boot["c_ci95"],
          "implied_share_scoliosis_genes_among_amc_only": en["share_positive_among_unlabelled"], "share_ci95": boot["share_ci95"],
          "bootstrap": "2,000 resamples of genes with scores held fixed (no refit); seed 42",
          "n_probability_capped_at_1": int((p[unl] >= 1.0).sum()), "top_decile_size": n_top,
          "posthoc_diagnostic_labelled_vs_unlabelled_oof_auroc": {
              "model_P": PU.auroc(g["P"], s), "log_pub_cut_alone": PU.auroc(pub_cut, s),
              "note": "out-of-fold separation of intersection from AMC-only genes; added after results were seen, to "
                      "interpret the class-prior estimate; not a test"},
          "observed_share_annotated_later_among_at_risk": float(scol_e[at_risk].mean()),
          "top_decile_n_annotated_later": int((pred["top_decile"].eq(1) & pred["annotated_later_flag"].eq(1)).sum()),
          "top_decile_n_annotated_at_baseline": int((pred["top_decile"].eq(1) & pred["scoliosis_annotated_baseline_2022"].eq(1)).sum()),
          "limits": ["SCAR (labelled positives are a random sample of positives) is violated: publication count is associated with the label (M0)",
                     "e1 underestimates c when classes overlap, which inflates the probabilities",
                     "probabilities are model output under these assumptions, not observed frequencies",
                     "observed later annotation is a lower bound: 'not annotated by 2026' is not 'no scoliosis'"]}
    _w(pu, "pu_summary.json")

    # ---- S7: follow-up ranking (comparison of predictors); files were not available to this track
    fu = FOLLOWUP / "gp_forward_predictions_2026.csv"
    _w({"status": "not assessed",
        "reason": "the follow-up session's files could not be copied into data/external/followup/ in this track "
                  "(the copy was held by a platform safety check awaiting the user's approval)",
        "file_expected": str(fu.relative_to(PROCESSED.parents[1])), "file_present": bool(fu.exists())},
       "followup_rank_agreement.json")

    # ---- exploratory: background genes with the reduced model B
    gw = pd.read_parquet(PROCESSED / "m15_genomewide_features.parquet")
    bg = gw[~gw["hgnc_id"].isin(harm["hgnc_id"]) & gw["entrez_id"].notna()].reset_index(drop=True)
    e = bg["entrez_id"].astype(str)
    scol_bg = e.map(t["status"]["scoliosis_endpoint"]).eq(True).to_numpy()
    nt = nets["string110"]["nodes"].set_index("hgnc_id").reindex(bg["hgnc_id"])
    Xb = pd.DataFrame({"log_pub_cut": np.log10(1 + bg["pubmed_count_cut"].to_numpy(float)),
                       "log_cds": np.log10(bg["cds_length"].to_numpy(float)), "loeuf": bg["LOEUF"].to_numpy(float),
                       "tau": bg["gtex_tau"].to_numpy(float),
                       "net_rwr_int": np.log10(np.maximum(nt["k_int_all"].to_numpy(float), PU.FLOOR)),
                       "net_rwr_sonly": np.log10(np.maximum(nt["k_sonly"].to_numpy(float), PU.FLOOR)),
                       "net_log_strength": np.log10(nt["strength"].to_numpy(float)),
                       "net_absent": nt["strength"].isna().to_numpy(float),
                       **{c: bg[c].to_numpy(float) for c in CAO}})[B_COLS]
    fitB = PU.fit_logistic(PU.assemble(f0, B_COLS, nets["string110"], full_mask), s)
    gb = PU.predict(fitB, Xb.to_numpy(float))
    keep = ~scol_bg
    bgo = pd.DataFrame({"hgnc_id": bg["hgnc_id"], "symbol": bg["symbol"], "entrez_id": e, "score_g_model_B": gb,
                        "in_network_string110": (Xb["net_absent"] == 0).astype(int),
                        "has_row_in_hpo_endpoint": e.isin(t["status"].index[t["status"]["n_rows_endpoint"].notna()]).astype(int),
                        "n_features_missing": Xb.isna().sum(axis=1).to_numpy()})[keep]
    bgo = bgo.sort_values(["score_g_model_B", "hgnc_id"], ascending=[False, True]).reset_index(drop=True)
    bgo.insert(0, "rank", np.arange(1, len(bgo) + 1))
    comp_rank = pd.Series(np.nan, index=bgo.index)
    full = bgo["n_features_missing"].eq(0) & bgo["in_network_string110"].eq(1)
    comp_rank[full] = np.arange(1, int(full.sum()) + 1)
    bgo["rank_among_genes_with_all_features"] = comp_rank
    _csv(bgo, "exploratory_background_gene_scores.csv")

    # ---- primary test record and summary
    amc_only = by_part.set_index("partition").loc["amc_only"]
    caveats = [
        "NOT AN UNSEEN TEST: the outcome on a closely related model and gene subset was known to the project before the design was fixed",
        "baseline release v2022-02-14 lies 12 months after the HPO data version of the paper (2021-02-08); AMC-only genes "
        "annotated at baseline are excluded from the evaluation set and reported separately",
        "'not annotated by 2026' is not 'no scoliosis': a missing annotation is predictable from the earlier phenotype profile",
        "the model is trained on labelled versus unlabelled genes; publication count is associated with the label (M0), so the "
        "score partly measures how well a gene is studied",
        "the primary test is a ranking within AMC-only genes, not an intersection versus AMC-only contrast; the four M0 covariates "
        "are model features; the covariate-adjusted association is in score_association_firth.json",
        "limb chondrocyte and osteoblast specificity were not used (project rule R2)",
        "few events: the interval is wide"]
    verdict, reason = decide(n1, n0, prim["auroc"] if prim else None, prim["p_perm_one_sided"] if prim else None)
    primary = {
        "step": "M15", "question": "Are some AMC-only genes scoliosis genes that have not been annotated yet?",
        "primary_test": "Time-split validation: among AMC-only genes without a scoliosis annotation in HPO v2022-02-14, the "
                        "out-of-fold score of positive-unlabelled model P (features dated on or before 2021-04-13) ranks genes "
                        "that gained a scoliosis annotation by HPO v2026-09-01 above the others (AUROC > 0.5, one-sided "
                        "permutation test, 100,000 permutations). Reported next to it: paired DeLong comparison with "
                        "publication count at the cut-off alone.",
        "design_logged_utc": DESIGN_UTC, "n_total": int(at_risk.sum()), "n_by_group": {"annotated_later": n1, "not_annotated_by_2026": n0},
        "effect_name": "AUROC of model P", "direction": "one-sided, AUROC > 0.5",
        "effect": prim["auroc"] if prim else None, "ci95": prim["ci95"] if prim else [None, None],
        "p_value": prim["p_perm_one_sided"] if prim else None,
        "outcome": verdict, "reason_if_not_assessable": reason,
        "covariate_adjusted": False,
        "comparison_with_publication_count": None if not prim else {
            "comparator": "log10(1 + publications with PubMed entry date <= 2021-04-13)", "auroc_publication_count": prim["auroc_comparator"],
            "difference_model_minus_publication_count": prim["difference"], "difference_ci95": prim["difference_ci95"],
            "p_two_sided": prim["p_difference_two_sided"], "p_one_sided_model_above": prim["p_difference_one_sided"],
            "test": "paired DeLong test on the same genes"},
        "minimum_events_rule": f"at least {MIN_EVENTS} genes in each outcome group",
        "previously_seen_in_project": True, "seen_note": SEEN_NOTE,
        "family_note": "Whether this test, the follow-up session's primary test, or neither enters the Tier 3 correction family "
                       "is the user's decision, taken later by the lead. The p-value is raw and uncorrected.",
        "caveats": caveats}
    _w(primary, "m15_primary_test.json")
    summary = {"cutoff_date": cal["cutoff_date"], "pmid_cutoff": cal["pmid_cutoff"],
               "baseline_release": HH.BASELINE, "endpoint_release": HH.ENDPOINT, "hpo": build_rep["hpo"],
               "amc_only": {"n": int(amc_only["n"]), "in_baseline_file": int(amc_only["in_baseline_file"]),
                            "scoliosis_annotated_at_baseline": int(amc_only["scoliosis_baseline"]),
                            "at_risk": int(at_risk.sum()), "at_risk_without_row_in_baseline_file": int((at_risk & ~st_amc["in_baseline_file"].to_numpy(bool)).sum()),
                            "annotated_later": n1, "annotated_at_endpoint_any": int(scol_e[unl].sum()),
                            "annotated_at_baseline_but_not_at_endpoint": int((scol_b & ~scol_e)[unl].sum())},
               "intersection": {"n": int(s.sum()), "scoliosis_annotated_at_baseline": int(scol_b[s == 1].sum()),
                                "scoliosis_annotated_at_endpoint": int(scol_e[s == 1].sum())},
               "networks": {k: build_rep[f"kernel_{k}"] for k in TAGS}, "string110_build": build_rep["string110"],
               "n_features_model_P": len(P_COLS), "models": {k: {"n_features": len(v[0]), "network": v[1]} for k, v in models.items()},
               "primary_assessable": bool(assessable), "background_genes_scored_exploratory": int(len(bgo)),
               "background_genes_excluded_scoliosis_annotated_endpoint": int(scol_bg.sum()), "seed": SEED}
    _w(summary, "m15_summary.json")
    return {"primary": primary, "summary": summary, "pu": pu}


if __name__ == "__main__":
    run()
