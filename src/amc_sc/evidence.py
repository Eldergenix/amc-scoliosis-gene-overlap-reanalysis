"""M18 part 2: design matrix of the hierarchical evidence model (layers fixed in CHANGELOG_m18.md section 1.7).

Everything here is deterministic table work in the `amcsc` environment. The sampler runs elsewhere
(scripts/m18_sample.py, environment `amcsc-bayes`) and reads the files written by `write_design`.
"""
from __future__ import annotations

import hashlib
import json

import numpy as np
import pandas as pd

from . import PROCESSED, RESULTS
from . import m0 as M0

COVARS = ["z_log_pubmed", "z_log_cds", "z_tau", "z_loeuf"]          # z_log_pubmed = study-bias term
BIAS = "z_log_pubmed"
LAYERS = {"L0": "annotation completeness", "L1": "network (M1, M11)", "L2": "mechanism and inheritance (M7)",
          "L3": "fetal expression (M8)", "L4": "regulatory DNA at AIS loci (M9)", "L5": "fetal proteome (M11)",
          "L6": "epigenetic regulation (M13)"}
MIN_CARRIERS = 10
MAX_ABS_R = 0.9
DESIGN_FILE = PROCESSED / "m18_design_matrix.parquet"
FEATURE_FILE = PROCESSED / "m18_feature_table.csv"
META_FILE = PROCESSED / "m18_design_meta.json"


def heldout_network_score() -> pd.Series:
    """Cross-fitted signed-RWR contrast score per AMC gene (own label hidden), z-scored within each test fold."""
    cv = pd.read_parquet(RESULTS / "m1" / "cv_task2_heldout_scores.parquet", columns=["repeat", "fold", "method", "node", "score"])
    cv = cv[cv["method"] == "signed_rwr"].copy()
    g = cv.groupby(["repeat", "fold"])["score"]
    cv["z"] = (cv["score"] - g.transform("mean")) / g.transform(lambda v: v.std(ddof=0))
    nodes = pd.read_parquet(PROCESSED / "interactome_nodes_notm040_tissue.parquet", columns=["hgnc_id"])
    s = cv.groupby("node")["z"].mean()
    s.index = nodes["hgnc_id"].to_numpy()[s.index.to_numpy()]
    return s.rename("heldout_signed_rwr")


def raw_features(ids: pd.Index) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Raw (unstandardised) candidate features indexed by HGNC ID, in the order fixed in the design, with their metadata."""
    m7 = pd.read_parquet(PROCESSED / "m7_gene_mechanism_inheritance.parquet").set_index("hgnc_id").reindex(ids)
    mm = pd.read_parquet(PROCESSED / "m11_module_membership.parquet").set_index("hgnc_id")
    fp = pd.read_parquet(PROCESSED / "m11_fetal_protein_detection.parquet").set_index("hgnc_id").reindex(ids)
    sp = pd.read_csv(RESULTS / "m8" / "gene_specificity_scores.csv").set_index("hgnc_id").reindex(ids)
    ev = pd.read_csv(RESULTS / "m8" / "evodevo_window_per_gene.csv").set_index("hgnc_id").reindex(ids)
    fr = pd.read_csv(RESULTS / "m8" / "fetal_restricted_genes.csv").set_index("hgnc_id").reindex(ids)
    g9 = pd.read_parquet(RESULTS / "m9" / "gene_level_table.parquet").set_index("hgnc_id")
    a13 = pd.read_parquet(PROCESSED / "m13_gene_annotations.parquet").set_index("hgnc_id").reindex(ids)
    net = mm.reindex(ids)
    b = lambda s: s.astype("boolean").astype("Float64").astype(float)
    spec = [  # (name, layer, kind, source, values)
        ("mechanism_unknown", "L0", "binary", "m7_gene_mechanism_inheritance.parquet", b(m7["mechanism_unknown"])),
        ("inheritance_unknown", "L0", "binary", "m7_gene_mechanism_inheritance.parquet", (m7["inheritance_class"] == "unknown").astype(float)),
        ("not_in_network", "L0", "binary", "m11_module_membership.parquet", net["degree"].isna().astype(float)),
        ("no_proteome_row", "L0", "binary", "m11_fetal_protein_detection.parquet", 1.0 - b(fp["has_row_in_map"])),
        ("no_truncating_share", "L0", "binary", "m7_gene_mechanism_inheritance.parquet", m7["clinvar_truncating_share"].isna().astype(float)),
        ("limb_undetected", "L0", "binary", "results/m8/gene_specificity_scores.csv", b(sp["limb_undetected"])),
        ("heldout_signed_rwr", "L1", "continuous", "results/m1/cv_task2_heldout_scores.parquet", heldout_network_score().reindex(ids)),
        ("log10_degree", "L1", "continuous", "m11_module_membership.parquet", np.log10(net["degree"].astype(float))),
        ("participation_coefficient", "L1", "continuous", "m11_module_membership.parquet", net["participation_coefficient_median_25_runs"]),
        ("any_gof_or_dn", "L2", "binary", "m7_gene_mechanism_inheritance.parquet", b(m7["any_gof_or_dn"])),
        ("has_lof_evidence", "L2", "binary", "m7_gene_mechanism_inheritance.parquet", b(m7["has_lof_evidence"])),
        ("inh_AD", "L2", "binary", "m7_gene_mechanism_inheritance.parquet", (m7["inheritance_class"] == "AD").astype(float)),
        ("inh_AD_AR", "L2", "binary", "m7_gene_mechanism_inheritance.parquet", (m7["inheritance_class"] == "AD_AR").astype(float)),
        ("inh_XL", "L2", "binary", "m7_gene_mechanism_inheritance.parquet", (m7["inheritance_class"] == "XL").astype(float)),
        ("clinvar_truncating_share", "L2", "continuous", "m7_gene_mechanism_inheritance.parquet", m7["clinvar_truncating_share"]),
        ("limb_z_skeletal_myocyte", "L3", "continuous", "results/m8/gene_specificity_scores.csv", sp["limb_z_skeletal_myocyte"]),
        ("limb_z_tenocyte_fibroblast", "L3", "continuous", "results/m8/gene_specificity_scores.csv", sp["limb_z_tenocyte_fibroblast"]),
        ("limb_z_schwann_cell", "L3", "continuous", "results/m8/gene_specificity_scores.csv", sp["limb_z_schwann_cell"]),
        ("evodevo_prenatal_bias", "L3", "continuous", "results/m8/evodevo_window_per_gene.csv", ev["prenatal_bias"]),
        ("fetal_restricted_any", "L3", "binary", "results/m8/fetal_restricted_genes.csv", b(fr["fetal_restricted_any"])),
        ("ais_gws_element_link", "L4", "binary", "results/m9/gene_level_table.parquet", g9["y_GCST008789"].reindex(ids).fillna(0).astype(float)),
        ("ais_suggestive_element_link", "L4", "binary", "results/m9/gene_level_table.parquet", g9["y_GCST008789_suggestive"].reindex(ids).fillna(0).astype(float)),
        ("n_fetal_tissues_detected", "L5", "continuous", "m11_fetal_protein_detection.parquet", fp["n_fetal_tissues_detected"].astype(float)),
        ("imprinted", "L6", "binary", "m13_gene_annotations.parquet", b(a13["imprinted"])),
        ("chromatin_regulator", "L6", "binary", "m13_gene_annotations.parquet", b(a13["chromatin_regulator"])),
        ("episignature_levy2022", "L6", "binary", "m13_gene_annotations.parquet", b(a13["episignature_levy2022"])),
    ]
    X = pd.DataFrame({n: pd.Series(np.asarray(v, float), index=ids) for n, _, _, _, v in spec})
    meta = pd.DataFrame([{"feature": n, "layer": l, "layer_name": LAYERS[l], "kind": k, "source": s} for n, l, k, s, _ in spec])
    return X, meta


def build_design() -> dict:
    """Analysis set, outcome, covariates and layer features. Applies the feature rules of the design to predictors only."""
    cov = pd.read_parquet(PROCESSED / "gene_covariates.parquet")
    amc = cov[cov["in_A"]]
    d = M0.design(amc).sort_values("hgnc_id").reset_index(drop=True)          # M0 complete-case rule and z-scores
    ids = pd.Index(d["hgnc_id"])
    Xraw, meta = raw_features(ids)
    meta["n_missing"] = Xraw.isna().sum().to_numpy()
    meta["n_carriers"] = [int(np.nansum(Xraw[f])) if k == "binary" else np.nan for f, k in zip(meta["feature"], meta["kind"])]
    Ximp = Xraw.fillna(Xraw.mean())
    keep, reason = [], []
    for f, k in zip(meta["feature"], meta["kind"]):
        x = Ximp[f].to_numpy()
        why = ""
        if x.std(ddof=0) == 0:
            why = "constant in the analysis set"
        elif k == "binary" and (x.sum() < MIN_CARRIERS or (len(x) - x.sum()) < MIN_CARRIERS):
            why = f"fewer than {MIN_CARRIERS} carriers or non-carriers"
        else:
            for g in keep:
                r = np.corrcoef(x, Ximp[g].to_numpy())[0, 1]
                if abs(r) > MAX_ABS_R:
                    why = f"|r| = {abs(r):.3f} > {MAX_ABS_R} with {g}"
                    break
        reason.append(why)
        if not why:
            keep.append(f)
    meta["in_model"] = [r == "" for r in reason]
    meta["dropped_reason"] = reason
    meta["mean_raw"] = Ximp.mean().to_numpy()
    meta["sd_raw"] = Ximp.std(ddof=0).to_numpy()
    Z = (Ximp[keep] - Ximp[keep].mean()) / Ximp[keep].std(ddof=0)
    out = pd.concat([d[["hgnc_id", "approved_symbol"]], d["in_S"].astype(int).rename("y"), d[COVARS].reset_index(drop=True),
                     Z.reset_index(drop=True).add_prefix("x_")], axis=1)
    part = pd.read_parquet(PROCESSED / "harmonized_gene_sets.parquet", columns=["hgnc_id", "partition"]).set_index("hgnc_id")
    out.insert(2, "partition", part["partition"].reindex(ids).to_numpy())
    excluded = amc.loc[~amc["hgnc_id"].isin(ids), ["hgnc_id", "approved_symbol"]].sort_values("hgnc_id")
    return {"design": out, "features": meta, "excluded": excluded}


def reference_shift(meta: pd.DataFrame) -> dict:
    """Standardised value of each kept L0 feature when the raw indicator is 0 ('annotation present')."""
    m = meta[(meta["layer"] == "L0") & meta["in_model"]]
    return {f"x_{f}": float((0.0 - mu) / sd) for f, mu, sd in zip(m["feature"], m["mean_raw"], m["sd_raw"])}


def design_sha256(design: pd.DataFrame) -> str:
    """Hash of the numeric content the sampler sees (row order, y, covariates, features), independent of file format."""
    cols = ["y"] + COVARS + [c for c in design.columns if c.startswith("x_")]
    h = hashlib.sha256()
    h.update("|".join(design["hgnc_id"]).encode())
    h.update("|".join(cols).encode())
    h.update(np.ascontiguousarray(design[cols].to_numpy(np.float64)).tobytes())
    return h.hexdigest()


def write_design() -> dict:
    b = build_design()
    b["design"].to_parquet(DESIGN_FILE, index=False)
    b["features"].to_csv(FEATURE_FILE, index=False)
    kept = b["features"][b["features"]["in_model"]]
    meta = {"n_genes": int(len(b["design"])), "n_intersection": int(b["design"]["y"].sum()),
            "covariates": COVARS, "study_bias_term": BIAS,
            "layers": {l: kept.loc[kept["layer"] == l, "feature"].tolist() for l in LAYERS},
            "layers_without_feature": [l for l in LAYERS if not (kept["layer"] == l).any()],
            "excluded_genes_incomplete_m0_covariates": b["excluded"]["hgnc_id"].tolist(),
            "reference_shift_L0": reference_shift(b["features"]), "design_sha256": design_sha256(b["design"])}
    META_FILE.write_text(json.dumps(meta, indent=1, sort_keys=True))
    return meta
