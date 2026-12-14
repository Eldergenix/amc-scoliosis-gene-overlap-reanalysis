"""M31 runner: the proprioceptive route (one pre-registered primary test, third family).

``run()`` regenerates every file under results/m31/ and data/processed/m31_specificity_scores.parquet offline from the
cache (data/raw/external/m31/, mgi/, hgnc/).  Design, datasets, score definitions, inclusion rules, minimum sizes and
the single primary test are fixed in CHANGELOG_m31.md section 0 (logged 2026-12-01T04:20:45Z, before any atlas value
was joined to the gene partition).  Run: python scripts/run_milestone.py m31  (or python -c "import amc_sc.m31 as m;
m.run()").
"""
from __future__ import annotations

import json

import numpy as np
import pandas as pd

from . import PROCESSED, RESULTS, SEED
from . import firthx as FX
from . import m0 as M0
from . import proprio as PR

OUT = RESULTS / "m31"
SCORES_FILE = PROCESSED / "m31_specificity_scores.parquet"
PROBES = PROCESSED / "m31_source_probes.jsonl"
DESIGN_LOGGED_UTC = "2026-12-01T04:20:45Z"
DESIGN_ARTIFACT = "m31_design_snapshot.md (artifact version 3486b346-935e-434a-bb02-d6f58d060698)"
MIN_N, MIN_GROUP = 100, 30
INT, AMC = "amc_sc_intersection", "amc_only"
COVARS = list(M0.COVARS)
Z95, Z80 = 1.6448536269514722, 0.8416212335729143
QUESTION = ("Do genes shared by AMC and scoliosis act more often through the proprioceptive arc than AMC-only genes, "
            "i.e. are intersection genes more specific to proprioceptive sensory neurons (relative to the other dorsal "
            "root ganglion neuron types) than AMC-only genes?")
PRIMARY_STATEMENT = ("Firth logistic regression of intersection (1) vs AMC-only (0) membership on proprioceptor "
                     "specificity per SD (M8 z-score of the author-labelled 'Proprioceptors' class among 15 adult mouse "
                     "DRG neuron types, Sharma et al. 2020, GSM4130750; one-to-one orthologues), adjusted for the four "
                     "M0 covariates; one-sided H1: OR > 1; penalised likelihood-ratio test.")
MARKERS = [("d1", "Pvalb", "Proprioceptors"), ("d1", "Runx3", "Proprioceptors"), ("d1", "Etv1", "Proprioceptors"),
           ("d1", "Mrgprd", "Nonpeptidergic nociceptors"), ("d2", "Pvalb", "Proprioceptor"),
           ("d2", "Runx3", "Proprioceptor"), ("d2", "Etv1", "Proprioceptor"),
           ("d2", "Mrgprd", "Nonpeptidergic Nociceptor"), ("d3", "PVALB", "hPropr"),
           ("d4", "Egr3", "spindle_vs_muscle"), ("d4", "Myh7b", "spindle_vs_muscle"),
           ("d4", "Piezo2", "spindle_vs_muscle")]
DATASETS = {
    "d1": "Sharma et al. 2020 Nature 577:392; GEO GSE139088 / GSM4130750; adult mouse DRG (P28-42) scRNA-seq, "
          "10x; 11,139 cells; author 'Cell identity' labels",
    "d2": "Zheng et al. 2019 Neuron 103:598; GEO GSE131230; FACS-purified genetically labelled mouse DRG subtypes, "
          "bulk RNA-seq (author RPKM), 8 subtypes, 26 samples",
    "d3": "Yu et al. 2024 Nat Neurosci; GEO GSE249746; human DRG single-soma Smart-seq2 (LCM), 1,136 somata; author "
          "'cell identity' per sample",
    "d4": "Bornstein et al. 2023 eLife 12:e81843; GEO GSE208147; mouse deep-masseter muscle spindle (5) vs adjacent "
          "extrafusal muscle (6), bulk RNA-seq, author DESeq2 output",
}


def _fmt(df: pd.DataFrame, path) -> None:
    df.to_csv(path, index=False, float_format="%.10g", lineterminator="\n")


def _json(obj, path) -> None:
    path.write_text(json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n")


def _num(x):
    return None if x is None or not np.isfinite(x) else float(x)


def one_sided_p(p_two: float, beta: float) -> float:
    """One-sided p for H1: beta > 0 from a two-sided likelihood-ratio p-value (as M17)."""
    return p_two / 2 if beta > 0 else 1 - p_two / 2


def _by_hgnc(df: pd.DataFrame) -> pd.DataFrame:
    return df.sort_values("hgnc_id", key=lambda s: s.str[5:].astype(int)).reset_index(drop=True)


# ----------------------------------------------------------------------------------------------- score assembly
def build_scores() -> dict:
    """Genome-wide scores by hgnc_id plus the cell-type, mapping and marker-QC tables (no gene list involved)."""
    rep, syn = PR.mgi_report(), PR.mgi_synonyms()
    pairs = PR.one_to_one_pairs()
    hg = pd.read_csv(PR.HGNC_FILE, sep="\t", dtype=str, low_memory=False)
    ct, maps, qc = [], [], []

    # D1 Sharma (primary atlas)
    g1, lab1, M1 = PR.read_sharma()
    T1 = PR.included_types(lab1, PR.D1_EXCLUDE)
    E1, Fr1, _ = PR.aggregate_sc(M1, lab1, T1)
    del M1
    Z1, U1 = PR.specificity_frame(E1, T1)
    ZF1, _ = PR.specificity_frame(Fr1, T1)
    v1 = pd.DataFrame({"d1_z_prop": Z1[PR.PROP["d1"]], "d1_z_npn": Z1[PR.NPN["d1"]],
                       "d1_zf_prop": ZF1[PR.PROP["d1"]], "d1_undetected": U1.to_numpy(),
                       "d1_expressed": Fr1.max(1) >= PR.EXPRESSED_FRAC})
    m1 = PR.map_mouse_symbols(g1, rep, syn)
    ct.append(PR.celltype_table("d1", lab1, T1, "cells"))
    maps.append(m1["route"].value_counts().rename_axis("route").reset_index(name="n_rows").assign(dataset="d1"))
    s1 = PR.mouse_to_human(m1, v1, pairs).rename(columns={"mgi_id": "mgi_id_d1"})

    # D2 Zheng (replication, genetic labels)
    gz, Ez = PR.read_zheng()
    T2 = list(Ez.columns)
    Z2, U2 = PR.specificity_frame(Ez.to_numpy(), T2)
    v2 = pd.DataFrame({"d2_z_prop": Z2[PR.PROP["d2"]], "d2_z_npn": Z2[PR.NPN["d2"]], "d2_undetected": U2.to_numpy()})
    m2 = PR.map_mouse_ensembl(gz["ensembl_mouse"], rep)
    reps = PR.zheng_replicates()
    ct.append(pd.DataFrame({"dataset": "d2", "label": reps.index, "n": reps.to_numpy(), "unit": "replicates",
                            "included": True}))
    maps.append(m2["route"].value_counts().rename_axis("route").reset_index(name="n_rows").assign(dataset="d2"))
    s2 = PR.mouse_to_human(m2, v2, pairs).rename(columns={"mgi_id": "mgi_id_d2"})

    # D3 Yu (human; no orthology step)
    g3, lab3, M3 = PR.read_yu()
    T3 = PR.included_types(lab3, PR.D3_EXCLUDE)
    E3, _, _ = PR.aggregate_sc(M3, lab3, T3)
    Z3, U3 = PR.specificity_frame(E3, T3)
    m3 = PR.map_human_symbols(g3, hg)
    ct.append(PR.celltype_table("d3", lab3, T3, "cells"))
    maps.append(m3["route"].value_counts().rename_axis("route").reset_index(name="n_rows").assign(dataset="d3"))
    v3 = pd.DataFrame({"hgnc_id": m3["hgnc_id"], "d3_z_prop": Z3[PR.PROP["d3"]].to_numpy(),
                       "d3_z_np1": Z3[PR.NPN["d3"]].to_numpy(), "d3_undetected": U3.to_numpy()})
    s3 = v3.dropna(subset=["hgnc_id"])

    # D4 Bornstein (spindle vs extrafusal muscle)
    bo = PR.read_bornstein()
    m4 = PR.map_mouse_symbols(bo["symbol"], rep, syn)
    ct.append(pd.DataFrame({"dataset": "d4", "label": ["spindle", "extrafusal_muscle"], "n": [5, 6],
                            "unit": "samples", "included": True}))
    maps.append(m4["route"].value_counts().rename_axis("route").reset_index(name="n_rows").assign(dataset="d4"))
    v4 = bo[["s_spindle", "log2fc_author", "undetected"]].rename(
        columns={"s_spindle": "d4_s", "log2fc_author": "d4_log2fc", "undetected": "d4_undetected"})
    s4 = PR.mouse_to_human(m4, v4, pairs).rename(columns={"mgi_id": "mgi_id_d4"})

    # genome-wide table: every human gene with a one-to-one mouse orthologue or a D3 score
    base = pd.DataFrame({"hgnc_id": sorted(set(pairs["hgnc_id"]) | set(s3["hgnc_id"]))})
    base = base.merge(pairs.rename(columns={"mgi_id": "mgi_id_one_to_one"}), on="hgnc_id", how="left")
    sc = base.merge(s1.drop(columns="mgi_id_d1"), on="hgnc_id", how="left") \
             .merge(s2.drop(columns="mgi_id_d2"), on="hgnc_id", how="left") \
             .merge(s3, on="hgnc_id", how="left") \
             .merge(s4.drop(columns="mgi_id_d4"), on="hgnc_id", how="left")
    for d, col in (("d1", "d1_z_prop"), ("d2", "d2_z_prop"), ("d3", "d3_z_prop"), ("d4", "d4_s")):
        sc[f"{d}_present"] = sc[col].notna()
    for c in ("d1_undetected", "d1_expressed", "d2_undetected", "d3_undetected", "d4_undetected"):
        sc[c] = sc[c].astype("boolean")
    sc = _by_hgnc(sc)
    if not sc["hgnc_id"].is_unique:
        raise RuntimeError("score table not unique by hgnc_id")

    # marker QC (dataset rows, by the dataset's own identifiers; no gene list)
    look = {"d1": (pd.Series(g1), Z1), "d2": (gz["symbol"], Z2), "d3": (pd.Series(g3), Z3)}
    for d, gene, label in MARKERS:
        if d == "d4":
            hit = bo.index[bo["symbol"] == gene]
            val = float(bo.loc[hit[0], "s_spindle"]) if len(hit) == 1 else np.nan
            kind = "s_spindle"
        else:
            sym, Z = look[d]
            hit = np.where(sym.to_numpy() == gene)[0]
            val = float(Z.iloc[hit[0]][label]) if len(hit) == 1 else np.nan
            kind = "z_specificity"
        qc.append({"dataset": d, "gene": gene, "label": label, "score": kind, "value": val,
                   "expected": "> 0", "passes": bool(np.isfinite(val) and val > 0)})
    mp = pd.concat(maps, ignore_index=True)[["dataset", "route", "n_rows"]].sort_values(["dataset", "route"])
    scored = {"d1": int(sc["d1_present"].sum()), "d2": int(sc["d2_present"].sum()),
              "d3": int(sc["d3_present"].sum()), "d4": int(sc["d4_present"].sum())}
    mp = pd.concat([mp, pd.DataFrame({"dataset": list(scored), "route": "human_genes_scored",
                                      "n_rows": list(scored.values())})], ignore_index=True)
    return {"scores": sc, "celltypes": pd.concat(ct, ignore_index=True), "mapping": mp.reset_index(drop=True),
            "marker_qc": pd.DataFrame(qc), "types": {"d1": T1, "d2": T2, "d3": T3}}


# --------------------------------------------------------------------------------------------------- contrasts
def contrast(frame: pd.DataFrame, xcols: list[str], *, analysis: str, role: str, dataset: str, sided: str,
             models=("unadjusted", "adjusted"), joint: bool = False) -> list[dict]:
    """Firth contrast of y (intersection 1 / AMC-only 0) on continuous scores per SD, without and with the M0
    covariates.  ``frame``: AMC genes with M0 raw covariates, ``y`` and the score columns (non-missing).  The M0
    design (complete cases, covariate z-scores within the set) is built here; each score is re-standardised within the
    analysed set.  Below the minimum sizes only counts are returned ('not assessable')."""
    d = M0.design(frame)
    y = d["y"].to_numpy(float)
    base = {"analysis": analysis, "role": role, "dataset": dataset, "score": "+".join(xcols), "sidedness": sided,
            "n": int(len(d)), "n_intersection": int(y.sum()), "n_amc_only": int((1 - y).sum()),
            "n_dropped_incomplete_covariates": int(len(frame) - len(d))}
    reasons = []
    if base["n"] < MIN_N:
        reasons.append(f"{base['n']} genes in the analysed set (< {MIN_N})")
    if min(base["n_intersection"], base["n_amc_only"]) < MIN_GROUP:
        reasons.append(f"a partition group has fewer than {MIN_GROUP} genes")
    xs = []
    for c in xcols:
        v = d[c].astype(float)
        sd = v.std(ddof=0)
        if not sd > 0:
            reasons.append(f"SD of {c} is 0")
            continue
        d["x_" + c] = (v - v.mean()) / sd
        xs.append("x_" + c)
    rows = []
    names = list(xcols) + (["joint"] if joint else [])
    for tag in models:
        cv = [] if tag == "unadjusted" else COVARS
        block = [{**base, "model": tag, "covariates": "+".join(cv), "term": t, "assessable": not reasons,
                  "reason_not_assessable": "; ".join(reasons), "odds_ratio": np.nan, "ci95_low": np.nan,
                  "ci95_high": np.nan, "beta": np.nan, "se_wald": np.nan, "lr": np.nan,
                  "df": len(xcols) if t == "joint" else 1, "p_two_sided": np.nan, "p_one_sided": np.nan}
                 for t in names]
        rows += block
        if reasons:
            continue
        X = d[["const"] + cv + xs]
        try:
            tab = FX.firth_table(X, y, xs, joint={"joint": xs} if joint else None).set_index("term")
        except (FX.FirthNotConverged, np.linalg.LinAlgError) as exc:
            for r in block:
                r.update({"assessable": False, "reason_not_assessable": f"not estimable: {exc}"})
            continue
        for r in block:
            e = tab.loc["joint" if r["term"] == "joint" else "x_" + r["term"]]
            r.update({"odds_ratio": e["odds_ratio"], "ci95_low": e["ci95_low"], "ci95_high": e["ci95_high"],
                      "beta": e["beta"], "se_wald": e["se_wald"], "lr": e["lr"], "p_two_sided": e["p_plrt"]})
            if sided == "one-sided (OR > 1)" and r["term"] != "joint":
                r["p_one_sided"] = one_sided_p(e["p_plrt"], e["beta"])
    return rows


def power_context(frame: pd.DataFrame, xcol: str) -> dict:
    """Design 0.6 context: minimal detectable OR per SD, 80% power, one-sided alpha 0.05 (not a test)."""
    d = M0.design(frame)
    y, v = d["y"].to_numpy(float), d[xcol].to_numpy(float)
    x = (v - v.mean()) / v.std(ddof=0)
    C = d[["const"] + COVARS].to_numpy(float)
    res = x - C @ np.linalg.lstsq(C, x, rcond=None)[0]
    r2 = float(1 - res.var() / x.var())
    n, p = len(d), float(y.mean())
    return {"n": int(n), "share_intersection": p, "r2_score_on_covariates": r2,
            "min_detectable_or_per_sd": float(np.exp((Z95 + Z80) / np.sqrt(n * p * (1 - p) * (1 - r2)))),
            "formula": "exp((z_0.95 + z_0.80) / sqrt(n p (1 - p) (1 - R2)))", "note": "context only, not a test"}


def amc_frame(sc: pd.DataFrame) -> pd.DataFrame:
    cov = pd.read_parquet(PROCESSED / "gene_covariates.parquet")
    amc = cov[cov["in_A"]].copy()
    if set(amc["partition"]) != {INT, AMC}:
        raise RuntimeError("unexpected partition labels among in_A genes")
    amc["y"] = (amc["partition"] == INT).astype(float)
    amc = amc.merge(sc, on="hgnc_id", how="left")
    for c in ("d1_present", "d2_present", "d3_present", "d4_present"):
        amc[c] = amc[c].fillna(False).astype(bool)
    return _by_hgnc(amc)


# --------------------------------------------------------------------------------------------------------- run
def run() -> dict:
    np.random.seed(SEED)
    OUT.mkdir(parents=True, exist_ok=True)
    b = build_scores()
    sc = b["scores"]
    sc.to_parquet(SCORES_FILE, index=False)
    amc = amc_frame(sc)
    has1 = amc["d1_present"].eq(True)
    o2o = amc["mgi_id_one_to_one"].notna()
    one, two = "one-sided (OR > 1)", "two-sided"
    specs = [  # (analysis, role, dataset, frame, xcols, sidedness, models, joint)
        ("primary", "primary", "d1", amc[has1], ["d1_z_prop"], one, ("unadjusted", "adjusted"), False),
        ("S1_spindle", "secondary", "d4", amc[amc["d4_present"].eq(True)], ["d4_s"], one,
         ("unadjusted", "adjusted"), False),
        ("S1b_spindle_author_log2fc", "secondary", "d4", amc[amc["d4_log2fc"].notna()], ["d4_log2fc"], one,
         ("unadjusted", "adjusted"), False),
        ("S3_negative_control_npn", "negative_control", "d1", amc[has1], ["d1_z_npn"], two,
         ("unadjusted", "adjusted"), False),
        ("S4_zheng_proprioceptor", "secondary", "d2", amc[amc["d2_present"].eq(True)], ["d2_z_prop"], one,
         ("unadjusted", "adjusted"), False),
        ("S4_zheng_negative_control_npn", "negative_control", "d2", amc[amc["d2_present"].eq(True)], ["d2_z_npn"],
         two, ("unadjusted", "adjusted"), False),
        ("S5_human_hPropr", "secondary", "d3", amc[amc["d3_present"].eq(True)], ["d3_z_prop"], one,
         ("unadjusted", "adjusted"), False),
        ("S5_human_negative_control_hNP1", "negative_control", "d3", amc[amc["d3_present"].eq(True)], ["d3_z_np1"],
         two, ("unadjusted", "adjusted"), False),
        ("S6a_expressed_only", "sensitivity", "d1", amc[has1 & amc["d1_expressed"].eq(True)], ["d1_z_prop"], one,
         ("unadjusted", "adjusted"), False),
        ("S6b_fraction_based", "sensitivity", "d1", amc[has1], ["d1_zf_prop"], one, ("unadjusted", "adjusted"),
         False),
        ("S6c_absent_as_undetected", "sensitivity", "d1",
         amc[o2o].assign(d1_z_prop=lambda d: d["d1_z_prop"].fillna(0.0)), ["d1_z_prop"], one,
         ("unadjusted", "adjusted"), False),
        ("S7_joint_proprioceptor_spindle", "exploratory", "d1+d4",
         amc[has1 & amc["d4_present"].eq(True)], ["d1_z_prop", "d4_s"], two, ("adjusted",), True),
    ]
    rows = []
    for analysis, role, ds, frame, xcols, sided, models, joint in specs:
        rows += contrast(frame, xcols, analysis=analysis, role=role, dataset=ds, sided=sided, models=models,
                         joint=joint)
    res = pd.DataFrame(rows)
    _fmt(res, OUT / "model_results.csv")

    prim = res[(res["analysis"] == "primary") & (res["model"] == "adjusted")].iloc[0]
    una = res[(res["analysis"] == "primary") & (res["model"] == "unadjusted")].iloc[0]
    assessable = bool(prim["assessable"])
    cts = b["celltypes"]
    n_prop_cells = int(cts.loc[(cts["dataset"] == "d1") & (cts["label"] == PR.PROP["d1"]), "n"].iloc[0])
    if n_prop_cells < PR.MIN_CELLS:
        assessable = False
    pw = power_context(amc[has1], "d1_z_prop") if assessable else None
    _json(pw or {"note": "primary not assessable"}, OUT / "power_context.json")
    if assessable:
        outcome = "supported" if (prim["p_one_sided"] < 0.05 and prim["odds_ratio"] > 1) else "not supported"
    else:
        outcome = "not assessable"
    d_prim = M0.design(amc[has1])
    qc = b["marker_qc"]
    caveats = [
        "The membership label is curated (Latypova et al. 2021 lists) and may reflect ascertainment; AMC-only genes are "
        "not confirmed negatives: 'not annotated with scoliosis' is not 'no scoliosis' (missing HPO scoliosis "
        "annotations are predictable from a gene's earlier phenotype profile).",
        "Specificity is relative to the other adult DRG neuron types (P28-42 mouse), not body-wide and not prenatal; "
        "AMC arises prenatally.",
        "Mouse scores use one-to-one orthologues only; AMC genes without one, or whose orthologue is absent from the "
        "D1 file, are not measured (sensitivity S6c enters the absent ones as 0).",
        "No single-nucleus dataset with author intrafusal-fibre labels was retrievable (E-MTAB-8623 has no processed "
        "data or labels); the muscle-spindle secondary uses bulk microdissected spindle vs extrafusal muscle (D4).",
        "M8 (muscle/tendon specificity) is a property of the curated AMC gene set and did not generalise to other "
        "disease genes; this test is likewise confined to the AMC gene set.",
        "One-sided test as pre-registered; the raw p-value is not family-corrected here (third family, size 4, "
        "corrected by the lead).",
        "Rule R2 respected: no chondrocyte or osteoblast score is computed or used.",
    ]
    if not qc["passes"].all():
        caveats.append("Label QC failures: " + ", ".join(f"{r.dataset}:{r.gene}" for r in qc.itertuples()
                                                       if not r.passes))
    primary = {
        "step": "M31", "question": QUESTION, "primary_test": PRIMARY_STATEMENT,
        "design_logged_utc": DESIGN_LOGGED_UTC, "design_artifact": DESIGN_ARTIFACT,
        "n_total": int(prim["n"]),
        "n_by_group": {INT: int(prim["n_intersection"]), AMC: int(prim["n_amc_only"])},
        "n_amc_genes": int(len(amc)), "n_amc_genes_with_one_to_one_orthologue": int(o2o.sum()),
        "n_amc_genes_with_d1_score": int(has1.sum()),
        "n_dropped_incomplete_covariates": int(prim["n_dropped_incomplete_covariates"]),
        "n_undetected_in_analysed_set": int(d_prim["d1_undetected"].eq(True).sum()),
        "n_proprioceptor_cells": n_prop_cells,
        "effect_name": "odds ratio per SD of proprioceptor specificity (Firth, M0-covariate adjusted)",
        "effect": _num(prim["odds_ratio"]),
        "ci95": [_num(prim["ci95_low"]), _num(prim["ci95_high"])],
        "ci95_method": "profile penalised likelihood",
        "p_value": _num(prim["p_one_sided"]) if assessable else None,
        "p_value_sidedness": "one-sided, H1: OR > 1 (pre-stated direction)",
        "p_two_sided": _num(prim["p_two_sided"]),
        "outcome": outcome,
        "reason_if_not_assessable": "" if assessable else (prim["reason_not_assessable"] or
                                                           "fewer than the minimum proprioceptor cells"),
        "covariate_adjusted": True,
        "covariates": COVARS,
        "unadjusted": {"effect": _num(una["odds_ratio"]), "ci95": [_num(una["ci95_low"]), _num(una["ci95_high"])],
                       "p_one_sided": _num(una["p_one_sided"]), "p_two_sided": _num(una["p_two_sided"]),
                       "n": int(una["n"])},
        "min_detectable_or_per_sd": None if pw is None else pw["min_detectable_or_per_sd"],
        "label_qc_all_pass": bool(qc["passes"].all()),
        "caveats": caveats,
    }
    _json(primary, OUT / "m31_primary_test.json")

    keep = ["hgnc_id", "approved_symbol", "partition", "mgi_id_one_to_one", "d1_present", "d1_z_prop", "d1_z_npn",
            "d1_zf_prop", "d1_undetected", "d1_expressed", "d2_present", "d2_z_prop", "d2_z_npn", "d2_undetected",
            "d3_present", "d3_z_prop", "d3_z_np1", "d3_undetected", "d4_present", "d4_s", "d4_log2fc",
            "d4_undetected"]
    gt = amc[keep].copy()
    gt["in_primary_analysis_set"] = gt["hgnc_id"].isin(d_prim["hgnc_id"])
    _fmt(gt, OUT / "amc_gene_scores.csv")
    _fmt(qc, OUT / "marker_qc.csv")
    _fmt(b["celltypes"].sort_values(["dataset", "label"]).reset_index(drop=True), OUT / "atlas_celltypes.csv")
    _fmt(b["mapping"], OUT / "id_mapping_summary.csv")
    _json({"datasets": DATASETS, "sources": PR.SOURCES, "reused_cache_files": PR.REUSED,
           "included_types": b["types"], "min_cells_per_type": PR.MIN_CELLS,
           "expressed_fraction_threshold": PR.EXPRESSED_FRAC, "min_n": MIN_N, "min_group": MIN_GROUP,
           "design_logged_utc": DESIGN_LOGGED_UTC}, OUT / "sources_and_settings.json")
    return {"primary": primary, "results": res, "scores": sc, "amc": amc, "marker_qc": qc}
