"""M1 runner: network -> nested CV -> genome-wide diffusion atlas -> chr5 CNV dissection.

Run with ``python -m amc_sc.m1``. Final hyper-parameters are the modal inner-CV selections
(see CHANGELOG_RESEARCH.md); nothing is tuned on held-out performance.
"""
from __future__ import annotations

import json

import numpy as np
import pandas as pd
from scipy import stats as st

from . import covariates as COV
from . import PROCESSED, RAW, RESULTS, SEED
from . import cnv as CNV
from . import diffusion as DF
from . import hygiene as H
from . import network as NW
from . import stats as S
from . import validation as V

OUT = RESULTS / "m1"
PRIMARY = "notm040_tissue"
B_PERM = 10000          # blueprint: 1,000; raised so BH over ~16.7k candidates has resolution (see changelog)
B_PERM_CIRCULAR = 1000
BATCH = 250
TARGETS = {"task1_auroc_min": 0.78, "task1_auroc_goal": 0.80, "lift_p": 0.01, "fbn2_top_fraction": 0.05}


def build_networks(sensitivity: bool = False) -> dict:
    hg = H.load_hgnc()
    harm = pd.read_parquet(PROCESSED / "harmonized_gene_sets.parquet")
    gx = COV.gtex_expression()          # parsed from the cached GTEx v8 file; no intermediate cache is read
    ex = hg[["hgnc_id", "ensembl_gene_id", "locus_group"]].merge(
        gx[["ensembl_gene_id", "nms_log2tpm"]], on="ensembl_gene_id", how="left")
    ex = ex[ex["locus_group"] == "protein-coding gene"].drop_duplicates("hgnc_id")
    expr = ex.set_index("hgnc_id")["nms_log2tpm"].rank(pct=True)
    edges, meta = NW.build_edges(hg, 0.40)
    edges.to_parquet(PROCESSED / "string_notm_edges_040.parquet", index=False)
    summary = {"edges_040": meta}
    ann = hg[["hgnc_id", "symbol", "ensembl_gene_id", "entrez_id", "locus_group", "location"]]
    variants = [(PRIMARY, edges, expr)]
    if sensitivity:
        variants += [("notm040", edges, None), ("notm070_tissue", edges[edges["score"] >= 0.70], expr)]
    for tag, e, ev in variants:
        nodes, W, m = NW.assemble(e, ev)
        nodes = nodes.merge(ann, on="hgnc_id", how="left").merge(
            harm[["hgnc_id", "in_A", "in_S", "partition"]], on="hgnc_id", how="left")
        nodes["in_A"] = nodes["in_A"].eq(True)
        nodes["in_S"] = nodes["in_S"].eq(True)
        nodes["partition"] = nodes["partition"].fillna("background")
        nodes["e_nms"] = nodes["hgnc_id"].map(expr)
        NW.save_network(nodes, W, tag)
        m["nodes_by_partition"] = nodes["partition"].value_counts().to_dict()
        summary[tag] = m
    inn = set(NW.load_network(PRIMARY)[0]["hgnc_id"])
    absent = harm[~harm["hgnc_id"].isin(inn)]
    summary["harmonized_genes_absent_from_primary_network"] = (
        absent.groupby("partition")["approved_symbol"].agg(list).to_dict())
    return summary


def load_ops(tag: str):
    nodes, W = NW.load_network(tag)
    Wt, L = NW.normalized_operators(W)
    return nodes, {"W": W, "Wt": Wt, "L": L}, np.asarray(W.sum(axis=1)).ravel()


def _strata(nodes, pos):
    t1 = pd.read_parquet(PROCESSED / "table1_categories.parquet").drop_duplicates("hgnc_id").set_index("hgnc_id")["table1_category"]
    return nodes.loc[pos, "hgnc_id"].map(t1).fillna("not in Table 1").to_numpy()


def cross_validate(tag: str, n_perm: int = 10000, n_boot: int = 2000) -> dict:
    nodes, ops, d = load_ops(tag)
    pos = np.where(nodes["partition"] == "amc_sc_intersection")[0]
    neg = np.where(nodes["partition"] == "amc_only")[0]
    other = np.where(nodes["partition"].isin(["amc_only", "scoliosis_only"]))[0]
    t1 = V.task1(ops, pos, _strata(nodes, pos), d, exclude_from_neg=other)
    t2 = V.task2(ops, pos, neg, d, n_perm=n_perm, n_boot=n_boot)
    return {"task1": t1, "task2": t2,
            "paired": [V.paired_gene_test(t1["genes"], a, b) for a, b in
                       (("rwr", "degree"), ("heat", "degree"), ("degree", "random"))]}


def modal_params(cv: dict) -> dict:
    f1, f2 = cv["task1"]["folds"], cv["task2"]["folds"]
    return {"heat_t": float(f1[f1["method"] == "heat"]["param"].mode().iloc[0]),
            "rwr_alpha": float(f1[f1["method"] == "rwr"]["param"].mode().iloc[0]),
            "signed_rwr_alpha": float(f2[f2["method"] == "signed_rwr"]["param"].mode().iloc[0])}


def _batches(index_sets, n, signed_neg=None):
    for a in range(0, len(index_sets), BATCH):
        if signed_neg is None:
            yield DF.seed_matrix(n, index_sets[a:a + BATCH])
        else:
            yield DF.signed_seed_matrix(n, index_sets[a:a + BATCH], signed_neg[a:a + BATCH])


def diffusion_scores(ops, d, pos, neg, params, rng, B=B_PERM) -> pd.DataFrame:
    """Observed scores with degree-matched permutation z and empirical p for the three models."""
    n = len(d)
    bins = DF.degree_bins(d, 20)
    out = {}
    models = {"rwr": lambda F0: DF.rwr_sym(ops["Wt"], F0, params["rwr_alpha"]),
              "heat": lambda F0: DF.heat_kernel(ops["L"], F0, params["heat_t"])}
    null_sets = DF.matched_random_sets(rng, bins, pos, B)
    for name, fn in models.items():
        obs = fn(DF.seed_matrix(n, [pos]))[:, 0]
        ns = DF.null_statistics(fn, obs, _batches(null_sets, n))
        out.update({f"{name}_score": obs, f"{name}_z": ns["z"], f"{name}_p_emp": ns["p_emp"]})
    fn = lambda F0: DF.rwr_sym(ops["Wt"], F0, params["signed_rwr_alpha"])
    obs = fn(DF.signed_seed_matrix(n, [pos], [neg]))[:, 0]
    pp, pn = DF.permute_labels_within_bins(rng, bins, pos, neg, B)
    # label-permutation null: every draw has the same support (all AMC genes), so the null is
    # defined for genes outside that support only; AMC genes get NaN.
    ns = DF.null_statistics(fn, obs, _batches(pp, n, pn), exclude_seeded=True)
    out.update({"contrast_score": obs, "contrast_z": ns["z"], "contrast_p_emp": ns["p_emp"]})
    out["degree_bin"] = bins
    A = ops["W"]
    is_pos = np.zeros(n)
    is_pos[pos] = 1.0
    out["n_seed_neighbors"] = np.asarray((A != 0) @ is_pos).ravel().astype(int)
    return pd.DataFrame(out)


def atlas(nodes, sc: pd.DataFrame) -> pd.DataFrame:
    a = pd.concat([nodes[["hgnc_id", "symbol", "partition", "degree", "strength", "location"]], sc], axis=1)
    a["is_seed"] = a["partition"] == "amc_sc_intersection"
    cand = ~a["is_seed"]
    for m in ("rwr", "heat"):
        a[f"{m}_q_emp"] = np.nan
        a.loc[cand, f"{m}_q_emp"] = S.bh_fdr(a.loc[cand, f"{m}_p_emp"].to_numpy())
    nonA = ~a["partition"].isin(["amc_sc_intersection", "amc_only"])
    a["contrast_q_emp"] = np.nan
    a.loc[nonA, "contrast_q_emp"] = S.bh_fdr(a.loc[nonA, "contrast_p_emp"].to_numpy())
    a["rwr_rank_among_candidates"] = np.nan
    a.loc[cand, "rwr_rank_among_candidates"] = a.loc[cand, "rwr_z"].rank(ascending=False, method="min")
    return a


def chr5_dissection(nodes, ops, d, params, rng) -> dict:
    raw = json.loads((RAW / "latypova_2021_genes_raw.json").read_text())
    pat = raw["decipher_cnv_analysis"]["patients"][0]
    start, end = pat["start_position"], pat["end_position_inferred"]
    hg = H.load_hgnc()
    content, meta = CNV.interval_gene_content("5", start, end)
    ensg2hid = hg.dropna(subset=["ensembl_gene_id"]).drop_duplicates("ensembl_gene_id").set_index("ensembl_gene_id")["hgnc_id"]
    hid2node = pd.Series(np.arange(len(nodes)), index=nodes["hgnc_id"])
    content["hgnc_id"] = content["gene_id"].map(ensg2hid)
    content["node"] = content["hgnc_id"].map(hid2node)
    content["approved_symbol"] = content["hgnc_id"].map(hg.set_index("hgnc_id")["symbol"])
    pc = content[(content["biotype"] == "protein_coding") & content["node"].notna()].copy()
    pc["node"] = pc["node"].astype(int)
    locus = pc["node"].to_numpy()
    n = len(d)
    pos_all = np.where(nodes["partition"] == "amc_sc_intersection")[0]
    neg_all = np.where(nodes["partition"] == "amc_only")[0]
    pos = np.setdiff1d(pos_all, locus)
    neg = np.setdiff1d(neg_all, locus)
    removed = {"positive_seeds_removed": nodes.loc[np.intersect1d(pos_all, locus), "symbol"].tolist(),
               "negative_seeds_removed": nodes.loc[np.intersect1d(neg_all, locus), "symbol"].tolist()}
    llo = diffusion_scores(ops, d, pos, neg, params, rng)            # leave-locus-out
    full = diffusion_scores(ops, d, pos_all, neg_all, params, rng, B=B_PERM_CIRCULAR)   # seeds intact (circular)
    cons = COV.gnomad_constraint_v2().drop_duplicates("ensembl_gene_id")   # parsed from the cached gnomAD v2.1.1 file
    loeuf = nodes["ensembl_gene_id"].map(cons.set_index("ensembl_gene_id")["LOEUF"])
    comp = pd.DataFrame({
        "ns_rwr": CNV.normal_score(llo["rwr_z"], llo["rwr_z"]),
        "ns_contrast": CNV.normal_score(llo["contrast_z"], llo["contrast_z"]),
        "ns_dosage": CNV.normal_score(-loeuf, -loeuf),
        "ns_expression": CNV.normal_score(nodes["e_nms"], nodes["e_nms"])})
    comp["composite"] = comp.mean(axis=1, skipna=False)
    t = pc[["gene_id", "approved_symbol", "start", "end", "in_grch37_reading", "in_grch38_reading", "node"]].copy()
    t["partition"] = nodes.loc[t["node"], "partition"].to_numpy()
    for c in ("rwr_z", "rwr_p_emp", "contrast_z", "contrast_p_emp"):
        t[f"{c}_leave_locus_out"] = llo.loc[t["node"], c].to_numpy()
    t["rwr_z_seeds_intact_circular"] = full.loc[t["node"], "rwr_z"].to_numpy()
    t["LOEUF"] = loeuf.loc[t["node"]].to_numpy()
    t["e_nms"] = nodes.loc[t["node"], "e_nms"].to_numpy()
    for c in comp.columns:
        t[c] = comp.loc[t["node"], c].to_numpy()
    t["n_components"] = t[["ns_rwr", "ns_contrast", "ns_dosage", "ns_expression"]].notna().sum(axis=1)
    t["composite_rank"] = t["composite"].rank(ascending=False, method="min")
    for c in ("ns_rwr", "ns_contrast", "ns_dosage", "ns_expression"):
        t[c.replace("ns_", "rank_")] = t[c].rank(ascending=False, method="min")
    t = t.sort_values("composite_rank").reset_index(drop=True)

    # ---- multi-module coverage vs random windows (GRCh37 gene coordinates from gnomAD v2.1.1)
    t1 = pd.read_parquet(PROCESSED / "table1_categories.parquet").drop_duplicates("hgnc_id")
    t1 = t1[t1["listed_in_table1"]]
    t1["node"] = t1["hgnc_id"].map(hid2node)
    t1 = t1.dropna(subset=["node"])
    modules = {c: g["node"].astype(int).to_numpy() for c, g in t1.groupby("table1_category") if len(g) >= 5}
    seed_nodes = np.unique(np.concatenate(list(modules.values())))
    K = DF.rwr_sym(ops["Wt"], np.eye(n)[:, seed_nodes], params["rwr_alpha"])
    bins = DF.degree_bins(d, 20)
    members = {b: np.where(bins == b)[0] for b in np.unique(bins)}
    from . import EXTERNAL
    co = pd.read_csv(EXTERNAL / "gnomad/gnomad.v2.1.1.lof_metrics.by_gene.txt.bgz", sep="\t", compression="gzip",
                     usecols=["gene_id", "chromosome", "start_position", "end_position"], low_memory=False)
    co["chromosome"] = co["chromosome"].astype(str)
    co["node"] = co["gene_id"].map(ensg2hid).map(hid2node)
    co = co.dropna(subset=["node"]).rename(columns={"start_position": "start", "end_position": "end"})
    co["node"] = co["node"].astype(int)
    co = co[co["chromosome"].isin([str(i) for i in range(1, 23)] + ["X"])]
    chrom_len = co.groupby("chromosome")["end"].max().to_dict()
    obs_nodes = co[(co["chromosome"] == "5") & (co["end"] >= start) & (co["start"] <= end)]["node"].to_numpy()
    length = end - start

    def cov(gn):
        return CNV.coverage_stats(CNV.module_coverage(K, seed_nodes, modules, np.asarray(gn), bins, members))
    sym2node = dict(zip(nodes["symbol"], np.arange(n)))
    trio = [sym2node[s] for s in ("FBN2", "MEGF10", "PITX1")]
    pct_obs = CNV.module_coverage(K, seed_nodes, modules, obs_nodes, bins, members)
    pct_obs.index = nodes.loc[obs_nodes, "symbol"].to_numpy()
    sets = {"FBN2": [sym2node["FBN2"]], "MEGF10": [sym2node["MEGF10"]], "PITX1": [sym2node["PITX1"]],
            "FBN2+MEGF10+PITX1": trio, "whole_deletion": obs_nodes}
    obs = {k: cov(v) for k, v in sets.items()}
    wins = CNV.random_windows(rng, co, length, CNV.N_WINDOWS, chrom_len, exclude=("5", start, end))
    wst = pd.DataFrame([cov(w) for w in wins])
    o = obs["whole_deletion"]
    lo, hi = 0.75 * o["n_genes"], 1.25 * o["n_genes"]
    wm = wst[(wst["n_genes"] >= lo) & (wst["n_genes"] <= hi)]

    def pemp(col, ref):
        return float((1 + (ref[col] >= o[col]).sum()) / (len(ref) + 1))
    # trios of random genes drawn from the same deletion: is the highlighted trio special?
    rtr = pd.DataFrame([cov(rng.choice(obs_nodes, 3, replace=False)) for _ in range(1000)])
    ot = obs["FBN2+MEGF10+PITX1"]
    cover = {"modules": {k: int(len(v)) for k, v in modules.items()}, "hit_percentile": CNV.HIT_PCT,
             "observed": obs, "n_windows": int(len(wst)),
             "window_gene_count_median": float(wst["n_genes"].median()),
             "whole_deletion_p_emp_all_windows": {c: pemp(c, wst) for c in ("n_modules_reached", "sum_best_percentile")},
             "n_gene_count_matched_windows": int(len(wm)),
             "whole_deletion_p_emp_matched_windows": {c: pemp(c, wm) for c in ("n_modules_reached", "sum_best_percentile")} if len(wm) else None,
             "trio_vs_random_trios_from_same_deletion_p_emp": {
                 c: float((1 + (rtr[c] >= ot[c]).sum()) / (len(rtr) + 1)) for c in ("n_modules_reached", "sum_best_percentile")},
             "best_gene_per_module_in_deletion": {m: [str(pct_obs[m].idxmax()), float(pct_obs[m].max())]
                                                  for m in pct_obs.columns if pct_obs[m].notna().any()}}
    return {"table": t, "content": content, "meta": {**meta, **removed, "decipher_reported_gene_count": pat["total_genes_in_cnv"],
                                                    "n_protein_coding_scored": int(len(t))},
            "coverage": cover, "window_stats": wst, "module_percentiles": pct_obs}


def run(sensitivity: bool = False) -> dict:
    OUT.mkdir(parents=True, exist_ok=True)
    net = build_networks(sensitivity)
    (OUT / "network_summary.json").write_text(json.dumps(net, indent=2))
    cv = cross_validate(PRIMARY)
    f1 = cv["task1"]["folds"].assign(network=PRIMARY)
    f2 = cv["task2"]["folds"].assign(network=PRIMARY)
    f1.to_csv(OUT / "cv_task1_folds.csv", index=False)
    f2.to_csv(OUT / "cv_task2_folds.csv", index=False)
    cv["task1"]["genes"].to_parquet(OUT / "cv_task1_heldout_percentiles.parquet", index=False)
    cv["task2"]["held"].to_parquet(OUT / "cv_task2_heldout_scores.parquet", index=False)
    summ = pd.concat([V.summarize(f1), V.summarize(f2)]).assign(network=PRIMARY)
    sig = {"task1_paired_wilcoxon": cv["paired"],
           "task2": json.loads(cv["task2"]["significance"].to_json(orient="records"))}
    if sensitivity:
        for tag in ("notm040", "notm070_tissue"):
            c2 = cross_validate(tag, n_perm=1000, n_boot=300)
            summ = pd.concat([summ, V.summarize(c2["task1"]["folds"]).assign(network=tag),
                              V.summarize(c2["task2"]["folds"]).assign(network=tag)])
    summ.to_csv(OUT / "cv_summary.csv", index=False)
    (OUT / "cv_significance.json").write_text(json.dumps(sig, indent=2))
    params = modal_params(cv)
    nodes, ops, d = load_ops(PRIMARY)
    rng = np.random.default_rng(SEED)
    pos = np.where(nodes["partition"] == "amc_sc_intersection")[0]
    neg = np.where(nodes["partition"] == "amc_only")[0]
    at = atlas(nodes, diffusion_scores(ops, d, pos, neg, params, rng))
    at.to_parquet(OUT / "genome_wide_amc_sc_diffusion_ranks.parquet", index=False)
    c5 = chr5_dissection(nodes, ops, d, params, np.random.default_rng(SEED + 1))
    c5["table"].to_csv(OUT / "chr5_cnv_dissection.csv", index=False)
    c5["content"].to_csv(OUT / "chr5_interval_gene_content.csv", index=False)
    c5["window_stats"].to_csv(OUT / "chr5_random_window_coverage.csv", index=False)
    c5["module_percentiles"].to_csv(OUT / "chr5_module_proximity_percentiles.csv")
    (OUT / "chr5_summary.json").write_text(json.dumps({"interval": c5["meta"], "coverage": c5["coverage"]}, indent=2))
    # ---- pre-stated targets, reported as met / unmet
    s1 = summ[(summ["network"] == PRIMARY) & (summ["task"] == "A∩S vs background")].set_index("method")
    best = max(s1.loc["rwr", "auroc_mean"], s1.loc["heat", "auroc_mean"])
    pw = {(p["a"], p["b"]): p for p in cv["paired"]}
    t = c5["table"]
    fb = t[t["approved_symbol"] == "FBN2"].iloc[0]
    cut = int(np.floor(TARGETS["fbn2_top_fraction"] * len(t)))
    t38 = t[t["in_grch38_reading"]]
    fb38 = int(t38["composite"].rank(ascending=False, method="min")[t38["approved_symbol"] == "FBN2"].iloc[0])
    s2 = pd.DataFrame(sig["task2"]).set_index("method")
    targets = {
        "task1_auroc>=0.78": {"observed": float(best), "met": bool(best >= TARGETS["task1_auroc_min"])},
        "task1_lift_over_degree_p<0.01": {"observed_p": pw[("rwr", "degree")]["p_one_sided"],
                                          "met": bool(pw[("rwr", "degree")]["p_one_sided"] < TARGETS["lift_p"])},
        "task2_signed_vs_chance_p<0.01": {"observed_p": float(s2.loc["signed_rwr", "p_perm_vs_chance"]),
                                          "met": bool(s2.loc["signed_rwr", "p_perm_vs_chance"] < TARGETS["lift_p"])},
        "fbn2_in_top_5pct_of_scored_chr5_genes_leave_locus_out": {
            "observed_rank": int(fb["composite_rank"]), "n_scored": int(len(t)), "rank_cutoff": cut,
            "met": bool(fb["composite_rank"] <= cut),
            "note": "primary = GRCh37-reading superset of genes (fixed before scoring)",
            "secondary_grch38_reading": {"observed_rank": fb38, "n_scored": int(len(t38)),
                                         "rank_cutoff": int(np.floor(TARGETS["fbn2_top_fraction"] * len(t38))),
                                         "met": bool(fb38 <= int(np.floor(TARGETS["fbn2_top_fraction"] * len(t38))))}},
        "decipher_gene_count_133_reproduced": {"observed": c5["meta"], "met": False},
    }
    (OUT / "m1_targets.json").write_text(json.dumps(targets, indent=2, default=str))
    (OUT / "m1_params.json").write_text(json.dumps({**params, "B_perm": B_PERM, "primary_network": PRIMARY,
                                                     "seed": SEED}, indent=2))
    return {"network": net, "cv_summary": summ, "significance": sig, "params": params, "atlas": at,
            "chr5": c5, "targets": targets}


if __name__ == "__main__":
    r = run()
    print(json.dumps(r["targets"], indent=2, default=str))
