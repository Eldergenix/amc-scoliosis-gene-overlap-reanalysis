"""M18 part 1: inventory of null / unmet results of M0-M13, built by code from the stored result files.

Every row names its source file and a locator (row key or JSON path). Inclusion rules I1-I4 and the estimate classes
E1-E6 are fixed in CHANGELOG_m18.md section 1. No model is fitted here except where a stored comparison is recomputed
from its stored inputs (rule b), which is then checked against the stored p-value.
"""
from __future__ import annotations

import json
import math
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from . import PROCESSED, RESULTS
from . import REPO_ROOT as ROOT
from . import bounds as B

STEPS = [f"m{k}" for k in range(0, 14)]
ALPHA = 0.05
COLUMNS = ["null_id", "step", "tier", "inclusion_rule", "analysis", "description", "source_file", "source_locator",
           "p_column", "estimate_class", "effect_type", "estimate", "se", "se_provenance", "n", "sided",
           "p_reported", "q_reported", "null_basis", "outcome_reported", "covariate_adjusted",
           "r2_skeletal_lineage_row", "k1", "n1", "k0", "n0", "chi2", "df", "reference_value", "note"]
P_LIKE = re.compile(r"^(p|q)$|^(p|q)_|_p$|_p_|_q$|_q_|p_emp|q_emp|p_plrt|p_value")
# p-like columns that are not test results of the project (with the reason shown in the coverage table)
NOT_A_TEST = {
    "lead_p": "GWAS variant p-value (input data)", "gws_locus_lead_p": "GWAS variant p-value (input data)",
    "rE2G_min_p_linked_variant": "GWAS variant p-value (input data)",
    "suggestive_rE2G_min_p_linked_variant": "GWAS variant p-value (input data)",
    "best_p_within_500kb": "GWAS variant p-value (input data)", "min_p": "GWAS gene-level input statistic",
    "neglog10_min_p": "GWAS gene-level input statistic",
    "min_k_intersection_for_p_lt_0.05_or_gt_1": "design constant of the power table",
    "p_sep_3d_holm": "multiplicity-adjusted copy of p_sep_3d", "p_sep_3d_bh": "multiplicity-adjusted copy of p_sep_3d",
    "p_parametric_bootstrap_post_hoc": "calibration check of the M8 omnibus p-value",
    "q_bh_within_scan": "used as q of the scan rows", "scan_min_q": "summary of a scan whose members are rows", "q_naive": "used as q", "q_adj": "used as q",
}
# one row per gene, p = empirical significance of a gene score: represented by ONE aggregate row per p column
AGGREGATE = {
    "results/m1/genome_wide_amc_sc_diffusion_ranks.parquet":
        "genome-wide per-gene diffusion scores (16,908 genes): per-gene values are not bounded individually",
}
SKIP_FILES = {  # null draws, coordinates, inputs: no test result of their own
    "results/m2/ph_background_null_draws.parquet", "results/m2/ph_contrast_null_draws.parquet",
    "results/m11/bridging_null_draws.parquet", "results/m1/chr5_random_window_coverage.csv",
}


def _f(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return math.nan
    return v


def mk(step, tier, rule, analysis, description, source_file, locator, **kw) -> dict:
    r = {c: None for c in COLUMNS}
    r.update(step=step.upper(), tier=tier, inclusion_rule=rule, analysis=str(analysis), description=str(description),
             source_file=source_file, source_locator=str(locator), estimate=math.nan, se=math.nan, n=math.nan,
             sided=2, p_reported=math.nan, q_reported=math.nan, covariate_adjusted=None,
             r2_skeletal_lineage_row=False, k1=math.nan, n1=math.nan, k0=math.nan, n0=math.nan, chi2=math.nan,
             df=math.nan, reference_value=math.nan, note="", se_provenance="", p_column="", null_basis="",
             outcome_reported="", estimate_class="", effect_type="")
    r.update(kw)
    return r


def is_null(p, q=math.nan) -> tuple[bool, str]:
    """Inclusion rule I3: q >= 0.05 where the source corrected the family, else p >= 0.05."""
    p, q = _f(p), _f(q)
    if np.isfinite(q):
        return (q >= ALPHA, "q >= 0.05 (family corrected in the source)")
    if np.isfinite(p):
        return (p >= ALPHA, "p >= 0.05")
    return (False, "")


def _read(rel: str) -> pd.DataFrame:
    p = ROOT / rel
    return pd.read_parquet(p) if rel.endswith(".parquet") else pd.read_csv(p)


def _json(rel: str):
    return json.loads((ROOT / rel).read_text())


def _log_or_rows(d, rel, step, tier, analysis_f, desc_f, loc_f, or_c, lo_c, hi_c, p_c, n_c, etype_f, q_c=None,
                 adj=None, est_log_c=None, se_c=None, rule="I3", extra=None, assess_c=None):
    """Rows for odds-ratio contrasts stored as OR + 95% interval (SE rule c) or as log OR + SE (rule a)."""
    out = []
    for i, r in d.iterrows():
        p, q = _f(r[p_c]), (_f(r[q_c]) if q_c else math.nan)
        ok, basis = is_null(p, q)
        assessable = True if assess_c is None else bool(r[assess_c])
        if not ok and assessable:
            continue
        if est_log_c is not None:
            est, se, prov = _f(r[est_log_c]), _f(r[se_c]), "a: stored SE"
        else:
            o, lo, hi = _f(r[or_c]), _f(r[lo_c]), _f(r[hi_c])
            est = math.log(o) if o > 0 else math.nan
            se = B.se_from_ci(math.log(lo), math.log(hi)) if (lo > 0 and np.isfinite(hi)) else math.nan
            prov = "c: from stored 95% interval"
        row = mk(step, tier(r) if callable(tier) else tier, rule, analysis_f(r), desc_f(r), rel, loc_f(i, r),
                 p_column=p_c, estimate_class="E1", effect_type=etype_f(r), estimate=est, se=se, se_provenance=prov,
                 n=_f(r[n_c]) if isinstance(n_c, str) else n_c, p_reported=p, q_reported=q,
                 null_basis=basis if ok else "source: not assessable", covariate_adjusted=adj(r) if callable(adj) else adj,
                 outcome_reported="not significant" if assessable else "not assessable (source)")
        if extra:
            row.update(extra(r))
        out.append(row)
    return out


# ------------------------------------------------------------------------------------------------ M0
def m0_rows() -> list[dict]:
    out = []
    n0 = _json("results/m0/m0_summary.json")["n_contrast_complete_cases"]
    rel = "results/m0/contrast_covariate_model.csv"
    d = _read(rel)
    d = d[d["term"] != "const"]
    out += _log_or_rows(d, rel, "m0", "secondary", lambda r: "covariate model", lambda r: f"M0 covariate {r['term']} vs intersection membership (per SD)",
                        lambda i, r: f"term={r['term']}", None, None, None, "p_plrt", n0, lambda r: "or_per_sd",
                        adj=True, est_log_c="beta", se_c="se")
    for rel, tier, key, name in (("results/m0/contrast_prespecified_categories.csv", "secondary", "table1_category", "table1_category"),
                                 ("results/m0/contrast_go_scan.csv", "scan", "go_id", "go_name")):
        d = _read(rel)
        for v, adj in (("naive", False), ("adj", True)):
            out += _log_or_rows(d, rel, "m0", tier, lambda r: f"category contrast ({v})",
                                lambda r: f"{r[name]}: intersection vs AMC-only, {'covariate-adjusted' if adj else 'unadjusted'}",
                                lambda i, r: f"{key}={r[key]}", None, None, None, f"p_{v}", "n_genes",
                                lambda r: "or_binary", q_c=f"q_{v}", adj=adj, est_log_c=f"log_or_{v}", se_c=f"se_{v}")
    rel = "results/m0/contrast_prespecified_sensitivity.csv"
    d = _read(rel)
    d = d[d["analysis"] != "primary"]
    out += _log_or_rows(d, rel, "m0", "secondary", lambda r: f"category contrast, sensitivity {r['analysis']}",
                        lambda r: f"{r['table1_category']}: intersection vs AMC-only, adjusted ({r['analysis']})",
                        lambda i, r: f"analysis={r['analysis']};table1_category={r['table1_category']}",
                        "or_adj", "or_adj_ci_low", "or_adj_ci_high", "p_adj", "n_genes", lambda r: "or_binary",
                        q_c="q_adj", adj=True)
    rel = "results/m0/capture_recapture.json"
    out.append(mk("m0", "target", "I1", "three-source capture-recapture", "three-source log-linear model of the curation funnel",
                  rel, "three_source_model", estimate_class="E5", effect_type="criterion",
                  outcome_reported="not assessed", null_basis="analysis not run",
                  note=str(_json(rel)["three_source_model"])[:200]))
    return out


# ------------------------------------------------------------------------------------------------ M1
def m1_rows() -> list[dict]:
    out = []
    t = _json("results/m1/m1_targets.json")
    u = _read("results/m1/cv_task1_heldout_percentiles.parquet")
    g = u[u["method"] == "heat"].groupby("node")["u"].mean()
    auc, se = float(g.mean()), float(g.std(ddof=1) / math.sqrt(len(g)))
    out.append(mk("m1", "target", "I1", "task 1 AUROC target", "AUROC of held-out intersection genes vs background (heat kernel) against the target 0.78",
                  "results/m1/m1_targets.json", "task1_auroc>=0.78", estimate_class="E4", effect_type="auroc_diff",
                  estimate=auc - 0.78, se=se, se_provenance="b: recomputed from results/m1/cv_task1_heldout_percentiles.parquet (per-gene mean over repeats, SD/sqrt(n))",
                  n=len(g), sided=1, reference_value=0.78, outcome_reported="unmet", null_basis="target unmet",
                  note=f"AUROC from per-gene held-out percentiles {auc:.6f}; stored fold mean {t['task1_auroc>=0.78']['observed']:.6f}; estimate = AUROC - 0.78"))
    f = t["fbn2_in_top_5pct_of_scored_chr5_genes_leave_locus_out"]
    out.append(mk("m1", "target", "I1", "FBN2 rank target", "FBN2 in the top 5% of scored chr5 genes (leave-locus-out composite)",
                  "results/m1/m1_targets.json", "fbn2_in_top_5pct_of_scored_chr5_genes_leave_locus_out", estimate_class="E5",
                  effect_type="criterion", n=f["n_scored"], outcome_reported="unmet", null_basis="target unmet",
                  note=f"rank {f['observed_rank']} of {f['n_scored']} (cut-off {f['rank_cutoff']}); a rank of one gene has no sampling model"))
    dq = t["decipher_gene_count_133_reproduced"]["observed"]
    out.append(mk("m1", "target", "I1", "DECIPHER gene count", "DECIPHER count of 133 genes in the chr5 deletion reproduced",
                  "results/m1/m1_targets.json", "decipher_gene_count_133_reproduced", estimate_class="E5", effect_type="criterion",
                  outcome_reported="unmet", null_basis="target unmet",
                  note=f"{dq['n_genes_grch38_reading']} (GRCh38 reading) or {dq['n_genes_grch37_reading']} (GRCh37 reading) Ensembl genes; a count, not an estimate"))
    out.append(mk("m1", "secondary", "I4", "sensitivity cross-validation", "cross-validation on the unweighted and the 0.70-threshold networks",
                  "README.md", "section 'Not done, and why'", estimate_class="E5", effect_type="criterion",
                  outcome_reported="not assessed", null_basis="analysis not run (platform hold)"))
    rel = "results/m1/cv_significance.json"
    for k, e in enumerate(_json(rel)["task2"]):
        m = e["method"]
        p = _f(e["p_perm_vs_chance"])
        if p >= ALPHA:
            est = e["mean_fold_auroc_repeat0"] - 0.5
            out.append(mk("m1", "secondary", "I3", "task 2 AUROC vs chance", f"{m}: AUROC intersection vs AMC-only against chance (permutation)",
                          rel, f"task2[{k}].p_perm_vs_chance", p_column="p_perm_vs_chance", estimate_class="E4",
                          effect_type="auroc_diff", estimate=est, se=B.se_from_p(est, p, 1), se_provenance="e: from estimate and stored p-value",
                          sided=1, p_reported=p, null_basis="p >= 0.05", outcome_reported="not significant", reference_value=0.5))
        lo, hi = e["diff_vs_degree_ci95"]
        if m != "degree" and lo <= 0 <= hi:
            out.append(mk("m1", "secondary", "I3", "task 2 AUROC vs degree", f"{m}: AUROC difference to the degree baseline",
                          rel, f"task2[{k}].diff_vs_degree_ci95", estimate_class="E4", effect_type="auroc_diff",
                          estimate=e["diff_vs_degree"], se=B.se_from_ci(lo, hi), se_provenance="c: from stored 95% interval",
                          sided=2, null_basis="stored 95% interval includes 0", outcome_reported="not significant"))
    rel = "results/m1/chr5_cnv_dissection.csv"
    d = _read(rel)
    named = {"FBN2", "MEGF10", "PITX1"}
    for zc, pc, lab in (("rwr_z_leave_locus_out", "rwr_p_emp_leave_locus_out", "RWR proximity"),
                        ("contrast_z_leave_locus_out", "contrast_p_emp_leave_locus_out", "signed contrast")):
        for i, r in d.iterrows():
            p = _f(r[pc])
            if np.isfinite(p) and p >= ALPHA:
                out.append(mk("m1", "secondary" if r["approved_symbol"] in named else "scan", "I3", f"chr5 leave-locus-out {lab}",
                              f"{r['approved_symbol']}: {lab} to the remaining seeds, z against the degree-matched null",
                              rel, f"gene_id={r['gene_id']}", p_column=pc, estimate_class="E6", effect_type="zscore",
                              estimate=_f(r[zc]), se=1.0, se_provenance="d: z-score against the stored matched null (SE 1 by construction)",
                              sided=1, p_reported=p, null_basis="p >= 0.05", outcome_reported="not significant"))
    rel = "results/m1/chr5_summary.json"
    cov = _json(rel)["coverage"]
    win = _read("results/m1/chr5_random_window_coverage.csv")
    for key, sub in (("whole_deletion_p_emp_all_windows", win),
                     ("whole_deletion_p_emp_matched_windows", None), ("trio_vs_random_trios_from_same_deletion_p_emp", None)):
        for stat, p in cov[key].items():
            if _f(p) < ALPHA:
                continue
            row = mk("m1", "secondary", "I3", "chr5 module coverage", f"{key}: {stat}", rel, f"coverage.{key}.{stat}",
                     p_column=key, sided=1, p_reported=_f(p), null_basis="p >= 0.05", outcome_reported="not significant")
            if sub is not None:
                obs = cov["observed"]["whole_deletion"][stat]
                mu, sd = float(sub[stat].mean()), float(sub[stat].std(ddof=1))
                row.update(estimate_class="E6", effect_type="zscore", estimate=(obs - mu) / sd, se=1.0, n=len(sub),
                           se_provenance="d: SD of the stored random-window null (results/m1/chr5_random_window_coverage.csv)")
            else:
                row.update(estimate_class="E5", effect_type="p_only", note="permutation p-value only; null draws not stored")
            out.append(row)
    return out


def _perm_obj_row(o: dict, step, tier, rule, analysis, desc, rel, loc, p_key="p_upper", sided=1, effect_type="zscore",
                  reference=math.nan, scale=1.0, **kw):
    """Row for a stored permutation-null object {observed, null_mean, null_sd, p_*} (estimate class E6)."""
    p = _f(o.get(p_key))
    sd = _f(o.get("null_sd"))
    obs = _f(o.get("observed", o.get("statistic")))
    eff = _f(o["effect"]) if "effect" in o and "difference" not in o else obs - _f(o.get("null_mean", 0.0))
    if "difference" in o:
        eff = _f(o["difference"]) - _f(o.get("null_mean", 0.0))
    row = mk(step, tier, rule, analysis, desc, rel, loc, p_column=p_key, sided=sided, p_reported=p,
             null_basis="p >= 0.05", outcome_reported="not significant", n=_f(o.get("n", o.get("B", math.nan))), **kw)
    if not (np.isfinite(sd) and sd > 0):
        row.update(estimate_class="E5", effect_type="p_only", note="degenerate null (SD 0 or missing): no bound")
    elif effect_type == "zscore":
        row.update(estimate_class="E6", effect_type="zscore", estimate=eff / sd, se=1.0,
                   se_provenance="d: z-score against the stored permutation null (SE 1 by construction)")
    else:
        row.update(estimate_class="E6", effect_type=effect_type, estimate=eff / scale, se=sd / scale,
                   reference_value=reference, se_provenance="d: SD of the stored permutation null")
    return row


# ------------------------------------------------------------------------------------------------ M2
def m2_rows() -> list[dict]:
    out = []
    rel = "results/m2/persistent_homology_summary.json"
    j = _json(rel)
    tgt = j["target"]
    for cname, c in j["configurations"].items():
        sets = c["sets"]
        for stat, o in c["contrast"].items():
            if not (_f(o.get("p_upper")) >= ALPHA):
                continue
            is_target = cname == tgt["configuration"] and stat == tgt["statistic"]
            kw = {}
            if stat.endswith("h1_total_persistence"):       # relative scale fixed in the design (section 1.5)
                ref = float(np.mean([sets[s]["observed"]["h1_total_persistence"] for s in ("amc_sc_intersection", "amc_only")]))
                kw = dict(effect_type="relative", reference=ref, scale=ref)
            row = _perm_obj_row(o, "m2", "target" if is_target else "secondary", "I1" if is_target else "I3",
                                f"persistent homology contrast ({cname})", f"{stat}: intersection minus AMC-only, label permutation",
                                rel, f"configurations.{cname}.contrast.{stat}", **kw)
            if is_target:
                row.update(outcome_reported="unmet", null_basis="target unmet")
            if _f(o.get("p_lower")) < ALPHA:
                row["note"] = (row["note"] + " nominal in the opposite direction (p_lower %.4g)" % o["p_lower"]).strip()
            out.append(row)
        for sname, s in sets.items():
            for stat, o in s.get("background_null", {}).items():
                if not (_f(o.get("p_upper")) >= ALPHA):
                    continue
                row = _perm_obj_row(o, "m2", "secondary", "I3", f"persistent homology vs degree-matched random sets ({cname})",
                                    f"{sname}: {stat} against degree-matched random gene sets", rel,
                                    f"configurations.{cname}.sets.{sname}.background_null.{stat}")
                if _f(o.get("p_lower")) < ALPHA:
                    row["note"] = (row["note"] + " nominal in the opposite direction (p_lower %.4g)" % o["p_lower"]).strip()
                out.append(row)
    return out


# ------------------------------------------------------------------------------------------------ M3
def m3_rows() -> list[dict]:
    out = []
    rel = "results/m3/ais_gwas_enrichment.json"
    j = _json(rel)
    targets = {("GCST008789", "comparisons", "intersection_vs_amc_only", "mean_chi2"),
               ("GCST008789", "comparisons", "top200_candidates_vs_background", "mean_chi2")}
    for study, s in j["studies"].items():
        for block in ("comparisons", "comparisons_excluding_genome_wide_significant_loci"):
            for comp, stats_ in s.get(block, {}).items():
                for stat, o in stats_.items():
                    if not isinstance(o, dict):
                        continue
                    loc = f"studies.{study}.{block}.{comp}.{stat}"
                    base = f"AIS GWAS {study}: {comp}, {stat}" + (" (excluding genome-wide significant loci)" if block != "comparisons" else "")
                    if o.get("status", "assessed") != "assessed":
                        out.append(mk("m3", "secondary", "I3", "AIS gene-set association", base, rel, loc, estimate_class="E5",
                                      effect_type="criterion", outcome_reported=str(o.get("status")), null_basis="source: not assessed"))
                        continue
                    n1, n0 = int(o["n_set"]), int(o["n_ref"])
                    is_t = (study, block, comp, stat) in targets
                    p = _f(o.get("regression_p_one_sided"))
                    if p >= ALPHA:
                        out.append(mk("m3", "target" if is_t else "secondary", "I1" if is_t else "I3", "AIS gene-set association (regression)",
                                      base + ": OLS of the inverse-normal gene score on set membership", rel, loc + ".regression_p_one_sided",
                                      p_column="regression_p_one_sided", estimate_class="E1", effect_type="smd",
                                      estimate=_f(o["regression_beta"]), se=_f(o["regression_se"]), se_provenance="a: stored SE",
                                      n=n1 + n0, sided=1, p_reported=p, null_basis="target unmet" if is_t else "p >= 0.05",
                                      outcome_reported="unmet" if is_t else "not significant", note=f"n_set {n1}, n_ref {n0}"))
                    p = _f(o.get("mannwhitney_p_one_sided"))
                    if p >= ALPHA:
                        out.append(mk("m3", "secondary", "I3", "AIS gene-set association (Mann-Whitney)", base + ": AUROC of the gene score, set vs reference",
                                      rel, loc + ".mannwhitney_p_one_sided", p_column="mannwhitney_p_one_sided", estimate_class="E4",
                                      effect_type="auroc_diff", estimate=_f(o["auc"]) - 0.5, se=B.mannwhitney_null_se(n1, n0),
                                      se_provenance="f: analytic null SD of the Mann-Whitney statistic (deviation D1)", n=n1 + n0,
                                      sided=1, p_reported=p, null_basis="p >= 0.05", outcome_reported="not significant", reference_value=0.5))
                    p = _f(o.get("perm_p_one_sided"))
                    if p >= ALPHA:
                        est = _f(o["perm_diff_mean_int"])
                        out.append(mk("m3", "secondary", "I3", "AIS gene-set association (stratified permutation)",
                                      base + ": difference in mean inverse-normal score, permutation within SNP-count quintiles",
                                      rel, loc + ".perm_p_one_sided", p_column="perm_p_one_sided", estimate_class="E1", effect_type="smd",
                                      estimate=est, se=B.se_from_p(est, p, 1), se_provenance="e: from estimate and stored p-value",
                                      n=n1 + n0, sided=1, p_reported=p, null_basis="p >= 0.05", outcome_reported="not significant"))
    for key in ("heritability_enrichment", "polygenic_convergence_ld_aware"):
        out.append(mk("m3", "target" if key == "heritability_enrichment" else "secondary", "I1" if key == "heritability_enrichment" else "I4",
                      key.replace("_", " "), "stratified LD-score regression / LD-aware convergence", rel, key, estimate_class="E5",
                      effect_type="criterion", outcome_reported="not assessed", null_basis="analysis not run",
                      note=str(j[key].get("reason", ""))[:200]))
    for rel, tier, rule in (("results/m3/spatial_clustering.csv", "target", "I1"),
                            ("results/m3/exploratory_disease_entity_separation.csv", "secondary", "I3")):
        d = _read(rel)
        for i, r in d.iterrows():
            ana = r["analysis"]
            who = f"{r['gene']}" + (f": {r['entity_a_name']} vs {r['entity_b_name']}" if "entity_a_name" in d.columns else "")
            loc = f"analysis={ana};gene={r['gene']}" + (f";entity_a={r['entity_a']};entity_b={r['entity_b']}" if "entity_a" in d.columns else "")
            if str(r["status"]) != "assessed" and not np.isfinite(_f(r["p_sep_3d_resid"])):
                out.append(mk("m3", tier, rule, f"allele-class spatial separation ({ana})", who, rel, loc, estimate_class="E5",
                              effect_type="criterion", outcome_reported=str(r["status"]), null_basis="source: not assessable",
                              note="no second allele class under disease-level annotation" if tier == "target" else ""))
                continue
            for stat, etype in (("sep_3d_resid", "angstrom"), ("sep_3d", "angstrom"), ("nn_3d", "angstrom"),
                                ("sep_seq", "zscore"), ("nn_seq", "zscore")):
                p = _f(r[f"p_{stat}"])
                if not (p >= ALPHA):
                    continue
                o = {"observed": r[f"T_{stat}"], "null_mean": r[f"null_mean_{stat}"], "null_sd": r[f"null_sd_{stat}"], f"p_{stat}": p}
                row = _perm_obj_row(o, "m3", "secondary", "I3", f"allele-class spatial separation ({ana})", f"{who}: T_{stat}",
                                    rel, loc, p_key=f"p_{stat}", effect_type=etype)
                row["n"] = _f(r.get("n_positions_a", math.nan)) + _f(r.get("n_positions_b", math.nan))
                out.append(row)
            p = _f(r["p_domain_chi2"])
            if p >= ALPHA:
                out.append(mk("m3", "secondary", "I3", f"allele-class spatial separation ({ana})", f"{who}: domain-class chi-square",
                              rel, loc, p_column="p_domain_chi2", estimate_class="E5", effect_type="p_only", p_reported=p,
                              null_basis="p >= 0.05", outcome_reported="not significant", note="permutation chi-square; no effect estimate stored"))
    return out


# ------------------------------------------------------------------------------------------------ M4, M5
def m4_m5_rows() -> list[dict]:
    out = []
    ps = _json("results/m4/phase_summary.json")
    out.append(mk("m4", "target", "I1", "double-curve regime", "a double-curve regime without vertebral fusion exists in the parameter sweep",
                  "results/m4/phase_summary.json", "regime_counts", estimate_class="E5", effect_type="criterion",
                  outcome_reported="unmet", null_basis="target unmet (manuscript Section 4)",
                  note="model property on a fixed parameter grid (regime counts: %s); not a statistical estimate" % json.dumps(ps.get("regime_counts"))[:160]))
    t = _json("results/m5/m5_targets.json")["myosin_inhibitor_positive_MYH3_GoF"]
    out.append(mk("m5", "target", "I1", "myosin inhibitor for MYH3 gain", "myosin inhibitor scored positively for MYH3 gain of function",
                  "results/m5/m5_targets.json", "myosin_inhibitor_positive_MYH3_GoF", estimate_class="E5", effect_type="criterion",
                  outcome_reported="unmet", null_basis="target unmet",
                  note="reversal score undefined: " + str(t["observed"]["note"]) + "; a structural property of the graph, not a statistical estimate"))
    return out


# ------------------------------------------------------------------------------------------------ M7
def m7_rows() -> list[dict]:
    out = []
    rel = "results/m7/m7_models.csv"
    d = _read(rel)
    for i, r in d.iterrows():
        p = _f(r["p_plrt"])
        if not (p >= ALPHA):
            continue
        adj = isinstance(r["covariates"], str)
        primary = r["role"] == "primary" and adj
        tier = "primary" if primary else ("secondary" if r["role"] != "exploratory_post_hoc" else "secondary")
        loc = f"row={i};analysis={r['analysis']};term={r['term']};covariates={'adjusted' if adj else 'none'}"
        desc = f"{r['label']}: {r['term']} ({'adjusted' if adj else 'unadjusted'})"
        common = dict(p_column="p_plrt", n=_f(r["n"]), p_reported=p, covariate_adjusted=adj,
                      null_basis="primary test not supported" if primary else "p >= 0.05",
                      outcome_reported="not supported" if primary else "not significant",
                      note="exploratory, post hoc in the source" if r["role"] == "exploratory_post_hoc" else "")
        if _f(r["df"]) > 1:
            out.append(mk("m7", tier, "I3", f"M7 {r['analysis']}", desc, rel, loc, estimate_class="E3", effect_type="omnibus_f2",
                          chi2=_f(r["lr"]), df=_f(r["df"]), **common))
        else:
            out.append(mk("m7", tier, "I2" if primary else "I3", f"M7 {r['analysis']}", desc, rel, loc, estimate_class="E1",
                          effect_type="or_binary" if bool(r["term_is_binary"]) else "or_per_sd", estimate=_f(r["beta"]),
                          se=_f(r["se_wald"]), se_provenance="a: stored SE", **common))
    return out


# ------------------------------------------------------------------------------------------------ M8
R2_ENTRIES = ("chondrocyte", "osteoblast")


def m8_rows() -> list[dict]:
    out = []
    rel = "results/m8/omnibus_tests.csv"
    d = _read(rel)
    for i, r in d.iterrows():
        p = _f(r["p"])
        if p >= ALPHA or not bool(r["assessable"]):
            out.append(mk("m8", "secondary", "I3", "M8 omnibus", f"{r['analysis']} ({'adjusted' if r['covariate_adjusted'] else 'unadjusted'})",
                          rel, f"row={i}", p_column="p", estimate_class="E3", effect_type="omnibus_f2", chi2=_f(r["chi2"]), df=_f(r["df"]),
                          n=_f(r["n"]), p_reported=p, covariate_adjusted=bool(r["covariate_adjusted"]), null_basis="p >= 0.05",
                          outcome_reported="not significant",
                          r2_skeletal_lineage_row=any(e in str(r["panel_entries"]) for e in R2_ENTRIES),
                          note="omnibus over panel entries: " + str(r["panel_entries"])))
    rel = "results/m8/panel_coefficients.csv"
    d = _read(rel)
    out += _log_or_rows(d, rel, "m8", "secondary", lambda r: f"M8 panel coefficient ({r['model']})",
                        lambda r: f"{r['panel_entry']} specificity z, {r['analysis']} ({r['atlas']}; {'adjusted' if r['covariate_adjusted'] else 'unadjusted'})",
                        lambda i, r: f"row={i}", None, None, None, "p_plrt_uncorrected", "n", lambda r: "or_per_sd",
                        adj=lambda r: bool(r["covariate_adjusted"]), est_log_c="log_or_per_z", se_c="se",
                        extra=lambda r: {"r2_skeletal_lineage_row": r["panel_entry"] in R2_ENTRIES})
    for rel in ("results/m8/window_tests.csv", "results/m8/fetal_restricted_tests.csv"):
        d = _read(rel)
        for i, r in d.iterrows():
            p = _f(r["p_uncorrected"])
            if not (p >= ALPHA):
                continue
            common = dict(p_column="p_uncorrected", n=_f(r["n"]), p_reported=p, covariate_adjusted=bool(r["covariate_adjusted"]),
                          null_basis="p >= 0.05", outcome_reported="not significant")
            desc = f"{r['test']} ({'adjusted' if r['covariate_adjusted'] else 'unadjusted'})"
            if _f(r["df"]) > 1:
                out.append(mk("m8", "secondary", "I3", "M8 developmental window", desc, rel, f"row={i}", estimate_class="E3",
                              effect_type="omnibus_f2", chi2=_f(r["statistic"]), df=_f(r["df"]), **common))
            else:
                lo, hi = _f(r["or_ci_low"]), _f(r["or_ci_high"])
                out.append(mk("m8", "secondary", "I3", "M8 developmental window", desc, rel, f"row={i}", estimate_class="E1",
                              effect_type="or_per_sd" if "per SD" in str(r["test"]) else "or_binary", estimate=math.log(_f(r["or"])),
                              se=B.se_from_ci(math.log(lo), math.log(hi)), se_provenance="c: from stored 95% interval", **common))
    pt = _json("results/m8/m8_primary_test.json")
    for e in pt["panel_entries_not_assessed"]:
        out.append(mk("m8", "primary", "I2", "M8 panel entry not assessed", f"{e}: cell-type specificity vs intersection membership",
                      "results/m8/m8_primary_test.json", "panel_entries_not_assessed", estimate_class="E5", effect_type="criterion",
                      outcome_reported="not assessed", null_basis="source: not assessed",
                      note="no matching cell-type label in a retrievable fetal aggregate"))
    pc = _json("results/m8/positive_control_chrng.json")
    if not pc["CHRNG_to_CHRNE_recovered_as_replacement_pair"]:
        out.append(mk("m8", "secondary", "I4", "M8 positive control", "CHRNG to CHRNE recovered as a paralogue replacement pair",
                      "results/m8/positive_control_chrng.json", "CHRNG_to_CHRNE_recovered_as_replacement_pair", estimate_class="E5",
                      effect_type="criterion", outcome_reported="unmet", null_basis="positive control failed",
                      note="a yes/no criterion on one gene pair; no sampling model"))
    return out


# ------------------------------------------------------------------------------------------------ M9
def m9_rows() -> list[dict]:
    out = []
    rel = "results/m9/m9_primary_test.json"
    pt = _json(rel)
    lo, hi = pt["ci95"]
    out.append(mk("m9", "primary", "I2", "M9 primary", "AMC genes among genes linked to AIS-variant regulatory elements (adjusted Firth odds ratio)",
                  rel, "*", p_column="p_value", estimate_class="E1", effect_type="or_binary", estimate=math.log(pt["effect"]),
                  se=B.se_from_ci(math.log(lo), math.log(hi)), se_provenance="c: from stored 95% interval (Wald interval of the Firth fit)",
                  n=pt["n_total"], sided=2, p_reported=pt["p_value"], covariate_adjusted=True, null_basis="primary test not supported",
                  outcome_reported="not supported", note="1 of 40 linked genes is an AMC gene; not LD-aware"))
    rel = "results/m9/secondary_tests.csv"
    d = _read(rel)
    for v, adj in (("unadj", False), ("adj", True)):
        dd = d if v == "unadj" else d[d["analysis"] != "primary"]
        out += _log_or_rows(dd, rel, "m9", "secondary", lambda r: f"M9 {r['analysis']} ({r['study']})",
                            lambda r: f"{r['description']} ({'adjusted' if adj else 'unadjusted'})",
                            lambda i, r: f"row={i};analysis={r['analysis']};study={r['study']}", f"or_{v}", f"or_{v}_ci_low",
                            f"or_{v}_ci_high", f"p_{v}", "n_total", lambda r: "or_binary", adj=adj, assess_c="assessable")
    rel = "results/m9/s1_intersection_vs_amc_only.csv"
    g = _read("results/m9/gene_level_table.parquet")
    g = g[g["amc"] == 1]
    n_int, n_only = int((g["partition"] == "amc_sc_intersection").sum()), int((g["partition"] == "amc_only").sum())
    for i, r in _read(rel).iterrows():
        out.append(mk("m9", "secondary", "I3", f"M9 S1 ({r['study']})", "intersection vs AMC-only among AMC genes: linked to an AIS-variant element",
                      rel, f"row={i};study={r['study']}", estimate_class="E2", effect_type="or_binary", k1=int(r["n_intersection_linked"]),
                      n1=n_int, k0=int(r["n_amc_only_linked"]), n0=n_only, n=n_int + n_only, sided=2,
                      outcome_reported="not assessable (source)", null_basis="source: not assessable",
                      note="group sizes counted in results/m9/gene_level_table.parquet (AMC genes in the universe)"))
    rel = "results/m9/s9_circular_shift.json"
    for study, o in _json(rel).items():
        if isinstance(o, dict) and "p_one_sided" in o and _f(o["p_one_sided"]) >= ALPHA:
            out.append(_perm_obj_row(o, "m9", "secondary", "I3", "M9 S9 circular shift", f"{study}: score statistic of the primary model under circular shifts",
                                     rel, f"{study}", p_key="p_one_sided"))
    return out


# ------------------------------------------------------------------------------------------------ M10
def m10_rows() -> list[dict]:
    out = []
    rel = "results/m10/m10_primary_test.json"
    pt = _json(rel)
    t = pt["table"]
    out.append(mk("m10", "primary", "I2", "M10 primary", "scoliosis in FBN2-including chr5 deletions with vs without co-deletion of SMAD5, TGFBI or P4HA2",
                  rel, "*", estimate_class="E2", effect_type="or_binary", k1=t["exposed_scoliosis"],
                  n1=t["exposed_scoliosis"] + t["exposed_no_scoliosis_term"], k0=t["control_scoliosis"],
                  n0=t["control_scoliosis"] + t["control_no_scoliosis_term"], n=pt["n_total"], sided=1,
                  outcome_reported="not assessable", null_basis="primary test not assessable", note=pt["reason_if_not_assessable"]))
    rel = "results/m10/m10_secondary.json"
    s = _json(rel)
    t = s["1_missing_phenotype_counted_as_negative"]
    out.append(mk("m10", "secondary", "I3", "M10 secondary 1", "as primary, missing phenotype counted as no scoliosis", rel,
                  "1_missing_phenotype_counted_as_negative", p_column="p_one_sided", estimate_class="E2", effect_type="or_binary",
                  k1=t["table"]["a"], n1=t["n_exposed"], k0=t["table"]["c"], n0=t["n_control"], n=t["n_exposed"] + t["n_control"],
                  sided=1, p_reported=t["p_one_sided"], null_basis="p >= 0.05", outcome_reported="not significant"))
    t = s["2_full_containment_definition"]["primary_rule"]
    out.append(mk("m10", "secondary", "I3", "M10 secondary 2", "as primary, full-containment definition of co-deletion", rel,
                  "2_full_containment_definition.primary_rule", estimate_class="E2", effect_type="or_binary", k1=t["table"]["a"],
                  n1=t["table"]["a"] + t["table"]["b"], k0=t["table"]["c"], n0=t["table"]["c"] + t["table"]["d"],
                  n=t["n_exposed_informative"] + t["n_control_informative"], sided=1, outcome_reported="not assessable (source)",
                  null_basis="source: not assessable"))
    out.append(mk("m10", "secondary", "I3", "M10 secondary 4", "Firth regression of scoliosis on deletion size and co-deletion", rel,
                  "4_deletion_size_by_group.firth_regression", estimate_class="E5", effect_type="criterion",
                  outcome_reported="not assessed", null_basis="analysis not run", note=str(s["4_deletion_size_by_group"]["firth_regression"])))
    for rel, named in (("results/m10/chrX_leave_locus_out_scores.csv", {"ZC4H2"}), ("results/m10/chr5_flank_leave_locus_out_scores.csv", set())):
        d = _read(rel)
        for zc, pc, lab in (("rwr_z", "rwr_p_emp", "RWR proximity"), ("contrast_z", "contrast_p_emp", "signed contrast")):
            for i, r in d.iterrows():
                p = _f(r[pc])
                if np.isfinite(p) and p >= ALPHA:
                    sym = r["external_name"]
                    out.append(mk("m10", "secondary" if sym in named else "scan", "I3", f"leave-locus-out {lab}",
                                  f"{sym}: {lab} to the seeds outside the locus, z against the degree-matched null", rel,
                                  f"gene_id={r['gene_id']}", p_column=pc, estimate_class="E6", effect_type="zscore", estimate=_f(r[zc]),
                                  se=1.0, se_provenance="d: z-score against the stored matched null (SE 1 by construction)", sided=1,
                                  p_reported=p, null_basis="p >= 0.05", outcome_reported="not significant"))
    return out


# ------------------------------------------------------------------------------------------------ M11
def participation_sd() -> float:
    m = pd.read_parquet(PROCESSED / "m11_module_membership.parquet", columns=["participation_coefficient_median_25_runs"])
    return float(m["participation_coefficient_median_25_runs"].std(ddof=1))


def m11_rows() -> list[dict]:
    out = []
    sd_nodes = participation_sd()
    rel = "results/m11/m11_primary_test.json"
    pt = _json(rel)
    out.append(mk("m11", "primary", "I2", "M11 primary", "mean participation coefficient of intersection genes vs degree-matched random sets",
                  rel, "*", p_column="p_value", estimate_class="E6", effect_type="smd", estimate=pt["effect"] / sd_nodes,
                  se=pt["null_sd"] / sd_nodes, se_provenance="d: SD of the stored matched-null distribution", n=pt["n_total"], sided=1,
                  p_reported=pt["p_value"], covariate_adjusted=False, reference_value=sd_nodes, null_basis="primary test not supported",
                  outcome_reported="not supported",
                  note=f"raw difference {pt['effect']:.5f}; divided by the SD of the participation coefficient over all network nodes ({sd_nodes:.5f})"))
    rel = "results/m11/bridging_summary.json"
    o = _json(rel)["contrast_permutation"]
    if _f(o["p_two_sided"]) >= ALPHA:
        out.append(_perm_obj_row(o, "m11", "secondary", "I3", "M11 bridging contrast", "T(intersection) - T(AMC-only), degree-stratified label permutation",
                                 rel, "contrast_permutation", p_key="p_two_sided", sided=2))
    rel = "results/m11/bridging_sensitivity.csv"
    d = _read(rel)
    for i, r in d.iterrows():
        if i == 0 or not (_f(r["p_upper"]) >= ALPHA):       # row 0 = the primary test itself
            continue
        out.append(_perm_obj_row(dict(r), "m11", "secondary", "I3", "M11 bridging sensitivity", f"{r['set']}: {r['analysis']}", rel, f"row={i}"))
    for rel, ana, etype in (("results/m11/bridging_contrast_regression.csv", "M11 participation contrast", "or_per_sd"),
                            ("results/m11/complex_gene_level_contrast.csv", "M11 complex membership contrast", "or_binary"),
                            ("results/m11/fetal_proteome_contrast.csv", "M11 fetal proteome contrast", "or_binary")):
        d = _read(rel)
        for i, r in d.iterrows():
            p = _f(r["p_plrt"])
            desc = " / ".join(str(r[c]) for c in ("source", "outcome_definition", "predictor", "model") if c in d.columns)
            if str(r["status"]) != "ok":
                out.append(mk("m11", "secondary", "I3", ana, desc, rel, f"row={i}", estimate_class="E5", effect_type="criterion",
                              outcome_reported=f"not assessable (source: {r['status']})", null_basis="source: not assessable",
                              note=str(r.get("reason", ""))))
            elif p >= ALPHA:
                out.append(mk("m11", "secondary", "I3", ana, desc, rel, f"row={i}", p_column="p_plrt", estimate_class="E1",
                              effect_type=etype, estimate=_f(r["log_or"]), se=_f(r["se"]), se_provenance="a: stored SE", n=_f(r["n"]),
                              p_reported=p, covariate_adjusted=bool(r["covariate_adjusted"]), null_basis="p >= 0.05",
                              outcome_reported="not significant"))
    rel = "results/m11/complex_enrichment_summary.json"
    js = _json(rel)
    for src, s in js.items():
        o = s["cocomplex_pair_density"]
        if _f(o["p_two_sided"]) >= ALPHA:
            out.append(_perm_obj_row(o, "m11", "secondary", "I3", "M11 co-complex pair density", f"{src}: density of co-complex pairs, intersection minus AMC-only",
                                     rel, f"{src}.cocomplex_pair_density", p_key="p_two_sided", sided=2))
    rel = "results/m11/complex_scan.csv"
    d = _read(rel)
    for i, r in d.iterrows():
        ok, basis = is_null(r["p_fisher"], r["q_bh_within_scan"])
        if ok:
            nc = js[r["source"]]["n_catalogue"]
            out.append(mk("m11", "scan", "I3", f"M11 complex scan ({r['source']})", f"{r['complex_name']}: members among intersection vs AMC-only genes",
                          rel, f"row={i};complex_id={r['complex_id']}", p_column="p_fisher", estimate_class="E2", effect_type="or_binary",
                          k1=int(r["n_intersection"]), n1=int(nc["amc_sc_intersection"]), k0=int(r["n_amc_only"]), n0=int(nc["amc_only"]),
                          n=int(nc["amc_sc_intersection"]) + int(nc["amc_only"]), sided=2, p_reported=_f(r["p_fisher"]),
                          q_reported=_f(r["q_bh_within_scan"]), null_basis=basis, outcome_reported="not significant"))
    rel = "results/m11/physical_network_bridging.json"
    j = _json(rel)
    if _f(j["contrast_permutation"]["p_two_sided"]) >= ALPHA:
        out.append(_perm_obj_row(j["contrast_permutation"], "m11", "secondary", "I3", "M11 physical-network bridging contrast",
                                 "T(intersection) - T(AMC-only) on the physical-interaction union graph", rel, "contrast_permutation",
                                 p_key="p_two_sided", sided=2))
    for sname, o in j["sets"].items():
        if isinstance(o, dict) and _f(o.get("p_upper")) >= ALPHA:
            out.append(_perm_obj_row(o, "m11", "secondary", "I3", "M11 physical-network bridging", f"{sname}: mean participation vs degree-matched sets (physical union graph)",
                                     rel, f"sets.{sname}"))
    rel = "results/m11/hub_variant_label_comparison.csv"
    hv = _read("results/m11/hub_variant_alphamissense_location.csv")
    for i, r in _read(rel).iterrows():
        d = hv if str(r["gene"]).startswith("all") else hv[hv["gene"] == r["gene"]]
        a, b = d[d["label"] == "scoliosis_positive"], d[d["label"] == "unlabelled"]
        xa, xb = a["am_pathogenicity"].dropna(), b["am_pathogenicity"].dropna()
        p = _f(r["p_mannwhitney_am"])
        if p >= ALPHA and len(xa) and len(xb):
            mw = stats.mannwhitneyu(xa, xb, alternative="two-sided")
            if abs(mw.pvalue - p) <= 1e-6 * max(p, 1e-12):          # rule b: accepted only if the stored p is reproduced
                out.append(mk("m11", "secondary", "I3", "M11 hub variants: AlphaMissense by label", f"{r['gene']}: AlphaMissense score, scoliosis-positive vs unlabelled alleles",
                              rel, f"row={i};gene={r['gene']}", p_column="p_mannwhitney_am", estimate_class="E4", effect_type="auroc_diff",
                              estimate=float(mw.statistic) / (len(xa) * len(xb)) - 0.5, se=B.mannwhitney_null_se(len(xa), len(xb)),
                              se_provenance="b: Mann-Whitney recomputed from results/m11/hub_variant_alphamissense_location.csv (stored p reproduced); f: analytic null SD",
                              n=len(xa) + len(xb), sided=2, p_reported=p, null_basis="p >= 0.05", outcome_reported="not significant", reference_value=0.5))
        p = _f(r["p_fisher_buried"])
        if p >= ALPHA and len(a) and len(b):
            ka, kb = int(a["buried_rsa_lt_0.20"].sum()), int(b["buried_rsa_lt_0.20"].sum())
            if abs(B.fisher_p(ka, len(a), len(b), ka + kb) - p) <= 1e-6:
                out.append(mk("m11", "secondary", "I3", "M11 hub variants: buried share by label", f"{r['gene']}: buried residues, scoliosis-positive vs unlabelled alleles",
                              rel, f"row={i};gene={r['gene']}", p_column="p_fisher_buried", estimate_class="E2", effect_type="or_binary",
                              k1=ka, n1=len(a), k0=kb, n0=len(b), n=len(a) + len(b), sided=2, p_reported=p, null_basis="p >= 0.05",
                              outcome_reported="not significant", note="counts recomputed from results/m11/hub_variant_alphamissense_location.csv (stored p reproduced)"))
    return out


# ------------------------------------------------------------------------------------------------ M12
def m12_rows() -> list[dict]:
    out = []
    rel = "results/m12/m12_primary_test.json"
    pt = _json(rel)
    lo, hi = pt["ci95"]
    out.append(mk("m12", "primary", "I2", "M12 primary", "MYH3 vertebral-fusion vs distal-arthrogryposis positions: residual 3D separation",
                  rel, "*", p_column="p_value", estimate_class="E6", effect_type="angstrom", estimate=pt["effect"],
                  se=B.se_from_ci(lo, hi), se_provenance="c: from stored 95% interval (jackknife normal interval, so exact)",
                  n=pt["n_total"], sided=1, p_reported=pt["p_value"], covariate_adjusted=False, null_basis="primary test not supported",
                  outcome_reported="not supported", note="7 fusion and 11 distal-arthrogryposis positions; classes confounded with inheritance"))
    for rel in ("results/m12/myh3_contrasts.csv", "results/m12/hub_secondary_contrasts.csv"):
        d = _read(rel)
        for i, r in d.iterrows():
            if str(r["role"]) == "primary":
                continue
            desc = f"{r['gene']} {r['analysis']}: {r['class1']} vs {r['class0']}"
            p, se = _f(r["p_sep_3d_resid"]), _f(r["jackknife_se"])
            if not np.isfinite(p):
                out.append(mk("m12", "secondary", "I3", "M12 allele-class contrast", desc, rel, f"row={i};analysis={r['analysis']}",
                              estimate_class="E5", effect_type="criterion", outcome_reported=f"not assessable (source: {r['status']})",
                              null_basis="source: not assessable", n=_f(r["n_pos_class1"]) + _f(r["n_pos_class0"])))
            elif p >= ALPHA:
                have = np.isfinite(se) and se > 0
                out.append(mk("m12", "secondary", "I3", "M12 allele-class contrast", desc + ": T_sep_3d_resid", rel,
                              f"row={i};analysis={r['analysis']}", p_column="p_sep_3d_resid", estimate_class="E6", effect_type="angstrom",
                              estimate=_f(r["T_sep_3d_resid"]), se=se if have else _f(r["null_sd_sep_3d_resid"]),
                              se_provenance="a: stored jackknife SE" if have else "d: SD of the stored permutation null",
                              n=_f(r["n_pos_class1"]) + _f(r["n_pos_class0"]), sided=1, p_reported=p, null_basis="p >= 0.05",
                              outcome_reported="not significant"))
    return out


# ------------------------------------------------------------------------------------------------ M13
def m13_rows() -> list[dict]:
    out = []
    rel = "results/m13/m13_primary_test.json"
    pt = _json(rel)
    out.append(mk("m13", "primary", "I2", "M13 primary", "imprinted genes: intersection vs AMC-only (Fisher exact)", rel, "*",
                  estimate_class="E2", effect_type="or_binary", k1=pt["n_imprinted_by_group"]["intersection"], n1=pt["n_by_group"]["intersection"],
                  k0=pt["n_imprinted_by_group"]["amc_only"], n0=pt["n_by_group"]["amc_only"], n=pt["n_total"], sided=2,
                  covariate_adjusted=False, outcome_reported="not assessable", null_basis="primary test not assessable",
                  note=pt["reason_if_not_assessable"]))
    for rel in ("results/m13/imprinting_contrast.csv", "results/m13/chromatin_regulator_contrast.csv", "results/m13/episignature_contrast.csv"):
        d = _read(rel)
        for i, r in d.iterrows():
            desc = f"{r['flag']} ({r['analysis']}): intersection vs AMC-only"
            loc = f"row={i};analysis={r['analysis']};flag={r['flag']}"
            p = _f(r["p_fisher_two_sided"])
            if p >= ALPHA and str(r["role"]) != "primary":
                out.append(mk("m13", "secondary", "I3", "M13 flag contrast (Fisher)", desc, rel, loc, p_column="p_fisher_two_sided",
                              estimate_class="E2", effect_type="or_binary", k1=int(r["n_flag_intersection"]), n1=int(r["n_intersection"]),
                              k0=int(r["n_flag_amc_only"]), n0=int(r["n_amc_only"]), n=int(r["n_genes"]), sided=2, p_reported=p,
                              covariate_adjusted=False, null_basis="p >= 0.05", outcome_reported="not significant"))
            for v, adj in (("naive", False), ("adj", True)):
                p = _f(r[f"p_{v}"])
                if p >= ALPHA:
                    lo, hi = _f(r[f"or_{v}_ci_low"]), _f(r[f"or_{v}_ci_high"])
                    out.append(mk("m13", "secondary", "I3", f"M13 flag contrast (Firth, {v})", desc, rel, loc, p_column=f"p_{v}",
                                  estimate_class="E1", effect_type="or_binary", estimate=math.log(_f(r[f"or_{v}"])),
                                  se=B.se_from_ci(math.log(lo), math.log(hi)), se_provenance="c: from stored 95% interval",
                                  n=_f(r["n_complete_cases"]), p_reported=p, covariate_adjusted=adj, null_basis="p >= 0.05",
                                  outcome_reported="not significant", note=f"flag carriers among complete cases: {r['n_flag_complete_cases']}"))
    for rel in ("results/m13/imprinting_vs_universe.csv", "results/m13/chromatin_regulator_vs_universe.csv", "results/m13/episignature_vs_universe.csv"):
        d = _read(rel)
        for i, r in d.iterrows():
            p = _f(r["p_fisher"])
            if p >= ALPHA:
                k1, n1 = int(r["n_flagged_in_set"]), int(r["n_set_in_universe"])
                out.append(mk("m13", "secondary", "I3", "M13 flag enrichment vs universe", f"{r['flag']}: {r['gene_set']} vs rest of {r['universe']}",
                              rel, f"row={i};flag={r['flag']};universe={r['universe']};gene_set={r['gene_set']}", p_column="p_fisher",
                              estimate_class="E2", effect_type="or_binary", k1=k1, n1=n1, k0=int(r["n_flagged_in_universe"]) - k1,
                              n0=int(r["n_universe"]) - n1, n=int(r["n_universe"]), sided=2, p_reported=p, covariate_adjusted=False,
                              null_basis="p >= 0.05", outcome_reported="not significant"))
    rel = "results/m13/posthoc_scoliosis_only_vs_amc.csv"
    d = _read(rel)
    for v, adj in (("naive", False), ("adj", True)):
        out += _log_or_rows(d, rel, "m13", "secondary", lambda r: f"M13 post hoc scoliosis-only vs AMC ({v})",
                            lambda r: f"{r['flag']} ({r['analysis']}): scoliosis-only vs AMC genes, {'adjusted' if adj else 'unadjusted'}",
                            lambda i, r: f"row={i};analysis={r['analysis']};flag={r['flag']}", f"or_{v}", f"or_{v}_ci_low", f"or_{v}_ci_high",
                            f"p_{v}", "n_genes", lambda r: "or_binary", adj=adj)
    return out


# ------------------------------------------------------------------------------------------------ I4: text statements
# Coverage gaps stated in CHANGELOG_RESEARCH.md that have no row in a result table. Locator = verbatim fragment of the log.
I4_TEXT = [
    ("m1", "chr5 genes not scored", "the other 19 have no network data and are **not assessed**"),
    ("m7", "mechanism at disease-entity level", "Mechanism at the level of the AMC or scoliosis disease entity: not assessed"),
    ("m10", "skeletal-muscle Hi-C domains", "No skeletal-muscle Hi-C domain set was retrieved"),
    ("m10", "DECIPHER open-access deletions", "DECIPHER: not assessed"),
    ("m10", "non-coding chr5 genes without expression row", "60 **not assessed** (no row in the Evo-Devo table"),
    ("m10", "flanking genes absent from the network", "SPOCK1 and SMIM32 are not in the network (not assessed)"),
    ("m11", "intersection genes absent from the interactome", "222 of 229 (7 are not nodes of the primary interactome: not assessed)"),
    ("m11", "fetal muscle, cartilage and bone proteome", "Fetal skeletal muscle, cartilage and bone are not assessed"),
    ("m13", "episignatures after 2021", "later episignatures are not assessed"),
]


def i4_rows() -> list[dict]:
    text = (ROOT / "CHANGELOG_RESEARCH.md").read_text()
    out = []
    for step, what, frag in I4_TEXT:
        found = frag in text
        out.append(mk(step, "secondary", "I4", "coverage gap stated in the research log", what, "CHANGELOG_RESEARCH.md",
                      f"fragment: {frag}", estimate_class="E5", effect_type="criterion", outcome_reported="not assessed",
                      null_basis="stated as not assessed in the log", note="" if found else "fragment not found verbatim in this copy of the log"))
    return out


# ------------------------------------------------------------------------------------------------ fallback scanners
EXPLICIT_JSON_ALL = {"results/m1/m1_targets.json", "results/m2/m2_targets.json", "results/m3/m3_targets.json",
                     "results/m4/m4_targets.json", "results/m5/m5_targets.json", "results/m7/m7_primary_test.json",
                     "results/m8/m8_primary_test.json", "results/m9/m9_primary_test.json", "results/m10/m10_primary_test.json",
                     "results/m11/m11_primary_test.json", "results/m12/m12_primary_test.json", "results/m13/m13_primary_test.json"}
JSON_SKIP_KEYS = {"p_lower", "alpha", "p_value_definition", "p_label"}
JSON_SKIP_SUBTREES = ("calibration", "per_run_p_upper", "calibration_check_post_hoc")
# JSON paths that repeat a result already in the inventory under another file
JSON_DUPLICATES = {("results/m11/bridging_summary.json", "sets.amc_sc_intersection"): "the M11 primary test"}


def result_files() -> list[str]:
    out = []
    for s in STEPS:
        for p in sorted((RESULTS / s).glob("*")):
            if p.suffix in (".csv", ".parquet", ".json"):
                out.append(str(p.relative_to(ROOT)).replace("\\", "/"))
    return out


def _fallback_tables(rows: list[dict]) -> list[dict]:
    """p-like columns of result tables that no explicit extractor used: one 'p only' row per value >= 0.05."""
    used = {}
    for r in rows:
        used.setdefault(r["source_file"], set()).add(r["p_column"])
    out = []
    for rel in result_files():
        if rel.endswith(".json") or rel in SKIP_FILES:
            continue
        d = _read(rel)
        step = rel.split("/")[1]
        for c in d.columns:
            if not P_LIKE.search(c) or c in NOT_A_TEST or c == "p_lower" or c in used.get(rel, set()):
                continue
            v = pd.to_numeric(d[c], errors="coerce")
            if rel in AGGREGATE:
                out.append(mk(step, "scan", "I3", "per-gene score table", f"{c}: {int((v >= ALPHA).sum())} of {int(v.notna().sum())} gene-level values >= 0.05",
                              rel, f"column={c}", p_column=c, estimate_class="E5", effect_type="aggregate", n=int(v.notna().sum()),
                              outcome_reported="not significant (per gene)", null_basis="aggregate row", note=AGGREGATE[rel]))
                continue
            for i in v.index[v >= ALPHA]:
                key = ";".join(f"{k}={d.at[i, k]}" for k in ("analysis", "gene", "set", "role", "test") if k in d.columns)
                out.append(mk(step, "secondary", "I3", "stored p-value without stored estimate", f"{c} ({key})", rel, f"row={i};{key}",
                              p_column=c, estimate_class="E5", effect_type="p_only", p_reported=float(v[i]), null_basis="p >= 0.05",
                              outcome_reported="not significant", note="p-value stored without an effect estimate or standard error"))
    return out


def _walk(x, path=""):
    if isinstance(x, dict):
        for k, v in x.items():
            if k in JSON_SKIP_SUBTREES:
                continue
            yield from _walk(v, f"{path}.{k}" if path else k)
    elif isinstance(x, list):
        for i, v in enumerate(x):
            yield from _walk(v, f"{path}[{i}]")
    elif isinstance(x, (int, float)) and not isinstance(x, bool):
        yield path, float(x)


def _fallback_json(rows: list[dict]) -> list[dict]:
    """Numeric p-like leaves of result JSON files not covered by an explicit row."""
    cited = {}
    for r in rows:
        cited.setdefault(r["source_file"], set()).add(r["source_locator"])
    out = []
    for rel in result_files():
        if not rel.endswith(".json") or rel in EXPLICIT_JSON_ALL:
            continue
        locs = cited.get(rel, set())
        step = rel.split("/")[1]
        for path, val in _walk(_json(rel)):
            key = re.split(r"[.\[]", path)[-1].rstrip("]")
            if not P_LIKE.search(key) or key in JSON_SKIP_KEYS or key in NOT_A_TEST or key.startswith(("n_", "fraction_", "scan_n_")):
                continue
            if not (val >= ALPHA) or val > 1:
                continue
            parent = path.rsplit(".", 1)[0] if "." in path else ""
            if any(path == l or parent == l or path.startswith(l + ".") or path.startswith(l + "[") for l in locs if l):
                continue
            if (rel, parent) in JSON_DUPLICATES:
                continue
            out.append(mk(step, "secondary", "I3", "stored p-value without stored estimate", path, rel, path, p_column=key,
                          estimate_class="E5", effect_type="p_only", p_reported=val, null_basis="p >= 0.05",
                          outcome_reported="not significant", note="p-value stored without an effect estimate or standard error"))
    return out


EXTRACTORS = ("m0_rows", "m1_rows", "m2_rows", "m3_rows", "m4_m5_rows", "m7_rows", "m8_rows", "m9_rows", "m10_rows",
              "m11_rows", "m12_rows", "m13_rows", "i4_rows")


def build_inventory() -> pd.DataFrame:
    rows = []
    for name in EXTRACTORS:
        rows += globals()[name]()
    rows += _fallback_tables(rows)
    rows += _fallback_json(rows)
    inv = pd.DataFrame(rows, columns=[c for c in COLUMNS if c != "null_id"])
    order = {f"M{k}": k for k in range(14)}
    inv["_o"] = inv["step"].map(order)
    inv = inv.sort_values("_o", kind="stable").drop(columns="_o").reset_index(drop=True)
    inv.insert(0, "null_id", [f"{s}-{i + 1:04d}" for s, i in zip(inv["step"], inv.groupby("step").cumcount())])
    for c in ("estimate", "se", "n", "p_reported", "q_reported", "k1", "n1", "k0", "n0", "chi2", "df", "reference_value"):
        inv[c] = pd.to_numeric(inv[c], errors="coerce")
    return inv


def coverage(inv: pd.DataFrame) -> pd.DataFrame:
    """Per result file of M0-M13: p-like columns found and inventory rows contributed."""
    n_rows = inv.groupby("source_file").size()
    rec = []
    for rel in result_files():
        pcols, reason = [], ""
        if rel.endswith(".json"):
            pcols = sorted({re.split(r"[.\[]", p)[-1].rstrip("]") for p, _ in _walk(_json(rel))
                            if P_LIKE.search(re.split(r"[.\[]", p)[-1].rstrip("]"))})
        elif rel in SKIP_FILES:
            reason = "null draws / random windows: input of a test, no test result of its own"
        else:
            pcols = [c for c in _read(rel).columns if P_LIKE.search(c)]
        n = int(n_rows.get(rel, 0))
        if n == 0 and not reason:
            if not pcols:
                reason = "no p-value column"
            elif rel in EXPLICIT_JSON_ALL:
                reason = "targets / primary-test record: its nulls are inventory rows citing the underlying result file, or it has none"
            else:
                reason = "all stored p-values < 0.05, not test results (see NOT_A_TEST), or missing"
        rec.append({"result_file": rel, "p_like_columns_or_keys": "|".join(pcols), "inventory_rows": n, "reason_if_none": reason})
    return pd.DataFrame(rec)


# ------------------------------------------------------------------------------------------------ bounds per row
UNIT = {"or_binary": "odds ratio", "or_per_sd": "odds ratio per SD", "smd": "SD", "auroc_diff": "AUROC units",
        "omnibus_f2": "Cohen f2", "relative": "fraction of the mean of the two sets", "angstrom": "angstrom", "zscore": "z"}
OUT_COLS = ["estimate_analysis_scale", "se_used", "ci95_lo", "ci95_hi", "ci90_lo", "ci90_hi", "mde", "mde_lower_direction",
            "upper_bound_95_one_sided", "bound_abs", "margin_narrow", "margin_wide", "tost_p_narrow", "tost_p_wide",
            "p_exact_recomputed"]
NAT_COLS = ["estimate", "ci95_lo", "ci95_hi", "ci90_lo", "ci90_hi", "mde", "bound", "margin_narrow", "margin_wide"]


def _fmt(etype: str, v: float) -> str:
    if v is None or not np.isfinite(v):
        return "unbounded"
    if etype in B.LOG_TYPES:
        o = math.exp(v)
        return f"an odds ratio of {o:.2f}{' per SD' if etype == 'or_per_sd' else ''} (or {1 / o:.2f})"
    return {"smd": f"{v:.2f} SD", "auroc_diff": f"{v:.3f} AUROC units", "omnibus_f2": f"Cohen f2 {v:.3f}",
            "relative": f"{100 * v:.0f}% of the mean of the two sets", "angstrom": f"{v:.1f} angstrom", "zscore": f"z = {v:.2f}"}[etype]


def bound_row(r: pd.Series) -> dict:
    """Part-1 quantities and the sentence for one inventory row."""
    out = {c: math.nan for c in OUT_COLS}
    et, ec = r["effect_type"], r["estimate_class"]
    pre = "not assessable in the source; " if "not assessable" in str(r["outcome_reported"]) else ""
    try:
        if ec == "E2":
            k1, n1, k0, n0 = (int(r[c]) for c in ("k1", "n1", "k0", "n0"))
            if n1 == 0 or n0 == 0 or (k1 + k0) in (0, n1 + n0):
                out.update(bound_status="not assessable", equivalence_class="none",
                           statement=pre + "no informative table (no events or an empty group): the design cannot exclude any effect")
                return out
            b = B.exact_2x2_bounds(k1, n1, k0, n0, "two" if int(r["sided"]) == 2 else "greater")
            out.update({k: b[k] for k in b if k in OUT_COLS}, estimate_analysis_scale=b["estimate"], se_used=math.nan)
        elif ec == "E3":
            b = B.omnibus_bounds(float(r["chi2"]), int(r["df"]), int(r["n"]))
            out.update({k: b[k] for k in b if k in OUT_COLS}, estimate_analysis_scale=b["estimate"], se_used=math.nan)
        elif ec in ("E1", "E4", "E6") and np.isfinite(r["estimate"]) and np.isfinite(r["se"]) and r["se"] > 0:
            b = B.wald_bounds(float(r["estimate"]), float(r["se"]), et, int(r["sided"]))
            out.update({k: b[k] for k in b if k in OUT_COLS}, estimate_analysis_scale=float(r["estimate"]), se_used=float(r["se"]))
        else:
            status = {"criterion": "not applicable", "p_only": "no stored estimate", "aggregate": "not applicable"}.get(et, "se not derivable")
            if "not assess" in str(r["outcome_reported"]) or "not run" in str(r["null_basis"]):
                out.update(bound_status="not assessable", equivalence_class="none",
                           statement="not assessed or not assessable: the design cannot exclude any effect")
            elif status == "not applicable":
                out.update(bound_status=status, equivalence_class="none",
                           statement="criterion without a sampling model (rank, count or model property): no interval applies")
            else:
                msg = ("only a p-value is stored (no estimate or standard error): no bound can be computed from the stored result"
                       if status == "no stored estimate" else
                       "an estimate is stored but its standard error cannot be derived under the pre-set rules (|z| < 0.5 for rule e): no bound")
                out.update(bound_status=status, equivalence_class="none", statement=msg)
            return out
    except Exception as e:                                   # a row that cannot be bounded is reported, never dropped
        out.update(bound_status="computation failed", equivalence_class="none", statement=f"bound not computed: {type(e).__name__}: {e}")
        return out
    cls = B.classify(out["tost_p_narrow"], out["tost_p_wide"])
    bnd = out["bound_abs"]
    one = f"; one-sided 95% upper bound in the pre-stated direction {_fmt(et, out['upper_bound_95_one_sided'])}" if int(r["sided"]) == 1 else ""
    mde = "unattainable at any odds ratio" if (ec == "E2" and not np.isfinite(out["mde"])) else _fmt(et, out["mde"])
    if not np.isfinite(bnd):
        s = f"the design cannot exclude any effect (interval unbounded); minimum detectable effect {mde}"
        cls = "not_bounded_by_margins"
    elif cls == "equivalent_narrow":
        s = f"equivalent within the narrow margin ({_fmt(et, out['margin_narrow'])}): any effect is smaller than {_fmt(et, bnd)}"
    elif cls == "equivalent_wide_only":
        s = (f"effects beyond the wide margin ({_fmt(et, out['margin_wide'])}) are excluded; effects up to {_fmt(et, bnd)} are not; "
             f"minimum detectable effect {mde}")
    elif cls == "interval_only":
        s = f"no margin on this scale: the design cannot exclude values up to {_fmt(et, bnd)}"
    else:
        s = f"the design cannot exclude effects up to {_fmt(et, bnd)}; minimum detectable effect {mde}"
    out.update(bound_status="bounded", equivalence_class=cls, statement=pre + s + one)
    return out


def bound_table(inv: pd.DataFrame) -> pd.DataFrame:
    b = pd.DataFrame([bound_row(r) for _, r in inv.iterrows()])
    keep = ["null_id", "step", "tier", "analysis", "description", "source_file", "source_locator", "estimate_class",
            "effect_type", "se_provenance", "n", "sided", "p_reported", "q_reported", "outcome_reported",
            "covariate_adjusted", "r2_skeletal_lineage_row"]
    t = pd.concat([inv[keep].reset_index(drop=True), b], axis=1)
    log = t["effect_type"].isin(B.LOG_TYPES)
    for c, src in zip(NAT_COLS, ["estimate_analysis_scale", "ci95_lo", "ci95_hi", "ci90_lo", "ci90_hi", "mde", "bound_abs",
                                 "margin_narrow", "margin_wide"]):
        v = pd.to_numeric(t[src], errors="coerce")
        t[f"{c}_natural"] = np.where(log, np.exp(v), v)
    t["natural_scale"] = t["effect_type"].map(UNIT).fillna("")
    return t
