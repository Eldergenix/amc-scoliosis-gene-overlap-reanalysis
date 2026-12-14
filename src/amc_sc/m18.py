"""M18 runner: bounded nulls (part 1) and the hierarchical evidence model (part 2).

`run()` regenerates every file under results/m18/ offline and deterministically. Part 2 reads the posterior draws
written once by the build stage (scripts/m18_sample.py, conda environment `amcsc-bayes`); the runner itself needs
only numpy / scipy / pandas. M18 has no primary test (it re-expresses existing results).
"""
from __future__ import annotations

import hashlib
import json

import numpy as np
import pandas as pd
from scipy import special

from . import PROCESSED, RESULTS, SEED
from . import bayesdiag as BD
from . import evidence as EV
from . import nullinv as NI

OUT = RESULTS / "m18"
DESIGN_LOGGED_UTC = "2026-11-30T11:12:16Z"
FLOAT = "%.10g"
NOT_VALIDATION = ("This posterior re-describes the same labels it was fitted to. It is not a validation: the time-split "
                  "validation of the scoliosis annotation is M15.")
NOT_NEGATIVE = ("AMC-only genes are unlabelled, not negative: a missing HPO scoliosis annotation is predictable from a "
                "gene's earlier phenotype profile, so 'not annotated' is not 'no scoliosis'.")
RHAT_MAX, ESS_MIN, EBFMI_MIN = 1.01, 400.0, 0.3


def _r(x, nd=10):
    """Round floats (nested) to nd significant digits so that JSON output is stable."""
    if isinstance(x, dict):
        return {k: _r(v, nd) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_r(v, nd) for v in x]
    if isinstance(x, (float, np.floating)):
        return None if not np.isfinite(x) else float(f"{float(x):.{nd}g}")
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, np.bool_):
        return bool(x)
    return x


def _dump(obj, path):
    path.write_text(json.dumps(_r(obj), indent=1, sort_keys=True) + "\n")


def _sha(path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


# ------------------------------------------------------------------------------------------------ part 1
def part1() -> dict:
    inv = NI.build_inventory()
    bt = NI.bound_table(inv)
    cov = NI.coverage(inv)
    inv.to_csv(OUT / "null_inventory.csv", index=False, float_format=FLOAT)
    bt.to_csv(OUT / "bounded_nulls.csv", index=False, float_format=FLOAT)
    cov.to_csv(OUT / "inventory_coverage.csv", index=False)
    summ = (bt.assign(tier_group=np.where(bt["tier"] == "scan", "scan", "target / primary / secondary"))
              .groupby(["step", "tier_group", "bound_status", "equivalence_class"]).size().rename("n_rows").reset_index())
    order = {f"M{k}": k for k in range(14)}
    summ = summ.sort_values(by=["step", "tier_group", "bound_status", "equivalence_class"],
                            key=lambda s: s.map(order) if s.name == "step" else s, kind="stable")
    summ.to_csv(OUT / "bounded_nulls_summary.csv", index=False)
    key = bt[bt["tier"].isin(["target", "primary"])]
    key.to_csv(OUT / "bounded_nulls_targets_and_primaries.csv", index=False, float_format=FLOAT)
    return {"n_inventory_rows": int(len(inv)), "by_inclusion_rule": inv["inclusion_rule"].value_counts().sort_index().to_dict(),
            "by_tier": inv["tier"].value_counts().sort_index().to_dict(),
            "by_bound_status": bt["bound_status"].value_counts().sort_index().to_dict(),
            "by_equivalence_class": bt["equivalence_class"].value_counts().sort_index().to_dict(),
            "by_equivalence_class_without_scan": bt.loc[bt["tier"] != "scan", "equivalence_class"].value_counts().sort_index().to_dict(),
            "n_r2_flagged_rows": int(bt["r2_skeletal_lineage_row"].sum()),
            "result_files_scanned": int(len(cov)), "result_files_with_rows": int((cov["inventory_rows"] > 0).sum()),
            "margins_analysis_scale": {k: list(v) for k, v in NI.B.MARGINS.items()}}


# ------------------------------------------------------------------------------------------------ part 2
def load_build() -> dict:
    """Design, draws and build record of the sampler; verifies that the draws belong to this design matrix."""
    design = pd.read_parquet(EV.DESIGN_FILE)
    feats = pd.read_csv(EV.FEATURE_FILE)
    meta = json.loads(EV.META_FILE.read_text())
    build = json.loads((PROCESSED / "m18_sampler_build.json").read_text())
    if EV.design_sha256(design) != build["design_sha256"]:
        raise RuntimeError("posterior draws were sampled from a different design matrix (sha256 mismatch)")
    draws = {m: pd.read_parquet(PROCESSED / build["models"][m]["draws_file"]) for m in ("full", "cov")}
    for m in ("full", "cov"):
        if _sha(PROCESSED / build["models"][m]["draws_file"]) != build["models"][m]["draws_sha256"]:
            raise RuntimeError(f"draws file of model {m} does not match the build record")
    prior = pd.read_parquet(PROCESSED / "m18_prior_draws_full.parquet")
    return {"design": design, "features": feats, "meta": meta, "build": build, "draws": draws, "prior": prior}


def linear_predictor(draws: pd.DataFrame, C: np.ndarray, X: np.ndarray | None, covs, layers, feats, layer_idx) -> tuple:
    """eta (draws x genes) and the coefficient draws {gamma, beta, tau}."""
    gamma = draws[[f"gamma[{c}]" for c in covs]].to_numpy()
    eta = draws["alpha"].to_numpy()[:, None] + gamma @ C.T
    beta = tau = None
    if X is not None:
        tau = draws["tau0"].to_numpy()[:, None] * draws[[f"lam[{l}]" for l in layers]].to_numpy()
        beta = tau[:, layer_idx] * draws[[f"b[{f}]" for f in feats]].to_numpy()
        eta = eta + beta @ X.T
    return eta, gamma, beta, tau


def loglik(eta: np.ndarray, y: np.ndarray) -> np.ndarray:
    return np.where(y[None, :] == 1, -np.logaddexp(0.0, -eta), -np.logaddexp(0.0, eta))


def diagnostics_table(draws: pd.DataFrame, n_chains: int, derived: dict | None = None) -> pd.DataFrame:
    """Posterior summary with rank-normalised split R-hat and bulk / tail ESS for every sampled and derived parameter."""
    cols = {c: draws[c].to_numpy() for c in draws.columns
            if c not in ("chain", "draw", "diverging", "energy", "accept_prob", "num_steps")}
    kind = {c: "sampled" for c in cols}
    for k, v in (derived or {}).items():
        cols[k], kind[k] = v, "derived"
    rec = []
    for c, v in cols.items():
        x = v.reshape(n_chains, -1)
        q = np.quantile(v, [0.025, 0.05, 0.5, 0.95, 0.975])
        rec.append({"parameter": c, "kind": kind[c], "mean": v.mean(), "sd": v.std(ddof=1), "q025": q[0], "q05": q[1],
                    "median": q[2], "q95": q[3], "q975": q[4], "rhat": BD.rhat_rank(x), "ess_bulk": BD.ess_bulk(x),
                    "ess_tail": BD.ess_tail(x)})
    return pd.DataFrame(rec)


def _reff(draws: pd.DataFrame, n_chains: int) -> float:
    pc = [c for c in draws.columns if c not in ("chain", "draw", "diverging", "energy", "accept_prob", "num_steps")]
    return float(np.mean([BD.ess_mean(draws[c].to_numpy().reshape(n_chains, -1)) for c in pc]) / len(draws))


def part2() -> dict:
    b = load_build()
    d, ft, meta, build = b["design"], b["features"], b["meta"], b["build"]
    kept = ft[ft["in_model"]].reset_index(drop=True)
    covs, layers, feats = build["covariates"], build["layers"], build["features"]
    assert list(kept["feature"]) == feats
    layer_idx = np.array([layers.index(l) for l in kept["layer"]])
    C, X, y = d[covs].to_numpy(float), d[[f"x_{f}" for f in feats]].to_numpy(float), d["y"].to_numpy(int)
    n_chains = int(build["n_chains"])
    full, covd = b["draws"]["full"], b["draws"]["cov"]
    S = len(full)

    eta, gamma, beta, tau = linear_predictor(full, C, X, covs, layers, feats, layer_idx)
    eta_c, *_ = linear_predictor(covd, C, None, covs, layers, feats, layer_idx)
    p, p_c = special.expit(eta), special.expit(eta_c)

    # reference-bias posterior: publication count at the analysis-set mean and L0 indicators at 'annotation present'
    C_ref = C.copy()
    C_ref[:, covs.index(EV.BIAS)] = 0.0
    X_ref = X.copy()
    for col, val in meta["reference_shift_L0"].items():
        X_ref[:, feats.index(col[2:])] = val
    eta_ref = full["alpha"].to_numpy()[:, None] + gamma @ C_ref.T + beta @ X_ref.T
    p_ref = special.expit(eta_ref)

    # coefficients and convergence
    derived = {f"beta[{f}]": beta[:, j] for j, f in enumerate(feats)}
    derived.update({f"tau[{l}]": tau[:, j] for j, l in enumerate(layers)})
    coef = diagnostics_table(full, n_chains, derived)
    coef.insert(1, "model", "full")
    lay = dict(zip(kept["feature"], kept["layer"]))
    coef.insert(2, "layer", [lay.get(c.split("[")[1][:-1], "") if c.startswith(("b[", "beta[")) else
                             (c.split("[")[1][:-1] if c.startswith(("lam[", "tau[")) else "") for c in coef["parameter"]])
    coef_c = diagnostics_table(covd, n_chains)
    coef_c.insert(1, "model", "covariates_only")
    coef_c.insert(2, "layer", "")
    coef_all = pd.concat([coef, coef_c], ignore_index=True)
    coef_all.to_csv(OUT / "coefficient_summary.csv", index=False, float_format=FLOAT)
    ebf = {m: BD.ebfmi(b["draws"][m]["energy"].to_numpy().reshape(n_chains, -1)).tolist() for m in ("full", "cov")}
    conv = {}
    for m, tab, dr in (("full", coef, full), ("cov", coef_c, covd)):
        az = build["models"][m]["arviz"]
        conv[m] = {"rhat_max": float(tab["rhat"].max()), "ess_bulk_min": float(tab["ess_bulk"].min()),
                   "ess_tail_min": float(tab["ess_tail"].min()), "n_parameters_checked": int(len(tab)),
                   "divergences_total": int(dr["diverging"].sum()),
                   "divergences_per_chain": dr.groupby("chain")["diverging"].sum().astype(int).tolist(),
                   "ebfmi_per_chain": ebf[m], "target_accept": build["models"][m]["target_accept"],
                   "target_accept_history": build["models"][m]["target_accept_history"],
                   "max_tree_steps": int(dr["num_steps"].max()),
                   "arviz_build_stage": {"rhat_max": az["rhat_max"], "ess_bulk_min": az["ess_bulk_min"], "ess_tail_min": az["ess_tail_min"]}}
        conv[m]["criteria_met"] = bool(conv[m]["rhat_max"] < RHAT_MAX and conv[m]["ess_bulk_min"] >= ESS_MIN
                                       and conv[m]["ess_tail_min"] >= ESS_MIN and conv[m]["divergences_total"] == 0
                                       and min(ebf[m]) > EBFMI_MIN)

    # leave-one-out
    ll, ll_c = loglik(eta, y), loglik(eta_c, y)
    loo, loo_c = BD.psis_loo(ll, _reff(full, n_chains)), BD.psis_loo(ll_c, _reff(covd, n_chains))
    diff_i = loo["elpd_i"] - loo_c["elpd_i"]
    n = len(y)
    p_loo_gene = np.exp(special.logsumexp(loo["log_weights"] + np.log(p), axis=0))
    p_loo_gene_c = np.exp(special.logsumexp(loo_c["log_weights"] + np.log(p_c), axis=0))
    loo_tab = pd.DataFrame([
        {"model": "full", "elpd_loo": loo["elpd_loo"], "se": loo["se"], "p_loo": loo["p_loo"], "pareto_k_max": loo["pareto_k"].max(),
         "n_pareto_k_gt_0.7": int((loo["pareto_k"] > 0.7).sum()), "elpd_diff_to_full": 0.0, "se_diff": 0.0,
         "auroc_in_sample_posterior_mean": BD.auroc(p.mean(axis=0), y), "auroc_loo_predictive": BD.auroc(p_loo_gene, y)},
        {"model": "covariates_only", "elpd_loo": loo_c["elpd_loo"], "se": loo_c["se"], "p_loo": loo_c["p_loo"],
         "pareto_k_max": loo_c["pareto_k"].max(), "n_pareto_k_gt_0.7": int((loo_c["pareto_k"] > 0.7).sum()),
         "elpd_diff_to_full": float(-diff_i.sum()), "se_diff": float(np.sqrt(n * diff_i.var(ddof=0))),
         "auroc_in_sample_posterior_mean": BD.auroc(p_c.mean(axis=0), y), "auroc_loo_predictive": BD.auroc(p_loo_gene_c, y)}])
    loo_tab.to_csv(OUT / "loo_comparison.csv", index=False, float_format=FLOAT)

    # prior predictive
    pr = b["prior"]
    eta_p, *_ = linear_predictor(pr, C, X, covs, layers, feats, layer_idx)
    pp = special.expit(eta_p)
    rng = np.random.default_rng([SEED, 18, 0])
    yrep_prior = rng.random(pp.shape) < pp
    prior_auc = np.array([BD.auroc(pp[s], y) for s in range(len(pp))])
    qs = [0.025, 0.25, 0.5, 0.75, 0.975]
    prior_tab = pd.DataFrame(
        [{"quantity": "per-gene prior probability (all draws x genes)", **{f"q{int(1000 * q):04d}": v for q, v in zip(qs, np.quantile(pp, qs))}, "mean": pp.mean()},
         {"quantity": "prior prevalence (share of replicated y = 1 per draw)", **{f"q{int(1000 * q):04d}": v for q, v in zip(qs, np.quantile(yrep_prior.mean(axis=1), qs))}, "mean": yrep_prior.mean()},
         {"quantity": "prior AUROC of the linear predictor against the observed labels", **{f"q{int(1000 * q):04d}": v for q, v in zip(qs, np.quantile(prior_auc, qs))}, "mean": prior_auc.mean()},
         {"quantity": "prior SD of the linear predictor across genes (per draw)", **{f"q{int(1000 * q):04d}": v for q, v in zip(qs, np.quantile(eta_p.std(axis=1), qs))}, "mean": eta_p.std(axis=1).mean()}])
    prior_tab.to_csv(OUT / "prior_predictive.csv", index=False, float_format=FLOAT)
    frac_ext = float(((pp < 0.01) | (pp > 0.99)).mean())

    # posterior predictive checks
    rng = np.random.default_rng([SEED, 18, 1])
    yrep = rng.random(p.shape) < p
    pm = p.mean(axis=0)
    checks = []

    def add(name, mask, group):
        obs = int(y[mask].sum())
        rep = yrep[:, mask].sum(axis=1)
        checks.append({"check": name, "group": group, "n_genes": int(mask.sum()), "observed_intersection": obs,
                       "replicated_mean": rep.mean(), "replicated_q025": np.quantile(rep, 0.025), "replicated_q975": np.quantile(rep, 0.975),
                       "ppp_ge_observed": float((rep >= obs).mean()), "observed_inside_95pct": bool(np.quantile(rep, 0.025) <= obs <= np.quantile(rep, 0.975))})
    add("total number of intersection genes", np.ones(n, bool), "all")
    dec = pd.qcut(pd.Series(pm).rank(method="first"), 10, labels=False).to_numpy()
    for k in range(10):
        add("decile of posterior mean probability", dec == k, f"decile {k + 1}")
    raw = EV.raw_features(pd.Index(d["hgnc_id"]))[0]
    for f, kind in zip(kept["feature"], kept["kind"]):
        if kind == "binary":
            add("carriers of a binary feature", raw[f].fillna(0).to_numpy() == 1, f)
    pq = pd.qcut(d[EV.BIAS], 4, labels=False).to_numpy()
    for k in range(4):
        add("publication-count quartile", pq == k, f"quartile {k + 1}")
    ppc = pd.DataFrame(checks)
    ppc.to_csv(OUT / "posterior_predictive_checks.csv", index=False, float_format=FLOAT)

    # per-gene posteriors
    q = lambda a, v: np.quantile(a, v, axis=0)
    g = pd.DataFrame({"hgnc_id": d["hgnc_id"], "approved_symbol": d["approved_symbol"], "partition": d["partition"], "y_on_scoliosis_list": y,
                      "status": "assessed", "p_mean": pm, "p_sd": p.std(axis=0, ddof=1), "p_q05": q(p, 0.05), "p_q95": q(p, 0.95),
                      "p_refbias_mean": p_ref.mean(axis=0), "p_refbias_q05": q(p_ref, 0.05), "p_refbias_q95": q(p_ref, 0.95),
                      "p_loo_predictive": p_loo_gene, "pareto_k": loo["pareto_k"], "p_covariates_only_mean": p_c.mean(axis=0)})
    g["rank_p_mean"] = g["p_mean"].rank(ascending=False, method="first").astype(int)
    g["rank_p_refbias"] = g["p_refbias_mean"].rank(ascending=False, method="first").astype(int)
    amc = pd.read_parquet(PROCESSED / "harmonized_gene_sets.parquet", columns=["hgnc_id", "approved_symbol", "partition", "in_A", "in_S"])
    ex = amc[amc["in_A"] & ~amc["hgnc_id"].isin(g["hgnc_id"])].sort_values("hgnc_id")
    exr = pd.DataFrame({"hgnc_id": ex["hgnc_id"], "approved_symbol": ex["approved_symbol"], "partition": ex["partition"],
                        "y_on_scoliosis_list": ex["in_S"].astype(int), "status": "not assessed: incomplete M0 covariates"})
    g = pd.concat([g.sort_values("rank_p_mean"), exr], ignore_index=True)
    for c in ("rank_p_mean", "rank_p_refbias"):
        g[c] = g[c].astype("Int64")
    g.to_csv(OUT / "gene_posteriors.csv", index=False, float_format=FLOAT)

    lay_tab = kept.groupby("layer").agg(n_features=("feature", "size"), features=("feature", lambda s: "|".join(s))).reset_index()
    lay_tab["layer_name"] = lay_tab["layer"].map(EV.LAYERS)
    tsum = coef[coef["parameter"].str.startswith("tau[")].set_index("layer")
    for c in ("mean", "median", "q05", "q95"):
        lay_tab[f"tau_{c}"] = lay_tab["layer"].map(tsum[c])
    absent = pd.DataFrame([{"layer": l, "layer_name": EV.LAYERS[l], "n_features": 0, "features": "not assessed in the model: no feature passed the sparsity rule"}
                           for l in meta["layers_without_feature"]])
    pd.concat([lay_tab, absent], ignore_index=True).sort_values("layer").to_csv(OUT / "layer_summary.csv", index=False, float_format=FLOAT)
    ft.to_csv(OUT / "feature_table.csv", index=False, float_format=FLOAT)

    ins = g[g["status"] == "assessed"]
    diag = {
        "statement": NOT_VALIDATION, "negatives_caveat": NOT_NEGATIVE,
        "model": {"likelihood": "y_i ~ Bernoulli(logit^-1(alpha + c_i' gamma + sum_l sum_j beta_lj x_ilj))",
                  "priors": {"alpha": "Normal(0, 1.5)", "gamma_k": "Normal(0, 1)", "beta_lj": "tau_l * b_lj, b_lj ~ Normal(0, 1)",
                             "tau_l": "tau_0 * lambda_l", "lambda_l": "HalfNormal(1)", "tau_0": "HalfNormal(0.5)"},
                  "prior_scale_factor_applied": build["prior_scale_factor"], "study_bias_term": EV.BIAS, "covariates": covs,
                  "layers": {l: kept.loc[kept["layer"] == l, "feature"].tolist() for l in layers},
                  "layers_not_assessed_in_model": meta["layers_without_feature"],
                  "features_dropped": ft.loc[~ft["in_model"], ["feature", "layer", "dropped_reason"]].to_dict("records"),
                  "excluded_by_stopping_rule_R2": ["limb_z_chondrocyte", "limb_z_osteoblast"],
                  "comparison_model": "covariates only: alpha + c_i' gamma"},
        "data": {"n_genes": int(n), "n_intersection": int(y.sum()), "n_amc_only": int(n - y.sum()),
                 "n_amc_genes_not_assessed": int(len(exr)), "design_sha256": build["design_sha256"]},
        "sampler": {"software": "NumPyro NUTS", "environment": build["environment"], "versions": build["versions"], "seed": build["seed"],
                    "prng_keys": build["keys"], "n_chains": n_chains, "n_warmup": build["n_warmup"], "n_draws_per_chain": build["n_draws"],
                    "chain_method": build["chain_method"], "x64": build["x64"],
                    "draws_sha256": {m: build["models"][m]["draws_sha256"] for m in ("full", "cov")}},
        "convergence": {"criteria": {"rhat_lt": RHAT_MAX, "ess_bulk_ge": ESS_MIN, "ess_tail_ge": ESS_MIN, "divergences": 0, "ebfmi_gt": EBFMI_MIN},
                        "full": conv["full"], "covariates_only": conv["cov"]},
        "prior_predictive": {"n_prior_draws": int(len(pr)), "fraction_gene_probabilities_outside_0.01_0.99": frac_ext,
                             "rule": "halve prior scales once if this fraction exceeds 0.20", "rule_triggered": bool(build["prior_scale_factor"] != 1.0),
                             "history_build_stage": build["prior_predictive_history"], "prior_prevalence_mean": float(yrep_prior.mean()),
                             "prior_auroc_median": float(np.median(prior_auc)), "prior_auroc_q025_q975": np.quantile(prior_auc, [0.025, 0.975]).tolist()},
        "posterior_predictive": {"n_checks": int(len(ppc)), "n_observed_outside_95pct": int((~ppc["observed_inside_95pct"]).sum()),
                                 "checks_outside_95pct": ppc.loc[~ppc["observed_inside_95pct"], "group"].tolist(),
                                 "ppp_min": float(ppc["ppp_ge_observed"].min()), "ppp_max": float(ppc["ppp_ge_observed"].max())},
        "loo": {"full": {k: loo[k] for k in ("elpd_loo", "se", "p_loo", "reff")}, "covariates_only": {k: loo_c[k] for k in ("elpd_loo", "se", "p_loo", "reff")},
                "elpd_diff_full_minus_covariates_only": float(diff_i.sum()), "se_diff": float(np.sqrt(n * diff_i.var(ddof=0))),
                "pareto_k_max": {"full": float(loo["pareto_k"].max()), "covariates_only": float(loo_c["pareto_k"].max())},
                "n_pareto_k_gt_0.7": {"full": int((loo["pareto_k"] > 0.7).sum()), "covariates_only": int((loo_c["pareto_k"] > 0.7).sum())},
                "arviz_build_stage": {"full": build["models"]["full"]["arviz"]["loo"], "covariates_only": build["models"]["cov"]["arviz"]["loo"],
                                      "compare": build["arviz_compare"]},
                "caveat": "The cross-fitted M1 score of a gene used the labels of other genes, so leave-one-out is not fully clean for layer L1; "
                          "the comparison is in-catalogue and descriptive, with no p-value."},
        "descriptive_discrimination": {"auroc_in_sample_full": BD.auroc(pm, y), "auroc_loo_predictive_full": BD.auroc(p_loo_gene, y),
                                       "auroc_in_sample_covariates_only": BD.auroc(p_c.mean(axis=0), y),
                                       "auroc_loo_predictive_covariates_only": BD.auroc(p_loo_gene_c, y),
                                       "auroc_reference_bias_posterior": BD.auroc(p_ref.mean(axis=0), y),
                                       "note": "computed on the labels the model was fitted to; not a validation"},
        "posterior_summary": {"study_bias_coefficient_mean": float(gamma[:, covs.index(EV.BIAS)].mean()),
                              "study_bias_coefficient_q05_q95": np.quantile(gamma[:, covs.index(EV.BIAS)], [0.05, 0.95]).tolist(),
                              "tau0_mean": float(full["tau0"].mean()),
                              "n_amc_only_genes_with_p_mean_ge_0.5": int(((ins["partition"] == "amc_only") & (ins["p_mean"] >= 0.5)).sum()),
                              "n_intersection_genes_with_p_mean_lt_0.5": int(((ins["partition"] == "amc_sc_intersection") & (ins["p_mean"] < 0.5)).sum()),
                              "spearman_p_mean_vs_p_refbias": float(ins["p_mean"].rank().corr(ins["p_refbias_mean"].rank()))},
    }
    _dump(diag, OUT / "model_diagnostics.json")
    return diag


def primary_record() -> dict:
    return {"step": "M18", "question": "How large an effect do the null results of M0-M13 still allow, and what does one model combining "
            "the gene-level layers say per AMC gene once study intensity is modelled?",
            "primary_test": "none: M18 adds no new hypothesis test; it re-expresses existing results (bounded nulls) and "
                            "re-describes the catalogue labels with a hierarchical Bayesian model",
            "design_logged_utc": DESIGN_LOGGED_UTC, "n_total": None, "n_by_group": {}, "effect_name": None, "effect": None,
            "ci95": [None, None], "p_value": None, "outcome": "not assessable", "reason_if_not_assessable": "no new test by design",
            "covariate_adjusted": False,
            "caveats": ["M18 is outside the Tier 3 family of primary tests; it contributes no p-value to it.",
                        "TOST p-values of the bounded-null table are per-row re-expressions at alpha 0.05, uncorrected.",
                        NOT_VALIDATION, NOT_NEGATIVE]}


def run() -> dict:
    OUT.mkdir(parents=True, exist_ok=True)
    s1 = part1()
    d2 = part2()
    _dump(primary_record(), OUT / "m18_primary_test.json")
    summ = {"step": "M18", "seed": SEED, "design_logged_utc": DESIGN_LOGGED_UTC, "part1": s1,
            "part2": {"n_genes": d2["data"]["n_genes"], "convergence_criteria_met": {"full": d2["convergence"]["full"]["criteria_met"],
                                                                                    "covariates_only": d2["convergence"]["covariates_only"]["criteria_met"]},
                      "elpd_diff_full_minus_covariates_only": d2["loo"]["elpd_diff_full_minus_covariates_only"], "se_diff": d2["loo"]["se_diff"],
                      "statement": NOT_VALIDATION}}
    _dump(summ, OUT / "m18_summary.json")
    return summ
