"""M18 build stage: NUTS sampling of the hierarchical evidence model (run in conda environment `amcsc-bayes`).

Usage (from the repository root):  python scripts/m18_sample.py [--tag TAG]
Reads  data/processed/m18_design_matrix.parquet, m18_feature_table.csv, m18_design_meta.json  (written by
amc_sc.evidence.write_design in environment `amcsc`).
Writes data/processed/m18_posterior_draws_full.parquet, m18_posterior_draws_cov.parquet, m18_prior_draws_full.parquet,
m18_sampler_build.json.  Model, priors and sampler settings are fixed in CHANGELOG_m18.md section 1.7.
With --tag the outputs get the suffix _TAG (used for the reproducibility check of the build stage).
"""
import argparse
import hashlib
import json
import platform
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import jax
import numpyro
import numpyro.distributions as dist
from numpyro.infer import MCMC, NUTS, Predictive
import arviz as az

numpyro.enable_x64()
ROOT = Path(__file__).resolve().parents[1]
P = ROOT / "data" / "processed"
SEED = 42
N_CHAINS, N_WARMUP, N_DRAWS = 4, 1000, 1000
TARGET_ACCEPT_LADDER = (0.90, 0.95, 0.99)
N_PRIOR = 2000
COVARS = ["z_log_pubmed", "z_log_cds", "z_tau", "z_loeuf"]
PRIOR = {"alpha_sd": 1.5, "gamma_sd": 1.0, "tau0_scale": 0.5, "lambda_scale": 1.0, "b_sd": 1.0}


def model(C, X=None, layer_idx=None, n_layers=0, y=None, scale=1.0):
    alpha = numpyro.sample("alpha", dist.Normal(0.0, PRIOR["alpha_sd"] * scale))
    gamma = numpyro.sample("gamma", dist.Normal(0.0, PRIOR["gamma_sd"] * scale).expand([C.shape[1]]).to_event(1))
    eta = alpha + C @ gamma
    if X is not None:
        tau0 = numpyro.sample("tau0", dist.HalfNormal(PRIOR["tau0_scale"] * scale))
        lam = numpyro.sample("lam", dist.HalfNormal(PRIOR["lambda_scale"]).expand([n_layers]).to_event(1))
        b = numpyro.sample("b", dist.Normal(0.0, PRIOR["b_sd"]).expand([X.shape[1]]).to_event(1))
        eta = eta + X @ ((tau0 * lam)[layer_idx] * b)
    numpyro.sample("y", dist.Bernoulli(logits=eta), obs=y)


def run_nuts(key, kwargs, y):
    """NUTS with the pre-registered target-acceptance ladder; returns (mcmc, target_accept, history)."""
    hist = []
    for ta in TARGET_ACCEPT_LADDER:
        mcmc = MCMC(NUTS(model, target_accept_prob=ta), num_warmup=N_WARMUP, num_samples=N_DRAWS, num_chains=N_CHAINS,
                    chain_method="sequential", progress_bar=False)
        mcmc.run(key, y=y, extra_fields=("diverging", "energy", "accept_prob", "num_steps"), **kwargs)
        ndiv = int(np.asarray(mcmc.get_extra_fields()["diverging"]).sum())
        hist.append({"target_accept": ta, "divergences": ndiv})
        if ndiv == 0:
            break
    return mcmc, ta, hist


def draws_frame(mcmc, names):
    s = mcmc.get_samples(group_by_chain=True)
    ex = mcmc.get_extra_fields(group_by_chain=True)
    nc, nd = np.asarray(s["alpha"]).shape
    cols = {"chain": np.repeat(np.arange(nc), nd), "draw": np.tile(np.arange(nd), nc),
            "diverging": np.asarray(ex["diverging"]).reshape(-1).astype(bool),
            "energy": np.asarray(ex["energy"]).reshape(-1), "accept_prob": np.asarray(ex["accept_prob"]).reshape(-1),
            "num_steps": np.asarray(ex["num_steps"]).reshape(-1).astype(int), "alpha": np.asarray(s["alpha"]).reshape(-1)}
    for site, labels in names.items():
        if site in s:
            a = np.asarray(s[site]).reshape(nc * nd, -1)
            for j, lab in enumerate(labels):
                cols[f"{site}[{lab}]"] = a[:, j]
    if "tau0" in s:
        cols["tau0"] = np.asarray(s["tau0"]).reshape(-1)
    return pd.DataFrame(cols)


def az_summary(mcmc):
    idata = az.from_numpyro(mcmc)
    rhat = az.rhat(idata, method="rank")
    bulk = az.ess(idata, method="bulk")
    tail = az.ess(idata, method="tail")
    flat = lambda ds: {f"{v}{list(i) if i else ''}": float(x) for v in ds.data_vars for i, x in np.ndenumerate(ds[v].values)}
    loo = az.loo(idata, pointwise=True)
    k = np.asarray(loo.pareto_k)
    return idata, {"rhat_max": max(flat(rhat).values()), "ess_bulk_min": min(flat(bulk).values()),
                   "ess_tail_min": min(flat(tail).values()), "rhat": flat(rhat), "ess_bulk": flat(bulk), "ess_tail": flat(tail),
                   "loo": {"elpd_loo": float(loo.elpd_loo), "se": float(loo.se), "p_loo": float(loo.p_loo),
                           "pareto_k_max": float(k.max()), "n_pareto_k_gt_0.7": int((k > 0.7).sum())}}


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main(tag=""):
    sfx = f"_{tag}" if tag else ""
    d = pd.read_parquet(P / "m18_design_matrix.parquet")
    ft = pd.read_csv(P / "m18_feature_table.csv")
    meta = json.loads((P / "m18_design_meta.json").read_text())
    ft = ft[ft["in_model"]]
    xcols = [f"x_{f}" for f in ft["feature"]]
    assert xcols == [c for c in d.columns if c.startswith("x_")], "feature order differs from the design matrix"
    layers = sorted(ft["layer"].unique())
    layer_idx = np.array([layers.index(l) for l in ft["layer"]])
    C, X, y = d[COVARS].to_numpy(float), d[xcols].to_numpy(float), d["y"].to_numpy(int)
    names = {"gamma": COVARS, "lam": layers, "b": list(ft["feature"])}
    full_kw = dict(C=C, X=X, layer_idx=layer_idx, n_layers=len(layers))
    cov_kw = dict(C=C)

    # prior predictive check, with the pre-registered rule (halve the prior scales once if > 20% of p outside [0.01, 0.99])
    scale, prior_hist = 1.0, []
    for attempt in range(2):
        pri = Predictive(model, num_samples=N_PRIOR)(jax.random.PRNGKey(SEED + 2), scale=scale, **full_kw)
        beta = (np.asarray(pri["tau0"])[:, None] * np.asarray(pri["lam"]))[:, layer_idx] * np.asarray(pri["b"])
        eta = np.asarray(pri["alpha"])[:, None] + np.asarray(pri["gamma"]) @ C.T + beta @ X.T
        p = 1.0 / (1.0 + np.exp(-eta))
        frac = float(((p < 0.01) | (p > 0.99)).mean())
        prior_hist.append({"prior_scale_factor": scale, "fraction_p_outside_0.01_0.99": frac})
        if frac <= 0.20:
            break
        scale = 0.5
    pcols = {"draw": np.arange(N_PRIOR), "alpha": np.asarray(pri["alpha"]), "tau0": np.asarray(pri["tau0"])}
    for site, labels in names.items():
        for j, lab in enumerate(labels):
            pcols[f"{site}[{lab}]"] = np.asarray(pri[site])[:, j]
    pd.DataFrame(pcols).to_parquet(P / f"m18_prior_draws_full{sfx}.parquet", index=False)

    out = {"tag": tag, "seed": SEED, "keys": {"full": SEED, "covariates_only": SEED + 1, "prior": SEED + 2},
           "n_chains": N_CHAINS, "n_warmup": N_WARMUP, "n_draws": N_DRAWS, "chain_method": "sequential",
           "prior": PRIOR, "prior_scale_factor": scale, "prior_predictive_history": prior_hist, "n_prior_draws": N_PRIOR,
           "layers": layers, "features": list(ft["feature"]), "covariates": COVARS,
           "design_sha256": meta["design_sha256"], "n_genes": int(len(d)),
           "versions": {"python": platform.python_version(), "numpyro": numpyro.__version__, "jax": jax.__version__,
                        "arviz": az.__version__, "numpy": np.__version__, "pandas": pd.__version__,
                        "platform": platform.platform(), "machine": platform.machine()},
           "environment": "amcsc-bayes", "x64": True, "models": {}}
    idatas = {}
    for name, key, kw in (("full", SEED, {**full_kw, "scale": scale}), ("cov", SEED + 1, {**cov_kw, "scale": scale})):
        mcmc, ta, hist = run_nuts(jax.random.PRNGKey(key), kw, y)
        df = draws_frame(mcmc, names)
        f = P / f"m18_posterior_draws_{name}{sfx}.parquet"
        df.to_parquet(f, index=False)
        idata, summ = az_summary(mcmc)
        idatas[name] = idata
        out["models"][name] = {"target_accept": ta, "target_accept_history": hist,
                               "divergences_per_chain": df.groupby("chain")["diverging"].sum().astype(int).tolist(),
                               "mean_accept_prob_per_chain": df.groupby("chain")["accept_prob"].mean().tolist(),
                               "max_num_steps": int(df["num_steps"].max()), "draws_file": f.name, "draws_sha256": sha(f),
                               "arviz": summ}
    cmp_ = az.compare({"full": idatas["full"], "cov": idatas["cov"]}, ic="loo")
    out["arviz_compare"] = {m: {"rank": int(cmp_.loc[m, "rank"]), "elpd_loo": float(cmp_.loc[m, "elpd_loo"]),
                                "elpd_diff": float(cmp_.loc[m, "elpd_diff"]), "dse": float(cmp_.loc[m, "dse"]),
                                "weight": float(cmp_.loc[m, "weight"])} for m in cmp_.index}
    (P / f"m18_sampler_build{sfx}.json").write_text(json.dumps(out, indent=1, sort_keys=True))
    print(json.dumps({"prior": prior_hist, **{m: {"ta": v["target_accept"], "div": v["divergences_per_chain"],
                                                 "rhat_max": v["arviz"]["rhat_max"], "ess_bulk_min": v["arviz"]["ess_bulk_min"],
                                                 "ess_tail_min": v["arviz"]["ess_tail_min"], "loo": v["arviz"]["loo"]}
                                             for m, v in out["models"].items()}, "compare": out["arviz_compare"]}, indent=1))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="")
    main(ap.parse_args().tag)
