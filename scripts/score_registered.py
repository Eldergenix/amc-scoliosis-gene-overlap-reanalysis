#!/usr/bin/env python
"""Score a registered M29 item on a FUTURE release or report.  Standalone: numpy, scipy, pandas (pyarrow for parquet).

Usage
  python score_registered.py --list [--rules scoring_rules.csv]
  python score_registered.py ITEM_ID --config inputs.json [--rules scoring_rules.csv] [--out result.json]

``inputs.json`` maps the input names of the item's rule type (see INPUTS below) to file paths.  The fixed parameters of
each item are read from ``scoring_rules.csv`` (column ``params``), never from the command line.  Verdicts: 'confirmed',
'refuted', 'not assessable' (with a reason).  Run it only on data released or published after the registration freeze
(2026-12-01); the script checks the dates it is given but cannot check where data came from.

The Firth, van Elteren and cell functions are copies of amc_sc.firthx / amc_sc.burden (post-M28 repository) so that the
registration package runs without the repository; tests/test_m29.py checks that they give identical numbers.
Nothing here is clinical guidance.
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize
from scipy import stats as st
from scipy.special import expit

ALPHA = 0.05
FREEZE_DATE = "2026-12-01"
CHI2_95_1DF = float(st.chi2.ppf(0.95, 1))
P_MIN, P_MAX = 1e-300, 1.0 - 1e-16

INPUTS = {
    "release_auroc_hpo": ["ranking_csv", "g2p", "obo", "release_tag", "release_published_utc",
                          "(optional) r0_g2p", "(optional) r0_obo",
                          "(optional, secondary) depth_g2p + depth_obo = genes_to_phenotype.txt and hp.obo of v2026-09-01"],
    "release_firth_cg": ["completeness", "assertions", "hmd", "r25_list", "r25_exclusion_list", "covariates",
                         "specificity", "gene_sets", "release_name", "release_readme_date",
                         "(optional, secondary) mp_obo = MP ontology current at scoring"],
    "release_firth_m17": ["completeness", "assertions", "alliance", "r25_list", "r25_exclusion_list",
                          "gene_covariates", "release_name", "release_readme_date"],
    "van_elteren_calibrated": ["burden", "covariates", "gene_sets", "n_cases", "release_date",
                               "(one of) control_cases_csv [record_id, n_cases, excluded_spine_code] + "
                               "control_burden_dir/<record_id>.csv, or control_thetas_json {thetas: [...]}",
                               "(optional, secondary) burden_missense, burden_synonymous, gene_covariates (M0)"],
}
MEASUREMENT_INPUT = "data_csv plus publication_date (YYYY-MM-DD)"


# ============================================================================================ Firth (copy of firthx)
class FirthNotConverged(RuntimeError):
    pass


def penalized_loglik(X, s, n, beta):
    pi = expit(X @ beta)
    w = n * pi * (1 - pi)
    sign, logdet = np.linalg.slogdet((X.T * w) @ X)
    if sign <= 0:
        return -np.inf
    eps = 1e-300
    return float(np.sum(s * np.log(pi + eps) + (n - s) * np.log(1 - pi + eps)) + 0.5 * logdet)


def firth_fit(X, s, n=None, fixed=None, max_iter=500, tol=1e-10):
    X = np.asarray(X, float)
    s = np.asarray(s, float)
    n = np.ones_like(s) if n is None else np.asarray(n, float)
    fixed = dict(fixed or {})
    p = X.shape[1]
    free = np.array([j for j in range(p) if j not in fixed], dtype=int)
    beta = np.zeros(p)
    for j, v in fixed.items():
        beta[j] = v
    pll = penalized_loglik(X, s, n, beta)
    if not np.isfinite(pll):
        raise FirthNotConverged("singular information matrix at the starting value")
    for it in range(1, max_iter + 1):
        pi = expit(X @ beta)
        w = n * pi * (1 - pi)
        info = (X.T * w) @ X
        inv = np.linalg.inv(info)
        h = np.einsum("ij,jk,ik->i", X, inv, X) * w
        score = X.T @ (s - n * pi + h * (0.5 - pi))
        if len(free) == 0:
            break
        step = np.zeros(p)
        step[free] = np.linalg.solve(info[np.ix_(free, free)], score[free])
        mx = np.abs(step).max()
        if mx > 5:
            step *= 5 / mx
        for _ in range(40):
            new = penalized_loglik(X, s, n, beta + step)
            if new >= pll - 1e-12:
                break
            step = step / 2
        beta = beta + step
        pll = penalized_loglik(X, s, n, beta)
        if np.abs(step).max() < tol:
            break
    else:
        raise FirthNotConverged("Firth logistic regression did not converge")
    pi = expit(X @ beta)
    info = (X.T * (n * pi * (1 - pi))) @ X
    return {"beta": beta, "cov": np.linalg.inv(info), "pll": pll, "n_iter": it}


def profile_ci(X, s, n, j, fit=None, level_chi2=CHI2_95_1DF):
    fit = fit or firth_fit(X, s, n)
    bhat, se = fit["beta"][j], float(np.sqrt(fit["cov"][j, j]))

    def g(b):
        return 2 * (fit["pll"] - firth_fit(X, s, n, fixed={j: b})["pll"]) - level_chi2

    out = []
    for sign in (-1.0, 1.0):
        lo, width = bhat, se
        for _ in range(60):
            hi = lo + sign * width
            if g(hi) > 0:
                break
            lo, width = hi, width * 2
        else:
            raise FirthNotConverged("profile interval could not be bracketed")
        a, b = (hi, lo) if sign < 0 else (lo, hi)
        out.append(float(optimize.brentq(g, a, b, xtol=1e-10, rtol=1e-12)))
    return out[0], out[1]


def plrt(X, s, n, cols, fit=None):
    fit = fit or firth_fit(X, s, n)
    null = firth_fit(X, s, n, fixed={j: 0.0 for j in cols})
    lr = max(0.0, 2 * (fit["pll"] - null["pll"]))
    return {"lr": float(lr), "df": len(cols), "p": float(st.chi2.sf(lr, len(cols)))}


def one_sided(p_two: float, beta: float, positive: bool) -> float:
    """One-sided p from a two-sided PLRT p: p/2 if the estimate is in the predicted direction, else 1 - p/2."""
    right = beta > 0 if positive else beta < 0
    return p_two / 2 if right else 1 - p_two / 2


def firth_term(X: np.ndarray, s, n, j: int, positive: bool, ci: bool = True) -> dict:
    fit = firth_fit(X, s, n)
    r = plrt(X, s, n, [j], fit)
    b = float(fit["beta"][j])
    out = {"beta": b, "se_wald": float(np.sqrt(fit["cov"][j, j])), "odds_ratio": float(np.exp(b)),
           "p_two_sided": r["p"], "p_one_sided": one_sided(r["p"], b, positive)}
    if ci:
        lo, hi = profile_ci(X, s, n, j, fit)
        out.update({"ci95_low": float(np.exp(lo)), "ci95_high": float(np.exp(hi))})
    return out


def zs(v) -> np.ndarray:
    v = np.asarray(v, float)
    return (v - v.mean()) / v.std(ddof=0)


def m0_design(df: pd.DataFrame, cds="cds_length", loeuf="LOEUF", pubmed="pubmed_count") -> pd.DataFrame:
    """Copy of amc_sc.m0.design: complete cases, z-scored log10 CDS, log10(1 + publications), tau, LOEUF."""
    d = df.dropna(subset=[cds, loeuf, pubmed, "gtex_tau"]).copy()
    raw = {"z_log_cds": np.log10(d[cds].astype(float)), "z_log_pubmed": np.log10(1 + d[pubmed].astype(float)),
           "z_tau": d["gtex_tau"].astype(float), "z_loeuf": d[loeuf].astype(float)}
    for k, v in raw.items():
        d[k] = (v - v.mean()) / v.std(ddof=0)
    d["const"] = 1.0
    return d


COVARS = ["z_log_cds", "z_log_pubmed", "z_tau", "z_loeuf"]


def verdict(confirmed: bool, assessable: bool = True, reason: str = "") -> dict:
    if not assessable:
        return {"verdict": "not assessable", "reason": reason}
    return {"verdict": "confirmed" if confirmed else "refuted", "reason": reason}


def na(reason: str, **extra) -> dict:
    return {"verdict": "not assessable", "reason": reason, **extra}


# ============================================================================== measurement rules (Group B items)
def _binom_frame(df: pd.DataFrame) -> pd.DataFrame:
    """Accept per-unit rows (column y) or aggregated rows (events, n)."""
    d = df.copy()
    if "y" in d.columns:
        d["events"], d["n"] = d["y"].astype(float), 1.0
    return d.astype({"events": float, "n": float})


def _counts_ok(d: pd.DataFrame, p: dict, xcol: str = "x") -> str:
    groups = d.groupby(xcol)["n"].sum()
    ev, tot = d["events"].sum(), d["n"].sum()
    mg, mpg = p.get("min_groups", 1), p.get("min_per_group", 0)
    if len(groups) < mg:
        return f"{len(groups)} distinct levels < {mg}"
    if mg >= 2 and (groups < mpg).any():
        return f"a level has fewer than {mpg} units"
    if mg <= 1 and tot < mpg:              # min_groups == 1: one pooled set, the per-group minimum applies to the total
        return f"{int(tot)} units < {mpg}"
    if tot < p.get("min_n", 0):
        return f"{int(tot)} units < {p['min_n']}"
    if ev < p.get("min_events", 0) or tot - ev < p.get("min_nonevents", 0):
        return f"events {int(ev)} / non-events {int(tot - ev)} below the minimum"
    return ""


def trend_logistic(df: pd.DataFrame, p: dict) -> dict:
    d = _binom_frame(df)
    bad = _counts_ok(d, p)
    if bad:
        return na(bad)
    X = np.column_stack([np.ones(len(d)), d["x"].to_numpy(float)])
    r = firth_term(X, d["events"], d["n"], 1, positive=p.get("direction", "positive") == "positive", ci=False)
    return {**verdict(r["p_one_sided"] < ALPHA), **r, "n": int(d["n"].sum()), "events": int(d["events"].sum())}


def u_shape(df: pd.DataFrame, p: dict) -> dict:
    """Lind-Mehlum two-slopes test on a Firth logistic quadratic: slope(xmin) < 0 and slope(xmax) > 0."""
    d = _binom_frame(df)
    bad = _counts_ok(d, p)
    x = d["x"].to_numpy(float)
    if not bad and "min_span_factor" in p and np.exp(x.max() - x.min()) < p["min_span_factor"]:
        bad = f"span factor {np.exp(x.max() - x.min()):.3g} < {p['min_span_factor']}"
    if not bad and (len(np.unique(x[x < 0])) < p.get("min_below", 0) or len(np.unique(x[x > 0])) < p.get("min_above", 0)):
        bad = "too few levels below or above zero"
    if bad:
        return na(bad)
    c = x.mean()
    X = np.column_stack([np.ones(len(d)), x - c, (x - c) ** 2])
    fit = firth_fit(X, d["events"], d["n"])
    b, V = fit["beta"], fit["cov"]
    out = {}
    for tag, x0, lower in (("min", x.min(), True), ("max", x.max(), False)):
        g = np.array([0.0, 1.0, 2.0 * (x0 - c)])
        slope, se = float(g @ b), float(np.sqrt(g @ V @ g))
        z = slope / se
        out[f"slope_at_{tag}"], out[f"p_slope_{tag}"] = slope, float(st.norm.cdf(z) if lower else st.norm.sf(z))
    pu = max(out["p_slope_min"], out["p_slope_max"])
    return {**verdict(pu < ALPHA), **out, "p_U": pu, "quadratic": float(b[2]), "n": int(d["n"].sum()),
            "events": int(d["events"].sum())}


def logistic_slope_threshold(df: pd.DataFrame, p: dict) -> dict:
    d = _binom_frame(df)
    bad = _counts_ok(d, p)
    if bad:
        return na(bad)
    X = np.column_stack([np.ones(len(d)), d["x"].to_numpy(float)])
    fit = firth_fit(X, d["events"], d["n"])
    b, se = float(fit["beta"][1]), float(np.sqrt(fit["cov"][1, 1]))
    pv = float(st.norm.cdf((b - p["slope_threshold"]) / se))           # H1: b < threshold (negative)
    return {**verdict(pv < ALPHA), "slope": b, "se_wald": se, "p_one_sided": pv,
            "d90_over_d10": float(np.exp(2 * np.log(9) / abs(b))) if b != 0 else float("inf")}


def logistic_coef_difference(df: pd.DataFrame, p: dict) -> dict:
    d = df.copy()
    if "n_measures" in d.columns:
        d = d[d["n_measures"] >= p.get("min_measures", 0)]
    ev = d["y"].sum()
    if len(d) < p["min_n"] or ev < p["min_events"] or len(d) - ev < p["min_nonevents"]:
        return na(f"n {len(d)}, events {int(ev)} below the minimum")
    X = np.column_stack([np.ones(len(d)), zs(d["slow"]), zs(d["fast"])])
    fit = firth_fit(X, d["y"].to_numpy(float))
    g = np.array([0.0, 1.0, -1.0])
    diff, se = float(g @ fit["beta"]), float(np.sqrt(g @ fit["cov"] @ g))
    pv = float(st.norm.sf(diff / se))
    return {**verdict(pv < ALPHA), "b_slow": float(fit["beta"][1]), "b_fast": float(fit["beta"][2]),
            "difference": diff, "se": se, "p_one_sided": pv, "n": int(len(d))}


def threshold_response(df: pd.DataFrame, p: dict) -> dict:
    d = _binom_frame(df).groupby("level", as_index=False)[["events", "n"]].sum().sort_values("level")
    levels = d.loc[d["level"] > 0, "level"]
    if 0 not in set(d["level"]) or len(levels) < p["min_levels"]:
        return na("control or perturbation levels missing")
    if (d["n"] < p["min_per_group"]).any() or d["events"].sum() < p["min_events"]:
        return na("group size or event count below the minimum")
    X = np.column_stack([np.ones(len(d)), d["level"].to_numpy(float)])
    a = firth_term(X, d["events"], d["n"], 1, positive=True, ci=False)
    lo, ctl = d[d["level"] == levels.min()].iloc[0], d[d["level"] == 0].iloc[0]
    pb = float(st.fisher_exact([[lo.events, lo.n - lo.events], [ctl.events, ctl.n - ctl.events]],
                               alternative="greater")[1])
    ok = a["p_one_sided"] < ALPHA and pb >= ALPHA
    return {**verdict(ok), "p_trend_one_sided": a["p_one_sided"], "p_lowest_vs_control": pb}


def two_group_fisher(df: pd.DataFrame, p: dict) -> dict:
    d = df.groupby("group")[["events", "n"]].sum()
    hi, lo = p["higher_group"], p["lower_group"]
    if hi not in d.index or lo not in d.index:
        return na("a group is missing")
    if (d.loc[[hi, lo], "n"] < p["min_per_group"]).any() or d.loc[[hi, lo], "events"].sum() < p["min_events"]:
        return na("group size or event count below the minimum")
    t = [[d.loc[hi, "events"], d.loc[hi, "n"] - d.loc[hi, "events"]],
         [d.loc[lo, "events"], d.loc[lo, "n"] - d.loc[lo, "events"]]]
    orr, pv = st.fisher_exact(t, alternative="greater")
    return {**verdict(pv < ALPHA), "p_one_sided": float(pv), "odds_ratio": float(orr), "table": t}


def mh_stratified(df: pd.DataFrame, p: dict, exposed: str = "exposed", reference: str = "reference") -> dict:
    """Cochran-Mantel-Haenszel over strata (no continuity correction), one-sided H1: common OR > 1."""
    keep, num, den, dev, var, orn, ord_ = [], 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
    for s, g in df.groupby("stratum"):
        g = g.set_index("group")
        if exposed not in g.index or reference not in g.index:
            continue
        a, n1 = float(g.loc[exposed, "events"]), float(g.loc[exposed, "n"])
        c, n0 = float(g.loc[reference, "events"]), float(g.loc[reference, "n"])
        if min(n1, n0) < p["min_per_group_in_stratum"]:
            continue
        b, dd, N, m1 = n1 - a, n0 - c, n1 + n0, a + c
        keep.append(s)
        dev += a - n1 * m1 / N
        var += n1 * n0 * m1 * (N - m1) / (N ** 2 * (N - 1))
        orn += a * dd / N
        ord_ += b * c / N
        num += m1
    if not keep or num < p["min_events"] or var <= 0:
        return na("no stratum meets the minimum, or too few events")
    z = dev / np.sqrt(var)
    pv = float(st.norm.sf(z))
    return {**verdict(pv < ALPHA), "z": float(z), "p_one_sided": pv,
            "mh_odds_ratio": float(orn / ord_) if ord_ > 0 else float("inf"), "strata_used": len(keep)}


def binomial_proportion(df: pd.DataFrame, p: dict) -> dict:
    d = _binom_frame(df)
    k, n = int(d["events"].sum()), int(d["n"].sum())
    if n < p["min_n"]:
        return na(f"{n} units < {p['min_n']}")
    r = st.binomtest(k, n, p["p0"], alternative=p["alternative"])
    return {**verdict(r.pvalue < ALPHA), "k": k, "n": n, "share": k / n, "p_one_sided": float(r.pvalue)}


def existence_count(df: pd.DataFrame, p: dict) -> dict:
    k, n = int(df["events"].sum()), int(df["n"].sum())
    if n < p["min_n"]:
        return na(f"{n} curved animals < {p['min_n']}")
    return {**verdict(k >= 1), "late_onset": k, "curved": n}


def interval_vs_threshold(df: pd.DataFrame, p: dict) -> dict:
    sub, ignored = {}, []
    for _, r in df.iterrows():
        lab = str(r["label"])
        if lab not in p["labels"]:
            ignored.append(lab)
            continue
        side = p.get("side_by_label", {}).get(lab, p.get("side"))
        thr = p["threshold"]
        if side == "below":
            v = "confirmed" if r["ci_high"] < thr else ("refuted" if r["ci_low"] >= thr else "not assessable")
        else:
            v = "confirmed" if r["ci_low"] > thr else ("refuted" if r["ci_high"] <= thr else "not assessable")
        sub[lab] = {"estimate": float(r["estimate"]), "ci_low": float(r["ci_low"]), "ci_high": float(r["ci_high"]),
                    "side": side, "threshold": thr, "verdict": v}
    if not sub:
        return na("no measured substitution of the registered list", ignored=ignored)
    vs = [s["verdict"] for s in sub.values()]
    if "refuted" in vs:
        out = verdict(False)
    elif all(v == "confirmed" for v in vs):
        out = verdict(True)
    else:
        out = na("inconclusive: an interval contains the threshold")
    return {**out, "per_label": sub, "ignored": ignored}


def ols_interaction(df: pd.DataFrame, p: dict) -> dict:
    d = df.copy()
    if p.get("x1_range"):
        lo, hi = p["x1_range"]
        d = d[(d["x1"] >= lo) & (d["x1"] < hi)]
    if len(d) < p["min_n"]:
        return na(f"{len(d)} units < {p['min_n']}")
    X = np.column_stack([np.ones(len(d)), d["x1"], d["x2"], d["x1"] * d["x2"]]).astype(float)
    y = d["y"].to_numpy(float)
    XtXi = np.linalg.inv(X.T @ X)
    b = XtXi @ X.T @ y
    e = y - X @ b
    h = np.einsum("ij,jk,ik->i", X, XtXi, X)
    V = XtXi @ (X.T * (e / (1 - h)) ** 2) @ X @ XtXi                          # HC3
    t = b[3] / np.sqrt(V[3, 3])
    pv = float(st.t.sf(t, len(d) - X.shape[1]))
    return {**verdict(pv < ALPHA), "interaction": float(b[3]), "se_hc3": float(np.sqrt(V[3, 3])),
            "slope_x1": float(b[1]), "p_one_sided": pv, "n": int(len(d))}


MEASUREMENT_RULES = {"trend_logistic": trend_logistic, "u_shape": u_shape, "mh_stratified": mh_stratified,
                     "binomial_proportion": binomial_proportion, "two_group_fisher": two_group_fisher,
                     "logistic_slope_threshold": logistic_slope_threshold,
                     "logistic_coef_difference": logistic_coef_difference, "threshold_response": threshold_response,
                     "existence_count": existence_count, "ols_interaction": ols_interaction,
                     "interval_vs_threshold": interval_vs_threshold}


# ======================================================================================== ontology and AUROC
def obo_closure(path, root: str) -> tuple[set, dict]:
    """is_a closure of ``root`` and the alt_id map of an OBO file (kit parser semantics)."""
    txt = Path(path).read_text()
    ch, alt = {}, {}
    prefix = root.split(":")[0]
    for blk in txt.split("\n[Term]\n")[1:]:
        blk = blk.split("\n[Typedef]")[0]
        m = re.search(rf"^id: ({prefix}:\d+)", blk, re.M)
        if not m:
            continue
        tid = m.group(1)
        for a in re.findall(rf"^alt_id: ({prefix}:\d+)", blk, re.M):
            alt[a] = tid
        for par in re.findall(rf"^is_a: ({prefix}:\d+)", blk, re.M):
            ch.setdefault(par, set()).add(tid)
    out, stack = {root}, [root]
    while stack:
        for c in ch.get(stack.pop(), ()):
            if c not in out:
                out.add(c)
                stack.append(c)
    return out, alt


def hpo_genes_with(g2p_path, obo_path, root="HP:0002650") -> tuple[set, int]:
    """NCBI Gene IDs (str) with >= 1 retained row in the closure of ``root`` (absent-frequency rows dropped)."""
    branch, alt = obo_closure(obo_path, root)
    g = pd.read_csv(g2p_path, sep="\t", dtype=str, comment=None)
    g["hpo_id"] = g["hpo_id"].map(lambda x: alt.get(x, x))
    fq = g["frequency"].fillna("-")
    g = g[~(fq.str.match(r"^0/\d+$") | (fq == "HP:0040285"))]
    return set(g.loc[g["hpo_id"].isin(branch), "ncbi_gene_id"].astype(str)), len(branch)


def auroc(score, y) -> float:
    score, y = np.asarray(score, float), np.asarray(y, int)
    r = st.rankdata(score)
    n1, n0 = y.sum(), len(y) - y.sum()
    return float((r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def stratified_bootstrap_auc(score, y, n_boot=2000, seed=42) -> tuple[float, float]:
    rng = np.random.default_rng(seed)
    score, y = np.asarray(score, float), np.asarray(y, int)
    i1, i0 = np.flatnonzero(y == 1), np.flatnonzero(y == 0)
    vals = np.empty(n_boot)
    for b in range(n_boot):
        idx = np.concatenate([rng.choice(i1, len(i1)), rng.choice(i0, len(i0))])
        vals[b] = auroc(score[idx], y[idx])
    lo, hi = np.quantile(vals, [0.025, 0.975])
    return float(lo), float(hi)


def _entrez(s: pd.Series) -> pd.Series:
    return s.astype(str).str.replace(r"\.0$", "", regex=True)


def count_events_hpo(cfg: dict) -> dict:
    """Look rule of D-HPO-FWD: events from gene IDs only (the score column is not read)."""
    rk = pd.read_csv(cfg["ranking_csv"], usecols=["hgnc_id", "entrez_id"], dtype=str)
    gains, nb = hpo_genes_with(cfg["g2p"], cfg["obo"])
    scored = rk
    if cfg.get("r0_g2p"):
        prior, _ = hpo_genes_with(cfg["r0_g2p"], cfg["r0_obo"])
        scored = rk[~_entrez(rk["entrez_id"]).isin(prior)]
    y = _entrez(scored["entrez_id"]).isin(gains)
    return {"n_scored": int(len(scored)), "events": int(y.sum()), "branch_terms": nb}


def release_auroc_hpo(cfg: dict, p: dict) -> dict:
    if str(cfg.get("release_published_utc", ""))[:10] <= FREEZE_DATE:
        return na("scoring release not published after the freeze")
    rk = pd.read_csv(cfg["ranking_csv"], dtype={"hgnc_id": str, "entrez_id": str})
    gains, nb = hpo_genes_with(cfg["g2p"], cfg["obo"], p["scoliosis_root"])
    removed = 0
    if cfg.get("r0_g2p"):
        prior, _ = hpo_genes_with(cfg["r0_g2p"], cfg["r0_obo"], p["scoliosis_root"])
        keep = ~_entrez(rk["entrez_id"]).isin(prior)
        removed, rk = int((~keep).sum()), rk[keep]
    y = _entrez(rk["entrez_id"]).isin(gains).astype(int).to_numpy()
    ev = int(y.sum())
    base = {"release": cfg.get("release_tag"), "branch_terms": nb, "n_scored": int(len(y)), "events": ev,
            "removed_annotated_in_R0": removed}
    if ev < p["min_events"] or len(y) - ev < p["min_nonevents"]:
        return na("fewer than the minimum events or non-events", **base)
    s = rk["score"].to_numpy(float)
    u = st.mannwhitneyu(s[y == 1], s[y == 0], alternative="greater", method="asymptotic", use_continuity=False)
    a = auroc(s, y)
    lo, hi = stratified_bootstrap_auc(s, y, p["n_boot"], p["seed"])
    sec = {"top50": int(y[np.argsort(-s, kind="stable")][:50].sum()),
           "top100": int(y[np.argsort(-s, kind="stable")][:100].sum()),
           "top200": int(y[np.argsort(-s, kind="stable")][:200].sum())}
    sec["auprc"], sec["prevalence"] = average_precision(s, y), float(y.mean())
    if "scoliosis_rows_only_absent_2026" in rk.columns:
        m = ~rk["scoliosis_rows_only_absent_2026"].astype(str).str.lower().isin(["true", "1"]).to_numpy()
        if y[m].sum() > 0 and (1 - y[m]).sum() > 0:
            sec["auroc_absent_only_removed"] = auroc(s[m], y[m])
    if "in_2022_training_universe" in rk.columns:
        m = rk["in_2022_training_universe"].astype(str).str.lower().isin(["true", "1"]).to_numpy()
        for tag, mm in (("auroc_in_2022_training_universe", m), ("auroc_outside_2022_training_universe", ~m)):
            if y[mm].sum() > 0 and (1 - y[mm]).sum() > 0:
                sec[tag] = auroc(s[mm], y[mm])
    if cfg.get("depth_g2p") and cfg.get("depth_obo"):
        dep = annotation_depth(cfg["depth_g2p"], cfg["depth_obo"])
        dv = np.log10(1 + _entrez(rk["entrez_id"]).map(dep).fillna(0).to_numpy(float))
        sec["depth_comparison"] = paired_auc_difference(s, dv, y, p["n_boot"], p["seed"])
    return {**verdict(u.pvalue < ALPHA), **base, "auroc": a, "ci95": [lo, hi], "p_one_sided": float(u.pvalue),
            "secondary": sec}


def average_precision(score, y) -> float:
    o = np.argsort(-np.asarray(score, float), kind="stable")
    yy = np.asarray(y, int)[o]
    prec = np.cumsum(yy) / np.arange(1, len(yy) + 1)
    return float((prec * yy).sum() / yy.sum())


def annotation_depth(g2p_path, obo_path) -> dict:
    """NCBI Gene ID -> number of distinct phenotypic-abnormality terms (HP:0000118 closure), absent rows dropped."""
    branch, alt = obo_closure(obo_path, "HP:0000118")
    g = pd.read_csv(g2p_path, sep="\t", dtype=str)
    g["hpo_id"] = g["hpo_id"].map(lambda x: alt.get(x, x))
    fq = g["frequency"].fillna("-")
    g = g[~(fq.str.match(r"^0/\d+$") | (fq == "HP:0040285")) & g["hpo_id"].isin(branch) & (g["hpo_id"] != "HP:0000118")]
    return g.groupby(g["ncbi_gene_id"].astype(str))["hpo_id"].nunique().to_dict()


def paired_auc_difference(s1, s2, y, n_boot=2000, seed=42) -> dict:
    """AUROC(s1) - AUROC(s2) with a paired bootstrap stratified by class; one-sided p = (1 + #{d* <= 0})/(B + 1)."""
    rng = np.random.default_rng(seed)
    s1, s2, y = np.asarray(s1, float), np.asarray(s2, float), np.asarray(y, int)
    i1, i0 = np.flatnonzero(y == 1), np.flatnonzero(y == 0)
    d = np.empty(n_boot)
    for b in range(n_boot):
        idx = np.concatenate([rng.choice(i1, len(i1)), rng.choice(i0, len(i0))])
        d[b] = auroc(s1[idx], y[idx]) - auroc(s2[idx], y[idx])
    lo, hi = np.quantile(d, [0.025, 0.975])
    return {"auroc_frozen": auroc(s1, y), "auroc_depth": auroc(s2, y), "difference": auroc(s1, y) - auroc(s2, y),
            "ci95": [float(lo), float(hi)], "p_one_sided": float((1 + (d <= 0).sum()) / (n_boot + 1))}


# ============================================================================================ IMPC (CG, M17)
def _is_xray(name) -> bool:
    return isinstance(name, str) and name.strip().lower().startswith("x-ray")


def xray_done_ids(completeness: pd.DataFrame, exact: bool = False) -> set:
    """MGI IDs with a successful X-ray procedure: any spelling starting with 'x-ray' (M17 rule) or, with
    ``exact``, a procedure named exactly 'X-ray' (the rule that reproduces the frozen CG release-25.0 list)."""
    if exact:
        f = lambda s: "X-ray" in [x.strip() for x in s.split("|")]
    else:
        f = lambda s: any(_is_xray(x) for x in s.split("|"))
    done = completeness["Procedure Name: Successful"].fillna("").map(f)
    return set(completeness.loc[done, "Gene Accession Id"].dropna())


def r25_excluded(cfg: dict) -> set:
    """Genes X-rayed in release 25.0 under either rule (frozen CG list and the M29 any-spelling list)."""
    out = set(pd.read_csv(cfg["r25_list"], dtype=str)["mgi_id"])
    return out | set(pd.read_csv(cfg["r25_exclusion_list"], dtype=str)["mgi_id"])


def spine_call_ids(assertions: pd.DataFrame, mp_terms, xray_only: bool) -> set:
    a = assertions[assertions["mp_term_id"].isin(set(mp_terms))]
    if xray_only:
        a = a[a["procedure_name"].map(_is_xray)]
    return set(a["marker_accession_id"].dropna())


def read_completeness(path) -> pd.DataFrame:
    return pd.read_csv(path, dtype=str, usecols=["Gene Accession Id", "Procedure Name: Successful"])


def read_assertions(path) -> pd.DataFrame:
    return pd.read_csv(path, dtype=str, usecols=["marker_accession_id", "procedure_name", "mp_term_id"])


def one_to_one_hmd(path) -> pd.DataFrame:
    """Kit rule: HMD_HumanPhenotype.rpt columns 0-3; Entrez and MGI IDs each with exactly one partner."""
    h = pd.read_csv(path, sep="\t", header=None, dtype=str, usecols=[0, 1, 2, 3],
                    names=["hsym", "entrez_id", "msym", "mgi_id"]).apply(lambda s: s.str.strip())
    h = h.dropna(subset=["entrez_id", "mgi_id"]).drop_duplicates(["entrez_id", "mgi_id"])
    return h[(h.groupby("entrez_id").mgi_id.transform("nunique") == 1)
             & (h.groupby("mgi_id").entrez_id.transform("nunique") == 1)]


def alliance_pairs(path) -> pd.DataFrame:
    """M17 rule: distinct (mgi_id, hgnc_id) pairs of HGNC_AllianceHomology.rpt."""
    df = pd.read_csv(path, sep="\t", dtype=str, index_col=False)
    df = df.rename(columns={"MGI Accession ID": "mgi_id", "HGNC ID": "hgnc_id"})[["mgi_id", "hgnc_id"]].dropna()
    df["hgnc_id"] = df["hgnc_id"].str.split("|")
    df = df.explode("hgnc_id")
    df["hgnc_id"] = df["hgnc_id"].str.strip()
    df = df[df["hgnc_id"].str.fullmatch(r"HGNC:\d+") & df["mgi_id"].str.fullmatch(r"MGI:\d+")]
    return df.drop_duplicates().sort_values(["hgnc_id", "mgi_id"]).reset_index(drop=True)


def _new_release_ok(cfg: dict) -> str:
    m = re.fullmatch(r"release-(\d+)\.(\d+)", str(cfg.get("release_name", "")))
    if not m or (int(m.group(1)), int(m.group(2))) <= (25, 0):
        return "release is not later than 25.0"
    if str(cfg.get("release_readme_date", ""))[:10] <= FREEZE_DATE:
        return "release README not dated after the freeze"
    return ""


def cg_frame(cfg: dict, p: dict, xray_only: bool = False, exact: bool = False) -> pd.DataFrame:
    new = xray_done_ids(read_completeness(cfg["completeness"]), exact=exact) - r25_excluded(cfg)
    calls = spine_call_ids(read_assertions(cfg["assertions"]), p["mp_terms"], xray_only)
    o = one_to_one_hmd(cfg["hmd"])
    o = o[o["mgi_id"].isin(new)]
    cov = pd.read_parquet(cfg["covariates"])
    cov["entrez_id"] = _entrez(cov["entrez_id"])
    d = o.merge(cov, on="entrez_id", how="inner")
    d = d[d["locus_group"] == "protein-coding gene"]
    gs = pd.read_parquet(cfg["gene_sets"])[["hgnc_id", "in_A", "in_S"]]
    d = d.merge(gs, on="hgnc_id", how="left")
    d = d[~(d["in_A"].astype("boolean").fillna(False).astype(bool) | d["in_S"].astype("boolean").fillna(False).astype(bool))]
    sp = pd.read_parquet(cfg["specificity"], columns=["ensembl_gene_id", "limb_z_chondrocyte"])
    d = d.merge(sp, on="ensembl_gene_id", how="inner").dropna(subset=["limb_z_chondrocyte"])
    d = m0_design(d.drop_duplicates("hgnc_id"))
    d["y"] = d["mgi_id"].isin(calls).astype(float)
    return d


def release_firth_cg(cfg: dict, p: dict) -> dict:
    bad = _new_release_ok(cfg)
    if bad:
        return na(bad)
    d = cg_frame(cfg, p)
    ev = int(d["y"].sum())
    base = {"release": cfg["release_name"], "n": int(len(d)), "events": ev}
    if ev < p["min_events"]:
        return na(f"{ev} events < {p['min_events']}", **base)
    X = np.column_stack([np.ones(len(d)), zs(d["limb_z_chondrocyte"])] + [d[c].to_numpy(float) for c in COVARS])
    r = firth_term(X, d["y"].to_numpy(float), None, 1, positive=True)
    sec, variants = {}, [("cg_literal_exact_xray_universe", p, {"exact": True}),
                         ("calls_xray_procedures_only", p, {"xray_only": True})]
    if cfg.get("mp_obo"):
        closure, _ = obo_closure(cfg["mp_obo"], "MP:0004174")
        sec["mp_closure_at_scoring"] = sorted(closure)
        if set(closure) != set(p["mp_terms"]):
            variants.append(("mp_closure_at_scoring_terms", {**p, "mp_terms": sorted(closure)}, {}))
    for tag, pp, kw in variants:
        s = cg_frame(cfg, pp, **kw)
        if s["y"].sum() >= 2 and len(s) > 10:
            Xs = np.column_stack([np.ones(len(s)), zs(s["limb_z_chondrocyte"])] + [s[c].to_numpy(float) for c in COVARS])
            sec[tag] = {"n": int(len(s)), "events": int(s["y"].sum()),
                        **firth_term(Xs, s["y"].to_numpy(float), None, 1, positive=True, ci=False)}
        else:
            sec[tag] = {"n": int(len(s)), "events": int(s["y"].sum()), "note": "too few events to fit"}
    return {**verdict(r["p_one_sided"] < ALPHA), **base, **r, "secondary": sec}


def m17_frame(cfg: dict, p: dict) -> pd.DataFrame:
    r25 = r25_excluded(cfg)
    done = xray_done_ids(read_completeness(cfg["completeness"]))
    calls = spine_call_ids(read_assertions(cfg["assertions"]), p["mp_terms"], xray_only=True)
    pairs = alliance_pairs(cfg["alliance"])
    g = pairs.groupby("hgnc_id")["mgi_id"].agg(set)
    gc = pd.read_parquet(cfg["gene_covariates"])
    gc = gc[gc["in_A"].astype(bool) & gc["partition"].isin(["amc_sc_intersection", "amc_only"])]
    gc = gc[gc["hgnc_id"].isin(g.index)].copy()
    orth = gc["hgnc_id"].map(g)
    newly = orth.map(lambda s: bool(s & done) and not (s & r25))
    d = gc[newly.to_numpy()].copy()
    d["x"] = d["hgnc_id"].map(g).map(lambda s: float(bool(s & calls)))
    d = m0_design(d)
    d["yint"] = (d["partition"] == "amc_sc_intersection").astype(float)
    return d


def release_firth_m17(cfg: dict, p: dict) -> dict:
    bad = _new_release_ok(cfg)
    if bad:
        return na(bad)
    d = m17_frame(cfg, p)
    x1, x0 = int(d["x"].sum()), int((1 - d["x"]).sum())
    n_int, n_amc = int(d["yint"].sum()), int((1 - d["yint"]).sum())
    base = {"release": cfg["release_name"], "n": int(len(d)), "x1": x1, "x0": x0, "n_intersection": n_int,
            "n_amc_only": n_amc}
    if x1 < p["min_x1"] or x0 < p["min_x0"] or min(n_int, n_amc) < p["min_per_partition"]:
        return na("minimum counts not met", **base)
    y = d["yint"].to_numpy(float)
    Xa = np.column_stack([np.ones(len(d)), d["x"]] + [d[c].to_numpy(float) for c in COVARS])
    Xu = np.column_stack([np.ones(len(d)), d["x"]])
    adj, una = firth_term(Xa, y, None, 1, positive=True), firth_term(Xu, y, None, 1, positive=True)
    t = [[int(((d.x == 1) & (d.yint == 1)).sum()), int(((d.x == 0) & (d.yint == 1)).sum())],
         [int(((d.x == 1) & (d.yint == 0)).sum()), int(((d.x == 0) & (d.yint == 0)).sum())]]
    fisher = float(st.fisher_exact(t, alternative="greater")[1])
    return {**verdict(adj["p_one_sided"] < ALPHA), **base, "adjusted": adj, "unadjusted": una,
            "fisher_one_sided": fisher, "table_x_by_intersection": t}


# ======================================================================================== burden (M26-REPL)
def signed_z(p_burden, beta) -> np.ndarray:
    p = np.asarray(p_burden, float)
    b = np.asarray(beta, float)
    z = np.sign(b) * st.norm.isf(np.clip(p, P_MIN, P_MAX) / 2.0)
    z[np.isnan(p) | np.isnan(b)] = np.nan
    return z


def quantile_bins(values, tie, n_bins):
    order = np.lexsort((tie, values))
    rank = np.empty(len(values), dtype=np.int64)
    rank[order] = np.arange(len(values))
    return (rank * n_bins // max(len(values), 1)).astype(np.int64)


def nested_cells(df: pd.DataFrame, cols, bins, id_col):
    tie = df[id_col].to_numpy()
    cell = np.zeros(len(df), dtype=np.int64)
    for col, nb in zip(cols, bins):
        v = df[col].to_numpy(float)
        new = np.zeros(len(df), dtype=np.int64)
        for c in np.unique(cell):
            idx = np.flatnonzero(cell == c)
            new[idx] = quantile_bins(v[idx], tie[idx], nb)
        cell = cell * nb + new
    return cell


def _usable(g, cell):
    keep, dropped = [], 0
    for c in np.unique(cell):
        idx = np.flatnonzero(cell == c)
        n1 = int(g[idx].sum())
        if n1 == 0 or n1 == len(idx):
            dropped += 1
        else:
            keep.append(idx)
    return keep, dropped


def van_elteren(x, g, cell) -> dict:
    x, g, cell = np.asarray(x, float), np.asarray(g).astype(int), np.asarray(cell)
    keep, dropped = _usable(g, cell)
    T = E = V = W = 0.0
    n1 = n0 = 0
    for idx in keep:
        xs, gs = x[idx], g[idx]
        N, n = len(idx), int(gs.sum())
        m = N - n
        r = st.rankdata(xs)
        _, counts = np.unique(xs, return_counts=True)
        tie = 1.0 - float((counts ** 3 - counts).sum()) / (N ** 3 - N) if N > 1 else 1.0
        T += r[gs == 1].sum() / (N + 1)
        E += n / 2.0
        V += n * m / (12.0 * (N + 1)) * tie
        W += n * m / (N + 1.0)
        n1 += n
        n0 += m
    if not keep or V <= 0:
        return {"n_list": n1, "n_comparison": n0, "cells_used": len(keep), "cells_dropped": dropped,
                "z": np.nan, "p_one_sided": np.nan, "theta": np.nan}
    z = (T - E) / np.sqrt(V)
    return {"n_list": n1, "n_comparison": n0, "cells_used": len(keep), "cells_dropped": dropped, "T": float(T),
            "E_T": float(E), "var_T": float(V), "z": float(z), "p_one_sided": float(st.norm.sf(z)),
            "theta": float(0.5 + (T - E) / W)}


def bootstrap_theta_ci(x, g, cell, n_boot=2000, seed=42, level=0.95):
    x, g = np.asarray(x, float), np.asarray(g).astype(int)
    keep, _ = _usable(g, np.asarray(cell))
    rng = np.random.default_rng(seed)
    num, den = np.zeros(n_boot), 0.0
    for idx in keep:
        x1, x0 = x[idx][g[idx] == 1], x[idx][g[idx] == 0]
        n, m = len(x1), len(x0)
        h = (x1[:, None] > x0[None, :]) + 0.5 * (x1[:, None] == x0[None, :])
        c1 = rng.multinomial(n, np.full(n, 1.0 / n), size=n_boot)
        c0 = rng.multinomial(m, np.full(m, 1.0 / m), size=n_boot)
        u = np.einsum("bi,ij,bj->b", c1, h, c0, optimize=True)
        w = n * m / (n + m + 1.0)
        num += w * u / (n * m)
        den += w
    th = num / den
    a = (1.0 - level) / 2.0
    lo, hi = np.quantile(th, [a, 1.0 - a])
    return float(lo), float(hi)


def burden_analysis_set(burden: pd.DataFrame, cov: pd.DataFrame, gene_sets: pd.DataFrame) -> pd.DataFrame:
    """burden columns: ensembl_gene_id, p_burden, beta_burden.  AMC = in_A; comparison = genes on no list."""
    b = burden.copy()
    b["ensembl_gene_id"] = b["ensembl_gene_id"].astype(str).str.split(".").str[0]
    b["x"] = signed_z(b["p_burden"], b["beta_burden"])
    b = b.dropna(subset=["x"]).drop_duplicates("ensembl_gene_id")
    c = cov[["ensembl_gene_id", "cds_length", "LOEUF"]].dropna().drop_duplicates("ensembl_gene_id")
    d = b.merge(c, on="ensembl_gene_id", how="inner")
    amc = set(gene_sets.loc[gene_sets["in_A"].astype(bool), "ensembl_gene_id"].dropna())
    anylist = set(gene_sets["ensembl_gene_id"].dropna())
    d["g"] = d["ensembl_gene_id"].isin(amc).astype(int)
    d = d[(d["g"] == 1) | ~d["ensembl_gene_id"].isin(anylist)].copy()
    d["log_cds"] = np.log10(d["cds_length"].astype(float))
    return d.sort_values("ensembl_gene_id").reset_index(drop=True)


def burden_theta(burden, cov, gene_sets, p: dict, ci: bool = True) -> dict:
    d = burden_analysis_set(burden, cov, gene_sets)
    cell = nested_cells(d, ["log_cds", "LOEUF"], [p["n_len_bins"], p["n_loeuf_bins"]], "ensembl_gene_id")
    r = van_elteren(d["x"], d["g"], cell)
    r.update({"n_universe": int(len(d)), "n_amc": int(d["g"].sum())})
    if ci:
        r["ci95"] = list(bootstrap_theta_ci(d["x"], d["g"], cell, p["n_boot"], p["seed"]))
    return r


def van_elteren_calibrated(cfg: dict, p: dict) -> dict:
    if str(cfg.get("release_date", ""))[:10] <= FREEZE_DATE:
        return na("statistics not released or computed after the freeze")
    cov = pd.read_parquet(cfg["covariates"])
    gs = pd.read_parquet(cfg["gene_sets"])
    prim = burden_theta(pd.read_csv(cfg["burden"]), cov, gs, p)
    base = {"primary": prim, "n_cases": int(cfg["n_cases"])}
    if int(cfg["n_cases"]) < p["min_cases"] or prim["n_universe"] < p["min_universe"] or prim["n_amc"] < p["min_amc"]:
        return na("minimum cases, universe or AMC genes not met", **base)
    if cfg.get("control_thetas_json"):                                          # C-b: permutation thetas
        ctrl = [float(t) for t in json.loads(Path(cfg["control_thetas_json"]).read_text())["thetas"]]
        method = "C-b permutations"
        if len(ctrl) < 1000:
            return na("fewer than 1,000 permutation thetas", **base)
    elif cfg.get("control_cases_csv"):                                          # C-a: other phenotypes
        cc = pd.read_csv(cfg["control_cases_csv"], dtype={"record_id": str})
        cc = cc[~cc["excluded_spine_code"].astype(str).str.lower().isin(["true", "1"])].copy()
        cc["dist"] = np.abs(np.log(cc["n_cases"].astype(float)) - np.log(float(cfg["n_cases"])))
        cc = cc.sort_values(["dist", "record_id"]).head(p["max_ctrl"])
        if len(cc) < p["min_ctrl"]:
            return na(f"{len(cc)} calibration records < {p['min_ctrl']}", **base)
        ctrl = [burden_theta(pd.read_csv(Path(cfg["control_burden_dir"]) / f"{rid}.csv"), cov, gs, p, ci=False)["theta"]
                for rid in cc["record_id"]]
        method = "C-a other phenotypes"
    else:
        return na("no calibration input", **base)
    emp = (1 + sum(t >= prim["theta"] for t in ctrl)) / (len(ctrl) + 1)
    ok = prim["p_one_sided"] < ALPHA and prim["theta"] > 0.5 and emp < ALPHA
    return {**verdict(ok), **base, "calibration": method, "n_ctrl": len(ctrl), "ctrl_theta_mean": float(np.mean(ctrl)),
            "p_calibrated_empirical": float(emp), "secondary": burden_secondaries(cfg, cov, gs, p)}


def burden_secondaries(cfg: dict, cov, gs, p: dict) -> dict:
    """Registered, not deciding: other masks; scoliosis-only genes kept; intersection vs AMC-only (Firth, M0)."""
    out = {}
    for key in ("burden_missense", "burden_synonymous"):
        if cfg.get(key):
            out[key] = burden_theta(pd.read_csv(cfg[key]), cov, gs, p, ci=False)
    gs_kept = gs[gs["in_A"].astype(bool)]                          # scoliosis-only genes join the comparison group
    out["scoliosis_only_kept"] = burden_theta(pd.read_csv(cfg["burden"]), cov, gs_kept, p, ci=False)
    if cfg.get("gene_covariates"):
        b = pd.read_csv(cfg["burden"])
        b["ensembl_gene_id"] = b["ensembl_gene_id"].astype(str).str.split(".").str[0]
        b["sz"] = signed_z(b["p_burden"], b["beta_burden"])
        gc = pd.read_parquet(cfg["gene_covariates"])
        gc = gc[gc["in_A"].astype(bool) & gc["partition"].isin(["amc_sc_intersection", "amc_only"])]
        d = m0_design(gc.merge(b[["ensembl_gene_id", "sz"]].dropna().drop_duplicates("ensembl_gene_id"),
                               on="ensembl_gene_id", how="inner"))
        y = (d["partition"] == "amc_sc_intersection").to_numpy(float)
        x = zs(d["sz"])
        for tag, cols in (("adjusted", [d[c].to_numpy(float) for c in COVARS]), ("unadjusted", [])):
            X = np.column_stack([np.ones(len(d)), x] + cols)
            r = firth_term(X, y, None, 1, positive=True)
            out[f"intersection_vs_amc_only_{tag}"] = {"n": int(len(d)), "odds_ratio_per_sd": r["odds_ratio"],
                                                      "ci95": [r["ci95_low"], r["ci95_high"]],
                                                      "p_two_sided": r["p_two_sided"]}
    return out


RELEASE_RULES = {"release_auroc_hpo": release_auroc_hpo, "release_firth_cg": release_firth_cg,
                 "release_firth_m17": release_firth_m17, "van_elteren_calibrated": van_elteren_calibrated}


# ================================================================================================= dispatch
def score(item: dict, cfg: dict) -> dict:
    """Apply the registered rule of ``item`` (a row of scoring_rules.csv as dict, params parsed) to inputs ``cfg``."""
    rt = item["rule_type"]
    p = item["params"] if isinstance(item["params"], dict) else json.loads(item["params"])
    if rt == "not_registrable":
        return na("not an empirical prediction")
    if rt in RELEASE_RULES:
        out = RELEASE_RULES[rt](cfg, p)
    else:
        if str(cfg.get("publication_date", ""))[:10] <= FREEZE_DATE:
            return {"item_id": item["item_id"], **na("report not published after the freeze")}
        out = MEASUREMENT_RULES[rt](pd.read_csv(cfg["data_csv"]), p)
    return {"item_id": item["item_id"], "rule_type": rt, **out}


def load_rules(path) -> dict:
    df = pd.read_csv(path, dtype=str, keep_default_na=False)
    return {r["item_id"]: {**r, "params": json.loads(r["params"])} for r in df.to_dict("records")}


def _default_rules() -> Path:
    here = Path(__file__).resolve().parent
    for c in (here.parent / "scoring_rules.csv", here.parent / "results" / "m29" / "scoring_rules.csv"):
        if c.exists():
            return c
    raise FileNotFoundError("scoring_rules.csv not found; pass --rules")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("item", nargs="?")
    ap.add_argument("--config")
    ap.add_argument("--rules")
    ap.add_argument("--out")
    ap.add_argument("--list", action="store_true")
    a = ap.parse_args(argv)
    rules = load_rules(a.rules or _default_rules())
    if a.list or not a.item:
        for k, r in rules.items():
            need = INPUTS.get(r["rule_type"], [MEASUREMENT_INPUT]) if r["rule_type"] != "not_registrable" else ["-"]
            print(f"{k}\t{r['rule_type']}\tinputs: {', '.join(need)}")
        return 0
    res = score(rules[a.item], json.loads(Path(a.config).read_text()))
    txt = json.dumps(res, indent=2, sort_keys=True, default=float)
    if a.out:
        Path(a.out).write_text(txt + "\n")
    print(txt)
    return 0


if __name__ == "__main__":
    sys.exit(main())
