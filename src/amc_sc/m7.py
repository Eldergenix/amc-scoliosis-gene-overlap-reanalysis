"""M7 runner: allele-mechanism contrast (intersection vs AMC-only among the AMC genes).

Design, variable definitions and the single primary test are fixed in CHANGELOG_m7.md (section 1), logged before
any predictor was cross-tabulated with the outcome.  Run with ``python scripts/run_milestone.py m7``; needs only
the cache (data/raw/external/{gencc,clingen,g2p}) and the M0 / M5 outputs.  No stochastic step.
"""
from __future__ import annotations

import json

import numpy as np
import pandas as pd
from scipy import stats as st

from . import PROCESSED, RESULTS, SEED
from . import firthx as FX
from . import inheritance as INH
from . import mechanism as mech
from .fetch import _load_manifest
from .m0 import COVARS, design

OUT = RESULTS / "m7"
PROC_OUT = PROCESSED                       # where the two m7_* intermediates are written
DESIGN_LOGGED_UTC = "2026-11-29T22:50:54Z"
ALPHA = 0.05
MIN_N, MIN_GROUP = 100, 10                 # primary test: 'not assessable' below these (design 1.4)
MIN_LEVEL = 5                              # inheritance levels with fewer genes are not estimated (design S7)
MIN_PLP = 10                               # ClinVar P/LP records needed for the truncating share (M5 constant)
POWER_ORS = (2.0, 3.0, 5.0, 8.0, 1 / 2, 1 / 3, 1 / 5, 1 / 8)
MDE_GRID = np.arange(1.0, 50.0 + 1e-9, 0.25)
QUESTION = ("Does how a gene breaks (loss of function, gain of function, dominant-negative) or its inheritance "
            "mode predict whether an AMC gene is also on the scoliosis list?")
PRIMARY_STATEMENT = (
    "Among AMC genes with complete M0 covariates, Firth-penalized logistic regression of intersection membership "
    "(intersection = 1, AMC-only = 0) on the binary predictor 'any gain-of-function or dominant-negative evidence' "
    "(Gene2Phenotype mechanism field or curated literature quote, as in results/m5/mechanism_annotations.csv; genes "
    "with unknown mechanism coded 0), adjusted for log10 CDS length, log10(1 + publication count), tau and LOEUF; "
    "two-sided penalized likelihood-ratio test at alpha = 0.05.")


# ----------------------------------------------------------------------------------------------------------------
# gene table
# ----------------------------------------------------------------------------------------------------------------
def build_gene_table() -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """One row per AMC gene (hgnc_id): mechanism flags, inheritance flags and classes, source columns."""
    harm = pd.read_parquet(PROCESSED / "harmonized_gene_sets.parquet")
    a = harm.loc[harm["in_A"], ["hgnc_id", "approved_symbol", "partition", "entrez_id", "ensembl_gene_id"]]
    mt = pd.read_csv(RESULTS / "m5" / "mechanism_annotations.csv", dtype={"call": str})
    if set(mt["hgnc_id"]) != set(a["hgnc_id"]) or mt["hgnc_id"].duplicated().any():
        raise RuntimeError("M5 mechanism table and harmonized AMC genes differ")
    g = a.merge(mt.drop(columns=["gene", "partition", "table1_category"]), on="hgnc_id", validate="one_to_one")
    g = g.rename(columns={"call": "mechanism_call", "evidence_type": "mechanism_evidence_type",
                          "source": "mechanism_source"})
    g["any_gof_or_dn"] = g["has_gof_evidence"] | g["has_dn_evidence"]
    g["mechanism_unknown"] = g["mechanism_call"] == "unknown"
    g["pure_gof"] = g["mechanism_call"] == "+1"
    ev = mech.g2p_evidence()                                         # usable G2P mechanism records (M5 definition)
    for cls, col in (("GoF", "has_gof_g2p"), ("DN", "has_dn_g2p")):
        g[col] = g["hgnc_id"].isin(set(ev.loc[ev["evidence_class"] == cls, "hgnc_id"]))
    g["any_gof_or_dn_g2p_only"] = g["has_gof_g2p"] | g["has_dn_g2p"]
    rec, meta = INH.load_records()
    g["g2p_assessed"] = g["hgnc_id"].isin(set(rec.loc[(rec["source"] == "G2P") & rec["qualifies"], "hgnc_id"]))
    g = g.merge(INH.gene_inheritance(rec, list(g["hgnc_id"])), on="hgnc_id", validate="one_to_one")
    cov = pd.read_parquet(PROCESSED / "gene_covariates.parquet")
    d = design(cov[cov["in_A"]])
    g["in_m0_complete_cases"] = g["hgnc_id"].isin(set(d["hgnc_id"]))
    g = g.sort_values("hgnc_id", key=lambda s: s.str[5:].astype(int)).reset_index(drop=True)
    rec_a = rec[rec["hgnc_id"].isin(set(g["hgnc_id"])) & rec["qualifies_incl_supportive"]].copy()
    rec_a = rec_a.sort_values(["hgnc_id", "source", "record_id"], key=lambda s: s.str[5:].astype(int)
                              if s.name == "hgnc_id" else s).reset_index(drop=True)
    meta["records_all_genes"] = {k: int(v) for k, v in rec["source"].value_counts().sort_index().items()}
    return g, rec_a, meta


def analysis_frame(g: pd.DataFrame) -> pd.DataFrame:
    """M0 complete-case design (z-scored covariates within the AMC analysis set) joined to the M7 gene table."""
    cov = pd.read_parquet(PROCESSED / "gene_covariates.parquet")
    d = design(cov[cov["in_A"]])
    keep = ["hgnc_id", "in_S", "pubmed_count", "const"] + COVARS
    d = d[keep].merge(g.drop(columns=["in_m0_complete_cases"]), on="hgnc_id", validate="one_to_one")
    d["y"] = d["in_S"].astype(float)
    if not (d["y"] == (d["partition"] == "amc_sc_intersection")).all():
        raise RuntimeError("in_S and partition disagree")
    return d.sort_values("hgnc_id", key=lambda s: s.str[5:].astype(int)).reset_index(drop=True)


# ----------------------------------------------------------------------------------------------------------------
# model helper
# ----------------------------------------------------------------------------------------------------------------
def fit_models(d: pd.DataFrame, extra: pd.DataFrame, test: list[str], analysis: str, label: str, role: str,
               joint: dict | None = None, covars: list[str] | None = None, with_unadjusted: bool = True
               ) -> list[dict]:
    """Covariate-adjusted and unadjusted Firth fits of y on the columns of ``extra`` (aligned to d.index)."""
    covars = COVARS if covars is None else covars
    y = d["y"].to_numpy(float)
    rows = []
    variants = [("adjusted", covars)] + ([("unadjusted", [])] if with_unadjusted else [])
    for tag, cv in variants:
        base = {"analysis": analysis, "label": label, "role": role, "model": tag, "covariates": "+".join(cv),
                "n": int(len(d)), "n_intersection": int(y.sum()), "n_amc_only": int((1 - y).sum())}
        X = pd.concat([d[["const"] + cv], extra.astype(float)], axis=1)
        try:
            tab = FX.firth_table(X, y, test, joint)
            note = ""
        except (FX.FirthNotConverged, np.linalg.LinAlgError) as exc:
            tab = pd.DataFrame({"term": test + list(joint or {})})
            note = f"not estimable: {exc}"
        for r in tab.to_dict("records"):
            x = extra[r["term"]].to_numpy(float) if r["term"] in extra.columns else None
            binary = x is not None and set(np.unique(x)) <= {0.0, 1.0}
            rows.append({**base, **r, "term_is_binary": bool(binary),
                         "n_term1": int(x.sum()) if binary else np.nan,
                         "n_term1_intersection": int((x * y).sum()) if binary else np.nan,
                         "n_term1_amc_only": int((x * (1 - y)).sum()) if binary else np.nan, "note": note})
    return rows


def inheritance_design(d: pd.DataFrame, col: str, with_unknown: bool) -> tuple[pd.DataFrame, pd.DataFrame, list]:
    """Indicator columns for the inheritance class (reference AR).  Levels with < MIN_LEVEL genes are not estimated
    and their genes are left out.  Returns the subset, the indicator frame and the list of dropped levels."""
    sub = d if with_unknown else d[d[col] != "unknown"]
    counts = sub[col].value_counts()
    small = sorted(lv for lv, c in counts.items() if c < MIN_LEVEL and lv != "AR")
    sub = sub[~sub[col].isin(small)]
    levels = [lv for lv in ("AD", "AD_AR", "XL", "unknown") if lv in set(sub[col])]
    ind = pd.DataFrame({f"inh_{lv}": (sub[col] == lv).astype(float) for lv in levels}, index=sub.index)
    return sub, ind, small


def power_rows(name: str, n1: int, n0: int, p0: float) -> list[dict]:
    pw = FX.exact_power_2x2(n1, n0, p0, np.array(POWER_ORS), ALPHA)
    rows = [{"predictor": name, "n_exposed": n1, "n_unexposed": n0, "reference_probability": p0,
             "quantity": "power", "odds_ratio": float(o), "value": float(v)} for o, v in zip(POWER_ORS, pw)]
    rows.append({"predictor": name, "n_exposed": n1, "n_unexposed": n0, "reference_probability": p0,
                 "quantity": "minimal_detectable_or_at_power_0.80", "odds_ratio": np.nan,
                 "value": FX.minimal_detectable_or(n1, n0, p0, MDE_GRID, 0.80, ALPHA)})
    rows.append({"predictor": name, "n_exposed": n1, "n_unexposed": n0, "reference_probability": p0,
                 "quantity": "type_I_error_at_or_1", "odds_ratio": 1.0,
                 "value": float(FX.exact_power_2x2(n1, n0, p0, 1.0, ALPHA)[0])})
    return rows


# ----------------------------------------------------------------------------------------------------------------
# ascertainment
# ----------------------------------------------------------------------------------------------------------------
def ascertainment(d: pd.DataFrame) -> tuple[dict, pd.DataFrame]:
    out, qrows = {}, []
    quart = pd.qcut(d["pubmed_count"], 4, labels=["Q1", "Q2", "Q3", "Q4"])
    for name, x in (("any_gof_or_dn", d["any_gof_or_dn"]), ("any_mechanism_evidence", ~d["mechanism_unknown"]),
                    ("g2p_assessed", d["g2p_assessed"])):
        x = x.to_numpy(bool)
        pm1, pm0 = d.loc[x, "pubmed_count"], d.loc[~x, "pubmed_count"]
        u = st.mannwhitneyu(pm1, pm0, alternative="two-sided")
        res = {"n_1": int(x.sum()), "n_0": int((~x).sum()),
               "median_publications_1": float(pm1.median()), "median_publications_0": float(pm0.median()),
               "mannwhitney_u": float(u.statistic), "mannwhitney_p": float(u.pvalue),
               "auc_publications_predicting_1": float(u.statistic / (len(pm1) * len(pm0)))}
        for tag, cols in (("alone", ["z_log_pubmed"]), ("with_other_covariates", COVARS)):
            t = FX.firth_table(d[["const"] + cols], x.astype(float), ["z_log_pubmed"]).iloc[0]
            res[f"or_per_sd_log_publications_{tag}"] = float(t["odds_ratio"])
            res[f"or_per_sd_log_publications_{tag}_ci95"] = [float(t["ci95_low"]), float(t["ci95_high"])]
            res[f"or_per_sd_log_publications_{tag}_p_plrt"] = float(t["p_plrt"])
        out[name] = res
        for q in ("Q1", "Q2", "Q3", "Q4"):
            m = (quart == q).to_numpy()
            qrows.append({"predictor": name, "publication_quartile": q,
                          "publications_min": int(d.loc[m, "pubmed_count"].min()),
                          "publications_max": int(d.loc[m, "pubmed_count"].max()), "n_genes": int(m.sum()),
                          "n_predictor_1": int(x[m].sum()), "share_predictor_1": float(x[m].mean()),
                          "n_intersection": int(d.loc[m, "y"].sum()),
                          "share_intersection": float(d.loc[m, "y"].mean())})
    return out, pd.DataFrame(qrows)


def contingency(g: pd.DataFrame, d: pd.DataFrame) -> pd.DataFrame:
    rows = []
    variables = ["mechanism_call", "any_gof_or_dn", "has_gof_evidence", "has_dn_evidence", "has_lof_evidence",
                 "any_gof_or_dn_g2p_only", "has_gof_g2p", "has_dn_g2p", "pure_gof", "mechanism_unknown",
                 "g2p_assessed", "inheritance_class",
                 "inheritance_class_incl_supportive", "clinvar_lof_supported"]
    for scope, t in (("all_amc_genes", g), ("analysis_set_complete_covariates", d)):
        inter = (t["partition"] == "amc_sc_intersection").to_numpy()
        for v in variables:
            for lv in sorted(t[v].astype(str).unique()):
                m = (t[v].astype(str) == lv).to_numpy()
                rows.append({"scope": scope, "variable": v, "level": lv, "n_genes": int(m.sum()),
                             "n_intersection": int((m & inter).sum()), "n_amc_only": int((m & ~inter).sum()),
                             "share_intersection": float((m & inter).sum() / m.sum())})
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------------------------------------------
# runner
# ----------------------------------------------------------------------------------------------------------------
def _f(x: float, nd: int = 3) -> str:
    return f"{x:.{nd}g}"


def run() -> dict:
    np.random.seed(SEED)                                             # no stochastic step; set for uniformity
    OUT.mkdir(parents=True, exist_ok=True)
    g, rec, meta = build_gene_table()
    g.to_parquet(PROC_OUT / "m7_gene_mechanism_inheritance.parquet", index=False)
    rec.to_parquet(PROC_OUT / "m7_inheritance_records.parquet", index=False)
    d = analysis_frame(g)
    n, y = len(d), d["y"].to_numpy(float)
    x = d["any_gof_or_dn"].astype(float)

    models: list[dict] = []
    ind = lambda **kw: pd.DataFrame({k: v.astype(float) for k, v in kw.items()})
    # primary ------------------------------------------------------------------------------------------------
    n1, n0 = int(x.sum()), int(n - x.sum())
    assessable = n >= MIN_N and n1 >= MIN_GROUP and n0 >= MIN_GROUP
    reason = "" if assessable else (f"pre-stated minimum not reached (n = {n}, genes with evidence = {n1}, "
                                    f"without = {n0}; required >= {MIN_N}, >= {MIN_GROUP}, >= {MIN_GROUP})")
    models += fit_models(d, ind(any_gof_or_dn=x), ["any_gof_or_dn"], "P", "primary: any GoF or DN evidence",
                         "primary")
    # S1-S5 ---------------------------------------------------------------------------------------------------
    known = d[~d["mechanism_unknown"]]
    models += fit_models(known, ind(any_gof_or_dn=known["any_gof_or_dn"]), ["any_gof_or_dn"], "S1",
                         "unknown-mechanism genes dropped", "secondary")
    models += fit_models(d, ind(any_gof_or_dn=x, mechanism_unknown=d["mechanism_unknown"]),
                         ["any_gof_or_dn", "mechanism_unknown"], "S2", "unknown mechanism as separate level",
                         "secondary")
    ga = d[d["g2p_assessed"]]
    models += fit_models(ga, ind(any_gof_or_dn=ga["any_gof_or_dn"]), ["any_gof_or_dn"], "S3",
                         "restricted to G2P-assessed genes", "secondary")
    models += fit_models(d, ind(any_gof_or_dn_g2p_only=d["any_gof_or_dn_g2p_only"]), ["any_gof_or_dn_g2p_only"],
                         "S4", "database-only predictor (G2P, no curated literature)", "secondary")
    models += fit_models(d, ind(has_gof_evidence=d["has_gof_evidence"]), ["has_gof_evidence"], "S5a",
                         "gain-of-function evidence alone", "secondary")
    models += fit_models(d, ind(has_dn_evidence=d["has_dn_evidence"]), ["has_dn_evidence"], "S5b",
                         "dominant-negative evidence alone", "secondary")
    # S6 pure gain of function ---------------------------------------------------------------------------------
    models += fit_models(d, ind(pure_gof=d["pure_gof"]), ["pure_gof"], "S6",
                         "pure gain of function (call +1) vs all other genes", "secondary")
    p_ref = float(y.mean())
    power = pd.DataFrame(power_rows("pure_gof", int(d["pure_gof"].sum()), int((~d["pure_gof"]).sum()), p_ref)
                         + power_rows("any_gof_or_dn", n1, n0, p_ref))
    # S7 inheritance -------------------------------------------------------------------------------------------
    dropped = {}
    for tag, col, unk, label in (
            ("S7a", "inheritance_class", False, "inheritance class (reference AR), known class only"),
            ("S7b", "inheritance_class", True, "inheritance class (reference AR), unknown as a level"),
            ("S7d", "inheritance_class_incl_supportive", False,
             "inheritance class incl. GenCC Supportive records (reference AR), known class only")):
        sub, idf, small = inheritance_design(d, col, unk)
        dropped[tag] = small
        models += fit_models(sub, idf, list(idf.columns), tag, label, "secondary",
                             joint={"inheritance_joint": list(idf.columns)})
    kn = d[d["inheritance_class"] != "unknown"]
    models += fit_models(kn, ind(any_dominant=kn["inheritance_class"].isin(["AD", "AD_AR"])), ["any_dominant"],
                         "S7c", "any dominant inheritance (AD or AD_AR) vs AR or XL", "secondary")
    # S8 truncating share --------------------------------------------------------------------------------------
    tr = d[d["clinvar_n_plp"] >= MIN_PLP].copy()
    sh = tr["clinvar_truncating_share"].astype(float)
    tr["z_truncating_share"] = (sh - sh.mean()) / sh.std(ddof=0)
    models += fit_models(tr, tr[["z_truncating_share"]], ["z_truncating_share"], "S8",
                         "ClinVar truncating share of P/LP variants, per SD (genes with >= 10 P/LP)", "secondary")
    mw = st.mannwhitneyu(sh[tr["y"] == 1], sh[tr["y"] == 0], alternative="two-sided")
    # S9 primary + inheritance ---------------------------------------------------------------------------------
    sub, idf, small = inheritance_design(d, "inheritance_class", True)
    dropped["S9"] = small
    models += fit_models(sub, pd.concat([ind(any_gof_or_dn=sub["any_gof_or_dn"]), idf], axis=1),
                         ["any_gof_or_dn"], "S9", "primary predictor additionally adjusted for inheritance class",
                         "secondary", with_unadjusted=False)
    # S10 without publication covariate ------------------------------------------------------------------------
    models += fit_models(d, ind(any_gof_or_dn=x), ["any_gof_or_dn"], "S10",
                         "primary model without the publication covariate", "secondary",
                         covars=[c for c in COVARS if c != "z_log_pubmed"], with_unadjusted=False)
    # Exploratory, POST HOC (added after the pre-registered results had been seen; CHANGELOG_m7.md, deviations) --
    # They probe the S5a / S5b result (gain-of-function and dominant-negative evidence point in opposite directions).
    models += fit_models(d, ind(has_gof_g2p=d["has_gof_g2p"]), ["has_gof_g2p"], "E1",
                         "POST HOC: gain-of-function evidence from G2P only (no curated literature)",
                         "exploratory_post_hoc")
    models += fit_models(ga, ind(has_gof_g2p=ga["has_gof_g2p"]), ["has_gof_g2p"], "E2",
                         "POST HOC: G2P gain-of-function evidence, restricted to G2P-assessed genes",
                         "exploratory_post_hoc")
    # E3: both components in one model.  With u = gof + dn and v = gof, the coefficient of v is
    # beta_gof - beta_dn, so its test is the test of equal effects (the Firth penalty is invariant to this change).
    gof, dn = d["has_gof_evidence"].astype(float), d["has_dn_evidence"].astype(float)
    models += fit_models(d, ind(has_gof_evidence=gof, has_dn_evidence=dn), ["has_gof_evidence", "has_dn_evidence"],
                         "E3", "POST HOC: gain-of-function and dominant-negative evidence in one model",
                         "exploratory_post_hoc")
    models += fit_models(d, ind(gof_plus_dn=gof + dn, gof_minus_dn_effect=gof), ["gof_minus_dn_effect"], "E3",
                         "POST HOC: ratio of the two odds ratios (test of equal effects)", "exploratory_post_hoc")
    models = pd.DataFrame(models)
    models.loc[models["model"] == "adjusted", "model"] = np.where(
        models.loc[models["model"] == "adjusted", "analysis"] == "S10", "adjusted_without_publications", "adjusted")
    models.to_csv(OUT / "m7_models.csv", index=False)

    asc, quart = ascertainment(d)
    quart.to_csv(OUT / "m7_predictor_by_publication_quartile.csv", index=False)
    cont = contingency(g, d)
    cont.to_csv(OUT / "m7_contingency.csv", index=False)
    power.to_csv(OUT / "m7_power.csv", index=False)

    def row(analysis, term, model="adjusted"):
        r = models[(models["analysis"] == analysis) & (models["term"] == term) & (models["model"] == model)]
        return r.iloc[0]

    pr, pu, p10 = row("P", "any_gof_or_dn"), row("P", "any_gof_or_dn", "unadjusted"), \
        row("S10", "any_gof_or_dn", "adjusted_without_publications")
    s3, s4 = row("S3", "any_gof_or_dn"), row("S4", "any_gof_or_dn_g2p_only")
    converged = bool(np.isfinite(pr["p_plrt"]))
    if assessable and not converged:
        assessable, reason = False, f"the primary model could not be estimated ({pr['note']})"
    asc["truncating_share_unadjusted_mannwhitney_p"] = float(mw.pvalue)
    (OUT / "m7_ascertainment.json").write_text(json.dumps(asc, indent=2))
    a = asc["any_gof_or_dn"]
    mde = power[(power["predictor"] == "any_gof_or_dn") & (power["quantity"].str.startswith("minimal"))]["value"].iloc[0]
    caveats = [
        "The predictor records evidence found in Gene2Phenotype's mechanism field (mostly flagged 'inferred' by "
        "G2P) or in six curated literature quotes; absence of evidence is coded 0 and is not evidence of a pure "
        "loss-of-function mechanism.",
        "The curated literature quotes were collected at M5 for a few genes chosen for their role in the paper "
        "(CHRNG, MYH3, TNNI2, PIEZO2), not blind to the outcome; the database-only predictor (S4) gives "
        f"OR {_f(s4['odds_ratio'])} (95% CI {_f(s4['ci95_low'])}-{_f(s4['ci95_high'])}, p = {_f(s4['p_plrt'])}).",
        f"Ascertainment: genes with the evidence have a median of {a['median_publications_1']:.0f} publications "
        f"versus {a['median_publications_0']:.0f} without (Mann-Whitney p = {_f(a['mannwhitney_p'])}; OR for "
        f"having the evidence per SD of log publications {_f(a['or_per_sd_log_publications_alone'])}, "
        f"p = {_f(a['or_per_sd_log_publications_alone_p_plrt'])}). Unadjusted OR {_f(pu['odds_ratio'])}, without "
        f"the publication covariate {_f(p10['odds_ratio'])}, fully adjusted {_f(pr['odds_ratio'])}; among "
        f"G2P-assessed genes only (S3) {_f(s3['odds_ratio'])}.",
        "The outcome is membership of a literature-derived scoliosis list; AMC-only genes may include unlabelled "
        "scoliosis genes (M0), which biases any contrast toward the null or toward well-studied genes.",
        f"Power: with {n1} genes carrying the evidence, the smallest odds ratio detectable with 80% power in the "
        f"unadjusted test is {_f(mde)} (exact enumeration).",
        "Inheritance mode and mechanism are gene-level summaries over all curated disease entities of a gene, not "
        "specific to its AMC or scoliosis phenotype.",
        "The p-value is raw; the family correction across M7-M13 is applied by the integration step.",
    ]
    primary = {
        "step": "M7", "question": QUESTION, "primary_test": PRIMARY_STATEMENT,
        "design_logged_utc": DESIGN_LOGGED_UTC, "sidedness": "two-sided",
        "n_total": int(n),
        "n_by_group": {"intersection": int(y.sum()), "amc_only": int(n - y.sum()),
                       "evidence_yes": n1, "evidence_no": n0,
                       "evidence_yes_intersection": int(pr["n_term1_intersection"]),
                       "evidence_yes_amc_only": int(pr["n_term1_amc_only"]),
                       "evidence_no_intersection": int(y.sum() - pr["n_term1_intersection"]),
                       "evidence_no_amc_only": int(n - y.sum() - pr["n_term1_amc_only"])},
        "effect_name": "odds ratio of intersection membership, genes with any GoF or DN evidence vs without "
                       "(Firth, covariate-adjusted)",
        "effect": float(pr["odds_ratio"]) if assessable else None,
        "ci95": [float(pr["ci95_low"]), float(pr["ci95_high"])] if assessable else [None, None],
        "ci95_method": "profile penalized likelihood",
        "p_value": float(pr["p_plrt"]) if assessable else None,
        "outcome": ("not assessable" if not assessable else
                    "supported" if pr["p_plrt"] < ALPHA else "not supported"),
        "direction": ("" if not assessable else
                      "more often in the intersection" if pr["odds_ratio"] > 1 else "less often in the intersection"),
        "reason_if_not_assessable": reason,
        "covariate_adjusted": True,
        "unadjusted": {"effect": float(pu["odds_ratio"]), "ci95": [float(pu["ci95_low"]), float(pu["ci95_high"])],
                       "p_value": float(pu["p_plrt"])},
        "caveats": caveats,
    }
    (OUT / "m7_primary_test.json").write_text(json.dumps(primary, indent=2))

    man = _load_manifest()
    src = {k: {f: man[k].get(f) for f in ("url", "sha256", "bytes", "upstream_sha256", "upstream_bytes")}
           for k in (INH.GENCC_NAME, INH.CLINGEN_NAME, INH.G2P_NAME)}
    summary = {
        "design_logged_utc": DESIGN_LOGGED_UTC, "seed": SEED,
        "n_amc_genes": int(len(g)), "n_analysis_set": int(n),
        "genes_without_complete_covariates": sorted(g.loc[~g["in_m0_complete_cases"], "hgnc_id"]),
        "mechanism_calls": {k: int(v) for k, v in g["mechanism_call"].value_counts().sort_index().items()},
        "n_any_gof_or_dn": int(g["any_gof_or_dn"].sum()),
        "n_any_gof_or_dn_g2p_only": int(g["any_gof_or_dn_g2p_only"].sum()),
        "genes_with_gof_or_dn_from_literature_only": sorted(
            g.loc[g["any_gof_or_dn"] & ~g["any_gof_or_dn_g2p_only"], "hgnc_id"]),
        "n_g2p_assessed": int(g["g2p_assessed"].sum()),
        "inheritance_class": {k: int(v) for k, v in g["inheritance_class"].value_counts().sort_index().items()},
        "inheritance_class_incl_supportive": {k: int(v) for k, v in
                                              g["inheritance_class_incl_supportive"].value_counts().sort_index().items()},
        "genes_with_inheritance_by_source": {t: int(g[[f"{t}_ad", f"{t}_ar", f"{t}_xl"]].any(axis=1).sum())
                                             for t in ("gencc", "clingen", "g2p")},
        "inheritance_levels_not_estimated": dropped,
        "n_truncating_share_genes": int(len(tr)),
        "source_files": src, "source_meta": meta,
        "constants": {"alpha": ALPHA, "min_n": MIN_N, "min_group": MIN_GROUP, "min_level": MIN_LEVEL,
                      "min_plp": MIN_PLP, "power_odds_ratios": list(POWER_ORS),
                      "gencc_class_ok": INH.GENCC_CLASS_OK, "clingen_class_ok": INH.CLINGEN_CLASS_OK,
                      "g2p_confidence_ok": INH.G2P_CONFIDENCE_OK},
    }
    (OUT / "m7_summary.json").write_text(json.dumps(summary, indent=2))
    return {"genes": g, "records": rec, "design": d, "models": models, "primary": primary, "summary": summary,
            "ascertainment": asc, "quartiles": quart, "contingency": cont, "power": power}


if __name__ == "__main__":
    print(json.dumps(run()["primary"], indent=2))
