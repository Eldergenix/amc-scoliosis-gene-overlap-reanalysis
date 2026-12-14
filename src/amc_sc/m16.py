"""M16 runner: onset-rate proxy (Tier 3, empirical step).

``run()`` regenerates every file under results/m16/ and the data/processed/m16_* tables offline from the cache and
from existing M0/M8 outputs. Design, steepness definition, thresholds, the single primary test and the list of
secondary analyses are fixed in CHANGELOG_m16.md section 0 (logged before the outcome was joined).
Run: python scripts/run_milestone.py m16
"""
from __future__ import annotations

import json

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import scipy.stats as st

from . import PROCESSED, RESULTS, SEED
from . import annotations as AN
from . import firthx as FX
from . import hygiene as H
from . import m0 as M0
from . import onset as O

OUT = RESULTS / "m16"
DESIGN_UTC = "2026-11-30T08:07:02+00:00"
MIN_N, MIN_GROUP, MIN_POS = 100, 30, 50                 # primary and gene-level secondaries
SUB_MIN_N, SUB_MIN_GROUP, SUB_MIN_POS = 40, 10, 10      # category-restricted models (0.8 item 5)
INT, AMC = "amc_sc_intersection", "amc_only"
HUB_SYMBOLS = ["MYH3", "TNNI2", "CHRNG", "PIEZO2", "RYR1", "FBN2"]
GO_SUBSETS = {"contractile fibre (GO:0043292; M0 mapping of 'Structural')": ["GO:0043292"],
              "extracellular matrix (GO:0031012; M0 mapping of 'Extra Cellular Matrix')": ["GO:0031012"],
              "contractile fibre or extracellular matrix (GO:0043292, GO:0031012)": ["GO:0043292", "GO:0031012"]}
SOMATIC = ["forebrain", "heart", "hindbrain", "kidney", "liver"]
POSTNATAL_ORGANS = ["forebrain", "heart", "kidney", "liver", "testis"]
GRID_AMP, GRID_R2 = (0.5, 1.0, 2.0), (0.25, 0.5, 0.75)
M4_TAU_KICK = (1.0, 8.0, 16.0)                          # weeks; baseline and the two slow-onset variants of M4
QUESTION = ("Are genes whose fetal expression switches on abruptly over-represented among scoliosis-associated AMC "
            "genes (intersection) compared with AMC-only genes?")
PRIMARY_STATEMENT = (
    "Firth-penalized logistic regression of intersection membership (1) vs AMC-only (0) on onset steepness S "
    "(fraction of the prenatal rise per week, from a monotone fit of log2(1 + TPM) against post-conception week in "
    "the Evo-Devo organ with the largest rise; 0 if there is no sustained onset), adjusted for the M0 covariates "
    "(CDS length, publication count, GTEx tau, LOEUF). Effect: odds ratio per SD of S, 95% profile-penalized-"
    "likelihood interval, 1-df penalized likelihood-ratio p, two-sided. 'Supported' requires raw p < 0.05 and an "
    "odds ratio above 1.")
CAVEATS = [
    "Expression steepness in bulk organ samples is a proxy for the rate of force onset in the M4 rod model, not a "
    "measurement of it.",
    "Bulk steepness also reflects changes in cell-type composition during organ development.",
    "Evo-Devo has no skeletal muscle, bone, cartilage, tendon, spinal cord or nerve; the seven organs are forebrain, "
    "hindbrain, heart, kidney, liver, ovary and testis, and many onset organs are gonads.",
    "Only 4 to 19 weeks post conception are sampled prenatally (weekly to 13 wpc, then 16, 18, 19); steepness is "
    "capped by the sampling interval and is partly confounded with onset timing.",
    "AMC-only genes are 'not annotated with scoliosis', which is not 'no scoliosis': a missing HPO scoliosis "
    "annotation is predictable from a gene's earlier phenotype profile.",
    "Genes whose rise the monotone model does not describe (category 'unresolved') are excluded from the primary "
    "test by the pre-stated fit-quality filter; sensitivity 7a sets them to 0.",
    "The steepness definition was developed on the predictor alone (outcome-blind) and is one of several defensible "
    "definitions; the sensitivity table reports the others.",
    "The primary p-value is raw; the Benjamini-Hochberg correction over the Tier 3 family is applied by the lead.",
]


# ------------------------------------------------------------------------------------------------- helpers
def _fmt(df: pd.DataFrame, path) -> None:
    df.to_csv(path, index=False, float_format="%.10g", lineterminator="\n")


def _json(obj, path) -> None:
    path.write_text(json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n")


def _nn(x):
    """float -> JSON value (None for NaN / inf)."""
    if x is None:
        return None
    x = float(x)
    return x if np.isfinite(x) else None


def _by_hgnc(df: pd.DataFrame) -> pd.DataFrame:
    return df.sort_values("hgnc_id", key=lambda s: s.str[5:].astype(int), kind="stable").reset_index(drop=True)


def zscore(v) -> np.ndarray:
    v = np.asarray(v, float)
    sd = v.std(ddof=0)
    return (v - v.mean()) / sd if sd > 0 else np.zeros_like(v)


def normal_scores(v) -> np.ndarray:
    """Rank-based normal scores (average ranks; Blom-type (r - 0.5) / n)."""
    r = st.rankdata(np.asarray(v, float), method="average")
    return st.norm.ppf((r - 0.5) / len(r))


def fit_models(A: pd.DataFrame, terms: dict[str, str], *, analysis: str, role: str, extra_cov: tuple[str, ...] = (),
               joint: bool = False, transform=zscore, min_n: int = MIN_N, min_group: int = MIN_GROUP,
               min_pos: int = MIN_POS, pos_col: str | None = None) -> list[dict]:
    """Naive and covariate-adjusted Firth models of y (intersection vs AMC-only) on the columns in ``terms``
    ({column: label}), each transformed (default z-score) within the analysed set.

    ``A``: AMC genes with the M0 covariate columns, ``partition`` and the predictor columns. Rows with a missing
    predictor or extra covariate are removed first; ``M0.design`` then applies the M0 complete-case rule and the M0
    covariate transformation. ``pos_col``: column whose positive count must reach ``min_pos`` (default: first term).
    One row per model and term (and one row for the joint test when ``joint``); not-assessable models give one row.
    """
    cols = list(terms)
    d0 = A.dropna(subset=cols + list(extra_cov))
    d = M0.design(d0)
    y = (d["partition"] == INT).to_numpy(float)
    n, n1, n0 = len(d), int(y.sum()), int((1 - y).sum())
    pos = int((d[pos_col or cols[0]] > 0).sum())
    base = {"analysis": analysis, "role": role, "n": n, "n_intersection": n1, "n_amc_only": n0,
            "n_predictor_positive": pos, "n_removed_missing_predictor": int(len(A) - len(d0)),
            "n_removed_incomplete_covariates": int(len(d0) - n)}
    blank = {"term": "; ".join(terms.values()), "sd_raw": np.nan, "beta": np.nan, "se_wald": np.nan,
             "odds_ratio": np.nan, "ci95_low": np.nan, "ci95_high": np.nan, "lr": np.nan, "df": np.nan,
             "p_plrt": np.nan}
    reason = ""
    if n < min_n:
        reason = f"fewer than {min_n} genes ({n})"
    elif min(n1, n0) < min_group:
        reason = f"fewer than {min_group} genes in an outcome group ({n1} intersection, {n0} AMC-only)"
    elif pos < min_pos:
        reason = f"fewer than {min_pos} genes with a positive predictor ({pos})"
    elif any(np.asarray(d[c], float).std() == 0 for c in cols):
        reason = "predictor constant in the analysed set"
    rows = []
    for model in ("naive", "adjusted"):
        head = {**base, "model": model, "covariate_adjusted": model == "adjusted",
                "covariates": ("" if model == "naive" else "; ".join(M0.COVARS + list(extra_cov)))}
        if reason:
            rows.append({**head, **blank, "status": "not assessable", "reason": reason})
            continue
        X = pd.DataFrame({"const": 1.0}, index=d.index)
        if model == "adjusted":
            for c in M0.COVARS:
                X[c] = d[c].to_numpy(float)
            for c in extra_cov:
                X["z_" + c] = zscore(d[c])
        for c in cols:
            X["x_" + c] = transform(d[c])
        tests = ["x_" + c for c in cols]
        try:
            tab = FX.firth_table(X, y, test=tests, joint={"joint": tests} if joint and len(tests) > 1 else None)
        except (FX.FirthNotConverged, np.linalg.LinAlgError) as exc:
            rows.append({**head, **blank, "status": "not assessable", "reason": f"model failure: {exc}"})
            continue
        for _, r in tab.iterrows():
            c = r["term"][2:] if r["term"] != "joint" else None
            rows.append({**head, "term": terms[c] if c else "joint test: " + "; ".join(terms.values()),
                         "sd_raw": float(np.asarray(d[c], float).std(ddof=0)) if c else np.nan,
                         "beta": r["beta"], "se_wald": r["se_wald"], "odds_ratio": r["odds_ratio"],
                         "ci95_low": r["ci95_low"], "ci95_high": r["ci95_high"], "lr": r["lr"], "df": r["df"],
                         "p_plrt": r["p_plrt"], "status": "assessed", "reason": ""})
    return rows


def _amc_tables(ts: pd.DataFrame, ages: pd.DataFrame, **kw) -> tuple[pd.DataFrame, pd.DataFrame]:
    return O.steepness_tables(ts, ages, **kw)


def _gene_frame(A: pd.DataFrame, gene: pd.DataFrame, cols=("category", "steepness", "t50", "steepness_max",
                                                           "steepness_median")) -> pd.DataFrame:
    g = gene.set_index("ensembl_gene_id")
    out = A.copy()
    for c in cols:
        out[c] = out["ensembl_gene_id"].map(g[c])
    return out


def fetal_muscle_series_status() -> dict:
    """Is there a stage-resolved fetal skeletal-muscle expression series in the cache? (0.8 item 9)"""
    cols = pq.read_schema(PROCESSED / "m8_celltype_expression.parquet").names
    has_stage = any(k in c.lower() for c in cols for k in ("stage", "age", "week", "time"))
    return {"assessed": bool(has_stage),
            "status": "not assessable" if not has_stage else "available",
            "reason": ("the cell-atlas table of M8 (columns: " + ", ".join(cols) + ") holds one value per gene and "
                       "cell type; neither the limb atlas summary nor the Cao 2020 aggregate in the cache is "
                       "resolved by developmental stage, so onset steepness in fetal skeletal myocytes cannot be "
                       "computed from cached data") if not has_stage else ""}


# ------------------------------------------------------------------------------------------------- run
def run() -> dict:
    OUT.mkdir(parents=True, exist_ok=True)
    np.random.seed(SEED)                                   # no stochastic step; set for the determinism rule
    cov = pd.read_parquet(PROCESSED / "gene_covariates.parquet")
    A = cov[cov["in_A"]].copy()
    if not A["ensembl_gene_id"].notna().all() or A["hgnc_id"].duplicated().any():
        raise RuntimeError("AMC genes without an Ensembl ID or duplicated HGNC IDs")
    ts = pd.read_parquet(PROCESSED / "m8_evodevo_timeseries.parquet",
                         columns=["ensembl_gene_id", "hgnc_id", "group", "median_tpm"])
    ages = O.group_ages()
    if set(ts["group"]) != set(ages["group"]):
        raise RuntimeError("assay groups of the tidy table and of the configuration file differ")
    hmap = ts.drop_duplicates("ensembl_gene_id").set_index("ensembl_gene_id")["hgnc_id"]

    # ---- coverage
    covg = ages.assign(used_in_primary=ages["prenatal"])
    present = int(A["ensembl_gene_id"].isin(hmap.index).sum())
    _fmt(covg, OUT / "coverage.csv")

    # ---- primary definition, all genes of the tidy table (reusable) and the AMC genes
    per_all, gene_all = O.steepness_tables(ts, ages)
    per_all.insert(1, "hgnc_id", per_all["ensembl_gene_id"].map(hmap))
    gene_all.insert(1, "hgnc_id", gene_all["ensembl_gene_id"].map(hmap))
    per_all.to_parquet(PROCESSED / "m16_onset_steepness.parquet", index=False, compression="zstd")
    gene_all.to_parquet(PROCESSED / "m16_onset_gene_level.parquet", index=False, compression="zstd")
    amc_ids = set(A["ensembl_gene_id"])
    per = per_all[per_all["ensembl_gene_id"].isin(amc_ids)].reset_index(drop=True)
    gene = gene_all[gene_all["ensembl_gene_id"].isin(amc_ids)].reset_index(drop=True)
    tsA = ts[ts["ensembl_gene_id"].isin(amc_ids)]

    det = gene_all.loc[gene_all["category"] != "unresolved", "steepness"].to_numpy(float)
    det.sort()
    G = _gene_frame(A, gene, cols=("category", "onset_organ", "steepness", "t50", "rise_time", "amp_up", "n_organs",
                                   "n_organs_expressed", "n_organs_onset", "steepness_max", "steepness_median"))
    G["status"] = np.where(G["category"].isna(), "not assessed (gene absent from Evo-Devo)", "assessed")
    G["complete_covariates"] = G["hgnc_id"].isin(set(M0.design(A)["hgnc_id"]))
    G["in_primary_test"] = G["complete_covariates"] & G["steepness"].notna()
    G["genome_percentile"] = np.where(G["steepness"].notna(),
                                      np.searchsorted(det, G["steepness"].fillna(0).to_numpy(float), side="right")
                                      / len(det), np.nan)
    keep = ["hgnc_id", "approved_symbol", "partition", "ensembl_gene_id", "status", "category", "onset_organ",
            "steepness", "t50", "rise_time", "amp_up", "n_organs", "n_organs_expressed", "n_organs_onset",
            "steepness_max", "steepness_median", "genome_percentile", "complete_covariates", "in_primary_test"]
    _fmt(_by_hgnc(G[keep]), OUT / "onset_steepness_per_gene.csv")
    sym = A.set_index("ensembl_gene_id")
    po = per.copy()
    po.insert(1, "approved_symbol", po["ensembl_gene_id"].map(sym["approved_symbol"]))
    po.insert(2, "partition", po["ensembl_gene_id"].map(sym["partition"]))
    po = po.sort_values(["hgnc_id", "organ"], key=lambda s: s.str[5:].astype(int) if s.name == "hgnc_id" else s,
                        kind="stable").reset_index(drop=True)
    _fmt(po, OUT / "onset_steepness_per_organ.csv")

    # ---- primary test (0.7) and its naive version (0.8 item 1)
    rows = fit_models(G, {"steepness": "onset steepness S (per week)"},
                      analysis="primary: gene-level steepness, monotone fit, seven organs", role="primary")
    prim = next(r for r in rows if r["model"] == "adjusted")
    naive = next(r for r in rows if r["model"] == "naive")

    # ---- timing (item 3)
    on = G[G["category"] == "onset"]
    rows += fit_models(on, {"t50": "onset timing t50 (wpc)"}, analysis="3 timing: t50 among onset genes",
                       role="secondary", pos_col="t50")
    rows += fit_models(on, {"steepness": "onset steepness S (per week)", "t50": "onset timing t50 (wpc)"},
                       analysis="3 timing: S and t50 together, onset genes", role="secondary", joint=True)
    # ---- two-part model (item 4)
    tp = G[G["steepness"].notna()].copy()
    is_on = tp["category"] == "onset"
    tp["has_onset"] = is_on.astype(float)
    tp["s_centred"] = np.where(is_on, tp["steepness"] - tp.loc[is_on, "steepness"].mean(), 0.0)
    rows += fit_models(tp, {"has_onset": "sustained onset present (indicator)",
                            "s_centred": "S centred among onset genes (0 otherwise)"},
                       analysis="4 two-part model: onset indicator and steepness among onset genes", role="secondary",
                       joint=True, pos_col="has_onset")
    # ---- category-restricted models (item 5)
    hg = pd.read_csv(H.HGNC_FILE, sep="\t", dtype=str, low_memory=False)
    hg = hg[hg["status"] == "Approved"]
    go_long, _ = AN.gene_go_matrix(hg)
    go_sizes = {}
    for label, terms in GO_SUBSETS.items():
        members = set(go_long.loc[go_long["go_id"].isin(terms), "hgnc_id"])
        sub = G[G["hgnc_id"].isin(members)]
        go_sizes[label] = {"amc_genes": int(len(sub)), "intersection": int((sub["partition"] == INT).sum()),
                           "amc_only": int((sub["partition"] == AMC).sum())}
        rows += fit_models(sub, {"steepness": "onset steepness S (per week)"}, analysis="5 restricted to " + label,
                           role="secondary", min_n=SUB_MIN_N, min_group=SUB_MIN_GROUP, min_pos=SUB_MIN_POS)
    # ---- post hoc robustness of item 5c (added after the results had been seen; CHANGELOG_m16.md, deviation 3)
    kw5 = dict(role="post hoc", min_n=SUB_MIN_N, min_group=SUB_MIN_GROUP, min_pos=SUB_MIN_POS)
    rows += fit_models(sub, {"steepness": "normal scores of S"}, transform=normal_scores,
                       analysis="post hoc: contractile fibre or extracellular matrix, rank-based normal scores", **kw5)
    rows += fit_models(sub[sub["steepness"].notna()].assign(has_onset=lambda d: (d["category"] == "onset").astype(float)),
                       {"has_onset": "sustained onset present (indicator)"},
                       analysis="post hoc: contractile fibre or extracellular matrix, onset indicator only", **kw5)

    # ---- sensitivity of the primary (item 7)
    S_LAB = {"steepness": "onset steepness S"}
    rows += fit_models(G.assign(steepness=G["steepness"].fillna(0.0)), S_LAB,
                       analysis="7a unresolved genes set to S = 0", role="sensitivity")
    rows += fit_models(on, S_LAB, analysis="7b onset genes only", role="sensitivity")
    rows += fit_models(G, {"steepness": "normal scores of S"}, analysis="7c rank-based normal scores of S",
                       role="sensitivity", transform=normal_scores)
    variants = {
        "7d ordinal stage axis (S per stage)": dict(axis="stage"),
        "7e linear TPM scale": dict(scale="linear"),
        "7f whole series incl. postnatal stages, log2 post-conception age, five organs":
            dict(axis="log2age", organs=POSTNATAL_ORGANS),
        "7g somatic organs only (ovary and testis left out)": dict(organs=SOMATIC),
        "7i rise-to-peak (unimodal) model, transient profiles count as onsets": dict(model="unimodal"),
        "7j no pre-smoothing": dict(smooth=False),
    }
    var_counts = {}
    for label, kw in variants.items():
        _, gv = _amc_tables(tsA, ages, **kw)
        var_counts[label] = {k: int(v) for k, v in gv["category"].value_counts().sort_index().items()}
        rows += fit_models(_gene_frame(A, gv), S_LAB, analysis=label, role="sensitivity")
    rows += fit_models(G.assign(steepness=np.where(G["steepness"].isna(), np.nan, G["steepness_max"].fillna(0.0))),
                       {"steepness": "maximum S over onset organs"},
                       analysis="7h summary: maximum S over onset organs", role="sensitivity")
    rows += fit_models(G.assign(steepness=np.where(G["steepness"].isna(), np.nan, G["steepness_median"].fillna(0.0))),
                       {"steepness": "median S over onset organs"},
                       analysis="7h summary: median S over onset organs", role="sensitivity")
    w8 = pd.read_csv(RESULTS / "m8" / "evodevo_window_per_gene.csv", usecols=["hgnc_id", "prenatal_bias"])
    s8 = pd.read_csv(RESULTS / "m8" / "gene_specificity_scores.csv",
                     usecols=["hgnc_id", "limb_z_skeletal_myocyte", "limb_z_tenocyte_fibroblast"])
    G8 = G.merge(w8, on="hgnc_id", how="left").merge(s8, on="hgnc_id", how="left")
    rows += fit_models(G8, S_LAB, analysis="7l additionally adjusted for the M8 prenatal-bias index",
                       role="sensitivity", extra_cov=("prenatal_bias",))
    rows += fit_models(G8, S_LAB, analysis="7m additionally adjusted for M8 limb skeletal-myocyte and tenocyte scores",
                       role="sensitivity", extra_cov=("limb_z_skeletal_myocyte", "limb_z_tenocyte_fibroblast"))
    tests = pd.DataFrame(rows)
    tests["p_label"] = np.where((tests["role"] == "primary") & tests["covariate_adjusted"], "primary, raw",
                                np.where(tests["role"] == "primary", "naive version of the primary, uncorrected",
                                         tests["role"] + ", uncorrected"))
    _fmt(tests, OUT / "steepness_tests.csv")

    # ---- threshold grid (item 7k)
    grid = []
    for amp in GRID_AMP:
        for r2 in GRID_R2:
            _, gv = _amc_tables(tsA, ages, amp_min=amp, r2_min=r2)
            cnt = gv["category"].value_counts()
            for r in fit_models(_gene_frame(A, gv), S_LAB, analysis="7k threshold grid", role="sensitivity"):
                grid.append({"amp_min_log2": amp, "r2_min": r2, "is_primary_setting": amp == O.AMP_MIN and r2 == O.R2_MIN,
                             "n_onset_all_amc": int(cnt.get("onset", 0)),
                             "n_unresolved_all_amc": int(cnt.get("unresolved", 0)),
                             **{k: r[k] for k in ("model", "n", "n_intersection", "n_amc_only", "n_predictor_positive",
                                                  "odds_ratio", "ci95_low", "ci95_high", "p_plrt", "status",
                                                  "reason")}, "p_label": "sensitivity, uncorrected"})
    _fmt(pd.DataFrame(grid), OUT / "sensitivity_grid.csv")

    # ---- steepness by organ (item 2)
    orows = []
    for organ, d in per.groupby("organ", sort=True):
        Go = A.copy()
        m = d.set_index("ensembl_gene_id")
        Go["steepness"] = Go["ensembl_gene_id"].map(m["steepness"])
        cat = Go["ensembl_gene_id"].map(m["category"])
        for r in fit_models(Go, {"steepness": f"S in {organ} (per week)"}, analysis=f"2 by organ: {organ}",
                            role="secondary"):
            orows.append({"organ": organ, "pre_named_muscle_proxy": organ == "heart",
                          "n_prenatal_stages": int(d["n_stages"].iloc[0]),
                          **{c: int((cat == c).sum()) for c in O.CATEGORIES},
                          **{k: r[k] for k in ("model", "n", "n_intersection", "n_amc_only", "n_predictor_positive",
                                               "sd_raw", "beta", "se_wald", "odds_ratio", "ci95_low", "ci95_high",
                                               "p_plrt", "status", "reason")}, "p_label": "secondary, uncorrected"})
    organ_tests = pd.DataFrame(orows)
    _fmt(organ_tests, OUT / "organ_tests.csv")

    # ---- category table (item 3)
    cc = (G.groupby(["category", "partition"]).size().unstack("partition").reindex(O.CATEGORIES)
          .reindex(columns=[INT, AMC]).fillna(0).astype(int))
    cc["all_amc"] = cc[INT] + cc[AMC]
    merged = cc[[INT, AMC]].copy()
    small = [c for c in merged.index if merged.loc[c].sum() < 5 and c != "flat"]
    for c in small:
        merged.loc["flat"] += merged.loc[c]
    merged = merged.drop(index=small)
    merged = merged[merged.sum(axis=1) > 0]
    chi2, pchi, dof, _ = st.chi2_contingency(merged.to_numpy())
    ga = gene_all["category"].value_counts().reindex(O.CATEGORIES).fillna(0).astype(int)
    cc["share_intersection"] = cc[INT] / cc[INT].sum()
    cc["share_amc_only"] = cc[AMC] / cc[AMC].sum()
    _fmt(cc.reset_index(), OUT / "category_counts.csv")
    gw = pd.DataFrame({"category": O.CATEGORIES, "n_all_genes": ga.to_numpy(),
                       "share_all_genes": ga.to_numpy() / ga.sum(), "n_amc_genes": cc["all_amc"].to_numpy(),
                       "share_amc_genes": cc["all_amc"].to_numpy() / cc["all_amc"].sum()})
    _fmt(gw, OUT / "genome_wide_categories.csv")

    # ---- hub genes (item 6)
    hub = A[A["approved_symbol"].isin(HUB_SYMBOLS)]
    if len(hub) != len(HUB_SYMBOLS):
        raise RuntimeError("hub genes not all found in the harmonized AMC set")
    hrows = []
    for s in HUB_SYMBOLS:
        h = hub[hub["approved_symbol"] == s].iloc[0]
        g = G[G["hgnc_id"] == h["hgnc_id"]].iloc[0]
        hrows.append({"approved_symbol": s, "hgnc_id": h["hgnc_id"], "partition": h["partition"], "level": "gene",
                      "organ": g["onset_organ"], "category": g["category"], "steepness": g["steepness"],
                      "t50": g["t50"], "rise_time": g["rise_time"], "amp_up": g["amp_up"], "r2": np.nan,
                      "max_tpm": np.nan, "t_peak": np.nan, "genome_percentile": g["genome_percentile"]})
        for _, r in per[per["ensembl_gene_id"] == h["ensembl_gene_id"]].sort_values("organ").iterrows():
            hrows.append({"approved_symbol": s, "hgnc_id": h["hgnc_id"], "partition": h["partition"],
                          "level": "organ", "organ": r["organ"], "category": r["category"],
                          "steepness": r["steepness"], "t50": r["t50"], "rise_time": r["rise_time"],
                          "amp_up": r["amp_up"], "r2": r["r2"], "max_tpm": r["max_tpm"], "t_peak": r["t_peak"],
                          "genome_percentile": np.nan})
    _fmt(pd.DataFrame(hrows), OUT / "hub_genes.csv")

    # ---- M4 bridge (item 8, descriptive)
    son = G.loc[G["category"] == "onset"]
    brows = []
    for tau in M4_TAU_KICK:
        s_eq = (O.LEVELS[2] - O.LEVELS[0]) / (tau * np.log(9.0))
        brows.append({"m4_tau_kick_weeks": tau, "rise_time_10_90_weeks": tau * np.log(9.0),
                      "equivalent_steepness_per_week": s_eq,
                      "n_onset_genes_at_or_above": int((son["steepness"] >= s_eq).sum()),
                      "share_of_onset_genes": float((son["steepness"] >= s_eq).mean()),
                      "share_of_all_determined_amc_genes": float((G["steepness"] >= s_eq).sum()
                                                                / G["steepness"].notna().sum()),
                      "note": "descriptive; exponential approach 1 - exp(-t/tau): 10-90% rise time = tau ln 9"})
    _fmt(pd.DataFrame(brows), OUT / "m4_bridge.csv")

    # ---- primary JSON
    assessable = prim["status"] == "assessed"
    if assessable:
        outcome = "supported" if (prim["p_plrt"] < 0.05 and prim["odds_ratio"] > 1) else "not supported"
    else:
        outcome = "not assessable"
    primary = {
        "step": "M16", "question": QUESTION, "primary_test": PRIMARY_STATEMENT, "design_logged_utc": DESIGN_UTC,
        "n_total": prim["n"], "n_by_group": {"amc_sc_intersection": prim["n_intersection"],
                                             "amc_only": prim["n_amc_only"]},
        "effect_name": "odds ratio per SD of onset steepness (intersection vs AMC-only), covariate-adjusted",
        "effect": _nn(prim["odds_ratio"]), "ci95": [_nn(prim["ci95_low"]), _nn(prim["ci95_high"])],
        "p_value": _nn(prim["p_plrt"]) if assessable else None, "outcome": outcome,
        "reason_if_not_assessable": prim["reason"], "covariate_adjusted": True, "caveats": CAVEATS,
        "sidedness": "two-sided", "pre_stated_direction": "odds ratio > 1",
        "interval_method": "profile penalized likelihood", "p_method": "1-df penalized likelihood ratio (Firth)",
        "p_value_is_raw_uncorrected": True,
        "log_odds_ratio": _nn(prim["beta"]), "se_wald": _nn(prim["se_wald"]),
        "sd_of_steepness_per_week": _nn(prim["sd_raw"]),
        "n_genes_with_positive_steepness": prim["n_predictor_positive"],
        "n_amc_genes": int(len(A)), "n_amc_genes_in_evodevo": present,
        "n_excluded_unresolved": prim["n_removed_missing_predictor"],
        "n_excluded_incomplete_covariates": prim["n_removed_incomplete_covariates"],
        "odds_ratio_detectable_with_80pct_power": _nn(np.exp(2.80 * prim["se_wald"])) if assessable else None,
        "unadjusted": {"effect": _nn(naive["odds_ratio"]), "ci95": [_nn(naive["ci95_low"]), _nn(naive["ci95_high"])],
                       "p_value": _nn(naive["p_plrt"]), "n_total": naive["n"]},
        "covariates": M0.COVARS,
    }
    _json(primary, OUT / "m16_primary_test.json")

    summary = {
        "design_logged_utc": DESIGN_UTC, "seed": SEED,
        "definition": {"window": "prenatal stages, 4-19 wpc", "axis": "post-conception weeks (linear)",
                       "scale": "log2(1 + median TPM)", "smoothing": "running median of 3, Tukey end-point rule",
                       "fit": "least-squares monotone (isotonic)", "steepness": "0.8 / (t90 - t10), per week",
                       "tpm_expressed": O.TPM_EXPRESSED, "amp_min_log2": O.AMP_MIN, "r2_min": O.R2_MIN,
                       "gene_level": "organ with the largest rise among organs with an onset; 0 if none"},
        "coverage": {"organs": sorted(ages["organ"].unique()),
                     "prenatal_stages_per_organ": {o: int(n) for o, n in
                                                   ages[ages["prenatal"]].groupby("organ").size().items()},
                     "postnatal_stages_per_organ": {o: int(n) for o, n in
                                                    ages[~ages["prenatal"]].groupby("organ").size().items()},
                     "prenatal_weeks": sorted(int(w) for w in ages.loc[ages["prenatal"], "wpc"].unique()),
                     "single_sample_prenatal_groups_per_organ": {
                         o: int(n) for o, n in ages[ages["prenatal"] & (ages["n_assays"] == 1)]
                         .groupby("organ").size().reindex(sorted(ages["organ"].unique()), fill_value=0).items()},
                     "amc_genes": int(len(A)), "amc_genes_in_evodevo": present,
                     "genes_in_tidy_table": int(len(gene_all))},
        "amc_category_counts": {c: int(cc.loc[c, "all_amc"]) for c in O.CATEGORIES},
        "amc_onset_organ_counts": {k: int(v) for k, v in
                                   G.loc[G["category"] == "onset", "onset_organ"].value_counts().sort_index().items()},
        "category_by_outcome_chi2": {"chi2": float(chi2), "df": int(dof), "p": float(pchi),
                                     "categories": list(merged.index), "merged_into_flat": small,
                                     "label": "secondary, uncorrected"},
        "go_subsets": go_sizes,
        "variant_category_counts": var_counts,
        "fetal_skeletal_muscle_series": fetal_muscle_series_status(),
        "primary_outcome": outcome,
        "not_used": "limb chondrocyte and osteoblast specificity scores (stopping rule R2)",
    }
    _json(summary, OUT / "run_summary.json")
    return {"primary": primary, "tests": tests, "organ_tests": organ_tests, "genes": G, "summary": summary}


if __name__ == "__main__":
    res = run()
    print(json.dumps({k: res["primary"][k] for k in ("n_total", "effect", "ci95", "p_value", "outcome")}))
