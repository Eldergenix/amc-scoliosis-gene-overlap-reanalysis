"""M8 runner: cell type and developmental window (RNA).

``run()`` regenerates every file under results/m8/ and the data/processed/m8_* tables offline from the cache
(data/raw/external/). Design, panel map, score definitions, thresholds and the single primary test are fixed in
CHANGELOG_m8.md section 0 (logged before any outcome was joined). Run: python scripts/run_milestone.py m8
"""
from __future__ import annotations

import json

import numpy as np
import pandas as pd
import scipy.stats as st

from . import PROCESSED, RESULTS, SEED
from . import celltype_atlas as CA
from . import devwindow as DW
from . import hygiene as H
from . import m0 as M0
from . import mechanism as ME
from . import stats as S

OUT = RESULTS / "m8"
DESIGN_UTC = "2026-11-29T23:33:00+00:00"
PROBES = PROCESSED / "m8_source_probes.jsonl"
MIN_N, MIN_GROUP, MIN_ENTRIES = 100, 30, 2
BOOT = 2000
QUESTION = ("Are intersection genes (AMC and scoliosis) expressed in different fetal cell types or gestational "
            "windows than AMC-only genes?")
ATLAS_L = ("human embryonic limb cell atlas (Zhang et al. 2024; CELLxGENE dataset e595c979-c2de-4dad-8c02-8334a8e56de6; "
           "CZ CELLxGENE Discover summary cube; post-conception weeks 5-9 per the publication)")
ATLAS_C = "Cao et al. 2020 fetal atlas (GEO GSE156793 S6/S7; 72-129 days post conception per the publication)"
INT, AMC = "amc_sc_intersection", "amc_only"


def _slug(entry: str) -> str:
    return "z_" + entry.lower().replace("/", "_").replace(" ", "_")


def _fmt(df: pd.DataFrame, path) -> None:
    df.to_csv(path, index=False, float_format="%.10g", lineterminator="\n")


def _json(obj, path) -> None:
    path.write_text(json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n")


def _nan_none(x):
    return None if x is None or (isinstance(x, float) and not np.isfinite(x)) else x


def _by_hgnc(df: pd.DataFrame) -> pd.DataFrame:
    return df.sort_values("hgnc_id", key=lambda s: s.str[5:].astype(int)).reset_index(drop=True)


# ------------------------------------------------------------------------------------------------------ omnibus
def omnibus(A: pd.DataFrame, Z: pd.DataFrame, undetected: pd.Series, entries: list[str], *, analysis: str,
            atlas: str, role: str, drop_undetected: bool = False, boot: int = BOOT,
            calibrate: bool = False) -> tuple[list[dict], pd.DataFrame]:
    """Naive and covariate-adjusted omnibus test of the panel scores. Returns (two result rows, coefficient rows)."""
    d0 = A[A["ensembl_gene_id"].isin(Z.index)]
    if drop_undetected:
        d0 = d0[~d0["ensembl_gene_id"].map(undetected).astype(bool)]
    d = M0.design(d0)
    y = d["in_S"].to_numpy(float)
    cols = [_slug(e) for e in entries]
    P = Z.loc[d["ensembl_gene_id"], entries].to_numpy(float)
    base = {"analysis": analysis, "atlas": atlas, "role": role, "panel_entries": "|".join(entries),
            "n_in_A": int(len(A)), "n_in_atlas": int(len(d0)), "n": int(len(d)),
            "n_intersection": int(y.sum()), "n_amc_only": int((1 - y).sum()),
            "n_undetected": int(d["ensembl_gene_id"].map(undetected).sum())}
    assessable = len(d) >= MIN_N and min(y.sum(), (1 - y).sum()) >= MIN_GROUP and len(entries) >= MIN_ENTRIES
    rows, coefs = [], []
    for adjusted in (False, True):
        X = (d[["const"] + M0.COVARS] if adjusted else d[["const"]]).copy()
        for k, c in enumerate(cols):
            X[c] = P[:, k]
        r = {**base, "covariate_adjusted": adjusted, "assessable": bool(assessable)}
        if assessable:
            t = CA.block_test(X, y, cols)
            b = CA.composite_bootstrap(X, y, cols, B=boot, seed=SEED)
            r.update({"df": t["df"], "chi2": t["chi2"], "p": t["p"], "composite_or_per_sd": t["composite_or_per_sd"],
                      "ci_low": b["ci_low"], "ci_high": b["ci_high"], "bootstrap_B": b["B"],
                      "bootstrap_failed": b["failed_replicates"], "partial_r2_cox_snell": t["partial_r2_cox_snell"]})
            if calibrate:
                c = CA.null_calibration(X, y, cols, B=boot, seed=SEED)
                r.update({"p_parametric_bootstrap_post_hoc": c["p_parametric_bootstrap"],
                          "null_mean_chi2": c["null_mean_chi2"], "null_q95_chi2": c["null_q95_chi2"],
                          "chi2_q95_reference": c["chi2_q95_reference"], "calibration_failed": c["failed_replicates"]})
            joint = S.firth_logistic(X, y, test=cols).set_index("term")
            for k, (e, c) in enumerate(zip(entries, cols)):
                X1 = (d[["const"] + M0.COVARS] if adjusted else d[["const"]]).assign(**{c: P[:, k]})
                single = S.firth_logistic(X1, y, test=[c]).set_index("term").loc[c]
                for model, s in (("joint", joint.loc[c]), ("single_entry", single)):
                    coefs.append({"analysis": analysis, "atlas": atlas, "panel_entry": e, "model": model,
                                  "covariate_adjusted": adjusted, "n": int(len(d)), "log_or_per_z": s["beta"],
                                  "se": s["se"], "or_per_z": float(np.exp(s["beta"])),
                                  "or_ci_low": float(np.exp(s["ci_low"])), "or_ci_high": float(np.exp(s["ci_high"])),
                                  "p_plrt_uncorrected": s["p_plrt"], "label": "secondary, uncorrected"})
        else:
            r.update({"df": len(entries), "chi2": np.nan, "p": np.nan, "composite_or_per_sd": np.nan,
                      "ci_low": np.nan, "ci_high": np.nan, "bootstrap_B": 0, "bootstrap_failed": 0,
                      "partial_r2_cox_snell": np.nan})
        rows.append(r)
    return rows, pd.DataFrame(coefs)


# --------------------------------------------------------------------------------------------------- atlas tables
def _hgnc() -> pd.DataFrame:
    hg = pd.read_csv(H.HGNC_FILE, sep="\t", dtype=str, low_memory=False)
    hg = hg[(hg["status"] == "Approved") & hg["ensembl_gene_id"].notna()]
    return hg[["hgnc_id", "symbol", "locus_group", "ensembl_gene_id"]].drop_duplicates("ensembl_gene_id")


def _long(E: pd.DataFrame, Fr: pd.DataFrame, atlas: str, unit: str, ids: pd.Series, n_cells: dict | None) -> pd.DataFrame:
    keep = E.index[E.index.isin(ids.index)]
    e = E.loc[keep].rename_axis(index="ensembl_gene_id", columns="cell_type").stack().rename("expr").reset_index()
    e["frac_expressing"] = Fr.loc[keep].to_numpy().ravel()
    e.insert(0, "atlas", atlas)
    e.insert(2, "hgnc_id", e["ensembl_gene_id"].map(ids))
    e["expr_unit"] = unit
    e["n_cells"] = e["cell_type"].map(n_cells).astype("Int64") if n_cells else pd.array([pd.NA] * len(e), dtype="Int64")
    return e


def panel_map(limb_table: pd.DataFrame | None, cao_cols: list[str]) -> pd.DataFrame:
    rows = []
    for e in CA.PANEL:
        for atlas, has in (("limb_cellxgene", e in CA.PANEL_L), ("cao2020", e in CA.PANEL_C)):
            if atlas == "limb_cellxgene":
                labels = "|".join(CA.PANEL_L.get(e, []))
                retrieved = limb_table is not None
                n = int(limb_table.set_index("panel_entry")["n_cells"].get(e, 0)) if has and retrieved else None
            else:
                labels = CA.PANEL_C.get(e, "")
                retrieved = labels in cao_cols if has else True
                n = None
            if has and retrieved:
                status, reason = "assessed", ""
            elif has:
                status, reason = "not assessed", "atlas not retrieved"
            else:
                status = "not assessed"
                reason = CA.NOT_ASSESSED_REASON.get(e, "no matching cell-type label in this atlas")
            rows.append({"panel_entry": e, "atlas": atlas, "atlas_labels": labels, "status": status,
                         "reason_if_not_assessed": reason, "n_cells": n,
                         "pooling": "own cells of the listed Cell Ontology terms, forelimb + hindlimb pooled"
                         if atlas == "limb_cellxgene" and has else ("single author column" if has else "")})
    df = pd.DataFrame(rows)
    df["n_cells"] = df["n_cells"].astype("Int64")
    return df


def marker_qc(Z: pd.DataFrame, atlas: str, entry_cols: dict[str, str], hg: pd.DataFrame) -> pd.DataFrame:
    sym = hg.set_index("symbol")["ensembl_gene_id"]
    rows = []
    for entry, col in entry_cols.items():
        for m in CA.MARKERS[entry]:
            g = sym.get(m)
            r = {"atlas": atlas, "panel_entry": entry, "marker": m, "ensembl_gene_id": g}
            if g is None or g not in Z.index:
                r.update({"status": "not assessed (gene not in the retrieved atlas table)", "z": np.nan,
                          "rank_of_panel_cell_type": pd.NA, "n_cell_types": Z.shape[1], "z_positive": pd.NA})
            else:
                z = Z.loc[g]
                r.update({"status": "assessed", "z": float(z[col]),
                          "rank_of_panel_cell_type": int((z > z[col]).sum() + 1), "n_cell_types": Z.shape[1],
                          "z_positive": bool(z[col] > 0)})
            rows.append(r)
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------------------------- window analysis
def _firth_term(d: pd.DataFrame, y: np.ndarray, x: np.ndarray, name: str) -> list[dict]:
    out = []
    for adjusted in (False, True):
        X = (d[["const"] + M0.COVARS] if adjusted else d[["const"]]).assign(x=x)
        r = S.firth_logistic(X, y, test=["x"]).set_index("term").loc["x"]
        out.append({"test": name, "covariate_adjusted": adjusted, "n": int(len(d)), "n_intersection": int(y.sum()),
                    "n_amc_only": int((1 - y).sum()), "df": 1, "statistic": np.nan, "or": float(np.exp(r["beta"])),
                    "or_ci_low": float(np.exp(r["ci_low"])), "or_ci_high": float(np.exp(r["ci_high"])),
                    "p_uncorrected": r["p_plrt"], "label": "secondary, uncorrected"})
    return out


def window_tests(A: pd.DataFrame, wt: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Peak-window and prenatal-bias tests among expressed AMC genes with complete covariates."""
    a = A.merge(wt, on="ensembl_gene_id", how="inner")
    d = M0.design(a[a["expressed"]])
    y = d["in_S"].to_numpy(float)
    merged = DW.merge_small_windows(d["peak_window"])
    tab = pd.crosstab(merged, d["partition"]).reindex(columns=[INT, AMC], fill_value=0)
    rows = []
    cats = list(tab.index)
    if len(cats) >= 2:
        chi2, p, dof, _ = st.chi2_contingency(tab.to_numpy(), correction=False)
        rows.append({"test": "peak window (categories) vs partition, chi-square of independence",
                     "covariate_adjusted": False, "n": int(len(d)), "n_intersection": int(y.sum()),
                     "n_amc_only": int((1 - y).sum()), "df": int(dof), "statistic": float(chi2), "or": np.nan,
                     "or_ci_low": np.nan, "or_ci_high": np.nan, "p_uncorrected": float(p),
                     "label": "secondary, uncorrected"})
        ref = tab.sum(1).idxmax()
        dums = [c for c in cats if c != ref]
        for adjusted in (False, True):
            X = (d[["const"] + M0.COVARS] if adjusted else d[["const"]]).copy()
            names = []
            for k, c in enumerate(dums):
                X[f"w{k}"] = (merged == c).to_numpy(float)
                names.append(f"w{k}")
            t = CA.block_test(X, y, names)
            rows.append({"test": f"peak window dummies (reference: {ref}), penalized LR in the Firth model",
                         "covariate_adjusted": adjusted, "n": int(len(d)), "n_intersection": int(y.sum()),
                         "n_amc_only": int((1 - y).sum()), "df": t["df"], "statistic": t["chi2"], "or": np.nan,
                         "or_ci_low": np.nan, "or_ci_high": np.nan, "p_uncorrected": t["p"],
                         "label": "secondary, uncorrected"})
    pre = d["peak_prenatal"].to_numpy(float)
    if min(pre.sum(), (1 - pre).sum()) >= DW.MIN_WINDOW_GENES:
        rows += _firth_term(d, y, pre, "peak in a prenatal window (W1-W3) vs postnatal (W4-W5), odds ratio")
    pb = d["prenatal_bias"].to_numpy(float)
    rows += _firth_term(d, y, (pb - pb.mean()) / pb.std(ddof=0), "prenatal-bias index, odds ratio per SD")
    counts = tab.reset_index()
    counts.columns = ["peak_window_merged", "n_intersection", "n_amc_only"]
    return pd.DataFrame(rows), counts


# -------------------------------------------------------------------------------- fetal-restricted and paralogues
def fetal_tables(A: pd.DataFrame, tidy: pd.DataFrame, cao_skm: pd.Series, gtex: pd.Series) -> pd.DataFrame:
    ext = DW.organ_extremes(tidy)
    ext["fr_a"] = DW.fetal_restricted(ext["prenatal_max_tpm"], ext["postnatal_max_tpm"])
    g = ext.groupby("ensembl_gene_id")
    gene = pd.DataFrame({"evodevo_prenatal_max_tpm": g["prenatal_max_tpm"].max(),
                         "evodevo_postnatal_max_tpm": g["postnatal_max_tpm"].max(),
                         "fr_a_any_organ": g["fr_a"].any(),
                         "fr_a_organs": ext[ext["fr_a"]].groupby("ensembl_gene_id")["organ"].agg(";".join)})
    gene["fr_a_organs"] = gene["fr_a_organs"].fillna("")
    gene["fr_a_strict"] = gene["fr_a_any_organ"] & (gene["evodevo_postnatal_max_tpm"] < DW.TPM_ADULT_MAX)
    out = A[["hgnc_id", "approved_symbol", "partition", "ensembl_gene_id"]].merge(gene.reset_index(), how="left",
                                                                                   on="ensembl_gene_id")
    out["evodevo_status"] = np.where(out["evodevo_prenatal_max_tpm"].isna(), "not assessed (gene absent from Evo-Devo)",
                                     "assessed")
    out["fr_a_organs"] = out["fr_a_organs"].fillna("")
    out["cao_skeletal_muscle_cells_tpm"] = out["ensembl_gene_id"].map(cao_skm)
    out["gtex_muscle_skeletal_tpm"] = out["ensembl_gene_id"].map(gtex)
    ok = out["cao_skeletal_muscle_cells_tpm"].notna() & out["gtex_muscle_skeletal_tpm"].notna()
    out["fr_b_status"] = np.where(ok, "assessed", "not assessed (gene absent from Cao 2020 or GTEx)")
    out["fr_b_skeletal_muscle"] = DW.fetal_restricted(out["cao_skeletal_muscle_cells_tpm"],
                                                     out["gtex_muscle_skeletal_tpm"]) & ok.to_numpy()
    for c in ("fr_a_any_organ", "fr_a_strict"):
        out[c] = out[c].fillna(False).astype(bool)
    out["fetal_restricted_any"] = out["fr_a_any_organ"] | out["fr_b_skeletal_muscle"]
    return _by_hgnc(out)


def paralogue_pairs(fr: pd.DataFrame, ext_all: pd.DataFrame, par: pd.DataFrame, cao_skm: pd.Series,
                    gtex: pd.Series, hg: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    """Replacement candidates: gene fetal-restricted in a context, paralogue adult-predominant in the same context."""
    pc = hg[hg["locus_group"] == "protein-coding gene"].set_index("ensembl_gene_id")
    sym = fr.set_index("ensembl_gene_id")
    ext = ext_all.set_index(["ensembl_gene_id", "organ"])
    amc_ids = set(fr["ensembl_gene_id"])
    rows, n_eval, n_noexpr = [], {"evodevo": 0, "skeletal_muscle": 0}, {"evodevo": 0, "skeletal_muscle": 0}
    par = par[par["paralogue_ensembl_id"].isin(pc.index)]
    for r in par.itertuples(index=False):
        g, p = r.ensembl_gene_id, r.paralogue_ensembl_id
        base = {"hgnc_id": sym.at[g, "hgnc_id"], "gene": sym.at[g, "approved_symbol"], "partition": sym.at[g, "partition"],
                "ensembl_gene_id": g, "paralogue_hgnc_id": pc.at[p, "hgnc_id"], "paralogue": pc.at[p, "symbol"],
                "paralogue_ensembl_id": p, "paralogue_is_amc_gene": p in amc_ids, "paralogue_type": r.paralogue_type,
                "taxonomy_level": r.taxonomy_level}
        for organ in (sym.at[g, "fr_a_organs"].split(";") if sym.at[g, "fr_a_organs"] else []):
            if (p, organ) not in ext.index:
                n_noexpr["evodevo"] += 1
                continue
            n_eval["evodevo"] += 1
            pe, ge = ext.loc[(p, organ)], ext.loc[(g, organ)]
            if DW.replacement(pe["prenatal_max_tpm"], pe["postnatal_max_tpm"]):
                rows.append({**base, "context": f"Evo-Devo {organ}", "gene_fetal_max_tpm": ge["prenatal_max_tpm"],
                             "gene_adult_max_tpm": ge["postnatal_max_tpm"],
                             "paralogue_fetal_max_tpm": pe["prenatal_max_tpm"],
                             "paralogue_adult_max_tpm": pe["postnatal_max_tpm"]})
        if bool(sym.at[g, "fr_b_skeletal_muscle"]):
            if p not in cao_skm.index or p not in gtex.index:
                n_noexpr["skeletal_muscle"] += 1
                continue
            n_eval["skeletal_muscle"] += 1
            if DW.replacement(cao_skm[p], gtex[p]):
                rows.append({**base, "context": "skeletal muscle (Cao 2020 fetal cells vs GTEx v8 adult tissue)",
                             "gene_fetal_max_tpm": cao_skm[g], "gene_adult_max_tpm": gtex[g],
                             "paralogue_fetal_max_tpm": cao_skm[p], "paralogue_adult_max_tpm": gtex[p]})
    cols = ["hgnc_id", "gene", "partition", "ensembl_gene_id", "paralogue_hgnc_id", "paralogue", "paralogue_ensembl_id",
            "paralogue_is_amc_gene", "paralogue_type", "taxonomy_level", "context", "gene_fetal_max_tpm",
            "gene_adult_max_tpm", "paralogue_fetal_max_tpm", "paralogue_adult_max_tpm"]
    df = pd.DataFrame(rows, columns=cols).sort_values(["gene", "context", "paralogue"]).reset_index(drop=True)
    return df, {"pairs_evaluated": n_eval, "pairs_not_assessed_no_expression_row": n_noexpr}


def positive_control(fr: pd.DataFrame, pairs: pd.DataFrame, par: pd.DataFrame, ext_all: pd.DataFrame,
                     cao_skm: pd.Series, gtex: pd.Series, hg: pd.DataFrame) -> dict:
    sym = hg.set_index("symbol")["ensembl_gene_id"]
    g, e = sym["CHRNG"], sym["CHRNE"]
    row = fr[fr["ensembl_gene_id"] == g]
    ex = ext_all.set_index(["ensembl_gene_id", "organ"])

    def organs(x):
        return {o: {"prenatal_max_tpm": float(ex.loc[(x, o), "prenatal_max_tpm"]),
                    "postnatal_max_tpm": float(ex.loc[(x, o), "postnatal_max_tpm"])}
                for o in DW.ORGANS5 if (x, o) in ex.index}

    def val(s, x):
        return _nan_none(float(s[x])) if x in s.index else None
    pr = pairs[(pairs["ensembl_gene_id"] == g) & (pairs["paralogue_ensembl_id"] == e)]
    listed = bool(((par["ensembl_gene_id"] == g) & (par["paralogue_ensembl_id"] == e)).any())
    return {"CHRNG_ensembl_gene_id": g, "CHRNE_ensembl_gene_id": e, "CHRNG_in_AMC_catalogue": bool(len(row)),
            "CHRNG_fetal_restricted_FR_A_evodevo": bool(row["fr_a_any_organ"].iloc[0]) if len(row) else None,
            "CHRNG_FR_A_organs": row["fr_a_organs"].iloc[0] if len(row) else None,
            "CHRNG_fetal_restricted_FR_B_skeletal_muscle": bool(row["fr_b_skeletal_muscle"].iloc[0]) if len(row) else None,
            "CHRNG_recovered_as_fetal_restricted": bool(row["fetal_restricted_any"].iloc[0]) if len(row) else None,
            "CHRNE_listed_as_Ensembl_paralogue_of_CHRNG": listed,
            "CHRNG_to_CHRNE_recovered_as_replacement_pair": bool(len(pr)),
            "contexts_of_recovered_pair": sorted(pr["context"]),
            "values": {"CHRNG": {"cao_skeletal_muscle_cells_tpm": val(cao_skm, g), "gtex_muscle_skeletal_tpm": val(gtex, g),
                                 "evodevo": organs(g)},
                       "CHRNE": {"cao_skeletal_muscle_cells_tpm": val(cao_skm, e), "gtex_muscle_skeletal_tpm": val(gtex, e),
                                 "evodevo": organs(e)}},
            "thresholds": {"fetal_min_tpm": DW.TPM_FETAL, "adult_max_tpm_exclusive": DW.TPM_ADULT_MAX,
                           "paralogue_adult_min_tpm": DW.TPM_EXPRESSED, "paralogue_fold": DW.REPLACEMENT_FOLD},
            "note": "thresholds were fixed in the design before any list was inspected and were not changed"}


# ------------------------------------------------------------------------------------------------------------ run
def run() -> dict:
    OUT.mkdir(parents=True, exist_ok=True)
    cov = pd.read_parquet(PROCESSED / "gene_covariates.parquet")
    A = cov[cov["in_A"]].copy()
    hg = _hgnc()
    ids_pc = hg[(hg["locus_group"] == "protein-coding gene") | hg["ensembl_gene_id"].isin(cov["ensembl_gene_id"])]
    ids_pc = ids_pc.set_index("ensembl_gene_id")["hgnc_id"]

    # ---- atlas C (Cao 2020)
    caoT, caoF = CA.load_cao()
    ZC, undC = CA.specificity(np.log2(1 + caoT))
    ZCf, undCf = CA.specificity(caoF)
    entries_C = [e for e in CA.PANEL if e in CA.PANEL_C and CA.PANEL_C[e] in caoT.columns]
    zc = ZC[[CA.PANEL_C[e] for e in entries_C]].set_axis(entries_C, axis=1)
    zcf = ZCf[[CA.PANEL_C[e] for e in entries_C]].set_axis(entries_C, axis=1)

    # ---- atlas L (limb, CELLxGENE)
    limb = CA.load_limb()
    limb_table, limb_ok = None, False
    if limb is not None:
        long, cts, limb_check = limb
        EL, FL, limb_table = CA.limb_matrices(long, cts, CA.PANEL_L)
        ZL, undL = CA.specificity(EL)
        ZLf, _ = CA.specificity(FL)
        ELa, _, _ = CA.limb_matrices(long, cts, CA.PANEL_L_ALT)
        ZLa, undLa = CA.specificity(ELa)
        entries_L = [e for e in CA.PANEL if e in CA.PANEL_L]
        limb_ok = set(M0.design(A)["ensembl_gene_id"]) <= set(EL.index)

    # ---- reusable tables
    pm = panel_map(limb_table if limb_ok else None, list(caoT.columns))
    _fmt(pm, PROCESSED / "m8_celltype_panel_map.csv")
    parts = [_long(caoT, caoF, "cao2020", "TPM-like (author aggregate, columns sum to 1e6)", ids_pc, None)]
    if limb is not None:
        parts.append(_long(EL, FL, "limb_cellxgene", "mean ln(CPTT+1) over all cells of the type", ids_pc,
                           dict(zip(limb_table["cell_type"], limb_table["n_cells"]))))
    expr = pd.concat(parts, ignore_index=True)
    expr.to_parquet(PROCESSED / "m8_celltype_expression.parquet", index=False, compression="zstd")

    cell_rows = [pd.DataFrame({"atlas": "cao2020", "cell_type": caoT.columns,
                               "n_cells": pd.array([pd.NA] * caoT.shape[1], dtype="Int64"),
                               "panel_entry": [next((e for e, c in CA.PANEL_C.items() if c == col), "")
                                               for col in caoT.columns], "cl_terms": ""})]
    if limb is not None:
        cell_rows.append(limb_table.assign(atlas="limb_cellxgene", n_cells=limb_table["n_cells"].astype("Int64"))[
            ["atlas", "cell_type", "n_cells", "panel_entry", "cl_terms"]])
    _fmt(pd.concat(cell_rows, ignore_index=True), OUT / "atlas_celltypes.csv")

    # ---- omnibus tests
    rows, coefs = [], []

    def add(*args, **kw):
        r, c = omnibus(A, *args, **kw)
        rows.extend(r)
        coefs.append(c)

    primary_atlas = "limb_cellxgene" if limb_ok else "cao2020"
    if limb_ok:
        add(ZL, undL, entries_L, analysis="primary: atlas L, 5 panel entries", atlas="limb_cellxgene", role="primary",
            calibrate=True)
        add(zc, undC, entries_C, analysis="replication: atlas C, 3 panel entries", atlas="cao2020", role="secondary")
        add(ZLf, undL, entries_L, analysis="sensitivity a: fraction-based score, atlas L", atlas="limb_cellxgene",
            role="secondary")
        add(ZL, undL, entries_L, analysis="sensitivity b: undetected genes dropped, atlas L", atlas="limb_cellxgene",
            role="secondary", drop_undetected=True)
        add(ZLa, undLa, entries_L, analysis="sensitivity c: alternative myocyte and tenocyte maps, atlas L",
            atlas="limb_cellxgene", role="secondary")
    else:
        add(zc, undC, entries_C, analysis="primary (contingency): atlas C, 3 panel entries", atlas="cao2020",
            role="primary", calibrate=True)
        add(zcf, undCf, entries_C, analysis="sensitivity a: fraction-based score, atlas C", atlas="cao2020",
            role="secondary")
        add(zc, undC, entries_C, analysis="sensitivity b: undetected genes dropped, atlas C", atlas="cao2020",
            role="secondary", drop_undetected=True)
    omni = pd.DataFrame(rows)
    omni["p_label"] = np.where((omni["role"] == "primary") & omni["covariate_adjusted"], "primary, raw",
                               "secondary, uncorrected")
    _fmt(omni, OUT / "omnibus_tests.csv")
    _fmt(pd.concat(coefs, ignore_index=True), OUT / "panel_coefficients.csv")

    # ---- per-gene scores and label QC
    sc = A[["hgnc_id", "approved_symbol", "partition", "ensembl_gene_id"]].copy()
    for e in entries_C:
        sc[f"cao_{_slug(e)}"] = sc["ensembl_gene_id"].map(zc[e])
    sc["cao_undetected"] = sc["ensembl_gene_id"].map(undC)
    if limb is not None:
        for e in entries_L:
            sc[f"limb_{_slug(e)}"] = sc["ensembl_gene_id"].map(ZL[e])
        sc["limb_undetected"] = sc["ensembl_gene_id"].map(undL)
    _fmt(_by_hgnc(sc), OUT / "gene_specificity_scores.csv")
    qc = [marker_qc(ZC, "cao2020", {e: CA.PANEL_C[e] for e in entries_C}, hg)]
    if limb is not None:
        qc.append(marker_qc(ZL, "limb_cellxgene", {e: e for e in entries_L}, hg))
    qc = pd.concat(qc, ignore_index=True)
    _fmt(qc, OUT / "label_qc_markers.csv")

    # ---- developmental windows (Evo-Devo)
    wide, evodevo_source = DW.evodevo_wide()
    tidy = DW.evodevo_tidy(wide, ME.evodevo_groups())
    ts = tidy[tidy["ensembl_gene_id"].isin(ids_pc.index)].copy()
    ts.insert(1, "hgnc_id", ts["ensembl_gene_id"].map(ids_pc))
    ts.to_parquet(PROCESSED / "m8_evodevo_timeseries.parquet", index=False, compression="zstd")
    tidy_A = tidy[tidy["ensembl_gene_id"].isin(A["ensembl_gene_id"])]
    wt = DW.window_table(tidy_A)
    wg = A[["hgnc_id", "approved_symbol", "partition", "ensembl_gene_id"]].merge(wt, on="ensembl_gene_id", how="left")
    wg["status"] = np.where(wg["peak_window"].isna(), "not assessed (gene absent from Evo-Devo)", "assessed")
    _fmt(_by_hgnc(wg), OUT / "evodevo_window_per_gene.csv")
    wtests, wcounts = window_tests(A, wt)
    _fmt(wtests, OUT / "window_tests.csv")
    _fmt(wcounts, OUT / "window_counts.csv")

    # ---- fetal-restricted genes and paralogue replacement
    cao_skm = caoT[CA.PANEL_C["skeletal myocyte"]]
    gtex = DW.gtex_muscle()
    fr = fetal_tables(A, tidy_A, cao_skm, gtex)
    _fmt(fr, OUT / "fetal_restricted_genes.csv")
    ext_all = DW.organ_extremes(tidy)
    par, par_missing = DW.load_paralogues(sorted(A["ensembl_gene_id"]))
    pairs, pstat = paralogue_pairs(fr, ext_all, par, cao_skm, gtex, hg)
    _fmt(pairs, OUT / "paralogue_replacement_pairs.csv")
    pc_json = positive_control(fr, pairs, par, ext_all, cao_skm, gtex, hg)
    _json(pc_json, OUT / "positive_control_chrng.json")
    fr_rows = []
    dA = M0.design(A.merge(fr[["ensembl_gene_id", "fr_a_any_organ", "fr_b_skeletal_muscle", "fetal_restricted_any"]],
                           on="ensembl_gene_id"))
    yA = dA["in_S"].to_numpy(float)
    for col, name in (("fr_a_any_organ", "fetal-restricted FR-A (Evo-Devo, any organ) vs partition, odds ratio"),
                      ("fr_b_skeletal_muscle", "fetal-restricted FR-B (skeletal muscle) vs partition, odds ratio"),
                      ("fetal_restricted_any", "fetal-restricted (FR-A or FR-B) vs partition, odds ratio")):
        x = dA[col].to_numpy(float)
        if x.sum() >= 10:
            for r in _firth_term(dA, yA, x, name):
                fr_rows.append({**r, "n_carriers": int(x.sum()), "status": "assessed"})
        else:
            fr_rows.append({"test": name, "covariate_adjusted": True, "n": int(len(dA)), "n_intersection": int(yA.sum()),
                            "n_amc_only": int((1 - yA).sum()), "df": 1, "statistic": np.nan, "or": np.nan,
                            "or_ci_low": np.nan, "or_ci_high": np.nan, "p_uncorrected": np.nan,
                            "label": "secondary, uncorrected", "n_carriers": int(x.sum()),
                            "status": "not assessed (fewer than 10 genes carry the call)"})
    _fmt(pd.DataFrame(fr_rows), OUT / "fetal_restricted_tests.csv")

    # ---- source probes (log written when the hosts were probed)
    probes = pd.DataFrame([json.loads(ln) for ln in PROBES.read_text().splitlines() if ln.strip()])
    _fmt(probes.drop(columns=["body_head"], errors="ignore"), OUT / "source_probes.csv")

    # ---- primary test record
    prim = omni[(omni["role"] == "primary") & omni["covariate_adjusted"]].iloc[0]
    naive = omni[(omni["role"] == "primary") & ~omni["covariate_adjusted"]].iloc[0]
    assessable = bool(prim["assessable"])
    assessed = prim["panel_entries"].split("|")
    not_assessed = [e for e in CA.PANEL if e not in assessed]
    caveats = [
        "Panel entries not assessed (no matching cell-type label in a retrievable fetal aggregate): "
        + ", ".join(not_assessed) + ". The omnibus test covers the remaining entries only.",
        "The composite odds ratio is >= 1 by construction; its bootstrap interval cannot include 1 and is not a test.",
        "Specificity is relative to the cell types of one atlas; cell types absent from the atlas cannot contribute.",
    ]
    if limb_ok:
        caveats += [
            "Atlas L covers post-conception weeks 5-9 (embryonic limb), earlier than the onset of fetal akinesia; "
            "the myocyte group has 1,656 of 124,311 cells.",
            "Atlas L aggregates are portal-computed (CZ CELLxGENE Discover) and un-rolled with Cell Ontology "
            "v2024-04-05; gestational age and dataset identity rest on the portal's tissue-to-dataset listing.",
        ]
    else:
        caveats.append("Contingency branch: atlas L was not retrieved; chondrocyte and osteoblast are not assessed.")
    primary = {
        "step": "M8", "question": QUESTION,
        "primary_test": (f"Firth-penalized logistic regression of intersection (1) vs AMC-only (0) membership on the "
                         f"per-gene specificity z-scores of the assessed panel cell types ({', '.join(assessed)}) in "
                         f"the {ATLAS_L if limb_ok else ATLAS_C}, adjusted for the four M0 covariates; penalized "
                         f"likelihood-ratio test of the joint contribution of the panel scores "
                         f"(df = {int(prim['df'])}), two-sided (omnibus), raw p."),
        "direction": "two-sided (omnibus)",
        "design_logged_utc": DESIGN_UTC, "atlas": primary_atlas,
        "n_total": int(prim["n"]), "n_by_group": {INT: int(prim["n_intersection"]), AMC: int(prim["n_amc_only"])},
        "effect_name": "odds ratio per 1 SD of the fitted panel composite, exp(sqrt(b'Sb))",
        "effect": _nan_none(float(prim["composite_or_per_sd"])),
        "ci95": [_nan_none(float(prim["ci_low"])), _nan_none(float(prim["ci_high"]))],
        "ci_method": f"percentile bootstrap of genes stratified by outcome, B = {BOOT}, seed {SEED}",
        "chi2": _nan_none(float(prim["chi2"])), "df": int(prim["df"]),
        "partial_r2_cox_snell": _nan_none(float(prim["partial_r2_cox_snell"])),
        "p_value": _nan_none(float(prim["p"])) if assessable else None,
        "outcome": ("supported" if prim["p"] < 0.05 else "not supported") if assessable else "not assessable",
        "reason_if_not_assessable": "" if assessable else
        f"fewer than {MIN_N} genes, fewer than {MIN_GROUP} per group or fewer than {MIN_ENTRIES} assessed panel entries",
        "covariate_adjusted": True,
        "unadjusted": {"chi2": _nan_none(float(naive["chi2"])), "df": int(naive["df"]),
                       "p_value": _nan_none(float(naive["p"])), "effect": _nan_none(float(naive["composite_or_per_sd"])),
                       "ci95": [_nan_none(float(naive["ci_low"])), _nan_none(float(naive["ci_high"]))],
                       "n_total": int(naive["n"])},
        "panel_entries_assessed": assessed, "panel_entries_not_assessed": not_assessed,
        "calibration_check_post_hoc": {
            "description": "parametric bootstrap of the omnibus statistic under the fitted covariates-only null "
                           "(added after the primary result was seen; does not replace the pre-registered p-value)",
            "p_parametric_bootstrap": _nan_none(float(prim["p_parametric_bootstrap_post_hoc"])),
            "null_mean_chi2": _nan_none(float(prim["null_mean_chi2"])),
            "null_q95_chi2": _nan_none(float(prim["null_q95_chi2"])),
            "chi2_q95_reference": _nan_none(float(prim["chi2_q95_reference"])), "B": BOOT} if assessable else None,
        "caveats": caveats,
    }
    _json(primary, OUT / "m8_primary_test.json")

    summary = {
        "primary_atlas": primary_atlas, "limb_atlas_retrieved_for_all_analysed_genes": bool(limb_ok),
        "limb_atlas": ({"genes_retrieved": int(limb_check["n_genes"]), "snapshot_id": limb_check["snapshot_id"],
                        "batches_cached": len(CA.limb_batches()), "tissues": limb_check["tissues"],
                        "n_reference_cell_types": int(limb_table.shape[0])} if limb is not None else None),
        "cao_atlas": {"genes": int(caoT.shape[0]), "cell_types": int(caoT.shape[1])},
        "celltype_expression_rows": int(len(expr)),
        "celltype_expression_genes": {k: int(v) for k, v in expr.groupby("atlas")["ensembl_gene_id"].nunique().items()},
        "evodevo_source": evodevo_source, "evodevo_timeseries_genes": int(ts["ensembl_gene_id"].nunique()),
        "evodevo_amc_genes_assessed": int((wg["status"] == "assessed").sum()),
        "evodevo_amc_genes_expressed": int((wg["expressed"] == True).sum()),  # noqa: E712 (NaN-safe)
        "peak_window_counts": {k: int(v) for k, v in wg["peak_window"].value_counts().sort_index().items()},
        "fetal_restricted": {"fr_a_any_organ": int(fr["fr_a_any_organ"].sum()), "fr_a_strict": int(fr["fr_a_strict"].sum()),
                             "fr_b_skeletal_muscle": int(fr["fr_b_skeletal_muscle"].sum()),
                             "any": int(fr["fetal_restricted_any"].sum()),
                             "fr_b_not_assessed": int((fr["fr_b_status"] != "assessed").sum()),
                             "evodevo_not_assessed": int((fr["evodevo_status"] != "assessed").sum())},
        "paralogues": {"amc_genes_with_cached_response": int(len(A) - len(par_missing)),
                       "amc_genes_not_assessed": len(par_missing), "paralogue_links": int(len(par)),
                       "replacement_pairs": int(len(pairs)),
                       "genes_with_replacement_pair": int(pairs["ensembl_gene_id"].nunique()), **pstat},
        "label_qc": {"assessed": int((qc["status"] == "assessed").sum()),
                     "z_positive": int((qc["z_positive"] == True).sum())},  # noqa: E712
        "positive_control_chrng_recovered_fetal_restricted": pc_json["CHRNG_recovered_as_fetal_restricted"],
        "positive_control_chrng_to_chrne_pair_recovered": pc_json["CHRNG_to_CHRNE_recovered_as_replacement_pair"],
    }
    _json(summary, OUT / "m8_summary.json")
    return {"primary": primary, "summary": summary}


if __name__ == "__main__":
    print(json.dumps(run()["primary"], indent=1))
