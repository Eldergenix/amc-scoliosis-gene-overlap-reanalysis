"""M25 runner: signed pathway reasoning and cell-cell signalling.

Run with ``python scripts/run_milestone.py m25``.  Works offline from the cache (data/raw/external/); the two OmniPath
tables are fetched with ``amc_sc.ligrec.fetch_all()``.  Design and the single primary test: CHANGELOG_m25.md,
section 0 (logged before any table was merged with another).
"""
from __future__ import annotations

import hashlib
import json
import math

import numpy as np
import pandas as pd

from . import EXTERNAL, PROCESSED, RESULTS, SEED
from . import causal as CA
from . import firthx as FX
from . import ligrec as LR
from . import m0 as M0
from . import signreason as SR

OUT = RESULTS / "m25"
DESIGN_LOGGED_UTC = "2026-11-30T17:07:17+00:00"
ATLAS_L, ATLAS_C = "limb_cellxgene", "cao2020"
M, CH, T = "skeletal myocyte", "chondrocyte", "tenocyte/fibroblast"
CAO_M, CAO_T = "Muscle-Skeletal muscle cells", "Muscle-Stromal cells"
MIN_AMC, MIN_EVENTS = 20, 10
S1_MIN_N, S1_MIN_GROUP, S1_MIN_X = 40, 15, 8
POWER_GRID = np.round(np.arange(1.1, 10.0001, 0.1), 1)
POSTHOC_THRESHOLDS = (0.005, 0.01, 0.02)      # added after the primary was found not assessable (deviation D2)
POSTHOC_LABEL = "POST HOC exploratory (added after the primary result was seen), uncorrected"
FLOAT_FMT = "%.10g"
QUESTION = ("Are genes that take part in ligand-receptor signalling between fetal skeletal myocytes and chondrocytes "
            "enriched for AMC genes, relative to ligand/receptor genes with the same role and expression?")
PRIMARY_STATEMENT = (
    "Among ligand or receptor genes (OmniPath ligrecextra, single-protein pairs with composite ligand and receptor "
    "roles, at least two resources) that are expressed (at least 10% of cells) in skeletal myocytes or chondrocytes "
    "of the human embryonic limb atlas, AMC genes more often take part in at least one active myocyte-chondrocyte "
    "pair (either direction) than other genes with the same role (ligand, receptor, both), the same expression "
    "pattern (myocyte only, chondrocyte only, both) and the same expression level in the two cell types: Firth "
    "logistic regression, odds ratio of AMC membership with 95% profile-penalized-likelihood interval, one-sided "
    "penalized likelihood-ratio test (H1: odds ratio > 1). Supported if one-sided p < 0.05 and odds ratio > 1. Not "
    "assessable if fewer than 20 AMC genes are in the analysed set or fewer than 10 analysed genes have either "
    "outcome.")
CAVEATS = [
    "Co-expression of a ligand and its receptor in two cell types of dissociated tissue does not show that the cells "
    "signal to each other; the atlas has no spatial information.",
    "Limb atlas at post-conception weeks 5-9 (portal summary of M8, 1,656 myocytes); not spine and not later fetal "
    "muscle.",
    "The number of annotated partners in ligand-receptor databases grows with how much a gene has been studied, and "
    "AMC genes are disease genes; the primary test matches on role and expression only (sensitivity S4f adds partner "
    "number and publication count).",
    "The comparison universe is ligand/receptor genes only; whether AMC genes are ligands or receptors more often "
    "than other genes is a separate, descriptive table (S5).",
    "One-sided raw p-value; multiplicity across the Tier 3 family is handled by the lead.",
]


# ---------------------------------------------------------------------------------------------------------- helpers
def _clean(o):
    if isinstance(o, dict):
        return {str(k): _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, (np.bool_, bool)):
        return bool(o)
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, (np.floating, float)):
        f = float(o)
        return f if math.isfinite(f) else None
    if isinstance(o, np.ndarray):
        return [_clean(v) for v in o.tolist()]
    return o


def _dump(path, obj):
    path.write_text(json.dumps(_clean(obj), indent=2) + "\n")


def _csv(df: pd.DataFrame, name: str) -> None:
    df.to_csv(OUT / name, index=False, float_format=FLOAT_FMT)


def load_inputs() -> dict:
    hgnc = pd.read_csv(EXTERNAL / "hgnc" / "hgnc_complete_set.txt", sep="\t", dtype=str, low_memory=False)
    up2hgnc, n_amb = CA.uniprot_to_hgnc(hgnc)
    ok = hgnc[hgnc["status"] == "Approved"]
    coding = set(ok.loc[ok["locus_group"] == "protein-coding gene", "hgnc_id"])
    cat = pd.read_parquet(PROCESSED / "harmonized_gene_sets.parquet")
    ex = pd.read_parquet(PROCESSED / "m8_celltype_expression.parquet",
                         columns=["atlas", "hgnc_id", "cell_type", "expr", "frac_expressing"])
    atl = {}
    for atlas, cells in ((ATLAS_L, [M, CH, T]), (ATLAS_C, [CAO_M, CAO_T])):
        sub = ex[(ex["atlas"] == atlas) & ex["cell_type"].isin(cells)]
        assert not sub.duplicated(["hgnc_id", "cell_type"]).any()
        frac = sub.pivot(index="hgnc_id", columns="cell_type", values="frac_expressing")
        expr = sub.pivot(index="hgnc_id", columns="cell_type", values="expr")
        missing = [c for c in cells if c not in frac.columns]
        if atlas == ATLAS_C:
            expr = np.log2(1 + expr)
        atl[atlas] = {"frac": frac, "expr": expr, "missing": missing}
    return {"hgnc": hgnc, "up2hgnc": up2hgnc, "n_ambiguous_uniprot": n_amb, "coding": coding, "cat": cat,
            "symbol": dict(zip(hgnc["hgnc_id"], hgnc["symbol"])), "atlas": atl,
            "ligrec": pd.read_csv(EXTERNAL / LR.LIGREC_NAME, sep="\t", dtype=str),
            "intercell": pd.read_csv(EXTERNAL / LR.INTERCELL_NAME, sep="\t", dtype=str),
            "cov": pd.read_parquet(PROCESSED / "gene_covariates.parquet"),
            "gw": pd.read_parquet(PROCESSED / "m15_genomewide_features.parquet",
                                  columns=["hgnc_id", "pubmed_count_cut"])}


# ------------------------------------------------------------------------------------------------ part 2: analyses
def _assessable(c: dict) -> str:
    reasons = []
    if c["n_amc"] < MIN_AMC:
        reasons.append(f"{c['n_amc']} AMC genes in the analysed set (< {MIN_AMC})")
    if c["n_y1"] < MIN_EVENTS:
        reasons.append(f"{c['n_y1']} genes with y = 1 (< {MIN_EVENTS})")
    if c["n"] - c["n_y1"] < MIN_EVENTS:
        reasons.append(f"{c['n'] - c['n_y1']} genes with y = 0 (< {MIN_EVENTS})")
    return "; ".join(reasons)


def _fit_row(base: dict, model: str, X: pd.DataFrame, y: np.ndarray, a: np.ndarray, check: bool = True) -> dict:
    row = {**base, "model": model, **LR.counts_2x2(a, y), "covariates": "+".join(c for c in X.columns
                                                                                 if c not in ("const", "amc")),
           "dropped_constant_columns": "|".join(X.attrs.get("dropped", [])), "assessable": True,
           "reason_not_assessable": "", "odds_ratio": np.nan, "ci95_low": np.nan, "ci95_high": np.nan,
           "beta": np.nan, "se_wald": np.nan, "p_two_sided": np.nan, "p_one_sided": np.nan}
    reason = _assessable(row) if check else ""
    if reason:
        row.update({"assessable": False, "reason_not_assessable": reason})
        return row
    try:
        row.update(LR.firth_amc(X, y))
    except (FX.FirthNotConverged, np.linalg.LinAlgError, ValueError) as exc:
        row.update({"assessable": False, "reason_not_assessable": f"not estimable: {exc}"})
    return row


def analyse(base: dict, pairs: pd.DataFrame, atl: dict, cell_pairs, amc: set, thr: float = LR.THRESHOLD,
            directions: str = "both", extra_fn=None) -> tuple[list[dict], pd.DataFrame]:
    """Matched model on U_e plus the two unmatched versions (U_e and U).  Returns rows and the gene table."""
    p, n_drop = LR.restrict_to_atlas(pairs, set(atl["frac"].index))
    t = LR.gene_table(p, atl["frac"], atl["expr"], cell_pairs, thr, directions)
    t["amc"] = t["hgnc_id"].isin(amc)
    cells = [c[2:] for c in t.columns if c.startswith("e_")]
    base = {**base, "threshold": thr, "directions": directions, "n_pairs": int(len(p)),
            "n_pairs_dropped_no_atlas_row": n_drop, "n_universe": int(len(t)),
            "n_universe_amc": int(t["amc"].sum())}
    extra, te = None, t
    if extra_fn is not None:
        te, extra = extra_fn(t)
    X = LR.matched_design(te, cells, extra)
    d = te.loc[X.index]
    rows = [_fit_row(base, "matched", X, d["y"].to_numpy(float), d["amc"].to_numpy())]
    if extra_fn is None:
        X0 = pd.DataFrame({"const": 1.0, "amc": d["amc"].astype(float)}, index=d.index)
        rows.append(_fit_row(base, "unmatched_analysed_set", X0, d["y"].to_numpy(float), d["amc"].to_numpy()))
        XU = pd.DataFrame({"const": 1.0, "amc": t["amc"].astype(float)}, index=t.index)
        rows.append(_fit_row(base, "unmatched_universe", XU, t["y"].to_numpy(float), t["amc"].to_numpy()))
    return rows, t


def _extra_intensity(gw: pd.DataFrame):
    pm = gw.dropna(subset=["pubmed_count_cut"]).set_index("hgnc_id")["pubmed_count_cut"].astype(float)

    def fn(t: pd.DataFrame):
        te = t[t["hgnc_id"].isin(pm.index)].copy()
        return te, {"z_log2_partners": np.log2(1 + te["n_partners"].astype(float)),
                    "z_log10_pubmed": np.log10(1 + pd.Series(pm.reindex(te["hgnc_id"]).to_numpy(), index=te.index))}
    return fn


def mh_row(base: dict, t: pd.DataFrame) -> dict:
    d = t[t["expressed_any"]].copy()
    pattern = np.where(d[f"ex_{M}"] & d[f"ex_{CH}"], "both", np.where(d[f"ex_{M}"], "M", "Ch"))
    q = pd.qcut((d[f"e_{M}"] + d[f"e_{CH}"]).rank(method="first"), 4, labels=False)
    strata = (d["role"].astype(str) + "|" + pattern + "|" + q.astype(str)).to_numpy()
    a, y = d["amc"].to_numpy(), d["y"].to_numpy(bool)
    row = {**base, "model": "mantel_haenszel", **LR.counts_2x2(a, y),
           "covariates": "strata: role x pattern x quartile of e_M + e_Ch", "dropped_constant_columns": "",
           "assessable": True, "reason_not_assessable": "", "beta": np.nan, "se_wald": np.nan}
    r = LR.mantel_haenszel(a, y, strata)
    row["n_strata_used"] = r["n_strata_used"]
    row["n_strata"] = int(len(set(strata)))
    reason = _assessable(row) or ("" if np.isfinite(r["p_two_sided"]) else "no informative stratum")
    if reason:
        row.update({"assessable": False, "reason_not_assessable": reason, "odds_ratio": np.nan, "ci95_low": np.nan,
                    "ci95_high": np.nan, "p_two_sided": np.nan, "p_one_sided": np.nan})
    else:
        row.update({k: r[k] for k in ("odds_ratio", "ci95_low", "ci95_high", "p_two_sided", "p_one_sided")})
    return row


def partition_contrast(frame: pd.DataFrame, x_col: str, analysis: str, restriction: str) -> list[dict]:
    """Intersection (1) vs AMC-only (0) on a binary predictor, naive and adjusted for the M0 covariates (M0 design)."""
    d = M0.design(frame)
    y = (d["partition"] == "amc_sc_intersection").to_numpy(float)
    x = d[x_col].to_numpy(float)
    base = {"analysis": analysis, "restriction": restriction, "predictor": x_col, "n": int(len(d)),
            "n_dropped_incomplete_covariates": int(len(frame) - len(d)), "n_intersection": int(y.sum()),
            "n_amc_only": int((1 - y).sum()), "n_x1": int(x.sum()), "n_x1_intersection": int((x * y).sum()),
            "n_x1_amc_only": int((x * (1 - y)).sum())}
    reasons = []
    if base["n"] < S1_MIN_N:
        reasons.append(f"{base['n']} genes (< {S1_MIN_N})")
    if min(base["n_intersection"], base["n_amc_only"]) < S1_MIN_GROUP:
        reasons.append(f"a partition group has fewer than {S1_MIN_GROUP} genes")
    if min(base["n_x1"], base["n"] - base["n_x1"]) < S1_MIN_X:
        reasons.append(f"fewer than {S1_MIN_X} genes with x = 1 or with x = 0")
    rows = []
    for tag, cv in (("unadjusted", []), ("adjusted", list(M0.COVARS))):
        r = {**base, "model": tag, "covariates": "+".join(cv), "assessable": not reasons,
             "reason_not_assessable": "; ".join(reasons), "odds_ratio": np.nan, "ci95_low": np.nan,
             "ci95_high": np.nan, "beta": np.nan, "se_wald": np.nan, "p_two_sided": np.nan}
        if not reasons:
            X = d[["const"] + cv].assign(x=x)
            try:
                t = FX.firth_table(X, y, ["x"]).iloc[0]
                r.update({"odds_ratio": t["odds_ratio"], "ci95_low": t["ci95_low"], "ci95_high": t["ci95_high"],
                          "beta": t["beta"], "se_wald": t["se_wald"], "p_two_sided": t["p_plrt"]})
            except (FX.FirthNotConverged, np.linalg.LinAlgError) as exc:
                r.update({"assessable": False, "reason_not_assessable": f"not estimable: {exc}"})
        rows.append(r)
    return rows


def lr_part(inp: dict) -> dict:
    cat, sym = inp["cat"], inp["symbol"]
    amc = set(cat.loc[cat["in_A"], "hgnc_id"])
    part = dict(zip(cat["hgnc_id"], cat["partition"]))
    L, C = inp["atlas"][ATLAS_L], inp["atlas"][ATLAS_C]
    kw = dict(up2hgnc=inp["up2hgnc"], coding=inp["coding"])
    pair_sets, set_counts = {}, {}
    for key, opt in {"primary": {}, "res1": {"min_resources": 1}, "res3": {"min_resources": 3},
                     "no_role_filter": {"role_filter": False}, "with_complexes": {"complexes": True}}.items():
        pair_sets[key], set_counts[key] = LR.build_pairs(inp["ligrec"], inp["intercell"], **kw, **opt)
    P = pair_sets["primary"]
    set_counts["n_ambiguous_uniprot_accessions_dropped"] = inp["n_ambiguous_uniprot"]
    set_counts["intercell_composite_ligand_proteins"], set_counts["intercell_composite_receptor_proteins"] = \
        (len(s) for s in LR.composite_roles(inp["intercell"]))

    rows = []
    primary_ok = not L["missing"]
    mc = [(M, CH)]
    r, t_primary = analyse({"analysis": "primary", "label": "primary (matched) / unmatched versions",
                            "pair_set": "primary", "cell_pairs": "M-Ch"}, P, L, mc, amc)
    rows += r
    spec = [
        ("S2 tenocyte pairs: M-T", "primary", [(M, T)], "M-T", {}),
        ("S2 tenocyte pairs: T-Ch", "primary", [(T, CH)], "T-Ch", {}),
        ("S2 any of the three pairs", "primary", [(M, CH), (M, T), (T, CH)], "M-Ch|M-T|T-Ch", {}),
        ("S4a threshold 0.05", "primary", mc, "M-Ch", {"thr": 0.05}),
        ("S4a threshold 0.20", "primary", mc, "M-Ch", {"thr": 0.20}),
        ("S4b at least 1 resource", "res1", mc, "M-Ch", {}),
        ("S4b at least 3 resources", "res3", mc, "M-Ch", {}),
        ("S4c no intercell role filter", "no_role_filter", mc, "M-Ch", {}),
        ("S4d complexes included", "with_complexes", mc, "M-Ch", {}),
        ("S4e direction M->Ch only", "primary", mc, "M-Ch", {"directions": "forward"}),
        ("S4e direction Ch->M only", "primary", mc, "M-Ch", {"directions": "reverse"}),
        ("S4f partner number and publication count added", "primary", mc, "M-Ch",
         {"extra_fn": _extra_intensity(inp["gw"])}),
    ]
    tables = {}
    for name, ps, cps, cpl, opt in spec:
        r, t = analyse({"analysis": name, "label": "secondary, uncorrected", "pair_set": ps, "cell_pairs": cpl},
                       pair_sets[ps], L, cps, amc, **opt)
        rows += r
        tables[name] = t
    posthoc_tables = {}
    for thr in POSTHOC_THRESHOLDS:
        r, t = analyse({"analysis": f"X1 post hoc threshold {thr:g}", "label": POSTHOC_LABEL, "pair_set": "primary",
                        "cell_pairs": "M-Ch"}, P, L, mc, amc, thr=thr)
        rows += r
        posthoc_tables[thr] = t
        r, _ = analyse({"analysis": f"X1 post hoc threshold {thr:g} + partner number and publication count",
                        "label": POSTHOC_LABEL, "pair_set": "primary", "cell_pairs": "M-Ch"}, P, L, mc, amc, thr=thr,
                       extra_fn=_extra_intensity(inp["gw"]))
        rows += r
        rows.append(mh_row({"analysis": f"X1 post hoc threshold {thr:g}, exact strata (Mantel-Haenszel)",
                            "label": POSTHOC_LABEL, "pair_set": "primary", "cell_pairs": "M-Ch", "threshold": thr,
                            "directions": "both", "n_pairs": r[0]["n_pairs"],
                            "n_pairs_dropped_no_atlas_row": r[0]["n_pairs_dropped_no_atlas_row"],
                            "n_universe": r[0]["n_universe"], "n_universe_amc": r[0]["n_universe_amc"]}, t))
    rows.append(mh_row({"analysis": "S4g exact strata (Mantel-Haenszel)", "label": "secondary, uncorrected",
                        "pair_set": "primary", "cell_pairs": "M-Ch", "threshold": LR.THRESHOLD,
                        "directions": "both", "n_pairs": rows[0]["n_pairs"],
                        "n_pairs_dropped_no_atlas_row": rows[0]["n_pairs_dropped_no_atlas_row"],
                        "n_universe": rows[0]["n_universe"], "n_universe_amc": rows[0]["n_universe_amc"]},
                       t_primary))
    if not C["missing"]:
        r, _ = analyse({"analysis": "S6 atlas C (Cao 2020): M-T", "label": "secondary, uncorrected",
                        "pair_set": "primary", "cell_pairs": "M-T (Cao)"}, P, C, [(CAO_M, CAO_T)], amc)
        rows += r
    main = pd.DataFrame(rows)
    main.insert(2, "atlas", np.where(main["analysis"].str.startswith("S6"), ATLAS_C, ATLAS_L))
    main.loc[main["analysis"].str.startswith("X1"), "label"] = POSTHOC_LABEL
    main.loc[(main["analysis"] == "primary") & (main["model"] == "matched"), "label"] = "PRIMARY, raw p"
    main.loc[(main["analysis"] == "primary") & (main["model"] != "matched"), "label"] = \
        "primary without matching (secondary, uncorrected)"

    # gene table of the primary pair set, three cell types
    g3 = LR.gene_table(LR.restrict_to_atlas(P, set(L["frac"].index))[0], L["frac"], L["expr"],
                       [(M, CH), (M, T), (T, CH)])
    gt = g3.drop(columns=["y", "expressed_any"]).rename(columns={f"ex_{c}": f"expressed_{k}" for c, k in
                                                                ((M, "M"), (CH, "Ch"), (T, "T"))})
    gt = gt.rename(columns={f"e_{c}": f"expr_{k}" for c, k in ((M, "M"), (CH, "Ch"), (T, "T"))})
    for c, k in ((M, "M"), (CH, "Ch"), (T, "T")):
        gt[f"frac_{k}"] = L["frac"].loc[gt["hgnc_id"], c].to_numpy()
    gt["y_M_Ch"] = t_primary.set_index("hgnc_id")["y"].reindex(gt["hgnc_id"]).to_numpy()
    gt["y_M_T"] = tables["S2 tenocyte pairs: M-T"].set_index("hgnc_id")["y"].reindex(gt["hgnc_id"]).to_numpy()
    gt["y_T_Ch"] = tables["S2 tenocyte pairs: T-Ch"].set_index("hgnc_id")["y"].reindex(gt["hgnc_id"]).to_numpy()
    for thr, t in posthoc_tables.items():
        gt[f"y_M_Ch_posthoc_thr{thr:g}"] = t.set_index("hgnc_id")["y"].reindex(gt["hgnc_id"]).to_numpy()
    gt.insert(1, "symbol", gt["hgnc_id"].map(sym))
    gt.insert(2, "amc", gt["hgnc_id"].isin(amc))
    gt.insert(3, "partition", gt["hgnc_id"].map(part).fillna("not in catalogue"))

    # S3 active pairs involving catalogue genes (single-protein pairs of P)
    Pa, _ = LR.restrict_to_atlas(P, set(L["frac"].index))
    act = LR.active_directions(Pa, L["frac"], [M, CH, T])
    ap = pd.DataFrame({"ligand_hgnc": [l[0] for l in Pa["ligand"]], "receptor_hgnc": [r_[0] for r_ in Pa["receptor"]],
                       "n_resources": Pa["n_resources"]})
    short = {M: "M", CH: "Ch", T: "T"}
    for c in act.columns:
        x_, y_ = c.split("->")
        ap[f"active_{short[x_]}_to_{short[y_]}"] = act[c].to_numpy()
    for side in ("ligand", "receptor"):
        ap[f"{side}_symbol"] = ap[f"{side}_hgnc"].map(sym)
        ap[f"{side}_partition"] = ap[f"{side}_hgnc"].map(part).fillna("not in catalogue")
        for c, k in short.items():
            ap[f"{side}_frac_{k}"] = L["frac"].loc[ap[f"{side}_hgnc"], c].to_numpy()
    flags = [c for c in ap.columns if c.startswith("active_")]
    in_list = ap["ligand_hgnc"].isin(part) | ap["receptor_hgnc"].isin(part)
    ap = ap[in_list & ap[flags].any(axis=1)].sort_values(["ligand_hgnc", "receptor_hgnc"]).reset_index(drop=True)
    ap = ap[["ligand_hgnc", "ligand_symbol", "ligand_partition", "receptor_hgnc", "receptor_symbol",
             "receptor_partition", "n_resources"] + flags
            + [f"{s}_frac_{k}" for s in ("ligand", "receptor") for k in ("M", "Ch", "T")]]

    # S5 context tables: protein-coding genes of atlas L
    G = pd.DataFrame({"hgnc_id": sorted(set(L["frac"].index) & inp["coding"])})
    G["amc"] = G["hgnc_id"].isin(amc)
    G["in_U"] = G["hgnc_id"].isin(set(t_primary["hgnc_id"]))
    G["y"] = G["hgnc_id"].isin(set(t_primary.loc[t_primary["y"] == 1, "hgnc_id"]))
    ctx = []
    for name, col in (("S5a AMC membership vs being a ligand or receptor (in U)", "in_U"),
                      ("S5b AMC membership vs active myocyte-chondrocyte pair, no matching", "y")):
        X = pd.DataFrame({"const": 1.0, "amc": G["amc"].astype(float)})
        ctx.append(_fit_row({"analysis": name, "label": "secondary, uncorrected",
                             "population": "protein-coding genes with a row in atlas L"},
                            "2x2", X, G[col].to_numpy(float), G["amc"].to_numpy(), check=False))
    ctx = pd.DataFrame(ctx).drop(columns=["covariates", "dropped_constant_columns", "p_one_sided"])

    # S1 partition contrasts
    cov = inp["cov"]
    a = cov[cov["in_A"]].copy()
    a["x_in_U"] = a["hgnc_id"].isin(set(t_primary["hgnc_id"])).astype(float)
    a["x_active_M_Ch"] = a["hgnc_id"].isin(set(t_primary.loc[t_primary["y"] == 1, "hgnc_id"])).astype(float)
    s1 = (partition_contrast(a[a["x_in_U"] == 1], "x_active_M_Ch", "S1a active pair, among AMC genes in U",
                             "AMC genes that are ligand/receptor genes (U)")
          + partition_contrast(a, "x_in_U", "S1b ligand or receptor at all", "all AMC genes")
          + partition_contrast(a, "x_active_M_Ch", "S1c active pair (0 outside U)", "all AMC genes"))
    s1 = pd.DataFrame(s1)
    s1.insert(1, "label", "secondary, uncorrected")
    for thr, t in posthoc_tables.items():
        a[f"x_active_M_Ch_thr{thr:g}"] = a["hgnc_id"].isin(set(t.loc[t["y"] == 1, "hgnc_id"])).astype(float)
        x1 = pd.DataFrame(partition_contrast(a, f"x_active_M_Ch_thr{thr:g}",
                                             f"X1 post hoc: S1c at threshold {thr:g}", "all AMC genes"))
        x1.insert(1, "label", POSTHOC_LABEL)
        s1 = pd.concat([s1, x1], ignore_index=True)

    # primary record and power
    pr = main[(main["analysis"] == "primary") & (main["model"] == "matched")].iloc[0]
    un = main[(main["analysis"] == "primary") & (main["model"] == "unmatched_analysed_set")].iloc[0]
    if not primary_ok:
        outcome, reason = "not assessable", f"cell type(s) missing from the atlas: {L['missing']}"
    elif not pr["assessable"]:
        outcome, reason = "not assessable", pr["reason_not_assessable"]
    else:
        outcome = "supported" if (pr["p_one_sided"] < 0.05 and pr["odds_ratio"] > 1) else "not supported"
        reason = ""
    n1, n0 = int(pr["n_amc"]), int(pr["n_other"])
    p0 = pr["n_other_y1"] / n0 if n0 else np.nan
    power = {"n_amc": n1, "n_other": n0, "share_y1_other": p0, "share_y1_amc": pr["n_amc_y1"] / n1 if n1 else np.nan,
             "minimal_detectable_or_80pct_two_sided_2x2": (FX.minimal_detectable_or(n1, n0, float(p0), POWER_GRID)
                                                           if n1 and n0 and 0 < p0 < 1 else np.nan),
             "note": "exact power of the two-sided Firth test of the unmatched 2 x 2 table; grid 1.1 to 10"}
    assessable = outcome != "not assessable"
    primary = {
        "step": "M25", "question": QUESTION, "primary_test": PRIMARY_STATEMENT,
        "design_logged_utc": DESIGN_LOGGED_UTC, "n_total": int(pr["n"]),
        "n_by_group": {"amc": n1, "other_ligand_receptor_genes": n0, "amc_with_active_pair": int(pr["n_amc_y1"]),
                       "other_with_active_pair": int(pr["n_other_y1"]), "universe_all": int(pr["n_universe"]),
                       "universe_amc": int(pr["n_universe_amc"])},
        "effect_name": "odds ratio of taking part in an active myocyte-chondrocyte ligand-receptor pair, AMC genes "
                       "vs other ligand/receptor genes, matched on role and expression (Firth)",
        "effect": pr["odds_ratio"] if assessable else None,
        "ci95": [pr["ci95_low"], pr["ci95_high"]] if assessable else [None, None],
        "p_value": pr["p_one_sided"] if assessable else None,
        "p_value_sidedness": "one-sided (H1: odds ratio > 1)", "p_two_sided": pr["p_two_sided"] if assessable else None,
        "outcome": outcome, "reason_if_not_assessable": reason, "covariate_adjusted": True,
        "direction_pre_stated": "odds ratio > 1 (enrichment)",
        "unmatched": {"analysed_set": {k: un[k] for k in ("odds_ratio", "ci95_low", "ci95_high", "p_two_sided",
                                                         "p_one_sided", "n")}},
        "matching_covariates": pr["covariates"], "power": power, "caveats": CAVEATS,
    }
    pairs_out = pd.DataFrame({"ligand_hgnc": [l[0] for l in P["ligand"]], "receptor_hgnc": [r_[0] for r_ in P["receptor"]],
                              "n_resources": P["n_resources"].astype("int64")})
    pairs_out["ligand_symbol"] = pairs_out["ligand_hgnc"].map(sym)
    pairs_out["receptor_symbol"] = pairs_out["receptor_hgnc"].map(sym)
    return {"main": main, "gene_table": gt, "active_pairs": ap, "context": ctx, "s1": s1, "primary": primary,
            "set_counts": set_counts, "pairs_out": pairs_out}


# ------------------------------------------------------------------------------------- part 1: signed reasoning
CONTROLS = [("PIEZO2", "GSE256369|Piezo2_cKO_vs_control_soleus"), ("PIEZO2", "GSE256369|Piezo2_cKO_vs_control_gastrocnemius"),
            ("MYH3", "GSE100331|Myh3_KO_vs_WT_quadriceps"), ("MYH3", "GSE100331|Myh3_KO_vs_WT_tibialis_anterior"),
            ("MYH3", "GSE100331|Myh3_KO_vs_WT_gastrocnemius"), ("MYH3", "GSE100331|Myh3_KO_vs_WT_diaphragm"),
            ("ZC4H2", "GSE208171|ZC4H2_knockdown_vs_control")]
CLASS_ORDER = ["mechanosensitive_channel", "integrin", "hippo_yap_taz", "hub_control"]


def causal_part(inp: dict) -> dict:
    sym = inp["symbol"]
    hg = inp["hgnc"]
    sym2id = dict(zip(hg.loc[hg["status"] == "Approved", "symbol"], hg.loc[hg["status"] == "Approved", "hgnc_id"]))
    edges = pd.read_parquet(RESULTS / "m5" / "signed_graph_edges.parquet")
    m11 = pd.read_csv(PROCESSED / "m11_mechanical_coupling_edges.csv")
    db = edges[edges["source_type"] == "database"][["source_hgnc", "target_hgnc", "sign"]]
    cur = pd.concat([edges[edges["source_type"] != "database"][["source_hgnc", "target_hgnc", "sign"]],
                     m11[["source_hgnc", "target_hgnc", "sign"]]], ignore_index=True)
    aug = pd.concat([db, cur], ignore_index=True).drop_duplicates(["source_hgnc", "target_hgnc"], keep="first")
    graphs = {"G_db": db, "G_aug": aug}
    nodes = sorted(set(aug["source_hgnc"]) | set(aug["target_hgnc"]))
    nidx = {n: i for i, n in enumerate(nodes)}
    regul = edges[(edges["source_type"] == "database")
                  & edges["omnipath_dataset"].fillna("").str.contains("dorothea")][["source_hgnc", "target_hgnc", "sign"]]

    # start nodes
    _, children = SR.parse_obo(EXTERNAL / "go" / "go-basic.obo")
    go = SR.go_gene_classes(SR.read_gaf(EXTERNAL / "go" / "goa_human.gaf.gz"), children, inp["up2hgnc"])
    cls = go.groupby("hgnc_id")["go_class"].agg(lambda s: "|".join(sorted(set(s), key=CLASS_ORDER.index)))
    hubs = {sym2id[s] for s in SR.HUB_CONTROLS}
    start = pd.DataFrame({"hgnc_id": sorted(set(cls.index) | hubs)})
    start["symbol"] = start["hgnc_id"].map(sym)
    start["classes_all"] = start["hgnc_id"].map(cls).fillna("hub_control")
    start["start_class"] = start["classes_all"].str.split("|").str[0]
    start["is_hub_control"] = start["hgnc_id"].isin(hubs)
    start["go_defined"] = start["hgnc_id"].isin(cls.index)
    mech = go.assign(symbol=go["hgnc_id"].map(sym))[["hgnc_id", "symbol", "go_class", "root_term", "n_annotations",
                                                     "evidence_codes"]]

    in_graph = start["hgnc_id"].isin(nidx)
    sidx = start.loc[in_graph, "hgnc_id"].map(nidx).to_numpy()
    pred = {}
    for gname, e in graphs.items():
        A = SR.adjacency(e, nodes)
        start[f"out_degree_{gname}"] = [int(A[nidx[h]].nnz) if h in nidx else 0 for h in start["hgnc_id"]]
        for L in (SR.MAX_LEN, 2):
            s, _ = SR.predicted_signs(A, sidx, L)
            full = np.zeros((len(start), len(nodes)), dtype=np.int8)
            full[np.flatnonzero(in_graph.to_numpy())] = s
            pred[(gname, L)] = full
    start["in_graph"] = in_graph

    sig = pd.read_parquet(PROCESSED / "m24_signatures.parquet",
                          columns=["signature", "role", "hgnc_id", "statistic"]).dropna(subset=["hgnc_id", "statistic"])
    sig_names = sorted(sig["signature"].unique())
    tf_rows, conc_rows = [], []
    for si, sname in enumerate(sig_names):
        s = sig[sig["signature"] == sname]
        role = s["role"].iloc[0]
        u = pd.Series(SR.rank_normal(s["statistic"].to_numpy()), index=s["hgnc_id"].to_numpy())
        ta = SR.tf_activity(u, regul)
        ta.insert(0, "signature", sname)
        ta.insert(1, "role", role)
        ta["tf_symbol"] = ta["tf"].map(sym)
        tf_rows.append(ta)
        meas = ta[ta["measured"]]
        act = meas["activity"].to_numpy()
        tfi = meas["tf"].map(nidx).to_numpy()
        n_meas = len(meas)
        rng = np.random.default_rng([SEED, si])
        perm = np.stack([rng.permutation(n_meas) for _ in range(SR.N_PERM)]) if n_meas else np.zeros((0, 0), int)
        call = np.sign(act) * (np.abs(act) >= SR.CALL_Z)
        pa, pc = (act[perm], call[perm]) if n_meas else (None, None)
        for (gname, L), full in pred.items():
            for k, row in start.iterrows():
                p = full[k, tfi].astype(float) if n_meas else np.zeros(0)
                npos, nneg = int((p > 0).sum()), int((p < 0).sum())
                rec = {"signature": sname, "role": role, "graph": gname, "max_len": L, "start_hgnc": row["hgnc_id"],
                       "start_symbol": row["symbol"], "start_class": row["start_class"],
                       "is_hub_control": row["is_hub_control"], "go_defined": row["go_defined"],
                       "n_tf_measured": n_meas, "sd_tf_activity": float(np.std(act)) if n_meas else np.nan,
                       "prediction_vector_id": hashlib.sha256(p.astype(np.int8).tobytes()).hexdigest()[:12],
                       "n_predicted": npos + nneg, "n_pred_pos": npos, "n_pred_neg": nneg,
                       "scored": False, "score": np.nan, "p_perm": np.nan, "score_thresholded": np.nan,
                       "n_agree": np.nan, "n_disagree": np.nan, "p_perm_thresholded": np.nan}
                if n_meas >= SR.MIN_TFS and npos + nneg >= SR.MIN_PREDICTED:
                    c = SR.concordance(p, act, pa)
                    st_ = float(p @ call)
                    stp = pc @ p
                    rec.update({"scored": True, "score": c["score"], "p_perm": c["p_perm"], "score_thresholded": st_,
                                "n_agree": int((p * call > 0).sum()), "n_disagree": int((p * call < 0).sum()),
                                "p_perm_thresholded": (1 + int((np.abs(stp) >= abs(st_) - 1e-12).sum()))
                                / (SR.N_PERM + 1)})
                conc_rows.append(rec)
    tfa = pd.concat(tf_rows, ignore_index=True)
    conc = pd.DataFrame(conc_rows)
    conc["q_bh_exploratory"] = np.nan
    for _, ix in conc[conc["go_defined"]].groupby(["signature", "graph", "max_len"]).groups.items():
        conc.loc[ix, "q_bh_exploratory"] = SR.bh(conc.loc[ix, "p_perm"].to_numpy())
    key = ["signature", "max_len", "start_hgnc"]
    dbs = conc[conc["graph"] == "G_db"].set_index(key)["scored"]
    conc["scored_only_with_curated_edges"] = (conc["graph"].eq("G_aug") & conc["scored"]
                                              & ~pd.Series(dbs.reindex(pd.MultiIndex.from_frame(conc[key])).to_numpy(),
                                                           index=conc.index).fillna(False).astype(bool))
    for gname in graphs:
        n3 = conc[(conc["graph"] == gname) & (conc["max_len"] == SR.MAX_LEN)].groupby("start_hgnc")["n_predicted"].max()
        start[f"max_tfs_predicted_{gname}"] = start["hgnc_id"].map(n3).fillna(0).astype(int)

    # direction controls (declared in the design)
    ctl = []
    for s_, sname in CONTROLS:
        for gname in graphs:
            r = conc[(conc["signature"] == sname) & (conc["graph"] == gname) & (conc["max_len"] == SR.MAX_LEN)
                     & (conc["start_hgnc"] == sym2id[s_])]
            r = r.iloc[0]
            ctl.append({"start_symbol": s_, "signature": sname, "graph": gname, "declared_direction": "score < 0",
                        "scored": bool(r["scored"]), "n_predicted": int(r["n_predicted"]), "score": r["score"],
                        "p_perm_two_sided": r["p_perm"],
                        "result": ("not assessable (start node not scorable)" if not r["scored"] else
                                   "as declared" if r["score"] < 0 else "opposite to declared")})
    ctl = pd.DataFrame(ctl)

    # summary per signature, graph, path length
    summ = []
    for (sname, gname, L), d in conc.groupby(["signature", "graph", "max_len"], sort=True):
        g = d[d["go_defined"] & d["scored"]]
        rec = {"signature": sname, "role": d["role"].iloc[0], "graph": gname, "max_len": L,
               "n_tf_measured": int(d["n_tf_measured"].iloc[0]),
               "assessable": bool(d["n_tf_measured"].iloc[0] >= SR.MIN_TFS),
               "n_go_start_nodes": int(d["go_defined"].sum()), "n_go_start_nodes_scored": int(len(g)),
               "n_p_below_0.05": int((g["p_perm"] < 0.05).sum()), "expected_at_5pct": 0.05 * len(g),
               "min_q_bh_exploratory": g["q_bh_exploratory"].min() if len(g) else np.nan,
               "n_p_below_0.05_thresholded": int((g["p_perm_thresholded"] < 0.05).sum()),
               "n_distinct_prediction_vectors": int(g["prediction_vector_id"].nunique()),
               "n_distinct_vectors_p_below_0.05": int(g.loc[g["p_perm"] < 0.05, "prediction_vector_id"].nunique()),
               "sd_tf_activity": float(d["sd_tf_activity"].iloc[0])}
        for c in CLASS_ORDER[:3]:
            v = g.loc[g["start_class"] == c, "score"]
            rec[f"n_scored_{c}"] = int(len(v))
            rec[f"median_score_{c}"] = v.median() if len(v) else np.nan
        summ.append(rec)
    return {"start": start, "mech": mech, "tf_activity": tfa, "concordance": conc, "controls": ctl,
            "summary": pd.DataFrame(summ), "n_regulon_edges": int(len(regul)), "n_tfs": int(regul["source_hgnc"].nunique()),
            "graph_edges": {k: int(len(v)) for k, v in graphs.items()}, "n_curated_edges": int(len(cur))}


# -------------------------------------------------------------------------------------------------------------- run
def run() -> dict:
    OUT.mkdir(parents=True, exist_ok=True)
    inp = load_inputs()
    lr = lr_part(inp)
    ca = causal_part(inp)
    _dump(OUT / "m25_primary_test.json", lr["primary"])
    _csv(lr["main"], "lr_primary_and_sensitivity.csv")
    _csv(lr["s1"], "lr_secondary_partition.csv")
    _csv(lr["context"], "lr_context_tables.csv")
    _csv(lr["gene_table"], "lr_gene_table.csv")
    _csv(lr["active_pairs"], "lr_active_pairs_list_genes.csv")
    _dump(OUT / "lr_pair_set_counts.json", lr["set_counts"])
    lr["pairs_out"].to_parquet(PROCESSED / "m25_lr_pairs.parquet", index=False)
    ca["mech"].to_csv(PROCESSED / "m25_mechanosensors.csv", index=False)
    _csv(ca["start"], "causal_start_nodes.csv")
    _csv(ca["tf_activity"], "causal_tf_activity.csv")
    _csv(ca["concordance"], "causal_concordance.csv")
    _csv(ca["controls"], "causal_direction_controls.csv")
    _csv(ca["summary"], "causal_summary.csv")
    gt, ap = lr["gene_table"], lr["active_pairs"]
    summary = {
        "step": "M25", "design_logged_utc": DESIGN_LOGGED_UTC, "seed": SEED,
        "primary": {k: lr["primary"][k] for k in ("outcome", "effect", "ci95", "p_value", "n_total", "n_by_group")},
        "ligand_receptor": {
            "pair_sets": lr["set_counts"],
            "universe_genes": int(len(gt)), "universe_amc_genes": int(gt["amc"].sum()),
            "universe_by_role": gt["role"].value_counts().sort_index().to_dict(),
            "active_pairs_with_list_gene": int(len(ap)),
            "active_M_Ch_pairs_with_list_gene": int((ap["active_M_to_Ch"] | ap["active_Ch_to_M"]).sum()),
        },
        "signed_reasoning": {
            "graph_edges": ca["graph_edges"], "curated_edges_added": ca["n_curated_edges"],
            "dorothea_edges": ca["n_regulon_edges"], "dorothea_tfs": ca["n_tfs"],
            "start_nodes": int(len(ca["start"])), "start_nodes_go_defined": int(ca["start"]["go_defined"].sum()),
            "start_nodes_in_graph": int(ca["start"]["in_graph"].sum()),
            "start_nodes_with_outgoing_edge_G_db": int((ca["start"]["out_degree_G_db"] > 0).sum()),
            "start_nodes_with_outgoing_edge_G_aug": int((ca["start"]["out_degree_G_aug"] > 0).sum()),
            "signatures": int(ca["summary"]["signature"].nunique()),
            "controls": ca["controls"]["result"].value_counts().sort_index().to_dict(),
        },
    }
    _dump(OUT / "m25_summary.json", summary)
    return summary
