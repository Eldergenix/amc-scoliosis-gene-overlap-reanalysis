"""tr_analysis.py - Track B: two-route model of scoliosis.

Design: tr_preregistration.md (written and saved 2026-11-30T04:38:56Z, before any outcome was joined to a predictor
or to the AMC list). This script reproduces every number in tr_results.md and tr_results.csv from
  kit/  = amc_sc_analysis_kit.tar.gz (artifact 0ace81e7) and
  m3/   = m3_track_bundle.tar.gz (artifact 7b270a2c): data/processed/gwas_gene_level_<study>.parquet,
          results/m3/gwas_gene_level.parquet (cross-check of minp_adj only).
No contrast between intersection genes and AMC-only genes is computed (rule R5): in_S is used only to EXCLUDE genes.
Joins use HGNC, Entrez, Ensembl and MGI IDs only.

Usage:  python tr_analysis.py [--kit DIR] [--m3 DIR] [--out DIR]
Outputs (in --out): tr_results.csv, tr_counts.csv, tr_inputs_sha256.csv, tr_gene_labels.csv
"""
from __future__ import annotations

import argparse
import hashlib
import os
import sys

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats as st

SEED = 42
HERE = os.path.dirname(os.path.abspath(__file__))
STUDIES = ["GCST008789", "GCST006902", "GCST90179478"]          # first = lead study for S6
PREREG_UTC = "2026-11-30T04:38:56Z"
COVCOLS = ["cds_length", "LOEUF", "pubmed_count", "gtex_tau"]
LIMB = {"myocyte": "limb_z_skeletal_myocyte", "tenocyte": "limb_z_tenocyte_fibroblast", "chondrocyte": "limb_z_chondrocyte",
        "osteoblast": "limb_z_osteoblast", "Schwann": "limb_z_Schwann_cell"}
# sha256 recorded in tr_preregistration.md section 2
EXPECTED_SHA = {
    "kit/amc_kit.py": "09e363a620df83728fbaa6e5d1f8881dcddf7282cf8db4e978035b488252825d",
    "kit/stats.py": "2814961544f180acddf3564caaf96c65df8f68a3d694f8097bba04d247205a80",
    "kit/tables/genomewide_covariates.parquet": "4256891164136fbe86017e2b8aebceafb18f4c9c3d988de216aace1e9c55cb4f",
    "kit/tables/genomewide_specificity.parquet": "1f7ea2088d87d919c98543d7dead949ecad8a7d047ac946f80431708d0912fbc",
    "kit/tables/harmonized_gene_sets.parquet": "259d8fbaa967934778fb5b5a377d06a2d36f5ac849b3d19c862f9a33c427735a",
    "kit/hgnc/hgnc_complete_set.txt": "46b83736ec351f15e22331575dce2f08416c5233765b26a08c65e6b42e56b651",
    "kit/hpo/genes_to_phenotype.txt": "507a17bff9c49e6329fbd88b1f91734fa7e9fdea5c06304044c0892eb6ab248c",
    "kit/hpo/hp.obo": "93dace952fcb3ec4728818857f6ba76bc2d5312f4d83266519b8694b8e798f22",
    "kit/mouse/MGI_GenePheno.rpt": "4110aea768a59530fc37c7fc2175e7cfec59871f4d9c9ba294443f8db865c56d",
    "kit/mouse/HMD_HumanPhenotype.rpt": "d6841bfaba0c09340d6ed651c2f0ead136fb067eb5b42aff10ab8ef0840c1226",
    "kit/mouse/mp.obo": "0ddebb807d9a030de7dea8f366c977faf1e92148aae59f318b51262368e67740",
    "kit/mouse/impc_gp_ALL.csv.gz": "bcdcfe21f380dfa09a30b6b93c1b1d68a9ed1e8b4dd687d4bc7e991e507edce3",
    "kit/mouse/impc_procedureCompleteness.csv.gz": "f38d63c3fa631315ccb6d71a31ac1f9d46b7d41507af9ae6109b66d48c6dcb54",
    "m3/data/processed/gwas_gene_level_GCST008789.parquet": "a680f66e4dd6a599d69d95fa6a3c274397bac04af8c6ccad6fc24d6c392d8cb6",
    "m3/data/processed/gwas_gene_level_GCST006902.parquet": "7d290772fab9a68c535397ea41fc49f8457ee734359c8eac87e8321c139406f9",
    "m3/data/processed/gwas_gene_level_GCST90179478.parquet": "d62c432f0d712097c1639a917214062f1f746b7f2667d9f1bcaad6ce09e14449",
}
RESULT_COLUMNS = ["id", "analysis", "role", "seen_status", "universe", "outcome", "predictor", "model", "n", "n_y1", "status",
                  "effect_label", "effect", "ci_low", "ci_high", "beta", "se", "p_two_sided", "p_one_sided",
                  "direction_tested", "p_decision", "chi2", "df", "q_bh_secondary", "note"]


def sha256(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def zs(v) -> pd.Series:
    v = pd.Series(v).astype(float)
    return (v - v.mean()) / v.std(ddof=0)


def inverse_normal(x: pd.Series) -> pd.Series:
    """Rank-based inverse normal transform (Blom offsets, average ranks), as amc_sc.gwas.inverse_normal."""
    r = x.rank(method="average"); n = x.notna().sum()
    return pd.Series(st.norm.ppf((r - 0.375) / (n + 0.25)), index=x.index)


def one_sided(beta: float, p2: float, direction: str) -> float:
    """One-sided p from a two-sided symmetric test; direction '>' tests beta > 0, '<' tests beta < 0."""
    if not np.isfinite(p2):
        return np.nan
    agree = beta > 0 if direction == ">" else beta < 0
    return p2 / 2 if agree else 1 - p2 / 2


def load_kit(kit: str):
    sys.path.insert(0, kit)
    import amc_kit  # noqa: E402
    return amc_kit


# ============================================================================== data
def build(kit: str, m3: str):
    """All universes and labels. Returns (K, data dict, counts list)."""
    K = load_kit(kit)
    counts: list[dict] = []

    def c(universe, step, n):
        counts.append({"universe": universe, "step": step, "n": int(n)})

    g = K.load_genes()
    assert g.hgnc_id.is_unique
    # --- mouse ontology and labels
    mp_desc, mp_alt, mp_names = K.obo(os.path.join(kit, "mouse/mp.obo"), "MP")
    T = {"spine": mp_desc("MP:0004174"), "lateral": mp_desc("MP:0000161", "MP:0000069"),
         "musc": mp_desc("MP:0000759", "MP:0002106"), "cart": mp_desc("MP:0000163"),
         "hear": mp_desc("MP:0001963"), "eye": mp_desc("MP:0002092")}
    c("ontology", "MP terms in MP:0004174 branch (spine curvature)", len(T["spine"]))
    c("ontology", "MP terms in MP:0000163 branch (cartilage morphology)", len(T["cart"]))
    ms = K.mouse_gene_sets()
    mouse = pd.DataFrame({"mgi_id": ms.index.astype(str)})
    NOPH = {"MP:0002169"}
    for k, S in T.items():
        mouse["y_" + k] = [int(bool(s & S)) for s in ms]
        mouse["depth_ex_" + k] = [len(s - S - NOPH) for s in ms]
    mouse["y_spine_musc"] = (mouse.y_spine & mouse.y_musc).astype(int)
    mouse["y_spine_nomusc"] = (mouse.y_spine & (1 - mouse.y_musc)).astype(int)
    mouse["depth_ex_spine_musc"] = [len(s - T["spine"] - T["musc"] - NOPH) for s in ms]
    c("mouse", "MGI markers with a characterised single-marker mutant", len(mouse))
    o2o = K.one_to_one()[["entrez_id", "mgi_id"]].astype(str)
    c("mouse", "one-to-one human-mouse pairs (HMD)", len(o2o))
    # --- IMPC
    comp = pd.read_csv(os.path.join(kit, "mouse/impc_procedureCompleteness.csv.gz"), dtype=str,
                       usecols=["Gene Accession Id", "Procedure Name: Successful"])
    xr = set(comp[comp["Procedure Name: Successful"].fillna("").str.split("|").map(lambda L: "X-ray" in L)]["Gene Accession Id"])
    ia = pd.read_csv(os.path.join(kit, "mouse/impc_gp_ALL.csv.gz"), dtype=str, usecols=["marker_accession_id", "mp_term_id"])
    ia["mp_term_id"] = ia.mp_term_id.map(lambda x: mp_alt.get(x, x))
    ihit = set(ia[ia.mp_term_id.isin(T["spine"])].marker_accession_id)
    # post hoc PH2 only: IMPC pleiotropy = distinct significant IMPC MP terms outside the spine-curvature branch
    ia_sets = ia.dropna(subset=["mp_term_id"]).groupby("marker_accession_id").mp_term_id.apply(set)
    impc_depth = {k: len(v - T["spine"]) for k, v in ia_sets.items()}
    c("impc", "IMPC genes with X-ray successful", len(xr))
    c("impc", "IMPC genes with a significant MP:0004174-branch call", len(ihit))
    # --- HPO
    g2p_any = pd.read_csv(os.path.join(kit, "hpo/genes_to_phenotype.txt"), sep="\t", dtype=str, usecols=["ncbi_gene_id"])
    hpo_any = set(g2p_any.ncbi_gene_id.astype(str))
    c("hpo", "Entrez IDs with >= 1 row in genes_to_phenotype", len(hpo_any))

    pc = g[g.locus_group == "protein-coding gene"]
    complete = lambda d: d.dropna(subset=COVCOLS)                                  # noqa: E731
    atlas = lambda d: d[d.limb_z_skeletal_myocyte.notna()]                         # noqa: E731

    def attach(D):
        return D.merge(o2o, on="entrez_id", how="inner").merge(mouse, on="mgi_id", how="inner")

    # --- U1 primary
    u = pc[pc.entrez_id.isin(hpo_any)]; c("U1", "protein-coding, >= 1 HPO row", len(u))
    u = u[~u.in_A & ~u.in_S]; c("U1", "outside both Latypova lists", len(u))
    u = atlas(u); c("U1", "in limb atlas", len(u))
    u = complete(u); c("U1", "complete M0 covariates", len(u))
    c("U1", "with a one-to-one mouse orthologue", u.entrez_id.isin(o2o.entrez_id).sum())
    U1 = attach(u); c("U1", "with a characterised MGI mutant (PRIMARY UNIVERSE)", len(U1))
    # --- UA (AMC genes; no HPO requirement)
    a = pc[pc.in_A]; c("UA", "protein-coding AMC genes", len(a))
    a = atlas(a); c("UA", "in limb atlas", len(a))
    a = complete(a); c("UA", "complete M0 covariates", len(a))
    UA = attach(a); c("UA", "one-to-one orthologue with a characterised MGI mutant", len(UA))
    # --- UP pooled (AMC genes + U1; scoliosis-only genes not included)
    UP = pd.concat([UA.assign(ind_A=1.0), U1.assign(ind_A=0.0)], ignore_index=True)
    assert UP.hgnc_id.is_unique
    c("UP", "pooled AMC + outside-lists genes", len(UP))
    # --- UI IMPC
    i = complete(atlas(pc[~pc.in_A & ~pc.in_S])).merge(o2o, on="entrez_id", how="inner")
    c("UI", "outside lists, in atlas, complete covariates, one-to-one orthologue", len(i))
    UI = i[i.mgi_id.isin(xr)].assign(impc_spine=lambda x: x.mgi_id.isin(ihit).astype(int),
                                     impc_depth=lambda x: x.mgi_id.map(impc_depth).fillna(0).astype(int))
    c("UI", "with IMPC X-ray successful (S5 universe)", len(UI))
    UIb = UI[UI.entrez_id.isin(hpo_any)]; c("UI-b", "UI restricted to HPO-annotated genes", len(UIb))
    # --- HPO-label universes (M8-C1 definitions; previously seen, for the figure only)
    hp_desc, _, _ = K.obo(os.path.join(kit, "hpo/hp.obo"), "HP")
    hs = K.hpo_gene_sets(); SC, PA = hp_desc(K.SCOLIOSIS_ROOT), hp_desc("HP:0000118")
    lab = pd.DataFrame({"entrez_id": hs.index.astype(str), "y_hpo_scol": [int(bool(s & SC)) for s in hs],
                        "hpo_depth": [len((s & PA) - SC) for s in hs]})
    H = complete(atlas(pc.merge(lab, on="entrez_id", how="inner")))
    H = H[H.hpo_depth > 0]
    HU1 = H[~H.in_A & ~H.in_S]; c("HU1", "M8-C1 universe: HPO disease genes outside lists (previously seen)", len(HU1))
    HUA = H[H.in_A]; c("HUA", "M8-C1 PH2 universe: AMC genes with HPO depth > 0 (previously seen)", len(HUA))
    # --- GWAS
    gw = {}
    comb = pd.read_parquet(os.path.join(m3, "results/m3/gwas_gene_level.parquet"), columns=["study", "hgnc_id", "minp_adj"])
    for s in STUDIES:
        t = pd.read_parquet(os.path.join(m3, f"data/processed/gwas_gene_level_{s}.parquet"))
        c(f"UG {s}", "genes in M3 gene-level table", len(t))
        sc = t[t.scored].copy()
        c(f"UG {s}", "scored (>= 5 SNPs)", len(sc))
        # minp_adj exactly as amc_sc.gwas.add_scores, over all scored genes of the study
        l10n, l10l = np.log10(sc.n_snps.astype(float)), np.log10(sc.length.astype(float))
        X = np.column_stack([np.ones(len(sc)), l10n, l10n ** 2, l10l]); y = -np.log10(sc.min_p.to_numpy())
        bb, *_ = np.linalg.lstsq(X, y, rcond=None); sc["minp_adj"] = y - X @ bb
        sc["log10_length"], sc["log10_n_snps"] = l10l, l10n
        ref = comb[comb.study == s].set_index("hgnc_id").minp_adj.reindex(sc.hgnc_id).to_numpy()
        sc["minp_adj_m3_absdiff"] = np.abs(sc.minp_adj.to_numpy() - ref)
        j = sc.merge(g, on="hgnc_id", how="inner", suffixes=("", "_kit"))
        c(f"UG {s}", "joined to HGNC gene table by hgnc_id", len(j))
        j = j[j.ensembl_gene_id == j.ensembl_gene_id_kit]
        c(f"UG {s}", "Ensembl ID agrees", len(j))
        j = j[j.limb_z_skeletal_myocyte.notna()]
        c(f"UG {s}", "with limb-atlas scores (UG)", len(j))
        jb = j[~j.in_A & ~j.in_S]
        c(f"UG-b {s}", "UG without Latypova genes", len(jb))
        gw[s] = (j.reset_index(drop=True), jb.reset_index(drop=True))
    data = {"U1": U1, "UA": UA, "UP": UP, "UI": UI, "UI-b": UIb, "HU1": HU1, "HUA": HUA, "gwas": gw, "T": T, "mp_names": mp_names}
    return K, data, counts


# ============================================================================== models
def logit(K, D, y, preds, *, rid, analysis, role, seen, universe, outcome, depth="depth_ex_spine", depth_fn="log1p",
          extra=(), direction=">", min_n=0, min_y=0, note=""):
    """Firth logistic regression of y on intercept + 4 M0 covariates [+ depth] [+ extra] + predictors.

    preds: dict name -> function(d) giving the raw predictor (z-scored here within the analysed set).
    One row per predictor; one-sided p in `direction` for every predictor.
    """
    d = K.design(D)
    yy = d[y].to_numpy(float)
    base = {"id": rid, "analysis": analysis, "role": role, "seen_status": seen, "universe": universe, "outcome": outcome,
            "model": "Firth logistic", "n": len(d), "n_y1": int(yy.sum()), "effect_label": "odds ratio per SD",
            "direction_tested": f"OR {direction} 1", "note": note}
    if len(d) < min_n or yy.sum() < min_y or yy.sum() < 3 or len(d) - yy.sum() < 3:
        return [{**base, "predictor": "+".join(preds), "status": "not assessable"}], None
    X = d[["const"] + K.COV].copy()
    if depth:
        X["z_depth"] = zs(np.log10(1 + d[depth].astype(float)) if depth_fn == "log1p" else np.log10(d[depth].astype(float))).to_numpy()
    for e in extra:
        X[e] = d[e].astype(float).to_numpy()
    for name, f in preds.items():
        X[name] = zs(f(d)).to_numpy()
    r = K.firth_logistic(X, yy, test=list(preds)).set_index("term")
    rows = []
    for name in preds:
        b, se, p2 = float(r.loc[name, "beta"]), float(r.loc[name, "se"]), float(r.loc[name, "p_plrt"])
        p1 = one_sided(b, p2, direction)
        rows.append({**base, "predictor": name, "status": "assessed", "effect": np.exp(b), "ci_low": np.exp(b - 1.96 * se),
                     "ci_high": np.exp(b + 1.96 * se), "beta": b, "se": se, "p_two_sided": p2, "p_one_sided": p1})
    return rows, (X, yy)


def omnibus(K, X, yy, cols):
    beta, _, pll, _ = K._firth_fit(X.to_numpy(float), yy)
    _, _, pll0, _ = K._firth_fit(X.to_numpy(float), yy, fixed_zero=tuple(X.columns.get_loc(c) for c in cols))
    lr = max(0.0, 2 * (pll - pll0))
    return lr, float(st.chi2.sf(lr, len(cols))), {c: float(beta[X.columns.get_loc(c)]) for c in cols}


def two_route(K, UP):
    """S3: pooled interaction model on UP."""
    d = K.design(UP); yy = d.y_spine.to_numpy(float)
    X = d[["const"] + K.COV].copy()
    X["z_depth"] = zs(np.log10(1 + d.depth_ex_spine.astype(float))).to_numpy()
    X["in_A"] = d.ind_A.to_numpy(float)
    X["C"] = zs(d[LIMB["chondrocyte"]]).to_numpy()
    X["K"] = zs(d[[LIMB["myocyte"], LIMB["tenocyte"]]].mean(axis=1)).to_numpy()
    X["C_x_inA"] = X.C * X.in_A; X["K_x_inA"] = X.K * X.in_A
    beta, cov, pll, _ = K._firth_fit(X.to_numpy(float), yy)
    r = K.firth_logistic(X, yy, test=["C", "K", "in_A", "C_x_inA", "K_x_inA"]).set_index("term")
    lr, pj, _ = omnibus(K, X, yy, ["C_x_inA", "K_x_inA"])
    ix = {c: X.columns.get_loc(c) for c in X.columns}
    base = {"universe": "UP (AMC genes + U1)", "outcome": "y_spine (MGI MP:0004174 branch)", "model": "Firth logistic, pooled interaction",
            "n": len(d), "n_y1": int(yy.sum()), "role": "secondary", "status": "assessed"}
    rows = []
    for term, direc, lab in [("C_x_inA", "<", "chondrocyte x in_A (two-route prediction < 0)"),
                             ("K_x_inA", ">", "K x in_A (two-route prediction > 0)"),
                             ("C", ">", "chondrocyte slope outside lists (pooled model)"),
                             ("K", ">", "K slope outside lists (pooled model)"),
                             ("in_A", ">", "AMC membership main effect (pooled model; cf. M8-C2 PH1, seen)")]:
        b, se, p2 = float(r.loc[term, "beta"]), float(r.loc[term, "se"]), float(r.loc[term, "p_plrt"])
        lbl = "odds-ratio ratio (interaction)" if "_x_" in term else ("odds ratio (membership)" if term == "in_A" else "odds ratio per SD")
        rows.append({**base, "id": f"S3_{term}", "analysis": f"S3 two-route model: {lab}", "predictor": term,
                     "role": "secondary" if "_x_" in term else "secondary (component)",
                     "seen_status": "new" if term != "in_A" else "partly seen", "effect_label": lbl, "effect": np.exp(b),
                     "ci_low": np.exp(b - 1.96 * se), "ci_high": np.exp(b + 1.96 * se), "beta": b, "se": se,
                     "p_two_sided": p2, "p_one_sided": one_sided(b, p2, direc), "direction_tested": f"beta {direc} 0"})
    for main, inter, lab in [("C", "C_x_inA", "chondrocyte"), ("K", "K_x_inA", "K")]:
        b = beta[ix[main]] + beta[ix[inter]]
        se = float(np.sqrt(cov[ix[main], ix[main]] + cov[ix[inter], ix[inter]] + 2 * cov[ix[main], ix[inter]]))
        z = b / se; p2 = float(2 * st.norm.sf(abs(z)))
        rows.append({**base, "id": f"S3_{main}_within_AMC", "role": "secondary (component)",
                     "analysis": f"S3 two-route model: {lab} slope within AMC genes (Wald)",
                     "predictor": f"{main}+{inter}", "seen_status": "partly seen", "effect_label": "odds ratio per SD", "effect": np.exp(b),
                     "ci_low": np.exp(b - 1.96 * se), "ci_high": np.exp(b + 1.96 * se), "beta": b, "se": se, "p_two_sided": p2,
                     "p_one_sided": one_sided(b, p2, ">"), "direction_tested": "beta > 0", "note": "Wald test"})
    rows.append({**base, "id": "S3_joint", "analysis": "S3 two-route model: joint 2-df test of both interaction terms",
                 "predictor": "C_x_inA, K_x_inA", "seen_status": "new", "effect_label": "chi-square (2 df)",
                 "chi2": lr, "df": 2, "p_two_sided": pj, "direction_tested": "two-sided",
                 "note": f"coefficients C_x_inA {beta[ix['C_x_inA']]:+.3f}, K_x_inA {beta[ix['K_x_inA']]:+.3f}"})
    return rows


def gwas_rows(D: pd.DataFrame, s: str, variant: str, stat: str, cluster: bool, rid: str, lead: bool):
    d = D.dropna(subset=[stat]).copy()
    yv = inverse_normal(d[stat]).to_numpy()
    X = pd.DataFrame({"const": 1.0, "chondrocyte": zs(d[LIMB["chondrocyte"]]).to_numpy(), "myocyte": zs(d[LIMB["myocyte"]]).to_numpy(),
                      "log10_length": d.log10_length.to_numpy(), "log10_n_snps": d.log10_n_snps.to_numpy()})
    if cluster:
        groups = (d.chr.astype(np.int64) * 1000 + (d.start // 3_000_000).astype(np.int64)).to_numpy()
        fit = sm.OLS(yv, X).fit(cov_type="cluster", cov_kwds={"groups": groups})
        se_note = f"cluster-robust SE, {len(np.unique(groups))} clusters (chr x 3-Mb block)"
    else:
        fit = sm.OLS(yv, X).fit(cov_type="HC3"); se_note = "HC3 SE"
    rows = []
    for term, direc in [("chondrocyte", ">"), ("myocyte", "two-sided")]:
        b, se, p2 = float(fit.params[term]), float(fit.bse[term]), float(fit.pvalues[term])
        rows.append({"id": f"{rid}_{term}", "analysis": f"S6 AIS GWAS {s} ({variant}; {stat}; {se_note}) - NOT LD-aware",
                     "role": "secondary" if variant == "UG" else "secondary (sensitivity)", "seen_status": "new", "universe": "UG" if "b" not in variant.split(":")[0] else "UG-b",
                     "outcome": f"inverse-normal {stat}", "predictor": term, "model": "OLS", "n": len(d), "n_y1": np.nan,
                     "status": "assessed", "effect_label": "SD of gene score per SD of specificity", "effect": b,
                     "ci_low": b - 1.96 * se, "ci_high": b + 1.96 * se, "beta": b, "se": se, "p_two_sided": p2,
                     "p_one_sided": one_sided(b, p2, ">") if direc == ">" else np.nan,
                     "direction_tested": "beta > 0" if direc == ">" else "two-sided",
                     "note": ("lead study for S6; " if lead else "replication study; ") + "not LD-aware"})
    return rows


# ============================================================================== run
def run(kit: str, m3: str):
    np.random.seed(SEED)
    K, D, counts = build(kit, m3)
    U1, UA, UP = D["U1"], D["UA"], D["UP"]
    C = {"chondrocyte": lambda d: d[LIMB["chondrocyte"]]}
    KK = {"K": lambda d: d[[LIMB["myocyte"], LIMB["tenocyte"]]].mean(axis=1)}
    SCH = {"Schwann": lambda d: d[LIMB["Schwann"]]}
    res = []
    sp = "y_spine (MGI MP:0004174 branch)"
    # ---- PRIMARY
    r, _ = logit(K, U1, "y_spine", C, rid="PRIMARY", analysis="PRIMARY: chondrocyte score -> mouse spine curvature, disease genes outside both lists",
                 role="primary", seen="new (confirmatory)", universe="U1", outcome=sp, min_n=500, min_y=50)
    res += r
    # ---- controls
    for rid, y, dep, lab, dirn in [("CTRL_pos_cartilage", "y_cart", "depth_ex_cart", "positive control: mouse abnormal cartilage morphology (MP:0000163)", ">"),
                                   ("CTRL_neg_hearing", "y_hear", "depth_ex_hear", "negative control: mouse abnormal hearing physiology (MP:0001963)", ">"),
                                   ("CTRL_neg_eye", "y_eye", "depth_ex_eye", "negative control: mouse abnormal eye morphology (MP:0002092)", ">")]:
        r, _ = logit(K, U1, y, C, rid=rid, analysis=lab, role="control", seen="new", universe="U1", outcome=y, depth=dep, direction=dirn)
        res += r
    # ---- S1 Schwann
    r, _ = logit(K, U1, "y_spine", SCH, rid="S1_Schwann", analysis="S1: Schwann score in place of chondrocyte", role="secondary",
                 seen="new", universe="U1", outcome=sp)
    res += r
    # ---- S2 five scores jointly
    five = {k: (lambda col: (lambda d: d[col]))(v) for k, v in LIMB.items()}
    r, (X, yy) = logit(K, U1, "y_spine", five, rid="S2", analysis="S2: five limb scores jointly (per-score terms)", role="secondary",
                       seen="new", universe="U1", outcome=sp, direction=">")
    for row in r:
        row["id"] = f"S2_{row['predictor']}"; row["role"] = "secondary (component)"
        row["direction_tested"] = "OR > 1 (component, not a separate test)"
    res += r
    lr, p5, co = omnibus(K, X, yy, list(LIMB))
    res.append({"id": "S2_omnibus", "analysis": "S2: five limb scores jointly, 5-df penalized LRT", "role": "secondary", "seen_status": "new",
                "universe": "U1", "outcome": sp, "predictor": "; ".join(LIMB), "model": "Firth logistic", "n": len(yy), "n_y1": int(yy.sum()),
                "status": "assessed", "effect_label": "chi-square (5 df)", "chi2": lr, "df": 5, "p_two_sided": p5,
                "direction_tested": "two-sided", "note": "coefficients per z: " + "; ".join(f"{k} {v:+.3f}" for k, v in co.items())})
    # ---- S3 two-route model
    res += two_route(K, UP)
    # ---- S4 split outcome
    for uni, Ux, seen in [("U1", U1, "new"), ("UA", UA, "partly seen (within-AMC mouse label used in M8-C2)")]:
        for yk, other, lab in [("y_spine_nomusc", "y_spine_musc", "curvature WITHOUT a mouse muscle phenotype"),
                               ("y_spine_musc", "y_spine_nomusc", "curvature WITH a mouse muscle phenotype")]:
            Dx = Ux[Ux[other] == 0]
            for pn, pf in [("chondrocyte", C), ("K", KK)]:
                dirn = ">" if (uni == "U1" and yk == "y_spine_nomusc" and pn == "chondrocyte") else ">"
                r, _ = logit(K, Dx, yk, pf, rid=f"S4_{uni}_{yk}_{pn}", analysis=f"S4: {lab} ({uni}), {pn}",
                             role="secondary" if uni == "U1" else "secondary (partly seen)",
                             seen=seen, universe=f"{uni} minus genes in the other curvature class", outcome=yk,
                             depth="depth_ex_spine_musc", direction=dirn, min_y=20)
                for row in r:
                    if not (uni == "U1" and yk == "y_spine_nomusc" and pn == "chondrocyte"):
                        row["direction_tested"] = "two-sided"
                res += r
    # ---- S5 IMPC
    for rid, Ux, uni in [("S5_IMPC", D["UI"], "UI"), ("S5b_IMPC_HPO", D["UI-b"], "UI-b")]:
        r, _ = logit(K, Ux, "impc_spine", C, rid=rid, analysis=f"S5: IMPC systematic screen, significant MP:0004174-branch call ({uni})",
                     role="secondary" if uni == "UI" else "secondary (sensitivity)", seen="new", universe=uni, outcome="impc_spine",
                     depth=None, min_n=500, min_y=20)
        res += r
    # ---- S6 GWAS (not LD-aware)
    for k, s in enumerate(STUDIES):
        j, jb = D["gwas"][s]
        res += gwas_rows(j, s, "UG", "mean_chi2", False, f"S6_{s}", k == 0)
        res += gwas_rows(j, s, "UG:a cluster", "mean_chi2", True, f"S6a_{s}", k == 0)
        res += gwas_rows(jb, s, "UG-b: Latypova genes removed", "mean_chi2", False, f"S6b_{s}", k == 0)
        res += gwas_rows(j, s, "UG:c minp_adj", "minp_adj", False, f"S6c_{s}", k == 0)
    # ---- S7 sensitivities of the primary
    r, _ = logit(K, U1, "y_spine", C, rid="S7a_nodepth", analysis="S7a: primary model without the mouse-depth covariate", role="secondary (sensitivity)",
                 seen="new", universe="U1", outcome=sp, depth=None)
    res += r
    r, _ = logit(K, U1, "y_lateral", C, rid="S7b_lateral", analysis="S7b: lateral curvature only (MP:0000161, MP:0000069)", role="secondary (sensitivity)",
                 seen="new", universe="U1", outcome="y_lateral", depth="depth_ex_lateral", min_y=20)
    res += r
    # ---- S8 single-predictor estimates for the figure
    for rid, Ux, uni, pn, pf, seen in [("S8_mouse_U1_K", U1, "U1", "K", KK, "previously seen (M8-C2 S7)"),
                                       ("S8_mouse_UA_K", UA, "UA", "K", KK, "previously seen (M8-C2 primary)"),
                                       ("S8_mouse_UA_C", UA, "UA", "chondrocyte", C, "partly seen (M8-C2 S6 omnibus coefficient)")]:
        r, _ = logit(K, Ux, "y_spine", pf, rid=rid, analysis=f"S8 figure: {pn} alone -> mouse spine curvature ({uni})", role="figure",
                     seen=seen, universe=uni, outcome=sp)
        res += r
    for rid, Ux, uni, pn, pf in [("S8_hpo_HU1_K", D["HU1"], "HU1", "K", KK), ("S8_hpo_HU1_C", D["HU1"], "HU1", "chondrocyte", C),
                                 ("S8_hpo_HUA_K", D["HUA"], "HUA", "K", KK), ("S8_hpo_HUA_C", D["HUA"], "HUA", "chondrocyte", C)]:
        r, _ = logit(K, Ux, "y_hpo_scol", pf, rid=rid, analysis=f"S8 figure: {pn} alone -> HPO scoliosis ({uni})", role="figure",
                     seen="previously seen (HPO label; hypothesis-generating)", universe=uni, outcome="y_hpo_scol (HP:0002650 branch)",
                     depth="hpo_depth", depth_fn="log")
        res += r
    # ---- POST HOC (defined after the primary and secondary results were seen; exploratory; decide nothing)
    ph = "post hoc (exploratory)"
    r, _ = logit(K, D["UI"], "impc_spine", KK, rid="PH1_IMPC_K", analysis="PH1 (post hoc): K in place of chondrocyte, IMPC screen (UI)",
                 role="post hoc", seen=ph, universe="UI", outcome="impc_spine", depth=None)
    res += r
    r, _ = logit(K, D["UI"], "impc_spine", C, rid="PH2_IMPC_pleiotropy",
                 analysis="PH2 (post hoc): S5 adjusted for IMPC pleiotropy (distinct significant IMPC MP terms outside the spine branch)",
                 role="post hoc", seen=ph, universe="UI", outcome="impc_spine", depth="impc_depth")
    res += r
    r, _ = logit(K, U1, "y_hear", C, rid="PH3_hearing_adj_cartilage",
                 analysis="PH3 (post hoc): hearing negative control adjusted for a mouse cartilage-morphology phenotype",
                 role="post hoc", seen=ph, universe="U1", outcome="y_hear", depth="depth_ex_hear", extra=("y_cart",))
    res += r
    for row in res:
        if row["role"] == "post hoc":
            row["direction_tested"] = "two-sided (post hoc)"
    out = pd.DataFrame(res)
    for col in RESULT_COLUMNS:
        if col not in out.columns:
            out[col] = np.nan
    # decision p: one-sided where a direction was pre-registered, else two-sided
    out["p_decision"] = np.where(out.direction_tested.astype(str).str.startswith(("OR >", "beta >", "beta <")) &
                                 ~out.direction_tested.astype(str).str.contains("component"), out.p_one_sided, out.p_two_sided)
    sec = (out.role == "secondary") & out.p_decision.notna()
    out.loc[sec, "q_bh_secondary"] = K.bh_fdr(out.loc[sec, "p_decision"].to_numpy(float))
    out = out[RESULT_COLUMNS]
    cnt = pd.DataFrame(counts)
    labels = pd.concat([UA.assign(universe="UA"), U1.assign(universe="U1")])[
        ["universe", "hgnc_id", "entrez_id", "ensembl_gene_id", "mgi_id", "y_spine", "y_spine_musc", "y_spine_nomusc", "y_lateral",
         "y_cart", "y_hear", "y_eye", "depth_ex_spine"] + list(LIMB.values())].sort_values(["universe", "hgnc_id"])
    return out, cnt, labels, D


def input_hashes(kit: str, m3: str) -> pd.DataFrame:
    rows = []
    for rel, exp in EXPECTED_SHA.items():
        base, rest = rel.split("/", 1)
        p = os.path.join(kit if base == "kit" else m3, rest)
        h = sha256(p)
        rows.append({"file": rel, "bytes": os.path.getsize(p), "sha256": h, "expected_sha256": exp, "match": h == exp})
    return pd.DataFrame(rows)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--kit", default=os.path.join(HERE, "kit")); ap.add_argument("--m3", default=os.path.join(HERE, "m3"))
    ap.add_argument("--out", default=os.getcwd())
    a = ap.parse_args(argv)
    hs = input_hashes(a.kit, a.m3)
    if not hs.match.all():
        raise SystemExit("input sha256 mismatch: " + ", ".join(hs.file[~hs.match]))
    out, cnt, labels, _ = run(a.kit, a.m3)
    os.makedirs(a.out, exist_ok=True)
    out.to_csv(os.path.join(a.out, "tr_results.csv"), index=False)
    cnt.to_csv(os.path.join(a.out, "tr_counts.csv"), index=False)
    hs.to_csv(os.path.join(a.out, "tr_inputs_sha256.csv"), index=False)
    labels.to_csv(os.path.join(a.out, "tr_gene_labels.csv"), index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 80)
    print(cnt.to_string(index=False))
    print(out[["id", "n", "n_y1", "status", "effect", "ci_low", "ci_high", "p_two_sided", "p_one_sided", "q_bh_secondary"]].to_string(index=False))


if __name__ == "__main__":
    main()
