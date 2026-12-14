"""M8 gate: cell type and developmental window.

Tests assert invariants, schemas, agreement with brute-force or analytic values, and reproducibility. No test
asserts an empirical outcome. Fixtures marked SYNTHETIC are built in memory and never written to results/.
"""
import gzip
import hashlib
import json

import numpy as np
import pandas as pd
import pytest
import scipy.optimize as so
import scipy.stats as st

from amc_sc import EXTERNAL, PROCESSED, RESULTS, SEED
from amc_sc import celltype_atlas as CA
from amc_sc import devwindow as DW
from amc_sc import fetch as F
from amc_sc import m0 as M0
from amc_sc import m8 as M8
from amc_sc import m8_fetch as MF
from amc_sc import mechanism as ME
from amc_sc import stats as S

OUT = RESULTS / "m8"
INT, AMC = "amc_sc_intersection", "amc_only"


# ------------------------------------------------------------------------------------------------------ fixtures
@pytest.fixture(scope="module")
def genes():
    cov = pd.read_parquet(PROCESSED / "gene_covariates.parquet")
    return cov[cov["in_A"]].copy()


@pytest.fixture(scope="module")
def limb():
    out = CA.load_limb()
    assert out is not None, "atlas L cache is missing"
    return out


@pytest.fixture(scope="module")
def cao():
    return CA.load_cao()


@pytest.fixture(scope="module")
def tidy():
    wide, _ = DW.evodevo_wide()
    return DW.evodevo_tidy(wide, ME.evodevo_groups())


@pytest.fixture(scope="module")
def primary():
    return json.loads((OUT / "m8_primary_test.json").read_text())


def synthetic_ontology(rng, n_terms=12):
    """SYNTHETIC ontology: a random DAG given as ancestor sets (transitively closed)."""
    terms = [f"T{i}" for i in range(n_terms)]
    parents = {t: set() for t in terms}
    for i in range(1, n_terms):
        for j in rng.choice(i, size=min(i, int(rng.integers(0, 3))), replace=False):
            parents[terms[i]].add(terms[int(j)])
    anc = {}
    for t in terms:                       # terms are in topological order (parents have smaller index)
        anc[t] = set(parents[t])
        for p in parents[t]:
            anc[t] |= anc[p]
    return terms, anc


def synthetic_design(rng, n=300, k=3):
    """SYNTHETIC regression data."""
    X = pd.DataFrame(rng.normal(size=(n, k + 2)), columns=["c1", "c2"] + [f"b{i}" for i in range(k)])
    X.insert(0, "const", 1.0)
    eta = 0.3 * X["c1"] - 0.2 * X["c2"] + 0.4 * X["b0"]
    y = (rng.random(n) < 1 / (1 + np.exp(-eta))).astype(float)
    return X, y


# ------------------------------------------------------------------------------------------- design and schemas
def test_design_is_logged_and_referenced(primary):
    text = (PROCESSED.parent.parent / "CHANGELOG_m8.md").read_text()
    assert "## 0. Design (pre-registration)" in text
    assert f"**Logged: {M8.DESIGN_UTC} (UTC).**" in text
    assert primary["design_logged_utc"] == M8.DESIGN_UTC


def test_panel_constants_match_roadmap():
    assert CA.PANEL == ["skeletal myocyte", "tenocyte/fibroblast", "chondrocyte", "osteoblast",
                        "notochord/sclerotome", "motor neuron", "proprioceptive sensory neuron", "Schwann cell"]
    assert set(CA.PANEL_L) <= set(CA.PANEL) and set(CA.PANEL_C) <= set(CA.PANEL)
    assert set(CA.PANEL_L_ALT) == set(CA.PANEL_L)
    assert set(CA.MARKERS) == set(CA.PANEL_L)
    terms = [t for ts in CA.PANEL_L.values() for t in ts]
    assert len(terms) == len(set(terms)), "a Cell Ontology term is pooled into two panel entries"


def test_panel_map_schema():
    pm = pd.read_csv(PROCESSED / "m8_celltype_panel_map.csv")
    assert list(pm.columns) == ["panel_entry", "atlas", "atlas_labels", "status", "reason_if_not_assessed", "n_cells",
                                "pooling"]
    assert len(pm) == 2 * len(CA.PANEL) and set(pm["panel_entry"]) == set(CA.PANEL)
    assert set(pm["status"]) <= {"assessed", "not assessed"}
    na = pm[pm["status"] == "not assessed"]
    assert na["reason_if_not_assessed"].notna().all() and (na["reason_if_not_assessed"].str.len() > 0).all()
    ok = pm[(pm["status"] == "assessed") & (pm["atlas"] == "limb_cellxgene")]
    assert (ok["n_cells"] >= CA.MIN_CELLS).all()
    for e in CA.PANEL:                                # every roadmap entry stays in the table for both atlases
        assert set(pm.loc[pm["panel_entry"] == e, "atlas"]) == {"limb_cellxgene", "cao2020"}


def test_primary_json_schema(primary):
    need = {"step", "question", "primary_test", "design_logged_utc", "n_total", "n_by_group", "effect_name", "effect",
            "ci95", "p_value", "outcome", "reason_if_not_assessable", "covariate_adjusted", "caveats"}
    assert need <= set(primary)
    assert primary["step"] == "M8" and primary["covariate_adjusted"] is True
    assert primary["outcome"] in {"supported", "not supported", "not assessable"}
    assert isinstance(primary["caveats"], list) and primary["caveats"]
    assert sum(primary["n_by_group"].values()) == primary["n_total"]
    if primary["outcome"] == "not assessable":
        assert primary["p_value"] is None and primary["reason_if_not_assessable"]
    else:
        assert 0 <= primary["p_value"] <= 1
        assert (primary["outcome"] == "supported") == (primary["p_value"] < 0.05)
        lo, hi = primary["ci95"]
        assert 1 <= lo <= hi and primary["effect"] >= 1
        assert primary["n_total"] >= M8.MIN_N and min(primary["n_by_group"].values()) >= M8.MIN_GROUP
    assert set(primary["panel_entries_assessed"]) | set(primary["panel_entries_not_assessed"]) == set(CA.PANEL)
    assert primary["direction"] == "two-sided (omnibus)"


def test_omnibus_table_consistent_with_primary(primary):
    om = pd.read_csv(OUT / "omnibus_tests.csv")
    assert om.groupby("analysis")["covariate_adjusted"].agg(lambda s: sorted(s) == [False, True]).all()
    assert (om["role"] == "primary").sum() == 2, "exactly one primary analysis (naive + adjusted rows)"
    assert (om["df"] == om["panel_entries"].str.split("|").map(len)).all()
    ok = om[om["assessable"]]
    assert (ok["chi2"] >= 0).all() and ok["p"].between(0, 1).all()
    assert np.allclose(ok["p"], st.chi2.sf(ok["chi2"], ok["df"]), rtol=1e-8, atol=0)
    assert (ok["composite_or_per_sd"] >= 1).all() and (ok["ci_low"] <= ok["ci_high"]).all()
    assert (om["n_intersection"] + om["n_amc_only"] == om["n"]).all()
    is_primary = (om["role"] == "primary") & om["covariate_adjusted"]
    row = om[is_primary].iloc[0]
    assert row["p_label"] == "primary, raw"
    assert (om.loc[~is_primary, "p_label"] == "secondary, uncorrected").all()
    if primary["p_value"] is not None:
        assert np.isclose(row["p"], primary["p_value"], rtol=1e-8)
        assert np.isclose(row["composite_or_per_sd"], primary["effect"], rtol=1e-8)
        assert row["n"] == primary["n_total"]


def test_panel_coefficients_schema():
    pc = pd.read_csv(OUT / "panel_coefficients.csv")
    assert set(pc["model"]) == {"joint", "single_entry"}
    assert (pc["label"] == "secondary, uncorrected").all()
    assert np.allclose(np.exp(pc["log_or_per_z"]), pc["or_per_z"])
    assert (pc["or_ci_low"] <= pc["or_per_z"]).all() and (pc["or_per_z"] <= pc["or_ci_high"]).all()
    assert pc["p_plrt_uncorrected"].between(0, 1).all()


# ----------------------------------------------------------------------------------------- ontology un-rolling
def test_unroll_recovers_own_values_bruteforce():
    rng = np.random.default_rng(SEED)
    for _ in range(20):
        terms, anc = synthetic_ontology(rng)                           # SYNTHETIC
        own = rng.integers(0, 50, size=(7, len(terms))).astype(float)
        rolled = np.zeros_like(own)
        for j, c in enumerate(terms):                                  # brute force: sum over self and descendants
            for i, d in enumerate(terms):
                if d == c or c in anc[d]:
                    rolled[:, j] += own[:, i]
        B = CA.descendant_matrix(terms, anc)
        assert np.allclose(CA.unroll(rolled, B), own)
        assert np.allclose(CA.unroll(rolled[0], B)[0], own[0])


def synthetic_payload(rng, tissues, terms, anc, n_genes=15):
    """SYNTHETIC API payload in the reduced CELLxGENE layout, generated from known own values."""
    cells = {t: rng.integers(60, 400, size=len(terms)) for t in tissues}
    truth, es = {}, {}
    for k in range(n_genes):
        g = f"ENSG{k:011d}"
        es[g] = {}
        for t in tissues:
            n_own = np.array([rng.integers(0, c + 1) for c in cells[t]])
            if k == 0:
                n_own = cells[t].copy()                               # one gene detected in every cell
            s_own = n_own * rng.uniform(0.5, 3.0, size=len(terms))
            truth[(g, t)] = (n_own, s_own)
            d = {}
            for c in terms:
                m = np.array([x == c or c in anc[x] for x in terms])
                n, s = int(n_own[m].sum()), float(s_own[m].sum())
                denom = int(cells[t][m & (n_own > 0)].sum())          # the API counts detected descendant types only
                if n > 0:
                    d[c] = {"aggregated": {"me": s / n, "n": n, "pc": n / denom, "tpc": n / cells[t].sum()}}
            d["tissue_stats"] = {"aggregated": {"me": 1.0, "n": int(n_own.sum()), "tpc": 0.5}}
            es[g][t] = d
    labels = {t: {"tissue_stats": {"aggregated": {"total_count": int(cells[t].sum())}}} for t in tissues}
    return {"snapshot_id": "SYNTHETIC", "expression_summary": es, "cell_type_labels": labels}, cells, truth


def test_parse_limb_on_synthetic_payload():
    rng = np.random.default_rng(SEED + 1)
    terms, anc = synthetic_ontology(rng, 9)                            # SYNTHETIC
    tissues = list(CA.LIMB_TISSUES)
    payload, cells, truth = synthetic_payload(rng, tissues, terms, anc)
    annotated = {name: {t: t.lower() for t in terms} for name in CA.LIMB_TISSUES.values()}
    long, cts, check = CA.parse_limb([payload], annotated, anc)
    assert check["snapshot_id"] == "SYNTHETIC"
    for tis, name in CA.LIMB_TISSUES.items():
        assert list(cts.loc[cts["tissue"] == name].set_index("cl_id").loc[terms, "n_cells"]) == list(cells[tis])
    w = long.set_index(["ensembl_gene_id", "cl_id"])
    for g in payload["expression_summary"]:
        n = sum(truth[(g, t)][0] for t in tissues)
        s = sum(truth[(g, t)][1] for t in tissues)
        assert np.array_equal(w.loc[g].loc[terms, "n_expr"].to_numpy(), n)
        assert np.allclose(w.loc[g].loc[terms, "sum_expr"].to_numpy(), s)


def test_parse_limb_detects_wrong_ontology():
    rng = np.random.default_rng(SEED + 2)
    for _ in range(50):                                                # SYNTHETIC ontology with at least one edge
        terms, anc = synthetic_ontology(rng, 9)
        if any(anc.values()):
            break
    payload, _, _ = synthetic_payload(rng, list(CA.LIMB_TISSUES), terms, anc)
    annotated = {name: {t: t for t in terms} for name in CA.LIMB_TISSUES.values()}
    with pytest.raises(RuntimeError):
        CA.parse_limb([payload], annotated, {t: set() for t in terms})   # hierarchy ignored: closure must fail


def test_reduce_wmg_keeps_only_limb_tissues():
    payload = {"snapshot_id": "SYNTHETIC",                             # SYNTHETIC
               "expression_summary": {"ENSG1": {"UBERON:0002102": {"a": 1}, "UBERON:0000955": {"b": 2}},
                                      "ENSG2": {"UBERON:0000955": {"b": 2}}},
               "term_id_labels": {"cell_types": {"UBERON:0002103": {"x": 1}, "UBERON:0000955": {"y": 2}}}}
    red = MF.reduce_wmg(payload)
    assert red["snapshot_id"] == "SYNTHETIC"
    assert red["expression_summary"] == {"ENSG1": {"UBERON:0002102": {"a": 1}}, "ENSG2": {}}
    assert set(red["cell_type_labels"]) == {"UBERON:0002103"}


def test_gene_batches_cover_once_catalogue_first():
    cat, oth = ["g3", "g1", "zz"], ["g2", "g1", "g9", "g5"]
    b = MF.gene_batches(cat, oth, {"g1", "g2", "g3", "g5", "g9"})
    flat = [g for x in b for g in x]
    assert flat == ["g1", "g3", "g2", "g5", "g9"] and len(flat) == len(set(flat))


def test_limb_atlas_real_invariants(limb):
    long, cts, check = limb
    tot = cts.groupby("tissue")["n_cells"].sum()
    for name in CA.LIMB_TISSUES.values():
        assert check["tissues"][name]["cells"] == tot[name]
        fd = json.loads((EXTERNAL / f"cellxgene/wmg_filters_{name}.json").read_text())["filter_dims"]
        assert [d["id"] for d in fd["datasets"]] == [CA.LIMB_DATASET_ID], "limb tissue must hold one dataset"
    assert (cts["n_cells"] >= 0).all() and (cts["n_cells"] <= cts["n_cells_rolled_up"]).all()
    n_cells = cts.groupby("cl_id")["n_cells"].sum()
    assert (long["n_expr"] <= long["cl_id"].map(n_cells)).all() and (long["n_expr"] >= 0).all()
    assert (long["sum_expr"] >= 0).all() and (long.loc[long["n_expr"] == 0, "sum_expr"] == 0).all()
    assert not long.duplicated(["ensembl_gene_id", "cl_id"]).any()


def test_limb_batches_single_snapshot_and_manifest():
    man = json.loads(F.MANIFEST.read_text())
    files = CA.limb_batches()
    assert files
    snaps = set()
    for p in files:
        e = man[str(p.relative_to(EXTERNAL))]
        snaps.add(e["snapshot_id"])
        assert e["upstream_bytes"] > e["bytes"] and len(e["upstream_sha256"]) == 64
        assert e["n_genes_absent_from_response"] == 0
    assert len(snaps) == 1


def test_limb_reference_set(limb):
    long, cts, _ = limb
    E, Fr, tab = CA.limb_matrices(long, cts, CA.PANEL_L)
    assert list(E.columns) == list(tab["cell_type"]) == list(Fr.columns)
    assert set(CA.PANEL_L) <= set(E.columns)
    other = tab[tab["panel_entry"] == ""]
    assert (other["n_cells"] >= CA.MIN_CELLS).all()
    pooled = {t for ts in CA.PANEL_L.values() for t in ts}
    assert not pooled & set(other["cl_terms"])
    assert ((Fr.to_numpy() >= 0) & (Fr.to_numpy() <= 1)).all() and (E.to_numpy() >= 0).all()
    grp = CA.PANEL_L["chondrocyte"]                   # pooled group = sum of its own terms (brute force, 25 genes)
    n_cells = cts.groupby("cl_id")["n_cells"].sum()
    sub = long[long["cl_id"].isin(grp)].groupby("ensembl_gene_id")[["sum_expr", "n_expr"]].sum()
    ids = list(E.index[:25])
    assert np.allclose(E.loc[ids, "chondrocyte"], sub.loc[ids, "sum_expr"] / n_cells[grp].sum())
    assert np.allclose(Fr.loc[ids, "chondrocyte"], sub.loc[ids, "n_expr"] / n_cells[grp].sum())


# -------------------------------------------------------------------------------------------- specificity score
def test_specificity_analytic_and_invariants():
    E = pd.DataFrame([[0.0, 0.0, 3.0], [1.0, 1.0, 1.0], [0.0, 0.0, 0.0], [1.0, 2.0, 3.0]], index=list("abcd"),
                     columns=["x", "y", "z"])                          # SYNTHETIC
    Z, flat = CA.specificity(E)
    assert np.allclose(Z.loc["a"], [-1 / np.sqrt(2), -1 / np.sqrt(2), np.sqrt(2)])
    assert list(flat) == [False, True, True, False]
    assert (Z.loc[["b", "c"]].to_numpy() == 0).all()
    assert np.allclose(Z.loc["d"], [-np.sqrt(1.5), 0, np.sqrt(1.5)])
    rng = np.random.default_rng(SEED)
    R = pd.DataFrame(rng.gamma(1.0, size=(50, 9)))
    Zr, fr = CA.specificity(R)
    assert not fr.any() and np.allclose(Zr.mean(1), 0) and np.allclose(Zr.std(1, ddof=0), 1)
    assert np.allclose(CA.specificity(R * 7.5 + 2)[0], Zr), "z-score must be invariant to affine rescaling"


def test_cao_tables(cao):
    T, Fr = cao
    assert T.shape[1] == 172 and T.shape == Fr.shape
    assert np.allclose(T.sum(0), 1e6, rtol=1e-6)
    assert ((Fr.to_numpy() >= 0) & (Fr.to_numpy() <= 1)).all() and (T.to_numpy() >= 0).all()
    assert set(CA.PANEL_C.values()) <= set(T.columns)
    assert T.index.is_unique and T.index.str.fullmatch(r"ENSGR?\d+").all()      # ENSGR = PAR_Y in GENCODE v19


def test_gene_scores_table(genes):
    sc = pd.read_csv(OUT / "gene_specificity_scores.csv")
    assert len(sc) == len(genes) and sc["hgnc_id"].is_unique
    assert set(sc["partition"]) == {INT, AMC}
    zc = [c for c in sc.columns if c.startswith(("cao_z_", "limb_z_"))]
    assert len(zc) == len(CA.PANEL_C) + len(CA.PANEL_L)
    k = {"cao": 172, "limb": pd.read_csv(OUT / "atlas_celltypes.csv").query("atlas == 'limb_cellxgene'").shape[0]}
    for c in zc:                                                      # |z| <= sqrt(K - 1) for a population z-score
        assert sc[c].abs().max() <= np.sqrt(k[c.split("_")[0]] - 1) + 1e-9


# ------------------------------------------------------------------------------------------------- block test
def _pll(beta, X, y):
    eta = X @ beta
    p = 1 / (1 + np.exp(-eta))
    w = p * (1 - p)
    return float(np.sum(y * eta - np.log1p(np.exp(eta))) + 0.5 * np.linalg.slogdet((X.T * w) @ X)[1])


def test_block_test_matches_bruteforce_optimizer():
    rng = np.random.default_rng(SEED)
    X, y = synthetic_design(rng)                                       # SYNTHETIC
    block = ["b0", "b1", "b2"]
    Xm = X.to_numpy()
    cols = list(X.columns)
    free = [i for i, c in enumerate(cols) if c not in block]
    full = so.minimize(lambda b: -_pll(b, Xm, y), np.zeros(Xm.shape[1]), method="BFGS", options={"gtol": 1e-9})

    def restricted(bf):
        b = np.zeros(Xm.shape[1])
        b[free] = bf
        return -_pll(b, Xm, y)
    rest = so.minimize(restricted, np.zeros(len(free)), method="BFGS", options={"gtol": 1e-9})
    lr = 2 * (rest.fun - full.fun)
    t = CA.block_test(X, y, block)
    assert t["df"] == 3 and np.isclose(t["chi2"], lr, atol=1e-5)
    assert np.isclose(t["p"], st.chi2.sf(lr, 3), rtol=1e-4)
    assert np.allclose([t["beta"][c] for c in cols], full.x, atol=1e-4)
    idx = [cols.index(c) for c in block]
    sd = np.sqrt(full.x[idx] @ np.cov(Xm[:, idx], rowvar=False, ddof=1) @ full.x[idx])
    assert np.isclose(t["composite_or_per_sd"], np.exp(sd), rtol=1e-4) and t["composite_or_per_sd"] >= 1


def test_block_test_single_column_equals_m0_firth():
    rng = np.random.default_rng(SEED + 3)
    X, y = synthetic_design(rng, n=200, k=1)                           # SYNTHETIC
    ref = S.firth_logistic(X, y, test=["b0"]).set_index("term").loc["b0"]
    t = CA.block_test(X, y, ["b0"])
    assert np.isclose(t["p"], ref["p_plrt"], rtol=1e-10) and np.isclose(t["beta"]["b0"], ref["beta"])
    assert np.isclose(t["composite_log_or_per_sd"], abs(ref["beta"]) * X["b0"].std(ddof=1))


def test_block_test_invariant_to_block_reparametrisation():
    rng = np.random.default_rng(SEED + 4)
    X, y = synthetic_design(rng)                                       # SYNTHETIC
    block = ["b0", "b1", "b2"]
    a = CA.block_test(X, y, block)
    X2 = X.copy()
    X2["b0"], X2["b1"] = 2.0 * X["b0"] + X["b1"], X["b1"] - 0.5 * X["b2"]
    b = CA.block_test(X2, y, block)
    assert np.isclose(a["chi2"], b["chi2"], atol=1e-7)
    assert np.isclose(a["composite_or_per_sd"], b["composite_or_per_sd"], rtol=1e-6)


def test_bootstrap_and_calibration_are_seeded():
    rng = np.random.default_rng(SEED + 5)
    X, y = synthetic_design(rng, n=150, k=2)                           # SYNTHETIC
    a = CA.composite_bootstrap(X, y, ["b0", "b1"], B=40, seed=SEED)
    b = CA.composite_bootstrap(X, y, ["b0", "b1"], B=40, seed=SEED)
    assert a == b and 1 <= a["ci_low"] <= a["ci_high"]
    c = CA.null_calibration(X, y, ["b0", "b1"], B=40, seed=SEED)
    assert c == CA.null_calibration(X, y, ["b0", "b1"], B=40, seed=SEED)
    assert 0 < c["p_parametric_bootstrap"] <= 1 and np.isclose(c["chi2_q95_reference"], st.chi2.ppf(0.95, 2))


def test_omnibus_uses_m0_design_and_reports_not_assessable(genes):
    rng = np.random.default_rng(SEED)
    Z = pd.DataFrame(rng.normal(size=(len(genes), 2)), index=genes["ensembl_gene_id"].to_numpy(),
                     columns=["skeletal myocyte", "Schwann cell"])     # SYNTHETIC scores, not written anywhere
    und = pd.Series(False, index=Z.index)
    rows, coefs = M8.omnibus(genes, Z, und, list(Z.columns), analysis="SYNTHETIC", atlas="SYNTHETIC",
                             role="secondary", boot=20)
    d = M0.design(genes)
    assert [r["covariate_adjusted"] for r in rows] == [False, True]
    assert all(r["n"] == len(d) and r["n_intersection"] == int(d["in_S"].sum()) for r in rows)
    X = d[["const"] + M0.COVARS].assign(a=Z.loc[d["ensembl_gene_id"], "skeletal myocyte"].to_numpy(),
                                        b=Z.loc[d["ensembl_gene_id"], "Schwann cell"].to_numpy())
    assert np.isclose(rows[1]["chi2"], CA.block_test(X, d["in_S"].to_numpy(float), ["a", "b"])["chi2"])
    assert len(coefs) == 2 * 2 * 2
    few, _ = M8.omnibus(genes.iloc[:60], Z, und, list(Z.columns), analysis="SYNTHETIC", atlas="SYNTHETIC",
                        role="secondary", boot=5)
    assert all(not r["assessable"] and np.isnan(r["p"]) for r in few)
    one, _ = M8.omnibus(genes, Z, und, ["Schwann cell"], analysis="SYNTHETIC", atlas="SYNTHETIC", role="secondary",
                        boot=5)
    assert all(not r["assessable"] for r in one), "fewer than two panel entries is not assessable"


# ------------------------------------------------------------------------------------------------ reusable tables
def test_celltype_expression_parquet_schema():
    e = pd.read_parquet(PROCESSED / "m8_celltype_expression.parquet")
    assert list(e.columns) == ["atlas", "ensembl_gene_id", "hgnc_id", "cell_type", "expr", "frac_expressing",
                               "expr_unit", "n_cells"]
    assert set(e["atlas"]) <= {"cao2020", "limb_cellxgene"} and "cao2020" in set(e["atlas"])
    assert not e.duplicated(["atlas", "ensembl_gene_id", "cell_type"]).any()
    assert e["hgnc_id"].str.fullmatch(r"HGNC:\d+").all() and e["ensembl_gene_id"].str.fullmatch(r"ENSG\d{11}").all()
    assert (e["expr"] >= 0).all() and e["frac_expressing"].between(0, 1).all()
    per = e.groupby("atlas").agg(g=("ensembl_gene_id", "nunique"), c=("cell_type", "nunique"), n=("expr", "size"))
    assert (per["g"] * per["c"] == per["n"]).all(), "gene x cell type must be a complete grid per atlas"
    assert e.groupby("ensembl_gene_id")["hgnc_id"].nunique().max() == 1


def test_celltype_expression_matches_sources(cao, limb):
    e = pd.read_parquet(PROCESSED / "m8_celltype_expression.parquet")
    T, Fr = cao
    s = e[e["atlas"] == "cao2020"].sample(200, random_state=SEED)
    assert np.allclose(s["expr"], [T.at[g, c] for g, c in zip(s["ensembl_gene_id"], s["cell_type"])])
    assert np.allclose(s["frac_expressing"], [Fr.at[g, c] for g, c in zip(s["ensembl_gene_id"], s["cell_type"])])
    long, cts, _ = limb
    n_cells = cts.groupby("cl_id")["n_cells"].sum()
    w = long.set_index(["ensembl_gene_id", "cl_id"])
    lm = e[(e["atlas"] == "limb_cellxgene") & (e["cell_type"] == "osteoblast")].head(50)
    cl = CA.PANEL_L["osteoblast"][0]
    assert np.allclose(lm["expr"], [w.at[(g, cl), "sum_expr"] / n_cells[cl] for g in lm["ensembl_gene_id"]])
    assert (lm["n_cells"] == n_cells[cl]).all()


def test_evodevo_timeseries_schema_and_windows(tidy):
    ts = pd.read_parquet(PROCESSED / "m8_evodevo_timeseries.parquet")
    assert list(ts.columns) == ["ensembl_gene_id", "hgnc_id", "organ", "stage", "stage_index", "window", "prenatal",
                                "group", "median_tpm"]
    assert not ts.duplicated(["ensembl_gene_id", "organ", "stage"]).any()
    assert (ts["median_tpm"] >= 0).all() and ts["hgnc_id"].notna().all()
    per_gene = ts.groupby("ensembl_gene_id").size()
    assert per_gene.nunique() == 1 and per_gene.iloc[0] == 119
    flat = [s for w in DW.WINDOW_ORDER for s in DW.WINDOWS[w]]
    assert len(flat) == len(set(flat)) == 21 and set(ts["stage"]) == set(flat)
    assert (ts["prenatal"] == ts["window"].isin(DW.PRENATAL_WINDOWS)).all()
    assert (ts["prenatal"] == ts["stage"].str.contains("post conception")).all()
    both = tidy.groupby("organ")["prenatal"].agg(lambda s: bool(s.any() and (~s).any()))
    assert sorted(both[both].index) == sorted(DW.ORGANS5)


def test_evodevo_full_table_agrees_with_m5_extract(tidy):
    with gzip.open(EXTERNAL / DW.EVODEVO_HEADER, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
    amc = pd.read_csv(EXTERNAL / DW.EVODEVO_AMC, sep="\t", header=None, dtype=str)
    amc.columns = header
    t5 = DW.evodevo_tidy(amc, ME.evodevo_groups())
    sub = tidy[tidy["ensembl_gene_id"].isin(set(t5["ensembl_gene_id"]))].reset_index(drop=True)
    pd.testing.assert_frame_equal(sub, t5.reset_index(drop=True))


def test_window_table_bruteforce(tidy, genes):
    ids = sorted(genes["ensembl_gene_id"])[:12]
    sub = tidy[tidy["ensembl_gene_id"].isin(ids)]
    wt = DW.window_table(sub).set_index("ensembl_gene_id")
    for g in ids:
        t = sub[(sub["ensembl_gene_id"] == g) & sub["organ"].isin(DW.ORGANS5)]
        M = []
        for w in DW.WINDOW_ORDER:
            per_organ = [np.mean(np.log2(1 + x["median_tpm"])) for _, x in t[t["window"] == w].groupby("organ")]
            M.append(np.mean(per_organ))
        assert np.allclose(wt.loc[g, [f"M_{w}" for w in DW.WINDOW_ORDER]].to_numpy(float), M)
        expressed = t["median_tpm"].max() >= DW.TPM_EXPRESSED
        assert wt.at[g, "peak_window"] == (DW.WINDOW_ORDER[int(np.argmax(M))] if expressed else "not expressed")
        pb = np.mean([np.mean(np.log2(1 + x.loc[x["prenatal"], "median_tpm"]))
                      - np.mean(np.log2(1 + x.loc[~x["prenatal"], "median_tpm"])) for _, x in t.groupby("organ")])
        assert np.isclose(wt.at[g, "prenatal_bias"], pb)


def test_merge_small_windows():
    w = DW.WINDOW_ORDER
    peak = pd.Series([w[0]] * 10 + [w[1]] * 2 + [w[2]] * 6 + [w[3]] * 7 + [w[4]] * 1)     # SYNTHETIC
    m = DW.merge_small_windows(peak)
    assert m.value_counts().min() >= DW.MIN_WINDOW_GENES and len(m) == len(peak)
    assert m[peak == w[1]].iloc[0] == m[peak == w[2]].iloc[0], "a small window merges into the next later one"
    assert m[peak == w[4]].iloc[0] == m[peak == w[3]].iloc[0], "the last window merges into the previous one"
    big = pd.Series([w[0]] * 9 + [w[2]] * 6 + [w[3]] * 7)                                 # SYNTHETIC
    assert DW.merge_small_windows(big).equals(big)


def test_window_outputs_schema(genes):
    wg = pd.read_csv(OUT / "evodevo_window_per_gene.csv")
    assert len(wg) == len(genes)
    ok = wg[wg["status"] == "assessed"]
    assert set(ok["peak_window"]) <= set(DW.WINDOW_ORDER) | {"not expressed"}
    assert (ok.loc[ok["peak_window"] == "not expressed", "max_tpm_5organs"] < DW.TPM_EXPRESSED).all()
    wt = pd.read_csv(OUT / "window_tests.csv")
    assert (wt["label"] == "secondary, uncorrected").all() and wt["p_uncorrected"].between(0, 1).all()
    wc = pd.read_csv(OUT / "window_counts.csv")
    assert (wc[["n_intersection", "n_amc_only"]].sum(1) >= DW.MIN_WINDOW_GENES).all() or len(wc) == 1
    assert wc[["n_intersection", "n_amc_only"]].to_numpy().sum() == wt["n"].iloc[0]


# --------------------------------------------------------------------------- fetal-restricted genes, paralogues
def test_threshold_rules_at_boundaries():
    assert list(DW.fetal_restricted([5.0, 4.99, 5.0, 100.0], [0.99, 0.0, 1.0, np.nan])) == [True, False, False, False]
    assert list(DW.replacement([0.5, 0.5, 0.0, 2.0, 0.4], [1.0, 0.99, 1.0, 3.9, 0.9])) == [True, False, True, False, False]
    assert (DW.TPM_FETAL, DW.TPM_ADULT_MAX, DW.TPM_EXPRESSED, DW.REPLACEMENT_FOLD) == (5.0, 1.0, 1.0, 2.0)


def test_gtex_loader_matches_line_parse(genes):
    s = DW.gtex_muscle()
    want = set(genes["ensembl_gene_id"])
    seen = {}
    with gzip.open(DW.GTEX, "rt") as fh:
        fh.readline(), fh.readline()
        col = fh.readline().rstrip("\n").split("\t").index("Muscle - Skeletal")
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            g = f[0].split(".")[0]
            if g in want and "_PAR_Y" not in f[0]:
                assert g not in seen, "duplicate Ensembl ID in GTEx"
                seen[g] = float(f[col])
    assert len(seen) > 400
    assert all(np.isclose(s[g], v) for g, v in seen.items())


def test_fetal_restricted_table_recomputes(genes, tidy):
    fr = pd.read_csv(OUT / "fetal_restricted_genes.csv")
    assert len(fr) == len(genes) and fr["hgnc_id"].is_unique
    b = fr[fr["fr_b_status"] == "assessed"]
    assert (b["fr_b_skeletal_muscle"] == DW.fetal_restricted(b["cao_skeletal_muscle_cells_tpm"],
                                                             b["gtex_muscle_skeletal_tpm"])).all()
    assert not fr.loc[fr["fr_b_status"] != "assessed", "fr_b_skeletal_muscle"].any()
    ext = DW.organ_extremes(tidy[tidy["ensembl_gene_id"].isin(genes["ensembl_gene_id"])])
    ext = ext[DW.fetal_restricted(ext["prenatal_max_tpm"], ext["postnatal_max_tpm"])]
    organs = ext.groupby("ensembl_gene_id")["organ"].agg(";".join)
    got = fr.set_index("ensembl_gene_id")["fr_a_organs"].fillna("")
    assert got[got != ""].to_dict() == organs.to_dict()
    assert (fr["fr_a_any_organ"] == (fr["fr_a_organs"].fillna("") != "")).all()
    assert not (fr["fr_a_strict"] & ~fr["fr_a_any_organ"]).any()
    assert (fr["fetal_restricted_any"] == (fr["fr_a_any_organ"] | fr["fr_b_skeletal_muscle"])).all()


def test_paralogue_cache_and_pairs(genes):
    ids = sorted(genes["ensembl_gene_id"])
    par, missing = DW.load_paralogues(ids)
    assert not missing, "a paralogue response is missing from the cache"
    assert not par.duplicated(["ensembl_gene_id", "paralogue_ensembl_id"]).any()
    assert (par["ensembl_gene_id"] != par["paralogue_ensembl_id"]).all()
    links = set(zip(par["ensembl_gene_id"], par["paralogue_ensembl_id"]))
    pairs = pd.read_csv(OUT / "paralogue_replacement_pairs.csv")
    fr = pd.read_csv(OUT / "fetal_restricted_genes.csv").set_index("ensembl_gene_id")
    for r in pairs.itertuples():
        assert (r.ensembl_gene_id, r.paralogue_ensembl_id) in links
        assert DW.fetal_restricted([r.gene_fetal_max_tpm], [r.gene_adult_max_tpm])[0]
        assert DW.replacement([r.paralogue_fetal_max_tpm], [r.paralogue_adult_max_tpm])[0]
        if r.context.startswith("Evo-Devo "):
            assert r.context.split(" ", 1)[1] in str(fr.at[r.ensembl_gene_id, "fr_a_organs"]).split(";")
        else:
            assert bool(fr.at[r.ensembl_gene_id, "fr_b_skeletal_muscle"])
    assert not pairs.duplicated(["ensembl_gene_id", "paralogue_ensembl_id", "context"]).any()


def test_positive_control_is_reported_either_way():
    pc = json.loads((OUT / "positive_control_chrng.json").read_text())
    for k in ("CHRNG_recovered_as_fetal_restricted", "CHRNG_to_CHRNE_recovered_as_replacement_pair",
              "CHRNE_listed_as_Ensembl_paralogue_of_CHRNG", "CHRNG_in_AMC_catalogue"):
        assert isinstance(pc[k], bool)
    assert pc["thresholds"] == {"fetal_min_tpm": 5.0, "adult_max_tpm_exclusive": 1.0, "paralogue_adult_min_tpm": 1.0,
                                "paralogue_fold": 2.0}
    pairs = pd.read_csv(OUT / "paralogue_replacement_pairs.csv")
    hit = ((pairs["ensembl_gene_id"] == pc["CHRNG_ensembl_gene_id"])
           & (pairs["paralogue_ensembl_id"] == pc["CHRNE_ensembl_gene_id"])).any()
    assert bool(hit) == pc["CHRNG_to_CHRNE_recovered_as_replacement_pair"]


def test_label_qc_table():
    qc = pd.read_csv(OUT / "label_qc_markers.csv")
    assert set(qc["atlas"]) <= {"cao2020", "limb_cellxgene"}
    ok = qc[qc["status"] == "assessed"]
    assert (ok["rank_of_panel_cell_type"].between(1, ok["n_cell_types"])).all()
    assert (ok["z_positive"].astype(str) == (ok["z"] > 0).astype(str)).all()


# --------------------------------------------------------------------------------------- provenance, determinism
def test_new_raw_files_are_in_manifest():
    man = json.loads(F.MANIFEST.read_text())
    files = ([EXTERNAL / f"cao2020/{f}" for f in MF.CAO_FILES.values()] + CA.limb_batches()
             + [CA.CL_FILE, EXTERNAL / DW.EVODEVO_ALL, EXTERNAL / "cellxgene/wmg_primary_filter_dimensions.json"]
             + [EXTERNAL / f"cellxgene/wmg_filters_{t}.json" for t in CA.LIMB_TISSUES.values()]
             + sorted((EXTERNAL / "ensembl/paralogues").glob("*.json")))
    assert len(files) > 400
    for p in files:
        name = str(p.relative_to(EXTERNAL))
        assert name in man, f"{name} is not in the manifest"
        assert man[name]["sha256"] == F.sha256_file(p), f"{name}: hash differs from the manifest"
    assert man[DW.EVODEVO_ALL]["upstream_sha256"] == man[DW.EVODEVO_AMC]["upstream_sha256"]


def test_source_probe_log():
    pr = pd.read_csv(OUT / "source_probes.csv")
    assert {"label", "url", "utc", "status"} <= set(pr.columns) and len(pr) >= 8
    hosts = " ".join(pr["url"])
    for h in ("ftp.ncbi.nlm.nih.gov", "api.cellxgene.cziscience.com", "descartes.brotmanbaty.org",
              "developmental.cellatlas.io", "ftp.ebi.ac.uk"):
        assert h in hosts
    assert "storage.googleapis.com" not in hosts


def _hashes():
    files = sorted(OUT.rglob("*")) + sorted(PROCESSED.glob("m8_*"))
    return {str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in files if p.is_file()}


def test_run_is_offline_and_byte_identical(monkeypatch):
    """run() regenerates every M8 output from the cache, without network, byte-identically."""
    import requests

    def no_network(*a, **k):
        raise AssertionError("network access attempted during run()")
    for fn in ("get", "post", "request", "head"):
        monkeypatch.setattr(requests, fn, no_network)
    monkeypatch.setattr(requests.Session, "request", no_network)
    before = _hashes()
    assert len(before) >= 18
    M8.run()
    assert _hashes() == before
