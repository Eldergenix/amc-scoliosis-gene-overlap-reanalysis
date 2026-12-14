"""M15 gate: positive-unlabelled model and HPO time-split validation.

Tests assert invariants, schemas, numerical correctness against brute force or analytic values, and reproducibility.
They never assert an empirical outcome. Fixtures marked SYNTHETIC are test data only and are never written to results/.
"""
import gzip
import hashlib
import itertools
import json
from datetime import date

import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components
from sklearn.metrics import roc_auc_score

from amc_sc import EXTERNAL, PROCESSED, RAW, RESULTS, SEED
from amc_sc import clinvar as CV
from amc_sc import diffusion as DF
from amc_sc import hpo_history as HH
from amc_sc import m15
from amc_sc import network as NW
from amc_sc import pubdate as PD
from amc_sc import pulearn as PU

OUT = RESULTS / "m15"
ROOT = RAW.parents[1]


# =============================================================================================== SYNTHETIC fixtures
@pytest.fixture(scope="module")
def synthetic_scores():
    """SYNTHETIC scores with ties and a binary outcome."""
    rng = np.random.default_rng(7)
    y = (rng.random(90) < 0.25).astype(int)
    a = np.round(rng.normal(size=90) + 0.8 * y, 1)          # rounding creates ties
    b = np.round(rng.normal(size=90) + 0.3 * y + 0.5 * a, 1)
    return a, b, y


@pytest.fixture(scope="module")
def synthetic_graph():
    """SYNTHETIC connected weighted graph of 40 nodes with a dense kernel computed by matrix inversion."""
    rng = np.random.default_rng(11)
    n = 40
    A = np.triu((rng.random((n, n)) < 0.15) * rng.random((n, n)), 1)
    A[np.arange(n - 1), np.arange(1, n)] = 0.5               # a path keeps it connected
    W = sp.csr_matrix(A + A.T)
    Wt, _ = NW.normalized_operators(W)
    K = (1 - PU.ALPHA) * np.linalg.inv(np.eye(n) - PU.ALPHA * Wt.toarray())
    ids = np.array([f"SYN:{i}" for i in range(n)])
    return W, Wt, K, ids


def _brute_delong(scores, y):
    """Independent loop implementation of DeLong's structural components."""
    S = np.atleast_2d(scores)
    pos, neg = np.where(y == 1)[0], np.where(y == 0)[0]
    k = S.shape[0]
    v10, v01 = np.zeros((k, len(pos))), np.zeros((k, len(neg)))
    for r in range(k):
        for i, pi in enumerate(pos):
            for j, nj in enumerate(neg):
                psi = 1.0 if S[r, pi] > S[r, nj] else (0.5 if S[r, pi] == S[r, nj] else 0.0)
                v10[r, i] += psi / len(neg)
                v01[r, j] += psi / len(pos)
    auc = v10.mean(axis=1)
    cov = np.zeros((k, k))
    for a in range(k):
        for b in range(k):
            s10 = ((v10[a] - auc[a]) * (v10[b] - auc[b])).sum() / (len(pos) - 1)
            s01 = ((v01[a] - auc[a]) * (v01[b] - auc[b])).sum() / (len(neg) - 1)
            cov[a, b] = s10 / len(pos) + s01 / len(neg)
    return auc, cov


# ====================================================================================================== statistics
def test_auroc_matches_sklearn_with_ties(synthetic_scores):
    a, b, y = synthetic_scores
    assert PU.auroc(a, y) == pytest.approx(roc_auc_score(y, a), abs=1e-12)
    assert PU.auroc(b, y) == pytest.approx(roc_auc_score(y, b), abs=1e-12)


def test_delong_matches_brute_force(synthetic_scores):
    a, b, y = synthetic_scores
    auc, cov = PU.delong(np.vstack([a, b]), y)
    auc0, cov0 = _brute_delong(np.vstack([a, b]), y)
    assert np.allclose(auc, auc0, atol=1e-12) and np.allclose(cov, cov0, atol=1e-12)
    assert np.allclose(auc, [roc_auc_score(y, a), roc_auc_score(y, b)], atol=1e-12)
    assert np.all(np.linalg.eigvalsh(cov) > -1e-15)           # a covariance matrix


def test_delong_paired_difference_and_interval(synthetic_scores):
    a, b, y = synthetic_scores
    d = PU.delong_paired(a, b, y)
    _, cov = _brute_delong(np.vstack([a, b]), y)
    se = np.sqrt(cov[0, 0] + cov[1, 1] - 2 * cov[0, 1])
    assert d["difference"] == pytest.approx(roc_auc_score(y, a) - roc_auc_score(y, b), abs=1e-12)
    assert d["ci95"][1] - d["ci95"][0] == pytest.approx(2 * 1.959963984540054 * se, rel=1e-9)
    assert d["p_two_sided"] == pytest.approx(2 * d["p_one_sided_a_above_b"] if d["difference"] > 0
                                             else 2 * (1 - d["p_one_sided_a_above_b"]), rel=1e-9)
    same = PU.delong_paired(a, a, y)                          # identical scores: zero variance, no p-value
    assert same["difference"] == 0 and same["p_two_sided"] is None


def test_delong_interval_is_truncated_to_unit_interval():
    y = np.array([0, 0, 0, 0, 1, 1, 1])                       # SYNTHETIC, perfectly separated
    a, lo, hi = PU.delong_ci(np.arange(7.0), y)
    assert a == 1.0 and 0.0 <= lo <= a <= hi <= 1.0


def test_permutation_p_matches_exact_enumeration():
    """SYNTHETIC 9 cases, 3 positives: all 84 label assignments are enumerated."""
    score = np.array([0.1, 0.4, 0.4, 0.7, 0.9, 1.3, 1.3, 2.0, 2.2])
    y = np.array([0, 0, 1, 0, 0, 1, 0, 0, 1])
    obs = PU.auroc(score, y)
    null = []
    for comb in itertools.combinations(range(9), 3):
        yy = np.zeros(9, int)
        yy[list(comb)] = 1
        null.append(PU.auroc(score, yy))
    exact = np.mean(np.array(null) >= obs - 1e-12)
    res = PU.perm_p_auroc(score, y, B=200_000, seed=SEED)
    assert res["auroc"] == pytest.approx(obs, abs=1e-12)
    assert res["p_one_sided"] == pytest.approx(exact, abs=0.005)
    assert 0 < res["p_one_sided"] <= 1


def test_permutation_p_is_reproducible_and_never_zero():
    y = np.r_[np.zeros(30, int), np.ones(10, int)]            # SYNTHETIC, perfectly separated
    s = np.arange(40.0)
    r1, r2 = PU.perm_p_auroc(s, y, B=2000), PU.perm_p_auroc(s, y, B=2000)
    assert r1 == r2 and r1["p_one_sided"] == pytest.approx(1 / 2001)


def test_outcome_rule():
    assert m15.MIN_EVENTS == 10
    assert m15.decide(9, 150, 0.9, 0.001)[0] == "not assessable"
    assert m15.decide(20, 9, 0.9, 0.001)[0] == "not assessable"
    assert m15.decide(10, 10, 0.7, 0.01) == ("supported", None)
    assert m15.decide(18, 189, 0.7, 0.05)[0] == "not supported"          # p must be below 0.05
    assert m15.decide(18, 189, 0.4, 0.01)[0] == "not supported"          # direction must be AUROC > 0.5
    assert m15.decide(18, 189, None, None)[0] == "not assessable"


# ============================================================================================ positive-unlabelled
def test_elkan_noto_identity_is_exact():
    """If g(x) = c * pi(x) exactly, the correction returns P(y = 1 | x, s = 0) = (1 - c) pi / (1 - c pi)."""
    c, pi = 0.6, np.linspace(0.01, 0.99, 50)                  # SYNTHETIC
    g = c * pi
    p = (1 - c) / c * g / (1 - g)
    assert np.allclose(p, (1 - c) * pi / (1 - c * pi), atol=1e-12)
    assert np.all(p <= 1 + 1e-12)


def test_elkan_noto_recovers_label_frequency_on_synthetic_data():
    """SYNTHETIC separable classes, labels selected completely at random with c = 0.5."""
    rng = np.random.default_rng(3)
    n, c = 6000, 0.5
    y = (rng.random(n) < 0.4).astype(int)
    x = rng.normal(size=(n, 2)) + 6.0 * y[:, None]            # well separated
    s = (y * (rng.random(n) < c)).astype(int)
    static = pd.DataFrame(x, columns=["a", "b"], index=[f"SYN:{i}" for i in range(n)])
    g = PU.oof_scores(static, ["a", "b"], s, None, n_repeats=1).mean(axis=0)
    en = PU.elkan_noto(g, s)
    true_share = y[s == 0].mean()
    assert en["c"] == pytest.approx(c, abs=0.05)
    assert en["share_positive_among_unlabelled"] == pytest.approx(true_share, abs=0.05)
    assert np.all((en["p"] >= 0) & (en["p"] <= 1))
    b = PU.elkan_noto_bootstrap(g, s, B=200)
    assert b["c_ci95"][0] <= en["c"] <= b["c_ci95"][1]


def test_out_of_fold_scores_have_no_optimistic_bias_on_noise():
    """SYNTHETIC noise features: out-of-fold scores must not separate the labels."""
    rng = np.random.default_rng(5)
    n = 400
    s = (rng.random(n) < 0.5).astype(int)
    static = pd.DataFrame(rng.normal(size=(n, 8)), columns=list("abcdefgh"), index=[f"SYN:{i}" for i in range(n)])
    oof = PU.oof_scores(static, list("abcdefgh"), s, None, n_repeats=4)
    assert oof.shape == (4, n) and not np.isnan(oof).any()
    assert 0.40 < roc_auc_score(s, oof.mean(axis=0)) < 0.60
    assert np.array_equal(oof, PU.oof_scores(static, list("abcdefgh"), s, None, n_repeats=4))     # deterministic


def test_imputation_and_scaling_come_from_training_rows_only():
    rng = np.random.default_rng(9)                            # SYNTHETIC
    X = rng.normal(size=(60, 3))
    X[::7, 1] = np.nan
    s = (rng.random(60) < 0.5).astype(int)
    fit = PU.fit_logistic(X, s)
    assert np.allclose(fit["med"], np.nanmedian(X, axis=0))
    row_nan = np.array([[0.3, np.nan, -1.0]])
    row_med = np.array([[0.3, fit["med"][1], -1.0]])
    assert PU.predict(fit, row_nan) == pytest.approx(PU.predict(fit, row_med), abs=1e-15)
    X2 = np.vstack([X, [[1e6, 1e6, 1e6]]])                    # an extra test row must not change the fit
    assert np.allclose(PU.predict(fit, X2)[:60], PU.predict(fit, X))


# ================================================================================================ network features
def test_kernel_columns_match_dense_inverse(synthetic_graph):
    W, Wt, K, ids = synthetic_graph
    cols = np.array([0, 5, 17, 39])
    assert np.allclose(PU.kernel_columns(Wt, cols, batch=3), K[:, cols], atol=1e-8)
    assert np.allclose(K, K.T, atol=1e-12) and (K > 0).all()


def test_fold_restricted_feature_matches_brute_force_diffusion(synthetic_graph):
    """Feature of gene i = log10 of the unit-mass diffusion score at i from training positives other than i."""
    W, Wt, K, ids = synthetic_graph
    amc = ids[:25]                                            # SYNTHETIC 'AMC' genes; node 24 is treated as absent
    rows, cols = amc[:24], amc[[1, 3, 4, 8, 12, 20]]
    pos = {g: k for k, g in enumerate(ids)}
    K_AP = K[[pos[g] for g in rows]][:, [pos[g] for g in cols]]
    train = np.ones(25, bool)
    train[[3, 8, 10, 11]] = False                             # two positives and two others are held out
    f = PU.rwr_int_feature(K_AP, rows, cols, amc, train)
    assert np.isnan(f[24]) and not np.isnan(f[:24]).any()
    for i in range(24):
        seeds = [pos[g] for g in cols if train[np.where(amc == g)[0][0]] and g != amc[i]]
        brute = DF.rwr_sym(Wt, DF.seed_matrix(len(ids), [np.array(seeds)]), PU.ALPHA)[i, 0]
        assert f[i] == pytest.approx(np.log10(brute), abs=1e-7)


def test_no_label_leakage_in_network_feature(synthetic_graph):
    W, Wt, K, ids = synthetic_graph
    amc = ids[:20]
    cols = amc[[0, 2, 5, 9, 13]]
    pos = {g: k for k, g in enumerate(ids)}
    K_AP = K[[pos[g] for g in amc]][:, [pos[g] for g in cols]]
    train = np.ones(20, bool)
    train[[2, 7]] = False
    f = PU.rwr_int_feature(K_AP, amc, cols, amc, train)
    # (a) a gene's own label does not enter its own feature: drop gene 5 from the positives
    keep = cols != amc[5]
    f2 = PU.rwr_int_feature(K_AP[:, keep], amc, cols[keep], amc, train)
    assert f2[5] == pytest.approx(f[5], abs=1e-12)
    # (b) held-out genes never seed: corrupting the kernel column of held-out positive 2 changes nothing
    Kc = K_AP.copy()
    Kc[:, 1] = 123.0
    assert np.allclose(PU.rwr_int_feature(Kc, amc, cols, amc, train), f, atol=1e-12)
    # (c) with gene 5 held out its feature uses all remaining training positives
    train2 = train.copy()
    train2[5] = False
    f3 = PU.rwr_int_feature(K_AP, amc, cols, amc, train2)
    assert f3[5] == pytest.approx(f[5], abs=1e-12)


def test_edge_builder_and_alias_map_on_synthetic_files(tmp_path, synthetic_hgnc):
    """SYNTHETIC STRING-layout files (v11 alias layout: comment header, aliases recognised by value)."""
    al = tmp_path / "aliases.txt.gz"
    with gzip.open(al, "wt") as fh:
        fh.write("## string_protein_id ## alias ## source ##\n"
                 "9606.P1\tHGNC:1\tEnsembl_HGNC_HGNC_ID\n9606.P1\tENSG2\tEnsembl_gene\n"
                 "9606.P2\tENSG2\tEnsembl_gene\n9606.P3\tENSG5\tEnsembl_gene\n9606.P4\tHGNC:999999\tEnsembl_HGNC_HGNC_ID\n"
                 "9606.P5\tHGNC:5\tEnsembl_HGNC_HGNC_ID\n")
    p2g = PU.protein_to_hgnc_by_value(synthetic_hgnc, al)
    assert p2g.to_dict() == {"9606.P1": "HGNC:1", "9606.P2": "HGNC:2", "9606.P3": "HGNC:5", "9606.P5": "HGNC:5"}
    lk = tmp_path / "links.txt.gz"
    hdr = "protein1 protein2 neighborhood fusion cooccurence coexpression experimental database textmining combined_score\n"
    rows = ["9606.P1 9606.P2 0 0 0 0 900 0 0 900", "9606.P2 9606.P1 0 0 0 0 900 0 0 900",
            "9606.P1 9606.P3 0 0 0 0 0 0 999 999", "9606.P3 9606.P1 0 0 0 0 0 0 999 999",       # text mining only
            "9606.P2 9606.P3 0 0 0 600 0 0 0 600", "9606.P3 9606.P2 0 0 0 600 0 0 0 600",
            "9606.P2 9606.P5 0 0 0 0 800 0 0 800", "9606.P5 9606.P2 0 0 0 0 800 0 0 800",       # P3 and P5 are one gene
            "9606.P3 9606.P5 0 0 0 0 950 0 0 950", "9606.P5 9606.P3 0 0 0 0 950 0 0 950",       # self edge of that gene
            "9606.P1 9606.P4 0 0 0 0 950 0 0 950", "9606.P4 9606.P1 0 0 0 0 950 0 0 950"]       # unmapped protein
    with gzip.open(lk, "wt") as fh:
        fh.write(hdr + "\n".join(rows) + "\n")
    e, meta = PU.edges_from_links(p2g, lk, 0.40)
    s = lambda v: (v / 1000 - NW.P0) / (1 - NW.P0)
    assert e[["g1", "g2"]].to_numpy().tolist() == [["HGNC:1", "HGNC:2"], ["HGNC:2", "HGNC:5"]]
    assert np.allclose(e["score"], [s(900), s(800)])
    assert meta["string_rows"] == 12 and meta["string_protein_pairs"] == 6


def test_build_report_edge_builder_reproduces_m1_network():
    rep = json.loads((PROCESSED / "m15_build_report.json").read_text())
    assert rep["edge_builder_reproduces_m1_v12_edges"] is True
    assert rep["v12_alias_map_by_value_equals_m1_map"] is True
    assert rep["string110"]["threshold"] == 0.40


def test_string110_network_invariants():
    W = sp.load_npz(PROCESSED / "m15_interactome_W_string110.npz").tocsr()
    nodes = pd.read_parquet(PROCESSED / "m15_interactome_nodes_string110.parquet")
    assert W.shape == (len(nodes), len(nodes)) and nodes["hgnc_id"].is_unique
    assert abs(W - W.T).max() == 0 and W.data.min() > 0 and W.diagonal().sum() == 0
    assert connected_components(W, directed=False)[0] == 1
    assert np.allclose(nodes["strength"], np.asarray(W.sum(axis=1)).ravel())
    _, L = NW.normalized_operators(W)
    x = np.random.default_rng(SEED).normal(size=(W.shape[0], 5))
    assert np.all(np.einsum("ij,ij->j", x, L @ x) >= -1e-9)   # Laplacian quadratic form is non-negative


@pytest.mark.parametrize("tag", ["string110", "string120"])
def test_saved_kernel_block_is_symmetric_and_positive(tag):
    blk = m15.load_block(tag)
    rows, cols = list(blk["rows"]), list(blk["cols"])
    assert set(cols) <= set(rows) and blk["K_AP"].shape == (len(rows), len(cols))
    sub = blk["K_AP"][[rows.index(c) for c in cols]]
    assert np.allclose(sub, sub.T, rtol=0, atol=1e-9) and blk["K_AP"].min() > 0
    harm = pd.read_parquet(PROCESSED / "harmonized_gene_sets.parquet")
    assert set(cols) <= set(harm.loc[harm["partition"] == "amc_sc_intersection", "hgnc_id"])
    assert set(rows) <= set(harm.loc[harm["in_A"], "hgnc_id"])
    nt = blk["nodes"].set_index("hgnc_id")
    assert np.allclose(nt.loc[rows, "k_int_all"], blk["K_AP"].mean(axis=1), rtol=1e-9)


def test_saved_kernel_matches_fresh_solve_for_a_few_seeds():
    blk = m15.load_block("string110")
    nodes = pd.read_parquet(PROCESSED / "m15_interactome_nodes_string110.parquet")
    Wt, _ = NW.normalized_operators(sp.load_npz(PROCESSED / "m15_interactome_W_string110.npz").tocsr())
    pos = pd.Series(np.arange(len(nodes)), index=nodes["hgnc_id"])
    pick = [0, len(blk["cols"]) // 2, len(blk["cols"]) - 1]
    K = PU.kernel_columns(Wt, pos[blk["cols"][pick]].to_numpy())
    assert np.allclose(K[pos[blk["rows"]].to_numpy()], blk["K_AP"][:, pick], rtol=0, atol=1e-10)
    assert (K.sum(axis=0) > 0).all()


# ======================================================================================================= HPO files
def test_read_g2p_both_layouts_and_closure_rule(tmp_path):
    """SYNTHETIC files in the 2022 and the current layout, and a SYNTHETIC ontology."""
    obo = tmp_path / "hp.obo"
    obo.write_text("format-version: 1.2\ndata-version: hp/releases/SYNTHETIC\n\n"
                   "[Term]\nid: HP:0000001\nname: All\n\n"
                   "[Term]\nid: HP:0002650\nname: Scoliosis\nalt_id: HP:9999999\nis_a: HP:0000001 ! All\n\n"
                   "[Term]\nid: HP:0002751\nname: Kyphoscoliosis\nis_a: HP:0002650 ! Scoliosis\n\n"
                   "[Term]\nid: HP:0001371\nname: Flexion contracture\nis_a: HP:0000001 ! All\n\n"
                   "[Term]\nid: HP:0000002\nname: old\nalt_id: HP:8888888\nis_obsolete: true\n\n"
                   "[Typedef]\nid: part_of\n")
    old = tmp_path / "old.txt"
    old.write_text("#Format: entrez-gene-id<tab>entrez-gene-symbol<tab>HPO-Term-ID<tab>HPO-Term-Name<tab>Frequency-Raw<tab>"
                   "Frequency-HPO<tab>Additional Info from G-D source<tab>G-D source<tab>disease-ID for link\n"
                   "1\tAAA\tHP:0002751\tKyphoscoliosis\t-\t\t-\tmim2gene\tOMIM:1\n"
                   "2\tBBB\tHP:0001371\tFlexion contracture\t-\t\t-\tmim2gene\tOMIM:2\n"
                   "3\tCCC\tHP:9999999\tScoliosis\t-\tHP:0040285\t-\tmim2gene\tOMIM:3\n")
    new = tmp_path / "new.txt"
    new.write_text("ncbi_gene_id\tgene_symbol\thpo_id\thpo_name\tfrequency\tdisease_id\n"
                   "1\tAAA\tHP:0001371\tFlexion contracture\t-\tOMIM:1\n"
                   "2\tBBB\tHP:9999999\tScoliosis\t3/7\tOMIM:2\n"
                   "3\tCCC\tHP:0002650\tScoliosis\t0/12\tOMIM:3\n"
                   "4\tDDD\tHP:0002650\tScoliosis\tHP:0040285\tOMIM:4\n"
                   "4\tDDD\tHP:0002751\tKyphoscoliosis\tHP:0040283\tOMIM:5\n")
    parents, alt = CV.parse_hp_obo(obo), HH.parse_alt_ids(obo)
    assert alt == {"HP:9999999": "HP:0002650"} and HH.obo_data_version(obo) == "hp/releases/SYNTHETIC"
    closure = HH.scoliosis_closure([parents])
    assert closure == {"HP:0002650", "HP:0002751"}
    a, b = HH.read_g2p(old), HH.read_g2p(new)
    ra, rb = HH.retained(a, alt), HH.retained(b, alt)
    assert ra.attrs["n_dropped_absent"] == 1 and rb.attrs["n_dropped_absent"] == 2
    sa, sb = HH.gene_status(ra, closure), HH.gene_status(rb, closure)
    assert sa["scoliosis"].to_dict() == {"1": True, "2": False}             # gene 3: absent-frequency row dropped
    assert sb["scoliosis"].to_dict() == {"1": False, "2": True, "4": True}  # alt_id mapped; 0/12 and HP:0040285 dropped
    prof = HH.profile_features(ra, parents, closure)
    assert prof.loc["2", "h_log_nterms"] == pytest.approx(np.log10(2)) and "1" not in prof.index


def test_closure_is_the_m3_rule_on_real_ontologies():
    p = HH.paths()
    pb, pe = CV.parse_hp_obo(p["baseline_obo"]), CV.parse_hp_obo(p["endpoint_obo"])
    c = HH.scoliosis_closure([pb, pe])
    assert c == CV.descendants(pb, CV.SCOLIOSIS_ROOTS) | CV.descendants(pe, CV.SCOLIOSIS_ROOTS)
    assert "HP:0002650" in c and CV.SCOLIOSIS_ROOTS == ("HP:0002650",)
    assert HH.obo_data_version(p["baseline_obo"]).endswith("2022-02-14")
    assert HH.obo_data_version(p["endpoint_obo"]).endswith("2026-09-01")


def test_annotation_status_matches_independent_scan_of_raw_files():
    """Brute force: plain-text scan of both release files for every AMC gene."""
    p = HH.paths()
    closure = HH.scoliosis_closure([CV.parse_hp_obo(p["baseline_obo"]), CV.parse_hp_obo(p["endpoint_obo"])])
    stat = pd.read_csv(OUT / "hpo_release_annotation_status.csv", dtype={"entrez_id": str})
    amc = stat[stat["partition"].isin(["amc_only", "amc_sc_intersection"])]
    want = set(amc["entrez_id"])
    found = {"baseline": set(), "endpoint": set()}
    seen = {"baseline": set(), "endpoint": set()}
    for rel, key in (("baseline", "baseline_g2p"), ("endpoint", "endpoint_g2p")):
        alt = HH.parse_alt_ids(p[f"{rel}_obo"])
        with open(p[key], encoding="utf-8") as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if line.startswith("#") or f[0] not in want:
                    continue
                seen[rel].add(f[0])
                freqs = [f[4], f[5]] if rel == "baseline" else [f[4]]
                absent = any(x.strip() == "HP:0040285" or (x.strip().split("/")[0].strip("0") == "" and "/" in x) for x in freqs)
                if alt.get(f[2], f[2]) in closure and not absent:
                    found[rel].add(f[0])
    for rel in ("baseline", "endpoint"):
        assert set(amc.loc[amc[f"scoliosis_{rel}"] == 1, "entrez_id"]) == found[rel]
        assert set(amc.loc[amc[f"in_{rel}_file"] == 1, "entrez_id"]) == seen[rel]
    assert ((amc["gained_after_baseline"] == 1) == ((amc["scoliosis_baseline"] == 0) & (amc["scoliosis_endpoint"] == 1))).all()


# ============================================================================================== publication counts
def test_pick_bracket_on_synthetic_dates():
    d = {10: date(2021, 4, 1), 20: None, 30: date(2021, 4, 13), 40: date(2021, 4, 14), 50: date(2021, 4, 12)}   # SYNTHETIC
    assert PD.pick_bracket(d, date(2021, 4, 13)) == (30, 40)
    with pytest.raises(ValueError):
        PD.pick_bracket({1: date(2021, 5, 1)}, date(2021, 4, 13))
    with pytest.raises(ValueError):
        PD.pick_bracket({1: date(2021, 1, 1)}, date(2021, 4, 13))


def test_pmid_cutoff_is_reproduced_from_cached_records():
    cal = json.loads((PROCESSED / "m15_pmid_cutoff.json").read_text())
    assert PD.calibrate(download=False) == cal
    assert cal["cutoff_date"] == "2021-04-13" and cal["coarse_monotone"] is True
    fine = list(range(cal["coarse_bracket"][0], cal["coarse_bracket"][1] + 1, cal["fine_step"]))
    dates = PD.esummary(fine, "m15_esummary_fine.json", download=False)
    assert dates[cal["pmid_cutoff"]] <= PD.CUTOFF_DATE < dates[cal["next_fine_grid_pmid_after_cutoff"]]
    assert all(d <= PD.CUTOFF_DATE for p, d in dates.items() if d is not None and p <= cal["pmid_cutoff"])


def test_publication_counts_at_cutoff_match_independent_scan():
    cal = json.loads((PROCESSED / "m15_pmid_cutoff.json").read_text())
    pc = pd.read_parquet(PROCESSED / "m15_pubmed_counts_cutoff.parquet").set_index("entrez_id")
    cov = pd.read_parquet(PROCESSED / "gene_covariates.parquet")
    genes = cov.loc[cov["in_A"], "entrez_id"].astype(str)
    cut = genes.map(pc["pubmed_count_cut"]).fillna(0).to_numpy()
    assert (cut <= cov.loc[cov["in_A"], "pubmed_count"].to_numpy()).all()     # a subset of today's papers
    pick = {"4621", "2201", "1146"}                          # MYH3, FBN2, CHRNG (NCBI Gene IDs)
    papers, per_paper = {g: set() for g in pick}, {}
    with gzip.open(EXTERNAL / "ncbi" / "gene2pubmed.gz", "rt") as fh:
        next(fh)
        for line in fh:
            if not line.startswith("9606\t"):
                continue
            _, gid, pmid = line.rstrip("\n").split("\t")
            pm = int(pmid)
            if pm > cal["pmid_cutoff"]:
                continue
            per_paper.setdefault(pm, set()).add(gid)
            if gid in pick:
                papers[gid].add(pm)
    for gid in pick:
        assert pc.loc[gid, "pubmed_count_cut_raw"] == len(papers[gid])
        assert pc.loc[gid, "pubmed_count_cut"] == sum(len(per_paper[pm]) <= 100 for pm in papers[gid])


# ========================================================================================== features and date rule
def test_no_forbidden_features_anywhere():
    cols = set(m15.P_COLS) | set(m15.E_EXTRA) | set(m15.H_EXTRA) | set(m15.B_COLS)
    assert not [c for c in cols if "chondro" in c or "osteo" in c]             # project rule R2
    assert not [c for c in cols if "scol" in c.lower()]                         # nothing named after the outcome
    assert not set(m15.H_EXTRA) & set(m15.P_COLS) and not set(m15.E_EXTRA) & set(m15.P_COLS)
    db = pd.read_csv(OUT / "feature_date_basis.csv")
    p = db[db["model"] == "P"]
    assert list(p["feature"]) == m15.P_COLS and p["dated_on_or_before_cutoff"].all()
    assert not db.loc[db["model"] != "P", "dated_on_or_before_cutoff"].any()


def test_static_features_schema_and_missingness():
    t = m15.load_tables()
    f = m15.static_features(t, "string110")
    assert len(f) == 441 and f.index.is_unique and int(f["s"].sum()) == 229
    X = PU.assemble(f, m15.P_COLS, m15.load_block("string110"), np.ones(441, bool))
    j = {c: k for k, c in enumerate(m15.P_COLS)}
    absent = X[:, j["net_absent"]] == 1
    for c in ("net_rwr_int", "net_rwr_sonly", "net_log_strength"):
        assert np.array_equal(np.isnan(X[:, j[c]]), absent)
    assert np.isfinite(X[~np.isnan(X)]).all()
    assert set(np.unique(X[:, j["hpm_no_row"]])) <= {0.0, 1.0}
    assert (X[X[:, j["hpm_no_row"]] == 1, j["hpm_n_fetal"]] == 0).all()
    assert np.allclose(f["log_pub_cut"], np.log10(1 + f.index.map(
        dict(zip(t["cov"]["hgnc_id"], t["cov"]["entrez_id"].astype(str).map(t["pc"]).fillna(0)))).to_numpy(float)))


def test_hpo_profile_features_exclude_scoliosis_terms():
    """Model H features are built from non-scoliosis terms: recount h_log_nterms for every AMC gene."""
    p = HH.paths()
    pb = CV.parse_hp_obo(p["baseline_obo"])
    closure = HH.scoliosis_closure([pb, CV.parse_hp_obo(p["endpoint_obo"])])
    alt = HH.parse_alt_ids(p["baseline_obo"])
    terms = {}
    with open(p["baseline_g2p"], encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t")
            t = alt.get(f[2], f[2])
            if t not in closure:
                terms.setdefault(f[0], set()).add(t)
    prof = pd.read_parquet(PROCESSED / "m15_hpo_baseline_profile.parquet").set_index("entrez_id")
    cov = pd.read_parquet(PROCESSED / "gene_covariates.parquet")
    for e in cov.loc[cov["in_A"], "entrez_id"].astype(str):
        if e in terms:
            assert prof.loc[e, "h_log_nterms"] == pytest.approx(np.log10(1 + len(terms[e])))
        else:
            assert e not in prof.index


def test_genomewide_cao_scores_equal_m8_scores():
    gw = pd.read_parquet(PROCESSED / "m15_genomewide_features.parquet").set_index("hgnc_id")
    m8 = pd.read_csv(RESULTS / "m8" / "gene_specificity_scores.csv").set_index("hgnc_id")
    both = m8.index[m8.index.isin(gw.index) & m8["cao_z_skeletal_myocyte"].notna()]
    assert len(both) > 400
    for a, b in (("cao_z_myocyte", "cao_z_skeletal_myocyte"), ("cao_z_tenocyte", "cao_z_tenocyte_fibroblast"),
                 ("cao_z_schwann", "cao_z_schwann_cell")):
        x, y = gw.loc[both, a].to_numpy(float), m8.loc[both, b].to_numpy(float)
        ok = ~np.isnan(x)
        assert ok.sum() > 400 and np.allclose(x[ok], y[ok], atol=1e-9)


# ================================================================================================= result files
EXPECTED = ["m15_primary_test.json", "m15_summary.json", "predicted_scoliosis_genes.csv", "model_comparison.csv",
            "pu_summary.json", "pu_probability_vs_observed.csv", "hpo_release_annotation_status.csv",
            "hpo_release_counts_by_partition.csv", "feature_date_basis.csv", "model_P_coefficients.csv",
            "feature_contrasts_intersection_vs_amc_only.csv", "single_feature_auroc_exploratory.csv",
            "score_association_firth.json", "followup_rank_agreement.json", "exploratory_background_gene_scores.csv",
            "pmid_cutoff_calibration.json"]


def test_result_files_present_and_no_others():
    assert sorted(p.name for p in OUT.iterdir()) == sorted(EXPECTED)


def test_primary_test_record_schema_and_consistency():
    r = json.loads((OUT / "m15_primary_test.json").read_text())
    for k in ("step", "question", "primary_test", "design_logged_utc", "n_total", "n_by_group", "effect_name", "effect",
              "ci95", "p_value", "outcome", "reason_if_not_assessable", "covariate_adjusted", "caveats",
              "previously_seen_in_project", "seen_note"):
        assert k in r
    assert r["step"] == "M15" and r["previously_seen_in_project"] is True and len(r["seen_note"]) > 100
    assert r["outcome"] in ("supported", "not supported", "not assessable")
    assert r["n_total"] == sum(r["n_by_group"].values())
    verdict, reason = m15.decide(r["n_by_group"]["annotated_later"], r["n_by_group"]["not_annotated_by_2026"],
                                 r["effect"], r["p_value"])
    assert (r["outcome"], r["reason_if_not_assessable"]) == (verdict, reason)
    if r["outcome"] == "not assessable":
        assert r["p_value"] is None and r["effect"] is None
    else:
        assert 0 < r["p_value"] <= 1 and r["ci95"][0] <= r["effect"] <= r["ci95"][1]
        assert r["comparison_with_publication_count"]["test"].startswith("paired DeLong")
    assert r["design_logged_utc"] == m15.DESIGN_UTC
    log = (ROOT / "CHANGELOG_m15.md").read_text()
    assert f"Design logged (UTC): {m15.DESIGN_UTC}" in log and "not an unseen test" in log.lower()


def test_primary_effect_is_recomputed_from_the_gene_table():
    r = json.loads((OUT / "m15_primary_test.json").read_text())
    g = pd.read_csv(OUT / "predicted_scoliosis_genes.csv")
    risk = g[g["scoliosis_annotated_baseline_2022"] == 0]
    y = risk["annotated_later_flag"].to_numpy()
    assert len(risk) == r["n_total"] and int(y.sum()) == r["n_by_group"]["annotated_later"]
    if r["outcome"] != "not assessable":
        a, lo, hi = PU.delong_ci(risk["score_g_out_of_fold"].to_numpy(), y)
        assert a == pytest.approx(r["effect"], abs=1e-6)
        assert [lo, hi] == pytest.approx(r["ci95"], abs=1e-6)
        assert roc_auc_score(y, risk["score_g_out_of_fold"]) == pytest.approx(r["effect"], abs=1e-6)
        c = r["comparison_with_publication_count"]
        assert roc_auc_score(y, risk["log_pub_cut"]) == pytest.approx(c["auroc_publication_count"], abs=1e-6)
        assert c["difference_model_minus_publication_count"] == pytest.approx(r["effect"] - c["auroc_publication_count"], abs=1e-9)


def test_ranked_gene_table_schema():
    g = pd.read_csv(OUT / "predicted_scoliosis_genes.csv")
    harm = pd.read_parquet(PROCESSED / "harmonized_gene_sets.parquet")
    assert set(g["hgnc_id"]) == set(harm.loc[harm["partition"] == "amc_only", "hgnc_id"]) and len(g) == 212
    assert list(g["rank"]) == list(range(1, 213))
    assert (np.diff(g["score_g_out_of_fold"]) <= 1e-12).all()
    assert g["pu_probability"].between(0, 1).all() and g["score_g_out_of_fold"].between(0, 1).all()
    assert (np.diff(g["pu_probability"]) <= 1e-9).all()                        # monotone in the score
    assert g["top_decile"].sum() == 22 and (g.loc[g["top_decile"] == 1, "rank"] <= 22).all()
    assert (g["annotated_later_flag"] == ((g["scoliosis_annotated_baseline_2022"] == 0) & (g["scoliosis_annotated_endpoint_2026"] == 1))).all()
    assert g.loc[g["scoliosis_annotated_baseline_2022"] == 1, "p_annotated_by_2026_given_score_posthoc"].isna().all()
    names = set(m15.P_COLS)
    for s in g["top_features"].dropna():
        assert {x.split(" (")[0] for x in s.split("; ")} <= names


def test_counts_agree_across_result_files():
    s = json.loads((OUT / "m15_summary.json").read_text())
    r = json.loads((OUT / "m15_primary_test.json").read_text())
    c = pd.read_csv(OUT / "hpo_release_counts_by_partition.csv").set_index("partition")
    a = s["amc_only"]
    assert a["n"] == 212 == c.loc["amc_only", "n"]
    assert a["at_risk"] == a["n"] - a["scoliosis_annotated_at_baseline"] == r["n_total"]
    assert a["annotated_later"] == c.loc["amc_only", "gained_after_baseline"] == r["n_by_group"]["annotated_later"]
    assert a["scoliosis_annotated_at_baseline"] == c.loc["amc_only", "scoliosis_baseline"]
    pu = json.loads((OUT / "pu_summary.json").read_text())
    assert pu["n_labelled"] == 229 and pu["n_unlabelled"] == 212
    assert 0 < pu["c_label_frequency"] < 1 and pu["c_ci95"][0] <= pu["c_label_frequency"] <= pu["c_ci95"][1]


def test_model_comparison_schema():
    m = pd.read_csv(OUT / "model_comparison.csv")
    assert (m["role"] == "primary (not an unseen test)").sum() <= 1
    ok = m["auroc"].notna()
    assert m.loc[ok, "auroc"].between(0, 1).all()
    assert (m.loc[ok, "auroc_ci_low"] <= m.loc[ok, "auroc"]).all() and (m.loc[ok, "auroc"] <= m.loc[ok, "auroc_ci_high"]).all()
    assert m.loc[ok, "p_perm_one_sided_uncorrected"].between(0, 1, inclusive="right").all()
    d = m["difference"].notna()
    assert np.allclose(m.loc[d, "difference"], m.loc[d, "auroc"] - m.loc[d, "auroc_comparator"], atol=1e-7)
    assert not m["model"].str.contains("chondro|osteo").any()


def test_background_list_is_outside_both_lists_and_unannotated():
    b = pd.read_csv(OUT / "exploratory_background_gene_scores.csv", dtype={"entrez_id": str})
    harm = pd.read_parquet(PROCESSED / "harmonized_gene_sets.parquet")
    st = pd.read_parquet(PROCESSED / "m15_hpo_gene_status.parquet")
    annotated = set(st.loc[st["scoliosis_endpoint"].eq(True), "entrez_id"])
    assert not set(b["hgnc_id"]) & set(harm["hgnc_id"]) and not set(b["entrez_id"]) & annotated
    assert list(b["rank"]) == list(range(1, len(b) + 1)) and b["score_g_model_B"].between(0, 1).all()
    assert (np.diff(b["score_g_model_B"]) <= 1e-12).all()


def test_rule6_contrast_table_has_naive_and_adjusted_columns():
    c = pd.read_csv(OUT / "feature_contrasts_intersection_vs_amc_only.csv")
    assert {"or_per_sd_naive", "p_naive_uncorrected", "or_per_sd_adjusted", "p_adjusted_uncorrected"} <= set(c.columns)
    assert set(c["feature"]) <= set(m15.P_COLS) - set(m15.COVARS)
    assert (c["or_naive_ci_low"] <= c["or_per_sd_naive"]).all() and (c["or_per_sd_naive"] <= c["or_naive_ci_high"]).all()


def test_new_raw_files_are_in_the_manifest_with_matching_hashes():
    man = json.loads((RAW / "MANIFEST.json").read_text())
    names = [v[1] for v in HH.FILES.values()] + ["string/9606.protein.links.detailed.v11.0.txt.gz",
                                                 "string/9606.protein.aliases.v11.0.txt.gz",
                                                 "eutils/m15_esummary_coarse.json", "eutils/m15_esummary_fine.json",
                                                 "eutils/m15_esummary_random_0.json", "eutils/m15_esummary_random_1.json"]
    for n in names:
        h = hashlib.sha256()
        with open(EXTERNAL / n, "rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 20), b""):
                h.update(chunk)
        assert man[n]["sha256"] == h.hexdigest() and man[n]["bytes"] == (EXTERNAL / n).stat().st_size


def test_run_is_byte_identical_on_a_second_run():
    def hashes():
        return {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(OUT.iterdir())}
    before = hashes()
    m15.run()
    assert hashes() == before
