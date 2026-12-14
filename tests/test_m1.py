"""M1 gate: network construction, Laplacian invariants, diffusion solvers, permutation nulls,
cross-validation hygiene, and output schemas. Empirical performance targets are NOT asserted
here; they are recorded as met/unmet in results/m1/m1_targets.json."""
import json

import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp
from scipy.linalg import expm
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import eigsh
from sklearn.metrics import roc_auc_score

from amc_sc import RESULTS
from amc_sc import cnv as CNV
from amc_sc import diffusion as DF
from amc_sc import network as NW
from amc_sc import validation as V

OUT = RESULTS / "m1"
PRIMARY = "notm040_tissue"


# ------------------------------------------------------------------ fixtures
@pytest.fixture(scope="module")
def net():
    nodes, W = NW.load_network(PRIMARY)
    Wt, L = NW.normalized_operators(W)
    return {"nodes": nodes, "W": W, "Wt": Wt, "L": L, "d": np.asarray(W.sum(axis=1)).ravel()}


def synthetic_graph(n=60, p=0.15, seed=0):
    """SYNTHETIC weighted connected graph for exact dense comparisons."""
    rng = np.random.default_rng(seed)
    A = np.triu((rng.random((n, n)) < p) * rng.random((n, n)), 1)
    A[np.arange(n - 1), np.arange(1, n)] += 0.5            # path guarantees connectivity
    A = A + A.T
    return sp.csr_matrix(A)


def planted_graph(n=600, k=60, p_in=0.25, p_out=0.01, seed=1):
    """SYNTHETIC graph with one planted dense community (nodes 0..k-1)."""
    rng = np.random.default_rng(seed)
    P = np.full((n, n), p_out)
    P[:k, :k] = p_in
    A = np.triu(rng.random((n, n)) < P, 1).astype(float)
    A[np.arange(n - 1), np.arange(1, n)] = 1.0
    A = A + A.T
    return sp.csr_matrix(A)


# ------------------------------------------------------------------ network
def test_no_textmining_score_formula():
    row = pd.DataFrame([{"neighborhood": 0, "fusion": 0, "cooccurence": 0, "coexpression": 500,
                         "experimental": 800, "database": 0, "textmining": 999}])
    a, b = (0.5 - NW.P0) / (1 - NW.P0), (0.8 - NW.P0) / (1 - NW.P0)
    assert NW.no_textmining_score(row)[0] == pytest.approx(1 - (1 - a) * (1 - b))
    tm_only = row.assign(coexpression=0, experimental=0)
    assert NW.no_textmining_score(tm_only)[0] == 0.0       # text mining alone contributes nothing
    below_prior = row.assign(coexpression=30, experimental=20)
    assert NW.no_textmining_score(below_prior)[0] == 0.0   # channels below the prior are clipped


def test_network_is_simple_weighted_connected(net):
    W = net["W"]
    assert abs(W - W.T).max() == 0
    assert W.diagonal().max() == 0
    assert W.data.min() > 0
    assert net["d"].min() > 0
    assert connected_components(W, directed=False)[0] == 1
    assert net["nodes"]["hgnc_id"].is_unique and len(net["nodes"]) == W.shape[0]


def test_tissue_weights_bounded_by_string_scores(net):
    # w = s * (lambda + (1 - lambda) * sqrt(e_i e_j)) with s <= 1 and e in [0, 1]
    assert net["W"].data.max() <= 1.0 + 1e-12
    edges = pd.read_parquet(NW.PROCESSED / "string_notm_edges_040.parquet")
    assert edges["score"].min() >= 0.40 and edges["score"].max() <= 1.0
    assert net["W"].data.min() >= NW.LAMBDA_BASE * 0.40 - 1e-12


# ------------------------------------------------------------------ Laplacian
def test_laplacian_symmetric_and_null_vector(net):
    L, d = net["L"], net["d"]
    assert abs(L - L.T).max() < 1e-12
    v = np.sqrt(d) / np.linalg.norm(np.sqrt(d))
    assert np.abs(L @ v).max() < 1e-12                     # eigenvalue 0 with eigenvector D^1/2 1


def test_laplacian_positive_semidefinite(net):
    L, W, d = net["L"], net["W"], net["d"]
    # top eigenvalue of W~ is 1, so the smallest eigenvalue of L = I - W~ is 0 (within 1e-12)
    top = eigsh(net["Wt"], k=1, which="LA", return_eigenvectors=False, tol=1e-13)[0]
    assert abs(1.0 - top) < 1e-12
    low = eigsh(net["Wt"], k=1, which="SA", return_eigenvectors=False, tol=1e-10)[0]
    assert low >= -1.0 - 1e-10                             # spectrum of L lies in [0, 2]
    # quadratic-form identity: x'Lx = 1/2 sum_ij w_ij (x_i/sqrt(d_i) - x_j/sqrt(d_j))^2 >= 0
    rng = np.random.default_rng(42)
    coo = W.tocoo()
    for _ in range(5):
        x = rng.normal(size=W.shape[0])
        q = x @ (L @ x)
        y = x / np.sqrt(d)
        ident = 0.5 * np.sum(coo.data * (y[coo.row] - y[coo.col]) ** 2)
        assert q == pytest.approx(ident, rel=1e-9) and q >= 0


def test_laplacian_spectrum_exact_on_small_graph():
    W = synthetic_graph()
    Wt, L = NW.normalized_operators(W)
    ev = np.linalg.eigvalsh(L.toarray())
    assert abs(ev[0]) < 1e-12 and ev[1] > 1e-6 and ev[-1] <= 2 + 1e-12


def test_isolated_node_rejected():
    W = sp.csr_matrix(np.array([[0, 1, 0], [1, 0, 0], [0, 0, 0.0]]))
    with pytest.raises(ValueError):
        NW.normalized_operators(W)


# ------------------------------------------------------------------ solvers
def test_cg_and_rwr_match_dense_inverse():
    W = synthetic_graph()
    Wt, L = NW.normalized_operators(W)
    n = W.shape[0]
    rng = np.random.default_rng(3)
    F0 = rng.random((n, 4))
    for alpha in (0.3, 0.7, 0.9):
        dense = (1 - alpha) * np.linalg.solve(np.eye(n) - alpha * Wt.toarray(), F0)
        info = {}
        got = DF.rwr_sym(Wt, F0, alpha, info=info)
        assert np.abs(got - dense).max() < 1e-9
        assert info["max_rel_residual"] < DF.CG_TOL
    with pytest.raises(ValueError):
        DF.rwr_sym(Wt, F0, 1.0)


def test_heat_kernel_matches_dense_expm_and_semigroup():
    W = synthetic_graph()
    Wt, L = NW.normalized_operators(W)
    F0 = DF.seed_matrix(W.shape[0], [np.array([0, 5, 9])])
    for t in (0.1, 1.0, 2.0):
        assert np.abs(DF.heat_kernel(L, F0, t) - expm(-t * L.toarray()) @ F0).max() < 1e-10
    twice = DF.heat_kernel(L, DF.heat_kernel(L, F0, 0.5), 0.5)
    assert np.abs(twice - DF.heat_kernel(L, F0, 1.0)).max() < 1e-10


def test_cg_converges_on_real_network(net):
    pos = np.where(net["nodes"]["partition"] == "amc_sc_intersection")[0]
    F0 = DF.seed_matrix(len(net["d"]), [pos])
    for alpha in (0.7, 0.9):
        info = {}
        f = DF.rwr_sym(net["Wt"], F0, alpha, info=info)
        assert info["max_rel_residual"] < DF.CG_TOL
        resid = (f - alpha * (net["Wt"] @ f)) - (1 - alpha) * F0
        assert np.abs(resid).max() < 1e-11
        tight = DF.rwr_sym(net["Wt"], F0, alpha, tol=1e-13)
        assert np.abs(f - tight).max() < 1e-10             # solution is stable under tighter tolerance


# ------------------------------------------------------------------ conservation laws
def test_probability_conservation_stochastic_rwr(net):
    pos = np.where(net["nodes"]["partition"] == "amc_sc_intersection")[0]
    F0 = DF.seed_matrix(len(net["d"]), [pos, pos[:10]])
    for alpha in (0.3, 0.7, 0.9):
        p = DF.rwr_stochastic(net["W"], F0, alpha)
        assert np.allclose(p.sum(axis=0), F0.sum(axis=0), atol=1e-9)
        assert p.min() >= -1e-12


def test_heat_kernel_conserves_degree_weighted_mass(net):
    d = net["d"]
    pos = np.where(net["nodes"]["partition"] == "amc_sc_intersection")[0]
    F0 = DF.seed_matrix(len(d), [pos])
    f = DF.heat_kernel(net["L"], F0, 2.0)
    assert (np.sqrt(d) @ f)[0] == pytest.approx((np.sqrt(d) @ F0)[0], rel=1e-10)


def test_signed_seed_is_zero_sum_and_linear(net):
    nodes, n = net["nodes"], len(net["d"])
    pos = np.where(nodes["partition"] == "amc_sc_intersection")[0]
    neg = np.where(nodes["partition"] == "amc_only")[0]
    Fs = DF.signed_seed_matrix(n, [pos], [neg])
    assert abs(Fs.sum()) < 1e-15
    assert set(np.unique(np.sign(Fs[pos]))) == {1.0} and set(np.unique(np.sign(Fs[neg]))) == {-1.0}
    f = DF.rwr_sym(net["Wt"], Fs, 0.9)
    parts = DF.rwr_sym(net["Wt"], DF.seed_matrix(n, [pos, neg]), 0.9)
    assert np.abs(f[:, 0] - (parts[:, 0] - parts[:, 1])).max() < 1e-10
    p = DF.rwr_stochastic(net["W"], Fs, 0.9)               # zero net mass is conserved too
    assert abs(p.sum()) < 1e-9


# ------------------------------------------------------------------ permutation nulls
def test_degree_matched_sets_preserve_bin_composition(net):
    d = net["d"]
    bins = DF.degree_bins(d, 20)
    pos = np.where(net["nodes"]["partition"] == "amc_sc_intersection")[0]
    rng = np.random.default_rng(42)
    for s in DF.matched_random_sets(rng, bins, pos, 20):
        assert len(s) == len(pos) == len(set(s))
        assert np.array_equal(np.bincount(bins[s], minlength=20), np.bincount(bins[pos], minlength=20))


def test_label_permutation_preserves_counts_within_bins(net):
    bins = DF.degree_bins(net["d"], 20)
    nodes = net["nodes"]
    pos = np.where(nodes["partition"] == "amc_sc_intersection")[0]
    neg = np.where(nodes["partition"] == "amc_only")[0]
    pp, pn = DF.permute_labels_within_bins(np.random.default_rng(42), bins, pos, neg, 10)
    for a, b in zip(pp, pn):
        assert set(a) | set(b) == set(pos) | set(neg) and not set(a) & set(b)
        assert np.array_equal(np.bincount(bins[a], minlength=20), np.bincount(bins[pos], minlength=20))
    assert any(set(a) != set(pos) for a in pp)


def test_null_statistics_arithmetic():
    rng = np.random.default_rng(0)
    obs = np.array([0.0, 1.0, 5.0])
    draws = rng.normal(size=(3, 400))
    ns = DF.null_statistics(lambda F: F, obs, [draws[:, :250], draws[:, 250:]], exclude_seeded=False)
    assert np.all(ns["B_eff"] == 400)
    assert np.allclose(ns["null_mean"], draws.mean(1)) and np.allclose(ns["null_sd"], draws.std(1, ddof=1))
    assert np.allclose(ns["p_emp"], (1 + (draws >= obs[:, None]).sum(1)) / 401)
    assert ns["p_emp"].min() >= 1 / 401                    # empirical p can never be zero


def test_null_excludes_draws_in_which_the_gene_is_a_seed():
    """Regression test for a defect found in M1: a candidate's null must not contain draws in
    which the candidate itself is a seed (its score is then trivially huge)."""
    W = synthetic_graph(n=80, seed=4)
    Wt, _ = NW.normalized_operators(W)
    n = W.shape[0]
    rng = np.random.default_rng(9)
    sets = [rng.choice(n, 8, replace=False) for _ in range(600)]
    F0 = DF.seed_matrix(n, sets)
    fn = lambda F: DF.rwr_sym(Wt, F, 0.5)
    obs = fn(DF.seed_matrix(n, [np.arange(8)]))[:, 0]
    excl = DF.null_statistics(fn, obs, [F0[:, :300], F0[:, 300:]])
    incl = DF.null_statistics(fn, obs, [F0[:, :300], F0[:, 300:]], exclude_seeded=False)
    seeded = (F0 != 0).sum(1)
    assert np.array_equal(excl["B_eff"], 600 - seeded) and seeded.min() > 0
    Fn = fn(F0)
    g = 40                                                 # manual check for one gene
    keep = F0[g] == 0
    assert excl["null_mean"][g] == pytest.approx(Fn[g, keep].mean())
    assert excl["null_sd"][g] == pytest.approx(Fn[g, keep].std(ddof=1))
    assert excl["p_emp"][g] == pytest.approx((1 + (Fn[g, keep] >= obs[g]).sum()) / (keep.sum() + 1))
    # self-seeded draws dominate the variance, so excluding them must shrink the null sd
    assert (excl["null_sd"] < incl["null_sd"]).all()
    # a gene that is a seed in every draw has no null at all
    always = DF.null_statistics(fn, obs, [DF.seed_matrix(n, [np.arange(8)] * 5)])
    assert np.isnan(always["z"][:8]).all() and np.isfinite(always["z"][8:]).all()


# ------------------------------------------------------------------ cross-validation hygiene
def test_pct_among_equals_auroc():
    rng = np.random.default_rng(5)
    neg, pos = rng.normal(size=500), rng.normal(0.7, 1, size=40)
    u = V.pct_among(np.sort(neg), pos)
    y = np.r_[np.ones(40), np.zeros(500)]
    assert u.mean() == pytest.approx(roc_auc_score(y, np.r_[pos, neg]), abs=1e-12)


def test_folds_are_disjoint_and_exhaustive():
    idx = np.arange(100, 322)
    strata = np.array(["a"] * 100 + ["b"] * 122)
    folds = V._folds(idx, strata, 5, 42)
    tests = np.concatenate([te for _, te in folds])
    assert sorted(tests) == sorted(idx)
    for tr, te in folds:
        assert not set(tr) & set(te)
    again = V._folds(idx, strata, 5, 42)
    assert all(np.array_equal(a[1], b[1]) for a, b in zip(folds, again))   # deterministic


def test_cv_recovers_planted_module_and_is_at_chance_for_random_labels():
    """Leakage check on SYNTHETIC graphs: a planted community must be recovered, and a random
    'positive' set must score at chance. Held-out label leakage would lift the second above 0.5."""
    W = planted_graph()
    Wt, L = NW.normalized_operators(W)
    ops = {"W": W, "Wt": Wt, "L": L}
    d = np.asarray(W.sum(axis=1)).ravel()
    planted = np.arange(60)
    r = V.task1(ops, planted, np.array(["x"] * 60), d, n_repeats=1)
    s = V.summarize(r["folds"]).set_index("method")["auroc_mean"]
    assert s["rwr"] > 0.9 and s["heat"] > 0.9
    rng = np.random.default_rng(11)
    aucs = []
    for _ in range(4):
        rnd = rng.choice(np.arange(60, 600), 60, replace=False)
        rr = V.task1(ops, rnd, np.array(["x"] * 60), d, n_repeats=1)
        aucs.append(V.summarize(rr["folds"]).set_index("method").loc["rwr", "auroc_mean"])
    assert 0.42 < np.mean(aucs) < 0.58


def test_permutation_scores_are_deterministic_given_seed():
    from amc_sc import m1 as M1
    W = planted_graph(n=300, k=40, seed=3)
    Wt, L = NW.normalized_operators(W)
    ops = {"W": W, "Wt": Wt, "L": L}
    d = np.asarray(W.sum(axis=1)).ravel()
    params = {"heat_t": 1.0, "rwr_alpha": 0.7, "signed_rwr_alpha": 0.9}
    pos, neg = np.arange(40), np.arange(40, 80)
    a = M1.diffusion_scores(ops, d, pos, neg, params, np.random.default_rng(42), B=300)
    b = M1.diffusion_scores(ops, d, pos, neg, params, np.random.default_rng(42), B=300)
    pd.testing.assert_frame_equal(a, b)
    c = M1.diffusion_scores(ops, d, pos, neg, params, np.random.default_rng(43), B=300)
    assert not np.allclose(a["rwr_z"], c["rwr_z"])        # a different seed gives a different null draw
    assert np.allclose(a["rwr_score"], c["rwr_score"])    # observed scores do not depend on the seed


# ------------------------------------------------------------------ chr5 helpers
def test_normal_score_monotone_and_centered():
    x = pd.Series(np.random.default_rng(1).normal(size=1001))
    ns = CNV.normal_score(x, x)
    assert np.all(np.diff(ns.to_numpy()[np.argsort(x.to_numpy())]) >= 0)
    assert abs(ns.median()) < 0.01 and np.isfinite(ns).all()
    assert np.isnan(CNV.normal_score(pd.Series([np.nan]), x)[0])


def test_random_windows_have_requested_span():
    co = pd.DataFrame({"node": np.arange(200), "chromosome": ["1"] * 100 + ["2"] * 100,
                       "start": np.r_[np.arange(100), np.arange(100)] * 1_000_000,
                       "end": np.r_[np.arange(100), np.arange(100)] * 1_000_000 + 50_000})
    wins = CNV.random_windows(np.random.default_rng(2), co, 10_000_000, 50, {"1": 99_050_000, "2": 99_050_000})
    assert len(wins) == 50
    for w in wins:
        g = co[co["node"].isin(w)]
        assert g["chromosome"].nunique() == 1
        assert g["end"].max() - g["start"].min() <= 10_000_000 + 2 * 50_000 + 1_000_000


# ------------------------------------------------------------------ outputs
def test_atlas_schema(net):
    a = pd.read_parquet(OUT / "genome_wide_amc_sc_diffusion_ranks.parquet")
    assert len(a) == len(net["nodes"]) and a["hgnc_id"].is_unique
    params = json.loads((OUT / "m1_params.json").read_text())
    floor = 1 / (params["B_perm"] + 1)
    for m in ("rwr", "heat"):
        assert np.isfinite(a[f"{m}_score"]).all() and np.isfinite(a[f"{m}_z"]).all()
        assert a[f"{m}_p_emp"].between(floor, 1).all()
    amc = a["partition"].isin(["amc_sc_intersection", "amc_only"])
    assert np.isfinite(a["contrast_score"]).all()
    assert a.loc[amc, "contrast_z"].isna().all()                          # no label-permutation null for AMC genes
    assert np.isfinite(a.loc[~amc, "contrast_z"]).all()
    assert a.loc[~amc, "contrast_p_emp"].between(floor, 1).all()
    assert a.loc[a["is_seed"], "rwr_q_emp"].isna().all()                  # seeds are not candidates
    assert (a["n_seed_neighbors"] <= a["degree"]).all()
    assert a.loc[~a["is_seed"], "rwr_q_emp"].between(0, 1).all()
    assert a["is_seed"].sum() == (net["nodes"]["partition"] == "amc_sc_intersection").sum()


def test_cv_outputs_schema():
    f1 = pd.read_csv(OUT / "cv_task1_folds.csv")
    f2 = pd.read_csv(OUT / "cv_task2_folds.csv")
    assert set(f1["method"]) == {"heat", "rwr", "degree", "random"}
    assert {"signed_rwr", "signed_heat", "degree"} <= set(f2["method"])
    assert f1.groupby("method").size().eq(25).all() and f2.groupby("method").size().eq(25).all()
    assert f1["auroc"].between(0, 1).all() and f2["auroc"].between(0, 1).all()
    # every intersection gene in the network is held out exactly once per repeat
    g = pd.read_parquet(OUT / "cv_task1_heldout_percentiles.parquet")
    assert g[g["method"] == "rwr"].groupby("repeat")["node"].nunique().nunique() == 1
    assert not g[g["method"] == "rwr"].duplicated(["repeat", "node"]).any()
    heat_t = set(f1.loc[f1["method"] == "heat", "param"])
    assert heat_t <= set(DF.HEAT_T)                                        # only pre-specified grid values


def test_chr5_outputs_schema():
    t = pd.read_csv(OUT / "chr5_cnv_dissection.csv")
    assert {"FBN2", "MEGF10", "PITX1"} <= set(t["approved_symbol"])
    assert t["composite_rank"].min() == 1 and t["gene_id"].is_unique
    assert (t["in_grch37_reading"] | t["in_grch38_reading"]).all()
    s = json.loads((OUT / "chr5_summary.json").read_text())
    assert s["interval"]["positive_seeds_removed"] and "FBN2" in s["interval"]["positive_seeds_removed"]
    cov = s["coverage"]
    assert cov["n_windows"] == CNV.N_WINDOWS
    for k in ("FBN2", "FBN2+MEGF10+PITX1", "whole_deletion"):
        assert 0 <= cov["observed"][k]["n_modules_reached"] <= len(cov["modules"])
    for v in cov["whole_deletion_p_emp_all_windows"].values():
        assert 0 < v <= 1


def test_targets_are_recorded_with_explicit_outcome():
    t = json.loads((OUT / "m1_targets.json").read_text())
    assert len(t) >= 4
    for name, rec in t.items():
        assert isinstance(rec["met"], bool), name
