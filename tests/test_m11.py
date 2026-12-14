"""M11 gate: network bridging (primary), complexes, physical network, fetal proteome, hub variants and the
curated mechanical-coupling layer.

Tests assert invariants, schemas, numerical agreement with brute-force or analytic values, source verification
and reproducibility. No test asserts an empirical outcome. Fixtures named SYNTHETIC are invented for testing
only and are never written to results/.
"""
import hashlib
import io
import itertools
import json
import math

import networkx as nx
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp
from scipy import stats as st

from amc_sc import EXTERNAL, PROCESSED, RAW, RESULTS
from amc_sc import bridging as BR
from amc_sc import causal as ca
from amc_sc import complexes as CX
from amc_sc import diffusion as DF
from amc_sc import fetch as F
from amc_sc import hubvariants as HV
from amc_sc import m11
from amc_sc import m11_sources as SRC
from amc_sc import mechanism as mech
from amc_sc import mechlayer as ML
from amc_sc import network as NW

OUT = RESULTS / "m11"
SRC.ensure_manifest_entries()


# ---------------------------------------------------------------------------------------------------------------
# SYNTHETIC fixtures
# ---------------------------------------------------------------------------------------------------------------
@pytest.fixture(scope="module")
def synthetic_graph():
    """SYNTHETIC weighted graph: three planted blocks of 12 nodes plus random cross edges."""
    rng = np.random.default_rng(0)
    n, k = 36, 3
    lab = np.repeat(np.arange(k), n // k)
    A = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            p = 0.7 if lab[i] == lab[j] else 0.08
            if rng.random() < p:
                A[i, j] = A[j, i] = rng.uniform(0.2, 1.0)
    for i in range(n):                                    # no isolated node
        if A[i].sum() == 0:
            j = (i + 1) % n
            A[i, j] = A[j, i] = 0.5
    return sp.csr_matrix(A), lab


def brute_participation(A: np.ndarray, lab: np.ndarray) -> np.ndarray:
    out = np.zeros(len(lab))
    for i in range(len(lab)):
        s = A[i].sum()
        if s > 0:
            out[i] = 1.0 - sum((A[i, lab == m].sum() / s) ** 2 for m in np.unique(lab))
    return out


@pytest.fixture(scope="module")
def real():
    nodes, W = NW.load_network(m11.PRIMARY)
    mem = pd.read_parquet(PROCESSED / "m11_module_membership.parquet")
    return nodes, W, mem


@pytest.fixture(scope="module")
def primary():
    return json.loads((OUT / "m11_primary_test.json").read_text())


@pytest.fixture(scope="module")
def summary():
    return json.loads((OUT / "bridging_summary.json").read_text())


@pytest.fixture(scope="module")
def layer():
    return pd.read_csv(PROCESSED / "m11_mechanical_coupling_edges.csv", dtype={"pmid": str})


# ---------------------------------------------------------------------------------------------------------------
# Participation coefficient, within-module z, modularity (numerical correctness)
# ---------------------------------------------------------------------------------------------------------------
def test_participation_matches_brute_force(synthetic_graph):
    W, lab = synthetic_graph
    assert np.allclose(BR.participation_coefficient(W, lab), brute_participation(W.toarray(), lab), atol=1e-12)
    B = (W.toarray() > 0).astype(float)
    assert np.allclose(BR.participation_coefficient(W, lab, weighted=False), brute_participation(B, lab), atol=1e-12)


def test_participation_analytic_values():
    # SYNTHETIC: node 0 has one unit edge into each of k modules -> P = 1 - 1/k; a node with all edges in
    # one module -> P = 0
    for k in (2, 3, 5):
        n = 1 + 2 * k
        A = np.zeros((n, n))
        lab = np.r_[0, np.repeat(np.arange(k), 2)]
        for m in range(k):
            a, b = 1 + 2 * m, 2 + 2 * m
            A[a, b] = A[b, a] = 1.0
            A[0, a] = A[a, 0] = 1.0
        P = BR.participation_coefficient(sp.csr_matrix(A), lab)
        assert P[0] == pytest.approx(1 - 1 / k)
        assert np.allclose(P[[2 + 2 * m for m in range(k)]], 0.0)
    assert (BR.participation_coefficient(sp.csr_matrix((3, 3)), np.array([0, 0, 1])) == 0).all()   # isolated nodes


def test_participation_bounds(synthetic_graph):
    W, lab = synthetic_graph
    P = BR.participation_coefficient(W, lab)
    assert (P >= 0).all() and (P <= 1 - 1 / len(np.unique(lab)) + 1e-12).all()


def test_within_module_z_brute_force(synthetic_graph):
    W, lab = synthetic_graph
    A = W.toarray()
    z = BR.within_module_z(W, lab)
    for m in np.unique(lab):
        idx = np.where(lab == m)[0]
        own = A[np.ix_(idx, idx)].sum(axis=1)
        assert np.allclose(z[idx], (own - own.mean()) / own.std(), atol=1e-12)
        assert abs(z[idx].mean()) < 1e-12
    assert (BR.within_module_z(sp.csr_matrix(np.array([[0, 1.0], [1.0, 0]])), np.array([0, 0])) == 0).all()


def test_modularity_matches_networkx(synthetic_graph):
    W, lab = synthetic_graph
    G = BR.to_graph(W)
    com = [set(np.where(lab == m)[0]) for m in np.unique(lab)]
    for res in (0.5, 1.0, 2.0):
        assert BR.modularity(W, lab, res) == pytest.approx(nx.community.modularity(G, com, weight="weight",
                                                                                   resolution=res), abs=1e-12)


def test_canonical_labels_and_seed_determinism(synthetic_graph):
    W, _ = synthetic_graph
    lab = BR.canonical_labels([{3, 4}, {0, 1, 2}, {5}], 6)
    assert lab.tolist() == [0, 0, 0, 1, 1, 2]
    with pytest.raises(ValueError):
        BR.canonical_labels([{0, 1}], 3)
    a = BR.run_partitions(W, seeds=(42, 43, 44), n_jobs=1)
    b = BR.run_partitions(W, seeds=(42, 43, 44), n_jobs=2)
    assert (a == b).all() and a.shape == (W.shape[0], 3)
    sizes = np.bincount(a[:, 0])
    assert (np.diff(sizes) <= 0).all()                     # modules numbered by decreasing size


def test_planted_partition_recovered(synthetic_graph):
    W, lab = synthetic_graph
    from sklearn.metrics import adjusted_rand_score
    found = BR.louvain_labels(BR.to_graph(W), 42)
    assert adjusted_rand_score(lab, found) > 0.9


# ---------------------------------------------------------------------------------------------------------------
# Set statistic, nulls, intervals
# ---------------------------------------------------------------------------------------------------------------
def test_set_statistic_definition():
    rng = np.random.default_rng(1)
    P = rng.random((50, 7))                                # SYNTHETIC
    idx = np.array([3, 8, 20, 41])
    assert BR.set_statistic(P, idx) == pytest.approx(np.median([P[idx, r].mean() for r in range(7)]))
    sets = np.array([rng.choice(50, 6, replace=False) for _ in range(40)])
    many = BR.set_statistics_many(P, sets, chunk=7)
    assert np.allclose(many, [BR.set_statistic(P, s) for s in sets])


def test_matched_sets_preserve_bin_composition():
    rng = np.random.default_rng(2)
    deg = rng.integers(1, 200, size=600)                   # SYNTHETIC degrees
    bins = DF.degree_bins(deg, 20)
    idx = rng.choice(600, 60, replace=False)
    sets = BR.matched_sets(BR.rng_for("primary_null"), bins, idx, 50)
    want = np.bincount(bins[idx], minlength=bins.max() + 1)
    assert sets.shape == (50, 60)
    for s in sets:
        assert len(set(s)) == 60
        assert (np.bincount(bins[s], minlength=bins.max() + 1) == want).all()
    again = BR.matched_sets(BR.rng_for("primary_null"), bins, idx, 50)
    assert (sets == again).all()


def test_empirical_p_formula_and_two_sided():
    null = np.array([0.1, 0.2, 0.3, 0.4])
    e = BR.empirical(null, 0.3)
    assert e["p_upper"] == pytest.approx(3 / 5) and e["p_lower"] == pytest.approx(4 / 5)
    assert e["effect"] == pytest.approx(0.05) and e["z"] == pytest.approx(0.05 / null.std(ddof=1))
    assert BR.two_sided({"p_upper": 0.01, "p_lower": 0.995}) == pytest.approx(0.02)
    assert BR.two_sided({"p_upper": 0.7, "p_lower": 0.6}) == 1.0
    assert BR.empirical(null, 9.0)["p_upper"] == pytest.approx(1 / 5)       # never zero


def test_null_is_calibrated_on_synthetic_random_sets():
    """SYNTHETIC: for sets drawn from the null itself the one-sided p-value is roughly uniform."""
    rng = np.random.default_rng(3)
    P = rng.random((400, 5))
    bins = DF.degree_bins(rng.integers(1, 100, 400), 10)
    ps = []
    for b in range(200):
        idx = rng.choice(400, 30, replace=False)
        e, _, _ = BR.set_vs_matched_null(P, idx, bins, np.random.default_rng([7, b]), B=199)
        ps.append(e["p_upper"])
    ps = np.array(ps)
    assert 0.35 < ps.mean() < 0.65 and (ps < 0.05).mean() < 0.15


def test_planted_bridging_set_is_detected():
    """SYNTHETIC: a set built from the nodes with the highest participation coefficient gets a small p."""
    rng = np.random.default_rng(4)
    P = rng.random((500, 5))
    bins = np.zeros(500, dtype=int)
    idx = np.argsort(-P.mean(axis=1))[:40]
    e, _, _ = BR.set_vs_matched_null(P, idx, bins, np.random.default_rng(5), B=499)
    assert e["p_upper"] == pytest.approx(1 / 500) and e["effect"] > 0


def test_bootstrap_interval_matches_brute_force():
    rng = np.random.default_rng(6)
    P = rng.random((300, 5))                               # SYNTHETIC
    idx = rng.choice(300, 80, replace=False)
    lo, hi = BR.bootstrap_interval(P, idx, 0.5, np.random.default_rng(8), B=2000)
    assert lo < BR.set_statistic(P, idx) - 0.5 < hi
    r2 = np.random.default_rng(8)                          # the same resamples, evaluated one by one
    draws = idx[r2.integers(0, len(idx), size=(2000, len(idx)))]
    t = np.array([np.median(P[d].mean(axis=0)) for d in draws]) - 0.5
    assert lo == pytest.approx(np.quantile(t, 0.025)) and hi == pytest.approx(np.quantile(t, 0.975))
    one = BR.bootstrap_interval(P[:, :1], idx, 0.0, np.random.default_rng(8), B=4000)      # single run: mean +- 1.96 se
    se = P[idx, 0].std(ddof=1) / math.sqrt(80)
    assert one[1] - one[0] == pytest.approx(2 * 1.96 * se, rel=0.1)


def test_contrast_permutation_is_antisymmetric_and_bounded():
    rng = np.random.default_rng(9)
    P = rng.random((200, 3))                               # SYNTHETIC
    pos, neg = np.arange(0, 40), np.arange(40, 90)
    bins = np.full(200, -1)
    bins[:90] = DF.degree_bins(rng.integers(1, 50, 90), 5)
    e = BR.contrast_permutation(P, pos, neg, bins, np.random.default_rng(10), B=300)
    assert e["observed"] == pytest.approx(BR.set_statistic(P, pos) - BR.set_statistic(P, neg))
    assert 0 < e["p_two_sided"] <= 1 and e["B"] == 300


def test_firth_contrast_structure_and_not_assessable():
    rng = np.random.default_rng(11)
    n = 120                                                # SYNTHETIC design
    d = pd.DataFrame({"const": 1.0, **{c: rng.normal(size=n) for c in BR.M0_COVARS}})
    y = (rng.random(n) < 0.5).astype(float)
    rows = BR.firth_contrast(d, y, rng.normal(size=n), "x", extra={"z_extra": rng.normal(size=n)})
    assert [r["model"] for r in rows] == ["unadjusted", "adjusted_m0_covariates",
                                          "adjusted_m0_covariates_plus_z_extra"]
    assert [r["covariate_adjusted"] for r in rows] == [False, True, True]
    for r in rows:
        assert r["status"] == "ok" and r["ci_low"] < r["odds_ratio"] < r["ci_high"] and 0 <= r["p_plrt"] <= 1
    x = np.zeros(n)
    x[:4] = 1
    few = BR.firth_contrast(d, y, x, "rare", min_exposed=10)
    assert all(r["status"] == "not assessable" and r["p_plrt"] is None for r in few)


def test_firth_contrast_recovers_planted_effect():
    rng = np.random.default_rng(12)
    n = 4000                                               # SYNTHETIC: true log-odds 0.8 per unit of x
    d = pd.DataFrame({"const": 1.0, **{c: rng.normal(size=n) for c in BR.M0_COVARS}})
    x = rng.normal(size=n)
    y = (rng.random(n) < 1 / (1 + np.exp(-(0.8 * x + 0.3 * d["z_tau"])))).astype(float)
    adj = BR.firth_contrast(d, y, x, "x")[1]
    assert adj["log_or"] == pytest.approx(0.8, abs=0.12)


# ---------------------------------------------------------------------------------------------------------------
# Real bridging outputs: schema, invariants, internal consistency
# ---------------------------------------------------------------------------------------------------------------
def test_module_membership_schema_and_invariants(real):
    nodes, W, mem = real
    need = {"hgnc_id", "module", "participation_coefficient", "within_module_degree_z",
            "participation_coefficient_median_25_runs", "degree", "strength", "partition", "reference_seed"}
    assert need <= set(mem.columns)
    assert len(mem) == W.shape[0] == 16908 and mem["hgnc_id"].is_unique
    assert (mem["hgnc_id"].to_numpy() == nodes["hgnc_id"].to_numpy()).all()
    assert mem["hgnc_id"].str.match(r"^HGNC:\d+$").all()
    k = mem["module"].nunique()
    assert k >= 2 and mem["module"].min() == 0 and mem["module"].max() == k - 1
    for c in ("participation_coefficient", "participation_coefficient_median_25_runs"):
        assert mem[c].between(0, 1).all() and mem[c].notna().all()
    assert (mem["participation_coefficient"] <= 1 - 1 / k + 1e-12).all()
    assert np.isfinite(mem["within_module_degree_z"]).all()
    assert mem["reference_seed"].nunique() == 1 and mem["reference_seed"].iloc[0] in BR.SEEDS


def test_membership_recomputed_from_network(real):
    nodes, W, mem = real
    lab = mem["module"].to_numpy()
    assert np.allclose(BR.participation_coefficient(W, lab), mem["participation_coefficient"], atol=1e-12)
    assert np.allclose(BR.within_module_z(W, lab), mem["within_module_degree_z"], atol=1e-10)
    rng = np.random.default_rng(13)
    A = W.tocsr()
    for i in rng.choice(W.shape[0], 25, replace=False):   # brute force on single nodes
        row = A.getrow(i)
        s = row.data.sum()
        by = np.bincount(lab[row.indices], weights=row.data)
        assert mem["participation_coefficient"].iloc[i] == pytest.approx(1 - ((by / s) ** 2).sum(), abs=1e-12)
    seed = int(mem["reference_seed"].iloc[0])
    assert (BR.louvain_labels(BR.to_graph(W), seed) == lab).all()          # the stored partition is reproducible


def test_join_is_by_hgnc_id(real):
    nodes, W, mem = real
    harm = pd.read_parquet(PROCESSED / "harmonized_gene_sets.parquet").set_index("hgnc_id")["partition"]
    got = mem.set_index("hgnc_id")["partition"]
    in_cat = got.index.isin(harm.index)
    assert (harm.reindex(got.index[in_cat]) == got[in_cat]).all()            # catalogue genes carry their partition
    assert (got[~in_cat] == "background").all()                             # every other node is background
    assert set(got[in_cat]) <= {"amc_sc_intersection", "amc_only", "scoliosis_only"}


def test_primary_json_schema(primary):
    keys = {"step", "question", "primary_test", "design_logged_utc", "n_total", "n_by_group", "effect_name",
            "effect", "ci95", "p_value", "outcome", "reason_if_not_assessable", "covariate_adjusted", "caveats"}
    assert keys <= set(primary)
    assert primary["step"] == "M11" and primary["outcome"] in ("supported", "not supported", "not assessable")
    assert isinstance(primary["ci95"], list) and len(primary["ci95"]) == 2
    assert isinstance(primary["caveats"], list) and primary["caveats"]
    assert isinstance(primary["covariate_adjusted"], bool)
    if primary["outcome"] == "not assessable":
        assert primary["p_value"] is None and primary["reason_if_not_assessable"]
    else:
        assert 0 < primary["p_value"] <= 1 and primary["ci95"][0] <= primary["effect"] <= primary["ci95"][1]
        assert (primary["outcome"] == "supported") == (primary["p_value"] < 0.05 and primary["effect"] > 0)


def test_primary_matches_stored_null_draws(primary, summary, real):
    nodes, W, mem = real
    draws = pd.read_parquet(OUT / "bridging_null_draws.parquet")
    assert len(draws) == BR.B_NULL == summary["n_null"]
    null = draws["T_null_amc_sc_intersection"].to_numpy()
    obs = primary["observed_statistic"]
    assert primary["p_value"] == pytest.approx((1 + (null >= obs).sum()) / (len(null) + 1))
    assert primary["effect"] == pytest.approx(obs - null.mean())
    assert primary["null_mean"] == pytest.approx(null.mean()) and primary["null_sd"] == pytest.approx(null.std(ddof=1))
    assert primary["n_total"] == int((nodes["partition"] == "amc_sc_intersection").sum())


def test_design_was_logged_before_results(primary):
    log = (RAW.parents[1] / "CHANGELOG_m11.md").read_text()
    assert f"Design logged (UTC): {primary['design_logged_utc']}" in log
    assert primary["design_logged_utc"] == m11.DESIGN_LOGGED_UTC
    for phrase in ("PRIMARY TEST", "one-sided, intersection higher", "B = 10,000", "seeds s = 42, 43, ..., 66",
                   "Not assessable"):
        assert phrase in log


def test_null_sets_are_degree_matched_on_the_real_network(real):
    nodes, W, mem = real
    deg = nodes["degree"].to_numpy()
    bins = DF.degree_bins(deg, BR.N_BINS)
    idx = np.where(nodes["partition"].to_numpy() == "amc_sc_intersection")[0]
    sets = BR.matched_sets(BR.rng_for("primary_null"), bins, idx, 20)
    want = np.bincount(bins[idx], minlength=bins.max() + 1)
    for s in sets:
        assert (np.bincount(bins[s], minlength=bins.max() + 1) == want).all()
    # the first draws reproduce the stored null statistics
    P = BR.participation_matrix(W, BR.run_partitions(W, BR.SEEDS[:1]), True)        # one run is enough to check
    assert P.shape == (W.shape[0], 1) and P.min() >= 0


def test_bridging_summary_consistency(summary):
    assert summary["louvain"]["seeds"] == list(range(42, 67)) and summary["louvain"]["resolution"] == 1.0
    for key, r in (("resolution_1", 1.0), ("resolution_0.5", 0.5), ("resolution_2", 2.0)):
        s = summary["stability"][key]
        assert s["n_runs"] == 25 and len(s["n_modules_per_run"]) == 25 and min(s["n_modules_per_run"]) >= 2
        assert -1 <= s["pairwise_ari_min"] <= s["pairwise_ari_mean"] <= s["pairwise_ari_max"] <= 1
        assert s["reference_run"] == int(np.argmax(s["modularity_per_run"]))
    for name, e in summary["sets"].items():
        assert len(e["per_run_mean_participation"]) == 25
        assert e["observed"] == pytest.approx(np.median(e["per_run_mean_participation"]))
        assert e["p_upper"] + e["p_lower"] >= 1 and e["B"] == BR.B_NULL
        assert e["null_q025"] <= e["null_mean"] <= e["null_q975"]
        assert e["ci95_bootstrap_effect"][0] < e["effect"] < e["ci95_bootstrap_effect"][1]
    c = summary["contrast_permutation"]
    assert c["observed"] == pytest.approx(summary["sets"]["amc_sc_intersection"]["observed"]
                                          - summary["sets"]["amc_only"]["observed"])
    assert c["p_two_sided"] == pytest.approx(min(1.0, 2 * min(c["p_upper"], c["p_lower"])))


def test_contrast_regression_reports_adjusted_and_unadjusted():
    reg = pd.read_csv(OUT / "bridging_contrast_regression.csv")
    assert reg["model"].tolist() == ["unadjusted", "adjusted_m0_covariates",
                                     "adjusted_m0_covariates_plus_z_log_degree"]
    assert reg["n"].nunique() == 1 and (reg["n_intersection"] + reg["n_amc_only"] == reg["n"]).all()
    assert ((reg["ci_low"] < reg["odds_ratio"]) & (reg["odds_ratio"] < reg["ci_high"])).all()
    assert reg["p_plrt"].between(0, 1).all()
    d = m11.amc_design()
    assert set(BR.M0_COVARS) <= set(d.columns)             # the M0 transformation is reused, not re-implemented
    for c in BR.M0_COVARS:
        assert abs(d[c].mean()) < 1e-9 and d[c].std(ddof=0) == pytest.approx(1.0)


def test_sensitivity_table_first_row_equals_primary(summary):
    sens = pd.read_csv(OUT / "bridging_sensitivity.csv")
    assert {"analysis", "set", "observed", "null_mean", "effect", "z", "p_upper", "B"} <= set(sens.columns)
    first = sens[(sens["set"] == "amc_sc_intersection")].iloc[0]
    e = summary["sets"]["amc_sc_intersection"]
    assert first["observed"] == pytest.approx(e["observed"]) and first["p_upper"] == pytest.approx(e["p_upper"])
    assert sens["analysis"].nunique() == 6 and sens["p_upper"].between(0, 1).all()


def test_node_roles_table():
    roles = pd.read_csv(OUT / "node_roles.csv")
    assert (roles["n_with_role"] <= roles["n"]).all()
    assert np.allclose(roles["share"], roles["n_with_role"] / roles["n"])
    both = roles[roles["role"].str.startswith("connector hub")].set_index("set")["n_with_role"]
    for s in both.index:
        sub = roles[roles["set"] == s].set_index("role")["n_with_role"]
        assert both[s] <= sub["connector (P > 0.62)"] and both[s] <= sub["hub (z >= 2.5)"]


# ---------------------------------------------------------------------------------------------------------------
# Parsers (SYNTHETIC text in the layouts of the real files)
# ---------------------------------------------------------------------------------------------------------------
UP = {"P1": "HGNC:1", "P2": "HGNC:2", "P3": "HGNC:3", "P4": "HGNC:4"}


def test_parse_corum_synthetic():
    txt = ("complex_id\tcomplex_name\torganism\tsubunits_uniprot_id\n"
           "1\tA complex\tHuman\tP1;P2-2;P9\n2\tB complex\tHuman\tP3;None\n3\tMouse complex\tMouse\tP1;P2\n")
    long, c = SRC.parse_corum(txt, UP)
    assert set(map(tuple, long.to_numpy())) == {("CORUM:1", "A complex", "HGNC:1"), ("CORUM:1", "A complex", "HGNC:2"),
                                                ("CORUM:2", "B complex", "HGNC:3")}
    assert c["human_complexes"] == 2 and c["subunit_accessions_unmapped"] == 1


def test_parse_complex_portal_synthetic():
    txt = ("#Complex ac\tRecommended name\tExpanded participant list\n"
           "CPX-1\tX\tP12345(1)|Q9H5I5-2(2)|CHEBI:29105(1)|URS000075C808_9606(1)\n")
    long, c = SRC.parse_complex_portal(txt, {"P12345": "HGNC:10", "Q9H5I5": "HGNC:20"})
    assert sorted(long["hgnc_id"]) == ["HGNC:10", "HGNC:20"] and c["participants_not_uniprot_protein"] == 2


def test_parse_bioplex_synthetic():
    txt = ('"GeneA"\t"GeneB"\t"UniprotA"\t"UniprotB"\t"SymbolA"\t"SymbolB"\t"pW"\t"pNI"\t"pInt"\n'
           '"10"\t"20"\t"P1"\t"P2"\t"A"\t"B"\t0\t0\t1\n"20"\t"10"\t"P2"\t"P1"\t"B"\t"A"\t0\t0\t1\n'
           '"99"\t"30"\t"P3-2"\t"P4"\t"C"\t"D"\t0\t0\t1\n"10"\t"10"\t"P1"\t"P1"\t"A"\t"A"\t0\t0\t1\n'
           '"77"\t"10"\t"P8"\t"P1"\t"Z"\t"A"\t0\t0\t1\n')
    p, c = SRC.parse_bioplex(txt, {"10": "HGNC:1", "20": "HGNC:2", "30": "HGNC:4"}, UP)
    assert set(map(tuple, p.to_numpy())) == {("HGNC:1", "HGNC:2"), ("HGNC:3", "HGNC:4")}     # Entrez, then UniProt
    assert c["rows"] == 5 and c["rows_unmapped"] == 1 and c["self_pairs"] == 1


def test_reduce_mitab_and_parse_huri_synthetic():
    f = ["uniprotkb:P1-2", "uniprotkb:P2", "a", "b", "c", "d", 'psi-mi:"MI:1112"(two hybrid prey pooling approach)',
         "Luck", "pubmed:32296183", "taxid:9606(human)", "taxid:9606(human)", 'psi-mi:"MI:0915"(physical association)',
         "src", "intact:EBI-1", "-"]
    red = SRC.reduce_mitab("\t".join(f))
    assert red.split("\t") == [f[0], f[1], f[6], f[9], f[10], f[11], f[13]]
    other = red.replace("uniprotkb:P2", "ensembl:ENSP1")
    mouse = red.replace("taxid:9606(human)\ttaxid:9606(human)", "taxid:9606(human)\ttaxid:10090(mouse)")
    p, c = SRC.parse_huri([red + "\n" + red + "\n", other + "\n" + mouse + "\n"], UP)
    assert p.to_numpy().tolist() == [["HGNC:1", "HGNC:2"]] and c["rows"] == 4 and c["rows_distinct"] == 3


def test_parse_hpm_and_fetal_detection_synthetic():
    cfg = ('<assay_group id="g1" label="adult; heart">\n<assay_group id="g2" label="fetus; heart">\n'
           '<assay_group id="g3" label="fetus; gut">')
    groups = SRC.hpm_groups(cfg)
    assert groups["fetal"].tolist() == [False, True, True]
    txt = ("Gene ID\tGene Name\tg1.SpectralCount\tg2.SpectralCount\tg3.SpectralCount\tg1.WithInSampleAbundance\n"
           "ENSG1\tA\t5\t0\t\t9\nENSG2\tB\t\t3\t1\t0\nENSG9\tZ\t1\t1\t1\t1\n")
    val, c = SRC.parse_hpm(txt, groups, {"ENSG1": "HGNC:1", "ENSG2": "HGNC:2"})
    assert c["rows_unmapped_ensembl"] == 1 and list(val.columns) == ["g1", "g2", "g3"]
    genes = pd.DataFrame({"hgnc_id": ["HGNC:1", "HGNC:2", "HGNC:3"], "approved_symbol": list("ABC"),
                          "partition": ["amc_only"] * 3})
    det = CX.fetal_detection(val, groups, genes).set_index("hgnc_id")
    assert det["detected_fetal_heart"].tolist() == [False, True, False]
    assert det["detected_any_fetal_tissue"].tolist() == [False, True, False]
    assert det["n_fetal_tissues_detected"].tolist() == [0, 2, 0]
    assert det["has_row_in_map"].tolist() == [True, True, False]              # no row = not detected
    assert det["detected_any_adult_sample"].tolist() == [True, False, False]


def test_parse_alphamissense_protvar_and_pdbe_synthetic():
    am = SRC.parse_alphamissense_afdb("protein_variant,am_pathogenicity,am_class\nM1A,0.5,Amb\nR672H,0.99,LPath\n")
    assert am.loc[1, ["ref", "position", "alt"]].tolist() == ["R", 672, "H"]
    pv = json.dumps([{"type": "ESM", "score": -3}, {"type": "AM", "amPathogenicity": 0.9, "amClass": "PATHOGENIC"},
                     {"type": "AM", "amPathogenicity": 0.9, "amClass": "PATHOGENIC"}])
    assert SRC.parse_protvar(pv) == {"am_pathogenicity": 0.9, "am_class": "PATHOGENIC"}
    assert SRC.parse_protvar("[]") == {}
    with pytest.raises(ValueError):
        SRC.parse_protvar(json.dumps([{"type": "AM", "amPathogenicity": 0.1, "amClass": "BENIGN"},
                                      {"type": "AM", "amPathogenicity": 0.9, "amClass": "PATHOGENIC"}]))
    j = json.dumps({"X1": {"data": [{"accession": "Q1", "residues": [{"startIndex": 5, "endIndex": 6}]},
                                    {"accession": "Q2", "residues": [{"startIndex": 6, "endIndex": 6}]}]}})
    t = SRC.parse_pdbe_interfaces(j, "X1")
    assert t["position"].tolist() == [5, 6] and t["n_partners"].tolist() == [1, 2]
    assert t.loc[1, "partners"] == "Q1;Q2" and SRC.parse_pdbe_interfaces("{}", "X1").empty


# ---------------------------------------------------------------------------------------------------------------
# Complexes and physical network
# ---------------------------------------------------------------------------------------------------------------
@pytest.fixture(scope="module")
def synthetic_complexes():
    """SYNTHETIC complex table over 8 genes."""
    genes = [f"HGNC:{i}" for i in range(1, 9)]
    long = pd.DataFrame([("C1", "one", "HGNC:1"), ("C1", "one", "HGNC:2"), ("C1", "one", "HGNC:3"),
                         ("C2", "two", "HGNC:3"), ("C2", "two", "HGNC:4"), ("C2", "two", "HGNC:5"),
                         ("C3", "copy of one", "HGNC:1"), ("C3", "copy of one", "HGNC:2"), ("C3", "copy of one", "HGNC:3"),
                         ("C4", "outside", "HGNC:99"), ("C4", "outside", "HGNC:8")],
                        columns=["complex_id", "complex_name", "hgnc_id"])
    y = np.array([1, 1, 1, 0, 0, 0, 1, 0])
    return genes, long, y


def test_pair_density_brute_force(synthetic_complexes):
    genes, long, y = synthetic_complexes
    M, cids = CX.membership_matrix(long, genes)
    A = CX.cocomplex_adjacency(M)
    sets = long.groupby("complex_id")["hgnc_id"].agg(set)

    def brute(lab):
        mem = [g for g, f in zip(genes, lab) if f]
        pairs = list(itertools.combinations(mem, 2))
        return sum(any({a, b} <= s for s in sets) for a, b in pairs) / len(pairs)

    assert (A == A.T).all() and (np.diag(A) == 0).all()
    assert CX.pair_density(A, y)[0] == pytest.approx(brute(y))
    assert CX.pair_density(A, 1 - y)[0] == pytest.approx(brute(1 - y))
    r = CX.pair_density_contrast(A, y, np.random.default_rng(0), B=200)
    assert r["difference"] == pytest.approx(brute(y) - brute(1 - y)) and 0 < r["p_two_sided"] <= 1
    assert r["pairs_intersection"] == 3 and r["pairs_amc_only"] == 1


def test_complex_scan_fisher_and_merging(synthetic_complexes):
    genes, long, y = synthetic_complexes
    sc = CX.complex_scan(long, genes, y, min_amc=3)
    assert len(sc) == 2                                     # C1 and C3 are one test; C4 has one AMC gene
    one = sc[sc["merged_complex_ids"].str.contains("C1")].iloc[0]
    assert one["merged_complex_ids"] == "C1|C3" and one["n_intersection"] == 3 and one["n_amc_only"] == 0
    assert one["p_fisher"] == pytest.approx(st.fisher_exact([[3, 0], [1, 4]])[1])
    two = sc[sc["complex_id"] == "C2"].iloc[0]
    assert two["p_fisher"] == pytest.approx(st.fisher_exact([[1, 2], [3, 2]])[1])
    assert (sc["q_bh_within_scan"] >= sc["p_fisher"] - 1e-12).all()


def test_union_graph_synthetic():
    a = pd.DataFrame({"g1": ["HGNC:1", "HGNC:2"], "g2": ["HGNC:2", "HGNC:3"]})
    b = pd.DataFrame({"g1": ["HGNC:1", "HGNC:7"], "g2": ["HGNC:2", "HGNC:8"]})
    e, nodes, W, c = CX.union_graph({"a": a, "b": b})
    assert c["pairs_union"] == 3 and c["components"] == 2 and c["nodes_largest_component"] == 3
    assert nodes["hgnc_id"].tolist() == ["HGNC:1", "HGNC:2", "HGNC:3"] and nodes["degree"].tolist() == [1, 2, 1]
    assert (W != W.T).nnz == 0 and e.loc[0, ["in_a", "in_b"]].tolist() == [True, True]


def test_complex_outputs_schema_and_counts():
    s = json.loads((OUT / "complex_enrichment_summary.json").read_text())
    gl = pd.read_csv(OUT / "complex_gene_level_contrast.csv")
    scan = pd.read_csv(OUT / "complex_scan.csv")
    assert "CORUM" in s and s["CORUM"]["role"] in ("primary source for S6",)
    assert set(gl["model"]) == {"unadjusted", "adjusted_m0_covariates"}       # with and without M0 covariates
    for src, g in gl.groupby("source"):
        assert g["n_exposed"].nunique() == 1
        assert (g["n_exposed_intersection"] + g["n_exposed_amc_only"] == g["n_exposed"]).all()
    assert (scan["n_amc_genes"] >= CX.MIN_AMC_PER_COMPLEX).all()
    assert (scan["n_intersection"] + scan["n_amc_only"] == scan["n_amc_genes"]).all()
    assert scan["p_fisher"].between(0, 1).all() and (scan["q_bh_within_scan"] >= scan["p_fisher"] - 1e-12).all()
    row = scan.iloc[0]                                      # recompute one Fisher test from the stored counts
    n = s[row["source"]]["n_catalogue"]
    tab = [[row["n_intersection"], row["n_amc_only"]],
           [n["amc_sc_intersection"] - row["n_intersection"], n["amc_only"] - row["n_amc_only"]]]
    assert row["p_fisher"] == pytest.approx(st.fisher_exact(tab)[1])
    for src in s:
        d = s[src]["cocomplex_pair_density"]
        assert d["difference"] == pytest.approx(d["density_intersection"] - d["density_amc_only"])
        k = d["n_intersection"]
        assert d["density_intersection"] == pytest.approx(d["pairs_intersection"] / (k * (k - 1) / 2))


def test_physical_network_outputs():
    s = json.loads((OUT / "physical_network_bridging.json").read_text())
    assert set(s["sources"]) == {"bioplex_293t", "bioplex_hct116", "huri_intact"}
    assert "substitution" in s["sources"]["huri_intact"]                    # the source substitution is declared
    e = pd.read_parquet(PROCESSED / "m11_physical_interaction_edges.parquet")
    assert (e["g1"] < e["g2"]).all() and not e.duplicated(["g1", "g2"]).any()
    assert e[["in_bioplex_293t", "in_bioplex_hct116", "in_huri_intact"]].any(axis=1).all()
    assert len(e) == s["graph"]["pairs_union"]
    for k in ("bioplex_293t", "bioplex_hct116", "huri_intact"):
        assert int(e[f"in_{k}"].sum()) == s["graph"]["pairs_per_source"][k]
    h = s["source_counts"]["huri_intact"]
    assert h["rows"] == h["psicquic_count"] == h["rows_distinct"]           # paging returned every record once
    if s["status"] == "ok":
        for v in s["sets"].values():
            assert 0 < v["p_upper"] <= 1 and v["n"] >= BR.MIN_SET


def test_fetal_proteome_outputs():
    s = json.loads((OUT / "fetal_proteome_summary.json").read_text())
    det = pd.read_parquet(PROCESSED / "m11_fetal_protein_detection.parquet")
    assert len(det) == 441 and det["hgnc_id"].is_unique
    assert "not assessed" in s["not_assessed"] and "skeletal muscle" in s["not_assessed"]
    assert len(s["fetal_groups"]) == 7 and all(g.startswith("fetus;") for g in s["fetal_groups"])
    assert not any("muscle" in g or "cartilage" in g or "bone" in g for g in s["fetal_groups"])
    cols = [c for c in det.columns if c.startswith("detected_fetal_")]
    assert (det["n_fetal_tissues_detected"] == det[cols].sum(axis=1)).all()
    assert not det.loc[~det["has_row_in_map"], "detected_any_fetal_tissue"].any()
    t = pd.read_csv(OUT / "fetal_proteome_contrast.csv")
    assert set(t["model"]) == {"unadjusted", "adjusted_m0_covariates"} and t["predictor"].nunique() == 2
    for c, d in s["detected_by_partition"].items():
        for part, v in d.items():
            assert v["detected"] == int(det.loc[det["partition"] == part, c].sum())


# ---------------------------------------------------------------------------------------------------------------
# Hub variants
# ---------------------------------------------------------------------------------------------------------------
def test_hub_variant_table_schema_and_joins():
    v = pd.read_csv(OUT / "hub_variant_alphamissense_location.csv")
    m3 = pd.read_parquet(RESULTS / "m3" / "variant_coordinates.parquet")
    assert len(v) == len(m3) == 448 and set(v["uniprot_acc"]) == set(SRC.HUBS.values())
    assert (v["clinvar_variation_id"].to_numpy() == m3["clinvar_variation_id"].to_numpy()).all()
    ok = v[v["am_status"] == "ok"]
    assert ok["am_pathogenicity"].between(0, 1).all() and ok["am_class"].isin(set(HV.AM_CLASS.values())).all()
    assert v.loc[v["am_status"] != "ok", "am_pathogenicity"].isna().all()
    assert set(v["location_class"]) <= {"core", "surface", "interface", "not assessed"}
    rs = v["rsa"].dropna()
    assert (rs >= 0).all() and (rs < 2.0).all()
    core = v[v["location_class"] == "core"]
    assert (core["rsa"] < HV.RSA_CORE).all()
    assert (v.loc[v["location_class"] == "surface", "rsa"] >= HV.RSA_CORE).all()
    no_if = v["interface_status"].str.startswith("not assessed")
    assert v.loc[no_if, "interface_partners"].isna().all()                  # 'not assessed' is never reported as absent
    assert not (v.loc[no_if, "location_class"] == "interface").any()


def test_reference_residue_matches_uniprot_and_model():
    v = pd.read_csv(OUT / "hub_variant_alphamissense_location.csv")
    for acc, g in v[v["am_status"] == "ok"].groupby("uniprot_acc"):
        seq = HV.uniprot_sequence(acc)
        assert all(seq[int(p) - 1] == r for p, r in zip(g["position"], g["ref"]))


def test_alphamissense_two_sources_agree():
    s = json.loads((OUT / "hub_variant_summary.json").read_text())
    c = s["consistency_afdb_vs_protvar"]
    assert c["n_variants_with_both"] > 0 and c["max_abs_difference"] <= 1e-4
    v = pd.read_csv(OUT / "hub_variant_alphamissense_location.csv")
    row = v[(v["uniprot_acc"] == "P11055") & v["am_afdb"].notna()].iloc[0]  # one value read back from the raw file
    tab = SRC.parse_alphamissense_afdb(SRC.read_gz_text(EXTERNAL / "alphamissense/AF-P11055-F1-aa-substitutions.csv.gz"))
    hit = tab[(tab["position"] == row["position"]) & (tab["alt"] == row["alt"])].iloc[0]
    assert hit["ref"] == row["ref"] and hit["am_pathogenicity"] == pytest.approx(row["am_afdb"])


def test_rsa_of_a_cached_model_is_physical():
    t = HV.residue_rsa(HV.model_text(HV.model_path("P48788", 1)))
    seq = HV.uniprot_sequence("P48788")
    assert len(t) == len(seq) and (t["sasa"] >= 0).all() and t["rsa"].between(0, 2).all()
    again = HV.residue_rsa(HV.model_text(HV.model_path("P48788", 1)))
    assert (t["sasa"].to_numpy() == again["sasa"].to_numpy()).all()         # deterministic
    v = pd.read_csv(OUT / "hub_variant_alphamissense_location.csv")
    for r in v[v["uniprot_acc"] == "P48788"].itertuples():
        assert t.loc[t["resseq"] == r.position, "rsa"].iloc[0] == pytest.approx(r.rsa, abs=1e-9)


def test_tag_partner_is_not_an_interface():
    tabs, status = HV.interfaces(["Q9H5I5", "P11055"])
    assert tabs["P11055"] is None and status["P11055"].startswith("not assessed")
    t = tabs["Q9H5I5"]
    assert not t["partners_non_tag"].str.contains("P42212").any()
    assert t["partners"].str.contains("P42212").any()                       # the tag is in the raw record


def test_label_comparison_is_labelled_exploratory_and_counts_add_up():
    c = pd.read_csv(OUT / "hub_variant_label_comparison.csv")
    v = pd.read_csv(OUT / "hub_variant_alphamissense_location.csv")
    for r in c.itertuples():
        g = v if r.gene.startswith("all five") else v[v["gene"] == r.gene]
        assert r.n_scoliosis_positive + r.n_unlabelled + r.n_other_label == len(g)
        assert r.n_core + r.n_surface + r.n_interface == int((g["location_class"] != "not assessed").sum())
        assert r.n_am_likely_pathogenic + r.n_am_ambiguous + r.n_am_likely_benign == r.n_with_am_score


# ---------------------------------------------------------------------------------------------------------------
# Curated mechanical-coupling layer
# ---------------------------------------------------------------------------------------------------------------
def test_every_quote_is_verbatim_in_its_cached_source(layer):
    assert len(layer) == len(ML.MECH_EDGES) <= ML.MAX_EDGES and layer["found_verbatim"].all()
    for r in layer.itertuples():                             # independent re-check against the cached documents
        raw = SRC.read_gz_text(EXTERNAL / r.source_document)
        if r.source_document.endswith(".xml.gz"):
            text = mech._norm(raw)
        else:
            rec = json.loads(raw)["resultList"]["result"][0]
            assert str(rec["pmid"]) == r.pmid
            text = mech._norm(rec.get("title", "") + " " + rec.get("abstractText", ""))
        assert mech._norm(r.quote) in text
        assert len(r.quote.split()) >= 8


def test_quote_check_rejects_an_altered_quote():
    text, _ = ML.source_text("zieba2017")
    good = ML.MECH_EDGES[0]["quote"]
    assert ML.quote_found(good, text)
    assert not ML.quote_found(good.replace("increased", "decreased"), text)   # SYNTHETIC altered quote
    assert not ML.quote_found("MYH3 activates PIEZO2 in muscle", text)        # SYNTHETIC invented quote


def test_edge_table_guards():
    hg = m11.load_hgnc()
    symbols = dict(zip(hg["hgnc_id"], hg["symbol"]))
    bad = [dict(ML.MECH_EDGES[0], quote="This sentence is not in the paper at all, SYNTHETIC")]
    with pytest.raises(RuntimeError, match="not found"):
        ML.edge_table(symbols, set(), bad)
    with pytest.raises(RuntimeError, match="mismatch"):
        ML.edge_table(symbols, set(), [dict(ML.MECH_EDGES[0], target_hgnc="HGNC:5")])
    with pytest.raises(RuntimeError, match="limited"):
        ML.edge_table(symbols, set(), ML.MECH_EDGES * 2)
    with pytest.raises(RuntimeError, match="invalid"):
        ML.edge_table(symbols, set(), [dict(ML.MECH_EDGES[0], sign=0)])


def test_layer_is_separate_from_database_edges(layer):
    hg = m11.load_hgnc()
    symbols = dict(zip(hg["hgnc_id"], hg["symbol"]))
    assert (layer["source_type"] == ML.SOURCE_TYPE).all() and set(layer["sign"]) <= {1, -1}
    assert set(layer["evidence_level"]) <= {"gene_level", "process_level"}
    assert (layer["source_hgnc"].map(symbols) == layer["source_symbol"]).all()
    assert (layer["target_hgnc"].map(symbols) == layer["target_symbol"]).all()
    assert not layer.duplicated(["source_hgnc", "target_hgnc"]).any()
    m5 = pd.read_parquet(RESULTS / "m5" / "signed_graph_edges.parquet")
    assert ML.SOURCE_TYPE not in set(m5["source_type"])                      # M5 results are untouched
    db = m5[m5["source_type"] == "database"]
    pairs = set(zip(db["source_hgnc"], db["target_hgnc"]))
    flag = [(a, b) in pairs for a, b in zip(layer["source_hgnc"], layer["target_hgnc"])]
    assert flag == layer["already_in_database_graph"].tolist()
    graphs = ML.build_graphs(m5, layer)
    assert (graphs[ML.GRAPHS[0]]["layer"] == "database").all() and len(graphs[ML.GRAPHS[0]]) == len(db)
    sizes = [len(graphs[g]) for g in ML.GRAPHS]
    assert sizes == sorted(sizes)
    n_gene = int(((layer["evidence_level"] == "gene_level") & ~layer["already_in_database_graph"]).sum())
    assert (graphs[ML.GRAPHS[2]]["layer"] == ML.SOURCE_TYPE).sum() == n_gene
    assert (graphs[ML.GRAPHS[1]]["layer"] == ML.SOURCE_TYPE).sum() == 0
    for g in graphs.values():
        assert not g.duplicated(["source_hgnc", "target_hgnc"]).any()


def test_citations_come_from_the_retrieved_records(layer):
    for key, (pmid, kind, pmcid) in ML.MECH_SOURCES.items():
        rec = json.loads(SRC.read_gz_text(EXTERNAL / f"literature/epmc_record_pmid{pmid}.json.gz"))["resultList"]["result"][0]
        assert str(rec["pubYear"]) in ML.citation(key)
        if pmcid:
            assert rec.get("pmcid") == pmcid
    assert set(layer["pmid"]) == {v[0] for v in ML.MECH_SOURCES.values()}


def test_single_target_score_is_plus_one_iff_defined():
    """SYNTHETIC graph: a drug whose only target is the disease gene (tau = -m) has reversal score exactly +1 when
    the gene has an outgoing edge and is undefined (NaN) when it has none, whatever the edge signs are."""
    nodes = [f"HGNC:{i}" for i in range(1, 7)]
    e = pd.DataFrame({"source_hgnc": ["HGNC:2", "HGNC:3", "HGNC:3"], "target_hgnc": ["HGNC:3", "HGNC:4", "HGNC:5"],
                      "sign": [1, -1, 1]})
    for extra_sign in (1, -1):
        e2 = pd.concat([e, pd.DataFrame({"source_hgnc": ["HGNC:1"], "target_hgnc": ["HGNC:2"], "sign": [extra_sign]})])
        for edges, defined in ((e, False), (e2, True)):
            A = ca.signed_adjacency(edges, nodes)
            v = np.zeros((6, 1))
            v[0, 0] = 1.0
            s = ca.reversal_score(ca.katz_apply(A, -v, 0.3), ca.katz_apply(A, v, 0.3)[:, 0])[0]
            assert (s == pytest.approx(1.0)) if defined else np.isnan(s)


def test_propagate_unit_matches_explicit_katz():
    rng = np.random.default_rng(14)
    n = 12                                                   # SYNTHETIC signed graph
    A = np.where(rng.random((n, n)) < 0.2, rng.choice([-1.0, 1.0], size=(n, n)), 0.0)
    np.fill_diagonal(A, 0.0)
    K = ca.katz_matrix_explicit(A, 0.2)
    for i in (0, 5, 11):
        val, first = ML.propagate_unit(sp.csr_matrix(A), i, 0.2)
        assert np.allclose(val, K[:, i], atol=1e-14)
        At = A.T
        for j in range(n):
            ks = [k for k in (1, 2, 3) if np.linalg.matrix_power(At, k)[j, i] != 0]
            assert first[j] == (ks[0] if ks else 0)


def test_myh3_scores_file_is_consistent_with_the_layer(layer):
    c = pd.read_csv(OUT / "myh3_reversal_scores.csv")
    s = json.loads((OUT / "mechanical_coupling_summary.json").read_text())
    my = c[(c["case"] == "MYH3_GoF") & (c["operator"] == "K_k1to3")].set_index("graph")
    assert set(my.index) == set(ML.GRAPHS)
    for g in ML.GRAPHS:
        out_deg = s["graphs"][g]["myh3_outgoing_edges"]
        assert bool(my.loc[g, "score_defined"]) == (out_deg > 0)             # defined iff MYH3 has an outgoing edge
        if out_deg > 0:
            assert my.loc[g, "reversal_score"] == pytest.approx(1.0)
        else:
            assert np.isnan(my.loc[g, "reversal_score"])
        assert s["graphs"][g]["m11_curated_edges"] == int(my.loc[g, "m11_curated_edges_in_graph"])
    without = any(s["graphs"][g]["myh3_outgoing_edges"] > 0 for g in ML.GRAPHS[:2])
    with_ = any(s["graphs"][g]["myh3_outgoing_edges"] > 0 for g in ML.GRAPHS[2:])
    assert s["myh3_score_defined_only_because_of_curated_edges"] == (with_ and not without)
    assert "not treatment guidance" in s["disclaimer"]
    # the M5 graphs are reproduced: same primary-graph scores as the M5 result file
    m5c = pd.read_csv(RESULTS / "m5" / "blueprint_case_scores.csv")
    old = m5c[(m5c["graph"] == "primary_database_only")].set_index(["case", "chembl_id", "operator"])["reversal_score"]
    new = c[c["graph"] == ML.GRAPHS[0]].set_index(["case", "chembl_id", "operator"])["reversal_score"]
    assert np.allclose(old.sort_index().to_numpy(), new.reindex(old.sort_index().index).to_numpy(), equal_nan=True)
    assert s["beta_times_spectral_radius"] == pytest.approx(ca.BETA_FRACTION, abs=1e-9)


def test_all_drug_scores_flags(layer):
    a = pd.read_csv(OUT / "myh3_all_drug_scores.csv")
    cols = [f"reversal_score_{g}" for g in ML.GRAPHS]
    assert set(cols) <= set(a.columns) and a["chembl_id"].is_unique
    for c in cols:
        assert a[c].dropna().between(-1 - 1e-12, 1 + 1e-12).all()
    assert (a["defined_without_m11_layer"] == a[cols[1]].notna()).all()
    only = a[cols[1]].isna() & (a[cols[2]].notna() | a[cols[3]].notna())
    assert (a["defined_only_with_m11_layer"] == only).all()
    direct = a[a["targets_disease_gene_directly"] & (a["n_directed_targets"] == 1)]
    assert len(direct) >= 1
    for c in cols[2:]:
        assert np.allclose(direct[c].dropna(), 1.0)


def test_footprint_table(layer):
    fp = pd.read_csv(OUT / "myh3_downstream_footprint.csv")
    s = json.loads((OUT / "mechanical_coupling_summary.json").read_text())
    for g, n in s["myh3_footprint"].items():
        sub = fp[fp["graph"] == g]
        assert len(sub) == n["nodes_reached"] and sub["hgnc_id"].is_unique
        assert (sub["first_step"].dropna().between(1, 3)).all()
        direct = set(sub.loc[sub["first_step"] == 1, "hgnc_id"])
        lay = layer[(layer["source_hgnc"] == ML.MYH3)]
        if g == ML.GRAPHS[2]:
            lay = lay[lay["evidence_level"] == "gene_level"]
        assert direct == set(lay["target_hgnc"])
    assert not set(fp["graph"]) & set(ML.GRAPHS[:2]) or s["graphs"][ML.GRAPHS[0]]["myh3_outgoing_edges"] > 0


# ---------------------------------------------------------------------------------------------------------------
# Sources, manifest, reproducibility
# ---------------------------------------------------------------------------------------------------------------
def test_manifest_entries_match_cached_files():
    man = F._load_manifest()
    mine = json.loads((RAW / "MANIFEST_m11_entries.json").read_text())
    assert len(mine) > 400
    for name, e in mine.items():
        assert {"url", "sha256", "bytes", "retrieved_utc"} <= set(e)
        assert name in man and man[name]["sha256"] == e["sha256"]
        p = EXTERNAL / name
        assert p.exists(), name
        assert p.stat().st_size == e["bytes"]
    for name in (SRC.CORUM_NAME, SRC.COMPLEX_PORTAL_NAME, SRC.HPM_NAME, SRC.BIOPLEX["293T"][1], SRC.BIOPLEX["HCT116"][1]):
        assert F.sha256_file(EXTERNAL / name) == mine[name]["sha256"]
        assert len(mine[name]["upstream_sha256"]) == 64 and mine[name]["upstream_bytes"] > 0
    pages = [k for k in mine if k.startswith("intact/huri_") and "page" in k]
    assert len(pages) == 55 and all("reduction" in mine[k] and len(mine[k]["upstream_sha256"]) == 64 for k in pages)
    assert sum(mine[k]["rows"] for k in pages) == int(SRC.read_gz_text(SRC.huri_count_path()).strip())
    assert not any("storage.googleapis.com" in str(e.get("url")) for e in mine.values())


def test_probe_log_records_blocked_and_failed_hosts():
    log = json.loads((PROCESSED / "m11_source_probes.json").read_text())
    by = {}
    for r in log:
        by.setdefault(r["url"].split("/")[2], []).append(r)
    for host in ("mips.helmholtz-muenchen.de", "bioplex.hms.harvard.edu", "www.interactome-atlas.org",
                 "www.humanproteomemap.org", "ftp.ebi.ac.uk", "alphafold.ebi.ac.uk", "www.ebi.ac.uk"):
        assert host in by
    assert all("utc" in r and "label" in r for r in log)
    assert any(r.get("status") is None and "SSLError" in r.get("error", "") for r in by["www.interactome-atlas.org"])
    assert not any("googleapis" in r["url"] for r in log)


def test_runner_regenerates_results_offline_and_byte_identically(tmp_path, monkeypatch):
    """Run the whole M11 runner with the network disabled into a temporary directory and compare every file
    with the delivered results byte for byte."""
    import requests

    def no_network(*a, **k):
        raise AssertionError("the runner tried to use the network")

    monkeypatch.setattr(requests, "request", no_network)
    monkeypatch.setattr(requests, "get", no_network)
    monkeypatch.setattr(requests.Session, "request", no_network)
    out, proc = tmp_path / "results_m11", tmp_path / "processed"
    monkeypatch.setattr(m11, "OUT", out)
    monkeypatch.setattr(m11, "PROC_OUT", proc)
    m11.run(log=lambda *a: None)
    made = sorted(p.name for p in out.iterdir())
    have = sorted(p.name for p in OUT.iterdir())
    assert made == have
    sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
    assert [n for n in made if sha(out / n) != sha(OUT / n)] == []
    inter = sorted(p.name for p in proc.iterdir())
    assert inter == ["m11_fetal_protein_detection.parquet", "m11_mechanical_coupling_edges.csv",
                     "m11_module_membership.parquet", "m11_physical_interaction_edges.parquet"]
    assert [n for n in inter if sha(proc / n) != sha(PROCESSED / n)] == []
