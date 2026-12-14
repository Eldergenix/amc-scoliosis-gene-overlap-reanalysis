"""M2 gate: persistent homology (metrics, diagrams, statistics, nulls, generators) and finite-field
polynomial dynamical systems (polynomial form, Groebner vs enumeration, basins, control), plus the
schemas of every file in results/m2/. Empirical outcomes are NOT asserted here; the single target is
recorded as met/unmet in results/m2/m2_targets.json.

Fixtures named ``synthetic_*`` are SYNTHETIC unit-test data and are never written to results/."""
import itertools
import json
import re

import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp
import sympy as sy
from scipy.linalg import expm
from scipy.spatial.distance import pdist, squareform

from amc_sc import RAW, RESULTS, SEED
from amc_sc import diffusion as DF
from amc_sc import literature as LT
from amc_sc import m2 as M2
from amc_sc import network as NW
from amc_sc import pds as P
from amc_sc import topology as T

OUT = RESULTS / "m2"
TOL = 1e-9


# ------------------------------------------------------------------ fixtures
@pytest.fixture(scope="module")
def net():
    nodes, W = NW.load_network(M2.PRIMARY)
    _, L = NW.normalized_operators(W)
    part = nodes["partition"].to_numpy()
    pos, neg = np.where(part == M2.SETS[0])[0], np.where(part == M2.SETS[1])[0]
    return {"nodes": nodes, "W": W, "L": L, "pos": pos, "neg": neg, "amc": np.r_[pos, neg],
            "lp": np.arange(len(pos)), "ln": len(pos) + np.arange(len(neg))}


@pytest.fixture(scope="module")
def d_diff(net):
    """Diffusion distance (t = 2) among the 422 in-network AMC genes."""
    return T.diffusion_distance(T.heat_columns(net["L"], net["amc"], M2.HEAT_T_PRIMARY))


@pytest.fixture(scope="module")
def d_sp(net):
    rows = T.shortest_path_rows(T.edge_length_graph(net["W"]), net["amc"])
    return T.symmetrize(rows[:, net["amc"]])


@pytest.fixture(scope="module")
def summary():
    return json.loads((OUT / "persistent_homology_summary.json").read_text())


@pytest.fixture(scope="module")
def pds_results():
    return json.loads((OUT / "pds_attractors_and_control.json").read_text())


@pytest.fixture(scope="module")
def models():
    return {m.model_id: m for m in P.all_models()}


def synthetic_graph(n=40, p=0.15, seed=0):
    """SYNTHETIC weighted connected graph with weights in (0, 1)."""
    rng = np.random.default_rng(seed)
    A = np.triu((rng.random((n, n)) < p) * rng.uniform(0.1, 0.9, (n, n)), 1)
    A[np.arange(n - 1), np.arange(1, n)] = 0.5
    return sp.csr_matrix(A + A.T)


def synthetic_circle(n=60, seed=1):
    """SYNTHETIC points on the unit circle with jittered angles (Euclidean distances)."""
    rng = np.random.default_rng(seed)
    ang = np.sort(2 * np.pi * (np.arange(n) + rng.uniform(-0.2, 0.2, n)) / n)
    return squareform(pdist(np.c_[np.cos(ang), np.sin(ang)]))


def synthetic_tree_metric(n=60, seed=2):
    """SYNTHETIC path metric of a random tree with random positive edge lengths."""
    from scipy.sparse.csgraph import dijkstra
    rng = np.random.default_rng(seed)
    parent = np.array([rng.integers(0, i) for i in range(1, n)])
    w = rng.uniform(0.5, 2.0, n - 1)
    A = sp.coo_matrix((w, (np.arange(1, n), parent)), shape=(n, n)).tocsr()
    return T.symmetrize(dijkstra(A, directed=False))


def triangle_violation(D):
    """Largest D[i,k] - (D[i,j] + D[j,k]) over all triples."""
    worst = -np.inf
    for j in range(len(D)):
        worst = max(worst, float((D - (D[:, [j]] + D[[j], :])).max()))
    return worst


# ------------------------------------------------------------------ distances
def test_heat_columns_match_dense_expm_and_gram_distance():
    W = synthetic_graph()
    _, L = NW.normalized_operators(W)
    idx = np.arange(0, 40, 3)
    H = T.heat_columns(L, idx, 2.0, chunk=5)
    He = expm(-2.0 * L.toarray())[:, idx]
    assert np.abs(H - He).max() < 1e-10
    D = T.diffusion_distance(H)
    assert np.abs(D - squareform(pdist(He.T))).max() < 1e-8          # Gram form = direct column differences
    full = expm(-2.0 * L.toarray())
    assert np.abs(full - full.T).max() < 1e-12                       # kernel symmetric: rows = columns


def test_diffusion_distance_is_a_metric(d_diff):
    D = d_diff
    assert D.shape == (422, 422)
    assert np.array_equal(D, D.T) and (np.diag(D) == 0).all() and (D >= 0).all()
    assert (D[np.triu_indices(len(D), 1)] > 0).all()                 # distinct genes are separated
    assert triangle_violation(D) < TOL


def test_gram_shortcut_equals_column_distance_on_real_network(net):
    idx = net["amc"][:40]
    H = T.heat_columns(net["L"], idx, M2.HEAT_T_PRIMARY)
    assert np.abs(H[idx] - H[idx].T).max() < 1e-12                   # symmetric kernel block
    assert np.abs(T.diffusion_distance(H) - squareform(pdist(H.T))).max() < 1e-9


def test_shortest_path_distance_is_a_metric(net, d_sp):
    G = T.edge_length_graph(net["W"])
    assert (G.data > 0).all()
    D = d_sp
    assert np.array_equal(D, D.T) and (np.diag(D) == 0).all() and np.isfinite(D).all()
    assert (D[np.triu_indices(len(D), 1)] > 0).all()
    assert triangle_violation(D) < TOL
    with pytest.raises(ValueError):
        T.edge_length_graph(sp.csr_matrix(np.array([[0, 1.0], [1.0, 0]])))


# ------------------------------------------------------------------ persistence invariants
@pytest.mark.parametrize("which", ["diff", "sp"])
def test_h0_bars_and_birth_death_order(net, d_diff, d_sp, which):
    D = d_diff if which == "diff" else d_sp
    for loc in (net["lp"], net["ln"]):
        dg = T.rips(D[np.ix_(loc, loc)], 1)
        n = len(loc)
        assert len(T.finite_bars(dg[0])) == n - 1 and np.isinf(dg[0][:, 1]).sum() == 1
        assert (dg[0][:, 0] == 0).all()
        for d in dg:
            assert (d[:, 0] <= d[:, 1]).all()


def test_stored_diagrams_invariants(summary):
    d = pd.read_parquet(OUT / "persistence_diagrams.parquet")
    assert (d["birth"] <= d["death"]).all() and (d["birth"] >= 0).all()
    for (cfg, gs), g in d[d["dim"] == 0].groupby(["configuration", "gene_set"]):
        n = summary["set_sizes"][gs]
        assert np.isinf(g["death"]).sum() == 1 and np.isfinite(g["death"]).sum() == n - 1
    assert not np.isinf(d.loc[d["dim"] > 0, "death"]).any()          # Rips complex of a finite metric is a cone at large scale


def test_betti_curves(summary, d_diff, net):
    b = pd.read_csv(OUT / "betti_curves.csv")
    for (cfg, gs), g in b[b["dim"] == 0].groupby(["configuration", "gene_set"]):
        g = g.sort_values("epsilon")
        assert g["betti"].iloc[0] == summary["set_sizes"][gs] and g["betti"].iloc[-1] == 1
        assert (np.diff(g["betti"]) <= 0).all()
        assert g["epsilon"].iloc[0] == 0
    for (cfg,), g in b.groupby(["configuration"]):                   # common grid within a configuration
        grids = [tuple(x.sort_values("epsilon")["epsilon"]) for _, x in g.groupby(["gene_set", "dim"])]
        assert len(set(grids)) == 1 and len(grids[0]) == T.N_GRID
    # recomputation for the primary configuration
    dg = T.rips(d_diff[np.ix_(net["lp"], net["lp"])], 1)
    g = b[(b["configuration"] == "diffusion_t2") & (b["gene_set"] == M2.SETS[0]) & (b["dim"] == 1)].sort_values("epsilon")
    assert np.array_equal(T.betti_curve(dg[1], g["epsilon"].to_numpy()), g["betti"].to_numpy())


def test_statistics_on_hand_made_diagrams():
    dg = np.array([[0.0, 1.0], [0.5, 1.5], [0.0, np.inf]])
    assert T.total_persistence(dg) == pytest.approx(2.0)
    assert T.persistence_entropy(dg) == pytest.approx(np.log(2))
    assert T.persistence_entropy(np.array([[0.0, 3.0]])) == 0.0
    assert T.persistence_entropy(np.zeros((0, 2))) == 0.0 and T.total_persistence(np.zeros((0, 2))) == 0.0
    grid = np.array([0.0, 0.25, 0.75, 1.0, 1.25, 2.0])
    assert T.betti_curve(dg, grid).tolist() == [2, 2, 3, 2, 2, 1]
    one, empty = np.array([[0.0, 1.0]]), np.zeros((0, 2))
    for q in (1, 2):
        assert T.wasserstein(one, one, q) == pytest.approx(0.0)
        assert T.wasserstein(one, empty, q) == pytest.approx(1 / np.sqrt(2))
        assert T.wasserstein(empty, empty, q) == 0.0
    a, b = np.array([[0.0, 1.0], [0.2, 0.9]]), np.array([[0.1, 1.2]])
    assert T.wasserstein(a, b, 2) == pytest.approx(T.wasserstein(b, a, 2))


def test_wasserstein_matches_persim(d_diff, net):
    import warnings
    import persim
    rng = np.random.default_rng(3)
    cases = []
    for _ in range(5):                                               # SYNTHETIC random diagrams
        b1, b2 = rng.random(7), rng.random(4)
        cases.append((np.c_[b1, b1 + rng.random(7)], np.c_[b2, b2 + rng.random(4)]))
    dp = T.rips(d_diff[np.ix_(net["lp"], net["lp"])], 1)
    dn = T.rips(d_diff[np.ix_(net["ln"], net["ln"])], 1)
    cases += [(T.finite_bars(dp[0]), T.finite_bars(dn[0])), (dp[1], dn[1])]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for a, b in cases:
            assert T.wasserstein(a, b, 1) == pytest.approx(persim.wasserstein(a, b), rel=1e-9, abs=1e-12)


def test_synthetic_circle_has_one_dominant_h1_class():
    D = synthetic_circle()
    dg = T.rips(D, 1)
    l = np.sort(T.lifetimes(dg[1]))[::-1]
    assert len(l) >= 1 and l[0] > 1.0
    assert l[0] > 20 * (l[1] if len(l) > 1 else 0.0)                  # one dominant loop
    top = dg[1][np.argmax(dg[1][:, 1] - dg[1][:, 0])]
    assert top[1] == pytest.approx(np.sqrt(3), abs=0.1)              # circle fills in near the inscribed triangle side
    st = T.diagram_statistics(dg, D)
    assert st["h1_total_persistence"] == pytest.approx(l.sum()) and st["h1_max_persistence"] == pytest.approx(l[0])
    assert st["h1_entropy"] < 0.3
    gen = T.h1_generators(D, dg[1], top=1)[0]
    assert sorted(gen["cycle"]) == list(range(len(D)))               # the loop runs once round the circle
    assert gen["persistence"] == pytest.approx(l[0])


def test_synthetic_tree_metric_has_no_h1():
    D = synthetic_tree_metric()
    assert triangle_violation(D) < TOL
    dg = T.rips(D, 1)
    assert len(T.finite_bars(dg[0])) == len(D) - 1
    assert T.total_persistence(dg[1]) < 1e-6 and (T.lifetimes(dg[1]) < 1e-6).all()
    st = T.diagram_statistics(dg, D)
    assert st["h1_total_persistence"] < 1e-6 and st["h1_max_persistence"] < 1e-6


# ------------------------------------------------------------------ nulls
def test_empirical_p_definition():
    null = np.arange(10.0)
    r = T.empirical_p(null, 9.5)
    assert r["p_upper"] == pytest.approx(1 / 11) and r["p_lower"] == pytest.approx(1.0)
    r = T.empirical_p(null, -1.0)
    assert r["p_upper"] == pytest.approx(1.0) and r["p_lower"] == pytest.approx(1 / 11)
    r = T.empirical_p(null, 4.0)
    assert r["p_upper"] == pytest.approx(7 / 11) and r["p_lower"] == pytest.approx(6 / 11)


def test_null_constructions_preserve_size_and_degree_bins(net):
    deg = net["nodes"]["degree"].to_numpy()
    cb = DF.degree_bins(deg[net["amc"]], T.N_CONTRAST_BINS)
    pp, pn = DF.permute_labels_within_bins(np.random.default_rng(SEED), cb, net["lp"], net["ln"], 20)
    pp2, _ = DF.permute_labels_within_bins(np.random.default_rng(SEED), cb, net["lp"], net["ln"], 20)
    ref = np.bincount(cb[net["lp"]], minlength=cb.max() + 1)
    for a, b, a2 in zip(pp, pn, pp2):
        assert len(a) == len(net["lp"]) and len(b) == len(net["ln"]) and not set(a) & set(b)
        assert np.array_equal(np.bincount(cb[a], minlength=cb.max() + 1), ref)
        assert np.array_equal(a, a2)                                 # reproducible under the seed
    assert any(not np.array_equal(np.sort(a), net["lp"]) for a in pp)
    gb = DF.degree_bins(deg, T.N_BACKGROUND_BINS)
    sets = DF.matched_random_sets(np.random.default_rng(SEED), gb, net["pos"], 5)
    refg = np.bincount(gb[net["pos"]], minlength=gb.max() + 1)
    for s_ in sets:
        assert len(set(s_)) == len(net["pos"])
        assert np.array_equal(np.bincount(gb[s_], minlength=gb.max() + 1), refg)


def test_contrast_statistic_is_seeded_and_antisymmetric_parts(d_diff, net):
    a = T.contrast_statistics(d_diff, net["lp"], net["ln"], T.task_rng(T.STREAM_OBSERVED, 0), 1)
    b = T.contrast_statistics(d_diff, net["lp"], net["ln"], T.task_rng(T.STREAM_OBSERVED, 0), 1)
    assert a == b
    c = T.contrast_statistics(d_diff, net["ln"], net["lp"], T.task_rng(T.STREAM_OBSERVED, 0), 1)
    assert c["full_diff_h1_total_persistence"] == pytest.approx(-a["full_diff_h1_total_persistence"])
    assert c["full_w2_h1"] == pytest.approx(a["full_w2_h1"])
    assert a["sub_diff_h0_n_bars"] == 0                              # equal-size comparison
    # equal sizes: the subsampled statistic reduces to the full one
    e = T.contrast_statistics(d_diff, net["lp"][:50], net["ln"][:50], T.task_rng(T.STREAM_OBSERVED, 0), 1)
    assert e["sub_diff_h1_total_persistence"] == pytest.approx(e["full_diff_h1_total_persistence"])


def test_observed_statistics_and_null_draws_reproduce(d_diff, net, summary):
    cfg = summary["configurations"]["diffusion_t2"]
    obs = T.contrast_statistics(d_diff, net["lp"], net["ln"], T.task_rng(T.STREAM_OBSERVED, 0), 2)
    for k, v in obs.items():
        assert cfg["contrast"][k]["observed"] == pytest.approx(v, rel=1e-6, abs=1e-9), k
    for sname, loc in ((M2.SETS[0], net["lp"]), (M2.SETS[1], net["ln"])):
        Ds = d_diff[np.ix_(loc, loc)]
        st = T.diagram_statistics(T.rips(Ds, 2), Ds)
        for k, v in st.items():
            assert cfg["sets"][sname]["observed"][k] == pytest.approx(v, rel=1e-6, abs=1e-9), k
    # first permutations of the stored contrast null, serial and parallel
    deg = net["nodes"]["degree"].to_numpy()
    cb = DF.degree_bins(deg[net["amc"]], T.N_CONTRAST_BINS)
    pp, pn = DF.permute_labels_within_bins(np.random.default_rng(SEED), cb, net["lp"], net["ln"], 4)
    r1 = T.contrast_null(d_diff, pp, pn, 2, n_jobs=1)
    r2 = T.contrast_null(d_diff, pp, pn, 2, n_jobs=2)
    assert r1 == r2
    draws = pd.read_parquet(OUT / "ph_contrast_null_draws.parquet")
    draws = draws[draws["configuration"] == "diffusion_t2"]
    for b, r in enumerate(r1):
        st = draws[draws["draw"] == b].set_index("statistic")["value"]
        for k, v in r.items():
            assert st[k] == pytest.approx(v, rel=1e-6, abs=1e-9), (b, k)


def test_stored_p_values_follow_from_stored_draws(summary):
    cd = pd.read_parquet(OUT / "ph_contrast_null_draws.parquet")
    bd = pd.read_parquet(OUT / "ph_background_null_draws.parquet")
    B = summary["B"]
    n_checked = 0
    for name, cfg in summary["configurations"].items():
        for k, r in cfg["contrast"].items():
            null = cd[(cd["configuration"] == name) & (cd["statistic"] == k)]["value"].to_numpy()
            assert len(null) == B == r["B"]
            e = T.empirical_p(null, r["observed"])
            assert e["p_upper"] == pytest.approx(r["p_upper"]) and e["p_lower"] == pytest.approx(r["p_lower"])
            assert 0 < r["p_upper"] <= 1 and 0 < r["p_lower"] <= 1 and r["p_upper"] >= 1 / (B + 1)
            n_checked += 1
        for sname, sv in cfg["sets"].items():
            for k, r in sv.get("background_null", {}).items():
                null = bd[(bd["configuration"] == name) & (bd["gene_set"] == sname) & (bd["statistic"] == k)]["value"]
                e = T.empirical_p(null.to_numpy(), r["observed"])
                assert len(null) == B and e["p_upper"] == pytest.approx(r["p_upper"])
                assert 0 < r["p_upper"] <= 1 and 0 < r["p_lower"] <= 1
                n_checked += 1
    assert n_checked > 100
    assert set(summary["primary_configurations"]) == {"diffusion_t2", "shortest_path"}
    for name in summary["primary_configurations"]:
        for sname in M2.SETS:
            assert "background_null" in summary["configurations"][name]["sets"][sname]


def test_generators_are_valid_cycles(d_diff, d_sp, net):
    g = json.loads((OUT / "h1_generators.json").read_text())
    assert "not unique" in g["non_uniqueness"] and g["gene_set"] == M2.SETS[0]
    sym = net["nodes"]["symbol"].to_numpy()
    inter = set(sym[net["pos"]])
    for cfg_name, D in (("diffusion_t2", d_diff), ("shortest_path", d_sp)):
        Dp = D[np.ix_(net["lp"], net["lp"])]
        gens = [x for x in g["generators"] if x["configuration"] == cfg_name]
        assert 1 <= len(gens) <= M2.TOP_GENERATORS
        pers = [x["persistence"] for x in gens]
        assert pers == sorted(pers, reverse=True)
        ref = T.h1_generators(Dp, T.rips(Dp, 1)[1], M2.TOP_GENERATORS)
        for x, r in zip(gens, ref):
            cyc = x["local_indices"]
            assert cyc == r["cycle"] and x["birth"] == pytest.approx(r["birth"])
            assert len(cyc) >= 3 and len(set(cyc)) == len(cyc) and set(x["cycle_symbols"]) <= inter
            assert [sym[net["pos"][i]] for i in cyc] == x["cycle_symbols"]
            closing = np.float32(Dp[cyc[-1], cyc[0]])
            assert float(closing) == pytest.approx(x["birth"], rel=1e-6)   # the birth edge closes the loop
            for u, v in zip(cyc[:-1], cyc[1:]):
                assert np.float32(Dp[u, v]) < np.float32(x["birth"])       # all other edges entered earlier
            assert x["death"] > x["birth"] and 0 <= x["n_direct_network_edges"] <= x["n_cycle_edges"]


# ------------------------------------------------------------------ PDS: model definitions
def test_edge_table_is_traceable():
    text = re.sub(r"\s+", " ", (RAW / "latypova_2021_fulltext_pmc.txt").read_text())
    ev = pd.read_csv(OUT / "pds_edge_evidence.csv", keep_default_na=False)
    assert len(ev) == len(P.EDGES)
    for e in P.EDGES:
        module, src, tgt, sign, wirings, passage, keys, level, statement, conf = e
        assert sign in (1, -1) and conf in ("high", "medium", "low") and len(statement) > 20
        assert set(wirings.split("|")) <= {"literature", "blueprint"} and "literature" in wirings
        if passage:
            assert re.sub(r"\s+", " ", passage) in text, passage      # verbatim passage of the paper's text
        for k in keys.split("|"):
            rec = LT.record(k)                                         # cached Europe PMC record
            assert rec["doi"].lower() == LT.PAPERS[k].lower() and rec["pmid"] and rec["abstract"]
        assert len(keys.split("|")) == len(level.split("|"))
        assert set(level.split("|")) <= {"abstract", "full text"}
    assert ((ev["latypova_passage"] != "") | (ev["primary_pmid"] != "")).all()
    assert (ev["primary_pmid"].str.len() > 0).all() and (ev["primary_doi"].str.len() > 0).all()


def test_models_cover_both_modules_fields_forms_and_wirings(models):
    assert len(models) == 16
    assert {(m.module, m.wiring, m.form, m.p) for m in models.values()} == set(itertools.product(
        P.NODE_ORDER, ("literature", "blueprint"), ("A", "B"), (3, 2)))
    assert sum(m.primary for m in models.values()) == 2
    for m in models.values():
        assert set(m.readouts) <= set(m.nodes) and not set(m.readouts) & set(m.inputs)
        assert set(m.regulators) | set(m.inputs) == set(m.nodes)
        edges = {(r, t, s) for t, rs in m.regulators.items() for r, s in rs}
        table = {(e[1], e[2], e[3]) for e in P.EDGES if e[0] == m.module and m.wiring in e[4].split("|")}
        assert edges == table                                          # every model edge is in the evidence table


def test_update_rules_respect_edge_signs(models):
    """Each update function is monotone in every regulator in the direction of the edge sign, and
    depends on it."""
    for m in models.values():
        for tgt, regs in m.regulators.items():
            names = [r for r, _ in regs]
            combos = np.array(list(itertools.product(range(m.p), repeat=len(names))))
            vals = np.asarray(m.evaluate(tgt, {r: combos[:, j] for j, r in enumerate(names)})).astype(int)
            assert vals.min() >= 0 and vals.max() <= m.p - 1
            lut = {tuple(c): v for c, v in zip(combos, vals)}
            for j, (r, sgn) in enumerate(regs):
                diffs = []
                for c in combos:
                    if c[j] + 1 < m.p:
                        c2 = c.copy()
                        c2[j] += 1
                        diffs.append(lut[tuple(c2)] - lut[tuple(c)])
                diffs = np.array(diffs) * sgn
                assert (diffs >= 0).all() and (diffs > 0).any(), (m.model_id, tgt, r)


def test_polynomials_reproduce_update_functions(models):
    for m in models.values():
        syms = {v: sy.Symbol(v) for v in m.nodes}
        for tgt, regs in m.regulators.items():
            names = [r for r, _ in regs]
            poly = P.polynomial(m, tgt, syms)
            for c in itertools.product(range(m.p), repeat=len(names)):
                want = int(m.evaluate(tgt, dict(zip(names, c))))
                got = int(poly.eval(dict(zip([syms[r] for r in names], c)))) % m.p
                assert got == want, (m.model_id, tgt, c)


def test_wild_type_f3_is_all_ones_where_fixed(pds_results):
    for m in pds_results["models"]:
        if m["p"] == 3 and m["healthy_attractor"] is not None:
            assert set(m["healthy_attractor"]["state"].values()) == {1}


# ------------------------------------------------------------------ PDS: fixed points, attractors, basins
def _systems(m):
    yield "unclamped", m["unclamped"]
    yield "wild_type", m["wild_type"]
    for mu in m["mutants"]:
        yield mu["name"], mu


def test_every_fixed_point_satisfies_the_polynomial_system(pds_results, models):
    n_fp = 0
    for m in pds_results["models"]:
        model = models[m["model_id"]]
        syms = {v: sy.Symbol(v) for v in model.nodes}
        polys = {v: P.polynomial(model, v, syms) for v in model.regulators}
        for name, s_ in _systems(m):
            for x in s_["fixed_points_groebner"]:
                st = dict(zip(model.nodes, x))
                for v in model.nodes:
                    if v in s_["clamps"]:
                        assert st[v] == s_["clamps"][v]
                    elif v in polys:
                        regs = [r for r, _ in model.regulators[v]]
                        fx = int(polys[v].eval({syms[r]: st[r] for r in regs})) % model.p
                        assert fx == st[v], (m["model_id"], name, v)       # f(x*) = x* mod p
                n_fp += 1
    assert n_fp > 100


def test_groebner_and_enumeration_agree_in_stored_results(pds_results):
    for m in pds_results["models"]:
        for name, s_ in _systems(m):
            assert s_["fixed_points_groebner"] == s_["fixed_points_enumeration"], (m["model_id"], name)
            assert s_["n_standard_monomials"] == len(s_["fixed_points_groebner"])
            assert s_["groebner_equals_enumeration"] is True
            assert s_["n_fixed_points"] == len(s_["fixed_points_enumeration"])


@pytest.mark.parametrize("model_id", ["myogenesis|literature|A|F3", "chondro_ossification|literature|A|F3",
                                      "chondro_ossification|literature|A|F2", "myogenesis|blueprint|B|F2",
                                      "chondro_ossification|literature|B|F3"])
def test_groebner_and_enumeration_agree_when_recomputed(models, pds_results, model_id):
    model = models[model_id]
    stored = next(m for m in pds_results["models"] if m["model_id"] == model_id)
    systems = [(None, stored["unclamped"]), (model.wt_inputs, stored["wild_type"])]
    mu = stored["mutants"][0]
    systems.append((mu["clamps"], mu))
    for clamps, s_ in systems:
        gb = P.groebner_fixed_points(model, clamps)
        en = P.analyse(model, clamps)
        assert gb["fixed_points"] == en["fixed_points_enumeration"] == s_["fixed_points_groebner"]
        assert gb["n_standard_monomials"] == len(gb["fixed_points"])
        T_ = P.transition(model, clamps)
        fixed = np.where(T_ == np.arange(len(T_)))[0]                   # third, direct count
        assert sorted(P.decode(model, int(i)) for i in fixed) == gb["fixed_points"]


def test_basins_partition_the_state_space(pds_results, models):
    for m in pds_results["models"]:
        model = models[m["model_id"]]
        N = model.p ** len(model.nodes)
        for name, s_ in _systems(m):
            assert s_["n_states"] == N
            assert sum(a["basin_size"] for a in s_["attractors"]) == N, (m["model_id"], name)
            assert sum(a["basin_fraction"] for a in s_["attractors"]) == pytest.approx(1.0)
            assert sum(s_["basin_fraction_by_readout"].values()) == pytest.approx(1.0)
            T_ = P.transition(model, s_["clamps"])
            enc = lambda st: sum(int(x) * model.p ** i for i, x in enumerate(st))
            for a in s_["attractors"]:
                idx = [enc(st) for st in a["states"]]
                assert a["length"] == len(idx) and a["basin_size"] >= len(idx)
                assert a["type"] == ("fixed_point" if len(idx) == 1 else "limit_cycle")
                for u, v in zip(idx, idx[1:] + idx[:1]):
                    assert T_[u] == v                                   # the attractor is invariant
                assert a["readout"] == P.readout_name(model, a["states"])


def test_synthetic_toy_system_with_known_attractors():
    """SYNTHETIC two-node swap x' = y, y' = x over F2 and F3."""
    for p in (2, 3):
        toy = P.Model("synthetic", "toy", "B", p, ["x", "y"], {"x": [("y", 1)], "y": [("x", 1)]})
        res = P.analyse(toy)
        gb = P.groebner_fixed_points(toy)
        assert gb["fixed_points"] == [[v, v] for v in range(p)] == res["fixed_points_enumeration"]
        assert gb["n_standard_monomials"] == p
        assert res["n_limit_cycles"] == p * (p - 1) // 2
        assert all(a["basin_size"] == a["length"] for a in res["attractors"])
        assert sum(a["basin_size"] for a in res["attractors"]) == p ** 2
        asy = P.asynchronous_attractors(toy, {})
        assert asy["fixed_points"] == gb["fixed_points"]
    # negative feedback loop of length one over F2 has no fixed point: ideal = (1)
    osc = P.Model("synthetic", "toy", "B", 2, ["x"], {"x": [("x", -1)]})
    assert P.groebner_fixed_points(osc) == {"fixed_points": [], "n_standard_monomials": 0, "basis_size": 1}
    assert P.analyse(osc)["n_limit_cycles"] == 1


def test_asynchronous_fixed_points_equal_synchronous_ones(pds_results):
    for m in pds_results["models"]:
        for name, s_ in _systems(m):
            if name == "unclamped":
                continue
            a = s_["asynchronous"]
            assert a["fixed_points"] == s_["fixed_points_enumeration"]
            assert a["n_attractors"] == len(a["fixed_points"]) + a["n_complex_attractors"] >= 1


# ------------------------------------------------------------------ PDS: control
def test_interventions_restore_the_healthy_readout_and_are_minimal(pds_results, models):
    n_sets = n_none = 0
    for m in pds_results["models"]:
        model = models[m["model_id"]]
        if m["healthy_attractor"] is None:
            assert all(mu["control"]["defined"] is False for mu in m["mutants"])
            continue
        healthy = {r: m["healthy_attractor"]["state"][r] for r in model.readouts}
        for mu in m["mutants"]:
            c = mu["control"]
            mut = P.parse_clamp(mu["name"])
            base = {**model.wt_inputs, **mut}
            assert not set(c["candidate_nodes"]) & (set(mut) | set(model.readouts))
            if c["none_found"]:
                assert c["minimal_sets"] == [] and c["searched_up_to_size"] == P.MAX_INTERVENTION_SIZE
                assert not P.reaches_healthy(model, base, healthy, full_space=True)
                n_none += 1
                continue
            assert len(c["minimal_sets"]) >= 1
            for s_ in c["minimal_sets"]:
                iv = s_["clamps"]
                assert len(iv) == c["minimal_size"] and set(iv) <= set(c["candidate_nodes"])
                # every one of the p^n initial states reaches a fixed point with the healthy readout
                assert P.reaches_healthy(model, {**base, **iv}, healthy, full_space=True)
                res = P.analyse(model, {**base, **iv})
                assert all(a["type"] == "fixed_point" for a in res["attractors"])
                assert set(res["basin_fraction_by_readout"]) == {m["healthy_attractor"]["readout"]}
                for k in range(len(iv)):                               # no proper subset works
                    for sub in itertools.combinations(iv, k):
                        assert not P.reaches_healthy(model, {**base, **{v: iv[v] for v in sub}}, healthy,
                                                     full_space=True)
                n_sets += 1
    assert n_sets > 50 and n_none > 5


@pytest.mark.parametrize("model_id", ["myogenesis|literature|A|F3", "chondro_ossification|literature|A|F3"])
def test_minimal_intervention_search_reproduces(models, pds_results, model_id):
    model = models[model_id]
    stored = next(m for m in pds_results["models"] if m["model_id"] == model_id)
    healthy = {r: stored["healthy_attractor"]["state"][r] for r in model.readouts}
    for mu in stored["mutants"]:
        c = P.minimal_interventions(model, P.parse_clamp(mu["name"]), healthy, stored["healthy_attractor"]["state"])
        assert c == mu["control"]


def test_reduced_state_space_shortcut_equals_full_enumeration(models):
    rng = np.random.default_rng(SEED)
    for model_id in ("chondro_ossification|blueprint|B|F3", "myogenesis|literature|B|F3",
                     "chondro_ossification|literature|A|F3"):
        model = models[model_id]
        healthy = {r: 1 for r in model.readouts}
        cand = [v for v in model.nodes if v not in model.readouts]
        seen = set()
        for _ in range(60):
            k = int(rng.integers(0, 4))
            nodes_ = rng.choice(cand, size=k, replace=False)
            clamps = {**model.wt_inputs, **{str(v): int(rng.integers(0, model.p)) for v in nodes_}}
            r = P.reaches_healthy(model, clamps, healthy)
            assert r == P.reaches_healthy(model, clamps, healthy, full_space=True)
            seen.add(r)
        assert seen == {True, False}


# ------------------------------------------------------------------ schemas and runner
def test_result_file_schemas(summary, pds_results):
    for k in ("network", "n_nodes", "set_sizes", "B", "seed", "subsample_size", "n_subsamples",
              "configurations", "primary_configurations", "target", "p_value_definition", "notes"):
        assert k in summary
    assert summary["B"] == M2.B_NULL and summary["seed"] == SEED
    assert set(summary["configurations"]) == {"diffusion_t2", "shortest_path", "diffusion_t0.5", "diffusion_t1"}
    for cfg in summary["configurations"].values():
        assert set(cfg["sets"]) == set(M2.SETS)
        for r in cfg["contrast"].values():
            assert set(r) == {"observed", "null_mean", "null_sd", "z", "p_upper", "p_lower", "B"}
        assert set(cfg["wasserstein_persim_order1"]) == {"h0", "h1"}
        assert cfg["contrast"]["full_w1_h1"]["observed"] == pytest.approx(cfg["wasserstein_persim_order1"]["h1"], rel=1e-6)
    d = pd.read_parquet(OUT / "persistence_diagrams.parquet")
    assert list(d.columns) == ["configuration", "metric", "t", "gene_set", "dim", "birth", "death", "persistence"]
    assert set(d["gene_set"]) == set(M2.SETS) and set(d["dim"]) <= {0, 1, 2}
    b = pd.read_csv(OUT / "betti_curves.csv")
    assert list(b.columns) == ["configuration", "metric", "t", "gene_set", "dim", "epsilon", "betti"]
    for f, cols in (("ph_contrast_null_draws.parquet", ["configuration", "draw", "statistic", "value"]),
                    ("ph_background_null_draws.parquet", ["configuration", "gene_set", "draw", "statistic", "value"])):
        assert list(pd.read_parquet(OUT / f).columns) == cols
    g = json.loads((OUT / "h1_generators.json").read_text())
    assert set(g) == {"gene_set", "method", "non_uniqueness", "interpretation", "generators"}
    for x in g["generators"]:
        assert {"configuration", "rank", "birth", "death", "persistence", "cycle_symbols", "cycle_hgnc_ids",
                "birth_edge_symbols", "n_direct_network_edges", "n_cycle_edges", "local_indices"} <= set(x)
        assert all(h.startswith("HGNC:") for h in x["cycle_hgnc_ids"])
    ev = pd.read_csv(OUT / "pds_edge_evidence.csv", keep_default_na=False)
    assert {"module", "source_node", "target_node", "sign", "evidence_source", "supporting_statement",
            "confidence"} <= set(ev.columns)
    assert set(ev["sign"]) <= {1, -1} and set(ev["confidence"]) <= {"high", "medium", "low"}
    assert set(ev["module"]) == set(P.NODE_ORDER)
    assert {"disclaimer", "conventions", "primary_model", "node_notes", "models", "summary"} <= set(pds_results)
    assert "logical consequences" in pds_results["disclaimer"] and "not empirical" in pds_results["disclaimer"]
    assert len(pds_results["models"]) == 16
    for m in pds_results["models"]:
        assert {"model_id", "module", "wiring", "form", "p", "primary", "nodes", "inputs", "readouts",
                "update_rules", "polynomials", "edges", "unclamped", "wild_type", "healthy_attractor",
                "mutants"} <= set(m)
        for mu in m["mutants"]:
            assert {"name", "clamps", "attractors", "basin_fraction_by_readout", "healthy_basin_fraction",
                    "control", "asynchronous"} <= set(mu)
            for a in mu["attractors"]:                                  # attractors named by readout state only
                assert all(r in a["readout"] for r in m["readouts"])


def test_targets_file_is_consistent(summary):
    t = json.loads((OUT / "m2_targets.json").read_text())
    assert set(t) == {M2.TARGET_NAME}
    rec = t[M2.TARGET_NAME]
    assert set(rec) == {"observed", "met"} and isinstance(rec["met"], bool)
    o = rec["observed"]
    c = summary["configurations"]["diffusion_t2"]["contrast"][M2.TARGET_STAT]
    assert o["p_one_sided"] == pytest.approx(c["p_upper"]) and o["alpha"] == M2.ALPHA
    assert o["difference_intersection_minus_amc_only"] == pytest.approx(c["observed"])
    assert rec["met"] == (o["p_one_sided"] < o["alpha"])                # recorded, not asserted as an outcome
    assert summary["target"]["supported"] == rec["met"]


def test_runner_is_importable():
    assert callable(M2.run) and callable(M2.compute_ph) and callable(P.run)
    assert M2.HEAT_T_PRIMARY == json.loads((RESULTS / "m1" / "m1_params.json").read_text())["heat_t"]
