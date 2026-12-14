"""M25 gate: signed pathway reasoning and cell-cell signalling.

Tests assert invariants, schemas, agreement with brute force / reference implementations and reproducibility.  They
never assert an empirical outcome.  Fixtures built in this file are SYNTHETIC and are never written to results/.
"""
import gzip
import hashlib
import itertools
import json

import networkx as nx
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp
from scipy import stats as st
from statsmodels.stats.contingency_tables import StratifiedTable
from statsmodels.stats.multitest import multipletests

from amc_sc import EXTERNAL, PROCESSED, RAW, REPO_ROOT, RESULTS
from amc_sc import firthx as FX
from amc_sc import ligrec as LR
from amc_sc import m25
from amc_sc import signreason as SR

OUT = RESULTS / "m25"


# ============================================================================================ SYNTHETIC fixtures
def synthetic_lr():
    """SYNTHETIC ligrecextra / intercell tables (invented accessions and genes)."""
    up2hgnc = {f"P{i}": f"HGNC:{i}" for i in range(1, 10)}
    coding = {f"HGNC:{i}" for i in range(1, 9)}                       # HGNC:9 is not protein-coding
    lig = pd.DataFrame({
        "source": ["P1", "P1", "P2", "P3", "COMPLEX:P1_P2", "P4", "P1", "P9", "P5", "PX"],
        "target": ["P5", "P5", "P6", "P6", "P6", "COMPLEX:P7_P8", "P1", "P5", "P6", "P5"],
        "sources": ["A;B", "C_A;A", "A", "A_x;A_y;B", "A;B", "A;B;C", "A;B", "A;B", "A;B", "A;B"]})
    ic = pd.DataFrame({
        "category": ["ligand", "ligand", "ligand", "receptor", "receptor", "ligand", "receptor", "ligand"],
        "scope": ["generic"] * 7 + ["specific"],
        "source": ["composite"] * 6 + ["resource_specific", "composite"],
        "entity_type": ["protein"] * 8,
        "uniprot": ["P1", "P2", "P3", "P5", "P6", "P4", "P7", "P5"]})
    return lig, ic, up2hgnc, coding


def synthetic_expression(seed=0, n_genes=40, cells=("a", "b", "c")):
    """SYNTHETIC fractions / expression and random pairs incl. complexes."""
    rng = np.random.default_rng(seed)
    genes = [f"HGNC:{i}" for i in range(n_genes)]
    frac = pd.DataFrame(rng.uniform(0, 0.3, (n_genes, len(cells))), index=genes, columns=list(cells))
    expr = frac * 3
    rows = set()
    while len(rows) < 60:
        k1, k2 = rng.integers(1, 3), rng.integers(1, 3)
        g = rng.choice(n_genes, k1 + k2, replace=False)
        rows.add((tuple(sorted(genes[i] for i in g[:k1])), tuple(sorted(genes[i] for i in g[k1:]))))
    rows = sorted(rows)
    pairs = pd.DataFrame({"ligand": [r[0] for r in rows], "receptor": [r[1] for r in rows], "n_resources": 2,
                          "has_complex": False})
    return pairs, frac, expr


def synthetic_graph(seed, n=14, m=40):
    """SYNTHETIC random signed digraph."""
    rng = np.random.default_rng(seed)
    e = set()
    while len(e) < m:
        i, j = rng.integers(0, n, 2)
        if i != j:
            e.add((int(i), int(j)))
    e = sorted(e)
    return n, [(i, j, int(rng.choice([-1, 1]))) for i, j in e]


# ============================================================================================ ligand-receptor units
def test_n_resources_counts_primary_names():
    assert LR.n_resources("HPRD_LRdb;HPRD;LRdb") == 2
    assert LR.n_resources("CellPhoneDB") == 1
    assert LR.n_resources("A_x;A_y;A") == 1
    assert LR.n_resources("Ramilowski2015_Baccin2019;Baccin2019;KEGG-MEDICUS") == 3


def test_build_pairs_filters_synthetic():
    lig, ic, up, coding = synthetic_lr()
    P, c = LR.build_pairs(lig, ic, up, coding)
    got = {(l, r) for l, r in zip(P["ligand"], P["receptor"])}
    # P1->P5 (two rows collapse), P3->P6 has resources {A, B}; P2->P6 has one resource; complexes dropped;
    # P1->P1 shares a gene; P9 not coding; P5 is ligand only at scope 'specific'; PX unmapped
    assert got == {(("HGNC:1",), ("HGNC:5",)), (("HGNC:3",), ("HGNC:6",))}
    assert c["rows"] == 10 and c["pairs"] == 2 and c["rows_kept"] == 3
    assert c["dropped_complex_endpoint"] == 2 and c["dropped_unmapped_or_noncoding"] == 2
    assert c["dropped_role_filter"] == 2 and c["dropped_resources"] == 1 and c["dropped_shared_gene"] == 0
    assert sum(v for k, v in c.items() if k.startswith("dropped")) + c["rows_kept"] == c["rows"]
    P1, _ = LR.build_pairs(lig, ic, up, coding, min_resources=1)
    assert (("HGNC:2",), ("HGNC:6",)) in {(l, r) for l, r in zip(P1["ligand"], P1["receptor"])}
    Pc, cc = LR.build_pairs(lig, ic, up, coding, complexes=True)
    got_c = {(l, r) for l, r in zip(Pc["ligand"], Pc["receptor"])}
    assert (("HGNC:1", "HGNC:2"), ("HGNC:6",)) in got_c and (("HGNC:4",), ("HGNC:7", "HGNC:8")) in got_c
    Pn, cn = LR.build_pairs(lig, ic, up, coding, role_filter=False)
    assert cn["dropped_shared_gene"] == 1 and cn["dropped_role_filter"] == 0
    assert (("HGNC:5",), ("HGNC:6",)) in {(l, r) for l, r in zip(Pn["ligand"], Pn["receptor"])}
    assert (("HGNC:5",), ("HGNC:6",)) not in got


def test_restrict_to_atlas_synthetic():
    pairs, frac, _ = synthetic_expression()
    kept, n = LR.restrict_to_atlas(pairs, set(frac.index[:30]))
    assert n == len(pairs) - len(kept) and n > 0
    assert all(g in set(frac.index[:30]) for l, r in zip(kept["ligand"], kept["receptor"]) for g in l + r)


@pytest.mark.parametrize("seed,directions", [(0, "both"), (1, "forward"), (2, "reverse"), (3, "both")])
def test_gene_table_matches_brute_force_synthetic(seed, directions):
    pairs, frac, expr = synthetic_expression(seed)
    thr = 0.12
    cps = [("a", "b")] if seed < 3 else [("a", "b"), ("a", "c"), ("c", "b")]
    t = LR.gene_table(pairs, frac, expr, cps, thr, directions).set_index("hgnc_id")
    exp_y, lig, rec, partners = set(), set(), set(), {}
    for l, r in zip(pairs["ligand"], pairs["receptor"]):
        lig.update(l); rec.update(r)
        for g in l:
            partners.setdefault(g, set()).update(r)
        for g in r:
            partners.setdefault(g, set()).update(l)
        dirs = []
        for a, b in cps:
            if directions in ("both", "forward"):
                dirs.append((a, b))
            if directions in ("both", "reverse"):
                dirs.append((b, a))
        for x, y in dirs:
            if all(frac.at[g, x] >= thr for g in l) and all(frac.at[g, y] >= thr for g in r):
                exp_y.update(l); exp_y.update(r)
    assert set(t.index) == lig | rec
    assert set(t.index[t["y"] == 1]) == exp_y
    assert set(t.index[t["is_ligand"]]) == lig and set(t.index[t["is_receptor"]]) == rec
    assert all(t.at[g, "n_partners"] == len(partners[g]) for g in t.index)
    cells = sorted({c for p in cps for c in p})
    for c in cells:
        assert (t[f"ex_{c}"] == (frac.loc[t.index, c] >= thr)).all()
    assert (t["expressed_any"] == t[[f"ex_{c}" for c in cells]].any(axis=1)).all()
    assert not (t["y"].eq(1) & ~t["expressed_any"]).any()               # y = 1 requires own expression


def test_active_directions_columns_synthetic():
    pairs, frac, _ = synthetic_expression(5)
    act = LR.active_directions(pairs, frac, ["a", "b", "c"], 0.1)
    assert list(act.columns) == ["a->b", "a->c", "b->a", "b->c", "c->a", "c->b"]
    i = 7
    l, r = pairs["ligand"][i], pairs["receptor"][i]
    assert act["b->c"][i] == (all(frac.at[g, "b"] >= 0.1 for g in l) and all(frac.at[g, "c"] >= 0.1 for g in r))


def _synthetic_gene_table(seed=11, n=300):
    rng = np.random.default_rng(seed)
    t = pd.DataFrame({"hgnc_id": [f"HGNC:{i}" for i in range(n)]})
    t["role"] = rng.choice(["ligand", "receptor", "both"], n, p=[0.45, 0.45, 0.10])
    t["ex_a"] = rng.random(n) < 0.6
    t["ex_b"] = rng.random(n) < 0.6
    t["e_a"] = rng.gamma(2, 1, n)
    t["e_b"] = rng.gamma(2, 1, n)
    t["expressed_any"] = t["ex_a"] | t["ex_b"]
    t["amc"] = rng.random(n) < 0.15
    t["n_partners"] = rng.integers(1, 20, n)
    t["y"] = (rng.random(n) < 0.3 + 0.2 * t["amc"] + 0.2 * t["ex_b"]).astype(int) * t["expressed_any"]
    return t


def test_matched_design_and_reparametrisation_synthetic():
    t = _synthetic_gene_table()
    X = LR.matched_design(t, ["a", "b"])
    d = t.loc[X.index]
    assert d["expressed_any"].all() and len(X) == int(t["expressed_any"].sum())
    assert list(X.columns) == ["const", "amc", "role_receptor_only", "role_both", "pattern_second_only",
                               "pattern_both", "z_e_a", "z_e_b"]
    assert abs(X["z_e_a"].mean()) < 1e-12 and abs(X["z_e_a"].std(ddof=0) - 1) < 1e-12
    assert ((X["pattern_second_only"] == 1) == (~d["ex_a"] & d["ex_b"])).all()
    r1 = LR.firth_amc(X, d["y"].to_numpy(float))
    # the Jeffreys-penalized fit is invariant to a linear reparametrisation of the nuisance columns
    X2 = X.drop(columns=["pattern_second_only", "pattern_both"]).assign(ex_a=d["ex_a"].astype(float),
                                                                        ex_b=d["ex_b"].astype(float))
    r2 = LR.firth_amc(X2, d["y"].to_numpy(float))
    assert r1["odds_ratio"] == pytest.approx(r2["odds_ratio"], rel=1e-6)
    assert r1["p_two_sided"] == pytest.approx(r2["p_two_sided"], rel=1e-6)
    assert r1["ci95_low"] < r1["odds_ratio"] < r1["ci95_high"]
    # constant columns are dropped and listed
    t2 = t.assign(role="ligand")
    X3 = LR.matched_design(t2, ["a", "b"])
    assert X3.attrs["dropped"] == ["role_receptor_only", "role_both"] and "role_both" not in X3.columns
    # three cell types: expressed-indicators
    t3 = t.assign(ex_c=t["ex_a"], e_c=t["e_a"] * 2)
    X4 = LR.matched_design(t3, ["a", "b", "c"])
    assert {"ex_a", "ex_b", "ex_c", "z_e_c"} <= set(X4.columns) and "pattern_both" not in X4.columns
    # extra covariates are z-scored
    X5 = LR.matched_design(t, ["a", "b"], {"z_x": np.log2(1 + t["n_partners"].astype(float))})
    assert abs(X5["z_x"].mean()) < 1e-12


def test_one_sided_p_rule():
    assert LR.one_sided_p(0.04, 0.5) == pytest.approx(0.02)
    assert LR.one_sided_p(0.04, -0.5) == pytest.approx(0.98)
    assert LR.one_sided_p(1.0, 0.1) == pytest.approx(0.5)


def test_firth_2x2_matches_closed_form_synthetic():
    a = np.r_[np.ones(30), np.zeros(170)].astype(bool)
    y = np.r_[np.ones(12), np.zeros(18), np.ones(40), np.zeros(130)]
    X = pd.DataFrame({"const": 1.0, "amc": a.astype(float)})
    r = LR.firth_amc(X, y)
    assert r["p_two_sided"] == pytest.approx(float(FX.firth_2x2_plrt(12, 30, 40, 170)), rel=1e-6)
    assert r["odds_ratio"] == pytest.approx((12.5 / 18.5) / (40.5 / 130.5), rel=1e-6)   # Haldane-type estimate
    assert LR.counts_2x2(a, y) == {"n": 200, "n_amc": 30, "n_other": 170, "n_y1": 52, "n_amc_y1": 12,
                                   "n_other_y1": 40}


def test_mantel_haenszel_matches_statsmodels_synthetic():
    rng = np.random.default_rng(3)
    n = 400
    strata = rng.integers(0, 6, n).astype(str)
    a = rng.random(n) < 0.2
    y = rng.random(n) < (0.3 + 0.25 * a)
    a[strata == "5"] = False                                           # a stratum without exposed genes drops out
    r = LR.mantel_haenszel(a, y, strata)
    tabs = []
    for s in sorted(set(strata)):
        m = strata == s
        tb = np.array([[(a & y & m).sum(), (a & ~y & m).sum()], [(~a & y & m).sum(), (~a & ~y & m).sum()]], float)
        if tb.sum(axis=1).min() > 0 and tb.sum(axis=0).min() > 0:
            tabs.append(tb)
    ref = StratifiedTable(tabs)
    assert r["n_strata_used"] == len(tabs) == 5
    assert r["odds_ratio"] == pytest.approx(ref.oddsratio_pooled, rel=1e-10)
    lo, hi = ref.oddsratio_pooled_confint()
    assert r["ci95_low"] == pytest.approx(lo, rel=1e-8) and r["ci95_high"] == pytest.approx(hi, rel=1e-8)
    tn = ref.test_null_odds(correction=False)
    assert r["chi2"] == pytest.approx(tn.statistic, rel=1e-10) and r["p_two_sided"] == pytest.approx(tn.pvalue, rel=1e-8)
    assert r["p_one_sided"] == pytest.approx(tn.pvalue / 2 if r["odds_ratio"] > 1 else 1 - tn.pvalue / 2, rel=1e-8)
    empty = LR.mantel_haenszel(np.zeros(10, bool), np.ones(10, bool), np.array(["s"] * 10))
    assert empty["n_strata_used"] == 0 and np.isnan(empty["p_two_sided"])


# ================================================================================================ signed reasoning
@pytest.mark.parametrize("seed", [0, 1, 2, 3, 4])
def test_predicted_signs_match_path_enumeration_synthetic(seed):
    n, edges = synthetic_graph(seed)
    A = sp.csr_matrix(([s for _, _, s in edges], ([i for i, _, _ in edges], [j for _, j, _ in edges])),
                      shape=(n, n), dtype=float)
    G = nx.DiGraph()
    G.add_nodes_from(range(n))
    G.add_weighted_edges_from(edges)
    starts = np.arange(n)
    for L in (2, 3):
        sign, dist = SR.predicted_signs(A, starts, L)
        for m in range(n):
            for f in range(n):
                exp_s, exp_d = 0, -1
                if m != f and nx.has_path(G, m, f):
                    d = nx.shortest_path_length(G, m, f)
                    if d <= L:
                        net = sum(int(np.prod([G[u][v]["weight"] for u, v in zip(pth[:-1], pth[1:])]))
                                  for pth in nx.all_shortest_paths(G, m, f))
                        exp_s, exp_d = int(np.sign(net)), d
                assert sign[m, f] == exp_s and dist[m, f] == exp_d


def test_predicted_signs_tie_and_sign_product_synthetic():
    # SYNTHETIC: 0 -> 1 (+), 0 -> 2 (-), 1 -> 3 (+), 2 -> 3 (+): two shortest paths of opposite sign to node 3
    A = sp.csr_matrix(([1, -1, 1, 1, -1], ([0, 0, 1, 2, 3], [1, 2, 3, 3, 4])), shape=(5, 5), dtype=float)
    sign, dist = SR.predicted_signs(A, np.array([0, 1]), 3)
    assert sign[0].tolist() == [0, 1, -1, 0, 0] and dist[0].tolist() == [-1, 1, 1, 2, 3]
    assert sign[1].tolist() == [0, 0, 0, 1, -1] and dist[1].tolist() == [-1, -1, -1, 1, 2]


def test_adjacency_orientation_synthetic():
    e = pd.DataFrame({"source_hgnc": ["a", "b"], "target_hgnc": ["b", "c"], "sign": [1, -1]})
    A = SR.adjacency(e, ["a", "b", "c"]).toarray()
    assert A[0, 1] == 1 and A[1, 2] == -1 and np.count_nonzero(A) == 2


def test_rank_normal_properties_synthetic():
    rng = np.random.default_rng(0)
    x = rng.standard_t(3, 501)
    u = SR.rank_normal(x)
    assert np.all(np.diff(u[np.argsort(x)]) > 0)
    assert abs(u.mean()) < 1e-10 and 0.97 < u.std() < 1.0
    assert u[np.argsort(x)[250]] == pytest.approx(0.0, abs=1e-12)                    # median maps to 0
    t = SR.rank_normal(np.array([1.0, 1.0, 2.0]))
    assert t[0] == t[1] < t[2]
    assert SR.rank_normal(np.array([3.0, 1.0, 2.0]))[1] == pytest.approx(st.norm.ppf((1 - 0.375) / 3.25))


def test_tf_activity_matches_brute_force_synthetic():
    rng = np.random.default_rng(1)
    genes = [f"HGNC:{i}" for i in range(200)]
    u = pd.Series(rng.normal(size=150), index=genes[:150])
    reg = pd.DataFrame({"source_hgnc": rng.choice(["T1", "T2", "T3"], 90, p=[0.6, 0.3, 0.1]),
                        "target_hgnc": rng.choice(genes, 90), "sign": rng.choice([-1, 1], 90)}
                       ).drop_duplicates(["source_hgnc", "target_hgnc"])
    out = SR.tf_activity(u, reg, min_targets=10).set_index("tf")
    for tf in out.index:
        r = reg[(reg["source_hgnc"] == tf) & reg["target_hgnc"].isin(u.index)]
        assert out.at[tf, "n_targets_measured"] == len(r)
        if len(r) >= 10:
            exp = sum(s * u[t] for s, t in zip(r["sign"], r["target_hgnc"])) / np.sqrt(len(r))
            assert out.at[tf, "activity"] == pytest.approx(exp, rel=1e-12)
            assert out.at[tf, "p_normal_two_sided"] == pytest.approx(2 * st.norm.sf(abs(exp)), rel=1e-10)
        else:
            assert np.isnan(out.at[tf, "activity"]) and not out.at[tf, "measured"]


def test_concordance_and_permutation_synthetic():
    rng = np.random.default_rng(2)
    act = rng.normal(size=30)
    pred = rng.choice([-1, 0, 1], 30).astype(float)
    idx = np.stack([rng.permutation(30) for _ in range(2000)])
    c = SR.concordance(pred, act, act[idx])
    k = int((pred != 0).sum())
    assert c["n_predicted"] == k and c["score"] == pytest.approx(float(pred @ act) / np.sqrt(k))
    brute = (1 + sum(abs(float(pred @ act[i]) / np.sqrt(k)) >= abs(c["score"]) - 1e-12 for i in idx)) / 2001
    assert c["p_perm"] == pytest.approx(brute)
    flip = SR.concordance(-pred, act, act[idx])
    assert flip["score"] == pytest.approx(-c["score"]) and flip["p_perm"] == pytest.approx(c["p_perm"])
    assert 0 < c["p_perm"] <= 1
    assert np.isnan(SR.concordance(np.zeros(30), act, act[idx])["score"])
    perfect = SR.concordance(np.sign(act), act, act[idx])                # the best possible agreement
    assert perfect["p_perm"] == pytest.approx(1 / 2001)
    # permutation null is calibrated for an unrelated prediction vector (SYNTHETIC, 400 draws)
    ps = [SR.concordance(rng.choice([-1, 0, 1], 30).astype(float), act, act[idx[:500]])["p_perm"] for _ in range(400)]
    assert 0.01 < np.mean(np.array(ps) < 0.05) < 0.11


def test_bh_matches_statsmodels_synthetic():
    rng = np.random.default_rng(4)
    p = rng.random(40) ** 2
    assert np.allclose(SR.bh(p), multipletests(p, method="fdr_bh")[1])
    q = SR.bh(np.array([0.01, np.nan, 0.04]))
    assert np.isnan(q[1]) and np.allclose(q[[0, 2]], [0.02, 0.04])


def test_go_parsing_and_class_rules_synthetic(tmp_path):
    obo = ("format-version: 1.2\n\n[Term]\nid: GO:1\nname: root\n\n[Term]\nid: GO:2\nname: child\nis_a: GO:1 ! root\n\n"
           "[Term]\nid: GO:3\nname: part\nrelationship: part_of GO:2 ! child\n\n[Term]\nid: GO:4\nname: regulator\n"
           "relationship: regulates GO:1 ! root\n\n[Term]\nid: GO:5\nname: old\nis_a: GO:1 ! root\nis_obsolete: true\n\n"
           "[Typedef]\nid: part_of\nname: part of\n")
    f = tmp_path / "SYNTHETIC.obo"
    f.write_text(obo)
    names, children = SR.parse_obo(f)
    assert set(names) == {"GO:1", "GO:2", "GO:3", "GO:4"}
    assert SR.descendants("GO:1", children) == {"GO:1", "GO:2", "GO:3"}                # not 'regulates', not obsolete
    gaf = pd.DataFrame({"db": ["UniProtKB"] * 5 + ["RNAcentral"],
                        "acc": ["P1", "P2", "P3", "P4", "P1", "R1"],
                        "qualifier": ["enables", "enables", "NOT|enables", "enables", "part_of", "enables"],
                        "go": ["GO:1", "GO:3", "GO:2", "GO:2", "GO:4", "GO:1"],
                        "evidence": ["IDA", "IBA", "IDA", "IEA", "IDA", "IDA"]})
    out = SR.go_gene_classes(gaf, children, {"P1": "HGNC:1", "P2": "HGNC:2", "P3": "HGNC:3", "P4": "HGNC:4"},
                             {"cls": "GO:1"})
    assert out["hgnc_id"].tolist() == ["HGNC:1", "HGNC:2"]                              # NOT, IEA, non-protein dropped
    assert out["evidence_codes"].tolist() == ["IDA", "IBA"]


# ===================================================================================== real data: cache and design
NEW_RAW = ["omnipath/m25_about.txt.gz", "omnipath/m25_interactions_ligrecextra.tsv.gz",
           "omnipath/m25_intercell_ligand_receptor.tsv.gz", "m25_refs/cellphonedb_README.md.gz",
           "m25_refs/cellphonedb_RESULTS-DOCUMENTATION.md.gz",
           "m25_refs/cellxgene_gene_expression_data_processing.mdx.gz"]
RESULT_FILES = ["m25_primary_test.json", "lr_primary_and_sensitivity.csv", "lr_secondary_partition.csv",
                "lr_context_tables.csv", "lr_gene_table.csv", "lr_active_pairs_list_genes.csv",
                "lr_pair_set_counts.json", "causal_start_nodes.csv", "causal_tf_activity.csv",
                "causal_concordance.csv", "causal_direction_controls.csv", "causal_summary.csv", "m25_summary.json"]
PROCESSED_FILES = ["m25_lr_pairs.parquet", "m25_mechanosensors.csv"]


def _sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def test_manifest_entries_and_hashes():
    man = json.loads((RAW / "MANIFEST.json").read_text())
    mine = json.loads((RAW / "MANIFEST_m25_entries.json").read_text())
    assert set(mine) == set(NEW_RAW) == set(LR.URLS)
    for name in NEW_RAW:
        assert man[name] == mine[name]
        assert man[name]["sha256"] == _sha(EXTERNAL / name)
        assert man[name]["bytes"] == (EXTERNAL / name).stat().st_size
        assert man[name]["http_status"] == 200 and len(man[name]["upstream_sha256"]) == 64
        with gzip.open(EXTERNAL / name, "rb") as fh:
            body = fh.read()
        assert hashlib.sha256(body).hexdigest() == man[name]["upstream_sha256"]
        assert len(body) == man[name]["upstream_bytes"]


def test_retrieved_documentation_states_the_facts_used():
    with gzip.open(EXTERNAL / "m25_refs/cellphonedb_RESULTS-DOCUMENTATION.md.gz", "rt") as fh:
        doc = fh.read()
    assert "by more than 10% of cells (`threshold = 0.1`)" in doc
    assert "all subunits of the complex are expressed" in doc
    assert LR.THRESHOLD == 0.10 and LR.MIN_RESOURCES == 2
    with gzip.open(EXTERNAL / "m25_refs/cellxgene_gene_expression_data_processing.mdx.gz", "rt") as fh:
        cx = fh.read()
    assert "counts less or equal than 3 are set to missing data" in cx


def test_design_logged_and_registered():
    log = (REPO_ROOT / "CHANGELOG_m25.md").read_text()
    assert f"**Logged: {m25.DESIGN_LOGGED_UTC} (UTC).**" in log
    assert "### 0.4 PRIMARY TEST (one)" in log and "## 3. Deviations" in log
    probes = json.loads((PROCESSED / "m25_source_probes.json").read_text())
    assert {p["host"] for p in probes["probes"]} == {"omnipathdb.org", "raw.githubusercontent.com"}
    assert probes["hosts_requested"] == []


def test_stopping_rule_r2_no_specificity_scores_used():
    for mod in ("m25.py", "ligrec.py", "signreason.py"):
        src = (REPO_ROOT / "src" / "amc_sc" / mod).read_text()
        assert "gene_specificity_scores" not in src and "osteoblast" not in src
        assert "m17" not in src and "m15_hpo" not in src and "m9_" not in src       # no curvature / HPO / AIS label


# ================================================================================ real data: rerun, reproducibility
@pytest.fixture(scope="module")
def rerun():
    """Run the runner twice with the network disabled; return the hashes of both runs and the summary."""
    import requests

    def _blocked(*a, **k):
        raise AssertionError("m25.run() must not use the network")

    mp = pytest.MonkeyPatch()
    mp.setattr(requests.sessions.Session, "request", _blocked)
    try:
        hashes = []
        for _ in range(2):
            summary = m25.run()
            hashes.append({**{f: _sha(OUT / f) for f in RESULT_FILES}, **{f: _sha(PROCESSED / f) for f in PROCESSED_FILES}})
    finally:
        mp.undo()
    return hashes, summary


def test_runner_is_offline_and_byte_identical(rerun):
    hashes, _ = rerun
    assert hashes[0] == hashes[1]
    assert sorted(p.name for p in OUT.iterdir()) == sorted(RESULT_FILES)


@pytest.fixture(scope="module")
def inp(rerun):
    return m25.load_inputs()


@pytest.fixture(scope="module")
def res(rerun):
    return {"primary": json.loads((OUT / "m25_primary_test.json").read_text()),
            "main": pd.read_csv(OUT / "lr_primary_and_sensitivity.csv"),
            "s1": pd.read_csv(OUT / "lr_secondary_partition.csv"),
            "ctx": pd.read_csv(OUT / "lr_context_tables.csv"),
            "genes": pd.read_csv(OUT / "lr_gene_table.csv"),
            "pairs": pd.read_csv(OUT / "lr_active_pairs_list_genes.csv"),
            "counts": json.loads((OUT / "lr_pair_set_counts.json").read_text()),
            "start": pd.read_csv(OUT / "causal_start_nodes.csv"),
            "tf": pd.read_csv(OUT / "causal_tf_activity.csv"),
            "conc": pd.read_csv(OUT / "causal_concordance.csv"),
            "ctl": pd.read_csv(OUT / "causal_direction_controls.csv"),
            "summ": pd.read_csv(OUT / "causal_summary.csv"),
            "lrp": pd.read_parquet(PROCESSED / "m25_lr_pairs.parquet")}


# ========================================================================================= real data: primary JSON
def test_primary_json_schema_and_rule(res):
    p = res["primary"]
    for k in ("step", "question", "primary_test", "design_logged_utc", "n_total", "n_by_group", "effect_name",
              "effect", "ci95", "p_value", "outcome", "reason_if_not_assessable", "covariate_adjusted", "caveats"):
        assert k in p
    assert p["step"] == "M25" and p["design_logged_utc"] == m25.DESIGN_LOGGED_UTC
    assert p["outcome"] in ("supported", "not supported", "not assessable")
    assert isinstance(p["caveats"], list) and len(p["caveats"]) >= 3 and p["covariate_adjusted"] is True
    row = res["main"][(res["main"]["analysis"] == "primary") & (res["main"]["model"] == "matched")].iloc[0]
    assert p["n_total"] == row["n"] == p["n_by_group"]["amc"] + p["n_by_group"]["other_ligand_receptor_genes"]
    if p["outcome"] == "not assessable":
        assert p["p_value"] is None and p["effect"] is None and p["ci95"] == [None, None]
        assert p["reason_if_not_assessable"] and not bool(row["assessable"])
    else:
        assert bool(row["assessable"]) and p["reason_if_not_assessable"] == ""
        assert 0 <= p["p_value"] <= 1 and p["ci95"][0] <= p["effect"] <= p["ci95"][1]
        assert p["p_value"] == pytest.approx(row["p_one_sided"])
        assert (p["outcome"] == "supported") == (p["p_value"] < 0.05 and p["effect"] > 1)
    # the pre-set minimum sizes decide assessability, nothing else
    too_small = (row["n_amc"] < m25.MIN_AMC or row["n_y1"] < m25.MIN_EVENTS or row["n"] - row["n_y1"] < m25.MIN_EVENTS)
    assert bool(row["assessable"]) == (not too_small) or "not estimable" in str(row["reason_not_assessable"])


def test_main_table_invariants(res):
    m = res["main"]
    assert (m["label"].isin(["PRIMARY, raw p", "primary without matching (secondary, uncorrected)",
                             "secondary, uncorrected", m25.POSTHOC_LABEL])).all()
    assert (m["label"] == "PRIMARY, raw p").sum() == 1
    assert m.loc[m["analysis"].str.startswith("X1"), "label"].eq(m25.POSTHOC_LABEL).all()
    assert (m["n_amc"] + m["n_other"] == m["n"]).all() and (m["n_amc_y1"] + m["n_other_y1"] == m["n_y1"]).all()
    assert (m["n_amc_y1"] <= m["n_amc"]).all() and (m["n_universe_amc"] <= m["n_universe"]).all()
    ok = m[m["assessable"]]
    bad = m[~m["assessable"]]
    assert bad[["odds_ratio", "ci95_low", "ci95_high", "p_two_sided", "p_one_sided"]].isna().all().all()
    assert (bad["reason_not_assessable"].fillna("") != "").all()
    assert ((ok["ci95_low"] <= ok["odds_ratio"]) & (ok["odds_ratio"] <= ok["ci95_high"])).all()
    assert ok["p_two_sided"].between(0, 1).all() and ok["p_one_sided"].between(0, 1).all()
    f = ok[ok["model"] != "mantel_haenszel"]
    exp = np.where(f["beta"] > 0, f["p_two_sided"] / 2, 1 - f["p_two_sided"] / 2)
    assert np.allclose(f["p_one_sided"], exp)
    assert np.allclose(np.exp(f["beta"]), f["odds_ratio"])
    # every sensitivity analysis uses the same minimum sizes as the primary
    small = (m["n_amc"] < m25.MIN_AMC) | (m["n_y1"] < m25.MIN_EVENTS) | (m["n"] - m["n_y1"] < m25.MIN_EVENTS)
    assert not (small & m["assessable"]).any()


def test_primary_recomputed_from_tables(res, inp):
    """Brute-force recomputation of U, U_e and y for the primary definition from the pair table and the M8 table."""
    lrp, L = res["lrp"], inp["atlas"][m25.ATLAS_L]
    frac = L["frac"]
    lrp = lrp[lrp["ligand_hgnc"].isin(frac.index) & lrp["receptor_hgnc"].isin(frac.index)]
    thr = LR.THRESHOLD
    y = set()
    for l, r in zip(lrp["ligand_hgnc"], lrp["receptor_hgnc"]):
        if (frac.at[l, m25.M] >= thr and frac.at[r, m25.CH] >= thr) or (frac.at[l, m25.CH] >= thr and frac.at[r, m25.M] >= thr):
            y.update((l, r))
    U = set(lrp["ligand_hgnc"]) | set(lrp["receptor_hgnc"])
    Ue = {g for g in U if frac.at[g, m25.M] >= thr or frac.at[g, m25.CH] >= thr}
    amc = set(inp["cat"].loc[inp["cat"]["in_A"], "hgnc_id"])
    assert len(amc) == 441
    row = res["main"][(res["main"]["analysis"] == "primary") & (res["main"]["model"] == "matched")].iloc[0]
    assert row["n_universe"] == len(U) and row["n_universe_amc"] == len(U & amc)
    assert row["n"] == len(Ue) and row["n_amc"] == len(Ue & amc)
    assert row["n_y1"] == len(y) and row["n_amc_y1"] == len(y & amc) and y <= Ue
    g = res["genes"]
    assert set(g["hgnc_id"]) == U and set(g.loc[g["y_M_Ch"] == 1, "hgnc_id"]) == y
    assert set(g.loc[g["amc"], "hgnc_id"]) == U & amc
    assert U <= inp["coding"]
    assert (g["partition"].eq("not in catalogue") == ~g["hgnc_id"].isin(set(inp["cat"]["hgnc_id"]))).all()


def test_pair_table_and_counts(res, inp):
    lrp, c = res["lrp"], res["counts"]
    assert list(lrp.columns) == ["ligand_hgnc", "receptor_hgnc", "n_resources", "ligand_symbol", "receptor_symbol"]
    assert not lrp.duplicated(["ligand_hgnc", "receptor_hgnc"]).any() and (lrp["n_resources"] >= 2).all()
    assert (lrp["ligand_hgnc"] != lrp["receptor_hgnc"]).all()
    assert len(lrp) == c["primary"]["pairs"]
    for k in ("primary", "res1", "res3", "no_role_filter", "with_complexes"):
        d = c[k]
        assert sum(v for kk, v in d.items() if kk.startswith("dropped")) + d["rows_kept"] == d["rows"]
    assert c["res3"]["pairs"] <= c["primary"]["pairs"] <= c["res1"]["pairs"]
    assert c["primary"]["pairs"] <= c["no_role_filter"]["pairs"] and c["primary"]["pairs"] <= c["with_complexes"]["pairs"]
    lig_acc, rec_acc = LR.composite_roles(inp["intercell"])
    lig_ids = {inp["up2hgnc"][a] for a in lig_acc if a in inp["up2hgnc"]}
    rec_ids = {inp["up2hgnc"][a] for a in rec_acc if a in inp["up2hgnc"]}
    assert set(lrp["ligand_hgnc"]) <= lig_ids and set(lrp["receptor_hgnc"]) <= rec_ids


def test_active_pair_table(res, inp):
    ap = res["pairs"]
    cat = set(inp["cat"]["hgnc_id"])
    assert (ap["ligand_hgnc"].isin(cat) | ap["receptor_hgnc"].isin(cat)).all()
    assert not ap.duplicated(["ligand_hgnc", "receptor_hgnc"]).any()
    flags = [c for c in ap.columns if c.startswith("active_")]
    assert len(flags) == 6 and ap[flags].any(axis=1).all()
    for c in flags:
        x, y = c.replace("active_", "").split("_to_")
        exp = (ap[f"ligand_frac_{x}"] >= LR.THRESHOLD) & (ap[f"receptor_frac_{y}"] >= LR.THRESHOLD)
        assert (ap[c] == exp).all()
    part = dict(zip(inp["cat"]["hgnc_id"], inp["cat"]["partition"]))
    assert (ap["ligand_partition"] == ap["ligand_hgnc"].map(part).fillna("not in catalogue")).all()


def test_partition_and_context_tables(res):
    s1 = res["s1"]
    assert set(s1["model"]) == {"unadjusted", "adjusted"}
    assert (s1["n_intersection"] + s1["n_amc_only"] == s1["n"]).all()
    assert (s1["n_x1_intersection"] + s1["n_x1_amc_only"] == s1["n_x1"]).all()
    small = ((s1["n"] < m25.S1_MIN_N) | (s1[["n_intersection", "n_amc_only"]].min(axis=1) < m25.S1_MIN_GROUP)
             | (np.minimum(s1["n_x1"], s1["n"] - s1["n_x1"]) < m25.S1_MIN_X))
    assert (small == ~s1["assessable"]).all()
    assert s1.loc[~s1["assessable"], ["odds_ratio", "p_two_sided"]].isna().all().all()
    adj = s1[s1["model"] == "adjusted"]
    assert (adj["covariates"] == "z_log_cds+z_log_pubmed+z_tau+z_loeuf").all()
    assert s1.loc[s1["analysis"].str.startswith("X1"), "label"].eq(m25.POSTHOC_LABEL).all()
    ctx = res["ctx"]
    assert len(ctx) == 2 and (ctx["n_amc"] <= 441).all() and ctx["p_two_sided"].between(0, 1).all()


# ==================================================================================== real data: signed reasoning
def test_start_nodes_and_mechanosensor_list(res, inp):
    st_, mech = res["start"], pd.read_csv(PROCESSED / "m25_mechanosensors.csv")
    assert set(mech["go_class"]) == set(SR.GO_CLASSES) and set(mech["root_term"]) == set(SR.GO_CLASSES.values())
    assert not mech["evidence_codes"].str.split("|").map(lambda v: "IEA" in v).any()
    assert set(st_.loc[st_["go_defined"], "hgnc_id"]) == set(mech["hgnc_id"])
    hubs = set(st_.loc[st_["is_hub_control"], "symbol"])
    assert hubs == set(SR.HUB_CONTROLS)
    assert not st_["hgnc_id"].duplicated().any() and st_["hgnc_id"].isin(inp["hgnc"]["hgnc_id"]).all()
    assert (st_["out_degree_G_aug"] >= st_["out_degree_G_db"]).all()
    assert (st_.loc[~st_["in_graph"], ["out_degree_G_db", "out_degree_G_aug"]] == 0).all().all()


def test_concordance_table_invariants(res):
    c = res["conc"]
    assert set(c["graph"]) == {"G_db", "G_aug"} and set(c["max_len"]) == {2, 3}
    assert c["signature"].nunique() == 15
    assert not c.duplicated(["signature", "graph", "max_len", "start_hgnc"]).any()
    assert (c["n_pred_pos"] + c["n_pred_neg"] == c["n_predicted"]).all() and (c["n_predicted"] <= c["n_tf_measured"]).all()
    should = (c["n_predicted"] >= SR.MIN_PREDICTED) & (c["n_tf_measured"] >= SR.MIN_TFS)
    assert (c["scored"] == should).all()
    s = c[c["scored"]]
    assert s["p_perm"].between(1 / (SR.N_PERM + 1), 1).all() and s["p_perm_thresholded"].between(1 / (SR.N_PERM + 1), 1).all()
    assert c.loc[~c["scored"], ["score", "p_perm", "score_thresholded"]].isna().all().all()
    assert (s["score_thresholded"] == s["n_agree"] - s["n_disagree"]).all()
    assert (s["n_agree"] + s["n_disagree"] <= s["n_predicted"]).all()
    q = s[s["go_defined"]]
    assert (q["q_bh_exploratory"] >= q["p_perm"] - 1e-12).all() and q["q_bh_exploratory"].le(1).all()
    assert c.loc[~c["go_defined"], "q_bh_exploratory"].isna().all()
    assert not (c["scored_only_with_curated_edges"] & (c["graph"] == "G_db")).any()
    # identical prediction vectors give identical scores within a signature and graph
    grp = s.groupby(["signature", "graph", "max_len", "prediction_vector_id"])["score"]
    assert (grp.max() - grp.min()).abs().max() < 1e-9
    # a shorter path limit never predicts more TFs
    w = c.pivot_table(index=["signature", "graph", "start_hgnc"], columns="max_len", values="n_predicted")
    assert (w[2] <= w[3]).all()


def test_tf_activity_recomputed(res):
    tf = res["tf"]
    assert (tf["measured"] == (tf["n_targets_measured"] >= SR.MIN_TARGETS)).all()
    assert tf.loc[~tf["measured"], "activity"].isna().all()
    edges = pd.read_parquet(RESULTS / "m5" / "signed_graph_edges.parquet")
    reg = edges[(edges["source_type"] == "database") & edges["omnipath_dataset"].fillna("").str.contains("dorothea")]
    sig = pd.read_parquet(PROCESSED / "m24_signatures.parquet", columns=["signature", "hgnc_id", "statistic"])
    name = sorted(sig["signature"].unique())[5]
    s = sig[sig["signature"] == name].dropna()
    u = dict(zip(s["hgnc_id"], SR.rank_normal(s["statistic"].to_numpy())))
    sub = tf[(tf["signature"] == name) & tf["measured"]].sort_values("tf").iloc[[0, 7, 19]]
    for _, r in sub.iterrows():
        tg = reg[(reg["source_hgnc"] == r["tf"]) & reg["target_hgnc"].isin(u)]
        assert len(tg) == r["n_targets_measured"]
        assert r["activity"] == pytest.approx(sum(sg * u[t] for sg, t in zip(tg["sign"], tg["target_hgnc"]))
                                              / np.sqrt(len(tg)), rel=1e-8)


def test_one_concordance_score_recomputed_with_networkx(res):
    """Independent recomputation of one score: explicit path enumeration on the database graph."""
    c, tf = res["conc"], res["tf"]
    row = c[(c["graph"] == "G_db") & (c["max_len"] == 2) & c["scored"]].sort_values(
        ["n_predicted", "signature", "start_hgnc"]).iloc[0]
    edges = pd.read_parquet(RESULTS / "m5" / "signed_graph_edges.parquet")
    db = edges[edges["source_type"] == "database"]
    G = nx.DiGraph()
    G.add_weighted_edges_from(zip(db["source_hgnc"], db["target_hgnc"], db["sign"]))
    act = tf[(tf["signature"] == row["signature"]) & tf["measured"]].set_index("tf")["activity"]
    lengths = nx.single_source_shortest_path_length(G, row["start_hgnc"], cutoff=2)
    tot, k = 0.0, 0
    for f, a in act.items():
        d = lengths.get(f)
        if f == row["start_hgnc"] or d is None or d == 0:
            continue
        net = sum(int(np.prod([G[u][v]["weight"] for u, v in zip(p[:-1], p[1:])]))
                  for p in nx.all_shortest_paths(G, row["start_hgnc"], f))
        if net != 0:
            tot += np.sign(net) * a
            k += 1
    assert k == row["n_predicted"]
    assert row["score"] == pytest.approx(tot / np.sqrt(k), rel=1e-8)


def test_direction_controls_and_summary(res):
    ctl = res["ctl"]
    assert len(ctl) == 2 * len(m25.CONTROLS) and (ctl["declared_direction"] == "score < 0").all()
    assert set(ctl["result"]) <= {"as declared", "opposite to declared", "not assessable (start node not scorable)"}
    sc = ctl[ctl["scored"]]
    assert ((sc["score"] < 0) == (sc["result"] == "as declared")).all()
    assert (ctl.loc[~ctl["scored"], "result"] == "not assessable (start node not scorable)").all()
    summ = res["summ"]
    assert len(summ) == 15 * 2 * 2
    assert (summ["n_go_start_nodes_scored"] <= summ["n_go_start_nodes"]).all()
    assert (summ["n_distinct_vectors_p_below_0.05"] <= summ["n_p_below_0.05"]).all()
    assert (summ["n_distinct_prediction_vectors"] <= summ["n_go_start_nodes_scored"]).all()
    assert np.allclose(summ["expected_at_5pct"], 0.05 * summ["n_go_start_nodes_scored"])
    assert (summ["assessable"] == (summ["n_tf_measured"] >= SR.MIN_TFS)).all()


def test_no_synthetic_content_in_results(rerun):
    for f in RESULT_FILES:
        assert "SYNTHETIC" not in (OUT / f).read_text()
