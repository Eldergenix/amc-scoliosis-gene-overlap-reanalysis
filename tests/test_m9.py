"""M9 gate: regulatory DNA and the allelic-series hypothesis (not LD-aware).

Fixtures built inside this file are SYNTHETIC (labelled so) and are never written to results/.
No test asserts an empirical outcome (whether the primary test is supported, or which genes are linked).
"""
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from amc_sc import EXTERNAL, PROCESSED, RAW, REPO_ROOT, RESULTS, SEED
from amc_sc import fetch as F
from amc_sc import gwas as G
from amc_sc import m0 as M0
from amc_sc import m9 as M9
from amc_sc import regulatory as RG
from amc_sc import stats as S

OUT = RESULTS / "m9"
RESULT_FILES = ["gene_level_table.parquet", "liftover_report.json", "list_genes_at_gws_loci.csv", "locus_table.csv",
                "m9_primary_test.json", "named_gene_loci.csv", "s1_intersection_vs_amc_only.csv",
                "s9_circular_shift.json", "secondary_tests.csv", "tissue_set.csv", "universe_summary.json"]
PRIMARY_KEYS = {"step", "question", "primary_test", "design_logged_utc", "n_total", "n_by_group", "effect_name",
                "effect", "ci95", "p_value", "outcome", "reason_if_not_assessable", "covariate_adjusted", "caveats"}


def sha(p) -> str:
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


# ============================================================================= SYNTHETIC unit tests
def write_chain(path: Path) -> Path:
    """SYNTHETIC chain file: chr 1 has a plus-strand chain with a gap and an insertion, and a minus-strand chain;
    chr 2 maps to another sequence; chr 3 has two chains covering the same source bases."""
    text = (
        "chain 1000 1 10000 + 100 400 1 20000 + 1100 1420 1\n"
        "100 50 70\n"          # source [100,200) -> target [1100,1200); then 50 source bases unaligned, 70 target
        "150\n\n"              # source [250,400) -> target [1270,1420)
        "chain 900 1 10000 + 1000 1100 1 20000 - 500 600 2\n"
        "100\n\n"              # source [1000,1100) -> target minus strand [500,600) of size 20000
        "chain 800 2 5000 + 0 100 9 7000 + 0 100 3\n"
        "100\n\n"
        "chain 700 3 5000 + 0 100 3 5000 + 10 110 4\n"
        "100\n\n"
        "chain 600 3 5000 + 50 150 3 5000 + 500 600 5\n"
        "100\n\n")
    path.write_text(text)
    return path


def test_chain_lift_matches_hand_computed_positions(tmp_path):
    ch = RG.Chain(write_chain(tmp_path / "syn.chain"))
    assert ch.n_blocks == 6
    # plus strand: 1-based source p (0-based x = p - 1) in block [100,200) -> 1100 + (x - 100) + 1
    pos = np.array([101, 200, 201, 250, 251, 400, 401, 100])
    y, st = ch.lift("1", pos)
    assert st.tolist() == [0, 0, 1, 1, 0, 0, 1, 1]
    assert y.tolist() == [1101, 1200, -1, -1, 1271, 1420, -1, -1]
    # minus strand: source x = 1000 -> target minus offset 500 -> plus 0-based 20000 - 1 - 500 = 19499 -> 1-based 19500
    y, st = ch.lift("1", np.array([1001, 1002, 1100]))
    assert st.tolist() == [0, 0, 0] and y.tolist() == [19500, 19499, 19401]
    y, st = ch.lift("2", np.array([1, 50]))
    assert st.tolist() == [3, 3] and y.tolist() == [-1, -1]                    # lifted to another sequence
    y, st = ch.lift("3", np.array([10, 60, 120, 151]))
    assert st.tolist() == [0, 2, 0, 1]                                          # 60 lies in two blocks
    assert y[0] == 20 and y[2] == 570
    assert ch.source_overlaps() == 1
    y, st = ch.lift("17", np.array([5]))
    assert st.tolist() == [1]                                                   # chromosome absent from the chain


def test_lift_table_dispatches_by_chromosome(tmp_path):
    ch = RG.Chain(write_chain(tmp_path / "syn.chain"))
    y, st = RG.lift_table(ch, np.array([1, 3, 1, 2]), np.array([101, 10, 5000, 1]))
    assert y.tolist() == [1101, 20, -1, -1] and st.tolist() == [0, 0, 1, 3]


def brute_union(starts, ends):
    """Reference union of half-open intervals on one chromosome: connected components of the overlap graph
    (two intervals are connected when they share >= 1 bp; abutting intervals are not connected)."""
    import networkx as nx
    iv = sorted(set(zip(map(int, starts), map(int, ends))))
    g = nx.Graph()
    g.add_nodes_from(range(len(iv)))
    g.add_edges_from((i, j) for i in range(len(iv)) for j in range(i + 1, len(iv))
                     if iv[i][0] < iv[j][1] and iv[j][0] < iv[i][1])
    return sorted((min(iv[i][0] for i in comp), max(iv[i][1] for i in comp)) for comp in nx.connected_components(g))


def synthetic_intervals(rng, n, span=3000, wmax=60):
    s = rng.integers(0, span, n)
    return s, s + rng.integers(1, wmax, n)


def test_merge_intervals_equals_base_marking():
    rng = np.random.default_rng(SEED)
    for _ in range(20):
        s, e = synthetic_intervals(rng, 150)                                    # SYNTHETIC
        chrom = rng.integers(1, 3, 150)
        u = RG.merge_intervals(chrom, s, e)
        for c in (1, 2):
            got = list(zip(u.loc[u["chrom"] == c, "start"], u.loc[u["chrom"] == c, "end"]))
            assert [(int(a), int(b)) for a, b in got] == brute_union(s[chrom == c], e[chrom == c])
    u = RG.merge_intervals([1, 1, 1], [0, 10, 20], [10, 20, 30])              # abutting intervals are not merged
    assert len(u) == 3
    u = RG.merge_intervals([1, 1], [0, 9], [10, 20])                          # 1 bp overlap merges
    assert u[["start", "end"]].to_numpy().tolist() == [[0, 20]]
    assert RG.merge_intervals([], [], []).empty


def test_assign_union_and_element_counts():
    # SYNTHETIC links: gene g1 has two overlapping elements in two biosamples (one union element) plus a separate one
    links = pd.DataFrame({"chrom": [1, 1, 1, 1, 2], "start": [100, 150, 900, 100, 100], "end": [300, 400, 1000, 300, 300],
                          "ensembl_gene_id": ["g1", "g1", "g1", "g2", "g3"]})
    n = M9.linked_element_counts(links)
    assert n.to_dict() == {"g1": 2, "g2": 1, "g3": 1}
    u = RG.merge_intervals(links["chrom"], links["start"], links["end"])
    idx = RG.assign_union(u, links["chrom"].to_numpy(), links["start"].to_numpy())
    assert (idx >= 0).all() and idx[0] == idx[1] == idx[3] and idx[2] != idx[0] and idx[4] != idx[0]
    assert RG.assign_union(u, np.array([1, 5]), np.array([5000, 100])).tolist() == [-1, -1]


def test_points_in_intervals_equals_double_loop():
    rng = np.random.default_rng(SEED)
    for _ in range(10):
        s, e = synthetic_intervals(rng, 300, wmax=200)                          # SYNTHETIC, heavily overlapping
        ic = rng.integers(1, 4, 300)
        pp = rng.integers(0, 3300, 400)
        pc = rng.integers(1, 5, 400)                                            # chromosome 4 has no interval
        pi, ii = RG.points_in_intervals(pc, pp, ic, s, e)
        got = set(zip(pi.tolist(), ii.tolist()))
        want = {(i, j) for i in range(400) for j in range(300) if pc[i] == ic[j] and s[j] < pp[i] <= e[j]}
        assert got == want and len(pi) == len(got)
    # boundary convention: 1-based point p in BED [start, end) iff start < p <= end
    pi, ii = RG.points_in_intervals([1, 1, 1, 1], [10, 11, 20, 21], [1], [10], [20])
    assert sorted(pi.tolist()) == [1, 2]
    pi, ii = RG.points_in_intervals([], [], [1], [10], [20])
    assert len(pi) == 0


def test_intervals_overlapping_equals_double_loop():
    rng = np.random.default_rng(SEED + 1)
    a_s, a_e = synthetic_intervals(rng, 200)
    b_s, b_e = synthetic_intervals(rng, 40)
    ac, bc = rng.integers(1, 3, 200), rng.integers(1, 3, 40)
    got = RG.intervals_overlapping(ac, a_s, a_e, bc, b_s, b_e)
    want = [any(ac[i] == bc[j] and a_s[i] < b_e[j] and b_s[j] < a_e[i] for j in range(40)) for i in range(200)]
    assert got.tolist() == want
    assert RG.intervals_overlapping([1], [10], [20], [1], [20], [30]).tolist() == [False]      # abutting: no overlap
    assert RG.intervals_overlapping([1], [10], [20], [1], [19], [30]).tolist() == [True]


def test_distance_loci_single_linkage_and_gap_boundary():
    rng = np.random.default_rng(SEED)
    chrom = rng.integers(1, 4, 300)
    pos = rng.integers(1, 200_000, 300)                                         # SYNTHETIC
    gap = 1500
    lid = RG.distance_loci(chrom, pos, gap)
    # reference: union-find over all pairs on the same chromosome within the gap of a consecutive neighbour
    order = np.lexsort((pos, chrom))
    ref = np.empty(300, dtype=int)
    k = -1
    for n, i in enumerate(order):
        j = order[n - 1] if n else None
        if j is None or chrom[i] != chrom[j] or pos[i] - pos[j] > gap:
            k += 1
        ref[i] = k
    assert lid.tolist() == ref.tolist()
    assert RG.distance_loci([1, 1, 1], [100, 600, 1101], 500).tolist() == [0, 0, 1]   # gap == 500 joins, 501 splits
    assert RG.distance_loci([1, 2], [100, 100], 500).tolist() == [0, 1]
    assert len(RG.distance_loci([], [], 500)) == 0


def synthetic_genes():
    """SYNTHETIC gene model with nested and tied genes."""
    return pd.DataFrame({"hgnc_id": ["H:1", "H:2", "H:3", "H:4", "H:5"], "symbol": list("ABCDE"),
                         "ensembl_gene_id": ["g1", "g2", "g3", "g4", "g5"], "chr": [1, 1, 1, 1, 2],
                         "start": [100, 150, 1000, 2000, 100], "end": [500, 200, 1200, 2500, 900],
                         "length": [401, 51, 201, 501, 801]})


def test_nearest_genes_equals_brute_force_with_ties():
    genes = synthetic_genes()
    vc = np.array([1, 1, 1, 1, 1, 2, 3])
    vp = np.array([170, 750, 1600, 50, 3000, 5000, 10])
    vi, gi, d = RG.nearest_genes(vc, vp, genes)
    got = {}
    for a, b, c in zip(vi, gi, d):
        got.setdefault(int(a), set()).add((genes["hgnc_id"][b], int(c)))
    assert got[0] == {("H:1", 0), ("H:2", 0)}                    # inside two nested genes: both kept
    assert got[1] == {("H:1", 250), ("H:3", 250)}                # tie between left and right neighbour
    assert got[2] == {("H:3", 400), ("H:4", 400)}
    assert got[3] == {("H:1", 50)} and got[4] == {("H:4", 500)} and got[5] == {("H:5", 4100)}
    assert 6 not in got                                          # chromosome without genes
    rng = np.random.default_rng(SEED)
    vp = rng.integers(1, 4000, 200)
    vi, gi, d = RG.nearest_genes(np.ones(200, int), vp, genes)
    g1 = genes[genes["chr"] == 1]
    for a, b, c in zip(vi, gi, d):
        dist = np.maximum(0, np.maximum(g1["start"] - vp[a], vp[a] - g1["end"]))
        assert c == dist.min() and dist[b] == dist.min()


def test_genes_within_window_boundaries():
    genes = synthetic_genes()
    v = pd.DataFrame({"chr": [1, 1, 1, 1], "pos_grch37": [989, 990, 1210, 1211]})
    w = M9.genes_within_window(v, genes, 10)
    assert sorted(w.loc[w["hgnc_id"] == "H:3", "v"].tolist()) == [1, 2]       # [start - 10, end + 10] inclusive


def test_shift_statistics_equals_roll_and_p_value_formula():
    rng = np.random.default_rng(SEED)
    a = (rng.random(257) < 0.1).astype(float)                                   # SYNTHETIC
    r = rng.normal(size=257)
    T = M9.shift_statistics(a, r)
    brute = np.array([np.sum(np.roll(a, k) * r) for k in range(257)])
    assert np.allclose(T, brute, atol=1e-10)
    assert np.isclose(T[0], np.sum(a * r))


def synthetic_universe(n=600, seed=SEED):
    """SYNTHETIC universe in genomic order with covariates."""
    rng = np.random.default_rng(seed)
    u = pd.DataFrame({"hgnc_id": [f"H:{i}" for i in range(n)], "chr": np.repeat([1, 2, 3], n // 3),
                      "start": np.tile(np.arange(n // 3) * 1000, 3), "amc": (rng.random(n) < 0.3).astype(float)})
    for c in M9.COVARS:
        u[c] = rng.normal(size=n)
    y = (rng.random(n) < 0.15).astype(float)
    return u, y


def test_circular_shift_test_is_valid_p_and_matches_brute_force():
    u, y = synthetic_universe()
    r = M9.circular_shift_test(u, y, M9.COVARS)
    assert r["n_shifts"] == len(u) - 1 and 0 < r["p_one_sided"] <= 1
    assert np.isclose(r["p_one_sided"], (1 + r["n_shifts_ge_observed"]) / len(u))
    X = pd.DataFrame({"const": 1.0, **{c: u[c] for c in M9.COVARS}})
    beta = S.firth_logistic(X, y, test=[])["beta"].to_numpy()
    res = y - 1 / (1 + np.exp(-(X.to_numpy() @ beta)))
    a = u["amc"].to_numpy()
    T = np.array([np.sum(np.roll(a, k) * res) for k in range(len(u))])
    assert np.isclose(r["statistic"], T[0]) and r["n_shifts_ge_observed"] == int((T[1:] >= T[0] - 1e-9).sum())


def test_enrichment_counts_models_and_assessability():
    u, y = synthetic_universe()
    r = M9.enrichment(u, y, M9.COVARS, n_loci=7)
    a = u["amc"].to_numpy()
    assert r["n_total"] == 600 and r["n_amc"] == int(a.sum()) and r["n_positive"] == int(y.sum())
    assert r["n_amc_positive"] + r["n_other_positive"] == r["n_positive"]
    b, c, d = r["n_amc"] - r["n_amc_positive"], r["n_other_positive"], r["n_other"] - r["n_other_positive"]
    assert np.isclose(r["or_crude"], r["n_amc_positive"] * d / (b * c))
    X = pd.DataFrame({"const": 1.0, "amc": a, **{k: u[k] for k in M9.COVARS}})
    f = S.firth_logistic(X, y, test=["amc"]).set_index("term").loc["amc"]
    assert np.isclose(r["or_adj"], np.exp(f["beta"])) and np.isclose(r["p_adj"], f["p_plrt"])
    assert r["or_adj_ci_low"] < r["or_adj"] < r["or_adj_ci_high"]
    assert r["assessable"] and r["reason_if_not_assessable"] == ""
    # below each pre-registered minimum -> not assessable, with the reason stated
    assert not M9.enrichment(u, y, M9.COVARS, n_loci=M9.MIN_LOCI - 1)["assessable"]
    y_few = np.zeros(600)
    y_few[:M9.MIN_POSITIVE_GENES - 1] = 1
    few = M9.enrichment(u, y_few, M9.COVARS, n_loci=10)
    assert not few["assessable"] and "minimum 20" in few["reason_if_not_assessable"] and np.isfinite(few["or_adj"])
    small = u.assign(amc=np.r_[np.ones(M9.MIN_AMC - 1), np.zeros(600 - M9.MIN_AMC + 1)])
    assert not M9.enrichment(small, y, M9.COVARS, n_loci=10)["assessable"]
    none = M9.enrichment(u, np.zeros(600), M9.COVARS, n_loci=0)                # no linked gene: nothing estimated
    assert not none["assessable"] and np.isnan(none["or_adj"]) and np.isnan(none["p_adj"])


def synthetic_links():
    """SYNTHETIC link table in the layout of data/processed/m9_links_*.parquet."""
    return pd.DataFrame({
        "annotation": ["A1", "A1", "A2", "A2", "A1"], "chrom": np.array([1, 1, 1, 1, 2], dtype=np.int8),
        "start": [100, 100, 150, 5000, 100], "end": [300, 300, 400, 5500, 300],
        "element_class": ["intergenic", "intergenic", "genic", "promoter", "genic"],
        "ensembl_gene_id": ["g1", "g2", "g1", "g3", "g5"], "self_promoter": [False, False, False, True, False],
        "score": np.array([0.5, 0.4, 0.3, 0.9, 0.6], dtype=np.float32), "in_ccre": [True, True, False, True, True]})


def test_variant_link_hits_uses_only_lifted_variants_and_all_links():
    links = synthetic_links()
    V = pd.DataFrame({"chr": np.array([1, 1, 1, 1, 2, 1], dtype=np.int8),
                      "pos_grch38": [200, 350, 5500, 5501, 300, 200],
                      "lift_status": ["lifted", "lifted", "lifted", "lifted", "lifted", "not_in_chain"]})
    h = M9.variant_link_hits(V, links)
    got = sorted(zip(h["v"], h["annotation"], h["ensembl_gene_id"]))
    assert got == [(0, "A1", "g1"), (0, "A1", "g2"), (0, "A2", "g1"), (1, "A2", "g1"), (2, "A2", "g3"), (4, "A1", "g5")]
    assert 5 not in set(h["v"]) and 3 not in set(h["v"])       # failed liftover / outside every element


def test_universe_table_definition_and_zscores():
    genes = synthetic_genes()
    expr = pd.DataFrame({"ensembl_gene_id": ["g1", "g2", "g3", "g4"], "expression": [1.0, 2.0, 3.0, 4.0]})
    u, info = M9.universe_table(synthetic_links(), genes, expr, amc={"H:1"})
    # g4 has expression but no link; g5 has a link but no expression -> both outside the universe
    assert u["ensembl_gene_id"].tolist() == ["g1", "g2", "g3"] and info["universe"] == 3
    assert info["linked_without_expression"] == 1 and info["amc_in_universe"] == 1
    assert u.set_index("ensembl_gene_id")["n_elements"].to_dict() == {"g1": 1, "g2": 1, "g3": 1}
    for c in M9.COVARS[:2]:
        assert abs(u[c].mean()) < 1e-12 and np.isclose(u[c].std(ddof=0), 1.0)
    assert np.allclose(M9.zscore(pd.Series([1.0, 2.0, 3.0])), [-1.224744871, 0, 1.224744871])


def test_add_loci_names_and_thresholds():
    V = pd.DataFrame({"study": ["S1"] * 4 + ["S2"], "chr": [1, 1, 1, 2, 1], "pos_grch37": [100, 400_000, 2_000_000, 50, 100],
                      "p": [1e-9, 1e-9, 1e-9, 1e-9, 1e-6]})
    out = M9.add_loci(V, M9.ALPHA, "locus")
    assert out["locus"].tolist() == ["S1:chr1:100-400000", "S1:chr1:100-400000", "S1:chr1:2000000-2000000",
                                     "S1:chr2:50-50", ""]
    assert M9.add_loci(V, M9.ALPHA_SUGGESTIVE, "locus")["locus"].iloc[4] == "S2:chr1:100-100"


def test_collapse_variants_and_mhc_mask():
    snps = pd.DataFrame({"chr": [1, 1, 1, 6], "pos": [10, 10, 20, 30_000_000], "p": [0.5, 0.01, 0.2, 0.3]})
    c = M9.collapse_variants(snps)
    assert c[["chr", "pos", "p"]].to_numpy().tolist() == [[1, 10, 0.01], [1, 20, 0.2], [6, 30_000_000, 0.3]]
    assert M9.in_mhc([6, 6, 6, 6, 5], [24_999_999, 25_000_000, 34_000_000, 34_000_001, 30_000_000]).tolist() == \
        [False, True, True, False, False]


def synthetic_annotation(acc, term, classification="tissue", n_re2g=1):
    files = [{"accession": f"{acc}F{i}", "output_type": "thresholded element gene links", "file_type": "bed bed3+",
              "status": "released", "md5sum": "0" * 32, "file_size": 10,
              "aliases": [f"lab:encode_re2g_predictions_x_DNaseOnly_thresholded_predictions"]} for i in range(n_re2g)]
    files.append({"accession": f"{acc}FA", "output_type": "thresholded element gene links", "file_type": "bed bed3+",
                  "status": "released", "md5sum": "1" * 32, "file_size": 20,
                  "aliases": ["lab:abc_predictions_x_DNaseOnly_thresholded_predictions"]})
    files.append({"accession": f"{acc}FX", "output_type": "element gene links", "file_type": "bed bed3+",
                  "status": "released", "md5sum": "2" * 32, "file_size": 30,
                  "aliases": ["lab:encode_re2g_predictions_x_DNaseOnly_full_predictions"]})
    return {"accession": acc, "biosample_ontology": {"term_name": term, "term_id": "X:1", "classification": classification},
            "experimental_input": [f"/experiments/E{acc}/"], "donor": "/human-donors/D1/", "assembly": ["GRCh38"],
            "date_released": "2025-01-01", "files": files}


def test_tissue_set_selection_rules():
    graph = [synthetic_annotation("A1", "muscle of back"), synthetic_annotation("A2", "heart"),        # SYNTHETIC
             synthetic_annotation("A3", "osteoblast", "primary cell"),
             synthetic_annotation("A4", "chondrocyte", "cell line"), synthetic_annotation("A5", "spinal cord")]
    ts = RG.select_tissue_set(graph)
    assert sorted(ts["annotation"]) == ["A1", "A3", "A5"]                       # other tissue / cell line excluded
    assert ts.set_index("annotation").loc["A1", "rE2G_file"] == "A1F0"
    assert ts.set_index("annotation").loc["A1", "ABC_file"] == "A1FA"
    assert set(ts["rE2G_variant"]) == {"DNaseOnly"} and set(ts["tissue_group"]) <= set(RG.TISSUE_GROUPS.values())
    with pytest.raises(ValueError):                                             # ambiguous file choice is an error
        RG.select_tissue_set([synthetic_annotation("A6", "limb", n_re2g=2)])


def test_tissue_group_map_excludes_non_target_tissues():
    for term in ("heart", "cardiac muscle cell", "smooth muscle cell of the brain vasculature", "tongue",
                 "tibial nerve", "stromal cell of bone marrow", "astrocyte of the spinal cord", "mesenchymal stem cell"):
        assert term not in RG.TISSUE_GROUPS
    assert RG.is_muscle_lineage("Skeletal muscle cells") and RG.is_muscle_lineage("Satellite cells")
    assert not RG.is_muscle_lineage("Smooth muscle cells") and not RG.is_muscle_lineage("Cardiomyocytes")
    assert not RG.is_muscle_lineage("Myeloid cells") and not RG.is_muscle_lineage("Stromal cells")


def test_read_links_both_layouts(tmp_path):
    re2g = ("#chr\tstart\tend\tname\tclass\tTargetGene\tTargetGeneEnsemblID\tTargetGeneTSS\tisSelfPromoter\tCellType\tScore\n"
            "chr1\t100\t600\tchr1:100-600\tpromoter\tAAA\tENSG01\t650\tTrue\tsyn\t0.9\n"
            "chrX\t5\t505\tchrX:5-505\tgenic\tBBB\tENSG02\t9000\tFalse\tsyn\t0.25\n")
    abc = ("#chr\tstart\tend\tname\tclass\tTargetGene\tTargetGeneEnsembl_ID\tisSelfPromoter\tABC.Score\tScore\n"
           "chr2\t100\t600\tx\tintergenic\tAAA\tENSG01\tFalse\t0.03\t0.03\n")
    for name, text in (("r.bed.gz", re2g), ("a.bed.gz", abc)):                  # SYNTHETIC files
        with gzip.open(tmp_path / name, "wt") as fh:
            fh.write(text)
    d = RG.read_links(tmp_path / "r.bed.gz", "rE2G")
    assert list(d.columns) == ["chrom", "start", "end", "element_class", "ensembl_gene_id", "self_promoter", "score"]
    assert d["self_promoter"].tolist() == [True, False] and d["ensembl_gene_id"].tolist() == ["ENSG01", "ENSG02"]
    a = RG.read_links(tmp_path / "a.bed.gz", "ABC")
    assert a["score"].tolist() == [0.03] and a["chrom"].tolist() == ["chr2"]


class FakeResponse:
    def __init__(self, body, status=200):
        self.body, self.status_code = body, status

    def iter_content(self, n):
        yield self.body


def test_fetch_encode_file_verifies_md5_and_records_portal_url(monkeypatch, tmp_path):
    blob = b"SYNTHETIC ENCODE file body"
    calls = []
    monkeypatch.setattr(RG.requests, "get", lambda url, **kw: calls.append(url) or FakeResponse(blob))
    monkeypatch.setattr(RG, "EXTERNAL", tmp_path)
    monkeypatch.setattr(RG.time, "sleep", lambda s: None)
    monkeypatch.setattr(F, "MANIFEST", tmp_path / "MANIFEST.json")
    monkeypatch.setattr(F, "FAILURES", tmp_path / "failures.jsonl")
    p = RG.fetch_encode_file("ENCFF000SYN", "encode/x/ENCFF000SYN.bed.gz", hashlib.md5(blob).hexdigest())
    man = json.loads((tmp_path / "MANIFEST.json").read_text())["encode/x/ENCFF000SYN.bed.gz"]
    assert p.read_bytes() == blob and man["sha256"] == hashlib.sha256(blob).hexdigest()
    assert man["url"] == "https://www.encodeproject.org/files/ENCFF000SYN/@@download/ENCFF000SYN.bed.gz"
    assert man["md5_verified_against_publisher"] is True and "Signature" not in man["url"]
    n = len(calls)
    RG.fetch_encode_file("ENCFF000SYN", "encode/x/ENCFF000SYN.bed.gz", hashlib.md5(blob).hexdigest())
    assert len(calls) == n                                                      # cached: no second request
    with pytest.raises(F.FetchError):                                           # wrong md5 -> rejected, logged
        RG.fetch_encode_file("ENCFF111SYN", "encode/x/ENCFF111SYN.bed.gz", "f" * 32, retries=2)
    assert not (tmp_path / "encode/x/ENCFF111SYN.bed.gz").exists()
    assert "ENCFF111SYN" in (tmp_path / "failures.jsonl").read_text()
    assert "encode/x/ENCFF111SYN.bed.gz" not in json.loads((tmp_path / "MANIFEST.json").read_text())


def test_atlas_flags_on_synthetic_sites():
    master = pd.DataFrame({"chrom": ["chr1", "chr1"], "start": [100, 1000], "end": [200, 1100],
                           "peak": ["chr1_100_200", "chr1_1000_1100"]})
    spec = pd.DataFrame({"chrom": ["chr1", "chr1"], "start": [100, 1000], "end": [200, 1100],
                         "feature": ["chr1_100_200", "chr1_1000_1100"],
                         "cell_type": ["Skeletal muscle cells", "Smooth muscle cells"]})
    f = M9.atlas_flags(np.array([1, 1, 1, 2]), np.array([150, 1050, 100, 150]), master, spec)
    assert f["atlas_site"].tolist() == ["chr1_100_200", "chr1_1000_1100", "", ""]
    assert f["atlas_muscle_cell_types"].tolist() == ["Skeletal muscle cells", "", "", ""]


def test_expression_level_is_mean_log2_tpm(tmp_path):
    gct = "v\n2 3\nName\tDescription\tT1\tT2\tT3\nENSG1.5\tA\t0\t1\t3\nENSG2.1_PAR_Y\tB\t5\t5\t5\nENSG2.1\tB\t7\t7\t7\n"
    with gzip.open(tmp_path / "syn.gct.gz", "wt") as fh:                        # SYNTHETIC
        fh.write(gct)
    e = M9.expression_level(tmp_path / "syn.gct.gz").set_index("ensembl_gene_id")["expression"]
    assert np.isclose(e["ENSG1"], (0 + 1 + 2) / 3) and np.isclose(e["ENSG2"], 3.0) and len(e) == 2


# ============================================================================= real intermediates and results
@pytest.fixture(scope="module")
def inter():
    return M9.load_intermediates(PROCESSED)


@pytest.fixture(scope="module")
def genes():
    return M9.gene_table()[0]


@pytest.fixture(scope="module")
def rerun(tmp_path_factory):
    """One fresh run of the runner into a temporary directory (offline, from the cache)."""
    out = tmp_path_factory.mktemp("m9_rerun")
    res = M9.run(out=out, links_out=out / "reusable.parquet")
    return out, res


def test_design_was_logged_before_results():
    log = (REPO_ROOT / "CHANGELOG_m9.md").read_text()
    assert M9.DESIGN_LOGGED_UTC[:19] in log and "## 1. Design (pre-registered)" in log
    assert log.index("## 1. Design (pre-registered)") < log.index("## 2.")
    assert "not LD-aware" in log
    flat = " ".join(log.split())
    for const in ("5e-8", "500,000 bp", "fewer than 20 genes", "fewer than 5 loci", "than 100 AMC genes"):
        assert const in flat, const
    assert (M9.ALPHA, M9.GAP, M9.MIN_POSITIVE_GENES, M9.MIN_LOCI, M9.MIN_AMC) == (5e-8, 500_000, 20, 5, 100)
    assert M9.PRIMARY_STUDY == "GCST008789" and M9.MIN_CHAIN_CONCORDANCE == 0.99


def test_named_genes_match_hgnc_ids():
    hg = pd.read_csv(EXTERNAL / "hgnc/hgnc_complete_set.txt", sep="\t", dtype=str, usecols=["hgnc_id", "symbol"])
    assert hg[hg["hgnc_id"].isin(M9.NAMED)].set_index("hgnc_id")["symbol"].to_dict() == M9.NAMED


def test_tissue_set_schema_and_rules(inter):
    ts = inter["tissue"]
    assert ts["annotation"].is_unique and set(ts["term"]) <= set(RG.TISSUE_GROUPS)
    assert (ts["tissue_group"] == ts["term"].map(RG.TISSUE_GROUPS)).all()
    assert set(ts["classification"]) <= set(RG.ALLOWED_CLASSIFICATIONS)
    assert set(ts["assembly"]) == {"GRCh38"} and set(ts["assay"]) == {"DNase-seq"}
    assert set(ts["rE2G_variant"]) == {"DNaseOnly"} and set(ts["ABC_variant"]) == {"DNaseOnly"}
    assert ts["rE2G_md5"].str.fullmatch(r"[0-9a-f]{32}").all() and ts["ABC_md5"].str.fullmatch(r"[0-9a-f]{32}").all()
    assert ts["rE2G_file"].is_unique and ts["ABC_file"].is_unique and ts["life_stage"].notna().all()
    assert inter["report"]["tissue_set"]["annotations"] == len(ts)


def test_manifest_entries_cover_every_source_file(inter):
    ent = json.loads((RAW / "MANIFEST_m9_entries.json").read_text())
    ts = inter["tissue"]
    for model in RG.LINK_MODELS:
        for r in ts.itertuples():
            e = ent[RG.link_file_name(model, getattr(r, f"{model}_file"))]
            assert e["md5"] == getattr(r, f"{model}_md5") and e["bytes"] == getattr(r, f"{model}_bytes")
            assert e["md5_verified_against_publisher"] is True and len(e["sha256"]) == 64
            assert e["url"].startswith("https://www.encodeproject.org/files/")
    for name in (RG.CHAIN_NAME, f"encode/ccre/{RG.CCRE_FILE['accession']}.bed.gz", "encode/meta/re2g_annotation_search.json",
                 "encode/meta/tissue_set_experiments.json", *[f"geo/GSE149683/{v}" for v in RG.ATLAS_FILES.values()]):
        assert name in ent and len(ent[name]["sha256"]) == 64, name
    for acc, s in G.STUDIES.items():                           # GWAS files: same content as recorded by M3
        e = ent[f"gwas/{acc}/{s['file']}"]
        assert e["sha256"] == inter["report"]["gwas"][acc]["source"]["sha256"] and e["md5_verified_against_publisher"]
    for name, e in ent.items():                                # every cached file that is present has the recorded hash
        p = EXTERNAL / name
        if p.exists():
            assert sha(p) == e["sha256"], name
    assert (EXTERNAL / RG.CHAIN_NAME).exists()


def test_chain_file_is_verified_against_ensembl_positions(inter):
    path = EXTERNAL / RG.CHAIN_NAME
    md5 = hashlib.md5(path.read_bytes()).hexdigest()
    listed = dict(reversed(l.split()) for l in (EXTERNAL / "ensembl/assembly_mapping_CHECKSUMS.txt").read_text().splitlines()
                  if len(l.split()) == 2)
    assert listed["GRCh37_to_GRCh38.chain.gz"] == md5                           # publisher checksum
    ch = RG.Chain(path)
    assert ch.source_overlaps() == 0                                            # single coverage of GRCh37
    v = RG.verify_chain(ch, [(EXTERNAL / a, EXTERNAL / b) for a, b in M9.SENTINEL_PAIRS])
    assert v == inter["report"]["chain"]["verification"]
    assert v["n_rsids_compared"] >= 100 and v["concordance"] >= M9.MIN_CHAIN_CONCORDANCE
    # the stored GRCh38 positions are reproduced from the GRCh37 positions with this chain file
    V = inter["variants"]
    y, st = RG.lift_table(ch, V["chr"].to_numpy(), V["pos_grch37"].to_numpy())
    assert (y == V["pos_grch38"].to_numpy()).all()
    assert [RG.LIFT_STATUS[int(s)] for s in st] == V["lift_status"].tolist()


def test_link_tables_schema_and_invariants(inter):
    ts = inter["tissue"]
    for model, L in inter["links"].items():
        assert list(L.columns) == ["annotation", "chrom", "start", "end", "element_class", "ensembl_gene_id",
                                   "self_promoter", "score", "in_ccre"]
        assert L["chrom"].between(1, 22).all() and (L["start"] < L["end"]).all() and (L["start"] >= 0).all()
        assert set(L["annotation"].astype(str).unique()) == set(ts["annotation"])
        assert L["ensembl_gene_id"].astype(str).str.fullmatch(r"ENSG\d{11}").all()
        assert (L["score"] > 0).all() and (L["score"] <= 1).all()
        assert set(L["element_class"].astype(str).unique()) <= {"genic", "intergenic", "promoter"}
        info = inter["report"]["links"][model]
        assert len(L) == info["rows_kept"] == info["rows_in_files"] - info["rows_not_on_autosomes"]
        key = L["chrom"].to_numpy().astype(np.int64) * 10**10 + L["start"].to_numpy()
        assert (np.diff(key) >= 0).all()                                        # sorted by (chromosome, start)
        # upstream files repeat an (element, Ensembl ID) pair when one Ensembl ID carries two symbols / TSSs;
        # the rows are kept as distributed and counted (the analysis uses set semantics per Ensembl ID)
        dup = L.duplicated(["annotation", "chrom", "start", "end", "ensembl_gene_id"], keep=False)
        assert int(dup.sum()) == info["rows_with_repeated_element_gene_pair"] < 0.01 * len(L)
        assert L.loc[dup, "ensembl_gene_id"].astype(str).nunique() == info["ensembl_ids_with_repeated_pairs"]


def test_variant_table_schema_and_invariants(inter):
    V, rep = inter["variants"], inter["report"]["gwas"]
    assert list(V.columns) == ["study", "chr", "pos_grch37", "rsid", "p", "pos_grch38", "lift_status", "atlas_site",
                               "atlas_muscle_cell_types"]
    assert set(V["study"]) == set(G.STUDIES) and not V.duplicated(["study", "chr", "pos_grch37"]).any()
    assert (V["p"] < M9.ALPHA_SUGGESTIVE).all() and (V["p"] >= G.P_FLOOR).all()
    assert not M9.in_mhc(V["chr"].to_numpy(), V["pos_grch37"].to_numpy()).any()
    ok = V["lift_status"] == "lifted"
    assert (V.loc[ok, "pos_grch38"] > 0).all() and (V.loc[~ok, "pos_grch38"] == -1).all()
    for acc, r in rep.items():
        d = V[V["study"] == acc]
        assert len(d) == r["n_p_below_1e-5_outside_mhc"] and int((d["p"] < M9.ALPHA).sum()) == r["n_p_below_5e-8_outside_mhc"]
        for scope, c in r["liftover"].items():
            assert sum(c[k] for k in RG.LIFT_STATUS.values()) == c["n"], (acc, scope)
        assert r["liftover"]["all_variants"]["n"] == r["variants"]
        assert r["liftover"]["p_below_1e-5_outside_mhc"]["lifted"] == int((d["lift_status"] == "lifted").sum())
        assert r["source"]["md5_verified_against_publisher"] is True
        assert r["variants"] + r["duplicate_positions_collapsed"] == r["rows_after_read_sumstats"]


def test_result_files_and_primary_schema():
    assert sorted(p.name for p in OUT.iterdir() if p.is_file()) == sorted(RESULT_FILES)
    assert (PROCESSED / "m9_ais_locus_gene_links.parquet").exists()
    p = json.loads((OUT / "m9_primary_test.json").read_text())
    assert PRIMARY_KEYS <= set(p)
    assert p["step"] == "M9" and p["design_logged_utc"] == M9.DESIGN_LOGGED_UTC and p["covariate_adjusted"] is True
    assert p["outcome"] in ("supported", "not supported", "not assessable")
    assert isinstance(p["caveats"], list) and any("not LD-aware" in c for c in p["caveats"])
    g = p["n_by_group"]
    assert g["amc"] + g["other"] == p["n_total"] and g["amc_linked"] + g["other_linked"] == g["linked_total"]
    if p["outcome"] == "not assessable":
        assert p["p_value"] is None and p["effect"] is None and p["reason_if_not_assessable"]
    else:                                                       # the label follows the pre-registered rule
        assert p["reason_if_not_assessable"] == "" and 0 <= p["p_value"] <= 1
        assert p["ci95"][0] < p["effect"] < p["ci95"][1]
        assert (p["outcome"] == "supported") == (p["p_value"] < 0.05 and p["effect"] > 1)
        assert g["linked_total"] >= M9.MIN_POSITIVE_GENES and g["contributing_loci"] >= M9.MIN_LOCI
        assert g["amc"] >= M9.MIN_AMC


def test_primary_test_is_reproduced_from_the_gene_table():
    """Independent refit of the primary model from results/m9/gene_level_table.parquet."""
    gl = pd.read_parquet(OUT / "gene_level_table.parquet")
    p = json.loads((OUT / "m9_primary_test.json").read_text())
    y = gl[f"y_{M9.PRIMARY_STUDY}"].to_numpy(float)
    assert len(gl) == p["n_total"] and int(gl["amc"].sum()) == p["n_by_group"]["amc"]
    assert int(y.sum()) == p["n_by_group"]["linked_total"] and int((y * gl["amc"]).sum()) == p["n_by_group"]["amc_linked"]
    z = lambda x: (x - x.mean()) / x.std(ddof=0)
    X = pd.DataFrame({"const": 1.0, "amc": gl["amc"].astype(float), "a": z(np.log10(gl["length"].astype(float))),
                      "b": z(gl["expression"]), "c": z(np.log2(gl["n_elements"].astype(float)))})
    assert np.allclose(X[["a", "b", "c"]].to_numpy(), gl[M9.COVARS].to_numpy())
    f = S.firth_logistic(X, y, test=["amc"]).set_index("term").loc["amc"]
    sec = pd.read_csv(OUT / "secondary_tests.csv").set_index("analysis")
    row = sec.loc["primary"]
    assert np.isclose(row["or_adj"], np.exp(f["beta"]), rtol=1e-8) and np.isclose(row["p_adj"], f["p_plrt"], rtol=1e-8)
    assert np.isclose(row["or_adj_ci_low"], np.exp(f["ci_low"]), rtol=1e-8)
    if p["outcome"] != "not assessable":
        assert np.isclose(p["effect"], row["or_adj"], rtol=1e-8) and np.isclose(p["p_value"], row["p_adj"], rtol=1e-8)
    assert gl["hgnc_id"].is_unique and (gl["n_elements"] >= 1).all() and gl["expression"].notna().all()
    key = gl["chr"].to_numpy().astype(np.int64) * 10**10 + gl["start"].to_numpy()
    assert (np.diff(key) >= 0).all()                            # genomic order (needed by the circular shift)


def test_primary_outcome_equals_brute_force_overlap(inter, genes):
    """y(g) recomputed with plain loops over variants and link rows (no interval helper)."""
    V, L = inter["variants"], inter["links"]["rE2G"]
    v = V[(V["study"] == M9.PRIMARY_STUDY) & (V["p"] < M9.ALPHA) & (V["lift_status"] == "lifted")]
    linked = set()
    for c, d in v.groupby("chr"):
        Lc = L[L["chrom"] == c]
        s, e, g = Lc["start"].to_numpy(), Lc["end"].to_numpy(), Lc["ensembl_gene_id"].astype(str).to_numpy()
        for p in d["pos_grch38"].to_numpy():
            linked.update(g[(s < p) & (p <= e)])
    gl = pd.read_parquet(OUT / "gene_level_table.parquet")
    want = set(gl["ensembl_gene_id"]) & linked
    assert set(gl.loc[gl[f"y_{M9.PRIMARY_STUDY}"] == 1, "ensembl_gene_id"]) == want
    assert set(gl["ensembl_gene_id"]) <= set(genes["ensembl_gene_id"])


def test_linked_element_counts_equal_python_loop(inter):
    L = inter["links"]["rE2G"]
    gl = pd.read_parquet(OUT / "gene_level_table.parquet")
    pick = gl.sample(25, random_state=SEED)
    for r in pick.itertuples():
        d = L[L["ensembl_gene_id"].astype(str) == r.ensembl_gene_id]
        d = d[["chrom", "start", "end"]].drop_duplicates()
        # union elements are defined on ALL tissue-set elements, so merge every element near this gene's elements
        n = 0
        for c, dd in d.groupby("chrom"):
            lo, hi = dd["start"].min() - 50_000, dd["end"].max() + 50_000
            near = L[(L["chrom"] == c) & (L["end"] > lo) & (L["start"] < hi)][["start", "end"]].drop_duplicates()
            near = near.sort_values(["start", "end"]).to_numpy()
            merged, cur = [], list(near[0])
            for a, b in near[1:]:
                if a < cur[1]:
                    cur[1] = max(cur[1], b)
                else:
                    merged.append(cur)
                    cur = [a, b]
            merged.append(cur)
            merged = np.array(merged)
            idx = np.searchsorted(merged[:, 0], dd["start"].to_numpy(), side="right") - 1
            n += len(set(idx.tolist()))
        assert n == r.n_elements, r.ensembl_gene_id


def test_secondary_tables_are_coherent():
    sec = pd.read_csv(OUT / "secondary_tests.csv")
    assert set(sec["analysis"]) == {"primary", "S2", "S3a", "S3b", "S4", "S5", "S6", "S7a", "S7b", "S8"}
    assert (sec["n_amc_positive"] + sec["n_other_positive"] == sec["n_positive"]).all()
    assert (sec["n_amc"] + sec["n_other"] == sec["n_total"]).all()
    want = (sec["n_positive"] >= M9.MIN_POSITIVE_GENES) & (sec["n_loci"] >= M9.MIN_LOCI) & (sec["n_amc"] >= M9.MIN_AMC)
    assert (sec["assessable"] == want).all()
    assert sec.loc[~sec["assessable"], "reason_if_not_assessable"].notna().all()
    est = sec.dropna(subset=["or_adj"])
    assert ((est["or_adj_ci_low"] < est["or_adj"]) & (est["or_adj"] < est["or_adj_ci_high"])).all()
    assert est["p_adj"].between(0, 1).all() and est["p_unadj"].between(0, 1).all()      # both models are reported
    assert sec["ld_label"].str.contains("not LD-aware").all()
    assert set(sec.loc[sec["analysis"] == "S2", "study"]) == set(G.STUDIES) - {M9.PRIMARY_STUDY}
    assert sec.loc[sec["analysis"] == "S4", "alpha"].iloc[0] == M9.ALPHA_SUGGESTIVE
    s9 = json.loads((OUT / "s9_circular_shift.json").read_text())
    for acc in G.STUDIES:
        if s9[acc] is not None:
            assert 0 < s9[acc]["p_one_sided"] <= 1
            assert np.isclose(s9[acc]["p_one_sided"], (1 + s9[acc]["n_shifts_ge_observed"]) / (s9[acc]["n_shifts"] + 1))
    assert "POST HOC" in s9["post_hoc_S4_suggestive_threshold"]["note"]


def test_s1_contrast_uses_m0_covariates_and_reports_both_models():
    s1 = pd.read_csv(OUT / "s1_intersection_vs_amc_only.csv")
    assert set(s1["study"]) == set(G.STUDIES)
    cov = pd.read_parquet(PROCESSED / "gene_covariates.parquet")
    gl = pd.read_parquet(OUT / "gene_level_table.parquet")
    d = M0.design(cov[cov["in_A"] & cov["hgnc_id"].isin(set(gl["hgnc_id"]))])
    assert (s1["n_complete_cases"] == len(d)).all() and (s1["n_complete_cases"] <= s1["n_amc_in_universe"]).all()
    assert (s1["n_intersection_linked"] + s1["n_amc_only_linked"] == s1["n_amc_linked"]).all()
    for r in s1.itertuples():
        if r.status == "assessed":                              # naive and adjusted estimates are both present
            assert r.n_linked_complete_cases >= M9.MIN_AMC_POSITIVE_S1
            assert np.isfinite(r.or_naive) and np.isfinite(r.or_adj) and 0 <= r.p_adj <= 1 and 0 <= r.p_naive <= 1
            x = d["hgnc_id"].isin(set(gl.loc[gl[f"y_{r.study}"] == 1, "hgnc_id"])).to_numpy().astype(float)
            c = M0.contrast_one(d, d["in_S"].to_numpy(float), x)
            assert np.isclose(c["or_adj"], r.or_adj, rtol=1e-8) and np.isclose(c["p_naive"], r.p_naive, rtol=1e-8)
        else:
            assert r.status.startswith("not assessable") and r.n_linked_complete_cases < M9.MIN_AMC_POSITIVE_S1


def test_locus_tables_follow_the_distance_window(inter):
    loci = pd.read_csv(OUT / "locus_table.csv")
    V = inter["variants"]
    Vg = V[V["p"] < M9.ALPHA]
    assert int(loci["n_variants"].sum()) == len(Vg) and loci["locus_id"].is_unique
    for r in loci.itertuples():
        d = Vg[(Vg["study"] == r.study) & (Vg["chr"] == r.chr) & Vg["pos_grch37"].between(r.start_grch37, r.end_grch37)]
        assert len(d) == r.n_variants and np.isclose(d["p"].min(), r.lead_p, rtol=1e-9)
        assert (np.diff(np.sort(d["pos_grch37"].to_numpy())) <= M9.GAP).all()
        assert r.n_variants_in_rE2G_element <= r.n_variants and r.n_variants_in_ABC_element <= r.n_variants
    for (study, c), d in loci.groupby(["study", "chr"]):
        d = d.sort_values("start_grch37")
        assert (d["start_grch37"].to_numpy()[1:] - d["end_grch37"].to_numpy()[:-1] > M9.GAP).all()
    assert loci["ld_label"].str.contains("not LD-aware").all()
    named = pd.read_csv(OUT / "named_gene_loci.csv")
    assert len(named) == len(M9.NAMED) * len(G.STUDIES) and set(named["gene"]) == set(M9.NAMED.values())
    assert set(named["hgnc_id"]) == set(M9.NAMED) and named["ld_label"].str.contains("not LD-aware").all()
    has = named["best_p_within_500kb"].notna()
    assert (named.loc[has, "best_variant_is_gws"] == (named.loc[has, "best_p_within_500kb"] < M9.ALPHA)).all()
    lg = pd.read_csv(OUT / "list_genes_at_gws_loci.csv")
    harm = pd.read_parquet(PROCESSED / "harmonized_gene_sets.parquet").set_index("hgnc_id")
    assert set(lg["hgnc_id"]) <= set(harm.index) and set(lg["locus_id"]) <= set(loci["locus_id"])
    assert (lg["partition"] == lg["hgnc_id"].map(harm["partition"])).all()
    assert (lg["linked_rE2G"] | lg["linked_ABC"] | lg["nearest_gene_of_a_variant"] | lg["within_10kb_of_a_variant"]).all()


def test_reusable_link_table_schema_and_consistency(inter, genes):
    R = pd.read_parquet(PROCESSED / "m9_ais_locus_gene_links.parquet")
    need = {"gwas_accession", "locus_id_gws", "locus_id_suggestive", "chr", "pos_grch37", "pos_grch38", "rsid", "p",
            "genome_wide_significant", "element_grch38", "element_start_grch38", "element_end_grch38",
            "element_class", "element_overlaps_ccre", "encode_annotation", "biosample_term", "tissue_group",
            "life_stage", "link_source", "link_score", "ensembl_gene_id", "hgnc_id", "in_gene_model", "partition",
            "ld_label"}
    assert need <= set(R.columns) and len(R) > 0
    assert set(R["link_source"]) <= set(RG.LINK_MODELS) and set(R["gwas_accession"]) <= set(G.STUDIES)
    assert ((R["element_start_grch38"] < R["pos_grch38"]) & (R["pos_grch38"] <= R["element_end_grch38"])).all()
    assert (R["genome_wide_significant"] == (R["p"] < M9.ALPHA)).all() and (R["p"] < M9.ALPHA_SUGGESTIVE).all()
    assert ((R["locus_id_gws"] != "") == R["genome_wide_significant"]).all() and (R["locus_id_suggestive"] != "").all()
    assert set(R["encode_annotation"]) <= set(inter["tissue"]["annotation"])
    m = genes.set_index("ensembl_gene_id")["hgnc_id"]
    assert (R["hgnc_id"].fillna("") == R["ensembl_gene_id"].map(m).fillna("")).all()   # joined by Ensembl ID
    assert (R["in_gene_model"] == R["hgnc_id"].notna()).all()
    gl = pd.read_parquet(OUT / "gene_level_table.parquet")
    k = (R["gwas_accession"] == M9.PRIMARY_STUDY) & R["genome_wide_significant"] & (R["link_source"] == "rE2G")
    assert set(gl.loc[gl[f"y_{M9.PRIMARY_STUDY}"] == 1, "hgnc_id"]) == set(R.loc[k, "hgnc_id"].dropna()) & set(gl["hgnc_id"])
    assert R["ld_label"].str.contains("not LD-aware").all()


def test_universe_summary_and_liftover_report(inter):
    s = json.loads((OUT / "universe_summary.json").read_text())
    gl = pd.read_parquet(OUT / "gene_level_table.parquet")
    u = s["universes"]["rE2G|all"]
    assert u["universe"] == len(gl) and u["universe"] == u["link_target_genes_in_gene_model"] - u["linked_without_expression"]
    assert u["amc_in_universe"] == int(gl["amc"].sum()) <= s["list_genes"]["amc_in_gene_model"] <= s["list_genes"]["amc_total"]
    assert s["list_genes"]["amc_total"] - s["list_genes"]["amc_in_gene_model"] == len(s["list_genes"]["amc_not_in_gene_model"])
    lift = json.loads((OUT / "liftover_report.json").read_text())
    assert lift["chain_verified"] is (lift["chain_file"]["verification"]["concordance"] >= M9.MIN_CHAIN_CONCORDANCE)
    assert set(lift["per_study"]) == set(G.STUDIES)
    for acc, r in lift["per_study"].items():
        a = r["all_variants"]
        assert a["n"] - a["lifted"] == a["not_in_chain"] + a["multiple_blocks"] + a["different_chromosome"]


def test_runner_is_deterministic_and_matches_committed_results(rerun, tmp_path):
    """run() regenerates every result file and the reusable link table byte for byte, twice."""
    out1, _ = rerun
    M9.run(out=tmp_path, links_out=tmp_path / "reusable.parquet")
    names = sorted(RESULT_FILES + ["reusable.parquet"])
    assert sorted(p.name for p in out1.iterdir() if p.is_file()) == names
    assert sorted(p.name for p in tmp_path.iterdir() if p.is_file()) == names
    for n in names:
        committed = PROCESSED / "m9_ais_locus_gene_links.parquet" if n == "reusable.parquet" else OUT / n
        assert sha(out1 / n) == sha(tmp_path / n), n
        assert sha(out1 / n) == sha(committed), n


def test_run_reports_missing_intermediates(tmp_path):
    with pytest.raises(FileNotFoundError):
        M9.run(out=tmp_path / "o", processed=tmp_path / "empty", links_out=tmp_path / "r.parquet")
