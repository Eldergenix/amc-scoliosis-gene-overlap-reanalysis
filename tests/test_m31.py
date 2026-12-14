"""M31 gate: per-type aggregation, M8 specificity reuse, ID mapping rules, Firth contrasts, schemas, provenance and
reproducibility.

Fixtures labelled SYNTHETIC are invented inputs for testing logic only; they are never written to results/.
No test asserts an empirical outcome (no test depends on the size, sign or significance of any association).
"""
import gzip
import hashlib
import json
import math

import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from amc_sc import PROCESSED, RAW, REPO_ROOT, RESULTS, SEED
from amc_sc import fetch as F
from amc_sc import firthx as FX
from amc_sc import m0 as M0
from amc_sc import m31 as M31
from amc_sc import modelorg as MO
from amc_sc import proprio as PR
from amc_sc import stats as S

OUT = RESULTS / "m31"
RESULT_FILES = ["amc_gene_scores.csv", "atlas_celltypes.csv", "id_mapping_summary.csv", "m31_primary_test.json",
                "marker_qc.csv", "model_results.csv", "power_context.json", "sources_and_settings.json"]
PRIMARY_KEYS = ["step", "question", "primary_test", "design_logged_utc", "n_total", "n_by_group", "effect_name",
                "effect", "ci95", "p_value", "outcome", "reason_if_not_assessable", "covariate_adjusted", "caveats"]
ONE, TWO = "one-sided (OR > 1)", "two-sided"


def _hashes():
    files = [OUT / f for f in sorted(p.name for p in OUT.iterdir() if not p.name.startswith("."))] + [M31.SCORES_FILE]
    return {str(p.relative_to(REPO_ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in files}


@pytest.fixture(scope="module")
def run_offline():
    """Run the runner twice with the network disabled; return (result of run 2, hashes 1, hashes 2)."""
    import requests

    def no_network(*a, **k):
        raise AssertionError("M31 runner attempted a network request; it must run offline from the cache")
    mp = pytest.MonkeyPatch()
    mp.setattr(requests, "request", no_network)
    mp.setattr(requests.Session, "request", no_network)
    try:
        M31.run()
        h1 = _hashes()
        res = M31.run()
        h2 = _hashes()
    finally:
        mp.undo()
    return res, h1, h2


@pytest.fixture(scope="module")
def res(run_offline):
    return run_offline[0]


# ================================================================================ aggregation and specificity
def test_aggregate_sc_matches_bruteforce_synthetic():
    rng = np.random.default_rng(SEED)                                 # SYNTHETIC counts and labels
    C = rng.poisson(0.7, size=(40, 30)) * rng.integers(0, 2, size=(40, 30))
    C[0, :] += 1                                                      # no empty cell
    labels = np.array(list("aabbbcccdd" * 3), dtype=object)
    E, Fr, n = PR.aggregate_sc(sp.csr_matrix(C), labels, ["a", "b", "c"])
    U = C.sum(0)
    for j, t in enumerate(["a", "b", "c"]):
        cells = np.where(labels == t)[0]
        assert n[j] == len(cells)
        for g in range(C.shape[0]):
            ref = np.mean([math.log1p(1e4 * C[g, c] / U[c]) for c in cells])
            assert E[g, j] == pytest.approx(ref, rel=1e-12, abs=1e-12)
            assert Fr[g, j] == pytest.approx(np.mean(C[g, cells] > 0))


def test_aggregate_sc_rejects_empty_cells_and_types():
    C = sp.csr_matrix(np.array([[1, 0], [0, 0]]))                     # SYNTHETIC
    with pytest.raises(ValueError):
        PR.aggregate_sc(C, np.array(["a", "a"], dtype=object), ["a"])
    with pytest.raises(ValueError):
        PR.aggregate_sc(sp.csr_matrix(np.array([[1, 2]])), np.array(["a", "a"], dtype=object), ["a", "b"])


def test_included_types_rule():
    lab = np.array(["x"] * 25 + ["y"] * 19 + ["Unknown"] * 40 + ["z"] * 20, dtype=object)   # SYNTHETIC
    assert PR.included_types(lab, ("Unknown",)) == ["x", "z"]


def test_specificity_is_the_m8_definition_and_bounded():
    rng = np.random.default_rng(SEED)                                 # SYNTHETIC
    E = rng.gamma(1.0, 1.0, size=(50, 7))
    E[3] = 0.0
    Z, U = PR.specificity_frame(E, list("abcdefg"))
    ref = (E - E.mean(1, keepdims=True)) / np.where(E.std(1, keepdims=True) == 0, 1, E.std(1, keepdims=True))
    ref[3] = 0.0
    assert np.allclose(Z.to_numpy(), ref) and bool(U.iloc[3]) and U.sum() == 1
    ok = ~U.to_numpy()
    assert np.allclose(Z.to_numpy()[ok].mean(1), 0) and np.allclose(Z.to_numpy()[ok].std(1), 1)
    assert np.abs(Z.to_numpy()).max() <= math.sqrt(7 - 1) + 1e-9


# ============================================================================================== ID mapping
@pytest.fixture()
def synthetic_mgi():
    """SYNTHETIC MGI report and synonym table in the layouts used by proprio."""
    rep = pd.DataFrame({"MGI Accession ID": ["MGI:1", "MGI:2", "MGI:3", "MGI:4"],
                        "Marker Symbol": ["Aa", "Bb", "Cc", "Dd"],
                        "Ensembl Gene ID": ["ENSMUSG01", "ENSMUSG02", "ENSMUSG02", None]})
    syn = pd.DataFrame({"synonym": ["oldA", "amb", "amb", "oldC", "Bb2"],
                        "mgi_id": ["MGI:1", "MGI:2", "MGI:3", "MGI:3", "MGI:2"]})
    return rep, syn


def test_map_mouse_symbols_rules_synthetic(synthetic_mgi):
    rep, syn = synthetic_mgi
    m = PR.map_mouse_symbols(["Aa", "oldC", "amb", "Zz", "1-Mar", "1-Mar", "Bb", "Bb2"], rep, syn)
    assert m["route"].tolist() == ["current_symbol", "synonym", "ambiguous_synonym", "unmapped", "duplicate_symbol",
                                   "duplicate_symbol", "duplicate_target", "duplicate_target"]
    assert m["mgi_id"].tolist()[:2] == ["MGI:1", "MGI:3"] and m["mgi_id"].iloc[2:].isna().all()
    m0 = PR.map_mouse_symbols(["Aa", "oldC"], rep, None)               # contingency: no synonym step
    assert m0["route"].tolist() == ["current_symbol", "unmapped"]


def test_map_mouse_ensembl_rules_synthetic(synthetic_mgi):
    rep, _ = synthetic_mgi
    m = PR.map_mouse_ensembl(["ENSMUSG01", "ENSMUSG02", "ENSMUSG09", "ENSMUSG01"], rep)
    assert m["route"].tolist() == ["duplicate_id", "unmapped", "unmapped", "duplicate_id"]
    m = PR.map_mouse_ensembl(["ENSMUSG01", "ENSMUSG02"], rep)
    assert m["route"].tolist() == ["ensembl_id", "unmapped"] and m["mgi_id"].iloc[0] == "MGI:1"


def test_map_human_symbols_rules_synthetic():
    hg = pd.DataFrame({"hgnc_id": ["HGNC:1", "HGNC:2", "HGNC:3", "HGNC:4", "HGNC:5"],   # SYNTHETIC
                       "symbol": ["ADGRG6", "CRPPA", "AAA1", "BBB1", "WDR1"],
                       "status": ["Approved", "Approved", "Approved", "Approved", "Entry Withdrawn"],
                       "prev_symbol": ["GPR126", "ISPD", "OLD", "OLD", None],
                       "alias_symbol": ["VIGR", "IspD2", None, "XAL", None]})
    m = PR.map_human_symbols(["GPR126", "ADGRG6x", "OLD", "XAL", "WDR1", "CRPPA", "ISPD", "IspD2"], hg)
    assert m["route"].tolist()[:5] == ["previous_symbol", "unmapped", "unmapped", "alias_symbol", "unmapped"]
    assert m["hgnc_id"].iloc[0] == "HGNC:1" and m["hgnc_id"].iloc[3] == "HGNC:4"
    assert m["route"].tolist()[5:] == ["duplicate_target"] * 3      # CRPPA, ISPD, IspD2 all -> HGNC:2


def test_one_to_one_pairs_match_modelorg_definition():
    pairs = PR.one_to_one_pairs()
    assert pairs["hgnc_id"].is_unique and pairs["mgi_id"].is_unique
    allp = MO.load_mouse_orthology()
    lab = pd.DataFrame({"mgi_id": sorted(set(allp["mgi_id"])), "flag": False})
    th = MO.to_human(lab, allp, "mgi_id", ["flag"], [], [])
    assert set(th.loc[th["one_to_one"], "hgnc_id"]) == set(pairs["hgnc_id"])


def test_mouse_to_human_attaches_values_in_row_order_synthetic():
    mapped = pd.DataFrame({"mgi_id": ["MGI:2", None, "MGI:1"]})       # SYNTHETIC
    vals = pd.DataFrame({"v": [2.0, 9.0, 1.0]})
    pairs = pd.DataFrame({"hgnc_id": ["HGNC:10", "HGNC:20"], "mgi_id": ["MGI:1", "MGI:2"]})
    out = PR.mouse_to_human(mapped, vals, pairs).set_index("hgnc_id")["v"]
    assert out.to_dict() == {"HGNC:20": 2.0, "HGNC:10": 1.0}


# ============================================================================================ Firth contrasts
def _synthetic_frame(n=160, seed=SEED):
    rng = np.random.default_rng(seed)                                 # SYNTHETIC genes, covariates and labels
    df = pd.DataFrame({"hgnc_id": [f"HGNC:{i}" for i in range(1, n + 1)],
                       "cds_length": rng.integers(300, 20000, n).astype(float),
                       "LOEUF": rng.uniform(0.1, 1.8, n), "pubmed_count": rng.integers(0, 3000, n).astype(float),
                       "gtex_tau": rng.uniform(0.2, 1.0, n), "score": rng.normal(size=n)})
    df["y"] = (rng.uniform(size=n) < 0.5).astype(float)
    return df


def test_contrast_matches_independent_firth_implementation():
    df = _synthetic_frame()
    rows = M31.contrast(df, ["score"], analysis="t", role="t", dataset="syn", sided=ONE)
    d = M0.design(df)
    x = (d["score"] - d["score"].mean()) / d["score"].std(ddof=0)
    for r, cv in zip(rows, ([], M0.COVARS)):
        X = d[["const"] + cv].assign(x=x)
        ref = S.firth_logistic(X, d["y"].to_numpy(float), test=["x"]).set_index("term").loc["x"]
        assert r["beta"] == pytest.approx(ref["beta"], abs=1e-6)
        assert r["p_two_sided"] == pytest.approx(ref["p_plrt"], abs=1e-6)
        assert r["ci95_low"] < r["odds_ratio"] < r["ci95_high"]
        assert r["p_one_sided"] == pytest.approx(M31.one_sided_p(r["p_two_sided"], r["beta"]))


def test_contrast_minimum_sizes_and_zero_sd_give_counts_only():
    df = _synthetic_frame(n=90)
    rows = M31.contrast(df, ["score"], analysis="t", role="t", dataset="syn", sided=ONE)
    assert len(rows) == 2 and not any(r["assessable"] for r in rows) and all(np.isnan(r["odds_ratio"]) for r in rows)
    df = _synthetic_frame().assign(score=1.0)
    rows = M31.contrast(df, ["score"], analysis="t", role="t", dataset="syn", sided=ONE)
    assert len(rows) == 2 and all("SD of score is 0" in r["reason_not_assessable"] for r in rows)


def test_contrast_joint_rows_and_two_sided_rule():
    df = _synthetic_frame()
    df["score2"] = np.random.default_rng(1).normal(size=len(df))      # SYNTHETIC
    rows = M31.contrast(df, ["score", "score2"], analysis="j", role="t", dataset="syn", sided=TWO,
                        models=("adjusted",), joint=True)
    assert [r["term"] for r in rows] == ["score", "score2", "joint"] and rows[2]["df"] == 2
    assert all(np.isnan(r["p_one_sided"]) for r in rows) and 0 <= rows[2]["p_two_sided"] <= 1


def test_one_sided_p_rule():
    assert M31.one_sided_p(0.04, 0.3) == pytest.approx(0.02)
    assert M31.one_sided_p(0.04, -0.3) == pytest.approx(0.98)


def test_power_context_formula_synthetic():
    df = _synthetic_frame()
    pw = M31.power_context(df, "score")
    d = M0.design(df)
    p = d["y"].mean()
    ref = math.exp((M31.Z95 + M31.Z80) / math.sqrt(len(d) * p * (1 - p) * (1 - pw["r2_score_on_covariates"])))
    assert pw["min_detectable_or_per_sd"] == pytest.approx(ref) and 0 <= pw["r2_score_on_covariates"] < 1


# =================================================================================== real files (structure)
def test_real_dataset_layouts_and_author_labels():
    g, lab, M = PR.read_sharma()
    assert M.shape == (len(g), len(lab)) == (20924, 11139)
    vc = pd.Series(lab).value_counts()
    assert vc["Proprioceptors"] == 234 and vc["Nonpeptidergic nociceptors"] == 2817 and vc["Unknown"] == 82
    assert len(PR.included_types(lab, PR.D1_EXCLUDE)) == 15
    yl = PR.yu_labels()
    assert len(yl) == 1136 and yl.nunique() == 17 and (yl == "hPropr").sum() == 112
    assert len(PR.included_types(yl.to_numpy(dtype=object), PR.D3_EXCLUDE)) == 14
    assert PR.zheng_replicates().sum() == 26 and len(PR.zheng_replicates()) == 8
    ps = pd.read_csv(PR.path("m31/GSE131230_project-summary.csv.gz"))
    assert ps["neurontype"].value_counts().sort_values().tolist() == sorted(PR.zheng_replicates().tolist())
    bo = PR.read_bornstein()
    assert bo["symbol"].is_unique and len(bo) == 22384


def test_d1_scores_match_naive_reparse_of_raw_lines(res):
    """Brute force: recompute three genes' proprioceptor z from the raw text lines of the Sharma file."""
    p = PR.path("m31/GSM4130750_WT_1.csv.gz")
    with gzip.open(p, "rt") as fh:
        lab = np.array(fh.readline().rstrip("\n").split(",")[1:], dtype=object)
        fh.readline(), fh.readline()
        rows = {}
        tot = np.zeros(len(lab))
        for line in fh:
            parts = line.rstrip("\n").split(",")
            v = np.array(parts[1:], dtype=float)
            tot += v
            if parts[0] in ("Pvalb", "Piezo2", "Chrna1"):
                rows[parts[0]] = v
    types = PR.included_types(lab, PR.D1_EXCLUDE)
    rep = PR.mgi_report().drop_duplicates("Marker Symbol").set_index("Marker Symbol")["MGI Accession ID"]
    pairs = PR.one_to_one_pairs().set_index("mgi_id")["hgnc_id"]
    sc = res["scores"].set_index("hgnc_id")
    for sym, v in rows.items():
        e = np.array([np.mean(np.log1p(1e4 * v[lab == t] / tot[lab == t])) for t in types])
        z = (e - e.mean()) / e.std()
        h = pairs.get(rep.get(sym))
        if h is not None and h in sc.index:
            assert sc.loc[h, "d1_z_prop"] == pytest.approx(z[types.index("Proprioceptors")], abs=1e-9)
            assert sc.loc[h, "d1_z_npn"] == pytest.approx(z[types.index("Nonpeptidergic nociceptors")], abs=1e-9)


# ================================================================================== runner on the real cache
def test_runner_is_offline_and_byte_reproducible(run_offline):
    _, h1, h2 = run_offline
    assert h1 == h2
    assert sorted(p.name for p in OUT.iterdir() if not p.name.startswith(".")) == sorted(RESULT_FILES)


def test_primary_record_schema_and_internal_consistency(res):
    rec = json.loads((OUT / "m31_primary_test.json").read_text())
    assert all(k in rec for k in PRIMARY_KEYS) and rec["step"] == "M31" and rec["covariate_adjusted"] is True
    assert rec["design_logged_utc"] == M31.DESIGN_LOGGED_UTC
    assert rec["outcome"] in ("supported", "not supported", "not assessable")
    assert rec["n_total"] == sum(rec["n_by_group"].values())
    if rec["outcome"] == "not assessable":
        assert rec["p_value"] is None and rec["reason_if_not_assessable"]
    else:
        assert 0 <= rec["p_value"] <= 1 and rec["ci95"][0] < rec["effect"] < rec["ci95"][1]
        assert (rec["outcome"] == "supported") == (rec["p_value"] < 0.05 and rec["effect"] > 1)
        assert rec["p_value"] == pytest.approx(M31.one_sided_p(rec["p_two_sided"], math.log(rec["effect"])))
        assert rec["n_total"] >= M31.MIN_N and min(rec["n_by_group"].values()) >= M31.MIN_GROUP
    mr = pd.read_csv(OUT / "model_results.csv")
    row = mr[(mr["analysis"] == "primary") & (mr["model"] == "adjusted")].iloc[0]
    assert row["n"] == rec["n_total"] and row["sidedness"] == ONE
    if rec["effect"] is not None:
        assert row["odds_ratio"] == pytest.approx(rec["effect"], rel=1e-9)


def test_primary_independent_refit_from_saved_tables(res):
    """Refit the primary from amc_gene_scores.csv + gene_covariates.parquet with the other Firth implementation."""
    rec = json.loads((OUT / "m31_primary_test.json").read_text())
    if rec["outcome"] == "not assessable":
        pytest.fail("primary not assessable: refit check cannot run")  # never skipped
    g = pd.read_csv(OUT / "amc_gene_scores.csv")
    cov = pd.read_parquet(PROCESSED / "gene_covariates.parquet")
    f = cov.merge(g.loc[g["d1_present"], ["hgnc_id", "d1_z_prop"]], on="hgnc_id")
    f["y"] = (f["partition"] == M31.INT).astype(float)
    d = M0.design(f)
    assert len(d) == rec["n_total"] and set(d["hgnc_id"]) == set(g.loc[g["in_primary_analysis_set"], "hgnc_id"])
    x = (d["d1_z_prop"] - d["d1_z_prop"].mean()) / d["d1_z_prop"].std(ddof=0)
    t = S.firth_logistic(d[["const"] + M0.COVARS].assign(x=x), d["y"].to_numpy(float), ["x"]).set_index("term")
    assert math.exp(t.loc["x", "beta"]) == pytest.approx(rec["effect"], rel=1e-5)
    assert t.loc["x", "p_plrt"] == pytest.approx(rec["p_two_sided"], abs=1e-6)


def test_model_results_invariants(res):
    mr = pd.read_csv(OUT / "model_results.csv")
    assert set(mr["role"]) == {"primary", "secondary", "negative_control", "sensitivity", "exploratory"}
    assert (mr.loc[mr["role"] == "negative_control", "sidedness"] == TWO).all()
    ok = mr[mr["assessable"]]
    assert (ok["n"] >= M31.MIN_N).all() and (ok[["n_intersection", "n_amc_only"]].min(1) >= M31.MIN_GROUP).all()
    assert (ok["n"] == ok["n_intersection"] + ok["n_amc_only"]).all()
    single = ok[ok["term"] != "joint"]
    assert ((single["ci95_low"] < single["odds_ratio"]) & (single["odds_ratio"] < single["ci95_high"])).all()
    assert ok["p_two_sided"].between(0, 1).all()
    one = single[single["sidedness"] == ONE]
    assert np.allclose(one["p_one_sided"], [M31.one_sided_p(p, b) for p, b in zip(one["p_two_sided"], one["beta"])])
    assert mr.loc[mr["sidedness"] == TWO, "p_one_sided"].isna().all()
    assert (mr.loc[mr["model"] == "unadjusted", "covariates"].isna()).all()
    expected = {"primary", "S1_spindle", "S1b_spindle_author_log2fc", "S3_negative_control_npn",
                "S4_zheng_proprioceptor", "S4_zheng_negative_control_npn", "S5_human_hPropr",
                "S5_human_negative_control_hNP1", "S6a_expressed_only", "S6b_fraction_based",
                "S6c_absent_as_undetected", "S7_joint_proprioceptor_spindle"}
    assert set(mr["analysis"]) == expected


def test_score_table_invariants(res):
    sc = pd.read_parquet(M31.SCORES_FILE)
    assert sc["hgnc_id"].is_unique and sc["hgnc_id"].str.fullmatch(r"HGNC:\d+").all()
    types = json.loads((OUT / "sources_and_settings.json").read_text())["included_types"]
    for d, cols in (("d1", ["d1_z_prop", "d1_z_npn", "d1_zf_prop"]), ("d2", ["d2_z_prop", "d2_z_npn"]),
                    ("d3", ["d3_z_prop", "d3_z_np1"])):
        bound = math.sqrt(len(types[d]) - 1) + 1e-9
        for c in cols:
            v = sc[c].dropna()
            assert (v.abs() <= bound).all(), c
        und = sc[f"{d}_undetected"].eq(True)
        assert (sc.loc[und, cols].fillna(0) == 0).all().all()
        assert (sc[f"{d}_present"] == sc[cols[0]].notna()).all()
    assert (sc.loc[sc["d4_undetected"].eq(True), "d4_s"] == 0).all()
    mouse = sc[["d1_present", "d2_present", "d4_present"]].any(axis=1)
    assert sc.loc[mouse, "mgi_id_one_to_one"].notna().all()


def test_amc_gene_table_and_partition_counts(res):
    g = pd.read_csv(OUT / "amc_gene_scores.csv")
    h = pd.read_parquet(PROCESSED / "harmonized_gene_sets.parquet")
    a = h[h["in_A"]]
    assert len(g) == len(a) and set(g["hgnc_id"]) == set(a["hgnc_id"])
    assert set(g["partition"]) == {M31.INT, M31.AMC}
    rec = json.loads((OUT / "m31_primary_test.json").read_text())
    assert g["in_primary_analysis_set"].sum() == rec["n_total"]
    assert (g.loc[g["in_primary_analysis_set"], "partition"] == M31.INT).sum() == rec["n_by_group"][M31.INT]
    assert g["d1_present"].sum() == rec["n_amc_genes_with_d1_score"]


def test_marker_qc_and_celltype_tables(res):
    qc = pd.read_csv(OUT / "marker_qc.csv")
    assert [tuple(r) for r in qc[["dataset", "gene", "label"]].itertuples(index=False)] == list(M31.MARKERS)
    assert (qc["passes"] == (qc["value"] > 0)).all()
    ct = pd.read_csv(OUT / "atlas_celltypes.csv")
    assert set(ct["dataset"]) == {"d1", "d2", "d3", "d4"}
    inc = ct[(ct["unit"] == "cells") & ct["included"]]
    assert (inc["n"] >= PR.MIN_CELLS).all()
    assert not ct.loc[ct["label"].isin(PR.D1_EXCLUDE + PR.D3_EXCLUDE), "included"].any()
    mp = pd.read_csv(OUT / "id_mapping_summary.csv")
    for d, n in mp[mp["route"] != "human_genes_scored"].groupby("dataset")["n_rows"].sum().items():
        expected = {"d1": 20924, "d2": 38828, "d3": 39757, "d4": 22384}[d]
        assert n == expected, d


def test_sources_manifest_hashes_and_no_forbidden_hosts():
    man = PR.manifest_entries()
    assert all(v is not None for v in man.values())
    for name, e in man.items():
        p = PR.path(name)
        assert p.exists() and F.sha256_file(p) == e["sha256"] and p.stat().st_size == e["bytes"], name
    for url in PR.SOURCES.values():
        assert "storage.googleapis.com" not in url and url.startswith("https://")
    side = RAW / "MANIFEST_m31_entries.json"
    assert side.exists() and json.loads(side.read_text()) == man
    for name in PR.REUSED:
        assert PR.path(name).exists(), name
    probes = [json.loads(l) for l in (PROCESSED / "m31_source_probes.jsonl").read_text().splitlines()]
    assert probes and all("url" in p for p in probes)


def test_design_is_logged_before_results_and_stopping_rule_respected():
    log = (REPO_ROOT / "CHANGELOG_m31.md").read_text()
    assert f"**Logged: {M31.DESIGN_LOGGED_UTC} (UTC).**" in log and "### 0.6 PRIMARY TEST (one)" in log
    assert "3486b346" in M31.DESIGN_ARTIFACT
    for mod in ("m31.py", "proprio.py"):                              # rule R2: no skeletal-lineage score is read
        s = (REPO_ROOT / "src" / "amc_sc" / mod).read_text().lower()
        assert "chondrocyte" not in s.replace("no chondrocyte or osteoblast", "") and "m8_" not in s
        assert "osteoblast" not in s.replace("no chondrocyte or osteoblast", "")
