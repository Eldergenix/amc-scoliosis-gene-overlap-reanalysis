"""Invariant checks for Track D (gp_). Run: pytest -q gp_test_invariants.py
Checks schemas, counts that must add up, time-safety rules and seeded reproducibility. No test asserts an empirical
outcome (no AUROC, p-value or verdict is tested against a value)."""
import datetime as dt, json, os, re, sys
import numpy as np, pandas as pd, pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.append(HERE)
import gp_analysis as GA  # noqa: E402

OUT = GA.OUT


@pytest.fixture(scope="module")
def R():
    return json.load(open(os.path.join(OUT, "gp_results.json")))


@pytest.fixture(scope="module")
def oof():
    return pd.read_csv(os.path.join(OUT, "gp_oof_predictions_2022_universe.csv"))


@pytest.fixture(scope="module")
def fwd():
    return pd.read_csv(os.path.join(OUT, "gp_forward_predictions_2026.csv"))


@pytest.fixture(scope="module")
def baseline_table(R):
    T, meta = GA.build_table("baseline", R["calibration"]["pmid_cutoff"])
    return T, meta


# ---------------------------------------------------------------- schemas
def test_results_json_schema(R):
    for k in ["track", "baseline_release", "target_release", "calibration", "universe_n", "events", "nonevents",
              "n_features", "primary", "comparisons", "S1_amc", "C1_permutation", "C2_single_feature", "leak_audit",
              "forward", "completed_utc"]:
        assert k in R, k
    for k in ["delta_auroc", "ci_low", "ci_high", "p_one_sided", "verdict"]:
        assert k in R["primary"], k
    assert R["primary"]["verdict"] in {"supported", "not supported", "not assessable"}


def test_results_csv_schema():
    d = pd.read_csv(os.path.join(OUT, "gp_results.csv"))
    assert list(d.columns) == ["analysis", "comparison", "metric", "value", "ci_low", "ci_high", "p_value", "n", "events", "note"]
    assert (d.analysis == "primary").sum() == 1


def test_forward_schema(fwd):
    for c in ["hgnc_id", "entrez_id", "ensembl_gene_id", "score", "rank", "main_contributing_features", "generated_utc"]:
        assert c in fwd.columns, c
    assert re.match(r"^\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}Z$", fwd.generated_utc.iloc[0])


def test_no_partition_column_in_outputs():
    # R5: no intersection-vs-AMC-only contrast is produced; outputs carry no partition labels
    for f in os.listdir(OUT):
        if f.endswith(".csv"):
            assert "partition" not in pd.read_csv(os.path.join(OUT, f), nrows=1).columns, f


# ---------------------------------------------------------------- counts that must add up
def test_universe_counts(R, oof):
    assert R["universe_n"] == R["events"] + R["nonevents"]
    assert R["protein_coding_annotated_baseline"] - R["with_scoliosis_row_baseline"] == R["universe_n"]
    assert len(oof) == R["universe_n"] and int(oof.y.sum()) == R["events"]
    assert int(oof.absent_2026.sum()) == R["absent_2026"]


def test_feature_counts(R):
    nf = R["n_features"]
    assert nf["full"] == nf["B"] + nf["H"] + nf["M"] + nf["T"]


def test_ids_unique_and_one_to_one(oof, fwd):
    for d in (oof, fwd):
        assert d.entrez_id.is_unique and d.hgnc_id.is_unique and d.hgnc_id.notna().all()


def test_forward_ranks_and_counts(R, fwd):
    assert sorted(fwd["rank"]) == list(range(1, len(fwd) + 1))
    assert (np.diff(fwd.score.to_numpy()) <= 0).all()
    f = R["forward"]
    assert f["n_scored"] == len(fwd) == f["current_protein_coding_annotated"] - f["current_with_retained_scoliosis"]


def test_probabilities_in_unit_interval(oof, fwd):
    P = oof.filter(like="oof_").to_numpy()
    assert np.isfinite(P).all() and (P >= 0).all() and (P <= 1).all()
    assert ((fwd.score >= 0) & (fwd.score <= 1)).all()


def test_bootstrap_fields(R):
    for c in [R["primary"]] + list(R["comparisons"].values()):
        if c.get("delta_auroc") is None: continue
        assert c["ci_low"] <= c["ci_high"] and 0 < c["p_one_sided"] <= 1 and c["n_boot"] <= GA.B_BOOT


# ---------------------------------------------------------------- outcome and universe definitions
def test_universe_has_no_baseline_scoliosis(baseline_table, oof):
    T, _ = baseline_table
    U = T.loc[oof.entrez_id]
    assert not U.scol_any_row.any()


def test_outcome_matches_target_release(oof):
    ret, _ = GA.target_sets()
    assert (oof.y.to_numpy() == oof.entrez_id.isin(ret).astype(int).to_numpy()).all()


def test_forward_genes_have_no_retained_scoliosis(fwd):
    ret, _ = GA.target_sets()
    assert not fwd.entrez_id.isin(ret).any()


def test_scoliosis_branch_same_in_both_ontologies():
    b = GA.K.obo(os.path.join(GA.BASE_DIR, "hp.obo"), "HP")[0](GA.SCOL_ROOT)
    c = GA.K.obo(os.path.join(GA.KIT, "hpo/hp.obo"), "HP")[0](GA.SCOL_ROOT)
    assert b == c


def test_universe_protein_coding_and_hgnc_mapped(oof):
    g = GA.K.load_genes().dropna(subset=["entrez_id"])
    m = g.set_index(g.entrez_id.astype(np.int64))
    sub = m.loc[oof.entrez_id]
    assert (sub.locus_group == "protein-coding gene").all() and (sub.hgnc_id.to_numpy() == oof.hgnc_id.to_numpy()).all()


# ---------------------------------------------------------------- time-safety (leakage) rules
def test_pmid_cutoff_consistent_with_cached_dates(R):
    fine = GA._parse_esummary(json.load(open(os.path.join(GA.EUTILS_DIR, "esummary_fine.json")))).dropna()
    cut = R["calibration"]["pmid_cutoff"]
    assert (fine[fine.pmid <= cut].entrez_date <= GA.BASE_DATE).all()
    assert (fine[fine.pmid > cut].entrez_date > GA.BASE_DATE).all()


def test_publication_rule_reproduces_kit():
    pub, _ = GA.publication_counts(None)
    g = GA.K.load_genes().dropna(subset=["entrez_id"])
    mine = g.entrez_id.astype(np.int64).map(pub).fillna(0).to_numpy()
    assert (mine == g.pubmed_count.fillna(0).to_numpy()).all()


def test_baseline_features_not_above_current(R, baseline_table):
    T, _ = baseline_table
    pub_now, _ = GA.publication_counts(None)
    now = np.log10(1 + T.index.map(pub_now).fillna(0).astype(float))
    assert (T.log_pub.to_numpy() <= now.to_numpy() + 1e-12).all()   # restricted count can never exceed the full count
    M_now, _ = GA.mouse_features(None)
    for c in ["m_any", "m_spine", "m_muscle", "m_skeleton"]:
        assert (T[c].to_numpy() <= T.index.map(M_now[c]).fillna(0).to_numpy()).all()


def test_baseline_hpo_features_from_baseline_release_only(baseline_table):
    T, meta = baseline_table
    assert meta["n_genes"] == 4769 and meta["n_rows"] == 256738          # rows/genes of the v2022-02-14 file
    assert "HP:0034392" not in meta["contracture_roots_used"]              # term created after the baseline


def test_design_saved_before_results(R):
    txt = open(os.path.join(HERE, "gp_preregistration.md")).read()
    t0 = re.search(r"Design saved \(UTC\): (\S+)\*\*", txt).group(1)
    assert dt.datetime.fromisoformat(t0.replace("Z", "+00:00")) < dt.datetime.fromisoformat(R["completed_utc"].replace("Z", "+00:00"))


# ---------------------------------------------------------------- seeded reproducibility
def test_outer_splits_partition_each_repeat(oof):
    y = oof.y.to_numpy(); sp = GA.outer_splits(y)
    assert len(sp) == GA.N_SPLITS * GA.N_REPEATS
    for r in range(GA.N_REPEATS):
        te = np.concatenate([sp[r * GA.N_SPLITS + k][1] for k in range(GA.N_SPLITS)])
        assert np.array_equal(np.sort(te), np.arange(len(y)))
        ev = [y[sp[r * GA.N_SPLITS + k][1]].sum() for k in range(GA.N_SPLITS)]
        assert max(ev) - min(ev) <= 1                                       # stratification
    sp2 = GA.outer_splits(y)
    assert all(np.array_equal(a[1], b[1]) for a, b in zip(sp, sp2))


def test_bootstrap_index_seeded():
    assert np.array_equal(GA.boot_index(50, 20), GA.boot_index(50, 20))


def test_nested_cv_seeded_reproducible(baseline_table, oof):
    T, _ = baseline_table
    U = T.loc[oof.entrez_id]; y = oof.y.to_numpy()
    X = U[GA.BIAS].to_numpy(float)
    sp = GA.outer_splits(y, 1)
    P1, C1 = GA.nested_oof(X, y, sp, n_repeats=1); P2, C2 = GA.nested_oof(X, y, sp, n_repeats=1)
    assert np.array_equal(P1, P2) and C1 == C2


def test_raw_manifest_hashes():
    p = os.path.join(HERE, "gp_raw_downloads_manifest.csv")
    if not os.path.exists(p):
        pytest.fail("manifest missing")
    m = pd.read_csv(p)
    for _, r in m.iterrows():
        f = os.path.join(HERE, r.path)
        assert os.path.exists(f) and GA.sha256(f) == r.sha256, r.path
