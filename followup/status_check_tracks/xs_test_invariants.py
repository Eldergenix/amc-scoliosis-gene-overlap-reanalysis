"""Invariant checks for xs_analysis.py (Track C). No test asserts an empirical outcome (direction, size or significance of any
effect); tests check schemas, counts that must add up, nesting of universes, term-set logic, the R5 guard and reproducibility.

Run:  pytest -q xs_test_invariants.py      (env vars XS_KIT, XS_RAW override the default input paths)
"""
import hashlib, os, re, tempfile
import numpy as np, pandas as pd, pytest
import xs_analysis as X

KIT = os.environ.get("XS_KIT", "xs_work/kit")
RAW = os.environ.get("XS_RAW", "xs_work/raw")
MANIFEST = os.environ.get("XS_MANIFEST", "xs_raw_downloads_sha256.csv")


@pytest.fixture(scope="session")
def run_twice():
    outs = []
    for _ in range(2):
        d = tempfile.mkdtemp(prefix="xs_out_")
        R, counts = X.main(KIT, RAW, d)
        outs.append((d, R, counts))
    return outs


@pytest.fixture(scope="session")
def out(run_twice):
    d, R, counts = run_twice[0]
    return {"dir": d, "R": R, "counts": counts,
            "typ": pd.read_csv(os.path.join(d, "xs_mouse_curvature_typology.csv")),
            "zf": pd.read_csv(os.path.join(d, "xs_zebrafish_labels.csv")),
            "cls": pd.read_csv(os.path.join(d, "xs_mouse_class_proportions.csv")),
            "prop": pd.read_csv(os.path.join(d, "xs_zebrafish_proportions.csv"))}


@pytest.fixture(scope="session")
def T():
    return X.term_sets(RAW, KIT)


@pytest.fixture(scope="session")
def pg(T):
    return X.statement_flags(X.zebrafish_statements(RAW, {}), T)


# ----------------------------------------------------------------------------- inputs
def test_raw_files_match_manifest():
    man = pd.read_csv(MANIFEST)
    assert len(man) > 0
    for f, h in zip(man.file, man.sha256):
        sha = hashlib.sha256(open(os.path.join(RAW, f), "rb").read()).hexdigest()
        assert sha == h, f


def test_seed_is_42():
    assert X.SEED == 42


# ----------------------------------------------------------------------------- reproducibility
def test_outputs_identical_across_two_runs(run_twice):
    (d1, _, c1), (d2, _, c2) = run_twice
    assert c1 == c2
    for f in ["xs_results.csv", "xs_counts.csv", "xs_zebrafish_labels.csv", "xs_mouse_curvature_typology.csv",
              "xs_mouse_class_proportions.csv", "xs_zebrafish_proportions.csv"]:
        a = open(os.path.join(d1, f), "rb").read(); b = open(os.path.join(d2, f), "rb").read()
        assert a == b, f


# ----------------------------------------------------------------------------- schemas
def test_results_schema(out):
    R = out["R"]
    need = ["analysis", "role", "outcome", "predictor", "status", "n", "n_y1", "odds_ratio", "ci_low", "ci_high", "p_two_sided",
            "p_one_sided_or_gt_1", "verdict"]
    assert all(c in R.columns for c in need)
    assert set(R.status) <= {"assessed", "not assessable"}
    assert (R.role == "primary").sum() == 1
    assert (R.role == "part2 primary").sum() == 1
    assert R.analysis.is_unique


def test_verdicts_follow_rule(out):
    R = out["R"]
    for _, r in R[R.role.isin(["primary", "part2 primary"])].iterrows():
        assert r.verdict in {"supported", "not supported", "not assessable"}
        if r.status != "assessed":
            assert r.verdict == "not assessable"
        else:
            assert r.verdict == ("supported" if r.p_one_sided_or_gt_1 < 0.05 else "not supported")


def test_one_sided_p_consistent(out):
    R = out["R"][out["R"].p_one_sided_or_gt_1.notna()]
    for _, r in R.iterrows():
        exp = r.p_two_sided / 2 if r.beta > 0 else 1 - r.p_two_sided / 2
        assert abs(r.p_one_sided_or_gt_1 - exp) < 1e-12
        assert 0 <= r.p_one_sided_or_gt_1 <= 1
        assert r.ci_low <= r.odds_ratio <= r.ci_high


def test_not_assessable_rules_applied(out):
    p = out["R"].set_index("role").loc["primary"]
    ok = (p.n >= 500 and p.n_y1 >= 30 and p.n_amc >= 50 and min(p.n_y1_amc, p.n_y1_other) >= 5)
    assert (p.status == "assessed") == ok


def test_typology_schema(out):
    t = out["typ"]
    flags = ["kyphosis", "scoliosis", "lordosis", "curvature_unspecified_only", "muscle", "nmj_motor_peripheral_nerve",
             "muscle_or_neuromuscular", "skeletal_other_than_curvature", "vertebral_other_than_curvature", "connective_tissue_tendon", "none_of_these"]
    assert t.hgnc_id.is_unique and t.entrez_id.is_unique and t.mgi_id.is_unique
    assert all(set(t[f].unique()) <= {0, 1} for f in flags)
    assert t.curvature_terms.fillna("").str.len().gt(0).all()


# ----------------------------------------------------------------------------- counts that must add up
def test_group_counts_add_up(out):
    R = out["R"][out["R"].n_amc.notna() & out["R"].n_other.notna()]
    assert len(R) > 0
    assert (R.n_amc + R.n_other == R.n).all()
    assert (R.n_y1_amc + R.n_y1_other == R.n_y1).all()


def test_typology_flags_consistent(out):
    t = out["typ"]
    four = t[["muscle", "nmj_motor_peripheral_nerve", "skeletal_other_than_curvature", "connective_tissue_tendon"]].sum(axis=1)
    assert ((four == 0) == (t.none_of_these == 1)).all()
    assert (t.muscle_or_neuromuscular == t[["muscle", "nmj_motor_peripheral_nerve"]].max(axis=1)).all()
    assert ((t.kyphosis + t.scoliosis + t.lordosis == 0) == (t.curvature_unspecified_only == 1)).all()
    assert (t.vertebral_other_than_curvature <= t.skeletal_other_than_curvature).all()
    assert (t.depth_typology <= t.n_mp_terms).all()


def test_typology_counts_match(out):
    t, c, cls = out["typ"], out["counts"], out["cls"]
    assert len(t) == c["mouse curvature genes"] == c["mouse curvature genes: AMC"] + c["mouse curvature genes: other"]
    n_by_group = cls.groupby("group").n.first()
    assert n_by_group["AMC genes"] == int(t.in_A.sum()) and n_by_group["other disease genes"] == int((~t.in_A).sum())
    for _, r in cls.iterrows():
        col = t[r["class"]][t.in_A == (r.group == "AMC genes")]
        assert int(col.sum()) == r.k and len(col) == r.n


def test_proportion_tables_consistent(out):
    for df in (out["cls"], out["prop"]):
        assert (df.k <= df.n).all()
        ok = df.n > 0
        assert np.allclose(df.prop[ok], df.k[ok] / df.n[ok])
        assert ((df.lo[ok] <= df.prop[ok] + 1e-12) & (df.prop[ok] <= df.hi[ok] + 1e-12) & (df.lo[ok] >= 0) & (df.hi[ok] <= 1)).all()


def test_zebrafish_labels_match_primary_counts(out):
    zf, p = out["zf"], out["R"].set_index("role").loc["primary"]
    assert len(zf) == p.n and int(zf.f_strict.sum()) == p.n_y1 and int(zf.in_A.sum()) == p.n_amc
    assert (zf.f_strict_a <= zf.f_strict).all()
    assert zf.hgnc_id.is_unique


# ----------------------------------------------------------------------------- joins on IDs (R6) and nesting
def test_hgnc_ids_exist_in_kit(out):
    K = X.load_kit(KIT); g = K.load_genes()
    assert set(out["zf"].hgnc_id) <= set(g.hgnc_id)
    assert set(out["typ"].hgnc_id) <= set(g.hgnc_id)
    sub = g.set_index("hgnc_id").loc[out["typ"].hgnc_id]
    assert (sub.entrez_id.astype(str).to_numpy() == out["typ"].entrez_id.astype(str).to_numpy()).all()


def test_zebrafish_orthologues_present(out):
    ids = out["zf"].zfin_ids.str.split("|")
    assert (ids.map(len) == out["zf"].n_zf_orthologues_with_phenotype).all()
    assert ids.map(lambda L: all(re.match(r"^ZDB-[A-Z]+-\d{6}-\d+$", x) for x in L)).all()


def test_evidence_classes_nested_and_morpholino_free(pg):
    assert (pg.ev_primary <= pg.ev_s4).all() and (pg.ev_s4 <= pg.ev_s5).all()
    rd = dict(sep="\t", header=None, dtype=str, quoting=3, keep_default_na=False)
    fc = pd.read_csv(os.path.join(RAW, "fish_components_fish.txt"), **rd, usecols=[0, 4], names=["fish_id", "affector_id"])
    mo_fish = set(fc[fc.affector_id.str.startswith("ZDB-MRPHLNO")].fish_id)
    str_fish = set(fc[fc.affector_id.str.match(r"^ZDB-(MRPHLNO|CRISPR|TALEN)")].fish_id)
    assert not pg[pg.ev_primary].fish_id.isin(str_fish).any()
    assert not pg[pg.ev_s4].fish_id.isin(mo_fish).any()


def test_universe_counts_nested(out):
    c = out["counts"]
    assert c["primary universe with complete covariates"] <= c["primary universe before covariate filter"]
    assert c["primary universe before covariate filter"] <= c["S4 universe"] <= c["S5 universe"]
    assert c["S3 universe (one-to-one)"] <= c["primary universe before covariate filter"]
    assert c["primary universe before covariate filter: AMC genes"] <= c["disease genes: AMC list"]


# ----------------------------------------------------------------------------- term-set logic
def test_term_sets(T):
    assert "PATO:0001593" not in T["Q"] and "PATO:0001592" in T["Q"] and "PATO:0001798" in T["Q"]
    assert "ZFA:0001559" in T["STRICT_ENT"] and "ZFA:0000317" in T["STRICT_ENT"]
    assert T["NOTO"] <= T["BROAD_ENT"] and not (T["STRICT_ENT"] & T["BROAD_ENT"])
    for k in ["M_MUSCLE", "M_NEURO", "M_CT", "M_SKEL", "M_VERT"]:
        assert not (T[k] & T["MSP"]), k
    assert not (T["M_SKEL"] & T["M_CT"]) and T["M_VERT"] <= T["M_SKEL"]
    assert {"MP:0000160", "MP:0000161", "MP:0000162"} <= T["MSP"]
    assert not any(re.search(X.MP_MUSCLE_EXCL, T["names"][t], re.I) for t in T["M_MUSCLE"])


def test_outcome_flags_logic(pg):
    assert (pg.f_strict_a <= pg.f_strict).all()
    s = pg[pg.f_strict & ~pg.f_strict_a]
    assert (s.start_h >= X.STRICT_MIN_H).all() and (s.start_stage != X.UNKNOWN_STAGE).all()
    b = pg[pg.f_broad]
    assert (b.start_h < X.BROAD_MAX_H).all() and (b.start_stage != X.UNKNOWN_STAGE).all()
    assert (pg.f_strict <= pg.f_axialcurv).all() and (pg.f_broad <= pg.f_axialcurv).all()


# ----------------------------------------------------------------------------- R5 guard
def test_no_partition_contrast_in_outputs(out):
    for name in ["typ", "zf", "cls", "prop"]:
        cols = set(out[name].columns)
        assert "partition" not in cols and "in_S" not in cols, name
    assert not out["R"].predictor.astype(str).str.contains("in_S|partition").any()


# ----------------------------------------------------------------------------- helpers (synthetic unit-test fixtures, not data)
def test_wilson_interval_properties():
    for k, n in [(0, 10), (5, 10), (10, 10), (3, 158)]:
        p, lo, hi = X.wilson(k, n)
        assert 0 <= lo <= p <= hi <= 1


def test_firth_fit_on_balanced_fixture():
    """Synthetic fixture: identical outcome rates in both groups must give OR exactly 1 (symmetry), whatever the data."""
    K = X.load_kit(KIT)
    x = np.r_[np.zeros(40), np.ones(40)]; y = np.r_[np.tile([1, 0, 0, 0], 10), np.tile([1, 0, 0, 0], 10)].astype(float)
    Xd = pd.DataFrame({"const": 1.0, "x": x})
    r = K.firth_logistic(Xd, y, test=["x"]).set_index("term").loc["x"]
    assert abs(r.beta) < 1e-8 and r.p_plrt > 0.99
