"""Invariant checks for tr_analysis.py (Track B). No test asserts an empirical outcome (no effect size, sign or
p-value threshold); they check schemas, counts that must add up, ID-only joins, the R5 exclusion, input hashes and
seeded reproducibility.  Run:  pytest -q tr_test_invariants.py   (kit/ and m3/ next to this file, or TR_KIT / TR_M3)."""
import os
import re

import numpy as np
import pandas as pd
import pytest

import tr_analysis as T

HERE = os.path.dirname(os.path.abspath(__file__))
KIT = os.environ.get("TR_KIT", os.path.join(HERE, "kit"))
M3 = os.environ.get("TR_M3", os.path.join(HERE, "m3"))


@pytest.fixture(scope="module")
def run1():
    return T.run(KIT, M3)


@pytest.fixture(scope="module")
def run2():
    return T.run(KIT, M3)


def test_input_hashes_match_preregistration():
    h = T.input_hashes(KIT, M3)
    assert len(h) == len(T.EXPECTED_SHA) and h.match.all(), h[~h.match]
    prereg = open(os.path.join(HERE, "tr_preregistration.md")).read()
    for exp in T.EXPECTED_SHA.values():
        assert exp in prereg


def test_preregistration_timestamp():
    prereg = open(os.path.join(HERE, "tr_preregistration.md")).read()
    m = re.search(r"\*\*Written (\d{4}-\d\d-\d\dT\d\d:\d\d:\d\dZ) \(UTC\)\*\*", prereg)
    assert m and m.group(1) == T.PREREG_UTC
    assert "PRIMARY TEST (exactly one)" in prereg


def test_results_schema(run1):
    out = run1[0]
    assert list(out.columns) == T.RESULT_COLUMNS
    assert out.id.is_unique
    assert (out.role == "primary").sum() == 1
    assert set(out.status) <= {"assessed", "not assessable"}
    allowed = {"primary", "control", "secondary", "secondary (component)", "secondary (sensitivity)",
               "secondary (partly seen)", "figure", "post hoc"}
    assert set(out.role) <= allowed
    a = out[out.status == "assessed"]
    for c in ["p_two_sided", "p_one_sided", "p_decision", "q_bh_secondary"]:
        v = a[c].dropna()
        assert ((v >= 0) & (v <= 1)).all(), c


def test_intervals_and_one_sided_consistency(run1):
    out = run1[0]
    a = out[(out.status == "assessed") & out.effect.notna()]
    assert (a.ci_low <= a.effect + 1e-12).all() and (a.effect <= a.ci_high + 1e-12).all()
    logit_rows = a[a.model.str.startswith("Firth") & a.p_one_sided.notna() & a.direction_tested.str.startswith("OR >")]
    exp = np.where(logit_rows.beta > 0, logit_rows.p_two_sided / 2, 1 - logit_rows.p_two_sided / 2)
    assert np.allclose(logit_rows.p_one_sided, exp)
    f = a[a.model.str.startswith("Firth") & ~a.effect_label.str.startswith("chi")]
    assert np.allclose(np.log(f.effect), f.beta)


def test_bh_q_not_below_p(run1):
    out = run1[0]
    s = out[out.q_bh_secondary.notna()]
    assert (s.role == "secondary").all()
    assert (s.q_bh_secondary >= s.p_decision - 1e-12).all()
    o = s.sort_values("p_decision")
    assert (np.diff(o.q_bh_secondary.to_numpy()) >= -1e-12).all()


def test_not_assessable_rule_primary(run1):
    out = run1[0]
    p = out[out.role == "primary"].iloc[0]
    expected = "not assessable" if (p.n < 500 or p.n_y1 < 50) else "assessed"
    assert p.status == expected


def test_universe_counts_add_up(run1):
    out, cnt, labels, D = run1
    for u in ["U1", "UA"]:
        n = cnt[cnt.universe == u].n.to_numpy()
        assert (np.diff(n) <= 0).all(), u                      # each filter can only remove genes
    U1, UA, UP = D["U1"], D["UA"], D["UP"]
    assert cnt[(cnt.universe == "U1")].n.iloc[-1] == len(U1)
    assert len(UP) == len(UA) + len(U1)
    assert int(UP.ind_A.sum()) == len(UA)
    p = out[out.role == "primary"].iloc[0]
    assert p.n == len(U1) and p.n_y1 == int(U1.y_spine.sum())
    for U in (U1, UA):                                          # curvature = with muscle + without muscle phenotype
        assert (U.y_spine == U.y_spine_musc + U.y_spine_nomusc).all()
    for uni, U in [("U1", U1), ("UA", UA)]:
        r = out.set_index("id")
        assert r.loc[f"S4_{uni}_y_spine_nomusc_chondrocyte", "n"] == len(U) - U.y_spine_musc.sum()
        assert r.loc[f"S4_{uni}_y_spine_musc_chondrocyte", "n"] == len(U) - U.y_spine_nomusc.sum()
    assert set(labels.universe) == {"U1", "UA"} and len(labels) == len(U1) + len(UA)
    for s in T.STUDIES:
        j, jb = D["gwas"][s]
        assert len(jb) == int((~j.in_A & ~j.in_S).sum())


def test_universe_membership_and_one_to_one(run1):
    D = run1[3]
    U1, UA, UI = D["U1"], D["UA"], D["UI"]
    for U in (U1, UA, UI):
        assert U.hgnc_id.is_unique and U.entrez_id.is_unique and U.mgi_id.is_unique
        assert (U.locus_group == "protein-coding gene").all()
        assert U[T.COVCOLS].notna().all().all() and U.limb_z_skeletal_myocyte.notna().all()
    assert not (U1.in_A | U1.in_S).any() and UA.in_A.all()
    assert not (UI.in_A | UI.in_S).any()
    assert set(D["UI-b"].hgnc_id) <= set(UI.hgnc_id)


def test_r5_no_intersection_vs_amc_only_contrast(run1):
    out, _, labels, D = run1
    for U in (D["U1"], D["UA"], D["UP"], D["UI"]):
        assert "partition" not in U.columns
    assert "in_S" not in labels.columns and "partition" not in labels.columns
    assert not out.predictor.astype(str).str.contains("in_S|partition").any()
    src = open(os.path.join(HERE, "tr_analysis.py")).read()
    code = src.split('"""', 2)[2]                               # skip the module docstring
    assert "partition" not in code


def test_joins_use_ids_not_symbols():
    src = open(os.path.join(HERE, "tr_analysis.py")).read()
    ons = re.findall(r'on=\[?"([a-z_]+)"', src)
    assert ons and set(ons) <= {"hgnc_id", "entrez_id", "mgi_id", "ensembl_gene_id"}


def test_gwas_join_and_minp_adj_match_m3(run1):
    D = run1[3]
    for s in T.STUDIES:
        j, _ = D["gwas"][s]
        assert j.hgnc_id.is_unique and (j.ensembl_gene_id == j.ensembl_gene_id_kit).all()
        assert (j.n_snps >= 5).all() and j.scored.all()
        assert np.nanmax(j.minp_adj_m3_absdiff) < 1e-8


def test_within_set_standardisation(run1):
    K = T.load_kit(KIT)
    d = K.design(run1[3]["U1"])
    assert np.allclose(d[K.COV].mean(), 0, atol=1e-10) and np.allclose(d[K.COV].std(ddof=0), 1)
    z = T.zs(d["limb_z_chondrocyte"])
    assert abs(z.mean()) < 1e-10 and abs(z.std(ddof=0) - 1) < 1e-10


def test_seeded_reproducibility(run1, run2):
    assert T.SEED == 42
    pd.testing.assert_frame_equal(run1[0], run2[0])
    pd.testing.assert_frame_equal(run1[1], run2[1])
    pd.testing.assert_frame_equal(run1[2].reset_index(drop=True), run2[2].reset_index(drop=True))


def test_saved_outputs_match_fresh_run(run1):
    p = os.path.join(HERE, "tr_results.csv")
    saved = pd.read_csv(p)
    fresh = run1[0].reset_index(drop=True)
    assert list(saved.id) == list(fresh.id)
    num = ["n", "effect", "ci_low", "ci_high", "p_two_sided", "p_one_sided", "q_bh_secondary"]
    assert np.allclose(saved[num].to_numpy(float), fresh[num].to_numpy(float), equal_nan=True, rtol=1e-9, atol=1e-12)
