"""M7 gate: allele-mechanism contrast.

Invariants, schemas, numerical correctness against brute force / closed forms / the M0 implementation, cache
integrity, offline regeneration and byte-identical determinism.  No test asserts an empirical outcome.
Fixtures labelled SYNTHETIC are built in memory and never written to results/.
"""
import hashlib
import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy import stats as st

from amc_sc import EXTERNAL, PROCESSED, RAW, REPO_ROOT, RESULTS, SEED
from amc_sc import firthx as FX
from amc_sc import inheritance as INH
from amc_sc import m7
from amc_sc import mechanism as mech
from amc_sc import stats as S
from amc_sc.fetch import _load_manifest, sha256_file
from amc_sc.m0 import COVARS, design

OUT = RESULTS / "m7"
RESULT_FILES = ["m7_primary_test.json", "m7_models.csv", "m7_contingency.csv", "m7_power.csv",
                "m7_ascertainment.json", "m7_predictor_by_publication_quartile.csv", "m7_summary.json"]
PROC_FILES = ["m7_gene_mechanism_inheritance.parquet", "m7_inheritance_records.parquet"]
PRIMARY_KEYS = {"step", "question", "primary_test", "design_logged_utc", "n_total", "n_by_group", "effect_name",
                "effect", "ci95", "p_value", "outcome", "reason_if_not_assessable", "covariate_adjusted", "caveats"}


# ---------------------------------------------------------------------------------------------------------------
# fixtures
# ---------------------------------------------------------------------------------------------------------------
@pytest.fixture(scope="module")
def synthetic_logit():
    """SYNTHETIC logistic data (seeded): design with intercept, two continuous covariates, one rare binary term."""
    rng = np.random.default_rng(SEED)
    n = 240
    X = pd.DataFrame({"const": 1.0, "a": rng.normal(size=n), "b": rng.normal(size=n),
                      "x": (rng.random(n) < 0.12).astype(float)})
    eta = -0.2 + 0.5 * X["a"] - 0.3 * X["b"] + 0.8 * X["x"]
    y = (rng.random(n) < 1 / (1 + np.exp(-eta))).astype(float)
    return X, y


@pytest.fixture(scope="module")
def res():
    """Real outputs of the runner (must exist: the gate allows no skips)."""
    missing = [f for f in RESULT_FILES if not (OUT / f).exists()] + \
              [f for f in PROC_FILES if not (PROCESSED / f).exists()]
    assert not missing, f"run `python scripts/run_milestone.py m7` first; missing {missing}"
    return {"primary": json.loads((OUT / "m7_primary_test.json").read_text()),
            "models": pd.read_csv(OUT / "m7_models.csv"),
            "cont": pd.read_csv(OUT / "m7_contingency.csv", dtype={"level": str}),
            "power": pd.read_csv(OUT / "m7_power.csv"),
            "asc": json.loads((OUT / "m7_ascertainment.json").read_text()),
            "quart": pd.read_csv(OUT / "m7_predictor_by_publication_quartile.csv"),
            "summary": json.loads((OUT / "m7_summary.json").read_text()),
            "genes": pd.read_parquet(PROCESSED / "m7_gene_mechanism_inheritance.parquet"),
            "records": pd.read_parquet(PROCESSED / "m7_inheritance_records.parquet")}


@pytest.fixture(scope="module")
def frame(res):
    return m7.analysis_frame(res["genes"])


# ---------------------------------------------------------------------------------------------------------------
# Firth extensions: numerical correctness (SYNTHETIC data)
# ---------------------------------------------------------------------------------------------------------------
def test_firth_fit_matches_m0_implementation_synthetic(synthetic_logit):
    X, y = synthetic_logit
    ref = S.firth_logistic(X, y)
    tab = FX.firth_table(X, y, ["a", "b", "x"])
    assert np.allclose(ref["beta"].to_numpy()[1:], tab["beta"].to_numpy(), atol=1e-8)
    assert np.allclose(ref["se"].to_numpy()[1:], tab["se_wald"].to_numpy(), atol=1e-8)
    assert np.allclose(ref["p_plrt"].to_numpy()[1:], tab["p_plrt"].to_numpy(), atol=1e-9)
    b0, _, pll0, _ = S._firth_fit(X.to_numpy(), y, fixed_zero=(3,))
    f0 = FX.firth_fit(X.to_numpy(), y, fixed={3: 0.0})
    assert np.allclose(b0, f0["beta"], atol=1e-8) and abs(pll0 - f0["pll"]) < 1e-8


def test_firth_score_is_zero_at_solution_synthetic(synthetic_logit):
    """The modified score U*(beta) = X'(y - pi + h (1/2 - pi)) vanishes at the penalized estimate."""
    X, y = synthetic_logit
    Xm = X.to_numpy()
    f = FX.firth_fit(Xm, y)
    pi = 1 / (1 + np.exp(-Xm @ f["beta"]))
    w = pi * (1 - pi)
    h = np.einsum("ij,jk,ik->i", Xm, np.linalg.inv((Xm.T * w) @ Xm), Xm) * w
    assert np.abs(Xm.T @ (y - pi + h * (0.5 - pi))).max() < 1e-7
    assert abs(h.sum() - Xm.shape[1]) < 1e-8                         # leverages sum to the number of parameters


def test_profile_interval_against_brute_force_grid_synthetic(synthetic_logit):
    X, y = synthetic_logit
    Xm, j = X.to_numpy(), 3
    fit = FX.firth_fit(Xm, y)
    lo, hi = FX.profile_ci(Xm, y, None, j, fit)
    assert lo < fit["beta"][j] < hi
    for b in (lo, hi):                                               # deviance equals the chi-square quantile
        dev = 2 * (fit["pll"] - FX.firth_fit(Xm, y, fixed={j: b})["pll"])
        assert abs(dev - st.chi2.ppf(0.95, 1)) < 1e-6
    grid = np.linspace(fit["beta"][j] - 3, fit["beta"][j] + 3, 601)  # step 0.01
    dev = np.array([2 * (fit["pll"] - FX.firth_fit(Xm, y, fixed={j: b})["pll"]) for b in grid])
    inside = grid[dev <= FX.CHI2_95_1DF]
    assert abs(inside.min() - lo) <= 0.01 + 1e-9 and abs(inside.max() - hi) <= 0.01 + 1e-9


def test_grouped_fit_equals_individual_fit_synthetic():
    """SYNTHETIC 2 x 3 table: binomial rows give the same estimate, likelihood ratio and interval as 0/1 rows."""
    n = np.array([40.0, 25.0, 12.0])
    s = np.array([19.0, 16.0, 2.0])
    Xg = np.array([[1, 0, 0], [1, 1, 0], [1, 0, 1.0]])
    Xi = np.repeat(Xg, n.astype(int), axis=0)
    yi = np.concatenate([np.r_[np.ones(int(a)), np.zeros(int(b - a))] for a, b in zip(s, n)])
    fg, fi = FX.firth_fit(Xg, s, n), FX.firth_fit(Xi, yi)
    assert np.allclose(fg["beta"], fi["beta"], atol=1e-8)
    assert abs(FX.plrt(Xg, s, n, [1, 2], fg)["lr"] - FX.plrt(Xi, yi, None, [1, 2], fi)["lr"]) < 1e-8
    assert np.allclose(FX.profile_ci(Xg, s, n, 2, fg), FX.profile_ci(Xi, yi, None, 2, fi), atol=1e-6)


def test_2x2_closed_form_equals_iterative_fit():
    Xg = np.array([[1, 0], [1, 1.0]])
    for k1, n1, k0, n0 in [(3, 11, 200, 420), (0, 11, 200, 420), (11, 11, 5, 30), (7, 20, 0, 15), (10, 11, 218, 426)]:
        s, n = np.array([k0, k1], float), np.array([n0, n1], float)
        f = FX.firth_fit(Xg, s, n)
        assert abs(f["beta"][1] - np.log((k1 + .5) * (n0 - k0 + .5) / ((n1 - k1 + .5) * (k0 + .5)))) < 1e-7
        assert abs(FX.plrt(Xg, s, n, [1], f)["p"] - float(FX.firth_2x2_plrt(k1, n1, k0, n0))) < 1e-9


def test_exact_power_against_explicit_double_loop():
    n1, n0, p0, orr = 5, 8, 0.4, 3.0
    p1 = orr * p0 / (1 - p0 + orr * p0)
    brute = sum(st.binom.pmf(a, n1, p1) * st.binom.pmf(b, n0, p0)
                for a, b in itertools.product(range(n1 + 1), range(n0 + 1))
                if float(FX.firth_2x2_plrt(a, n1, b, n0)) < 0.05)
    assert abs(FX.exact_power_2x2(n1, n0, p0, orr)[0] - brute) < 1e-12
    pw = FX.exact_power_2x2(11, 400, 0.5, [1.0, 2.0, 4.0, 8.0, 16.0])
    assert np.all(np.diff(pw) > 0) and np.all((pw >= 0) & (pw <= 1))
    assert pw[0] < 0.07                                              # type I error close to the nominal level
    assert abs(FX.exact_power_2x2(11, 400, 0.5, 4.0)[0] - FX.exact_power_2x2(11, 400, 0.5, 0.25)[0]) < 1e-12
    grid = np.arange(1.0, 50.01, 0.25)
    mde = FX.minimal_detectable_or(11, 400, 0.5, grid)
    assert FX.exact_power_2x2(11, 400, 0.5, mde)[0] >= 0.80 > FX.exact_power_2x2(11, 400, 0.5, mde - 0.25)[0]
    assert np.isnan(FX.minimal_detectable_or(2, 3, 0.5, grid))


def test_joint_test_and_reparametrization_invariance_synthetic(synthetic_logit):
    X, y = synthetic_logit
    Xm = X.to_numpy()
    one = FX.plrt(Xm, y, None, [3])
    assert abs(one["p"] - FX.firth_table(X, y, ["x"])["p_plrt"].iloc[0]) < 1e-12 and one["df"] == 1
    two = FX.plrt(Xm, y, None, [1, 2])
    assert two["df"] == 2 and two["lr"] >= max(FX.plrt(Xm, y, None, [1])["lr"], FX.plrt(Xm, y, None, [2])["lr"]) - 1e-9
    # SYNTHETIC two overlapping indicators g, d:  u = g + d, v = g  ->  coefficient of v is beta_g - beta_d
    rng = np.random.default_rng(SEED + 1)
    gi, di = (rng.random(len(y)) < 0.2).astype(float), (rng.random(len(y)) < 0.15).astype(float)
    A = pd.DataFrame({"const": 1.0, "g": gi, "d": di})
    B = pd.DataFrame({"const": 1.0, "u": gi + di, "v": gi})
    fa, fb = FX.firth_fit(A.to_numpy(), y), FX.firth_fit(B.to_numpy(), y)
    assert abs((fa["beta"][1] - fa["beta"][2]) - fb["beta"][2]) < 1e-7
    assert abs(FX.plrt(A.to_numpy(), y, None, [1, 2], fa)["lr"] - FX.plrt(B.to_numpy(), y, None, [1, 2], fb)["lr"]) < 1e-7


def test_separation_is_handled_synthetic():
    """SYNTHETIC complete separation: the Firth estimate and its profile interval stay finite."""
    X = pd.DataFrame({"const": 1.0, "x": np.r_[np.ones(6), np.zeros(30)]})
    y = np.r_[np.ones(6), np.ones(10), np.zeros(20)]
    t = FX.firth_table(X, y, ["x"]).iloc[0]
    assert np.isfinite([t["beta"], t["ci95_low"], t["ci95_high"]]).all() and t["ci95_low"] < t["odds_ratio"] < t["ci95_high"]


# ---------------------------------------------------------------------------------------------------------------
# inheritance mapping (SYNTHETIC records)
# ---------------------------------------------------------------------------------------------------------------
def test_classify_truth_table():
    exp = {(0, 0, 0): "unknown", (1, 0, 0): "AD", (0, 1, 0): "AR", (1, 1, 0): "AD_AR", (0, 0, 1): "XL",
           (1, 0, 1): "XL", (0, 1, 1): "XL", (1, 1, 1): "XL"}
    for k, v in exp.items():
        assert INH.classify(*map(bool, k)) == v
    assert set(exp.values()) == set(INH.CLASSES)
    assert INH.GENCC_MOI["HP:0032113"] == ("AD", "AR") and INH.CLINGEN_MOI["SD"] == ("AD", "AR")
    for absent in ("HP:0001427", "HP:0000005", "HP:0001450", "HP:0010984"):   # mitochondrial, unknown, Y, digenic
        assert absent not in INH.GENCC_MOI
    assert "MT" not in INH.CLINGEN_MOI and "UD" not in INH.CLINGEN_MOI and "mitochondrial" not in INH.G2P_MOI


def test_parsers_and_gene_inheritance_synthetic():
    """SYNTHETIC miniature GenCC / ClinGen / G2P tables in the real column layouts."""
    gencc = pd.DataFrame({
        "uuid": list("abcdefg"),
        "gene_curie": ["HGNC:1", "HGNC:1", "HGNC:2", "HGNC:3", "HGNC:4", "HGNC:5", "HGNC:6"],
        "disease_title": "d", "submitter_title": ["S1", "S2", "S1", "Orphanet", "S1", "S1", "S1"],
        "classification_title": ["Definitive", "Limited", "Strong", "Supportive", "Moderate", "Definitive", "Strong"],
        "moi_curie": ["HP:0000006", "HP:0000007", "HP:0032113", "HP:0000007", "HP:0001419", "HP:0001427",
                      "HP:0000007"]})
    clingen_text = "\n".join([
        '"CLINGEN GENE DISEASE VALIDITY CURATIONS","","","","","","","","",""',
        '"FILE CREATED: 2000-01-01","","","","","","","","",""',
        '"+++","+++","+++","+++","+++","+++","+++","+++","+++","+++"',
        '"GENE SYMBOL","GENE ID (HGNC)","DISEASE LABEL","DISEASE ID (MONDO)","MOI","SOP","CLASSIFICATION",'
        '"ONLINE REPORT","CLASSIFICATION DATE","GCEP"',
        '"+++","+++","+++","+++","+++","+++","+++","+++","+++","+++"',
        '"G6","HGNC:6","x","MONDO:1","AD","SOP1","Definitive","r1","2000","P"',
        '"G7","HGNC:7","x","MONDO:2","AR","SOP1","Disputed","r2","2000","P"',
        '"G5","HGNC:5","x","MONDO:3","MT","SOP1","Definitive","r3","2000","P"'])
    cg = INH.read_clingen_csv(clingen_text)
    assert list(cg["GENE ID (HGNC)"]) == ["HGNC:6", "HGNC:7", "HGNC:5"]
    g2p = pd.DataFrame({"g2p id": ["G2P1", "G2P2", "G2P3"], "hgnc id": ["7", "8", None], "disease name": "d",
                        "panel": "DD", "confidence": ["strong", "limited", "definitive"],
                        "allelic requirement": ["monoallelic_X_hemizygous", "biallelic_autosomal",
                                                "monoallelic_autosomal"]})
    rec = pd.concat([INH.parse_gencc(gencc), INH.parse_clingen(cg), INH.parse_g2p(g2p)], ignore_index=True)
    assert list(rec.columns) == INH.REC_COLS and len(rec) == 7 + 3 + 2
    ids = [f"HGNC:{i}" for i in range(1, 10)]
    gi = INH.gene_inheritance(rec, ids).set_index("hgnc_id")
    exp = {"HGNC:1": "AD",        # the AR record is only 'Limited'
           "HGNC:2": "AD_AR",     # semidominant sets both
           "HGNC:3": "unknown",   # Supportive only
           "HGNC:4": "XL", "HGNC:5": "unknown",   # mitochondrial sets nothing
           "HGNC:6": "AD_AR",     # GenCC AR + ClinGen AD
           "HGNC:7": "XL",        # G2P only; ClinGen record is 'Disputed'
           "HGNC:8": "unknown", "HGNC:9": "unknown"}
    assert gi["inheritance_class"].to_dict() == exp
    assert gi.loc["HGNC:3", "inheritance_class_incl_supportive"] == "AR"
    assert gi.loc["HGNC:6", "inheritance_sources"] == "GenCC;ClinGen" and gi.loc["HGNC:6", "n_inheritance_sources"] == 2
    assert gi.loc["HGNC:7", "inheritance_sources"] == "G2P" and gi.loc["HGNC:5", "gencc_n_records"] == 1
    assert gi.loc["HGNC:2", "gencc_submitters"] == "S1" and gi.loc["HGNC:9", "n_inheritance_sources"] == 0


# ---------------------------------------------------------------------------------------------------------------
# cache integrity and real intermediates
# ---------------------------------------------------------------------------------------------------------------
def test_raw_cache_hashes_match_manifest():
    man = _load_manifest()
    shipped = json.loads((RAW / "MANIFEST_m7_entries.json").read_text())
    assert set(shipped) == {INH.GENCC_NAME, INH.CLINGEN_NAME}
    for name in (INH.GENCC_NAME, INH.CLINGEN_NAME, INH.G2P_NAME):
        assert (EXTERNAL / name).exists(), f"missing cache file {name}"
        assert man[name]["sha256"] == sha256_file(EXTERNAL / name)
        assert len(man[name]["upstream_sha256"]) == 64 and man[name]["upstream_bytes"] > 0
    for name, ent in shipped.items():
        assert ent["sha256"] == man[name]["sha256"] and ent["url"].startswith("https://")
    probes = json.loads((RAW / "m7_network_probes.json").read_text())
    assert all({"utc", "url", "result", "action"} <= set(p) for p in probes)


def test_gene_table_schema_and_keys(res):
    g = res["genes"]
    harm = pd.read_parquet(PROCESSED / "harmonized_gene_sets.parquet")
    a = harm[harm["in_A"]]
    assert len(g) == len(a) and g["hgnc_id"].is_unique and set(g["hgnc_id"]) == set(a["hgnc_id"])
    assert g["hgnc_id"].str.fullmatch(r"HGNC:\d+").all()
    key = a.set_index("hgnc_id")
    for col in ("approved_symbol", "partition", "ensembl_gene_id"):
        assert (g[col].to_numpy() == key.loc[g["hgnc_id"], col].to_numpy()).all()
    assert set(g["partition"]) == {"amc_sc_intersection", "amc_only"}
    bools = ["has_lof_evidence", "has_gof_evidence", "has_dn_evidence", "any_gof_or_dn", "mechanism_unknown",
             "pure_gof", "has_gof_g2p", "has_dn_g2p", "any_gof_or_dn_g2p_only", "g2p_assessed",
             "clinvar_lof_supported", "inh_ad", "inh_ar", "inh_xl", "in_m0_complete_cases"] + \
            [f"{s}_{f}" for s in ("gencc", "clingen", "g2p") for f in ("ad", "ar", "xl")]
    for c in bools:
        assert g[c].dtype == bool, c
    for c in ("mechanism_source", "inheritance_sources", "gencc_submitters", "gencc_moi_terms", "clingen_moi_terms",
              "g2p_moi_terms", "inheritance_class", "inheritance_class_incl_supportive", "mechanism_call"):
        assert c in g.columns
    assert set(g["mechanism_call"]) <= {"-1", "+1", "mixed", "unknown"}
    assert set(g["inheritance_class"]) <= set(INH.CLASSES)


def test_mechanism_flags_are_the_m5_columns(res):
    g = res["genes"].set_index("hgnc_id")
    m5t = pd.read_csv(RESULTS / "m5" / "mechanism_annotations.csv", dtype={"call": str}).set_index("hgnc_id").loc[g.index]
    for c in ("has_lof_evidence", "has_gof_evidence", "has_dn_evidence", "clinvar_n_plp", "clinvar_n_truncating"):
        assert (g[c].to_numpy() == m5t[c].to_numpy()).all(), c
    assert (g["mechanism_call"].to_numpy() == m5t["call"].to_numpy()).all()
    assert (g["any_gof_or_dn"] == (g["has_gof_evidence"] | g["has_dn_evidence"])).all()
    assert (g["mechanism_unknown"] == (g["mechanism_call"] == "unknown")).all()
    assert (g["pure_gof"] == (g["mechanism_call"] == "+1")).all()
    # database-only flags are a subset; the difference can only come from the curated literature table
    lit = {(r[1], r[2]) for r in mech.LIT_MECHANISM}
    for full, db, cls in (("has_gof_evidence", "has_gof_g2p", "GoF"), ("has_dn_evidence", "has_dn_g2p", "DN")):
        assert not (g[db] & ~g[full]).any()
        extra = set(g.index[g[full] & ~g[db]])
        assert extra <= {h for h, c in lit if c == cls}
    assert (g["any_gof_or_dn_g2p_only"] == (g["has_gof_g2p"] | g["has_dn_g2p"])).all()


def test_inheritance_columns_consistent_and_reproducible_from_cache(res):
    g = res["genes"]
    for f in ("ad", "ar", "xl"):
        assert (g[f"inh_{f}"] == (g[f"gencc_{f}"] | g[f"clingen_{f}"] | g[f"g2p_{f}"])).all()
    assert list(g["inheritance_class"]) == [INH.classify(a, r, x) for a, r, x in zip(g["inh_ad"], g["inh_ar"], g["inh_xl"])]
    nsrc = sum(g[[f"{s}_ad", f"{s}_ar", f"{s}_xl"]].any(axis=1).astype(int) for s in ("gencc", "clingen", "g2p"))
    assert (g["n_inheritance_sources"] == nsrc).all()
    assert ((g["inheritance_class"] == "unknown") == (nsrc == 0)).all()
    # admitting Supportive records can only add flags: a known class never becomes unknown
    assert not ((g["inheritance_class"] != "unknown") & (g["inheritance_class_incl_supportive"] == "unknown")).any()
    rec, meta = INH.load_records()                                   # complete files, read from the cache
    fresh = INH.gene_inheritance(rec, list(g["hgnc_id"]))
    pd.testing.assert_frame_equal(fresh, g[fresh.columns].reset_index(drop=True))
    assert (g["g2p_assessed"] == g["hgnc_id"].isin(set(rec.loc[(rec["source"] == "G2P") & rec["qualifies"], "hgnc_id"]))).all()
    assert meta["gencc_rows"] == res["summary"]["source_meta"]["gencc_rows"] > 0
    assert rec.loc[rec["source"] != "G2P", "hgnc_id"].str.fullmatch(r"HGNC:\d+").all()


def test_inheritance_records_schema(res):
    r, g = res["records"], res["genes"]
    assert list(r.columns) == INH.REC_COLS
    assert set(r["source"]) <= {"GenCC", "ClinGen", "G2P"} and set(r["hgnc_id"]) <= set(g["hgnc_id"])
    assert r["qualifies_incl_supportive"].all() and not (r["qualifies"] & ~r["qualifies_incl_supportive"]).any()
    assert set("+".join(r["moi_flags"]).split("+")) <= {"AD", "AR", "XL", ""}
    q = r[r["qualifies"] & (r["moi_flags"] != "")]
    assert set(q["hgnc_id"]) == set(g.loc[g["inheritance_class"] != "unknown", "hgnc_id"])


# ---------------------------------------------------------------------------------------------------------------
# analysis set and models
# ---------------------------------------------------------------------------------------------------------------
def test_analysis_frame_is_the_m0_design(res, frame):
    cov = pd.read_parquet(PROCESSED / "gene_covariates.parquet")
    d0 = design(cov[cov["in_A"]]).set_index("hgnc_id")
    assert len(frame) == len(d0) == json.loads((RESULTS / "m0" / "m0_summary.json").read_text())["n_contrast_complete_cases"]
    assert frame["hgnc_id"].is_unique and set(frame["hgnc_id"]) == set(d0.index)
    for c in COVARS:
        assert np.allclose(frame[c].to_numpy(), d0.loc[frame["hgnc_id"], c].to_numpy())
        assert abs(frame[c].mean()) < 1e-9 and abs(frame[c].std(ddof=0) - 1) < 1e-9
    assert (frame["y"] == (frame["partition"] == "amc_sc_intersection")).all()
    assert set(res["genes"].loc[res["genes"]["in_m0_complete_cases"], "hgnc_id"]) == set(frame["hgnc_id"])
    assert res["summary"]["n_analysis_set"] == len(frame)


def test_primary_json_schema_and_logic(res):
    p = res["primary"]
    assert PRIMARY_KEYS <= set(p) and p["step"] == "M7" and p["covariate_adjusted"] is True
    assert p["outcome"] in ("supported", "not supported", "not assessable")
    assert p["design_logged_utc"] == m7.DESIGN_LOGGED_UTC
    assert f"Design logged (UTC): {m7.DESIGN_LOGGED_UTC}" in (REPO_ROOT / "CHANGELOG_m7.md").read_text()
    nb = p["n_by_group"]
    assert nb["intersection"] + nb["amc_only"] == p["n_total"] == nb["evidence_yes"] + nb["evidence_no"]
    assert nb["evidence_yes_intersection"] + nb["evidence_yes_amc_only"] == nb["evidence_yes"]
    assert nb["evidence_no_intersection"] + nb["evidence_no_amc_only"] == nb["evidence_no"]
    assert isinstance(p["caveats"], list) and len(p["caveats"]) >= 3 and isinstance(p["ci95"], list) and len(p["ci95"]) == 2
    if p["outcome"] == "not assessable":                             # decision rule, whatever the data say
        assert p["p_value"] is None and p["effect"] is None and p["reason_if_not_assessable"]
    else:
        assert p["reason_if_not_assessable"] == "" and 0 <= p["p_value"] <= 1
        assert (p["outcome"] == "supported") == (p["p_value"] < m7.ALPHA)
        assert 0 < p["ci95"][0] < p["effect"] < p["ci95"][1]
        assert p["n_total"] >= m7.MIN_N and min(nb["evidence_yes"], nb["evidence_no"]) >= m7.MIN_GROUP


def test_primary_model_reproduced_by_m0_implementation_and_closed_form(res, frame):
    """Independent re-computation: the M0 Firth code for the adjusted fit, the closed form for the 2 x 2 table."""
    mod = res["models"]
    pa = mod[(mod["analysis"] == "P") & (mod["model"] == "adjusted")].iloc[0]
    pu = mod[(mod["analysis"] == "P") & (mod["model"] == "unadjusted")].iloc[0]
    x = frame["any_gof_or_dn"].astype(float)
    y = frame["y"].to_numpy()
    ref = S.firth_logistic(frame[["const"] + COVARS].assign(x=x), y, test=["x"]).set_index("term").loc["x"]
    assert abs(ref["beta"] - pa["beta"]) < 1e-7 and abs(ref["p_plrt"] - pa["p_plrt"]) < 1e-8
    assert abs(ref["se"] - pa["se_wald"]) < 1e-7
    a, b = float((x * y).sum()), float((x * (1 - y)).sum())
    c, dd = float(((1 - x) * y).sum()), float(((1 - x) * (1 - y)).sum())
    assert abs(pu["odds_ratio"] - (a + .5) * (dd + .5) / ((b + .5) * (c + .5))) < 1e-7
    assert abs(pu["p_plrt"] - float(FX.firth_2x2_plrt(a, a + b, c, c + dd))) < 1e-9
    p = res["primary"]
    if p["outcome"] != "not assessable":
        assert abs(p["effect"] - pa["odds_ratio"]) < 1e-12 and abs(p["p_value"] - pa["p_plrt"]) < 1e-12
        assert abs(p["unadjusted"]["effect"] - pu["odds_ratio"]) < 1e-12
    Xm = frame[["const"] + COVARS].assign(x=x).to_numpy(float)       # interval endpoints sit on the 95% contour
    fit = FX.firth_fit(Xm, y)
    for end in (pa["ci95_low"], pa["ci95_high"]):
        dev = 2 * (fit["pll"] - FX.firth_fit(Xm, y, fixed={Xm.shape[1] - 1: float(np.log(end))})["pll"])
        assert abs(dev - FX.CHI2_95_1DF) < 1e-5


def test_models_table_schema_and_invariants(res):
    mod = res["models"]
    need = {"analysis", "label", "role", "model", "covariates", "n", "n_intersection", "n_amc_only", "term", "beta",
            "se_wald", "odds_ratio", "ci95_low", "ci95_high", "lr", "df", "p_plrt", "term_is_binary", "n_term1",
            "n_term1_intersection", "n_term1_amc_only", "note"}
    assert need <= set(mod.columns)
    assert set(mod["role"]) == {"primary", "secondary", "exploratory_post_hoc"}
    assert len(mod[(mod["role"] == "primary") & (mod["model"] == "adjusted")]) == 1
    assert set(mod.loc[mod["role"] == "primary", "analysis"]) == {"P"}
    pre = {"P", "S1", "S2", "S3", "S4", "S5a", "S5b", "S6", "S7a", "S7b", "S7c", "S7d", "S8", "S9", "S10"}
    assert pre == set(mod.loc[mod["role"] != "exploratory_post_hoc", "analysis"])   # every pre-registered analysis
    assert mod.loc[mod["role"] == "exploratory_post_hoc", "label"].str.startswith("POST HOC").all()
    assert not mod.duplicated(["analysis", "model", "term"]).any()
    for a in pre - {"S9", "S10"}:                                    # rule 6: with and without adjustment
        assert set(mod.loc[mod["analysis"] == a, "model"]) == {"adjusted", "unadjusted"}, a
    assert (mod.loc[mod["model"] == "adjusted", "covariates"] == "+".join(COVARS)).all()
    assert (mod.loc[mod["model"] == "unadjusted", "covariates"].isna()).all()
    assert "z_log_pubmed" not in mod.loc[mod["analysis"] == "S10", "covariates"].iloc[0]
    assert (mod["n_intersection"] + mod["n_amc_only"] == mod["n"]).all()
    est = mod[mod["note"].isna() | (mod["note"] == "")]
    assert ((est["p_plrt"] >= 0) & (est["p_plrt"] <= 1)).all() and (est["lr"] >= 0).all()
    one = est[est["df"] == 1]
    assert ((one["ci95_low"] < one["odds_ratio"]) & (one["odds_ratio"] < one["ci95_high"])).all()
    assert np.allclose(np.exp(one["beta"]), one["odds_ratio"])
    assert np.allclose(st.chi2.sf(est["lr"], est["df"]), est["p_plrt"])
    b = mod[mod["term_is_binary"]]
    assert (b["n_term1_intersection"] + b["n_term1_amc_only"] == b["n_term1"]).all() and (b["n_term1"] <= b["n"]).all()
    joint = mod[mod["term"] == "inheritance_joint"]
    assert (joint["df"] >= 2).all() and len(joint) == 6


def test_sensitivity_sets_are_what_the_design_says(res, frame):
    mod = res["models"].set_index(["analysis", "model", "term"])
    assert mod.loc[("S1", "adjusted", "any_gof_or_dn"), "n"] == int((~frame["mechanism_unknown"]).sum())
    assert mod.loc[("S3", "adjusted", "any_gof_or_dn"), "n"] == int(frame["g2p_assessed"].sum())
    assert mod.loc[("S7a", "adjusted", "inh_AD"), "n"] == int((frame["inheritance_class"] != "unknown").sum())
    assert mod.loc[("S8", "adjusted", "z_truncating_share"), "n"] == int((frame["clinvar_n_plp"] >= m7.MIN_PLP).sum())
    assert mod.loc[("S6", "adjusted", "pure_gof"), "n_term1"] == int(frame["pure_gof"].sum())
    assert mod.loc[("S2", "adjusted", "mechanism_unknown"), "n_term1"] == int(frame["mechanism_unknown"].sum())
    assert mod.loc[("S4", "adjusted", "any_gof_or_dn_g2p_only"), "n_term1"] == int(frame["any_gof_or_dn_g2p_only"].sum())
    # the unknown-mechanism indicator does not overlap the primary predictor
    assert not (frame["mechanism_unknown"] & frame["any_gof_or_dn"]).any()
    # E3: the ratio row equals the ratio of the two component odds ratios of the joint model
    for model in ("adjusted", "unadjusted"):
        ratio = mod.loc[("E3", model, "has_gof_evidence"), "odds_ratio"] / mod.loc[("E3", model, "has_dn_evidence"), "odds_ratio"]
        assert abs(ratio - mod.loc[("E3", model, "gof_minus_dn_effect"), "odds_ratio"]) < 1e-6 * ratio


def test_contingency_power_and_ascertainment_tables(res, frame):
    c, g = res["cont"], res["genes"]
    assert (c["n_intersection"] + c["n_amc_only"] == c["n_genes"]).all()
    tot = c.groupby(["scope", "variable"])["n_genes"].sum()
    assert (tot.xs("all_amc_genes") == len(g)).all() and (tot.xs("analysis_set_complete_covariates") == len(frame)).all()
    mc = c[(c["scope"] == "all_amc_genes") & (c["variable"] == "mechanism_call")].set_index("level")["n_genes"].to_dict()
    assert mc == g["mechanism_call"].value_counts().to_dict() == res["summary"]["mechanism_calls"]
    pw = res["power"]
    assert set(pw["predictor"]) == {"pure_gof", "any_gof_or_dn"}
    pp = pw[pw["quantity"] == "power"]
    assert ((pp["value"] >= 0) & (pp["value"] <= 1)).all() and len(pp) == 2 * len(m7.POWER_ORS)
    for name, sub in pp.groupby("predictor"):
        n1, n0, p0 = int(sub["n_exposed"].iloc[0]), int(sub["n_unexposed"].iloc[0]), sub["reference_probability"].iloc[0]
        assert n1 + n0 == len(frame) and abs(p0 - frame["y"].mean()) < 1e-12 and n1 == int(frame[name].sum())
        assert np.allclose(FX.exact_power_2x2(n1, n0, p0, sub["odds_ratio"].to_numpy()), sub["value"].to_numpy())
    asc = res["asc"]
    for k in ("any_gof_or_dn", "any_mechanism_evidence", "g2p_assessed"):
        a = asc[k]
        assert a["n_1"] + a["n_0"] == len(frame) and 0 <= a["auc_publications_predicting_1"] <= 1
        assert abs(a["auc_publications_predicting_1"] - a["mannwhitney_u"] / (a["n_1"] * a["n_0"])) < 1e-12
        lo, hi = a["or_per_sd_log_publications_alone_ci95"]
        assert lo < a["or_per_sd_log_publications_alone"] < hi
    q = res["quart"]
    assert (q.groupby("predictor")["n_genes"].sum() == len(frame)).all()
    assert (q.groupby("predictor")["n_predictor_1"].sum().to_dict()
            == {k: asc[k]["n_1"] for k in ("any_gof_or_dn", "any_mechanism_evidence", "g2p_assessed")})


# ---------------------------------------------------------------------------------------------------------------
# reproducibility
# ---------------------------------------------------------------------------------------------------------------
def test_runner_is_offline_and_byte_identical(res, tmp_path, monkeypatch):
    """A second run, with every HTTP request forbidden, reproduces all result and intermediate files byte for byte."""
    import requests

    def no_network(*a, **k):
        raise AssertionError("the M7 runner must not use the network when the cache is present")

    monkeypatch.setattr(requests, "request", no_network)
    monkeypatch.setattr(requests, "get", no_network)
    out, proc = tmp_path / "results", tmp_path / "processed"
    out.mkdir(), proc.mkdir()
    monkeypatch.setattr(m7, "OUT", out)
    monkeypatch.setattr(m7, "PROC_OUT", proc)
    m7.run()
    sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
    assert sorted(p.name for p in OUT.iterdir() if p.is_file()) == sorted(RESULT_FILES) \
        == sorted(p.name for p in out.iterdir())
    assert sorted(p.name for p in proc.iterdir()) == sorted(PROC_FILES)
    for n in RESULT_FILES:
        assert sha(OUT / n) == sha(out / n), n
    for n in PROC_FILES:
        assert sha(PROCESSED / n) == sha(proc / n), n
