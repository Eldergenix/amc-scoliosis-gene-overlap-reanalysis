"""M0 gate: data hygiene, HGNC mapping, and statistical estimators."""
import math

import numpy as np
import pandas as pd
import pytest

from amc_sc import hygiene as H
from amc_sc import stats as S
from amc_sc import survival as SV
from amc_sc.covariates import yanai_tau

ANCHORS = {"MEGF10": "amc_sc_intersection", "ZC4H2": "amc_sc_intersection",
           "FBN2": "amc_sc_intersection", "MYH3": "amc_sc_intersection",
           "TNNI2": "amc_sc_intersection", "CHRNG": "amc_sc_intersection",
           "MYOD1": "amc_sc_intersection", "IGF2": "amc_sc_intersection",
           "PIEZO2": "amc_sc_intersection", "PITX1": "amc_only"}


# ------------------------------------------------------------------ raw input integrity
def test_raw_counts_and_disjointness(raw):
    gs = raw["gene_sets"]
    so, ix, ao = (set(gs[k]) for k in H.RAW_SETS)
    assert (len(so), len(ix), len(ao)) == (681, 227, 217)
    assert not (so & ix) and not (so & ao) and not (ix & ao)
    assert len(so | ix | ao) == 1125
    for k in H.RAW_SETS:
        assert len(gs[k]) == len(set(gs[k]))


def test_raw_symbols_are_ascii(raw):
    for k in H.RAW_SETS:
        for s in raw["gene_sets"][k]:
            assert H.sanitize(s) == s


def test_sanitize_rejects_homoglyphs():
    with pytest.raises(ValueError):
        H.sanitize("MYH\u0417")          # Cyrillic Ze in place of the digit 3
    with pytest.raises(ValueError):
        H.sanitize("AC\u0422A1")         # Cyrillic Te


def test_table1_accounting(raw):
    t1 = raw["table1_functional_stratification"]
    listed = [g for v in t1["categories"].values() for g in v]
    assert len(listed) == 223 and len(set(listed)) == 223
    ix = set(raw["gene_sets"]["amc_sc_intersection"])
    assert set(listed) | set(t1["omitted_from_table1_in_paper"]) == ix
    assert set(t1["omitted_from_table1_in_paper"]) == {"AIMP1", "IGF2", "LIFR", "TGFB3"}


# --------------------------------------------- resolution logic on a SYNTHETIC HGNC table
def _fake_raw():
    return {"gene_sets": {"scoliosis_only": ["GPR126", "CRPPA", "HUWE1", "ZZ", "NOPE"],
                          "amc_sc_intersection": ["ADGRG6", "FBN2"],
                          "amc_only": ["ISPD", "HWE1", "MHS3", "CACNA1"]}}


def test_resolution_rules_on_synthetic_table(synthetic_hgnc):
    audit, harm = H.harmonize(_fake_raw(), synthetic_hgnc)
    res = audit.set_index("raw_symbol")["resolution"].to_dict()
    assert res["GPR126"] == "previous_symbol" and res["ISPD"] == "previous_symbol"
    assert res["HWE1"] == "curated_typo->approved"
    assert res["ZZ"] == "unresolved_ambiguous"            # alias of two records
    assert res["NOPE"] == "unresolved_not_in_hgnc"
    assert res["CACNA1"] == "unresolved_artifact"
    part = harm.set_index("approved_symbol")["partition"].to_dict()
    # alias collisions move to the intersection; membership is recomputed per HGNC ID
    assert part["ADGRG6"] == part["CRPPA"] == part["HUWE1"] == "amc_sc_intersection"
    assert harm["hgnc_id"].is_unique and harm["approved_symbol"].is_unique
    # a 'probable' typo does not count in the conservative membership
    hu = harm.set_index("approved_symbol").loc["HUWE1"]
    assert hu["in_S_conservative"] and not hu["in_A_conservative"]
    # phenotype-only loci are mapped but flagged as non-gene
    assert not harm.set_index("approved_symbol").loc["MHS3", "is_gene_locus"]


def test_curated_table_covers_catalogued_artifacts(raw):
    art = raw["known_paper_artifacts_for_m0_hygiene"]
    printed = {e["printed_symbol"] for e in art["suspected_symbol_typos_and_loci_in_figure2"]}
    handled_by_lookup = {"WHCR", "MHS3"}                  # resolved (or not) by the HGNC table
    assert printed - handled_by_lookup <= set(H.CURATED)
    assert "HWE1" in H.CURATED
    for cur in H.CURATED.values():
        assert cur["confidence"] in {"confirmed", "probable", "unresolved"}
        assert (cur["target"] is None) == (cur["confidence"] == "unresolved")
        assert len(cur["evidence"]) > 20


# ------------------------------------------------------- real HGNC outputs (M0 gate proper)
def test_every_raw_symbol_accounted_for(real_outputs, raw):
    audit, harm = real_outputs
    assert len(audit) == 1125
    printed = {(s, k) for k in H.RAW_SETS for s in raw["gene_sets"][k]}
    assert set(zip(audit["raw_symbol"], audit["raw_set"])) == printed
    mapped = audit["hgnc_id"].notna()
    assert audit.loc[mapped, "approved_symbol"].notna().all()
    un = audit[~mapped]
    assert un["resolution"].str.startswith("unresolved").all()
    assert (un["notes"].fillna("").str.len() > 20).all()   # every exclusion is explained
    assert harm["n_raw_entries"].sum() == mapped.sum()


def test_hgnc_bijection(real_outputs):
    audit, harm = real_outputs
    assert harm["hgnc_id"].is_unique and harm["approved_symbol"].is_unique
    assert harm["hgnc_id"].str.match(r"^HGNC:\d+$").all()
    pairs = audit.dropna(subset=["hgnc_id"])[["hgnc_id", "approved_symbol"]].drop_duplicates()
    assert pairs["hgnc_id"].is_unique and pairs["approved_symbol"].is_unique
    assert set(pairs["hgnc_id"]) == set(harm["hgnc_id"])
    assert audit.dropna(subset=["hgnc_id"]).groupby("raw_symbol")["hgnc_id"].nunique().max() == 1


def test_partition_is_disjoint_and_consistent(real_outputs):
    _, harm = real_outputs
    assert set(harm["partition"]) <= set(H.RAW_SETS)
    assert ((harm["partition"] == "amc_sc_intersection") == (harm["in_A"] & harm["in_S"])).all()
    assert ((harm["partition"] == "amc_only") == (harm["in_A"] & ~harm["in_S"])).all()
    assert (harm["in_A"] | harm["in_S"]).all()


def test_catalogued_collisions_resolved(real_outputs):
    audit, harm = real_outputs
    part = harm.set_index("approved_symbol")["partition"]
    assert part["ADGRG6"] == "amc_sc_intersection"
    assert part["CRPPA"] == "amc_sc_intersection"
    a = audit.drop_duplicates("raw_symbol").set_index("raw_symbol")
    assert a.loc["GPR126", "approved_symbol"] == "ADGRG6"
    assert a.loc["ISPD", "approved_symbol"] == "CRPPA"
    assert a.loc["KHL7", "approved_symbol"] == "KLHL7"
    for tok in ("PTLAH", "CACNA1", "AS1"):
        assert pd.isna(a.loc[tok, "hgnc_id"])


def test_anchor_genes_in_expected_sets(real_outputs):
    _, harm = real_outputs
    part = harm.set_index("approved_symbol")["partition"]
    for g, expected in ANCHORS.items():
        assert part[g] == expected, g


# ------------------------------------------------------------------------- estimators
def test_hypergeom_matches_direct_sum():
    r = S.hypergeom_overlap(50, 12, 10, 6)
    direct = sum(math.comb(12, i) * math.comb(38, 10 - i) for i in range(6, 11)) / math.comb(50, 10)
    assert r["p"] == pytest.approx(direct, rel=1e-10)
    assert r["fold_enrichment"] == pytest.approx(6 * 50 / (10 * 12))
    with pytest.raises(ValueError):
        S.hypergeom_overlap(10, 5, 4, 5)


def test_hypergeom_log_p_is_finite_for_extreme_overlap():
    r = S.hypergeom_overlap(19500, 908, 444, 227)
    assert np.isfinite(r["log10_p"]) and r["log10_p"] < -100


def test_chapman_formula(raw):
    f = raw["curation_funnel_and_capture_recapture"]["amc"]
    n1, m = f["literature_combined"], f["literature_hpo_overlap"]
    n2 = m + f["hpo_only_validated"]
    r = S.chapman(n1, n2, m)
    assert r["N_hat"] == pytest.approx((n1 + 1) * (n2 + 1) / (m + 1) - 1)
    assert r["var"] == pytest.approx((n1 + 1) * (n2 + 1) * (n1 - m) * (n2 - m) / ((m + 1) ** 2 * (m + 2)))
    assert r["observed_union"] == f["final_amc_total"] == 444
    assert r["ci95_lognormal_f0"][0] >= r["observed_union"]
    assert S.chapman(10, 10, 10)["N_hat"] == pytest.approx(10)      # identical lists: nothing unseen
    with pytest.raises(ValueError):
        S.chapman(5, 5, 6)


def test_loglinear_recovers_population_on_synthetic_lists():
    rng = np.random.default_rng(42)                                  # SYNTHETIC capture histories
    N, p = 5000, np.array([0.5, 0.4, 0.3])
    cap = rng.random((N, 3)) < p
    hist = pd.Series(["".join(str(int(x)) for x in row) for row in cap]).value_counts()
    counts = {h: int(hist.get(h, 0)) for h in ["100", "010", "001", "110", "101", "011", "111"]}
    fits = S.loglinear_three_source(counts)
    ind = fits[fits["interactions"] == "independence"].iloc[0]
    assert abs(ind["N_hat"] - N) / N < 0.03
    assert len(fits) == 8 and fits["aic"].is_monotonic_increasing


def test_bh_fdr():
    from statsmodels.stats.multitest import multipletests
    p = np.array([0.001, 0.008, 0.039, 0.041, 0.042, 0.06, 0.074, 0.205, 0.212, 0.216])
    assert np.allclose(S.bh_fdr(p), multipletests(p, method="fdr_bh")[1])
    assert np.isnan(S.bh_fdr(np.array([0.01, np.nan]))[1])


def test_firth_agrees_with_mle_on_large_sample_and_survives_separation():
    import statsmodels.api as sm
    rng = np.random.default_rng(42)                                  # SYNTHETIC regression data
    n = 4000
    X = pd.DataFrame({"const": 1.0, "x1": rng.normal(size=n), "x2": rng.integers(0, 2, n).astype(float)})
    y = (rng.random(n) < 1 / (1 + np.exp(-(-0.5 + 0.8 * X.x1 - 0.4 * X.x2)))).astype(float)
    fr = S.firth_logistic(X, y)
    mle = sm.Logit(y, X).fit(disp=0)
    assert np.allclose(fr["beta"], mle.params, atol=0.01)
    assert np.allclose(fr["se"], mle.bse, rtol=0.02)
    Xs = pd.DataFrame({"const": 1.0, "x": np.r_[np.zeros(20), np.ones(20)]})
    ys = np.r_[np.zeros(20), np.ones(20)]                            # complete separation
    fs = S.firth_logistic(Xs, ys)
    assert np.isfinite(fs["beta"]).all() and fs.loc[1, "beta"] > 2 and fs.loc[1, "p_plrt"] < 1e-6


def test_firth_plrt_matches_ordinary_lrt_on_large_sample():
    """Regression test for a defect found in M0: the null fit must keep the full-design
    penalty. With n large the penalized LRT must agree with the ordinary LRT and with Wald."""
    import statsmodels.api as sm
    from scipy import stats as st
    rng = np.random.default_rng(7)                                   # SYNTHETIC regression data
    n = 3000
    X = pd.DataFrame({"const": 1.0, "x1": rng.normal(size=n), "noise": rng.normal(size=n),
                      "x3": rng.integers(0, 2, n).astype(float)})
    y = (rng.random(n) < 1 / (1 + np.exp(-(0.2 + 0.15 * X.x1 + 0.3 * X.x3)))).astype(float)
    fr = S.firth_logistic(X, y).set_index("term")
    full = sm.Logit(y, X).fit(disp=0)
    for c in ["x1", "noise", "x3"]:
        red = sm.Logit(y, X.drop(columns=c)).fit(disp=0)
        p_lrt = st.chi2.sf(2 * (full.llf - red.llf), 1)
        assert fr.loc[c, "p_plrt"] == pytest.approx(p_lrt, rel=0.05, abs=2e-3), c
        p_wald = 2 * st.norm.sf(abs(fr.loc[c, "beta"] / fr.loc[c, "se"]))
        assert abs(np.log10(fr.loc[c, "p_plrt"]) - np.log10(p_wald)) < 0.2, c


def test_yanai_tau_limits():
    tau = yanai_tau(np.array([[5.0, 5, 5, 5], [8, 0, 0, 0], [0, 0, 0, 0]]))
    assert tau[0] == pytest.approx(0) and tau[1] == pytest.approx(1) and np.isnan(tau[2])


# --------------------------------------------------- competing risks (SYNTHETIC cohorts)
def test_fine_gray_recovers_subdistribution_hazard_ratio():
    est = []
    for seed in range(8):
        t, e, z = SV.simulate_fine_gray(3000, beta1=0.5, cens_rate=0.3, seed=seed)
        est.append(SV.fine_gray(t, e, z)["beta"][0])
    assert abs(np.mean(est) - 0.5) < 0.05
    t, e, z = SV.simulate_fine_gray(3000, beta1=0.0, cens_rate=0.3, seed=42)
    r = SV.fine_gray(t, e, z)
    assert abs(r["beta"][0]) < 3 * r["se"][0]


def test_aalen_johansen_matches_truth_without_censoring():
    t, e, z = SV.simulate_fine_gray(20000, beta1=0.0, p_cause1=0.5, cens_rate=0.0, seed=42)
    times, cif = SV.aalen_johansen_cif(t, e, cause=1)
    assert cif[-1] == pytest.approx((e == 1).mean(), abs=1e-12)     # no censoring: CIF = proportion
    assert np.all(np.diff(cif) >= 0) and cif[-1] == pytest.approx(0.5, abs=0.02)
    i = np.searchsorted(times, 1.0)
    assert cif[i] == pytest.approx(0.5 * (1 - np.exp(-1.0)), abs=0.02)
