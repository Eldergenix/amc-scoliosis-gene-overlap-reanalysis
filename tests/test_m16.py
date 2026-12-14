"""M16 gate: onset-rate proxy. Tests assert invariants, schemas, numerical correctness against brute force or
analytic values, and reproducibility; none asserts an empirical outcome. SYNTHETIC inputs are labelled and are never
written to results/."""
import gzip
import hashlib
import json

import numpy as np
import pandas as pd
import pytest
import scipy.optimize as so
import scipy.stats as st

from amc_sc import EXTERNAL, PROCESSED, RAW, RESULTS, REPO_ROOT
from amc_sc import devwindow as DW
from amc_sc import fetch as F
from amc_sc import m0 as M0
from amc_sc import mechanism as ME
from amc_sc import onset as O
from amc_sc import stats as S

OUT = RESULTS / "m16"
INT, AMC = "amc_sc_intersection", "amc_only"
T13 = np.array([4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 16, 18, 19], float)     # prenatal weeks of the Evo-Devo series


# ------------------------------------------------------------------------------------------------------ fixtures
@pytest.fixture(scope="module")
def genes():
    cov = pd.read_parquet(PROCESSED / "gene_covariates.parquet")
    return cov[cov["in_A"]].copy()


@pytest.fixture(scope="module")
def ages():
    return O.group_ages()


@pytest.fixture(scope="module")
def ts():
    return pd.read_parquet(PROCESSED / "m8_evodevo_timeseries.parquet",
                           columns=["ensembl_gene_id", "hgnc_id", "group", "median_tpm"])


def synthetic_profiles(rng, g=200, n=13):
    """SYNTHETIC random-walk profiles (not data)."""
    return rng.normal(size=(g, n)).cumsum(axis=1)


# ------------------------------------------------------------------------------------------------- smoothing
def test_runmed3_analytic_cases():
    assert np.array_equal(O.runmed3([0, 0, 5, 0, 0.0]), np.zeros(5))                 # single-stage spike removed
    assert np.array_equal(O.runmed3([0, 0, 0, 5, 5, 5.0]), [0, 0, 0, 5, 5, 5])       # step unchanged
    assert np.array_equal(O.runmed3([0, 1, 2, 3, 4.0]), [0, 1, 2, 3, 4])             # ramp unchanged, both ends
    assert np.array_equal(O.runmed3([3, 3, 3, 6.0]), [3, 3, 3, 3])                   # spike at the last stage
    assert np.array_equal(O.runmed3([6, 3, 3, 3.0]), [3, 3, 3, 3])                   # spike at the first stage
    assert np.array_equal(O.runmed3([1, 7.0]), [1, 7])                               # fewer than three points
    x = np.array([2.0, 9.0, 4.0, 5.0, 1.0, 8.0])
    y = O.runmed3(x)
    assert np.array_equal(y[1:-1], [4, 5, 4, 5])
    assert y[0] == np.median([x[0], y[1], 3 * y[1] - 2 * y[2]])
    assert y[-1] == np.median([x[-1], y[-2], 3 * y[-2] - 2 * y[-3]])


def test_runmed3_batch_equals_rowwise():
    Y = synthetic_profiles(np.random.default_rng(1), 50, 12)
    B = O.runmed3(Y)
    assert B.shape == Y.shape
    for i in range(len(Y)):
        assert np.array_equal(B[i], O.runmed3(Y[i]))


# ------------------------------------------------------------------------------------------------- fits
def test_pava_matches_scipy_and_kkt():
    rng = np.random.default_rng(2)
    for n in (1, 2, 5, 13, 21):
        for _ in range(40):
            y = rng.normal(size=n).cumsum() if rng.random() < 0.5 else rng.integers(0, 4, n).astype(float)
            m = O.pava(y)
            assert np.all(np.diff(m) >= -1e-12)
            assert np.allclose(m, so.isotonic_regression(y).x, atol=1e-10)
            assert abs(m.sum() - y.sum()) < 1e-9                                   # block means preserve the sum
    assert len(O.pava(np.zeros(0))) == 0


def _brute_unimodal_sse(y):
    """Brute force: constrained least squares (SLSQP) for every mode position."""
    n, best = len(y), np.inf
    for k in range(n):
        cons = [{"type": "ineq", "fun": (lambda m, i=i: m[i + 1] - m[i])} for i in range(k)]
        cons += [{"type": "ineq", "fun": (lambda m, i=i: m[i] - m[i + 1])} for i in range(k, n - 1)]
        r = so.minimize(lambda m: ((m - y) ** 2).sum(), np.full(n, y.mean()), jac=lambda m: 2 * (m - y),
                        constraints=cons, method="SLSQP", options={"ftol": 1e-12, "maxiter": 500})
        best = min(best, r.fun)
    return best


def test_unimodal_fit_matches_bruteforce_optimizer():
    rng = np.random.default_rng(3)
    for _ in range(25):
        y = rng.normal(size=int(rng.integers(3, 8))).cumsum()
        m, k = O.unimodal_fit(y)
        mode = int(np.argmax(m))
        assert np.all(np.diff(m[:mode + 1]) >= -1e-12) and np.all(np.diff(m[mode:]) <= 1e-12)
        assert ((m - y) ** 2).sum() == pytest.approx(_brute_unimodal_sse(y), abs=1e-6)
    m, k = O.unimodal_fit(np.array([0, 1, 2, 3.0]))
    assert np.array_equal(m, [0, 1, 2, 3]) and np.array_equal(O.unimodal_fit(np.array([3, 2, 1.0]))[0], [3, 2, 1])
    assert O.unimodal_fit(np.array([1, 0, 1.0]))[1] == 0                 # tie between splits: the earliest


def test_batch_fits_equal_scalar_reference():
    rng = np.random.default_rng(4)
    for Y in (synthetic_profiles(rng, 300, 13), synthetic_profiles(rng, 100, 11),
              rng.integers(0, 3, size=(1500, 9)).astype(float)):                    # integers: many exact ties
        U, k = O.unimodal_fit_batch(Y)
        I = O.isotonic_fit_batch(Y)
        for i in range(len(Y)):
            mu, ku = O.unimodal_fit(Y[i])
            assert ku == k[i] and np.allclose(U[i], mu, atol=1e-9)
            assert np.allclose(I[i], O.pava(Y[i]), atol=1e-9)


# ------------------------------------------------------------------------------------------------- rise geometry
def test_crossing_times_analytic():
    t = np.arange(4.0, 15.0)
    t10, t50, t90 = O.crossing_times(t, (t - 4.0) / 10.0)                 # linear ramp over 10 weeks
    assert (t10, t50, t90) == pytest.approx((5.0, 9.0, 13.0))
    for k, (a, b) in {1: (7.0, 8.0), 3: (13.0, 16.0)}.items():            # step between stages k weeks apart
        tt = np.array([4.0, 5.0, a, b, 19.0]) if a > 5 else np.array([4.0, a, b, 19.0])
        m = (tt >= b).astype(float) * 2.5
        t10, t50, t90 = O.crossing_times(tt, m)
        assert t90 - t10 == pytest.approx(0.8 * k) and t50 == pytest.approx(a + 0.5 * k)
    with pytest.raises(ValueError):
        O.crossing_times(t, np.ones_like(t))


def test_crossing_times_match_dense_grid_bruteforce():
    rng = np.random.default_rng(5)
    for _ in range(60):
        n = int(rng.integers(3, 14))
        t = np.sort(rng.choice(np.arange(4, 40), n, replace=False)).astype(float)
        m = np.sort(rng.normal(size=n))
        if rng.random() < 0.5:
            m[rng.integers(1, n)] = m[0]                                  # plateaus
            m = np.sort(m)
        if m[-1] - m[0] <= 0:
            continue
        grid = np.linspace(t[0], t[-1], 400001)
        v = np.interp(grid, t, m)
        lo, amp = m[0], m[-1] - m[0]
        t10 = grid[np.flatnonzero(v <= lo + 0.1 * amp)[-1]]
        t50 = grid[np.argmax(v >= lo + 0.5 * amp)]
        t90 = grid[np.argmax(v >= lo + 0.9 * amp)]
        assert O.crossing_times(t, m) == pytest.approx((t10, t50, t90), abs=2e-4)


def test_exponential_approach_gives_tau_ln9():
    """The bridge to M4: 1 - exp(-(t - t0)/tau) has a 10-90% rise time of tau ln 9 (analytic)."""
    for tau in (1.0, 8.0, 16.0):
        t = np.linspace(8.0, 8.0 + 40 * tau, 200001)
        m = 1 - np.exp(-(t - 8.0) / tau)
        t10, t50, t90 = O.crossing_times(t, m / m[-1] * 1.0)
        assert t90 - t10 == pytest.approx(tau * np.log(9.0), rel=1e-3)
        assert t50 - 8.0 == pytest.approx(tau * np.log(2.0), rel=1e-3)


# ------------------------------------------------------------------------------------------------- categories
def _lg(tpm):
    return np.log2(1 + np.asarray(tpm, float))


def test_profile_categories_on_synthetic_profiles():
    """SYNTHETIC profiles with a known answer."""
    step = np.r_[np.zeros(4), np.full(9, 15.0)]                            # 0 -> 15 TPM between 7 and 8 wpc
    r = O.profile_metrics(_lg(step), T13, step.max())
    assert r["category"] == "onset" and r["steepness"] == pytest.approx(1.0) and r["t50"] == pytest.approx(7.5)
    assert r["amp_up"] == pytest.approx(4.0) and r["r2"] == pytest.approx(1.0)
    late = np.r_[np.zeros(10), np.full(3, 15.0)]                            # step between 13 and 16 wpc
    r = O.profile_metrics(_lg(late), T13, late.max())
    assert r["steepness"] == pytest.approx(1 / 3) and r["t50"] == pytest.approx(14.5)
    ramp = 2.0 ** np.linspace(0, 6, 13) - 1                                # log2(1 + TPM) linear in stage index
    r = O.profile_metrics(_lg(ramp), np.arange(13.0), ramp.max())
    assert r["category"] == "onset" and r["steepness"] == pytest.approx(1 / 12)
    flat = np.full(13, 20.0)
    assert O.profile_metrics(_lg(flat), T13, 20.0)["category"] == "flat"
    assert O.profile_metrics(_lg(flat), T13, 20.0)["steepness"] == 0.0
    dec = step[::-1]
    r = O.profile_metrics(_lg(dec), T13, dec.max())
    assert r["category"] == "decreasing" and r["steepness"] == 0.0 and np.isnan(r["t50"])
    bump = np.r_[np.zeros(3), np.full(2, 15.0), np.zeros(8)]               # rise, then fall back (monotone rise 0.8)
    r = O.profile_metrics(_lg(bump), T13, bump.max())
    assert r["category"] == "transient" and r["steepness"] == 0.0 and r["amp_up"] == pytest.approx(0.8)
    wide = np.r_[np.zeros(3), np.full(3, 15.0), np.zeros(7)]               # monotone rise 1.2 with a poor fit
    assert O.profile_metrics(_lg(wide), T13, wide.max())["category"] == "unresolved"
    ru = O.profile_metrics(_lg(bump), T13, bump.max(), model="unimodal")   # sensitivity model: counts as onset
    assert ru["category"] == "onset" and ru["steepness"] == pytest.approx(1.0) and ru["t50"] == pytest.approx(6.5)
    low = step / 20.0                                                      # maximum 0.75 TPM
    assert O.profile_metrics(_lg(low), T13, low.max())["category"] == "not_expressed"
    spike = np.zeros(13)
    spike[6] = 50.0                                                        # one stage only: removed by smoothing
    assert O.profile_metrics(_lg(spike), T13, 50.0)["category"] == "flat"
    assert O.profile_metrics(_lg(spike), T13, 50.0, smooth=False)["category"] == "transient"
    saw = np.array([1, 1, 30, 30, 1, 1, 30, 30, 1, 1, 40, 40, 40.0])       # rise that a monotone fit describes badly
    r = O.profile_metrics(_lg(saw), T13, saw.max())
    assert r["category"] == "unresolved" and np.isnan(r["steepness"]) and r["amp_up"] >= 1 and r["r2"] < 0.5


def test_thresholds_at_boundaries():
    one = np.r_[np.zeros(6), np.ones(7)]                                   # rise of exactly 1 log2 unit of 1 + TPM
    assert O.profile_metrics(_lg(one), T13, 1.0)["category"] == "onset"
    below = np.r_[np.zeros(6), np.full(7, 0.99)]
    assert O.profile_metrics(_lg(below), T13, 0.99)["category"] == "not_expressed"
    x = np.r_[np.full(6, 5.0), np.full(7, 5.0 + 0.999)]                    # log-scale rise just below the threshold
    assert O.profile_metrics(x, T13, 40.0)["category"] == "flat"
    assert O.profile_metrics(x, T13, 40.0, amp_min=0.5)["category"] == "onset"
    assert (O.TPM_EXPRESSED, O.AMP_MIN, O.R2_MIN, O.LEVELS, O.BIRTH_WPC) == (1.0, 1.0, 0.5, (0.1, 0.5, 0.9), 38.0)


def test_steepness_invariances():
    rng = np.random.default_rng(6)
    for _ in range(30):
        x = np.sort(rng.normal(size=13)) * 3 + rng.normal(scale=0.05, size=13)
        r = O.profile_metrics(x, T13, 50.0)
        if r["category"] != "onset":
            continue
        a = O.profile_metrics(x + 7.0, T13, 50.0)                          # additive shift of the level
        b = O.profile_metrics(x * 2.0, T13, 50.0)                          # larger dynamic range, same shape
        c = O.profile_metrics(x, T13 * 7.0, 50.0)                          # time in days instead of weeks
        d = O.profile_metrics(x, T13 + 100.0, 50.0)                        # time origin
        assert a["steepness"] == pytest.approx(r["steepness"]) and b["steepness"] == pytest.approx(r["steepness"])
        assert c["steepness"] == pytest.approx(r["steepness"] / 7.0) and d["steepness"] == pytest.approx(r["steepness"])
        assert d["t50"] == pytest.approx(r["t50"] + 100.0)
        assert 0 < r["steepness"] <= 1.0 + 1e-12 and r["t10"] < r["t50"] < r["t90"]


def test_linear_scale_table_on_synthetic_profiles():
    """SYNTHETIC: on the linear scale a step is still a step; the amplitude rule stays twofold in 1 + TPM."""
    tpm = np.vstack([np.r_[np.zeros(4), np.full(9, 15.0)], np.full(13, 20.0), np.r_[np.full(6, 10.0), np.full(7, 16.0)],
                     np.r_[np.full(6, 10.0), np.full(7, 21.0)]])
    tab = O.linear_table(tpm, T13)
    assert list(tab["category"]) == ["onset", "flat", "flat", "onset"]
    assert tab["steepness"].iloc[0] == pytest.approx(1.0) and tab["amp_up"].iloc[3] == pytest.approx(1.0)


# ------------------------------------------------------------------------------------------------- gene summary
def test_gene_summary_rules_on_synthetic_table():
    """SYNTHETIC per-organ table covering every branch of the gene-level rule."""
    def row(g, o, cat, s=0.0, amp=0.0, t50=np.nan):
        return {"ensembl_gene_id": g, "organ": o, "category": cat, "steepness": s, "t50": t50, "rise_time": 0.8 / s
                if s else np.nan, "amp_up": amp}
    per = pd.DataFrame([
        row("g1", "heart", "onset", 0.5, 2.0, 9.0), row("g1", "liver", "onset", 0.9, 3.0, 6.0),
        row("g1", "ovary", "unresolved", np.nan, 5.0),
        row("g2", "kidney", "onset", 0.2, 2.0, 8.0), row("g2", "heart", "onset", 0.4, 2.0, 7.0),      # tie: heart
        row("g3", "heart", "unresolved", np.nan, 2.0), row("g3", "liver", "transient"),
        row("g4", "heart", "not_expressed"), row("g4", "liver", "not_expressed"),
        row("g5", "heart", "transient"), row("g5", "liver", "decreasing"), row("g5", "ovary", "not_expressed"),
        row("g6", "heart", "decreasing"), row("g6", "liver", "flat"),
        row("g7", "heart", "flat"), row("g7", "liver", "not_expressed")])
    g = O.gene_summary(per.sample(frac=1, random_state=0)).set_index("ensembl_gene_id")
    assert list(g["category"]) == ["onset", "onset", "unresolved", "not_expressed", "transient", "decreasing", "flat"]
    assert g.loc["g1", "onset_organ"] == "liver" and g.loc["g1", "steepness"] == 0.9 and g.loc["g1", "t50"] == 6.0
    assert g.loc["g1", "steepness_max"] == 0.9 and g.loc["g1", "steepness_median"] == pytest.approx(0.7)
    assert g.loc["g1", "n_organs_onset"] == 2 and g.loc["g1", "n_organs"] == 3
    assert g.loc["g2", "onset_organ"] == "heart" and g.loc["g2", "steepness"] == 0.4
    assert np.isnan(g.loc["g3", "steepness"])
    assert (g.loc[["g4", "g5", "g6", "g7"], "steepness"] == 0).all()
    assert g.loc["g7", "n_organs_expressed"] == 1 and g.loc["g4", "n_organs_expressed"] == 0


# ------------------------------------------------------------------------------------------------- time axis
def test_age_parsing():
    assert O.age_to_weeks("10 week") == 10 and O.age_to_weeks("14 day") == 2
    assert O.age_to_weeks("1 year") == pytest.approx(365.25 / 7) and O.age_to_weeks("6 month") == pytest.approx(365.25 / 14)
    assert O.stage_week("16 week post conception") == 16 and np.isnan(O.stage_week("neonate"))
    with pytest.raises(ValueError):
        O.age_to_weeks("unknown")


def test_group_ages_real_invariants(ages):
    assert len(ages) == 119 and ages["group"].is_unique and set(ages["group"]) == set(ME.evodevo_groups()["group"])
    pre = ages[ages["prenatal"]]
    assert sorted(pre["wpc"].unique()) == [4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 16, 18, 19]
    assert pre.groupby("organ").size().to_dict() == {"forebrain": 12, "heart": 13, "hindbrain": 11, "kidney": 13,
                                                     "liver": 13, "ovary": 12, "testis": 13}
    assert (ages.loc[~ages["prenatal"], "wpc"] >= O.BIRTH_WPC).all() and (ages["n_assays"] >= 1).all()
    with gzip.open(O.CONFIG, "rt") as fh:
        assert ages["n_assays"].sum() == fh.read().count("<assay>")
    for _, d in ages.groupby("organ"):
        assert d["wpc"].is_monotonic_increasing and d["wpc"].is_unique
    # stage order of the M8 tidy table agrees with the numeric axis inside the prenatal and the postnatal part
    order = {s: i for i, s in enumerate(DW.STAGE_ORDER)}
    for _, d in ages.groupby("organ"):
        assert d["stage"].map(order).is_monotonic_increasing


# =====================================================================================================================
# Runner outputs
# =====================================================================================================================
from amc_sc import firthx as FX          # noqa: E402
from amc_sc import m16 as M16            # noqa: E402

ORGANS = ["forebrain", "heart", "hindbrain", "kidney", "liver", "ovary", "testis"]
DESIGN_SHA256 = "4415889a0cdb97feb09f7c1a6b5f9a7540b09167d63ccb1c5e063cd34844625a"     # artifact version 9ae6231c
DESIGN_BYTES = 14953


@pytest.fixture(scope="module")
def primary():
    return json.loads((OUT / "m16_primary_test.json").read_text())


@pytest.fixture(scope="module")
def per_gene():
    return pd.read_csv(OUT / "onset_steepness_per_gene.csv", keep_default_na=True)


@pytest.fixture(scope="module")
def per_organ():
    return pd.read_csv(OUT / "onset_steepness_per_organ.csv")


@pytest.fixture(scope="module")
def tests_tab():
    return pd.read_csv(OUT / "steepness_tests.csv")


def _primary_design(genes, per_gene):
    a = genes.merge(per_gene[["hgnc_id", "steepness"]], on="hgnc_id", how="left", validate="one_to_one")
    d = M0.design(a.dropna(subset=["steepness"]))
    y = (d["partition"] == INT).to_numpy(float)
    X = d[["const"] + M0.COVARS].assign(x=M16.zscore(d["steepness"]))
    return d, X, y


def test_design_is_logged_before_execution_and_referenced(primary):
    log = (REPO_ROOT / "CHANGELOG_m16.md").read_text()
    assert M16.DESIGN_UTC in log and primary["design_logged_utc"] == M16.DESIGN_UTC
    assert log.index("## 0. Design") < log.index("### 0.7 PRIMARY TEST") < log.index("## 1. Execution log")
    assert "before the outcome was joined" in log and "Deviations" in log
    # section 0 is the pre-registered artifact, byte for byte
    assert hashlib.sha256(log.encode()[:DESIGN_BYTES]).hexdigest() == DESIGN_SHA256
    assert (M16.MIN_N, M16.MIN_GROUP, M16.MIN_POS) == (100, 30, 50)
    assert (M16.SUB_MIN_N, M16.SUB_MIN_GROUP, M16.SUB_MIN_POS) == (40, 10, 10)
    assert M16.GRID_AMP == (0.5, 1.0, 2.0) and M16.GRID_R2 == (0.25, 0.5, 0.75)


def test_primary_json_schema_and_decision_rule(primary):
    keys = {"step", "question", "primary_test", "design_logged_utc", "n_total", "n_by_group", "effect_name", "effect",
            "ci95", "p_value", "outcome", "reason_if_not_assessable", "covariate_adjusted", "caveats"}
    assert keys <= set(primary) and primary["step"] == "M16" and primary["covariate_adjusted"] is True
    assert primary["outcome"] in {"supported", "not supported", "not assessable"}
    assert primary["n_total"] == sum(primary["n_by_group"].values())
    assert set(primary["n_by_group"]) == {INT, AMC}
    assert (primary["n_amc_genes"] - primary["n_excluded_unresolved"] - primary["n_excluded_incomplete_covariates"]
            == primary["n_total"])
    text = " ".join(primary["caveats"])
    assert "proxy" in text and "cell-type composition" in text and "not annotated" in text
    assert primary["sidedness"] == "two-sided" and primary["p_value_is_raw_uncorrected"] is True
    if primary["outcome"] == "not assessable":
        assert primary["p_value"] is None and primary["reason_if_not_assessable"]
    else:                                    # the rule, not the outcome
        lo, hi = primary["ci95"]
        assert 0 <= primary["p_value"] <= 1 and 0 < lo <= primary["effect"] <= hi
        assert primary["n_total"] >= M16.MIN_N and min(primary["n_by_group"].values()) >= M16.MIN_GROUP
        assert primary["n_genes_with_positive_steepness"] >= M16.MIN_POS
        supported = primary["p_value"] < 0.05 and primary["effect"] > 1
        assert primary["outcome"] == ("supported" if supported else "not supported")
        assert primary["reason_if_not_assessable"] == ""


def test_primary_equals_independent_m0_firth_and_profile_interval(primary, genes, per_gene, tests_tab):
    if primary["outcome"] == "not assessable":
        row = tests_tab[tests_tab["p_label"] == "primary, raw"].iloc[0]
        assert row["status"] == "not assessable"
        return
    d, X, y = _primary_design(genes, per_gene)
    assert len(d) == primary["n_total"] and int(y.sum()) == primary["n_by_group"][INT]
    r = S.firth_logistic(X, y, test=["x"]).set_index("term").loc["x"]            # the M0 implementation
    assert np.exp(r["beta"]) == pytest.approx(primary["effect"], rel=1e-7)
    assert r["p_plrt"] == pytest.approx(primary["p_value"], rel=1e-6)
    assert r["se"] == pytest.approx(primary["se_wald"], rel=1e-6)
    # brute-force check of the profile interval: the penalized likelihood drops by chi2(0.95, 1) / 2 at both ends
    Xm, j = X.to_numpy(float), list(X.columns).index("x")
    full = FX.firth_fit(Xm, y)
    for b in np.log(primary["ci95"]):
        drop = 2 * (full["pll"] - FX.firth_fit(Xm, y, fixed={j: float(b)})["pll"])
        assert drop == pytest.approx(st.chi2.ppf(0.95, 1), abs=1e-6)
    row = tests_tab[tests_tab["p_label"] == "primary, raw"]
    assert len(row) == 1 and row["odds_ratio"].iloc[0] == pytest.approx(primary["effect"], rel=1e-9)
    naive = S.firth_logistic(X[["const", "x"]], y, test=["x"]).set_index("term").loc["x"]
    assert np.exp(naive["beta"]) == pytest.approx(primary["unadjusted"]["effect"], rel=1e-7)


def test_covariates_are_the_m0_design(genes, per_gene):
    d, X, y = _primary_design(genes, per_gene)
    for c in M0.COVARS:
        assert abs(X[c].mean()) < 1e-9 and X[c].std(ddof=0) == pytest.approx(1.0)
    raw = np.log10(1 + d["pubmed_count"].astype(float))
    assert np.allclose(X["z_log_pubmed"], (raw - raw.mean()) / raw.std(ddof=0))
    assert M0.COVARS == ["z_log_cds", "z_log_pubmed", "z_tau", "z_loeuf"]


def test_per_gene_table_invariants(per_gene, genes, primary):
    assert len(per_gene) == 441 and per_gene["hgnc_id"].is_unique and set(per_gene["hgnc_id"]) == set(genes["hgnc_id"])
    m = per_gene.merge(genes[["hgnc_id", "partition", "ensembl_gene_id"]], on="hgnc_id", suffixes=("", "_src"))
    assert (m["partition"] == m["partition_src"]).all() and (m["ensembl_gene_id"] == m["ensembl_gene_id_src"]).all()
    assert set(per_gene["category"]) <= set(O.CATEGORIES) and (per_gene["status"] == "assessed").all()
    on = per_gene["category"] == "onset"
    assert per_gene.loc[on, "steepness"].between(0, 1.0 + 1e-9, inclusive="right").all()
    assert per_gene.loc[on, "onset_organ"].isin(ORGANS).all() and per_gene.loc[on, "t50"].between(4, 19).all()
    assert per_gene.loc[on, "amp_up"].ge(O.AMP_MIN - 1e-9).all()
    assert (per_gene.loc[per_gene["category"].isin(O.ZERO_CATEGORIES), "steepness"] == 0).all()
    assert per_gene.loc[per_gene["category"] == "unresolved", "steepness"].isna().all()
    assert per_gene.loc[~on, "onset_organ"].isna().all()
    assert int(per_gene["in_primary_test"].sum()) == primary["n_total"]
    assert (per_gene["in_primary_test"] == (per_gene["complete_covariates"] & per_gene["steepness"].notna())).all()
    ok = per_gene["steepness"].notna()
    assert per_gene.loc[ok, "genome_percentile"].between(0, 1, inclusive="right").all()
    assert per_gene.loc[on, "steepness_max"].ge(per_gene.loc[on, "steepness"] - 1e-12).all()


def test_gene_level_is_the_summary_of_the_organ_table(per_gene, per_organ):
    assert len(per_organ) == 441 * 7 and set(per_organ["organ"]) == set(ORGANS)
    g = O.gene_summary(per_organ).set_index("ensembl_gene_id").loc[per_gene["ensembl_gene_id"]]
    assert (g["category"].to_numpy() == per_gene["category"].to_numpy()).all()
    assert (g["onset_organ"].to_numpy() == per_gene["onset_organ"].fillna("").to_numpy()).all()
    for c in ("steepness", "t50", "steepness_max", "steepness_median"):
        assert np.allclose(g[c].to_numpy(float), per_gene[c].to_numpy(float), equal_nan=True, atol=1e-9)


def test_organ_table_recomputes_with_scalar_reference(per_organ, ts, ages, genes):
    """Brute force: scalar PAVA / unimodal fits, profile by profile, for every 9th AMC gene."""
    ids = sorted(genes["ensembl_gene_id"])[::9]
    pre = ages[ages["prenatal"]]
    sub = ts[ts["ensembl_gene_id"].isin(ids)].set_index(["ensembl_gene_id", "group"])["median_tpm"]
    tab = per_organ.set_index(["ensembl_gene_id", "organ"])
    n = 0
    for organ, go in pre.groupby("organ"):
        go = go.sort_values("wpc")
        for gid in ids:
            tpm = sub.loc[[(gid, g) for g in go["group"]]].to_numpy(float)
            r = O.profile_metrics(np.log2(1 + tpm), go["wpc"].to_numpy(float), tpm.max())
            row = tab.loc[(gid, organ)]
            assert r["category"] == row["category"] and row["n_stages"] == len(go)
            for c in ("steepness", "t50", "rise_time", "amp_up", "r2", "max_tpm"):
                assert np.isclose(r[c], row[c], equal_nan=True, atol=1e-8), (gid, organ, c)
            n += 1
    assert n == len(ids) * 7 and len(ids) >= 49


def test_time_series_agrees_with_raw_m5_extract(ts, genes):
    """The tidy table used here equals the raw Expression Atlas rows cached by M5 (hub genes, all 119 groups)."""
    with gzip.open(EXTERNAL / DW.EVODEVO_HEADER, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
    raw = pd.read_csv(EXTERNAL / DW.EVODEVO_AMC, sep="\t", header=None, dtype=str, names=header)
    hub = genes[genes["approved_symbol"].isin(M16.HUB_SYMBOLS)]
    assert len(hub) == 6
    tidy = ts.set_index(["ensembl_gene_id", "group"])["median_tpm"]
    for gid in hub["ensembl_gene_id"]:
        row = raw[raw["GeneID"] == gid].iloc[0]
        for g in [c for c in header if c.startswith("g")]:
            v = ME._median_value(row[g])
            assert tidy.loc[(gid, g)] == (0.0 if np.isnan(v) else v)


def test_reusable_parquets(per_organ, per_gene, ts):
    po = pd.read_parquet(PROCESSED / "m16_onset_steepness.parquet")
    pg = pd.read_parquet(PROCESSED / "m16_onset_gene_level.parquet")
    n_genes = ts["ensembl_gene_id"].nunique()
    assert len(po) == n_genes * 7 and len(pg) == n_genes and pg["ensembl_gene_id"].is_unique
    assert {"ensembl_gene_id", "hgnc_id", "organ", "n_stages", "category", "steepness", "t10", "t50", "t90",
            "rise_time", "amp_up", "r2", "max_tpm"} <= set(po.columns)
    assert {"ensembl_gene_id", "hgnc_id", "category", "onset_organ", "steepness", "t50"} <= set(pg.columns)
    assert set(po["category"]) <= set(O.CATEGORIES) and po["hgnc_id"].notna().all()
    a = pg.set_index("ensembl_gene_id").loc[per_gene["ensembl_gene_id"]]
    assert (a["hgnc_id"].to_numpy() == per_gene["hgnc_id"].to_numpy()).all()
    assert np.allclose(a["steepness"].to_numpy(float), per_gene["steepness"].to_numpy(float), equal_nan=True, atol=1e-9)


def test_tests_table_schema_and_labels(tests_tab):
    cols = {"analysis", "role", "model", "covariate_adjusted", "covariates", "term", "n", "n_intersection",
            "n_amc_only", "n_predictor_positive", "odds_ratio", "ci95_low", "ci95_high", "lr", "df", "p_plrt",
            "status", "reason", "p_label"}
    assert cols <= set(tests_tab.columns)
    assert set(tests_tab["role"]) <= {"primary", "secondary", "sensitivity", "post hoc"}
    assert (tests_tab["p_label"] == "primary, raw").sum() == 1
    other = tests_tab[tests_tab["p_label"] != "primary, raw"]
    assert other["p_label"].str.contains("uncorrected").all()
    assert set(tests_tab["model"]) == {"naive", "adjusted"} and (tests_tab["n"] == tests_tab["n_intersection"]
                                                                  + tests_tab["n_amc_only"]).all()
    ok = tests_tab[tests_tab["status"] == "assessed"]
    single = ok[ok["df"] == 1]
    assert (single["ci95_low"] <= single["odds_ratio"]).all() and (single["odds_ratio"] <= single["ci95_high"]).all()
    assert ok["p_plrt"].between(0, 1).all()
    na = tests_tab[tests_tab["status"] == "not assessable"]
    assert na["p_plrt"].isna().all() and na["reason"].str.len().gt(0).all()
    adj = tests_tab[tests_tab["model"] == "adjusted"]
    assert adj["covariates"].str.startswith("; ".join(M0.COVARS)).all()
    for label in ("3 timing", "4 two-part", "5 restricted", "7a", "7b", "7c", "7d", "7e", "7f", "7g", "7h", "7i",
                  "7j", "7l", "7m"):
        assert tests_tab["analysis"].str.startswith(label).any(), label
    blob = (OUT / "steepness_tests.csv").read_text().lower()
    assert "chondro" not in blob and "osteo" not in blob                       # stopping rule R2


def test_stopping_rule_scores_are_never_read():
    import inspect
    src = inspect.getsource(M16) + inspect.getsource(O)
    assert "limb_z_chondrocyte" not in src and "limb_z_osteoblast" not in src
    assert 'usecols=["hgnc_id", "limb_z_skeletal_myocyte", "limb_z_tenocyte_fibroblast"]' in src


def test_fit_models_on_synthetic_predictor(genes):
    """SYNTHETIC predictor (random numbers attached to the real covariates): mechanics of fit_models only."""
    rng = np.random.default_rng(M16.SEED)
    a = genes.copy()
    a["x"] = rng.gamma(2.0, 1.0, len(a))
    a.loc[a.index[:25], "x"] = np.nan
    rows = M16.fit_models(a, {"x": "SYNTHETIC"}, analysis="SYNTHETIC", role="secondary")
    assert [r["model"] for r in rows] == ["naive", "adjusted"] and all(r["status"] == "assessed" for r in rows)
    assert rows[0]["n_removed_missing_predictor"] == 25
    d = M0.design(a.dropna(subset=["x"]))
    assert rows[1]["n"] == len(d) and rows[1]["n_removed_incomplete_covariates"] == len(a) - 25 - len(d)
    y = (d["partition"] == INT).to_numpy(float)
    ref = S.firth_logistic(d[["const"] + M0.COVARS].assign(x=M16.zscore(d["x"])), y, test=["x"]).set_index("term")
    assert rows[1]["beta"] == pytest.approx(ref.loc["x", "beta"], abs=1e-7)
    assert rows[1]["p_plrt"] == pytest.approx(ref.loc["x", "p_plrt"], rel=1e-6)
    # odds ratio per SD and p do not depend on the unit or origin of the predictor
    b = a.assign(x=a["x"] * 7.0 + 3.0)
    rows_b = M16.fit_models(b, {"x": "SYNTHETIC"}, analysis="SYNTHETIC", role="secondary")
    assert rows_b[1]["odds_ratio"] == pytest.approx(rows[1]["odds_ratio"], rel=1e-8)
    assert rows_b[1]["sd_raw"] == pytest.approx(7.0 * rows[1]["sd_raw"])
    # not-assessable branches
    for kw, word in ((dict(min_n=10 ** 6), "genes"), (dict(min_group=10 ** 6), "outcome group"),
                     (dict(min_pos=10 ** 6), "positive predictor")):
        r = M16.fit_models(a, {"x": "SYNTHETIC"}, analysis="SYNTHETIC", role="secondary", **kw)
        assert all(z["status"] == "not assessable" and word in z["reason"] and np.isnan(z["odds_ratio"]) for z in r)
    r = M16.fit_models(a.assign(x=1.0), {"x": "SYNTHETIC"}, analysis="SYNTHETIC", role="secondary")
    assert all(z["status"] == "not assessable" and "constant" in z["reason"] for z in r)
    # joint test: one row per term plus the joint row, with 2 df
    a["x2"] = rng.normal(size=len(a))
    rj = M16.fit_models(a, {"x": "A", "x2": "B"}, analysis="SYNTHETIC", role="secondary", joint=True)
    adj = [z for z in rj if z["model"] == "adjusted"]
    assert len(adj) == 3 and adj[2]["df"] == 2 and adj[2]["term"].startswith("joint test")


def test_transforms_analytic():
    z = M16.zscore([1.0, 2.0, 3.0])
    assert np.allclose(z, [-np.sqrt(1.5), 0, np.sqrt(1.5)]) and np.array_equal(M16.zscore([2.0, 2.0]), [0, 0])
    ns = M16.normal_scores([10.0, 30.0, 20.0, 30.0])
    assert np.allclose(ns, st.norm.ppf((np.array([1, 3.5, 2, 3.5]) - 0.5) / 4))


def test_organ_tests_table(per_organ):
    o = pd.read_csv(OUT / "organ_tests.csv")
    assert len(o) == 14 and set(o["organ"]) == set(ORGANS) and set(o["model"]) == {"naive", "adjusted"}
    assert o.loc[o["pre_named_muscle_proxy"], "organ"].unique().tolist() == ["heart"]
    cnt = per_organ.groupby("organ")["category"].value_counts().unstack(fill_value=0)
    for _, r in o.iterrows():
        assert sum(int(r[c]) for c in O.CATEGORIES) == 441
        for c in O.CATEGORIES:
            assert int(r[c]) == int(cnt.loc[r["organ"]].get(c, 0))
        if r["status"] == "not assessable":
            assert np.isnan(r["odds_ratio"]) and isinstance(r["reason"], str) and r["reason"]
        else:
            assert r["ci95_low"] <= r["odds_ratio"] <= r["ci95_high"] and r["n_predictor_positive"] >= M16.MIN_POS
    assert (o["p_label"] == "secondary, uncorrected").all()


def test_sensitivity_grid_contains_the_primary_setting(primary):
    g = pd.read_csv(OUT / "sensitivity_grid.csv")
    assert len(g) == 18 and sorted(g["amp_min_log2"].unique()) == [0.5, 1.0, 2.0]
    assert sorted(g["r2_min"].unique()) == [0.25, 0.5, 0.75] and g["is_primary_setting"].sum() == 2
    row = g[g["is_primary_setting"] & (g["model"] == "adjusted")].iloc[0]
    assert row["n"] == primary["n_total"]
    if primary["outcome"] != "not assessable":
        assert row["odds_ratio"] == pytest.approx(primary["effect"], rel=1e-9)
        assert row["p_plrt"] == pytest.approx(primary["p_value"], rel=1e-9)
    # a stricter R^2 filter can only move genes from 'onset' to 'unresolved'
    for amp, d in g[g["model"] == "adjusted"].groupby("amp_min_log2"):
        d = d.sort_values("r2_min")
        assert d["n_onset_all_amc"].is_monotonic_decreasing and d["n_unresolved_all_amc"].is_monotonic_increasing
        assert (d["n_onset_all_amc"] + d["n_unresolved_all_amc"]).nunique() == 1


def test_category_counts_and_chi_square(per_gene):
    cc = pd.read_csv(OUT / "category_counts.csv").set_index("category")
    assert list(cc.index) == O.CATEGORIES and int(cc["all_amc"].sum()) == 441
    ct = pd.crosstab(per_gene["category"], per_gene["partition"])
    for c in O.CATEGORIES:
        assert int(cc.loc[c, INT]) == int(ct.get(INT, {}).get(c, 0)) and int(cc.loc[c, AMC]) == int(ct.get(AMC, {}).get(c, 0))
    s = json.loads((OUT / "run_summary.json").read_text())
    chi = s["category_by_outcome_chi2"]
    m = cc[[INT, AMC]].copy()
    for c in chi["merged_into_flat"]:
        m.loc["flat"] += m.loc[c]
    m = m.drop(index=chi["merged_into_flat"])
    m = m[m.sum(axis=1) > 0]
    assert (m.sum(axis=1) >= 5).all() or list(m.index) == ["flat"]
    stat, p, dof, _ = st.chi2_contingency(m.to_numpy())
    assert chi["chi2"] == pytest.approx(stat) and chi["p"] == pytest.approx(p) and chi["df"] == dof
    gw = pd.read_csv(OUT / "genome_wide_categories.csv")
    assert gw["share_all_genes"].sum() == pytest.approx(1) and gw["share_amc_genes"].sum() == pytest.approx(1)
    assert int(gw["n_all_genes"].sum()) == len(pd.read_parquet(PROCESSED / "m16_onset_gene_level.parquet"))


def test_hub_table(per_gene, genes):
    h = pd.read_csv(OUT / "hub_genes.csv")
    assert list(dict.fromkeys(h["approved_symbol"])) == M16.HUB_SYMBOLS and len(h) == 6 * 8
    ids = genes.set_index("approved_symbol")["hgnc_id"]
    for s, d in h.groupby("approved_symbol"):
        assert (d["hgnc_id"] == ids[s]).all()                                  # joined by ID after the symbol lookup
        assert (d["level"] == "gene").sum() == 1 and sorted(d.loc[d["level"] == "organ", "organ"]) == ORGANS
        g = d[d["level"] == "gene"].iloc[0]
        ref = per_gene.set_index("hgnc_id").loc[ids[s]]
        assert g["category"] == ref["category"] and np.isclose(g["steepness"], ref["steepness"], equal_nan=True)


def test_m4_bridge_is_analytic(per_gene):
    b = pd.read_csv(OUT / "m4_bridge.csv")
    assert list(b["m4_tau_kick_weeks"]) == [1.0, 8.0, 16.0]
    assert np.allclose(b["equivalent_steepness_per_week"], 0.8 / (b["m4_tau_kick_weeks"] * np.log(9)))
    assert np.allclose(b["rise_time_10_90_weeks"], b["m4_tau_kick_weeks"] * np.log(9))
    on = per_gene[per_gene["category"] == "onset"]
    for _, r in b.iterrows():
        assert r["n_onset_genes_at_or_above"] == int((on["steepness"] >= r["equivalent_steepness_per_week"]).sum())


def test_coverage_table_and_summary(ages, primary):
    c = pd.read_csv(OUT / "coverage.csv")
    assert len(c) == 119 and (c["used_in_primary"] == c["prenatal"]).all() and set(c["organ"]) == set(ORGANS)
    assert not ({"skeletal muscle", "muscle", "bone", "cartilage"} & set(c["organ"]))
    s = json.loads((OUT / "run_summary.json").read_text())
    assert s["design_logged_utc"] == M16.DESIGN_UTC and s["primary_outcome"] == primary["outcome"]
    assert s["coverage"]["amc_genes"] == 441 and s["coverage"]["amc_genes_in_evodevo"] <= 441
    assert sum(s["amc_category_counts"].values()) == 441
    assert s["coverage"]["prenatal_stages_per_organ"] == c[c["prenatal"]].groupby("organ").size().to_dict()
    f = s["fetal_skeletal_muscle_series"]
    assert f["status"] in {"not assessable", "available"} and (f["assessed"] or f["reason"])
    assert s["definition"]["amp_min_log2"] == O.AMP_MIN and s["definition"]["r2_min"] == O.R2_MIN
    assert set(s["go_subsets"]) == set(M16.GO_SUBSETS)


def test_inputs_are_in_manifest_and_no_new_raw_file():
    man = json.loads(F.MANIFEST.read_text())
    for p in (O.SDRF, O.CONFIG, EXTERNAL / DW.EVODEVO_ALL, EXTERNAL / DW.EVODEVO_AMC):
        name = str(p.relative_to(EXTERNAL))
        assert name in man and man[name]["sha256"] == F.sha256_file(p)
    assert json.loads((RAW / "MANIFEST_m16_entries.json").read_text()) == {}     # M16 downloaded nothing


def _hashes():
    files = sorted(OUT.rglob("*")) + sorted(PROCESSED.glob("m16_*"))
    return {str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in files if p.is_file()}


def test_run_is_offline_and_byte_identical(monkeypatch):
    """run() regenerates every M16 output from the cache, without network, byte-identically."""
    import socket

    import requests

    def no_network(*a, **k):
        raise AssertionError("network access attempted during run()")
    for fn in ("get", "post", "request", "head"):
        monkeypatch.setattr(requests, fn, no_network)
    monkeypatch.setattr(requests.Session, "request", no_network)
    monkeypatch.setattr(socket, "create_connection", no_network)
    before = _hashes()
    assert len(before) == 14
    M16.run()
    assert _hashes() == before
