"""M18 gate: bounded nulls (intervals, minimum detectable effects, equivalence tests, inventory provenance) and the
hierarchical evidence model (design matrix, MCMC diagnostics, PSIS leave-one-out, schemas, reproducibility).

Fixtures labelled SYNTHETIC are invented inputs for testing logic only; they are never written to results/.
No test asserts an empirical outcome: nothing depends on the size, sign or significance of any effect, on which nulls
turn out equivalent, or on any posterior probability. The convergence tests assert the quality of the stored MCMC
draws (R-hat, effective sample size, divergences), which the design names as gate criteria.
"""
import hashlib
import itertools
import json
import math

import numpy as np
import pandas as pd
import pytest
from scipy import special
from scipy import stats as st

from amc_sc import PROCESSED, REPO_ROOT, RESULTS, SEED
from amc_sc import bayesdiag as BD
from amc_sc import bounds as B
from amc_sc import evidence as EV
from amc_sc import m0 as M0
from amc_sc import m18 as M18
from amc_sc import nullinv as NI

OUT = RESULTS / "m18"
RESULT_FILES = ["bounded_nulls.csv", "bounded_nulls_summary.csv", "bounded_nulls_targets_and_primaries.csv",
                "coefficient_summary.csv", "feature_table.csv", "gene_posteriors.csv", "inventory_coverage.csv",
                "layer_summary.csv", "loo_comparison.csv", "m18_primary_test.json", "m18_summary.json",
                "model_diagnostics.json", "null_inventory.csv", "posterior_predictive_checks.csv", "prior_predictive.csv"]
PRIMARY_KEYS = ["step", "question", "primary_test", "design_logged_utc", "n_total", "n_by_group", "effect_name",
                "effect", "ci95", "p_value", "outcome", "reason_if_not_assessable", "covariate_adjusted", "caveats"]
NOT_PARAM = ("chain", "draw", "diverging", "energy", "accept_prob", "num_steps")


def _hashes():
    return {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(OUT.iterdir()) if not p.name.startswith(".")}


@pytest.fixture(scope="module")
def inv():
    return pd.read_csv(OUT / "null_inventory.csv")


@pytest.fixture(scope="module")
def bt():
    return pd.read_csv(OUT / "bounded_nulls.csv")


@pytest.fixture(scope="module")
def build():
    return M18.load_build()


@pytest.fixture(scope="module")
def diag():
    return json.loads((OUT / "model_diagnostics.json").read_text())


@pytest.fixture(scope="module")
def post():
    return pd.read_csv(OUT / "gene_posteriors.csv")


@pytest.fixture(scope="module")
def model_arrays(build):
    """Design arrays and linear predictor of the full model, recomputed from the stored draws."""
    d, b = build["design"], build["build"]
    ft = build["features"]
    ft = ft[ft["in_model"]]
    covs, layers, feats = b["covariates"], b["layers"], b["features"]
    li = np.array([layers.index(l) for l in ft["layer"]])
    C, X, y = d[covs].to_numpy(float), d[[f"x_{f}" for f in feats]].to_numpy(float), d["y"].to_numpy(int)
    eta, gamma, beta, tau = M18.linear_predictor(build["draws"]["full"], C, X, covs, layers, feats, li)
    return {"C": C, "X": X, "y": y, "eta": eta, "gamma": gamma, "beta": beta, "tau": tau, "covs": covs, "layers": layers,
            "feats": feats, "li": li}


# ============================================================================================ part 1: bounds
def test_mde_multiplier_analytic_values():
    assert B.mde_multiplier(2) == pytest.approx(st.norm.ppf(0.975) + st.norm.ppf(0.8), abs=1e-12)
    assert B.mde_multiplier(1) == pytest.approx(st.norm.ppf(0.95) + st.norm.ppf(0.8), abs=1e-12)
    assert B.mde_multiplier(2) == pytest.approx(2.8016, abs=1e-4) and B.mde_multiplier(1) == pytest.approx(2.4865, abs=1e-4)
    with pytest.raises(ValueError):
        B.mde_multiplier(3)


def test_mde_has_80_percent_power_by_simulation_free_formula():
    """Power of a two-sided Wald test at the MDE is 0.80 (analytic normal power function)."""
    se = 0.37
    for sided in (1, 2):
        mde = B.mde_multiplier(sided) * se
        crit = st.norm.ppf(1 - 0.05 / sided)
        power = st.norm.sf(crit - mde / se) + (st.norm.cdf(-crit - mde / se) if sided == 2 else 0.0)
        assert power == pytest.approx(0.80, abs=2e-4)


def test_tost_agrees_with_90_percent_interval_inclusion():
    """SYNTHETIC grid: TOST p < 0.05 if and only if the 90% interval lies inside (-margin, margin)."""
    rng = np.random.default_rng(SEED)
    for _ in range(2000):
        est, se, m = rng.normal(0, 0.5), rng.uniform(0.02, 0.6), rng.uniform(0.05, 1.0)
        p = B.tost_p(est, se, m)
        inside = (est - B.Z95 * se > -m) and (est + B.Z95 * se < m)
        assert (p < 0.05) == inside
        assert 0.0 <= p <= 1.0


def test_wald_bounds_intervals_and_classification():
    b = B.wald_bounds(0.1, 0.05, "smd", 2)
    assert b["ci95_lo"] == pytest.approx(0.1 - 1.959963984540054 * 0.05) and b["ci95_hi"] == pytest.approx(0.1 + 1.959963984540054 * 0.05)
    assert b["ci95_lo"] < b["ci90_lo"] < 0.1 < b["ci90_hi"] < b["ci95_hi"]
    assert b["bound_abs"] == pytest.approx(b["ci90_hi"]) and b["upper_bound_95_one_sided"] == pytest.approx(b["ci90_hi"])
    assert b["margin_narrow"] == 0.2 and b["margin_wide"] == 0.5
    assert B.classify(0.01, 0.001) == "equivalent_narrow" and B.classify(0.2, 0.01) == "equivalent_wide_only"
    assert B.classify(0.2, 0.3) == "not_bounded_by_margins" and B.classify(math.nan, math.nan) == "interval_only"
    with pytest.raises(ValueError):
        B.wald_bounds(0.1, 0.0, "smd")
    z = B.wald_bounds(1.0, 1.0, "zscore", 1)
    assert math.isnan(z["tost_p_narrow"]) and math.isnan(z["tost_p_wide"])


def test_margins_are_the_pre_registered_ones():
    assert B.MARGINS["or_binary"] == (math.log(1.5), math.log(2.0))
    assert B.MARGINS["or_per_sd"] == (0.2, 0.5) and B.MARGINS["smd"] == (0.2, 0.5)
    assert B.MARGINS["auroc_diff"] == (0.05, 0.10) and B.MARGINS["omnibus_f2"] == (0.02, 0.15)
    assert B.MARGINS["relative"] == (0.20, 0.50) and B.MARGINS["angstrom"] == (5.0, 10.0)
    assert B.MARGINS["zscore"] == (None, None)


SYNTHETIC_TABLES = [(3, 229, 2, 212), (7, 20, 5, 30), (1, 6, 0, 28), (12, 40, 3, 35), (0, 9, 4, 11), (5, 5, 2, 8)]


@pytest.mark.parametrize("k1,n1,k0,n0", SYNTHETIC_TABLES)
def test_exact_conditional_estimate_and_interval_against_scipy(k1, n1, k0, n0):
    """SYNTHETIC 2x2 tables: conditional MLE and exact interval equal scipy.stats.contingency.odds_ratio."""
    r = st.contingency.odds_ratio([[k1, n1 - k1], [k0, n0 - k0]], kind="conditional")
    m = k1 + k0
    est = B.cond_mle(k1, n1, n0, m)
    if np.isfinite(r.statistic) and r.statistic > 0:
        assert est == pytest.approx(r.statistic, rel=1e-6)
    else:
        assert est == r.statistic
    for level in (0.95, 0.90):
        lo, hi = B.exact_cond_ci(k1, n1, n0, m, level)
        ci = r.confidence_interval(level)
        assert lo == pytest.approx(ci.low, rel=1e-6, abs=1e-12)
        assert (math.isinf(hi) and math.isinf(ci.high)) or hi == pytest.approx(ci.high, rel=1e-6)


@pytest.mark.parametrize("k1,n1,k0,n0", SYNTHETIC_TABLES)
def test_fisher_p_against_scipy(k1, n1, k0, n0):
    tab = [[k1, n1 - k1], [k0, n0 - k0]]
    m = k1 + k0
    for sided, alt in (("two", "two-sided"), ("greater", "greater"), ("less", "less")):
        assert B.fisher_p(k1, n1, n0, m, sided) == pytest.approx(st.fisher_exact(tab, alternative=alt)[1], rel=1e-9, abs=1e-12)


def test_rejection_region_and_power_against_brute_force():
    for n1, n0, m in [(229, 212, 5), (20, 30, 12), (6, 28, 1), (15, 15, 10)]:
        k = B._support(n1, n0, m)
        for sided in ("two", "greater", "less"):
            brute = tuple(B.fisher_p(int(x), n1, n0, m, sided) < 0.05 for x in k)
            assert brute == B.rejection_region(n1, n0, m, sided)
            assert B.exact_power(n1, n0, m, 1.0, sided) <= 0.05 + 1e-12          # size of an exact test
            pm = B._pmf(n1, n0, m, 3.0)
            assert pm.sum() == pytest.approx(1.0, abs=1e-12)
            assert B.exact_power(n1, n0, m, 3.0, sided) == pytest.approx(pm[np.array(brute)].sum(), abs=1e-12)
        pw = [B.exact_power(n1, n0, m, o, "greater") for o in (1.0, 2.0, 4.0, 8.0)]
        assert all(a <= b + 1e-12 for a, b in zip(pw, pw[1:]))                   # monotone in the odds ratio


def test_pmf_matches_scipy_noncentral_hypergeometric():
    for n1, n0, m, o in [(20, 30, 12, 2.5), (229, 212, 5, 0.3), (8, 9, 6, 1.0)]:
        k = B._support(n1, n0, m)
        ref = st.nchypergeom_fisher(n1 + n0, n1, m, o).pmf(k)
        assert np.allclose(B._pmf(n1, n0, m, o), ref, atol=1e-10)


def test_exact_mde_reaches_target_power_or_is_unattainable():
    o = B.exact_mde(40, 40, 30, "two", direction="greater")
    assert o > 1 and B.exact_power(40, 40, 30, o, "two") == pytest.approx(0.80, abs=1e-6)
    assert B.exact_power(40, 40, 30, o * 0.98, "two") < 0.80
    lo = B.exact_mde(40, 40, 30, "two", direction="less")
    assert lo < 1 and B.exact_power(40, 40, 30, lo, "two") == pytest.approx(0.80, abs=1e-6)
    assert math.isnan(B.exact_mde(2, 6, 1, "greater", direction="greater"))      # no rejection region at all


def test_exact_power_agrees_with_the_stored_m13_power_calculation():
    """Cross-implementation check against results/m13/power_min_detectable_or.json (same design, independent code)."""
    j = json.loads((RESULTS / "m13" / "power_min_detectable_or.json").read_text())
    n1, n0, m = j["n_intersection"], j["n_amc_only"], j["m_imprinted_amc"]
    for o, pw in j["power_at_or"].items():
        assert B.exact_power(n1, n0, m, float(o), "two") == pytest.approx(pw, rel=1e-6)
    stored_less = j["min_detectable_or_less"]
    mine = B.exact_mde(n1, n0, m, "two", direction="less")
    assert (stored_less is None and math.isnan(mine)) or mine == pytest.approx(stored_less, rel=1e-4)
    assert (j["min_detectable_or_greater"] is None) == math.isnan(B.exact_mde(n1, n0, m, "two", direction="greater"))


def test_exact_tost_is_a_valid_p_value_and_monotone_in_the_margin():
    for k1, n1, k0, n0 in SYNTHETIC_TABLES:
        m = k1 + k0
        ps = [B.exact_tost_p(k1, n1, n0, m, o) for o in (1.2, 1.5, 2.0, 4.0, 16.0)]
        assert all(0.0 <= p <= 1.0 for p in ps)
        assert all(a >= b - 1e-12 for a, b in zip(ps, ps[1:]))                   # wider margin, smaller p
    # equivalence by exact TOST implies that the exact 90% interval lies inside the margin (SYNTHETIC large table)
    k1, n1, k0, n0 = 200, 400, 198, 400
    lo, hi = B.exact_cond_ci(k1, n1, n0, k1 + k0, 0.90)
    assert (B.exact_tost_p(k1, n1, n0, k1 + k0, 1.5) < 0.05) == (lo > 1 / 1.5 and hi < 1.5)


def test_exact_2x2_bounds_handles_boundary_tables():
    b = B.exact_2x2_bounds(0, 2, 1, 6, "greater")
    assert b["estimate"] == -math.inf and b["ci95_lo"] == -math.inf and np.isfinite(b["ci95_hi"])
    assert math.isnan(b["mde"]) and b["bound_abs"] == math.inf
    b = B.exact_2x2_bounds(7, 20, 5, 30, "two")
    assert b["ci95_lo"] < b["ci90_lo"] < b["estimate"] < b["ci90_hi"] < b["ci95_hi"]
    assert b["p_exact_recomputed"] == pytest.approx(st.fisher_exact([[7, 13], [5, 25]])[1], rel=1e-9)


def test_noncentrality_interval_power_and_equivalence():
    for chi2, df in [(5.59, 5), (18.2, 5), (0.4, 3), (30.0, 4)]:
        lo, hi = B.ncp_ci(chi2, df, 0.95)
        assert 0.0 <= lo <= hi
        if hi > 0:
            assert st.ncx2.cdf(chi2, df, hi) == pytest.approx(0.025, abs=1e-8)
        if lo > 0:
            assert st.ncx2.cdf(chi2, df, lo) == pytest.approx(0.975, abs=1e-8)
        lo90, hi90 = B.ncp_ci(chi2, df, 0.90)
        assert lo <= lo90 <= hi90 <= hi
    for df in (2, 4, 5):
        lam = B.ncp_for_power(df)
        assert st.ncx2.sf(st.chi2.ppf(0.95, df), df, lam) == pytest.approx(0.80, abs=1e-9)
    o = B.omnibus_bounds(5.59, 5, 437)
    assert 0 <= o["tost_p_wide"] <= o["tost_p_narrow"] <= 1 and o["mde"] == pytest.approx(B.ncp_for_power(5) / 437)
    assert o["tost_p_narrow"] == pytest.approx(st.ncx2.cdf(5.59, 5, 437 * 0.02))


def test_standard_error_helpers():
    assert B.se_from_ci(-0.196, 0.196) == pytest.approx(0.1, rel=1e-3)
    est, se = 0.3, 0.12
    lo, hi = est - B.Z975 * se, est + B.Z975 * se
    assert B.se_from_ci(lo, hi) == pytest.approx(se, rel=1e-12)
    p1, p2 = st.norm.sf(est / se), 2 * st.norm.sf(est / se)
    assert B.se_from_p(est, p1, 1) == pytest.approx(se, rel=1e-9) and B.se_from_p(est, p2, 2) == pytest.approx(se, rel=1e-9)
    assert math.isnan(B.se_from_p(0.01, 0.45, 1))                               # |z| < 0.5: rule e does not apply
    assert math.isnan(B.se_from_p(-0.2, 0.2, 1))                                # estimate against the tested direction


def test_mannwhitney_null_sd_against_full_enumeration():
    """SYNTHETIC: variance of the AUROC over all label assignments of 7 distinct values (3 vs 4)."""
    vals = np.arange(7.0)
    aucs = []
    for pos in itertools.combinations(range(7), 3):
        y = np.zeros(7, bool)
        y[list(pos)] = True
        aucs.append(BD.auroc(vals, y))
    assert np.std(aucs) == pytest.approx(B.mannwhitney_null_se(3, 4), rel=1e-12)
    assert np.mean(aucs) == pytest.approx(0.5)


# ============================================================================================ part 1: inventory
def test_result_files_exist_and_inventory_schema(inv, bt):
    assert sorted(p.name for p in OUT.iterdir() if not p.name.startswith(".")) == sorted(RESULT_FILES)
    assert list(inv.columns) == NI.COLUMNS
    assert inv["null_id"].is_unique and len(inv) == len(bt) and (inv["null_id"] == bt["null_id"]).all()
    assert set(inv["tier"]) <= {"target", "primary", "secondary", "scan"}
    assert set(inv["inclusion_rule"]) <= {"I1", "I2", "I3", "I4"}
    assert inv["source_file"].notna().all() and inv["source_locator"].notna().all()
    assert set(inv["step"]) <= {f"M{k}" for k in range(14)}                      # M14-M17 are out of scope
    for f in inv["source_file"].unique():
        assert (REPO_ROOT / f).is_file(), f


def test_inventory_is_rebuilt_identically_from_the_result_files(inv):
    again = NI.build_inventory()
    assert len(again) == len(inv) and list(again["null_id"]) == list(inv["null_id"])
    assert list(again["source_locator"].astype(str)) == list(inv["source_locator"].astype(str))
    a, b = again["estimate"].to_numpy(float), inv["estimate"].to_numpy(float)
    assert np.allclose(a, b, rtol=1e-9, equal_nan=True)


def test_inclusion_rule_holds_for_every_row(inv):
    pq = inv[inv["null_basis"] == "p >= 0.05"]
    assert (pq["p_reported"] >= 0.05).all()
    qq = inv[inv["null_basis"].str.startswith("q >= 0.05", na=False)]
    assert (qq["q_reported"] >= 0.05).all()
    assert inv["null_basis"].notna().all() and (inv["null_basis"] != "").all()
    assert inv["outcome_reported"].notna().all()


def test_every_tabulated_p_value_is_the_value_in_its_source_file(inv):
    """Provenance: for rows located by 'row=<i>' the reported p (and q) equals the cell of the named source table."""
    rows = inv[inv["source_locator"].str.match(r"^row=\d+") & inv["p_column"].notna() & inv["p_reported"].notna()]
    assert len(rows) > 100
    cache = {}
    for _, r in rows.iterrows():
        d = cache.setdefault(r["source_file"], NI._read(r["source_file"]))
        i = int(r["source_locator"].split(";")[0].split("=")[1])
        assert float(d[r["p_column"]].iloc[i]) == pytest.approx(r["p_reported"], rel=1e-9, abs=1e-15), r["null_id"]


def test_keyed_rows_match_their_source_tables(inv):
    """Provenance for rows located by a key: M0 category and GO-scan contrasts (estimate, SE, p, q)."""
    for rel, key in (("results/m0/contrast_prespecified_categories.csv", "table1_category"), ("results/m0/contrast_go_scan.csv", "go_id")):
        d = NI._read(rel).set_index(key)
        rows = inv[inv["source_file"] == rel]
        assert len(rows) > 0
        for _, r in rows.iterrows():
            k = r["source_locator"].split("=", 1)[1]
            v = "adj" if r["p_column"] == "p_adj" else "naive"
            assert d.loc[k, f"log_or_{v}"] == pytest.approx(r["estimate"], rel=1e-9, abs=1e-12)
            assert d.loc[k, f"se_{v}"] == pytest.approx(r["se"], rel=1e-9)
            assert d.loc[k, f"q_{v}"] == pytest.approx(r["q_reported"], rel=1e-9) and r["q_reported"] >= 0.05


def test_json_located_rows_resolve_in_their_source(inv):
    """Provenance for JSON rows: the locator is a path that exists in the named file."""
    rows = inv[inv["source_file"].str.endswith(".json") & ~inv["source_locator"].isin(["*"])]
    assert len(rows) > 50
    cache = {}

    def resolve_any(obj, path):
        """Keys may themselves contain dots (e.g. 'diffusion_t0.5'): try every split."""
        if path == "":
            return obj
        if isinstance(obj, dict):
            for k in obj:
                if path == k:
                    return obj[k]
                if path.startswith(k + ".") or path.startswith(k + "["):
                    try:
                        return resolve_any(obj[k], path[len(k):].lstrip("."))
                    except (KeyError, IndexError, TypeError):
                        continue
            raise KeyError(path)
        if isinstance(obj, list) and path.startswith("["):
            i, rest = path[1:].split("]", 1)
            return resolve_any(obj[int(i)], rest.lstrip("."))
        raise KeyError(path)

    for _, r in rows.iterrows():
        j = cache.setdefault(r["source_file"], NI._json(r["source_file"]))
        val = resolve_any(j, r["source_locator"])
        if isinstance(val, (int, float)) and not isinstance(val, bool) and pd.notna(r["p_reported"]):
            assert float(val) == pytest.approx(r["p_reported"], rel=1e-9), r["null_id"]


def test_text_located_rows_quote_the_log_verbatim(inv):
    text = (REPO_ROOT / "CHANGELOG_RESEARCH.md").read_text()
    rows = inv[inv["source_locator"].str.startswith("fragment: ")]
    assert len(rows) == len(NI.I4_TEXT)
    for loc in rows["source_locator"]:
        assert loc[len("fragment: "):] in text


def test_unmet_targets_and_unsupported_primaries_are_all_listed(inv):
    """Completeness against the stored target and family tables (structure, not outcomes)."""
    fam = pd.read_csv(RESULTS / "m14" / "primary_tests_m7_m13.csv")
    for _, r in fam.iterrows():
        if r["outcome_step"] in ("not supported", "not assessable"):
            sel = inv[(inv["step"] == r["step"]) & (inv["tier"] == "primary")]
            assert len(sel) >= 1, r["step"]
    for k in (1, 2, 3, 5):
        t = json.loads((RESULTS / f"m{k}" / f"m{k}_targets.json").read_text())
        n_unmet = sum(1 for v in t.values() if isinstance(v, dict) and v.get("met") is False)
        assert (inv[(inv["step"] == f"M{k}") & (inv["tier"] == "target")].shape[0] >= n_unmet), k


def test_coverage_table_lists_every_result_file_of_m0_to_m13(inv):
    cov = pd.read_csv(OUT / "inventory_coverage.csv")
    files = NI.result_files()
    assert list(cov["result_file"]) == files and len(files) > 100
    assert not any("/m14/" in f or "/m15/" in f or "/m18/" in f for f in files)
    zero = cov[cov["inventory_rows"] == 0]
    assert zero["reason_if_none"].notna().all() and (zero["reason_if_none"].str.len() > 0).all()
    counts = inv.groupby("source_file").size()
    for f, n in zip(cov["result_file"], cov["inventory_rows"]):
        assert int(counts.get(f, 0)) == n


def test_no_uncovered_p_value_column_in_result_tables(inv):
    """Every p-like column of a result table is used by a row, is listed as not-a-test, or sits in an aggregate file."""
    used = inv.groupby("source_file")["p_column"].agg(lambda s: set(s.dropna()))
    for rel in NI.result_files():
        if rel.endswith(".json") or rel in NI.SKIP_FILES:
            continue
        d = NI._read(rel)
        for c in d.columns:
            if not NI.P_LIKE.search(c) or c in NI.NOT_A_TEST or c == "p_lower":
                continue
            v = pd.to_numeric(d[c], errors="coerce")
            if (v >= 0.05).any():
                assert c in used.get(rel, set()), (rel, c)


# ============================================================================================ part 1: bounded table
def test_bounded_rows_are_internally_consistent(bt):
    b = bt[bt["bound_status"] == "bounded"]
    assert len(b) > 0 and set(bt["bound_status"]) <= {"bounded", "not applicable", "not assessable", "no stored estimate", "se not derivable"}
    fin = b[np.isfinite(b["ci95_lo"]) & np.isfinite(b["ci95_hi"])]
    assert (fin["ci95_lo"] <= fin["ci90_lo"] + 1e-12).all() and (fin["ci90_hi"] <= fin["ci95_hi"] + 1e-12).all()
    w = fin[fin["estimate_class"].isin(["E1", "E4", "E6"])]
    assert (w["ci90_lo"] <= w["estimate_analysis_scale"]).all() and (w["estimate_analysis_scale"] <= w["ci90_hi"]).all()
    assert np.allclose(w["ci95_hi"] - w["ci95_lo"], 2 * B.Z975 * w["se_used"], rtol=1e-6)
    two, one = w[w["sided"] == 2], w[w["sided"] == 1]
    assert np.allclose(two["mde"], B.mde_multiplier(2) * two["se_used"], rtol=1e-7)
    assert np.allclose(one["mde"], B.mde_multiplier(1) * one["se_used"], rtol=1e-7)
    assert b["statement"].notna().all() and (b["statement"].str.len() > 20).all()
    assert bt["statement"].notna().all()


def test_equivalence_class_follows_from_the_tost_p_values(bt):
    b = bt[bt["bound_status"] == "bounded"]
    for _, r in b.iterrows():
        exp = B.classify(r["tost_p_narrow"], r["tost_p_wide"])
        if not np.isfinite(r["bound_abs"]):
            exp = "not_bounded_by_margins"
        assert r["equivalence_class"] == exp, r["null_id"]
    eq = b[b["equivalence_class"] == "equivalent_narrow"]
    w = eq[eq["estimate_class"].isin(["E1", "E4", "E6"])]
    assert (w["ci90_lo"] > -w["margin_narrow"] - 1e-12).all() and (w["ci90_hi"] < w["margin_narrow"] + 1e-12).all()
    z = b[b["effect_type"] == "zscore"]
    assert (z["equivalence_class"] == "interval_only").all()


def test_wald_rows_recomputed_from_inventory(inv, bt):
    m = inv.merge(bt, on="null_id", suffixes=("_inv", ""))
    w = m[(m["bound_status"] == "bounded") & m["estimate_class"].isin(["E1", "E4", "E6"])].sample(200, random_state=SEED)
    for _, r in w.iterrows():
        ref = B.wald_bounds(r["estimate"], r["se"], r["effect_type"], int(r["sided"]))
        for k in ("ci95_lo", "ci90_hi", "mde", "tost_p_narrow", "tost_p_wide"):
            assert (math.isnan(ref[k]) and math.isnan(r[k])) or r[k] == pytest.approx(ref[k], rel=1e-6, abs=1e-9)


def test_natural_scale_columns(bt):
    b = bt[bt["bound_status"] == "bounded"]
    lg = b[b["effect_type"].isin(B.LOG_TYPES) & np.isfinite(b["ci95_hi"])]
    assert np.allclose(lg["ci95_hi_natural"], np.exp(lg["ci95_hi"]), rtol=1e-8)
    assert np.allclose(lg["margin_narrow_natural"], np.exp(lg["margin_narrow"]), rtol=1e-8)
    ot = b[~b["effect_type"].isin(B.LOG_TYPES) & np.isfinite(b["ci95_hi"])]
    assert np.allclose(ot["ci95_hi_natural"], ot["ci95_hi"], rtol=1e-8)
    ob = b[b["effect_type"] == "or_binary"]
    assert np.allclose(ob["margin_narrow_natural"], 1.5) and np.allclose(ob["margin_wide_natural"], 2.0)


def test_exact_rows_reproduce_the_stored_fisher_p_values(bt):
    """Counts reconstructed for exact 2x2 rows give back the p-value stored by the source step."""
    e = bt[(bt["estimate_class"] == "E2") & bt["p_reported"].notna() & bt["p_exact_recomputed"].notna()]
    assert len(e) > 20
    assert np.allclose(e["p_exact_recomputed"], e["p_reported"], rtol=1e-6, atol=1e-9)


def test_rows_without_estimate_are_reported_not_dropped(inv, bt):
    nb = bt[bt["bound_status"] != "bounded"]
    assert nb[["ci95_lo", "ci95_hi", "mde", "tost_p_narrow"]].isna().all().all()
    assert (nb["equivalence_class"] == "none").all()
    assert not bt["statement"].str.contains("bound not computed").any()         # no row failed in computation
    na = bt[bt["bound_status"] == "not assessable"]
    assert na["statement"].str.contains("cannot exclude any effect").all()


def test_stopping_rule_r2_rows_are_flagged_and_confined_to_stored_m8_coefficients(inv):
    flagged = inv[inv["r2_skeletal_lineage_row"]]
    assert len(flagged) > 0 and set(flagged["step"]) == {"M8"}
    assert set(flagged["source_file"]) <= {"results/m8/panel_coefficients.csv", "results/m8/omnibus_tests.csv"}
    pc = inv[inv["source_file"] == "results/m8/panel_coefficients.csv"]
    is_sk = pc["description"].str.startswith(("chondrocyte", "osteoblast"))
    assert (pc["r2_skeletal_lineage_row"] == is_sk).all()
    assert flagged["se_provenance"].fillna("").isin(["a: stored SE", ""]).all()  # stored estimates only, no re-fit


# ============================================================================================ part 2: design matrix
def test_design_matrix_follows_the_m0_complete_case_rule(build):
    d = build["design"]
    cov = pd.read_parquet(PROCESSED / "gene_covariates.parquet")
    ref = M0.design(cov[cov["in_A"]]).sort_values("hgnc_id").reset_index(drop=True)
    assert list(d["hgnc_id"]) == list(ref["hgnc_id"]) and d["hgnc_id"].is_unique
    for c, m0c in (("z_log_pubmed", "z_log_pubmed"), ("z_log_cds", "z_log_cds"), ("z_tau", "z_tau"), ("z_loeuf", "z_loeuf")):
        assert np.allclose(d[c], ref[m0c], rtol=0, atol=1e-12)
    assert (d["y"].to_numpy() == ref["in_S"].astype(int).to_numpy()).all()
    part = pd.read_parquet(PROCESSED / "harmonized_gene_sets.parquet").set_index("hgnc_id")
    assert ((part.loc[d["hgnc_id"], "partition"] == "amc_sc_intersection").to_numpy() == (d["y"] == 1).to_numpy()).all()
    assert set(d["partition"]) == {"amc_sc_intersection", "amc_only"}


def test_design_matrix_is_rebuilt_identically_and_hash_matches_the_draws(build):
    again = EV.build_design()
    pd.testing.assert_frame_equal(again["design"], build["design"], check_exact=False, rtol=1e-12, atol=1e-12)
    sha = EV.design_sha256(build["design"])
    assert sha == build["meta"]["design_sha256"] == build["build"]["design_sha256"]
    assert EV.design_sha256(again["design"]) == sha


def test_features_are_standardised_complete_and_obey_the_feature_rules(build):
    d, ft = build["design"], build["features"]
    xc = [c for c in d.columns if c.startswith("x_")]
    kept = ft[ft["in_model"]]
    assert xc == [f"x_{f}" for f in kept["feature"]] and len(xc) >= 5
    X = d[xc].to_numpy()
    assert np.isfinite(X).all() and np.isfinite(d[EV.COVARS].to_numpy()).all()
    assert np.allclose(X.mean(axis=0), 0, atol=1e-10) and np.allclose(X.std(axis=0), 1, atol=1e-10)
    kb = kept[kept["kind"] == "binary"]
    assert (kb["n_carriers"] >= EV.MIN_CARRIERS).all() and ((len(d) - kb["n_carriers"]) >= EV.MIN_CARRIERS).all()
    r = np.corrcoef(X, rowvar=False)
    assert np.abs(r - np.eye(len(xc))).max() <= EV.MAX_ABS_R
    dropped = ft[~ft["in_model"]]
    assert (dropped["dropped_reason"].str.len() > 0).all() and kept["dropped_reason"].isna().all()
    assert set(ft["layer"]) <= set(EV.LAYERS)


def test_stopping_rule_r2_no_skeletal_lineage_score_in_the_model(build, diag):
    names = " ".join(build["features"]["feature"]) + " " + " ".join(build["design"].columns)
    assert "chondrocyte" not in names and "osteoblast" not in names
    assert diag["model"]["excluded_by_stopping_rule_R2"] == ["limb_z_chondrocyte", "limb_z_osteoblast"]
    cs = pd.read_csv(OUT / "coefficient_summary.csv")
    assert not cs["parameter"].str.contains("chondrocyte|osteoblast").any()


def test_network_score_is_cross_fitted_one_held_out_value_per_repeat():
    cv = pd.read_parquet(RESULTS / "m1" / "cv_task2_heldout_scores.parquet")
    cv = cv[cv["method"] == "signed_rwr"]
    per = cv.groupby(["repeat", "node"]).size()
    assert (per == 1).all()                                                    # each gene is scored once per repeat, in its test fold
    s = EV.heldout_network_score()
    assert s.index.is_unique and s.index.str.startswith("HGNC:").all() and len(s) == cv["node"].nunique()
    g = cv.groupby(["repeat", "fold"])["score"]
    z = (cv["score"] - g.transform("mean")) / g.transform(lambda v: v.std(ddof=0))
    assert abs(z.groupby([cv["repeat"], cv["fold"]]).mean()).max() < 1e-9


def test_reference_shift_is_the_standardised_zero(build):
    ft = build["features"].set_index("feature")
    for col, val in build["meta"]["reference_shift_L0"].items():
        f = col[2:]
        assert ft.loc[f, "layer"] == "L0" and bool(ft.loc[f, "in_model"])
        assert val == pytest.approx((0.0 - ft.loc[f, "mean_raw"]) / ft.loc[f, "sd_raw"], rel=1e-9)
        assert val == pytest.approx(build["design"][col].min(), rel=1e-9)      # indicator 0 is the smallest standardised value


# ============================================================================================ part 2: diagnostics code
def test_rhat_and_ess_on_synthetic_chains():
    """SYNTHETIC chains: independent draws, shifted chains and an AR(1) process with known effective sample size."""
    rng = np.random.default_rng(SEED)
    x = rng.normal(size=(4, 1000))
    assert BD.rhat_rank(x) < 1.01 and 0.8 * 4000 < BD.ess_bulk(x) < 1.25 * 4000 and BD.ess_tail(x) > 2000
    shifted = x + np.arange(4)[:, None]
    assert BD.rhat_rank(shifted) > 1.5 and BD.ess_bulk(shifted) < 50
    scaled = x * np.array([1.0, 1.0, 1.0, 6.0])[:, None]                       # same location, different scale
    assert BD.rhat_rank(scaled) > 1.05                                         # caught by the folded statistic
    phi = 0.9
    e = rng.normal(size=(4, 20000))
    ar = np.zeros_like(e)
    for t in range(1, e.shape[1]):
        ar[:, t] = phi * ar[:, t - 1] + e[:, t]
    expect = ar.size * (1 - phi) / (1 + phi)
    assert 0.7 * expect < BD.ess_mean(ar) < 1.3 * expect
    assert np.allclose(BD.split_chains(np.arange(10.0).reshape(1, 10)), [[0, 1, 2, 3, 4], [5, 6, 7, 8, 9]])
    assert BD.split_chains(np.zeros((3, 7))).shape == (6, 3)


def test_ebfmi_on_synthetic_energy():
    rng = np.random.default_rng(SEED)
    assert np.allclose(BD.ebfmi(rng.normal(size=(4, 50000))), 2.0, atol=0.05)   # independent energies: E[(dE)^2] / Var(E) = 2
    slow = np.cumsum(rng.normal(size=(2, 5000)), axis=1)
    assert (BD.ebfmi(slow) < 0.3).all()


def test_numpy_diagnostics_equal_arviz_values_of_the_build_stage(build):
    """Cross-implementation check: R-hat, bulk and tail ESS of every sampled parameter against ArviZ."""
    b = build["build"]
    idx = {"gamma": b["covariates"], "lam": b["layers"], "b": b["features"]}
    for m in ("full", "cov"):
        dr, az = build["draws"][m], b["models"][m]["arviz"]
        cols = [c for c in dr.columns if c not in NOT_PARAM]
        assert len(cols) == len(az["rhat"])
        for c in cols:
            key = c if "[" not in c else f"{c.split('[')[0]}[{idx[c.split('[')[0]].index(c.split('[')[1][:-1])}]"
            x = dr[c].to_numpy().reshape(b["n_chains"], -1)
            assert BD.rhat_rank(x) == pytest.approx(az["rhat"][key], rel=1e-9)
            assert BD.ess_bulk(x) == pytest.approx(az["ess_bulk"][key], rel=1e-8)
            assert BD.ess_tail(x) == pytest.approx(az["ess_tail"][key], rel=1e-8)


def test_gpd_fit_recovers_shape_on_synthetic_sample():
    """SYNTHETIC generalised-Pareto sample: the quantile-based fit recovers k and sigma."""
    rng = np.random.default_rng(SEED)
    k_true, sig = 0.4, 2.0
    x = np.sort(st.genpareto.rvs(k_true, scale=sig, size=20000, random_state=rng))
    k, s = BD.gpdfit(x)
    assert k == pytest.approx(k_true, abs=0.05) and s == pytest.approx(sig, rel=0.05)
    p = np.array([0.1, 0.5, 0.9])
    assert np.allclose(BD.gpinv(p, k_true, sig), st.genpareto.ppf(p, k_true, scale=sig), rtol=1e-10)
    assert np.allclose(BD.gpinv(p, 0.0, sig), st.expon.ppf(p, scale=sig), rtol=1e-10)


def test_psis_loo_against_exact_leave_one_out_in_a_conjugate_model():
    """SYNTHETIC normal model with known variance: exact LOO predictive densities versus PSIS-LOO."""
    rng = np.random.default_rng(SEED)
    n, s0, sig = 40, 10.0, 1.0
    yv = rng.normal(0.3, sig, n)
    prec = 1 / s0 ** 2 + n / sig ** 2
    mu_n, sd_n = (yv.sum() / sig ** 2) / prec, prec ** -0.5
    S = 4000
    mu = rng.normal(mu_n, sd_n, S)
    ll = st.norm.logpdf(yv[None, :], mu[:, None], sig)
    out = BD.psis_loo(ll, 1.0)
    exact = []
    for i in range(n):
        pr = 1 / s0 ** 2 + (n - 1) / sig ** 2
        m_i = ((yv.sum() - yv[i]) / sig ** 2) / pr
        exact.append(st.norm.logpdf(yv[i], m_i, math.sqrt(sig ** 2 + 1 / pr)))
    assert np.allclose(out["elpd_i"], exact, atol=0.03)
    assert out["elpd_loo"] == pytest.approx(sum(exact), abs=0.15)
    assert np.allclose(special.logsumexp(out["log_weights"], axis=0), 0.0, atol=1e-10)   # weights are normalised
    lppd_exact = st.norm.logpdf(yv, mu_n, math.sqrt(sig ** 2 + sd_n ** 2)).sum()
    assert (out["pareto_k"] < 0.7).all() and out["p_loo"] == pytest.approx(lppd_exact - sum(exact), abs=0.15)


def test_psis_loo_equals_arviz_values_of_the_build_stage(build, model_arrays, diag):
    a = model_arrays
    ll = M18.loglik(a["eta"], a["y"])
    loo = BD.psis_loo(ll, M18._reff(build["draws"]["full"], build["build"]["n_chains"]))
    az = build["build"]["models"]["full"]["arviz"]["loo"]
    assert loo["elpd_loo"] == pytest.approx(az["elpd_loo"], abs=1e-6) and loo["se"] == pytest.approx(az["se"], abs=1e-6)
    assert loo["p_loo"] == pytest.approx(az["p_loo"], abs=1e-6) and loo["pareto_k"].max() == pytest.approx(az["pareto_k_max"], abs=1e-6)
    cmp_ = build["build"]["arviz_compare"]["cov"]
    assert diag["loo"]["elpd_diff_full_minus_covariates_only"] == pytest.approx(cmp_["elpd_diff"], abs=1e-6)
    assert diag["loo"]["se_diff"] == pytest.approx(cmp_["dse"], abs=1e-6)
    assert diag["loo"]["full"]["elpd_loo"] == pytest.approx(az["elpd_loo"], abs=1e-6)


def test_auroc_against_brute_force_pairs():
    rng = np.random.default_rng(SEED)
    s, y = rng.normal(size=60), rng.random(60) < 0.4
    s[:5] = s[5:10]                                                           # ties
    brute = np.mean([(a > b) + 0.5 * (a == b) for a in s[y] for b in s[~y]])
    assert BD.auroc(s, y) == pytest.approx(brute, abs=1e-12)


# ============================================================================================ part 2: stored draws (gate criteria)
def test_draw_files_match_the_build_record(build):
    b = build["build"]
    assert b["n_chains"] == 4 and b["n_warmup"] == 1000 and b["n_draws"] == 1000 and b["seed"] == SEED
    assert b["environment"] == "amcsc-bayes" and b["x64"] is True
    for k in ("numpyro", "jax", "arviz", "numpy", "python"):
        assert isinstance(b["versions"][k], str) and b["versions"][k]
    for m in ("full", "cov"):
        f = PROCESSED / b["models"][m]["draws_file"]
        assert hashlib.sha256(f.read_bytes()).hexdigest() == b["models"][m]["draws_sha256"]
        dr = build["draws"][m]
        assert len(dr) == 4000 and (dr.groupby("chain").size() == 1000).all()
        assert (dr["draw"].to_numpy().reshape(4, -1) == np.arange(1000)).all()
        assert np.isfinite(dr.drop(columns=["diverging"]).to_numpy(float)).all()
    full = build["draws"]["full"]
    assert (full["tau0"] > 0).all() and (full[[c for c in full.columns if c.startswith("lam[")]] > 0).all().all()
    assert b["prior"] == {"alpha_sd": 1.5, "gamma_sd": 1.0, "tau0_scale": 0.5, "lambda_scale": 1.0, "b_sd": 1.0}


@pytest.mark.parametrize("model", ["full", "cov"])
def test_convergence_rhat_below_1_01_for_every_parameter(build, model_arrays, model):
    dr = build["draws"][model]
    cols = {c: dr[c].to_numpy() for c in dr.columns if c not in NOT_PARAM}
    if model == "full":
        cols.update({f"beta[{f}]": model_arrays["beta"][:, j] for j, f in enumerate(model_arrays["feats"])})
        cols.update({f"tau[{l}]": model_arrays["tau"][:, j] for j, l in enumerate(model_arrays["layers"])})
    for c, v in cols.items():
        assert BD.rhat_rank(v.reshape(4, -1)) < M18.RHAT_MAX, c


@pytest.mark.parametrize("model", ["full", "cov"])
def test_convergence_effective_sample_size(build, model_arrays, model):
    dr = build["draws"][model]
    cols = {c: dr[c].to_numpy() for c in dr.columns if c not in NOT_PARAM}
    if model == "full":
        cols.update({f"beta[{f}]": model_arrays["beta"][:, j] for j, f in enumerate(model_arrays["feats"])})
    for c, v in cols.items():
        x = v.reshape(4, -1)
        assert BD.ess_bulk(x) >= M18.ESS_MIN and BD.ess_tail(x) >= M18.ESS_MIN, c


@pytest.mark.parametrize("model", ["full", "cov"])
def test_convergence_no_divergences_and_energy(build, model):
    dr = build["draws"][model]
    assert int(dr["diverging"].sum()) == 0
    assert (BD.ebfmi(dr["energy"].to_numpy().reshape(4, -1)) > M18.EBFMI_MIN).all()
    hist = build["build"]["models"][model]["target_accept_history"]
    assert hist[-1]["divergences"] == 0 and [h["target_accept"] for h in hist] == [0.90, 0.95, 0.99][: len(hist)]


def test_diagnostics_json_reports_the_same_convergence_values(build, diag):
    cs = pd.read_csv(OUT / "coefficient_summary.csv")
    for m, name in (("full", "full"), ("covariates_only", "covariates_only")):
        tab = cs[cs["model"] == name]
        c = diag["convergence"][m]
        assert c["rhat_max"] == pytest.approx(tab["rhat"].max(), rel=1e-8) and c["ess_bulk_min"] == pytest.approx(tab["ess_bulk"].min(), rel=1e-8)
        assert c["n_parameters_checked"] == len(tab) and c["criteria_met"] is True and c["divergences_total"] == 0
    assert diag["convergence"]["criteria"] == {"rhat_lt": 1.01, "ess_bulk_ge": 400.0, "ess_tail_ge": 400.0, "divergences": 0, "ebfmi_gt": 0.3}
    assert diag["sampler"]["versions"] == build["build"]["versions"]


# ============================================================================================ part 2: outputs
def test_gene_posteriors_schema_and_coverage(post, build):
    amc = pd.read_parquet(PROCESSED / "harmonized_gene_sets.parquet")
    amc = amc[amc["in_A"]]
    assert sorted(post["hgnc_id"]) == sorted(amc["hgnc_id"]) and post["hgnc_id"].is_unique        # every AMC gene has a row
    a = post[post["status"] == "assessed"]
    na = post[post["status"] != "assessed"]
    assert len(a) == len(build["design"]) and set(a["hgnc_id"]) == set(build["design"]["hgnc_id"])
    assert na["status"].str.startswith("not assessed").all() and na[["p_mean", "p_loo_predictive", "rank_p_mean"]].isna().all().all()
    for c in ("p_mean", "p_q05", "p_q95", "p_refbias_mean", "p_refbias_q05", "p_refbias_q95", "p_loo_predictive", "p_covariates_only_mean"):
        assert a[c].between(0, 1).all(), c
    assert (a["p_q05"] <= a["p_mean"]).all() and (a["p_mean"] <= a["p_q95"]).all()
    assert (a["p_refbias_q05"] <= a["p_refbias_q95"]).all() and (a["p_sd"] > 0).all()
    assert sorted(a["rank_p_mean"]) == list(range(1, len(a) + 1)) and sorted(a["rank_p_refbias"]) == list(range(1, len(a) + 1))
    assert a.sort_values("rank_p_mean")["p_mean"].is_monotonic_decreasing
    part = amc.set_index("hgnc_id")["partition"]
    assert (post["partition"].to_numpy() == part.loc[post["hgnc_id"]].to_numpy()).all()
    assert ((post["partition"] == "amc_sc_intersection").astype(int) == post["y_on_scoliosis_list"]).all()


def test_gene_posteriors_recomputed_gene_by_gene(post, build, model_arrays):
    """Brute force: posterior mean probability of single genes from the raw draws with an explicit loop."""
    a, dr, d = model_arrays, build["draws"]["full"], build["design"]
    pst = post.set_index("hgnc_id")
    rng = np.random.default_rng(SEED)
    for i in rng.choice(len(d), 6, replace=False):
        eta = dr["alpha"].to_numpy().copy()
        for c in a["covs"]:
            eta += dr[f"gamma[{c}]"].to_numpy() * d[c].iloc[i]
        for f, l in zip(a["feats"], a["li"]):
            eta += dr["tau0"].to_numpy() * dr[f"lam[{a['layers'][l]}]"].to_numpy() * dr[f"b[{f}]"].to_numpy() * d[f"x_{f}"].iloc[i]
        p = special.expit(eta)
        row = pst.loc[d["hgnc_id"].iloc[i]]
        assert row["p_mean"] == pytest.approx(p.mean(), rel=1e-8)
        assert row["p_q05"] == pytest.approx(np.quantile(p, 0.05), rel=1e-8) and row["p_q95"] == pytest.approx(np.quantile(p, 0.95), rel=1e-8)
        # reference-bias version: publication z-score 0 and L0 indicators at 'annotation present'
        eta_r = dr["alpha"].to_numpy().copy()
        for c in a["covs"]:
            eta_r += dr[f"gamma[{c}]"].to_numpy() * (0.0 if c == EV.BIAS else d[c].iloc[i])
        for f, l in zip(a["feats"], a["li"]):
            x = build["meta"]["reference_shift_L0"].get(f"x_{f}", d[f"x_{f}"].iloc[i])
            eta_r += dr["tau0"].to_numpy() * dr[f"lam[{a['layers'][l]}]"].to_numpy() * dr[f"b[{f}]"].to_numpy() * x
        assert row["p_refbias_mean"] == pytest.approx(special.expit(eta_r).mean(), rel=1e-8)


def test_loglik_and_loo_predictive_probability(build, model_arrays, post):
    a = model_arrays
    ll = M18.loglik(a["eta"], a["y"])
    ref = st.bernoulli.logpmf(a["y"][None, :], special.expit(a["eta"]))
    assert np.allclose(ll, ref, atol=1e-10) and (ll <= 0).all()
    loo = BD.psis_loo(ll, M18._reff(build["draws"]["full"], 4))
    p_loo = np.exp(special.logsumexp(loo["log_weights"] + np.log(special.expit(a["eta"])), axis=0))
    pst = post.set_index("hgnc_id").loc[build["design"]["hgnc_id"]]
    assert np.allclose(pst["p_loo_predictive"], p_loo, rtol=1e-8)
    # leave-one-out predictive density of the observed label equals the PSIS pointwise elpd
    dens = np.where(a["y"] == 1, p_loo, 1 - p_loo)
    assert np.allclose(np.log(dens), loo["elpd_i"], atol=1e-8)
    assert np.allclose(pst["pareto_k"], loo["pareto_k"], rtol=1e-8)


def test_loo_comparison_table_is_coherent(diag):
    t = pd.read_csv(OUT / "loo_comparison.csv").set_index("model")
    assert list(t.index) == ["full", "covariates_only"]
    assert t.loc["covariates_only", "elpd_diff_to_full"] == pytest.approx(t.loc["covariates_only", "elpd_loo"] - t.loc["full", "elpd_loo"], abs=1e-6)
    assert diag["loo"]["elpd_diff_full_minus_covariates_only"] == pytest.approx(-t.loc["covariates_only", "elpd_diff_to_full"], abs=1e-6)
    assert (t["se"] > 0).all() and t.loc["covariates_only", "se_diff"] > 0 and (t["p_loo"] > 0).all()
    assert t[["auroc_in_sample_posterior_mean", "auroc_loo_predictive"]].apply(lambda s: s.between(0, 1)).all().all()
    assert "not fully clean" in diag["loo"]["caveat"]


def test_prior_predictive_check_and_rule(build, diag, model_arrays):
    a, pr = model_arrays, build["prior"]
    assert len(pr) == build["build"]["n_prior_draws"] == 2000
    eta, *_ = M18.linear_predictor(pr, a["C"], a["X"], a["covs"], a["layers"], a["feats"], a["li"])
    p = special.expit(eta)
    frac = float(((p < 0.01) | (p > 0.99)).mean())
    pp = diag["prior_predictive"]
    assert pp["fraction_gene_probabilities_outside_0.01_0.99"] == pytest.approx(frac, rel=1e-8)
    hist = build["build"]["prior_predictive_history"]
    assert hist[0]["prior_scale_factor"] == 1.0 and len(hist) in (1, 2)
    assert hist[-1]["fraction_p_outside_0.01_0.99"] == pytest.approx(frac, rel=1e-6)   # stored prior draws = last attempt
    # the pre-registered rule was applied as written: scales are halved once if and only if the first check failed
    assert (build["build"]["prior_scale_factor"] == 0.5) == (hist[0]["fraction_p_outside_0.01_0.99"] > 0.20)
    assert pp["rule_triggered"] == (build["build"]["prior_scale_factor"] != 1.0)
    # prior draws follow the stated half-normal and normal families (SYNTHETIC-free check on the stored prior draws)
    s = build["build"]["prior_scale_factor"]
    assert st.kstest(pr["alpha"], "norm", args=(0, 1.5 * s)).pvalue > 1e-4
    assert st.kstest(pr["tau0"], "halfnorm", args=(0, 0.5 * s)).pvalue > 1e-4
    t = pd.read_csv(OUT / "prior_predictive.csv")
    assert len(t) == 4 and t.drop(columns="quantity").notna().all().all()


def test_posterior_predictive_table(build):
    t = pd.read_csv(OUT / "posterior_predictive_checks.csv")
    n = len(build["design"])
    assert t["ppp_ge_observed"].between(0, 1).all() and (t["replicated_q025"] <= t["replicated_q975"]).all()
    tot = t[t["check"] == "total number of intersection genes"]
    assert len(tot) == 1 and int(tot["n_genes"].iloc[0]) == n and int(tot["observed_intersection"].iloc[0]) == int(build["design"]["y"].sum())
    dec = t[t["check"] == "decile of posterior mean probability"]
    assert len(dec) == 10 and dec["n_genes"].sum() == n and dec["observed_intersection"].sum() == int(build["design"]["y"].sum())
    q = t[t["check"] == "publication-count quartile"]
    assert len(q) == 4 and q["n_genes"].sum() == n
    kb = build["features"]
    kb = kb[kb["in_model"] & (kb["kind"] == "binary")]
    car = t[t["check"] == "carriers of a binary feature"].set_index("group")
    assert set(car.index) == set(kb["feature"])
    assert (car.loc[kb["feature"], "n_genes"].to_numpy() == kb["n_carriers"].to_numpy()).all()
    assert (t["observed_inside_95pct"] == ((t["replicated_q025"] <= t["observed_intersection"]) & (t["observed_intersection"] <= t["replicated_q975"]))).all()


def test_coefficient_and_layer_tables(build, model_arrays):
    cs = pd.read_csv(OUT / "coefficient_summary.csv")
    f = cs[cs["model"] == "full"].set_index("parameter")
    a = model_arrays
    for j, feat in enumerate(a["feats"]):
        assert f.loc[f"beta[{feat}]", "mean"] == pytest.approx(a["beta"][:, j].mean(), rel=1e-8, abs=1e-12)
    for j, l in enumerate(a["layers"]):
        assert f.loc[f"tau[{l}]", "mean"] == pytest.approx(a["tau"][:, j].mean(), rel=1e-8) and f.loc[f"tau[{l}]", "q05"] > 0
    assert (f["q025"] <= f["median"]).all() and (f["median"] <= f["q975"]).all()
    assert f"gamma[{EV.BIAS}]" in f.index                                      # the study-bias term is an explicit coefficient
    lay = pd.read_csv(OUT / "layer_summary.csv")
    assert set(lay["layer"]) == set(EV.LAYERS)
    used = lay[lay["n_features"] > 0]
    assert set(used["layer"]) == set(a["layers"]) and used["n_features"].sum() == len(a["feats"])
    assert lay.loc[lay["n_features"] == 0, "features"].str.startswith("not assessed in the model").all()


def test_diagnostics_json_schema_and_statements(diag):
    for k in ("statement", "negatives_caveat", "model", "data", "sampler", "convergence", "prior_predictive", "posterior_predictive",
              "loo", "descriptive_discrimination", "posterior_summary"):
        assert k in diag
    assert "not a validation" in diag["statement"] and "M15" in diag["statement"]
    assert "not annotated" in diag["negatives_caveat"]
    assert diag["model"]["study_bias_term"] == "z_log_pubmed" and set(diag["model"]["priors"]) == {"alpha", "gamma_k", "beta_lj", "tau_l", "lambda_l", "tau_0"}
    assert diag["data"]["n_intersection"] + diag["data"]["n_amc_only"] == diag["data"]["n_genes"]
    assert "not a validation" in diag["descriptive_discrimination"]["note"]


def test_primary_test_record_has_no_test():
    j = json.loads((OUT / "m18_primary_test.json").read_text())
    assert list(j.keys()) == sorted(PRIMARY_KEYS) or set(j.keys()) == set(PRIMARY_KEYS)
    assert j["step"] == "M18" and j["outcome"] == "not assessable" and j["reason_if_not_assessable"] == "no new test by design"
    assert j["p_value"] is None and j["effect"] is None and j["ci95"] == [None, None]
    assert j["design_logged_utc"] == M18.DESIGN_LOGGED_UTC
    log = (REPO_ROOT / "CHANGELOG_m18.md").read_text()
    assert f"logged {M18.DESIGN_LOGGED_UTC}" in log


def test_summary_counts_match_the_tables(inv, bt):
    s = json.loads((OUT / "m18_summary.json").read_text())
    assert s["part1"]["n_inventory_rows"] == len(inv)
    assert s["part1"]["by_bound_status"] == bt["bound_status"].value_counts().to_dict()
    assert s["part1"]["by_tier"] == inv["tier"].value_counts().to_dict()
    assert sum(s["part1"]["by_equivalence_class"].values()) == len(bt)
    key = pd.read_csv(OUT / "bounded_nulls_targets_and_primaries.csv")
    assert len(key) == int(bt["tier"].isin(["target", "primary"]).sum())
    sm = pd.read_csv(OUT / "bounded_nulls_summary.csv")
    assert sm["n_rows"].sum() == len(bt)


def test_no_synthetic_data_in_results():
    for f in RESULT_FILES:
        assert "SYNTHETIC" not in (OUT / f).read_text()


def test_runner_is_offline_and_byte_reproducible(monkeypatch):
    """run() regenerates every file of results/m18 byte-identically, without network access."""
    import socket

    def _no_network(*a, **k):
        raise RuntimeError("network access attempted by the M18 runner")
    monkeypatch.setattr(socket, "create_connection", _no_network)
    monkeypatch.setattr(socket.socket, "connect", _no_network)
    before = _hashes()
    M18.run()
    after = _hashes()
    assert sorted(after) == sorted(RESULT_FILES)
    assert before == after
    M18.run()
    assert _hashes() == after
