"""M26 gate: burden-source parsing, matching cells, van Elteren test, bootstrap, permutation, Mantel-Haenszel, schemas,
pre-registration order and reproducibility.

Fixtures labelled SYNTHETIC are invented inputs for testing logic only; they are never written to results/.
No test asserts an empirical outcome (no test depends on the size, sign or significance of any contrast).
"""
import hashlib
import itertools
import json
import math
from datetime import datetime

import numpy as np
import pandas as pd
import pytest
import statsmodels.api as sm
from scipy import stats as st
from statsmodels.stats.contingency_tables import StratifiedTable

from amc_sc import EXTERNAL, PROCESSED, RAW, REPO_ROOT, RESULTS, SEED
from amc_sc import burden as B
from amc_sc import burden_sources as BS
from amc_sc import covariates as C
from amc_sc import fetch as F
from amc_sc import m0 as M0
from amc_sc import m26 as M26
from amc_sc import stats as S

OUT = RESULTS / "m26"
RESULT_FILES = ["access_log.csv", "analysis_set_counts.csv", "covariate_balance.csv",
                "external_lookups_exploratory.csv", "intersection_vs_amc_only.csv", "list_gene_burden.csv",
                "m26_primary_test.json", "m26_summary.json", "matched_tests.csv", "phenotype_records.csv",
                "posthoc_carrier_frequency_matching.csv", "posthoc_phenotype_calibration.csv", "regression.csv",
                "tail_enrichment.csv", "top_genes_exploratory.csv"]
PRIMARY_KEYS = ["step", "question", "primary_test", "design_logged_utc", "n_total", "n_by_group", "effect_name",
                "effect", "ci95", "p_value", "outcome", "reason_if_not_assessable", "covariate_adjusted", "caveats"]


def _hashes():
    files = [OUT / f for f in sorted(p.name for p in OUT.iterdir() if not p.name.startswith("."))] \
        + [M26.GENE_BURDEN_FILE]
    return {str(p.relative_to(REPO_ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in files}


@pytest.fixture(scope="module")
def run_offline():
    """Run the runner twice with the network disabled; return (result of run 2, hashes 1, hashes 2)."""
    import requests

    def no_network(*a, **k):
        raise AssertionError("M26 runner attempted a network request; it must run offline from the cache")
    mp = pytest.MonkeyPatch()
    mp.setattr(requests, "request", no_network)
    mp.setattr(requests.Session, "request", no_network)
    try:
        M26.run()
        h1 = _hashes()
        res = M26.run()
        h2 = _hashes()
    finally:
        mp.undo()
    return res, h1, h2


@pytest.fixture(scope="module")
def res(run_offline):
    return run_offline[0]


@pytest.fixture(scope="module")
def real():
    """Real inputs, assembled independently of amc_sc.m26 (plain pandas)."""
    harm = pd.read_parquet(PROCESSED / "harmonized_gene_sets.parquet")
    g2 = C.gnomad_constraint_v2()
    raw = pd.DataFrame(json.loads((EXTERNAL / BS.gene_file("M41_scoliosis", "pLoF")).read_text()))
    return harm, g2, raw


def _independent_primary_set(harm, g2, raw):
    d = raw[["gene_id", "Pvalue_Burden", "BETA_Burden"]].copy()
    d["Pvalue_Burden"] = pd.to_numeric(d["Pvalue_Burden"], errors="coerce")
    d["BETA_Burden"] = pd.to_numeric(d["BETA_Burden"], errors="coerce")
    d = d.dropna()
    d["z"] = np.sign(d["BETA_Burden"]) * st.norm.isf(np.clip(d["Pvalue_Burden"], 1e-300, 1 - 1e-16) / 2)
    d = d.merge(g2[["ensembl_gene_id", "cds_length", "LOEUF"]], left_on="gene_id", right_on="ensembl_gene_id")
    d = d.dropna(subset=["cds_length", "LOEUF"])
    amc = set(harm.loc[harm["in_A"], "ensembl_gene_id"])
    anylist = set(harm["ensembl_gene_id"].dropna())
    d = d[d["gene_id"].isin(amc) | ~d["gene_id"].isin(anylist)].copy()
    d["g"] = d["gene_id"].isin(amc).astype(int)
    d["lc"] = np.log10(d["cds_length"].astype(float))
    d = d.sort_values(["lc", "gene_id"]).reset_index(drop=True)
    d["b1"] = np.arange(len(d)) * 10 // len(d)
    d["cell"] = -1
    for b, sub in d.groupby("b1"):
        o = sub.sort_values(["LOEUF", "gene_id"]).index
        d.loc[o, "cell"] = b * 5 + np.arange(len(o)) * 5 // len(o)
    return d


def _brute_van_elteren(x, g, cell):
    """Pairwise-count implementation (no ranks): returns theta, z, cells used."""
    num = den = var = 0.0
    used = 0
    for c in np.unique(cell):
        m_ = cell == c
        x1, x0 = x[m_ & (g == 1)], x[m_ & (g == 0)]
        n, m = len(x1), len(x0)
        if n == 0 or m == 0:
            continue
        used += 1
        N = n + m
        u = sum(float((a > x0).sum() + 0.5 * (a == x0).sum()) for a in x1)
        _, cnt = np.unique(np.concatenate([x1, x0]), return_counts=True)
        tie = 1 - (cnt ** 3 - cnt).sum() / (N ** 3 - N)
        num += (u - n * m / 2) / (N + 1)
        den += n * m / (N + 1)
        var += n * m / (12 * (N + 1)) * tie
    return 0.5 + num / den, num / math.sqrt(var), used


# ============================================================================================ statistics (SYNTHETIC)
def test_signed_z_analytic_values():
    z = B.signed_z([0.05, 0.05, 1.0, np.nan, 0.01, 0.0, 0.3], [1.0, -2.0, 0.5, 1.0, np.nan, 3.0, 0.0])
    assert z[0] == pytest.approx(1.959963984540054) and z[1] == pytest.approx(-1.959963984540054)
    assert abs(z[2]) < 1e-12 and np.isnan(z[3]) and np.isnan(z[4])
    assert np.isfinite(z[5]) and z[5] > 30 and z[6] == 0.0
    assert B.one_sided_p_from_z([0.0, 1.6448536269514722])[1] == pytest.approx(0.05)
    assert 2 * B.one_sided_p_from_z(abs(z[0])) == pytest.approx(0.05)


def test_quantile_bins_balanced_and_tie_safe():
    v = np.array([1.0] * 7 + [2.0] * 6)                      # SYNTHETIC, heavy ties
    ids = np.array([f"g{i:02d}" for i in range(13)])
    b = B.quantile_bins(v, ids, 4)
    assert sorted(np.bincount(b).tolist()) in ([3, 3, 3, 4],) and b.min() == 0 and b.max() == 3
    perm = np.random.default_rng(1).permutation(13)
    b2 = B.quantile_bins(v[perm], ids[perm], 4)
    assert dict(zip(ids[perm], b2)) == dict(zip(ids, b))    # assignment depends on the gene, not on the row order
    assert (np.diff(v[np.argsort(b, kind="stable")]) >= 0).all()


def test_nested_cells_balance_order_invariance_and_errors():
    rng = np.random.default_rng(3)                           # SYNTHETIC
    df = pd.DataFrame({"id": [f"E{i:04d}" for i in range(1003)], "a": rng.normal(size=1003),
                       "b": rng.integers(0, 4, 1003).astype(float)})
    cell = B.nested_cells(df, ["a", "b"], [10, 5], "id")
    cnt = np.bincount(cell, minlength=50)
    assert len(cnt) == 50 and cnt.max() - cnt.min() <= 2 and cnt.sum() == 1003
    outer = cell // 5
    assert df.groupby(outer)["a"].max().iloc[:-1].to_numpy().max() <= df["a"].max()
    mx, mn = df.groupby(outer)["a"].max().to_numpy(), df.groupby(outer)["a"].min().to_numpy()
    assert (mx[:-1] <= mn[1:]).all()                         # outer bins are ordered intervals of a
    sh = df.sample(frac=1, random_state=5)
    assert dict(zip(sh["id"], B.nested_cells(sh, ["a", "b"], [10, 5], "id"))) == dict(zip(df["id"], cell))
    with pytest.raises(ValueError):
        B.nested_cells(df.assign(a=np.nan), ["a", "b"], [10, 5], "id")
    with pytest.raises(ValueError):
        B.nested_cells(df, ["a"], [10, 5], "id")


def test_van_elteren_single_stratum_equals_mann_whitney():
    rng = np.random.default_rng(11)                          # SYNTHETIC, with ties
    x = np.round(rng.normal(size=120), 1)
    g = (rng.random(120) < 0.3).astype(int)
    r = B.van_elteren(x, g, np.zeros(120, int))
    mw = st.mannwhitneyu(x[g == 1], x[g == 0], alternative="greater", method="asymptotic", use_continuity=False)
    assert r["p_one_sided"] == pytest.approx(mw.pvalue, rel=1e-10)
    assert r["theta"] == pytest.approx(mw.statistic / (g.sum() * (120 - g.sum())), rel=1e-12)


def test_van_elteren_matches_pairwise_brute_force_and_identity():
    rng = np.random.default_rng(12)                          # SYNTHETIC
    x = np.round(rng.normal(size=600), 2)
    g = (rng.random(600) < 0.1).astype(int)
    cell = rng.integers(0, 9, 600)
    cell[:20] = 99
    g[:20] = 0                                               # a cell without list genes: dropped and counted
    r = B.van_elteren(x, g, cell)
    th, z, used = _brute_van_elteren(x, g, cell)
    assert r["theta"] == pytest.approx(th, rel=1e-12) and r["z"] == pytest.approx(z, rel=1e-10)
    assert r["cells_used"] == used == 9 and r["cells_dropped"] == 1
    assert r["theta"] - 0.5 == pytest.approx((r["T"] - r["E_T"]) / r["sum_weights"], rel=1e-10)
    assert r["n_list"] == int(g[cell != 99].sum()) and r["n_comparison"] == int((1 - g[cell != 99]).sum())
    assert r["p_one_sided"] == pytest.approx(st.norm.sf(r["z"]))
    r2 = B.van_elteren(-x, g, cell)                          # reversing the statistic mirrors the effect
    assert r2["theta"] == pytest.approx(1 - r["theta"]) and r2["z"] == pytest.approx(-r["z"])
    with pytest.raises(ValueError):
        B.van_elteren(np.where(np.arange(600) == 5, np.nan, x), g, cell)


def test_van_elteren_null_moments_equal_exact_enumeration():
    x = np.array([0.1, 0.4, 0.4, 0.9, 1.3, 2.0, -0.5, 0.0, 0.0, 0.7, 1.1])   # SYNTHETIC, two cells, ties
    cell = np.array([0] * 6 + [1] * 5)
    g = np.array([1, 0, 1, 0, 0, 0, 1, 0, 0, 1, 0])
    r = B.van_elteren(x, g, cell)
    sc0 = st.rankdata(x[:6]) / 7
    sc1 = st.rankdata(x[6:]) / 6
    ts = [sc0[list(a)].sum() + sc1[list(b)].sum() for a in itertools.combinations(range(6), 2)
          for b in itertools.combinations(range(5), 2)]
    assert r["E_T"] == pytest.approx(np.mean(ts)) and r["var_T"] == pytest.approx(np.var(ts))
    exact = np.mean(np.array(ts) >= r["T"] - 1e-12)
    pp = B.permutation_p(x, g, cell, n_perm=40000, seed=SEED)
    assert pp["T_obs"] == pytest.approx(r["T"])
    assert abs(pp["p_perm_one_sided"] - exact) < 4 * math.sqrt(exact * (1 - exact) / 40000) + 1e-4


def test_permutation_p_deterministic_and_bounded():
    rng = np.random.default_rng(14)                          # SYNTHETIC
    x, g, cell = rng.normal(size=400), (rng.random(400) < 0.15).astype(int), rng.integers(0, 6, 400)
    a, b = B.permutation_p(x, g, cell, 2000, SEED), B.permutation_p(x, g, cell, 2000, SEED)
    assert a == b and 0 < a["p_perm_one_sided"] <= 1 and a["n_perm"] == 2000
    assert a["p_perm_one_sided"] == (1 + a["n_perm_ge"]) / 2001
    hi = B.permutation_p(np.where(g == 1, x + 50, x), g, cell, 2000, SEED)
    assert hi["n_perm_ge"] == 0 and hi["p_perm_one_sided"] == pytest.approx(1 / 2001)


def test_bootstrap_kernel_identity_and_determinism():
    rng = np.random.default_rng(15)                          # SYNTHETIC
    x1, x0 = np.round(rng.normal(size=5), 1), np.round(rng.normal(size=9), 1)
    h = (x1[:, None] > x0[None, :]) + 0.5 * (x1[:, None] == x0[None, :])
    c1, c0 = rng.multinomial(5, np.full(5, .2)), rng.multinomial(9, np.full(9, 1 / 9))
    b1, b0 = np.repeat(x1, c1), np.repeat(x0, c0)
    u = sum(float((a > b0).sum() + 0.5 * (a == b0).sum()) for a in b1)
    assert c1 @ h @ c0 == pytest.approx(u)                   # multinomial counts reproduce an explicit resample
    x, g, cell = rng.normal(size=900), (rng.random(900) < 0.1).astype(int), rng.integers(0, 8, 900)
    ci = B.bootstrap_theta_ci(x, g, cell, 500, SEED)
    assert ci == B.bootstrap_theta_ci(x, g, cell, 500, SEED) and ci[0] < ci[1]
    th = B.van_elteren(x, g, cell)["theta"]
    assert ci[0] - 0.05 < th < ci[1] + 0.05 and 0 <= ci[0] and ci[1] <= 1
    assert all(np.isnan(v) for v in B.bootstrap_theta_ci(x, np.zeros(900, int), cell, 10, SEED))


def test_type_one_error_and_power_on_synthetic_genes():
    """SYNTHETIC genes whose statistic depends on the matching covariate: the stratified test keeps its level when
    membership also depends on that covariate, and detects a planted shift."""
    rng = np.random.default_rng(SEED)
    rej = rej_shift = 0
    n_sim = 300
    for _ in range(n_sim):
        cov = rng.normal(size=2000)
        df = pd.DataFrame({"id": np.arange(2000), "c": cov})
        g = (rng.random(2000) < st.norm.cdf(cov - 1.6)).astype(int)
        x = rng.normal(size=2000)
        cell = B.nested_cells(df, ["c"], [20], "id")
        rej += B.van_elteren(x, g, cell)["p_one_sided"] < 0.05
        rej_shift += B.van_elteren(x + 0.5 * g, g, cell)["p_one_sided"] < 0.05
    lo, hi = st.binom.ppf([0.0005, 0.9995], n_sim, 0.05) / n_sim
    assert lo <= rej / n_sim <= hi
    assert rej_shift / n_sim > 0.9


def test_detectable_theta_formula():
    r = {"var_T": 4.0, "sum_weights": 50.0}
    assert B.detectable_theta(r) == pytest.approx(0.5 + (st.norm.isf(0.05) + st.norm.ppf(0.8)) * 2.0 / 50.0)
    assert B.detectable_theta(r, power=0.9) > B.detectable_theta(r) > 0.5


def test_mantel_haenszel_matches_statsmodels():
    rng = np.random.default_rng(16)                          # SYNTHETIC
    a, g, cell = (rng.random(1500) < 0.2).astype(int), (rng.random(1500) < 0.1).astype(int), rng.integers(0, 7, 1500)
    r = B.mantel_haenszel(a, g, cell)
    tabs = [np.array([[((a == 1) & (g == 1) & (cell == c)).sum(), ((a == 0) & (g == 1) & (cell == c)).sum()],
                      [((a == 1) & (g == 0) & (cell == c)).sum(), ((a == 0) & (g == 0) & (cell == c)).sum()]])
            for c in range(7)]
    stt = StratifiedTable(tabs)
    assert r["or_mh"] == pytest.approx(stt.oddsratio_pooled, rel=1e-10)
    lo, hi = stt.oddsratio_pooled_confint()
    assert r["ci_low"] == pytest.approx(lo, rel=1e-8) and r["ci_high"] == pytest.approx(hi, rel=1e-8)
    chi2 = stt.test_null_odds(correction=False).statistic
    assert r["z"] ** 2 == pytest.approx(chi2, rel=1e-8)
    assert r["k_list"] == int((a * g).sum()) and r["n_list"] == int(g.sum())


def test_ols_hc3_matches_statsmodels():
    rng = np.random.default_rng(17)                          # SYNTHETIC
    X = np.column_stack([np.ones(300), (rng.random(300) < 0.2).astype(float), rng.normal(size=(300, 2))])
    y = X @ np.array([0.1, 0.3, -0.2, 0.5]) + rng.normal(size=300) * (1 + X[:, 1])
    r = B.ols_hc3(y, X, 1)
    f = sm.OLS(y, X).fit(cov_type="HC3")
    assert r["beta"] == pytest.approx(f.params[1], rel=1e-10) and r["se_hc3"] == pytest.approx(f.bse[1], rel=1e-8)
    assert r["p_two_sided"] == pytest.approx(f.pvalues[1], rel=1e-6) and r["n"] == 300


def test_weighted_smd_removes_between_cell_imbalance():
    rng = np.random.default_rng(18)                          # SYNTHETIC: covariate is constant within cells
    cell = rng.integers(0, 5, 2000)
    g = (rng.random(2000) < 0.05 + 0.08 * cell).astype(int)
    v = cell.astype(float)
    r = B.weighted_smd(v, g, cell)
    assert r["smd_raw"] > 0.3 and abs(r["smd_matched"]) < 1e-12


# ============================================================================================ sources
def test_parse_gene_results_synthetic():
    recs = [{"gene_id": "ENSG00000000002.5", "gene_symbol": "B", "chrom": "1", "pos": 5, "Pvalue": "0.2",
             "Pvalue_Burden": 0.5, "Pvalue_SKAT": 0.4, "BETA_Burden": -1.0, "extra": 1},
            {"gene_id": "ENSG00000000001", "gene_symbol": "A", "chrom": "X", "pos": 9, "Pvalue": 0.9,
             "Pvalue_Burden": None, "Pvalue_SKAT": None, "BETA_Burden": None}]              # SYNTHETIC
    df = BS.parse_gene_results(recs)
    assert df["ensembl_gene_id"].tolist() == ["ENSG00000000001", "ENSG00000000002"]
    assert df["Pvalue"].tolist() == [0.9, 0.2] and np.isnan(df["Pvalue_Burden"].iloc[0])
    assert "extra" not in df.columns
    with pytest.raises(ValueError):
        BS.parse_gene_results([{k: v for k, v in recs[0].items() if k != "BETA_Burden"}])
    with pytest.raises(ValueError):
        BS.parse_gene_results([recs[0], dict(recs[0], gene_id="ENSG00000000002.7")])


def test_source_urls_and_fixed_records():
    assert BS.GENEBASS_API.startswith("https://main.genebass.org") and BS.FINNGEN_API.startswith("https://")
    for rec, mask in BS.PAIRS:
        u = BS.gene_url(rec, mask)
        assert "storage.googleapis.com" not in u and u.startswith("https://main.genebass.org/api/analysis/")
        assert (EXTERNAL / BS.gene_file(rec, mask)).exists()
    assert BS.RECORDS["M41_scoliosis"]["analysis_id"] == "icd_first_occurrence-131906-both_sexes--"
    assert [r for r, v in BS.RECORDS.items() if v["role"] == "primary"] == ["M41_scoliosis"]
    assert ("M41_scoliosis", "pLoF") in BS.PAIRS and len(BS.PAIRS) == 6 and len(set(BS.PAIRS)) == 6
    assert "%7C" in BS.gene_url("M41_scoliosis", "missense|LC")
    rec = BS.phenotype_records().set_index("record")
    assert set(rec.index) == set(BS.RECORDS) and (rec["n_cases"] > 0).all()
    assert "M41" in rec.loc["M41_scoliosis", "genebass_description"]
    assert "scoliosis" in rec.loc["M41_scoliosis", "genebass_description"].lower()


def test_calibration_records_follow_the_logged_rule():
    c = BS.calibration_records()
    ph = pd.DataFrame(json.loads((BS.CACHE / "genebass_phenotypes.json").read_text()))
    n0 = float(ph.loc[ph["analysis_id"] == BS.RECORDS["M41_scoliosis"]["analysis_id"], "n_cases"].iloc[0])
    elig = ph[(ph["trait_type"] == "icd_first_occurrence") & (ph["pheno_sex"] == "both_sexes")
              & ~ph["phenocode"].astype(str).isin(BS.CALIBRATION_EXCLUDED_FIELDS)]
    dist = (np.log(elig["n_cases"].astype(float) / n0)).abs()
    sel = elig["analysis_id"].isin(c["analysis_id"])
    assert len(c) == 40 == sel.sum() and c["analysis_id"].is_unique and c["icd10"].notna().all()
    assert dist[sel].max() <= dist[~sel].min()
    assert not set(c["phenocode"]) & set(BS.CALIBRATION_EXCLUDED_FIELDS)
    assert not c["icd10"].isin(["M40", "M41", "M43", "Q76"]).any()
    assert c.equals(BS.calibration_records())
    for code in c["phenocode"]:
        assert (EXTERNAL / BS.calibration_file(code)).exists()


def test_manifest_entries_match_cache_files():
    man = json.loads((RAW / "MANIFEST.json").read_text())
    mine = json.loads((RAW / "MANIFEST_m26_entries.json").read_text())
    names = [BS.gene_file(r, m) for r, m in BS.PAIRS] + [BS.calibration_file(c) for c in
                                                         BS.calibration_records()["phenocode"]] \
        + ["m26/genebass_phenotypes.json", "m26/genebass_gene_qc_pLoF.json", "m26/finngen_r12_lof.json",
           "m26/finngen_r12_phenos.json", "m26/opentargets_gene_burden_scoliosis.json"]
    assert len(names) == len(set(names))
    for name in names:
        e = mine[name]
        p = EXTERNAL / name
        assert man[name] == e and p.exists(), name
        assert F.sha256_file(p) == e["sha256"] and p.stat().st_size == e["bytes"], name
        assert "storage.googleapis.com" not in e["url"]
    assert all(k.startswith("m26/") for k in mine)


def test_design_was_logged_before_any_scoliosis_gene_level_download():
    """Pre-registration order, checked against the fetch manifest (not an empirical outcome)."""
    log = (REPO_ROOT / "CHANGELOG_m26.md").read_text()
    stamp = M26.DESIGN_LOGGED_UTC.replace("+00:00", "Z")
    assert stamp in log and M26.DESIGN_DRAFT_UTC.replace("+00:00", "Z") in log
    t_design = datetime.fromisoformat(M26.DESIGN_LOGGED_UTC)
    assert datetime.fromisoformat(M26.DESIGN_DRAFT_UTC) < t_design
    man = json.loads((RAW / "MANIFEST.json").read_text())
    for rec, mask in BS.PAIRS:
        assert datetime.fromisoformat(man[BS.gene_file(rec, mask)]["retrieved_utc"]) > t_design
    for code in BS.calibration_records()["phenocode"]:
        assert datetime.fromisoformat(man[BS.calibration_file(code)]["retrieved_utc"]) > t_design
    assert "POST HOC" in log and "Deviations" in log


def test_no_skeletal_lineage_scores_are_used():
    """Stopping rule R2: the M26 code does not read cell-type specificity scores."""
    for mod in ("m26.py", "burden.py", "burden_sources.py"):
        src = (REPO_ROOT / "src" / "amc_sc" / mod).read_text().lower()
        assert "chondrocyte" not in src and "osteoblast" not in src and "m8_" not in src


# ============================================================================================ synthetic end to end
def _synthetic_inputs(n=6000, n_amc=300, shift=0.0, seed=7):
    """SYNTHETIC gene universe in the layouts the runner reads (never written to results/)."""
    rng = np.random.default_rng(seed)
    ids = [f"ENSG{i:011d}" for i in range(n)]
    cds = rng.integers(300, 20000, n)
    loeuf = rng.uniform(0.05, 1.9, n)
    in_a = np.zeros(n, bool)
    in_a[rng.choice(n, n_amc, replace=False, p=cds / cds.sum())] = True       # longer genes more often in the list
    z = rng.normal(size=n) + 0.0001 * (cds - cds.mean()) / cds.std() + shift * in_a
    p = 2 * st.norm.sf(np.abs(z))
    long = pd.DataFrame({"record": "M41_scoliosis", "mask": "pLoF", "ensembl_gene_id": ids, "gene_symbol": ids,
                         "chrom": "1", "pos": 1, "Pvalue": p, "Pvalue_Burden": p, "Pvalue_SKAT": p,
                         "BETA_Burden": np.sign(z)})
    long["z_signed"] = B.signed_z(long["Pvalue_Burden"], long["BETA_Burden"])
    harm = pd.DataFrame({"ensembl_gene_id": np.array(ids)[in_a], "hgnc_id": [f"HGNC:{i}" for i in range(n_amc)],
                         "approved_symbol": np.array(ids)[in_a], "in_A": True, "in_S": False, "partition": "amc_only"})
    g2 = pd.DataFrame({"ensembl_gene_id": ids, "cds_length": cds, "LOEUF": loeuf})
    qc = pd.DataFrame({"ensembl_gene_id": ids, "CAF": rng.uniform(1e-5, 1e-3, n), "keep_gene_coverage": True,
                       "keep_gene_n_var": True, "keep_gene_burden": True})
    return long, harm, g2, qc


def test_code_path_on_synthetic_fixture_and_outcome_rules():
    recs = pd.DataFrame({"record": ["M41_scoliosis"], "n_cases": [2500]})
    out = {}
    for tag, kw in (("null", {}), ("shift", {"shift": 0.6}), ("small_list", {"n_amc": 120}), ("small_universe", {"n": 3000})):
        long, harm, g2, qc = _synthetic_inputs(**kw)
        f = M26.gene_frame(long, "M41_scoliosis", harm, g2, qc)
        assert f["ensembl_gene_id"].is_unique and int(f["in_A"].sum()) == len(harm)
        row = pd.Series(M26.matched_test(f, "z_pLoF", perm=True))
        out[tag] = (M26.primary_json(row, recs, None), row)
    for tag in ("null", "shift"):
        p, row = out[tag]
        assert p["outcome"] in ("supported", "not supported") and p["reason_if_not_assessable"] is None
        assert p["outcome"] == ("supported" if (p["p_value"] < 0.05 and p["effect"] > 0.5) else "not supported")
        assert p["ci95"][0] <= p["effect"] <= p["ci95"][1] and p["n_total"] == row["n_list"] + row["n_comparison"]
        assert abs(row["p_perm_one_sided"] - row["p_one_sided"]) < 0.05
    assert out["shift"][0]["outcome"] == "supported" and out["shift"][0]["effect"] > out["null"][0]["effect"]
    for tag in ("small_list", "small_universe"):
        p, _ = out[tag]
        assert p["outcome"] == "not assessable" and p["p_value"] is None and p["effect"] is None
        assert p["reason_if_not_assessable"]
    long, harm, g2, qc = _synthetic_inputs()
    f = M26.gene_frame(long, "M41_scoliosis", harm, g2, qc)
    few = M26.primary_json(pd.Series(M26.matched_test(f, "z_pLoF", perm=True)),
                           pd.DataFrame({"record": ["M41_scoliosis"], "n_cases": [999]}), None)
    assert few["outcome"] == "not assessable" and "999" in few["reason_if_not_assessable"]
    assert not any("synthetic" in p.name.lower() for p in OUT.iterdir())


def test_analysis_set_excludes_other_list_genes_synthetic():
    long, harm, g2, qc = _synthetic_inputs(n=4000, n_amc=200)                  # SYNTHETIC
    extra = pd.DataFrame({"ensembl_gene_id": [g for g in long["ensembl_gene_id"] if g not in
                                              set(harm["ensembl_gene_id"])][:300]})
    extra = extra.assign(hgnc_id=[f"HGNC:9{i}" for i in range(300)], approved_symbol="s", in_A=False, in_S=True,
                         partition="scoliosis_only")
    harm2 = pd.concat([harm, extra], ignore_index=True)
    f = M26.gene_frame(long, "M41_scoliosis", harm2, g2, qc)
    d = M26.analysis_set(f, "z_pLoF", "AMC")
    assert set(d["partition"]) == {"amc_only", "none"} and int(d["g"].sum()) == 200 and len(d) == 4000 - 300
    d2 = M26.analysis_set(f, "z_pLoF", "AMC", keep_scoliosis_only=True)
    assert len(d2) == 4000 and int(d2["g"].sum()) == 200
    d3 = M26.analysis_set(f, "z_pLoF", "scoliosis-only")
    assert int(d3["g"].sum()) == 300 and set(d3["partition"]) == {"scoliosis_only", "none"}
    w = M26.wide_statistics(pd.concat([long, long.assign(mask="missense|LC")]), "M41_scoliosis")
    assert np.allclose(w["z_stouffer"], (w["z_pLoF"] + w["z_missense_LC"]) / math.sqrt(2))


# ============================================================================================ runner on the real cache
def test_runner_is_offline_and_byte_reproducible(run_offline):
    _, h1, h2 = run_offline
    assert h1 == h2
    assert sorted(p.name for p in OUT.iterdir() if not p.name.startswith(".")) == sorted(RESULT_FILES)
    assert str(M26.GENE_BURDEN_FILE.relative_to(REPO_ROOT)) in h1


def test_primary_record_schema_and_internal_consistency(res):
    p = json.loads((OUT / "m26_primary_test.json").read_text())
    assert all(k in p for k in PRIMARY_KEYS)
    assert p["step"] == "M26" and p["covariate_adjusted"] is True and isinstance(p["caveats"], list) and p["caveats"]
    assert p["outcome"] in ("supported", "not supported", "not assessable")
    assert p["design_logged_utc"] == M26.DESIGN_LOGGED_UTC
    t = pd.read_csv(OUT / "matched_tests.csv").set_index("analysis")
    assert (t["role"] == "PRIMARY").sum() == 1 and t.loc["primary", "role"] == "PRIMARY"
    row = t.loc["primary"]
    assert p["n_total"] == row["n_list"] + row["n_comparison"] == sum(p["n_by_group"].values())
    if p["outcome"] == "not assessable":
        assert p["p_value"] is None and p["reason_if_not_assessable"]
    else:
        assert p["reason_if_not_assessable"] is None
        assert p["p_value"] == pytest.approx(row["p_one_sided"], rel=1e-8)
        assert p["effect"] == pytest.approx(row["theta"], rel=1e-8)
        assert p["ci95"][0] <= p["effect"] <= p["ci95"][1]
        assert p["outcome"] == ("supported" if (p["p_value"] < 0.05 and p["effect"] > 0.5) else "not supported")
        assert p["n_total"] >= M26.MIN_UNIVERSE and row["n_list"] >= M26.MIN_AMC and p["n_cases"] >= M26.MIN_CASES
        assert p["p_value_permutation_check"] == pytest.approx(row["p_perm_one_sided"])
        assert row["p_perm_one_sided"] == pytest.approx((1 + row["n_perm_ge"]) / (row["n_perm"] + 1), rel=1e-9)
    assert "one-sided" in p["p_value_sidedness"] and "POST HOC" in p["p_value_posthoc_calibrated"]["label"]
    assert any("not 'no scoliosis'" in c for c in p["caveats"])


def test_primary_equals_independent_recomputation(res, real):
    harm, g2, raw = real
    d = _independent_primary_set(harm, g2, raw)
    th, z, used = _brute_van_elteren(d["z"].to_numpy(), d["g"].to_numpy(), d["cell"].to_numpy())
    row = pd.read_csv(OUT / "matched_tests.csv").set_index("analysis").loc["primary"]
    assert row["theta"] == pytest.approx(th, rel=1e-9) and row["z"] == pytest.approx(z, rel=1e-8)
    assert row["cells_used"] == used and row["cells_used"] + row["cells_dropped"] == 50
    usable = d.groupby("cell")["g"].transform(lambda s: 0 < s.sum() < len(s))
    assert row["n_list"] == int(d.loc[usable, "g"].sum()) and row["n_comparison"] == int((1 - d.loc[usable, "g"]).sum())
    anylist = set(harm["ensembl_gene_id"].dropna())
    assert not (set(d.loc[d["g"] == 0, "gene_id"]) & anylist)          # comparison genes are in no Latypova list
    assert set(d.loc[d["g"] == 1, "gene_id"]) <= set(harm.loc[harm["in_A"], "ensembl_gene_id"])
    assert row["p_one_sided"] == pytest.approx(st.norm.sf(z), rel=1e-7)


def test_gene_burden_table_schema_and_signed_z(res):
    g = pd.read_parquet(M26.GENE_BURDEN_FILE)
    assert list(g.columns) == ["record", "mask", "ensembl_gene_id", "gene_symbol", "chrom", "pos", "Pvalue",
                               "Pvalue_Burden", "Pvalue_SKAT", "BETA_Burden", "z_signed"]
    assert not g.duplicated(["record", "mask", "ensembl_gene_id"]).any()
    assert set(map(tuple, g[["record", "mask"]].drop_duplicates().to_numpy())) == set(BS.PAIRS)
    assert g["ensembl_gene_id"].str.fullmatch(r"ENSG\d{11}").all()
    ok = g["Pvalue_Burden"].notna() & g["BETA_Burden"].notna()
    assert g.loc[ok, "z_signed"].notna().all() and g.loc[~ok, "z_signed"].isna().all()
    assert np.isfinite(g.loc[ok, "z_signed"]).all()
    assert ((g.loc[ok, "Pvalue_Burden"] >= 0) & (g.loc[ok, "Pvalue_Burden"] <= 1)).all()
    nz = ok & (g["z_signed"] != 0)
    assert (np.sign(g.loc[nz, "z_signed"]) == np.sign(g.loc[nz, "BETA_Burden"])).all()
    assert np.allclose(np.abs(g.loc[ok, "z_signed"]),
                       st.norm.isf(np.clip(g.loc[ok, "Pvalue_Burden"], B.P_MIN, B.P_MAX) / 2))


def test_counts_funnel_and_id_joins(res):
    c = pd.read_csv(OUT / "analysis_set_counts.csv")
    assert len(c) == len(BS.PAIRS)
    assert (c["genes_returned"] >= c["with_burden_statistic"]).all()
    assert (c["with_burden_statistic"] == c["with_statistic_and_constraint"] + c["lost_no_constraint"]).all()
    assert (c["amc_genes_in_list"] == 441).all() and (c["amc_returned"] <= 441).all()
    assert (c["amc_in_analysis_set"] == c["intersection_in_analysis_set"] + c["amc_only_in_analysis_set"]).all()
    assert (c["with_statistic_and_constraint"] == c["amc_in_analysis_set"] + c["scoliosis_only_in_analysis_set"]
            + c["comparison_in_analysis_set"]).all()
    harm = pd.read_parquet(PROCESSED / "harmonized_gene_sets.parquet").set_index("hgnc_id")
    lg = pd.read_csv(OUT / "list_gene_burden.csv")
    assert lg["hgnc_id"].is_unique and lg["hgnc_id"].isin(harm.index).all() and lg["ensembl_gene_id"].is_unique
    assert (harm.loc[lg["hgnc_id"], "ensembl_gene_id"].to_numpy() == lg["ensembl_gene_id"].to_numpy()).all()
    assert (harm.loc[lg["hgnc_id"], "partition"].to_numpy() == lg["partition"].to_numpy()).all()
    assert len(lg) <= 1116


def test_matched_tests_table_invariants(res):
    t = pd.read_csv(OUT / "matched_tests.csv")
    need = {"primary", "mask_missense_LC", "mask_stouffer", "mask_synonymous_negative_control",
            "stat_unsigned_burden_p", "stat_skato_p", "record_M40", "record_Q76", "record_selfreport", "grid_5x5",
            "grid_10x10", "grid_20x5", "grid_10x5x3_with_CAF", "qc_flag_filter", "scoliosis_only_kept_in_comparison",
            "group_intersection", "group_amc_only", "group_scoliosis_only", "group_scoliosis_list"}
    assert set(t["analysis"]) == need and t["analysis"].is_unique
    assert t["theta"].between(0, 1).all() and t["p_one_sided"].between(0, 1).all()
    assert (t["ci_low"] <= t["ci_high"]).all() and (t["detectable_theta_80"] > 0.5).all()
    assert np.allclose(t["theta"] - 0.5, (t["T"] - t["E_T"]) / t["sum_weights"])
    assert np.allclose(t["p_one_sided"], st.norm.sf(t["z"]))
    cap = {"AMC": 441, "intersection": 229, "AMC-only": 212, "scoliosis-only": 675, "scoliosis list (in_S)": 904}
    assert all(r["n_list"] <= cap[r["list_group"]] for _, r in t.iterrows())
    s = t.set_index("analysis")
    for a, ncell in (("primary", 50), ("grid_5x5", 25), ("grid_10x10", 100), ("grid_20x5", 100),
                     ("grid_10x5x3_with_CAF", 150)):
        assert s.loc[a, "cells_used"] + s.loc[a, "cells_dropped"] == ncell
    assert s.loc["qc_flag_filter", "n_list"] <= s.loc["primary", "n_list"]
    assert s.loc["scoliosis_only_kept_in_comparison", "n_comparison"] >= s.loc["primary", "n_comparison"]
    assert t["n_perm"].notna().sum() == 1


def test_partition_contrast_recomputed_and_reported_both_ways(res, real):
    harm, g2, raw = real
    t = pd.read_csv(OUT / "intersection_vs_amc_only.csv")
    assert len(t) == 6 and set(t["model"]) == {"adjusted (M0 covariates)", "unadjusted"}
    assert (t["ci_low"] <= t["or_per_sd"]).all() and (t["or_per_sd"] <= t["ci_high"]).all()
    assert (t["n"] == t["n_intersection"] + t["n_amc_only"]).all() and (t["n_amc_genes"] == 441).all()
    cov = pd.read_parquet(PROCESSED / "gene_covariates.parquet")
    r = raw.copy()
    r["z"] = np.sign(pd.to_numeric(r["BETA_Burden"])) * st.norm.isf(pd.to_numeric(r["Pvalue_Burden"]).clip(1e-300, 1 - 1e-16) / 2)
    a = cov[cov["in_A"]].merge(r[["gene_id", "z"]], left_on="ensembl_gene_id", right_on="gene_id").dropna(subset=["z"])
    d = M0.design(a)
    x = (d["z"] - d["z"].mean()) / d["z"].std(ddof=0)
    fit = S.firth_logistic(d[["const"] + M0.COVARS].assign(x=x), d["in_S"].to_numpy(float), test=["x"]) \
        .set_index("term").loc["x"]
    row = t[(t["statistic"] == "signed burden z, pLoF") & (t["model"] == "adjusted (M0 covariates)")].iloc[0]
    assert row["n"] == len(d) and row["or_per_sd"] == pytest.approx(math.exp(fit["beta"]), rel=1e-8)
    assert row["p_two_sided_plrt"] == pytest.approx(fit["p_plrt"], rel=1e-8)


def test_tail_and_regression_recomputed(res, real):
    harm, g2, raw = real
    d = _independent_primary_set(harm, g2, raw)
    tail = pd.read_csv(OUT / "tail_enrichment.csv").set_index("threshold")
    usable = d.groupby("cell")["g"].transform(lambda s: 0 < s.sum() < len(s)).to_numpy()
    du = d[usable]
    for thr in (0.05, 0.01):
        dd = du.assign(flag=(st.norm.sf(du["z"]) < thr).astype(int))
        tabs = [np.array([[((sub["flag"] == 1) & (sub["g"] == 1)).sum(), ((sub["flag"] == 0) & (sub["g"] == 1)).sum()],
                          [((sub["flag"] == 1) & (sub["g"] == 0)).sum(), ((sub["flag"] == 0) & (sub["g"] == 0)).sum()]])
                for _, sub in dd.groupby("cell")]
        assert tail.loc[thr, "or_mh"] == pytest.approx(StratifiedTable(tabs).oddsratio_pooled, rel=1e-8)
        assert tail.loc[thr, "k_list"] == int(((st.norm.sf(du["z"]) < thr) & (du["g"] == 1)).sum())
    reg = pd.read_csv(OUT / "regression.csv")
    row = reg[(reg["statistic"] == "signed burden z, pLoF") & reg["model"].str.startswith("adjusted")].iloc[0]
    X = np.column_stack([np.ones(len(d)), d["g"], (d["lc"] - d["lc"].mean()) / d["lc"].std(ddof=0),
                         (d["LOEUF"] - d["LOEUF"].mean()) / d["LOEUF"].std(ddof=0)])
    f = sm.OLS(d["z"].to_numpy(), X).fit(cov_type="HC3")
    assert row["n"] == len(d) and row["beta"] == pytest.approx(f.params[1], rel=1e-8)
    assert row["se_hc3"] == pytest.approx(f.bse[1], rel=1e-6)
    assert len(reg) == 4 and set(reg["model"].str.split(":").str[0]) == {"adjusted", "unadjusted"}


def test_posthoc_tables_are_labelled_and_summaries_recompute(res):
    cal = pd.read_csv(OUT / "posthoc_phenotype_calibration.csv")
    assert len(cal) == 40 and (cal["label"] == "POST HOC").all() and cal["analysis_id"].is_unique
    assert set(cal["analysis_id"]) == set(BS.calibration_records()["analysis_id"])
    assert cal["theta"].between(0, 1).all() and (cal["ci_low"] <= cal["ci_high"]).all()
    s = json.loads((OUT / "m26_summary.json").read_text())["posthoc_phenotype_calibration"]
    prim = json.loads((OUT / "m26_primary_test.json").read_text())
    assert s == prim["posthoc_phenotype_calibration"] and s["label"] == "POST HOC"
    a = s["all_40_records"]
    th0 = s["theta_primary_M41"]
    assert a["n_records"] == 40 and a["theta_mean"] == pytest.approx(cal["theta"].mean(), rel=1e-9)
    assert a["theta_sd"] == pytest.approx(cal["theta"].std(ddof=1), rel=1e-8)
    assert a["n_records_theta_ge_primary"] == int((cal["theta"] >= th0).sum())
    assert a["empirical_p_one_sided"] == pytest.approx((1 + a["n_records_theta_ge_primary"]) / 41)
    zc = (th0 - cal["theta"].mean()) / math.sqrt(s["null_se_theta_primary"] ** 2 + cal["theta"].var(ddof=1) / 40)
    assert a["centre_shifted_p_one_sided"] == pytest.approx(st.norm.sf(zc), rel=1e-7)
    t = pd.read_csv(OUT / "matched_tests.csv").set_index("analysis").loc["primary"]
    assert s["null_se_theta_primary"] == pytest.approx(math.sqrt(t["var_T"]) / t["sum_weights"], rel=1e-9)
    b = s["excluding_chapters_M_Q_G"]
    sub = cal[~cal["icd_chapter_letter"].isin(["M", "Q", "G"])]
    assert b["n_records"] == len(sub) and b["theta_mean"] == pytest.approx(sub["theta"].mean(), rel=1e-9)
    assert prim["p_value_posthoc_calibrated"]["empirical_40_control_records"] == a["empirical_p_one_sided"]
    ph = pd.read_csv(OUT / "posthoc_carrier_frequency_matching.csv")
    assert len(ph) == 8 and (ph["label"] == "POST HOC").sum() == 6
    assert ph.iloc[0]["theta"] == pytest.approx(t["theta"], rel=1e-9)
    assert ph["share_positive_estimate_list"].between(0, 1).all() and (ph["positive_estimate_or_mh"] > 0).all()


def test_exploratory_tables_are_labelled_and_thresholds_recompute(res):
    top = pd.read_csv(OUT / "top_genes_exploratory.csv")
    assert (top["label"] == "EXPLORATORY").all() and set(top["mask"]) == {"pLoF", "missense|LC"}
    assert (top.groupby(["mask", "scope"]).size() == 15).all()
    assert all(sub["p_burden"].is_monotonic_increasing for _, sub in top.groupby(["mask", "scope"]))
    lg = pd.read_csv(OUT / "list_gene_burden.csv")
    meta = json.loads((OUT / "m26_summary.json").read_text())["exploratory_gene_level"]
    amc = lg[lg["in_A"] & lg["p_burden_pLoF"].notna()]
    m = meta["pLoF"]
    assert m["amc_genes_tested"] == len(amc) and m["bonferroni_amc_genes"] == pytest.approx(0.05 / len(amc))
    assert m["bonferroni_all_genes"] == pytest.approx(0.05 / m["genes_tested"])
    assert np.allclose(amc["bh_q_amc_genes_pLoF"], S.bh_fdr(amc["p_burden_pLoF"].to_numpy(float)))
    assert m["min_p_amc_genes"] == pytest.approx(amc["p_burden_pLoF"].min())
    assert m["n_amc_genes_below_bonferroni_amc"] == int((amc["p_burden_pLoF"] < 0.05 / len(amc)).sum())
    look = pd.read_csv(OUT / "external_lookups_exploratory.csv")
    assert look["label"].str.startswith("EXPLORATORY").all()
    fin = look[look["source"].str.startswith("FinnGen")]
    lof = BS.load_finngen_lof()
    assert len(fin) == int((lof["pheno"] == BS.FINNGEN_ENDPOINT).sum()) and (fin["p_value"] < 0.001).all()
    hg = pd.read_csv(EXTERNAL / "hgnc" / "hgnc_complete_set.txt", sep="\t", low_memory=False, usecols=["hgnc_id", "symbol"])
    sym = hg.set_index("symbol")["hgnc_id"]
    mapped = fin.dropna(subset=["hgnc_id"])
    assert (sym.loc[mapped["gene_symbol_source"]].to_numpy() == mapped["hgnc_id"].to_numpy()).all()
    ot = json.loads(M26.OT_FILE.read_text())
    assert int(look["source"].str.startswith("Open Targets").sum()) == len(ot["rows"])


def test_access_log_and_balance_tables(res):
    acc = pd.read_csv(OUT / "access_log.csv")
    assert list(acc.columns) == ["source", "host", "url_or_query", "first_probe_utc", "first_response",
                                 "access_request", "what_was_returned", "serves_all_tested_genes", "use_in_m26"]
    hosts = set(acc["host"])
    assert {"main.genebass.org", "azphewas.com", "r12.finngen.fi", "storage.googleapis.com"} <= hosts
    gcs = acc[acc["host"] == "storage.googleapis.com"].iloc[0]
    assert gcs["first_response"] == "not probed" and gcs["use_in_m26"] == "not used"
    assert acc["use_in_m26"].str.contains("PRIMARY").sum() == 1
    assert acc.equals(pd.read_csv(M26.ACCESS_LOG_FILE))
    bal = pd.read_csv(OUT / "covariate_balance.csv").set_index("covariate")
    assert set(bal.index) == {"log10_cds", "LOEUF", "log10_caf"} and bal["used_for_matching"].sum() == 2
    assert np.isfinite(bal[["smd_raw", "smd_matched"]].to_numpy()).all()
    rec = pd.read_csv(OUT / "phenotype_records.csv")
    assert (rec["role"] == "primary").sum() == 1 and len(rec) == 4


def test_results_hold_no_synthetic_data(res):
    for p in OUT.iterdir():
        if p.suffix in (".csv", ".json"):
            assert "SYNTHETIC" not in p.read_text()
