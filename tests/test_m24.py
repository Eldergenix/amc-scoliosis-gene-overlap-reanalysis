"""Gate tests for M24 (RNA re-analysis and signature reversal).

Tests assert invariants, schemas, numerical correctness against brute force or analytic values, and
reproducibility.  They never assert an empirical outcome.  Every fixture built inside this file is SYNTHETIC and is
never written to results/.
"""
import gzip
import hashlib
import itertools
import json
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy import special, stats

from amc_sc import PROCESSED, RAW, RESULTS
from amc_sc import dexpr as DX
from amc_sc import m24 as M
from amc_sc import m24_registry as RG
from amc_sc import m24_signatures as SG
from amc_sc import m24_sources as S
from amc_sc import reversal as RV

OUT = RESULTS / "m24"


# ====================================================================== differential expression (SYNTHETIC data)
def _synthetic_counts(seed=0, genes=400, n=8):
    rng = np.random.default_rng(seed)                       # SYNTHETIC
    mu = rng.gamma(2.0, 200.0, genes)[:, None] * rng.uniform(0.6, 1.6, n)[None, :]
    return rng.poisson(mu).astype(float)


def test_bh_matches_statsmodels_and_keeps_nan():
    from statsmodels.stats.multitest import multipletests
    rng = np.random.default_rng(1)                          # SYNTHETIC
    p = rng.uniform(size=200)
    assert np.allclose(DX.bh(p), multipletests(p, method="fdr_bh")[1])
    q = DX.bh(np.array([0.01, np.nan, 0.04]))
    assert np.isnan(q[1]) and np.allclose(q[[0, 2]], [0.02, 0.04])


def test_tmm_factors_geometric_mean_one_and_scale_invariance():
    c = _synthetic_counts()
    f = DX.tmm_factors(c)
    assert f.shape == (c.shape[1],) and np.all(f > 0)
    assert np.isclose(np.exp(np.mean(np.log(f))), 1.0)
    same = np.tile(c[:, [0]], (1, 4)) * np.array([1.0, 2.0, 3.0, 4.0])     # identical composition, other depth
    assert np.allclose(DX.tmm_factors(same), 1.0)


def test_tmm_detects_composition_bias():
    rng = np.random.default_rng(2)                          # SYNTHETIC
    base = rng.gamma(2.0, 300.0, 1000)
    a = np.column_stack([base, base, base, base]).copy()
    a[:50, 3] *= 30.0                                       # 50 genes strongly up in sample 4 only
    f = DX.tmm_factors(a)
    # the trimmed mean ignores the 50 genes; the effective library of sample 4 must be scaled down relative to raw
    assert f[3] < f[0] and np.isclose(f[0], f[1]) and np.isclose(f[1], f[2])
    eff = a.sum(0) * f
    assert np.allclose(a[60:, 3] / eff[3], a[60:, 0] / eff[0], rtol=1e-6)


def test_lm_fit_unweighted_matches_lstsq():
    rng = np.random.default_rng(3)                          # SYNTHETIC
    x, c = DX.design_groups(["a"] * 4 + ["b"] * 5, "a", "b")
    y = rng.normal(size=(30, 9))
    fit = DX.lm_fit(y, x)
    beta = np.linalg.lstsq(x, y.T, rcond=None)[0].T
    assert np.allclose(fit["coef"], beta)
    resid = y - beta @ x.T
    assert np.allclose(fit["sigma2"], (resid ** 2).sum(1) / (9 - 2)) and fit["df_residual"] == 7
    assert np.allclose(fit["coef"] @ c, y[:, :4].mean(1) - y[:, 4:].mean(1))


def test_lm_fit_weighted_matches_statsmodels_wls():
    import statsmodels.api as sm
    rng = np.random.default_rng(4)                          # SYNTHETIC
    x, _ = DX.design_groups(list("aabbab"), "a", "b", block=list("112233"))
    y = rng.normal(size=(12, 6))
    w = rng.uniform(0.5, 3.0, size=(12, 6))
    fit = DX.lm_fit(y, x, w)
    for g in range(12):
        ref = sm.WLS(y[g], x, weights=w[g]).fit()
        assert np.allclose(fit["coef"][g], ref.params)
        assert np.isclose(fit["sigma2"][g], ref.scale)
        assert np.allclose(fit["cov_unscaled"][g], ref.normalized_cov_params)


def test_lm_fit_rejects_rank_deficient_design():
    x = np.column_stack([np.ones(4), np.ones(4)])
    with pytest.raises(ValueError):
        DX.lm_fit(np.zeros((2, 4)), x)


def test_paired_design_equals_mean_of_within_pair_differences():
    rng = np.random.default_rng(5)                          # SYNTHETIC
    y = rng.normal(size=(20, 10))
    group = ["t", "c"] * 5
    block = [f"p{i // 2}" for i in range(10)]
    x, c = DX.design_groups(group, "t", "c", block)
    fit = DX.lm_fit(y, x)
    diff = y[:, 0::2] - y[:, 1::2]
    assert np.allclose(fit["coef"] @ c, diff.mean(1))
    eb = DX.ebayes(fit, c)
    # ordinary paired t recovered from the unmoderated variance
    t_ord = (fit["coef"] @ c) / (np.sqrt(fit["sigma2"]) * eb["stdev_unscaled"])
    assert np.allclose(t_ord, stats.ttest_rel(y[:, 0::2], y[:, 1::2], axis=1).statistic)


def test_trigamma_inverse():
    x = np.array([0.01, 0.3, 2.0, 50.0])
    assert np.allclose(special.polygamma(1, DX._trigamma_inverse(x)), x, rtol=1e-6)


def test_fit_f_dist_recovers_prior():
    rng = np.random.default_rng(6)                          # SYNTHETIC: s2 ~ s0^2 * F(df, d0)
    df, d0, s02 = 6, 8.0, 0.25
    s2 = s02 * rng.f(df, d0, size=200_000)
    est_s02, est_d0 = DX.fit_f_dist(s2, df)
    assert abs(est_d0 - d0) / d0 < 0.05 and abs(est_s02 - s02) / s02 < 0.05


def test_fit_f_dist_equal_variances_gives_infinite_prior():
    rng = np.random.default_rng(7)                          # SYNTHETIC: no variance heterogeneity between genes
    s2 = 2.0 * rng.chisquare(5, size=50_000) / 5
    s02, d0 = DX.fit_f_dist(s2, 5)
    assert d0 > 200 or np.isinf(d0)
    assert abs(s02 - 2.0) < 0.05


def test_ebayes_formula_and_limits():
    rng = np.random.default_rng(8)                          # SYNTHETIC
    x, c = DX.design_groups(["a"] * 3 + ["b"] * 3, "a", "b")
    sd = np.sqrt(0.5 * rng.f(4, 6, size=3000))
    y = rng.normal(size=(3000, 6)) * sd[:, None]
    fit = DX.lm_fit(y, x)
    eb = DX.ebayes(fit, c)
    d0, s02 = eb["df_prior"], eb["s2_prior"]
    post = (d0 * s02 + 4 * fit["sigma2"]) / (d0 + 4)
    assert np.allclose(eb["s2_post"], post)
    assert np.allclose(eb["t"], eb["logfc"] / np.sqrt(post) / np.sqrt(2 / 3))
    assert np.allclose(eb["p"], 2 * stats.t.sf(np.abs(eb["t"]), 4 + d0))
    assert np.all((eb["q"] >= eb["p"] - 1e-12) & (eb["q"] <= 1))
    # shrinkage: posterior variances lie between the gene variance and the prior
    lo, hi = np.minimum(fit["sigma2"], s02), np.maximum(fit["sigma2"], s02)
    assert np.all((post >= lo - 1e-12) & (post <= hi + 1e-12))
    # null data: p-values roughly uniform (calibration of the implementation, not an empirical result)
    assert 0.03 < (eb["p"] < 0.05).mean() < 0.07


def test_voom_weights_shape_and_trend():
    c = _synthetic_counts(seed=9, genes=1500)
    c[:500] = np.random.default_rng(9).poisson(8.0, size=(500, c.shape[1]))     # SYNTHETIC low-count genes
    x, _ = DX.design_groups(["a"] * 4 + ["b"] * 4, "a", "b")
    y, w, trend = DX.voom_weights(c, x, DX.tmm_factors(c))
    assert y.shape == c.shape == w.shape and np.all(np.isfinite(w)) and np.all(w > 0)
    lib = c.sum(0) * DX.tmm_factors(c)
    assert np.allclose(y, np.log2((c + 0.5) / (lib + 1) * 1e6))
    # Poisson counts: the variance of log-CPM falls with the count, so precision weights must rise
    assert np.median(w[500:]) > np.median(w[:500])
    assert np.all(np.diff(trend["x"]) > 0)


def test_filter_expressed_and_cpm():
    c = np.array([[0, 0, 0, 10.0], [5, 5, 5, 5.0], [100, 100, 100, 100.0]])
    assert np.allclose(DX.cpm(c).sum(0), 1e6)
    assert DX.filter_expressed(c, 5.0, 2).tolist() == [False, True, True]


def test_sample_qc_flags_scrambled_sample():
    rng = np.random.default_rng(10)                         # SYNTHETIC
    base = rng.normal(8, 2, size=2000)
    x = base[:, None] + rng.normal(0, 0.3, size=(2000, 10))
    x[:, 4] = rng.permutation(x[:, 4])                      # one sample with its rows out of order
    qc = DX.sample_qc(x)
    assert qc["outlier"].tolist() == [i == 4 for i in range(10)]
    assert np.allclose(qc["corr"], qc["corr"].T) and np.allclose(np.diag(qc["corr"]), 1.0)


def test_differential_expression_end_to_end_synthetic():
    rng = np.random.default_rng(11)                         # SYNTHETIC counts with 20 genes shifted 4-fold
    mu = rng.gamma(2.0, 300.0, 600)[:, None] * np.ones((1, 10))
    mu[:20, :5] *= 4.0
    counts = pd.DataFrame(rng.poisson(mu).astype(float), index=[f"g{i}" for i in range(600)],
                          columns=[f"s{i}" for i in range(10)])
    c = SG.Contrast("SYNTHETIC", "x", "H", "human", "t", "counts", "entrez", counts, ["a"] * 5 + ["b"] * 5, "a", "b")
    sig, rec = SG.differential_expression(c)
    assert rec["n_genes_tested"] == len(sig) and set(sig.columns) >= {"source_gene_id", "logfc", "statistic", "p", "q"}
    top = sig.set_index("source_gene_id").loc[[f"g{i}" for i in range(20)]]
    assert np.all(top["logfc"] > 1.0) and np.all(top["statistic"] > 0)
    assert np.sign(sig["logfc"]).equals(np.sign(sig["statistic"]))


# =========================================================================================== readers (SYNTHETIC files)
def _write_xlsx(path: Path) -> None:
    """SYNTHETIC minimal workbook: shared strings, inline string, numbers, a gap in a row."""
    ns = 'xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"'
    sheet = (f'<worksheet {ns}><sheetData>'
             '<row r="1"><c r="A1" t="s"><v>0</v></c><c r="B1" t="s"><v>1</v></c><c r="C1" t="inlineStr"><is><t>z'
             '</t></is></c></row>'
             '<row r="2"><c r="A2" t="s"><v>2</v></c><c r="B2"><v>3.5</v></c><c r="C2"><v>7</v></c></row>'
             '<row r="3"><c r="A3" t="s"><v>1</v></c><c r="C3"><v>-1e-3</v></c></row>'
             '</sheetData></worksheet>')
    shared = f'<sst {ns}><si><t>id</t></si><si><t>x</t></si><si><r><t>ge</t></r><r><t>ne</t></r></si></sst>'
    wb = (f'<workbook {ns}><sheets><sheet name="First" sheetId="1"/></sheets></workbook>')
    with zipfile.ZipFile(path, "w") as z:
        z.writestr("xl/workbook.xml", wb)
        z.writestr("xl/sharedStrings.xml", shared)
        z.writestr("xl/worksheets/sheet1.xml", sheet)


def test_read_xlsx_minimal(tmp_path):
    p = tmp_path / "SYNTHETIC.xlsx"
    _write_xlsx(p)
    assert S.xlsx_sheets(p) == ["First"]
    rows = S.read_xlsx(p)
    assert rows == [["id", "x", "z"], ["gene", "3.5", "7"], ["x", None, "-1e-3"]]
    assert S.read_xlsx(p, max_rows=1) == [["id", "x", "z"]]
    df = S.xlsx_frame(p)
    assert list(df.columns) == ["id", "x", "z"] and df.shape == (2, 3)


def test_parse_soft_and_series_matrix(tmp_path):
    ents = S.parse_soft("^SERIES = GSE1\n!Series_title = t\n^SAMPLE = GSM1\n!Sample_characteristics_ch1 = a: b\n"
                        "!Sample_characteristics_ch1 = c: d\n")
    assert [e["_id"] for e in ents] == ["GSE1", "GSM1"]
    assert ents[1]["Sample_characteristics_ch1"] == ["a: b", "c: d"]
    assert SG._characteristic(ents[1], "c") == "d" and SG._characteristic(ents[1], "zz") == ""
    p = tmp_path / "SYNTHETIC_series_matrix.txt.gz"
    with gzip.open(p, "wt") as fh:
        fh.write('!Series_title\t"x"\n!series_matrix_table_begin\n"ID_REF"\t"GSM1"\t"GSM2"\n"p1"\t1.5\t2\n'
                 '"p2"\t\t4\n!series_matrix_table_end\n')
    m = S.series_matrix(p)
    assert list(m.columns) == ["GSM1", "GSM2"] and m.loc["p1"].tolist() == [1.5, 2.0] and np.isnan(m.loc["p2", "GSM1"])


def test_entrez_from_gene_assignment():
    f = S.entrez_from_gene_assignment
    assert f("NM_1 // ABC // desc // 1p1 // 123") == "123"
    assert f("NM_1 // ABC // d // 1p1 // 123 /// NM_2 // ABC // d // 1p1 // 123") == "123"
    assert f("NM_1 // ABC // d // 1p1 // 123 /// NM_2 // DEF // d // 2q // 456") is None
    assert f("---") is None and f("") is None


def test_collapse_probes_keeps_highest_mean_probe():
    e = pd.DataFrame({"s1": [1.0, 5.0, 2.0, 9.0], "s2": [1.0, 6.0, 2.0, 9.0]}, index=["p1", "p2", "p3", "p4"])
    out = SG._collapse_probes(e, {"p1": "10", "p2": "10", "p3": "20"})          # SYNTHETIC
    assert out.index.tolist() == ["10", "20"] and out.loc["10"].tolist() == [5.0, 6.0]


def test_id_maps_are_functions_and_mouse_map_is_one_to_one():
    hg = S.hgnc_table()
    assert hg["hgnc_id"].is_unique and (hg["status"] == "Approved").all()
    for kind in ("entrez", "ensembl", "symbol"):
        mp = S.human_map(kind)
        assert len(mp) > 19000 and set(mp.values()) <= set(hg["hgnc_id"])
    for kind in ("entrez", "ensembl", "mgi", "symbol"):
        mm = S.mouse_map(kind)
        assert len(mm) > 10000 and len(set(mm.values())) == len(mm)           # injective
        assert set(mm.values()) <= set(hg["hgnc_id"]) | set(mm.values())
    # a known orthologue pair: mouse Myh3 (Entrez 17883) <-> human MYH3 (HGNC:7573)
    assert S.mouse_map("entrez")["17883"] == "HGNC:7573" == S.human_map("symbol")["MYH3"]


def test_map_to_hgnc_resolves_duplicates_by_expression():
    sig = pd.DataFrame({"source_gene_id": ["MYH3", "NOT_A_GENE", "TNNI2"], "mean_log_expression": [1.0, 2.0, 3.0],
                        "logfc": [0.1, 0.2, 0.3], "statistic": [1.0, 2.0, 3.0], "p": [0.5, 0.5, 0.5],
                        "q": [0.5, 0.5, 0.5]})                                   # SYNTHETIC
    out = SG.map_to_hgnc(sig, "human", "symbol")
    assert set(out["source_gene_id"]) == {"MYH3", "TNNI2"} and out["hgnc_id"].is_unique


# ============================================================================================ reversal (SYNTHETIC data)
def test_reversal_spearman_matches_scipy():
    rng = np.random.default_rng(12)                         # SYNTHETIC
    d = rng.normal(size=300)
    prof = rng.normal(size=(40, 300)).astype(np.float16)
    prof[0] = (-d).astype(np.float16)
    r = RV.reversal_spearman(d, prof, block=7)
    ref = np.array([-stats.spearmanr(d, p.astype(float)).statistic for p in prof])
    assert np.allclose(r, ref)
    assert r[0] > 0.999                                      # exact opposite profile = full reversal
    assert np.isclose(RV.reversal_spearman(d, d[None, :])[0], -1.0)


def test_reversal_cosine_matches_brute_force():
    rng = np.random.default_rng(13)                         # SYNTHETIC
    d = rng.normal(size=100)
    prof = rng.normal(size=(9, 100))
    ref = np.array([-(p @ d) / np.linalg.norm(p) / np.linalg.norm(d) for p in prof])
    assert np.allclose(RV.reversal_cosine(d, prof, block=4), ref)
    assert np.isnan(RV.reversal_cosine(d, np.zeros((1, 100)))[0])


def test_parse_dose_and_aggregation_rules():
    assert RV.parse_dose_um(pd.Series(["10.0 um", "0.04 um", "-666", "5 nM"])).tolist()[:2] == [10.0, 0.04]
    assert RV.parse_dose_um(pd.Series(["-666", "5 nM"])).isna().all()
    sig = pd.DataFrame({"pert_id": ["A"] * 5 + ["B"] * 2,
                        "cell_id": ["c1", "c1", "c1", "c2", "c2", "c1", "c1"],
                        "dose_um": [10.0, 10.0, 1.0, 3.0, 1.0, 5.0, np.nan]})          # SYNTHETIC
    score = np.array([0.2, 0.4, -9.0, 0.8, -9.0, 0.5, 7.0])
    top = RV.aggregate_to_drug(score, sig, "max_dose")
    assert np.isclose(top["A"], np.median([np.mean([0.2, 0.4]), 0.8])) and np.isclose(top["B"], 0.5)
    alld = RV.aggregate_to_drug(score, sig, "all_doses")
    assert np.isclose(alld["A"], np.median([np.median([0.2, 0.4, -9.0]), np.median([0.8, -9.0])]))
    z = RV.standardise(pd.Series([1.0, 2.0, 3.0]))
    assert np.isclose(z.mean(), 0) and np.isclose(z.std(ddof=0), 1)


def test_drug_classes_rules():
    pairs = pd.DataFrame({                                                         # SYNTHETIC
        "chembl_id": ["D1", "D1", "D2", "D3", "D3", "D4", "D5", "D6"],
        "drug": ["d1", "d1", "d2", "d3", "d3", "d4", "d5", "d6"],
        "hgnc_id": ["H1", "H2", "H1", "H1", "H2", "H1", "H9", "H1"],
        "target_gene": ["G1", "G2", "G1", "G1", "G2", "G1", "G9", "G1"],
        "filter_status": ["SAFE", "NEEDS_MANUAL_REVIEW", "REJECTED", "SAFE", "REJECTED", "NEEDS_MANUAL_REVIEW",
                          "SAFE", "SAFE"],
        "source_type": ["database"] * 7 + ["literature_curated"]})
    cl = RV.drug_classes(pairs, {"H1", "H2"}).set_index("chembl_id")["drug_class"].to_dict()
    assert cl == {"D1": "passing", "D2": "rejected", "D3": "both"}       # D4 review only, D5 other gene, D6 not database
    assert RV.drug_classes(pairs, {"H1"}).set_index("chembl_id")["drug_class"].to_dict() == \
        {"D1": "passing", "D2": "rejected", "D3": "passing"}


def test_auroc_brute_force_and_ties():
    rng = np.random.default_rng(14)                         # SYNTHETIC
    x, y = rng.integers(0, 6, 15).astype(float), rng.integers(0, 6, 11).astype(float)
    brute = np.mean([(a > b) + 0.5 * (a == b) for a in x for b in y])
    assert np.isclose(RV.auroc(x, y), brute)
    assert np.isclose(RV.auroc(x, y) + RV.auroc(y, x), 1.0)


def test_mwu_permutation_matches_exact_enumeration():
    x = np.array([2.1, 3.3, 0.7, 4.0])                       # SYNTHETIC
    y = np.array([1.0, 0.2, 2.5, -0.3, 1.7])
    pooled = np.concatenate([x, y])
    r = stats.rankdata(pooled)
    u_obs = r[:4].sum() - 10
    us = [r[list(c)].sum() - 10 for c in itertools.combinations(range(9), 4)]
    exact = np.mean(np.array(us) >= u_obs - 1e-9)
    res = RV.mwu_permutation(x, y, n_perm=100_000, seed=42)
    assert np.isclose(res["auroc"], RV.auroc(x, y)) and res["u"] == u_obs
    assert abs(res["p_one_sided"] - exact) < 4 * np.sqrt(exact * (1 - exact) / 100_000) + 1e-4
    assert np.isclose(exact, stats.mannwhitneyu(x, y, alternative="greater", method="exact").pvalue)
    assert res == RV.mwu_permutation(x, y, n_perm=100_000, seed=42)              # deterministic
    assert 0 < res["p_one_sided"] <= 1


def test_bootstrap_interval_deterministic_and_ordered():
    rng = np.random.default_rng(15)                         # SYNTHETIC
    x, y = rng.normal(0.3, 1, 30), rng.normal(0, 1, 40)
    lo, hi = RV.auroc_bootstrap_ci(x, y, 2000)
    assert 0 <= lo <= RV.auroc(x, y) <= hi <= 1
    assert (lo, hi) == RV.auroc_bootstrap_ci(x, y, 2000)


def test_compare_applies_minimum_sample_rule():
    rng = np.random.default_rng(16)                         # SYNTHETIC
    small = M.compare(rng.normal(size=M.MIN_DRUGS_PER_CLASS - 1), rng.normal(size=50), 1)
    assert small["assessable"] is False and small["p_one_sided"] is None and small["ci95_lo"] is None
    empty = M.compare(np.array([]), rng.normal(size=50), 1)
    assert empty["assessable"] is False and empty["auroc"] is None


def test_primary_record_logic_on_synthetic_results():
    base = {"qualifying": ["s"], "p_signatures": ["s"], "info": {}, "n_scored_by_class": {}}
    def prim(auc, p, n1=20, n2=30, ok=True):                 # SYNTHETIC result records
        return {**base, "prim": {"n_passing": n1, "n_rejected": n2, "auroc": auc, "ci95_lo": 0.1, "ci95_hi": 0.9,
                                 "p_one_sided": p, "assessable": ok}}
    assert M.primary_record(prim(0.7, 0.01))["outcome"] == "supported"
    assert M.primary_record(prim(0.55, 0.20))["outcome"] == "not supported"
    assert M.primary_record(prim(0.3, 0.99))["outcome"] == "not supported"
    na = M.primary_record(prim(None, None, 3, 30, ok=False))
    assert na["outcome"] == "not assessable" and na["p_value"] is None and na["reason_if_not_assessable"]
    none = M.primary_record(None, "no resource")
    assert none["outcome"] == "not assessable" and none["reason_if_not_assessable"] == "no resource"


# ====================================================================================== real data: cache and results
def _sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _result_hashes() -> dict:
    files = sorted(p for p in OUT.rglob("*") if p.is_file()) + [PROCESSED / "m24_signatures.parquet"]
    return {str(p.relative_to(RESULTS.parent)): _sha(p) for p in files}


@pytest.fixture(scope="module")
def run_twice():
    """Run the milestone twice from the cache; return (record, hashes of run 1, hashes of run 2)."""
    rec1 = M.run()
    h1 = _result_hashes()
    rec2 = M.run()
    h2 = _result_hashes()
    return rec1, rec2, h1, h2


@pytest.fixture(scope="module")
def outputs(run_twice):
    return {"summary": pd.read_csv(OUT / "signature_summary.csv"),
            "registry": pd.read_csv(OUT / "dataset_registry.csv"),
            "hits": pd.read_csv(OUT / "registry_search_hits.csv"),
            "sig": pd.read_parquet(PROCESSED / "m24_signatures.parquet"),
            "primary": json.loads((OUT / "m24_primary_test.json").read_text()),
            "table": pd.read_csv(OUT / "m5_drug_reversal_table.csv"),
            "mapping": pd.read_csv(OUT / "m5_drug_l1000_mapping.csv"),
            "secondary": pd.read_csv(OUT / "secondary_tests.csv"),
            "scores": pd.read_parquet(OUT / "l1000_drug_reversal_scores.parquet")}


def test_run_is_byte_identical_on_second_run(run_twice):
    rec1, rec2, h1, h2 = run_twice
    assert rec1 == rec2
    assert h1 == h2 and len(h1) >= 14


def test_manifest_covers_m24_cache_and_design_precedes_expression_downloads():
    man = json.loads((RAW / "MANIFEST.json").read_text())
    mine = {k: v for k, v in man.items() if k.startswith("m24/")}
    assert len(mine) > 40
    on_disk = sorted(str(p.relative_to(RAW / "external")) for p in (RAW / "external" / "m24").rglob("*") if p.is_file())
    assert set(on_disk) <= set(mine), sorted(set(on_disk) - set(mine))[:5]
    for name in on_disk:
        assert mine[name]["sha256"] == _sha(RAW / "external" / name), name
    design = pd.Timestamp(M.DESIGN_UTC)
    for name, e in mine.items():
        if name.startswith(("m24/geo/", "m24/geo_platform/")) or name.endswith(".npz"):
            assert pd.Timestamp(e["retrieved_utc"]) > design, name            # values fetched after the design


def test_lincs_extract_matches_metadata_and_upstream_record():
    z, sig_id, gene_id = S.load_lincs_extract()
    assert z.dtype == np.float16 and z.shape == (len(sig_id), len(gene_id)) and len(gene_id) == 978
    assert np.isfinite(z).all()
    gene = S.lincs_table("gene_info")
    assert set(gene_id) == set(gene.loc[gene["pr_is_lm"] == "1", "pr_gene_id"])
    si = S.lincs_table("sig_info").set_index("sig_id")
    assert len(set(sig_id)) == len(sig_id) and (si.loc[sig_id, "pert_type"] == "trt_cp").all()
    assert len(sig_id) == int((si["pert_type"] == "trt_cp").sum())
    e = json.loads((RAW / "MANIFEST.json").read_text())["m24/lincs/" + S.LINCS_EXTRACT.name]
    assert e["upstream_bytes"] == 5365179698 and e["upstream_sha512_verified_against_publisher"] is True
    assert e["upstream_sha512"] == S.publisher_sha512(S.LINCS_UPSTREAM.rsplit("/", 1)[1])
    assert len(e["upstream_sha256"]) == 64


def test_registry_schema_and_decisions(outputs):
    reg, hits = outputs["registry"], outputs["hits"]
    need = {"accession", "organism", "tissue", "design_n_per_group", "data_type", "processed_data_available",
            "reachability", "decision", "reason"}
    assert need <= set(reg.columns) and reg["accession"].is_unique
    assert set(reg["decision"]) <= {"included", "excluded"} and reg["reason"].notna().all()
    assert reg["reachability"].str.len().gt(0).all()
    assert set(reg["accession"]) <= set(hits["accession"])                    # every candidate came from a search
    assert hits["screening"].notna().all() and hits["reason"].notna().all()
    q = pd.read_csv(OUT / "registry_search_queries.csv")
    assert len(q) == len(RG.GEO_QUERIES) + len(RG.BIOSTUDIES_QUERIES) and (q["n_retrieved"] <= q["n_hits"]).all()
    # every included dataset yields at least one computed contrast, and no excluded dataset yields an included one
    summ = outputs["summary"]
    inc = set(reg.loc[reg["decision"] == "included", "accession"])
    assert inc == set(summ.loc[summ["included"], "dataset"])


def test_signature_summary_respects_inclusion_rule(outputs):
    s = outputs["summary"]
    assert s["signature"].is_unique and set(s["role"]) <= {"P", "A", "C", "H"}
    assert (s[["n_units_first", "n_units_second"]].min(axis=1) >= 3).all()
    assert (s.loc[~s["included"], "exclusion_reason"].str.len() > 0).all()
    assert (s.loc[s["included"], "median_pairwise_sample_corr"] >= M.MIN_MEDIAN_SAMPLE_CORR).all()
    assert (s.loc[~s["included"], "median_pairwise_sample_corr"] < M.MIN_MEDIAN_SAMPLE_CORR).all()
    assert (s.loc[s["role"] == "H", "hub_gene"].isin(RG.HUBS)).all()
    assert set(s["id_source"]) <= {"entrez", "ensembl", "symbol"}
    assert (s["n_genes_hgnc"] <= s["n_genes_tested"]).all()


def test_signature_table_schema(outputs):
    sig, s = outputs["sig"], outputs["summary"]
    need = ["signature", "dataset", "contrast", "role", "organism", "source_gene_id", "id_source", "hgnc_id",
            "entrez_id", "ensembl_gene_id", "logfc", "statistic", "p", "q"]
    assert set(need) <= set(sig.columns)
    assert set(sig["signature"]) == set(s.loc[s["included"], "signature"])
    assert not sig.duplicated(["signature", "hgnc_id"]).any()
    assert sig["hgnc_id"].str.fullmatch(r"HGNC:\d+").all()
    assert set(sig["hgnc_id"]) <= set(S.hgnc_table()["hgnc_id"])
    assert sig[["logfc", "statistic", "p", "q"]].notna().all().all()
    assert sig["p"].between(0, 1).all() and sig["q"].between(0, 1).all() and (sig["q"] >= sig["p"] - 1e-12).all()
    assert (np.sign(sig["logfc"]) == np.sign(sig["statistic"])).all()
    n = sig.groupby("signature").size()
    assert (n.reindex(s.loc[s["included"], "signature"]).to_numpy()
            == s.loc[s["included"], "n_genes_hgnc"].to_numpy()).all()


def test_array_signature_logfc_matches_brute_force_group_means(outputs):
    """GSE110359: log fold change recomputed from the series matrix for the probe kept per gene."""
    c = SG.load_gse110359()[0]
    sig = outputs["sig"]
    sub = sig[sig["signature"] == c.name].set_index("source_gene_id")
    genes = list(sub.index[:: max(1, len(sub) // 200)])
    is_a = np.array([g == c.first for g in c.group])
    v = c.values.loc[genes].to_numpy(float)
    brute = v[:, is_a].mean(1) - v[:, ~is_a].mean(1)
    assert np.allclose(sub.loc[genes, "logfc"].to_numpy(), brute)
    assert is_a.sum() == 12 and (~is_a).sum() == 5


def test_paired_count_signature_direction_matches_raw_log_ratio(outputs):
    """GSE254300 (idiopathic, paired): sign of logFC agrees with the mean within-patient log-CPM difference."""
    c = [x for x in SG.load_gse254300() if x.role == "A"][0]
    assert c.block is not None and sorted(set(c.group)) == ["concave", "convex"]
    assert all(c.block.count(b) == 2 for b in set(c.block))
    sub = outputs["sig"]
    sub = sub[sub["signature"] == c.name].set_index("source_gene_id")
    mat = c.values.loc[sub.index].to_numpy(float)
    logc = np.log2(DX.cpm(mat + 0.5))
    first = np.array([g == c.first for g in c.group])
    diff = logc[:, first].mean(1) - logc[:, ~first].mean(1)
    strong = np.abs(sub["logfc"].to_numpy()) > 1.0
    assert strong.sum() > 5
    assert (np.sign(diff[strong]) == np.sign(sub["logfc"].to_numpy()[strong])).mean() > 0.95


def test_gse311180_alignment_rule_is_applied():
    al = SG.gse311180_alignment()
    c = SG.load_gse311180()
    assert len(c) == 1 and c[0].role == "P"
    assert al["spearman_with_external_muscle_reference"].between(-1, 1).all()
    assert al["aligned_with_gene_names"].equals(al["spearman_with_external_muscle_reference"] >= SG.ALIGN_MIN_RHO)


def test_scores_and_mapping_tables(outputs):
    scores, mapping, summ = outputs["scores"], outputs["mapping"], outputs["summary"]
    assert set(scores["variant"]) == {"spearman_max_dose", "spearman_all_doses", "cosine_max_dose",
                                      "spearman_max_dose_gold"}
    assert scores["reversal"].between(-1, 1).all()
    assert set(scores["signature"]) <= set(summ.loc[summ["included"], "signature"])
    z = scores[scores["variant"] == "spearman_max_dose"].groupby("signature")["reversal_z"]
    assert np.allclose(z.mean(), 0, atol=1e-9) and np.allclose(z.std(ddof=0), 1)
    assert set(scores["pert_id"]) <= set(S.lincs_table("pert_info")["pert_id"])
    assert mapping["chembl_id"].is_unique
    assert set(mapping["status"]) <= {"matched", "structure not in GSE70138", "no structure in ChEMBL record"}
    assert (mapping.loc[mapping["scored"], "status"] == "matched").all()
    # structure join: first InChIKey block of every matched drug equals that of each matched perturbagen
    pert = S.lincs_table("pert_info").set_index("pert_id")["inchi_key"]
    for _, r in mapping[mapping["status"] == "matched"].iterrows():
        assert all(pert[p][:14] == r["inchikey"][:14] for p in r["pert_ids"].split(";"))
    cov = pd.read_csv(OUT / "signature_landmark_coverage.csv")
    assert (cov.loc[cov["scored"], "n_landmark_genes"] >= M.MIN_LANDMARK).all()
    assert set(cov.loc[cov["scored"], "signature"]) == set(scores["signature"])


def test_score_recomputed_by_brute_force_for_one_drug(outputs):
    """One drug x one signature recomputed with scipy from the extract (Spearman, highest dose, median of cells)."""
    scores, sig = outputs["scores"], outputs["sig"]
    name = sorted(set(scores["signature"]))[0]
    z, sig_id, gene_id = S.load_lincs_extract()
    meta = M.lincs_signature_table(sig_id)
    pid = sorted(set(meta["pert_id"]))[7]
    e2h = S.human_map("entrez")
    d = sig[sig["signature"] == name].set_index("hgnc_id")["statistic"]
    cols = [i for i, g in enumerate(gene_id) if e2h.get(g) in d.index]
    dv = d.loc[[e2h[gene_id[i]] for i in cols]].to_numpy()
    per_cell = []
    m = meta[meta["pert_id"] == pid]
    for _, g in m.groupby("cell_id"):
        top = g[g["dose_um"] == g["dose_um"].max()]
        per_cell.append(np.mean([-stats.spearmanr(dv, z[i, cols].astype(float)).statistic for i in top.index]))
    got = scores[(scores["signature"] == name) & (scores["variant"] == "spearman_max_dose")
                 & (scores["pert_id"] == pid)]["reversal"].iloc[0]
    assert np.isclose(got, np.median(per_cell))


def test_primary_record_schema_and_consistency_with_tables(outputs):
    p, tab = outputs["primary"], outputs["table"]
    need = {"step", "question", "primary_test", "design_logged_utc", "n_total", "n_by_group", "effect_name", "effect",
            "ci95", "p_value", "outcome", "reason_if_not_assessable", "covariate_adjusted", "caveats"}
    assert need <= set(p) and p["step"] == "M24" and p["design_logged_utc"] == M.DESIGN_UTC
    assert p["outcome"] in {"supported", "not supported", "not assessable"} and p["covariate_adjusted"] is False
    assert isinstance(p["caveats"], list) and len(p["caveats"]) >= 3 and len(p["ci95"]) == 2
    assert f"design logged (UTC): {M.DESIGN_UTC}".lower() in (RESULTS.parent / "CHANGELOG_m24.md").read_text().lower()
    cls = tab["class_intersection_genes"]
    scored = tab[tab["primary_outcome_mean_z"].notna()] if p["qualifying_signatures"] else tab
    n_pass, n_rej = int((cls == "passing").sum()), int((cls == "rejected").sum())
    assert p["n_by_group"] == {"passing": n_pass, "rejected": n_rej} and p["n_total"] == n_pass + n_rej
    if p["outcome"] == "not assessable":
        assert p["p_value"] is None and p["effect"] is None and p["reason_if_not_assessable"]
        assert min(n_pass, n_rej) < M.MIN_DRUGS_PER_CLASS or not p["qualifying_signatures"]
    else:
        assert min(n_pass, n_rej) >= M.MIN_DRUGS_PER_CLASS and 0 < p["p_value"] <= 1
        a = scored.loc[cls == "passing", "primary_outcome_mean_z"].to_numpy()
        b = scored.loc[cls == "rejected", "primary_outcome_mean_z"].to_numpy()
        brute = np.mean([(x > y) + 0.5 * (x == y) for x in a for y in b])      # brute-force AUROC
        assert np.isclose(p["effect"], brute)
        assert p["ci95"][0] <= p["effect"] <= p["ci95"][1]
        assert (p["outcome"] == "supported") == (p["p_value"] < 0.05 and p["effect"] > 0.5)
        ref = stats.mannwhitneyu(a, b, alternative="greater").pvalue          # asymptotic check of the permutation p
        assert abs(p["p_value"] - ref) < 0.02
        cols = p["qualifying_signatures"]
        assert np.allclose(scored["primary_outcome_mean_z"], scored[cols].mean(1))


def test_class_definitions_on_m5_table(outputs):
    pairs = pd.read_parquet(RESULTS / "m5" / "all_pairs_scored.parquet")
    gs = pd.read_parquet(PROCESSED / "harmonized_gene_sets.parquet")
    inter = set(gs.loc[gs["partition"] == "amc_sc_intersection", "hgnc_id"])
    cl = RV.drug_classes(pairs, inter).set_index("chembl_id")
    db = pairs[(pairs["source_type"] == "database") & pairs["hgnc_id"].isin(inter)]
    safe = set(db.loc[db["filter_status"] == "SAFE", "chembl_id"])
    rej = set(db.loc[db["filter_status"] == "REJECTED", "chembl_id"])
    assert set(cl.index[cl["drug_class"] == "passing"]) == safe - rej
    assert set(cl.index[cl["drug_class"] == "rejected"]) == rej - safe
    assert set(cl.index[cl["drug_class"] == "both"]) == safe & rej
    # M5 invariant carried through: no curarizing agent is in the passing class for any gene set
    amc = set(gs.loc[gs["in_A"], "hgnc_id"])
    cur = set(pairs.loc[pairs["is_curarizing"], "chembl_id"])
    cl_all = RV.drug_classes(pairs, amc).set_index("chembl_id")["drug_class"]
    assert cur and not (cl_all.reindex(sorted(cur)).dropna() == "passing").any()
    tab = outputs["table"].set_index("chembl_id")
    assert (tab["class_intersection_genes"].reindex(cl.index).dropna()
            == cl["drug_class"].reindex(tab.index).dropna().reindex(cl.index).dropna()).all()


def test_secondary_table_is_labelled_and_respects_minimum(outputs):
    sec = outputs["secondary"]
    assert set(sec["kind"]) <= {"secondary", "exploratory (no disease direction)", "descriptive"}
    tested = sec[sec["p_one_sided"].notna()]
    assert (tested[["n_passing", "n_rejected"]].min(axis=1) >= M.MIN_DRUGS_PER_CLASS).all()
    assert tested["p_one_sided"].between(0, 1).all()
    hub = pd.read_csv(OUT / "hub_model_descriptive.csv")
    assert (hub["n_m5_drugs_passing"] == 0).all()             # known from M5: no hub gene has a passing drug


def test_no_skeletal_lineage_specificity_score_is_used():
    """Rule R2: M24 code reads no M8 cell-type specificity table."""
    src = RESULTS.parent / "src" / "amc_sc"
    for f in ("m24.py", "m24_signatures.py", "m24_sources.py", "m24_registry.py", "reversal.py", "dexpr.py"):
        text = (src / f).read_text()
        assert "m8_" not in text and "specificity_scores" not in text
