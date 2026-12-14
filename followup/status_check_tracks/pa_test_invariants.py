"""Invariant checks for Track A (scoliosis penetrance atlas). No test asserts an empirical outcome.

Run after pa_analysis.py:  PA_KIT=pa_work/kit PA_RAW=pa_work/raw PA_OUT=pa_out python -m pytest -q pa_test_invariants.py
"""
import json
import os
import re
import zipfile

import numpy as np
import pandas as pd
import pytest
from scipy import integrate, optimize, special, stats

import pa_analysis as PA

OUT = PA.OUT
GENE = os.path.join(OUT, "pa_scoliosis_penetrance_atlas_gene.csv")
GD = os.path.join(OUT, "pa_scoliosis_penetrance_atlas_gene_disease.csv")
RES = os.path.join(OUT, "pa_results.csv")


@pytest.fixture(scope="module")
def gene():
    return pd.read_csv(GENE, dtype={"entrez_id": str})


@pytest.fixture(scope="module")
def gd():
    return pd.read_csv(GD, dtype={"entrez_id": str})


@pytest.fixture(scope="module")
def res():
    return pd.read_csv(RES)


@pytest.fixture(scope="module")
def toy():
    rng = np.random.default_rng(PA.SEED)
    G = 60
    X = np.column_stack([np.ones(G), rng.integers(0, 2, G)])
    n = rng.integers(1, 40, G).astype(float)
    k = np.array([rng.binomial(int(m), 0.35) for m in n], float)
    return X, k, n


# ------------------------------------------------------------------ numerical machinery
def test_seed_is_42():
    assert PA.SEED == 42


def test_bb_loglik_matches_scipy(toy):
    X, k, n = toy
    par = np.array([-0.4, 0.3, 1.1])
    mu = special.expit(X @ par[:2])
    s = np.exp(par[2])
    assert PA.bb_loglik(par, X, k, n) == pytest.approx(stats.betabinom.logpmf(k, n, mu * s, (1 - mu) * s).sum(), rel=1e-10)


def test_bb_gradient_matches_numeric(toy):
    X, k, n = toy
    par = np.array([-0.4, 0.3, 1.1])
    num = optimize.approx_fprime(par, lambda x: PA.bb_loglik(x, X, k, n), 1e-6)
    assert np.allclose(num, PA.bb_grad(par, X, k, n), rtol=1e-4, atol=1e-3)


def test_bb_fit_is_stationary_and_nested(toy):
    X, k, n = toy
    f0 = PA.fit_bb(X[:, :1], k, n)
    f1 = PA.fit_bb(X, k, n)
    assert f0["converged"] and f1["converged"]
    assert f1["loglik"] >= f0["loglik"] - 1e-8
    chi, p = PA.lrt(f1, f0, 1)
    assert chi >= 0 and 0 <= p <= 1


def test_glmm_matches_direct_integration(toy):
    X, k, n = toy
    par = np.array([-0.4, 0.3, np.log(0.9)])
    gidx = np.arange(len(k))
    ll = PA.glmm_loglik(par, X, gidx, k, n)
    tot = 0.0
    for i in range(len(k)):
        eta, sig = X[i] @ par[:2], np.exp(par[2])
        f = lambda u: stats.binom.pmf(k[i], n[i], special.expit(eta + sig * u)) * stats.norm.pdf(u)
        tot += np.log(integrate.quad(f, -12, 12, limit=200)[0])
    assert ll == pytest.approx(tot, abs=1e-6)


def test_glmm_small_sigma_is_binomial(toy):
    X, k, n = toy
    par = np.array([-0.4, 0.3, np.log(1e-6)])
    ll = PA.glmm_loglik(par, X, np.arange(len(k)), k, n)
    assert ll == pytest.approx(stats.binom.logpmf(k, n, special.expit(X @ par[:2])).sum(), abs=1e-6)


def test_eb_posterior_is_conjugate():
    m, lo, hi = PA.eb_posterior([3], [10], 2.0, 5.0)
    assert m[0] == pytest.approx(5 / 17)
    assert lo[0] == pytest.approx(stats.beta.ppf(0.025, 5, 12)) and hi[0] == pytest.approx(stats.beta.ppf(0.975, 5, 12))


def test_class_boundaries():
    f = PA.class_of_fraction
    assert [f(x) for x in (0, 0.01, 0.049, 0.05, 0.299, 0.30, 0.799, 0.80, 0.999, 1.0)] == [
        "HP:0040285", "HP:0040284", "HP:0040284", "HP:0040283", "HP:0040283", "HP:0040282", "HP:0040282",
        "HP:0040281", "HP:0040281", "HP:0040280"]


def test_select_kn_rule():
    rows = pd.DataFrame({"entrez_id": ["1", "1", "2", "2", "2"], "disease_id": ["D", "D", "E", "E", "E"],
                         "hpo_id": ["HP:0002650", "HP:0002751", "HP:0002751", "HP:0002943", "HP:0002944"],
                         "kind": "kn", "k": [1, 9, 2, 5, 6], "n": [3, 20, 10, 12, 12]})
    s = PA.select_kn(rows, "HP:0002650", "root").set_index("entrez_id")
    assert s.loc["1", "kn_term"] == "HP:0002650" and s.loc["2", "kn_term"] == "HP:0002944"
    assert s.loc["1", "n_kn_rows"] == 2 and s.loc["2", "n_kn_rows"] == 3
    a = PA.select_kn(rows, "HP:0002650", "largest_n").set_index("entrez_id")
    assert a.loc["1", "kn_term"] == "HP:0002751"


def test_go_propagation_uses_is_a_and_part_of(tmp_path):
    p = tmp_path / "t.obo"
    p.write_text("format-version: 1.2\ndata-version: test\n\n[Term]\nid: GO:1\nname: root\n\n[Term]\nid: GO:2\n"
                 "name: child\nis_a: GO:1 ! root\n\n[Term]\nid: GO:3\nname: part\nrelationship: part_of GO:2 ! c\n\n"
                 "[Term]\nid: GO:4\nname: old\nis_obsolete: true\nis_a: GO:1\n")
    names, children, ver = PA.parse_go_obo(str(p))
    assert ver == "test" and "GO:4" not in names
    assert PA.descendants(children, "GO:1") == {"GO:1", "GO:2", "GO:3"}
    cat = PA.go_categories({"HGNC:1": {"GO:3"}, "HGNC:2": {"GO:9"}}, children, {"C": ["GO:1"]})
    assert dict(zip(cat.hgnc_id, cat.C)) == {"HGNC:1": 1, "HGNC:2": 0}


def test_table1_to_go_has_11_categories():
    assert len(PA.table1_to_go()) == 11


# ------------------------------------------------------------------ atlas schema and bookkeeping
GENE_COLS = ["hgnc_id", "entrez_id", "symbol", "in_A", "in_S", "n_diseases_kn", "k_sum", "n_sum", "raw_freq",
             "eb_mean", "eb_ci_low", "eb_ci_high", "ordinal_class_lower_median", "pp_individuals", "pp_scol_observed",
             "pp_scol_excluded", "pp_scol_not_recorded", "source_overlap_flag"]
GD_COLS = ["hgnc_id", "entrez_id", "disease_id", "k", "n", "raw_freq", "eb_mean", "eb_ci_low", "eb_ci_high",
           "freq_class", "freq_class_name", "pct", "n_genes_for_disease", "pp_individuals", "pp_scol_observed",
           "pp_scol_excluded", "pp_scol_not_recorded", "source_overlap_flag", "in_A", "in_S"]


def test_schemas(gene, gd):
    assert set(GENE_COLS) <= set(gene.columns)
    assert set(GD_COLS) <= set(gd.columns)


def test_keys_unique_and_id_formats(gene, gd):
    h = gene.hgnc_id.dropna()
    assert h.is_unique and h.str.match(r"^HGNC:\d+$").all()
    assert not gd.duplicated(["hgnc_id", "entrez_id", "disease_id"]).any()
    assert gene.entrez_id.dropna().str.match(r"^\d+$").all()


def test_phenopacket_counts_add_up(gene, gd):
    for t in (gene, gd):
        assert (t.pp_scol_observed + t.pp_scol_excluded + t.pp_scol_not_recorded == t.pp_individuals).all()
    z = zipfile.ZipFile(os.path.join(PA.KIT, "patient/all_phenopackets.zip"))
    n_one = 0
    for nm in z.namelist():
        if nm.endswith(".json"):
            pp = json.loads(z.read(nm))
            gs = {gi["variantInterpretation"]["variationDescriptor"]["geneContext"]["valueId"]
                  for it in pp.get("interpretations", []) for gi in it.get("diagnosis", {}).get("genomicInterpretations", [])
                  if gi.get("variantInterpretation", {}).get("variationDescriptor", {}).get("geneContext")}
            n_one += len(gs) == 1
    assert gene.pp_individuals.sum() == n_one == gd.pp_individuals.sum()


def test_kn_rows_reconcile_with_source(gd):
    desc, alt, names, g2p = PA.load_hpo()
    rows = PA.branch_rows(g2p, desc(PA.SC_ROOT))
    kn = rows[rows.kind == "kn"]
    assert gd.k.notna().sum() == kn.groupby(["entrez_id", "disease_id"]).ngroups
    assert gd.n_rows_kn.fillna(0).sum() == len(kn)
    assert gd.n_rows_branch.fillna(0).sum() == len(rows)


def test_gene_sums_equal_gene_disease_sums(gene, gd):
    key = gd.hgnc_id.fillna("ENTREZ:" + gd.entrez_id)
    s = gd.assign(key=key).groupby("key")[["k", "n"]].sum(min_count=1)
    g = gene.assign(key=gene.hgnc_id.fillna("ENTREZ:" + gene.entrez_id)).set_index("key")
    s = s.dropna()
    assert np.allclose(g.loc[s.index, "k_sum"], s.k) and np.allclose(g.loc[s.index, "n_sum"], s.n)
    pe = gd[gd.primary_eligible_row.astype(bool)].groupby("hgnc_id")[["k", "n"]].sum()
    gg = gene.set_index("hgnc_id")
    assert np.allclose(gg.loc[pe.index, "k_primary"], pe.k) and np.allclose(gg.loc[pe.index, "n_primary"], pe.n)


def test_frequencies_and_intervals_valid(gene, gd):
    for t, k, n in ((gd, "k", "n"), (gene, "k_sum", "n_sum")):
        d = t.dropna(subset=[k])
        assert ((d[k] >= 0) & (d[k] <= d[n]) & (d[n] > 0)).all()
        assert np.allclose(d.raw_freq, d[k] / d[n])
        assert ((d.eb_ci_low >= 0) & (d.eb_ci_low <= d.eb_mean) & (d.eb_mean <= d.eb_ci_high) & (d.eb_ci_high <= 1)).all()
        assert t.loc[t[k].isna(), "eb_mean"].isna().all()      # not recorded stays missing, never zero


def test_ordinal_kept_separate_from_kn(gd):
    d = gd[gd.freq_class.notna()]
    assert d.freq_class.isin(PA.CLASSES).all()
    assert (d.freq_class_name == d.freq_class.map(PA.CLASS_NAME)).all()


def test_primary_universe_rules(gd):
    U = pd.read_csv(os.path.join(OUT, "pa_primary_universe.csv"))
    pe = gd[gd.primary_eligible_row.astype(bool) & (gd.locus_group == "protein-coding gene")]
    assert (pe.n >= PA.PRIMARY_N).all() and (pe.n_genes_for_disease == 1).all()
    assert set(U.hgnc_id) <= set(pe.hgnc_id)
    agg = pe.groupby("hgnc_id")[["k", "n"]].sum().loc[U.hgnc_id]
    assert np.allclose(agg.k, U.k) and np.allclose(agg.n, U.n)
    assert set(PA.table1_to_go()) <= set(U.columns)


# ------------------------------------------------------------------ results file and reproducibility
def test_results_schema(res):
    assert {"analysis", "role", "term", "estimate", "ci_low", "ci_high", "p", "verdict"} <= set(res.columns)
    prim = res[res.role == "primary"]
    assert len(prim) == 1
    assert prim.verdict.iloc[0] in {"supported", "not supported", "not assessable"}
    p = res.p.dropna()
    assert ((p >= 0) & (p <= 1)).all()


def test_permutation_seeded_reproducible():
    U = pd.read_csv(os.path.join(OUT, "pa_primary_universe.csv"))
    res = pd.read_csv(RES)
    kept = res[(res.role == "category_retention") & (res.note == "retained")].term.tolist()
    a = PA.permutation_control(U, kept, n_perm=4)
    b = PA.permutation_control(U, kept, n_perm=4)
    assert np.array_equal(a, b)
    saved = pd.read_csv(os.path.join(OUT, "pa_permutation_pvalues.csv")).p.to_numpy()[:4]
    assert np.allclose(a, saved, rtol=1e-6, atol=1e-9)


def test_preregistration_written_before_analysis():
    txt = open("pa_preregistration.md").read()
    assert re.search(r"Written 2026-11-30T04:39:58Z", txt)


def test_no_animal_labels_or_partition_used():
    src = open(PA.__file__).read()
    for bad in ("partition", "MGI_GenePheno", "impc", "zfin", "mouse_gene_sets"):
        assert bad not in src
