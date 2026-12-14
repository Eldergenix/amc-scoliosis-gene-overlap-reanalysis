"""M13 gate: epigenetic catalogues, HGNC mapping, exact tests, schemas and reproducibility.

Fixtures labelled SYNTHETIC are invented inputs for testing logic only; they are never written to results/.
No test asserts an empirical outcome.
"""
import hashlib
import json
import math

import numpy as np
import pandas as pd
import pytest
from scipy import stats as st

from amc_sc import EXTERNAL, PROCESSED, RAW, REPO_ROOT, RESULTS
from amc_sc import epigenetics as E
from amc_sc import hygiene as H
from amc_sc import m0 as M0
from amc_sc import m13 as M13
from amc_sc import stats as S

OUT = RESULTS / "m13"
M13_PROCESSED = ["m13_geneimprint_hgnc.parquet", "m13_geneimprint_hgnc_lenient.parquet",
                 "m13_epifactors_hgnc.parquet", "m13_episignature_catalogue.parquet",
                 "m13_gene_annotations.parquet"]
RESULT_FILES = ["m13_primary_test.json", "m13_summary.json", "power_min_detectable_or.json",
                "imprinting_contrast.csv", "imprinting_vs_universe.csv", "imprinted_list_genes.csv",
                "geneimprint_unmapped.csv", "chromatin_regulator_contrast.csv",
                "chromatin_regulator_vs_universe.csv", "chromatin_regulator_list_genes.csv",
                "episignature_list_genes.csv", "episignature_contrast.csv", "episignature_vs_universe.csv",
                "set_content_summary.csv", "scoliosis_only_noncoding_imprinted_loci.csv",
                "posthoc_scoliosis_only_vs_amc.csv", "power_by_m.csv"]


def _hashes():
    files = [OUT / f for f in sorted(p.name for p in OUT.iterdir())] + [PROCESSED / f for f in M13_PROCESSED]
    return {str(p.relative_to(REPO_ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in files}


@pytest.fixture(scope="module")
def run_offline():
    """Run the runner twice with the network disabled; return (result of run 2, hashes 1, hashes 2)."""
    import requests

    def no_network(*a, **k):
        raise AssertionError("M13 runner attempted a network request; it must run offline from the cache")
    mp = pytest.MonkeyPatch()
    mp.setattr(requests, "request", no_network)
    mp.setattr(requests.Session, "request", no_network)
    try:
        M13.run()
        h1 = _hashes()
        res = M13.run()
        h2 = _hashes()
    finally:
        mp.undo()
    return res, h1, h2


@pytest.fixture(scope="module")
def synthetic_hgnc_m13():
    """SYNTHETIC table in the HGNC column layout (invented genes) for the mapping rules."""
    cols = ["hgnc_id", "symbol", "name", "locus_group", "locus_type", "status", "location",
            "alias_symbol", "prev_symbol", "entrez_id", "ensembl_gene_id"]
    pc = ("protein-coding gene", "gene with protein product", "Approved")
    nc = ("non-coding RNA", "RNA, small nucleolar", "Approved")
    rows = [
        ("HGNC:1", "AAA1", "x", *pc, "11p15.5", "ZZ1", "OLDA", "101", "ENSG1"),
        ("HGNC:2", "BBB1", "x", *pc, "15q11.2", "ZZ1|SHARED", None, "102", "ENSG2"),
        ("HGNC:3", "CCC1", "x", *pc, "7q21.3", "SHARED", "OLDC", "103", "ENSG3"),
        ("HGNC:4", "OLDC", "x", *pc, "2p11.1", None, None, "104", "ENSG4"),       # reused symbol, other chromosome
        ("HGNC:5", "SNOX-1", "x", *nc, "15q11.2", None, None, "105", "ENSG5"),
        ("HGNC:6", "SNOX-2", "x", *nc, "15q11.2", None, None, "106", "ENSG6"),
        ("HGNC:7", "SNOX-3", "x", *nc, "3p21.1", None, None, "107", "ENSG7"),
        ("HGNC:8", "DDD1", "x", *pc, "Xq28", "DALIAS", None, "108", "ENSG8"),
    ]
    return pd.DataFrame(rows, columns=cols)


SYNTHETIC_GENEIMPRINT_HTML = """<table><tr><th class="gene">Gene</th><th class="status">Status</th></tr>
<tr><td class="gene"><a href="/x">AAA1</a></td><td class="aliases"><a href="/x">Q1, Q2</a>&nbsp;</td>
 <td class="location">11p15.5 <em>AS</em>&nbsp;</td><td class="status">Imprinted</td><td class="allele">Paternal</td></tr>
<tr><td class="gene"><a href="/x">OLDC</a></td><td class="aliases"><a href="/x">CCC1</a>&nbsp;</td>
 <td class="location">7q21&nbsp;</td><td class="status">Not&nbsp;Imprinted</td><td class="allele">Biallelic</td></tr>
<tr><td class="gene"><a href="/x">SNOX@</a></td><td class="aliases">&nbsp;</td>
 <td class="location">15q11.2&nbsp;</td><td class="status">Imprinted</td><td class="allele">Paternal</td></tr>
<tr><td class="gene"><a href="/x">AAA1</a></td><td class="aliases">&nbsp;</td>
 <td class="location">11p15&nbsp;</td><td class="status">Predicted</td><td class="allele">Maternal</td></tr>
</table>"""                                                                   # SYNTHETIC


# ------------------------------------------------------------------ exact tests vs brute force
def _hyper_pmf(k, n1, n2, m, odds=1.0):
    lo, hi = max(0, m - n2), min(m, n1)
    w = {j: math.comb(n1, j) * math.comb(n2, m - j) * odds ** j for j in range(lo, hi + 1)}
    return w[k] / sum(w.values())


def _fisher_p_brute(a, b, c, d):
    n1, n2, m = a + b, c + d, a + c
    lo, hi = max(0, m - n2), min(m, n1)
    p_obs = _hyper_pmf(a, n1, n2, m)
    return sum(p for p in (_hyper_pmf(j, n1, n2, m) for j in range(lo, hi + 1)) if p <= p_obs * (1 + 1e-7))


@pytest.mark.parametrize("tab", [(3, 226, 2, 210), (7, 13, 2, 18), (0, 30, 5, 25), (12, 217, 12, 200), (9, 1, 2, 8)])
def test_fisher_2x2_matches_brute_force(tab):
    r = E.fisher_2x2(*tab)
    assert r["p_fisher"] == pytest.approx(min(1.0, _fisher_p_brute(*tab)), rel=1e-9)
    a, b, c, d = tab
    n1, n2, m = a + b, c + d, a + c
    lo, hi = max(0, m - n2), min(m, n1)
    # conditional MLE: the mean of the non-central hypergeometric at the estimate equals the observed count
    if lo < a < hi:
        mean = sum(j * _hyper_pmf(j, n1, n2, m, r["odds_ratio"]) for j in range(lo, hi + 1))
        assert mean == pytest.approx(a, abs=1e-5)
    # exact interval: each bound puts 2.5% in the corresponding tail
    if a > lo:
        tail = sum(_hyper_pmf(j, n1, n2, m, r["ci_low"]) for j in range(a, hi + 1))
        assert tail == pytest.approx(0.025, rel=1e-4)
    else:
        assert r["ci_low"] == 0.0
    if a < hi:
        tail = sum(_hyper_pmf(j, n1, n2, m, r["ci_high"]) for j in range(lo, a + 1))
        assert tail == pytest.approx(0.025, rel=1e-4)
    else:
        assert math.isinf(r["ci_high"])
    assert r["ci_low"] <= r["odds_ratio"] <= r["ci_high"]


def test_fisher_2x2_degenerate_and_invalid():
    r = E.fisher_2x2(0, 10, 0, 12)                         # no flagged gene: odds ratio undefined
    assert r["p_fisher"] == 1.0 and math.isnan(r["odds_ratio"])
    with pytest.raises(ValueError):
        E.fisher_2x2(-1, 2, 3, 4)


def test_min_m_for_support_brute_force_and_design_constant():
    def brute(n1, n2, alpha=0.05):
        for m in range(1, n1 + 1):
            if _fisher_p_brute(m, n1 - m, 0, n2) < alpha:
                return m
    for n1, n2 in [(229, 212), (20, 20), (50, 10), (10, 50)]:
        assert E.min_m_for_support(n1, n2) == brute(n1, n2)
    assert E.min_m_for_support(229, 212) == M13.MIN_IMPRINTED_AMC == 6
    # the two p-values quoted in the design section
    assert _fisher_p_brute(5, 224, 0, 212) == pytest.approx(0.062, abs=5e-4)
    assert _fisher_p_brute(6, 223, 0, 212) == pytest.approx(0.031, abs=5e-4)


@pytest.mark.parametrize("n1,n2,m,odds", [(229, 212, 5, 0.05), (229, 212, 12, 4.0), (30, 40, 15, 1.0), (30, 40, 15, 6.0)])
def test_fisher_power_matches_brute_force(n1, n2, m, odds):
    lo, hi = max(0, m - n2), min(m, n1)
    brute = sum(_hyper_pmf(k, n1, n2, m, odds) for k in range(lo, hi + 1)
                if _fisher_p_brute(k, n1 - k, m - k, n2 - m + k) < 0.05)
    assert E.fisher_power(n1, n2, m, odds) == pytest.approx(brute, rel=1e-8, abs=1e-12)


def test_fisher_power_size_and_monotonicity():
    for n1, n2, m in [(229, 212, 12), (229, 212, 30), (60, 60, 20)]:
        assert E.fisher_power(n1, n2, m, 1.0) <= 0.05              # exact test is conservative
        grid = np.exp(np.linspace(0.3, 4, 25))
        pw = [E.fisher_power(n1, n2, m, o) for o in grid]
        assert all(b >= a - 1e-12 for a, b in zip(pw[3:], pw[4:]))  # increasing once the upper tail dominates
        assert pw[-1] > 0.99


def test_min_detectable_or_properties():
    g = E.min_detectable_or(229, 212, 12)
    assert math.isfinite(g) and g > 1
    assert E.fisher_power(229, 212, 12, g) >= 0.80
    assert E.fisher_power(229, 212, 12, g * 0.999) < 0.80
    # symmetric margins: the two directions mirror each other
    assert E.min_detectable_or(60, 60, 20, direction="less") == pytest.approx(
        1 / E.min_detectable_or(60, 60, 20, direction="greater"), rel=1e-4)
    # below the design minimum no odds ratio > 1 can be detected
    assert math.isinf(E.min_detectable_or(229, 212, 5, direction="greater"))
    # a larger list lowers the minimum detectable odds ratio
    assert E.min_detectable_or(229, 212, 40) < g


def test_set_vs_universe_counts():
    rng = np.random.default_rng(42)                                # SYNTHETIC ids
    universe = {f"HGNC:{i}" for i in range(500)}
    s = {f"HGNC:{i}" for i in rng.choice(700, 80, replace=False)}  # partly outside the universe
    flagged = {f"HGNC:{i}" for i in rng.choice(700, 60, replace=False)}
    r = E.set_vs_universe(s, flagged, universe)
    t = s & universe
    assert r["n_set_in_universe"] == len(t) and r["n_flagged_in_set"] == len(t & flagged)
    assert r["n_flagged_in_universe"] == len(flagged & universe)
    a, b = len(t & flagged), len(t - flagged)
    c, d = len((universe - t) & flagged), len(universe - t - flagged)
    assert r["p_fisher"] == pytest.approx(_fisher_p_brute(a, b, c, d), rel=1e-8)
    assert r["fold_enrichment"] == pytest.approx(a / (len(t) * (a + c) / 500))


# ------------------------------------------------------------------- parsers and mapping rules
def test_chromosome_parser():
    cases = {"11p15.5": "11", "Xq28": "X", "15q11-q13 AS": "15", "1p31 AS": "1", "22q11.2": "22", "7": "7",
             "mitochondria": None, "": None, "Yp11.2": "Y", "2cen-q13": "2"}
    for k, v in cases.items():
        assert E.chromosome(k) == v, k
    assert E.chromosome(None) is None and E.chromosome(float("nan")) is None


def test_parse_geneimprint_synthetic():
    gi = E.parse_geneimprint(SYNTHETIC_GENEIMPRINT_HTML)
    assert list(gi.columns) == ["gene", "aliases", "location", "status", "expressed_allele"]
    assert gi["gene"].tolist() == ["AAA1", "OLDC", "SNOX@", "AAA1"]
    assert gi["status"].tolist() == ["Imprinted", "Not Imprinted", "Imprinted", "Predicted"]
    assert gi.loc[0, "aliases"] == "Q1, Q2" and gi.loc[0, "location"] == "11p15.5 AS"
    with pytest.raises(ValueError):
        E.parse_geneimprint(SYNTHETIC_GENEIMPRINT_HTML.replace("Predicted", "Maybe"))


def test_geneimprint_mapping_rules_synthetic(synthetic_hgnc_m13):
    hg, approved, prev, alias, chrom = E.hgnc_tables(synthetic_hgnc_m13)
    f = lambda g, al, loc: E.map_symbol_entry(g, al, loc, approved, prev, alias, chrom)
    assert f("AAA1", [], "11p15")["mapping_rule"] == "approved_symbol"
    assert f("OLDA", [], "11p15")["hgnc_id"] == "HGNC:1"                       # unique previous symbol
    assert f("DALIAS", [], "Xq28")["mapping_rule"] == "alias_symbol"
    assert f("ZZ1", [], "11p15")["hgnc_id"] is None                            # ambiguous alias
    assert f("SHARED", [], "7q21")["hgnc_id"] is None
    # approved symbol on another chromosome fails the check; the previous-symbol candidate is taken
    r = f("OLDC", [], "7q21")
    assert r["hgnc_id"] == "HGNC:3" and r["mapping_rule"] == "previous_symbol" and "HGNC:4" in r["mapping_note"]
    assert f("OLDC", [], "2p11")["hgnc_id"] == "HGNC:4"
    assert f("AAA1", [], "5q31")["hgnc_id"] is None                            # chromosome conflict, no fallback
    assert f("NOPE", ["BBB1"], "15q11")["mapping_rule"] == "catalogue_alias_is_approved_symbol"
    assert f("NOPE", ["BBB1", "AAA1"], "15q11")["hgnc_id"] is None             # aliases hit two records
    r = f("AAA1", [], "")                                                      # unparseable location: flagged
    assert r["hgnc_id"] == "HGNC:1" and r["location_unparsed"]


def test_geneimprint_gene_level_and_lenient_synthetic(synthetic_hgnc_m13):
    gi = E.parse_geneimprint(SYNTHETIC_GENEIMPRINT_HTML)
    strict = E.map_geneimprint(gi, synthetic_hgnc_m13)
    assert len(strict) == len(gi)
    assert strict["hgnc_id"].tolist()[:2] == ["HGNC:1", "HGNC:3"] and strict.loc[2, "hgnc_id"] is None
    g = E.geneimprint_gene_level(strict).set_index("hgnc_id")
    assert g.loc["HGNC:1", "imprinted"] and not g.loc["HGNC:1", "imprint_predicted"]   # Imprinted wins
    assert g.loc["HGNC:1", "n_geneimprint_rows"] == 2
    assert not g.loc["HGNC:3", "imprinted"] and not g.loc["HGNC:3", "imprint_predicted"]
    len_ = E.map_geneimprint(gi, synthetic_hgnc_m13, lenient=True)
    members = len_[len_["mapping_rule"] == "cluster_member"]
    assert sorted(members["hgnc_id"]) == ["HGNC:5", "HGNC:6"]                 # SNOX-3 is on another chromosome
    gl = E.geneimprint_gene_level(len_).set_index("hgnc_id")
    assert gl.loc["HGNC:5", "imprinted"] and gl.loc["HGNC:6", "imprinted"]


def test_epifactors_mapping_synthetic(synthetic_hgnc_m13):
    main = pd.DataFrame({"HGNC_symbol": ["AAA1", "OLDNAME", "LOST", "CCC1", "CCC1", "BAD"],      # SYNTHETIC
                         "HGNC_ID": ["1", "999", "#", "3", "3", "2"],
                         "GeneID": ["101", "102", "#", "103", "103", "108"],
                         "Function": ["Histone modification write", "RNA modification", "Chromatin remodeling",
                                      "RNA modification, RNA modification cofactor", "RNA modification", "#"]})
    hist = pd.DataFrame({"HGNC_Symbol": ["DDD1"], "HGNC_ID": ["8"], "GeneID": ["108"]})
    lnc = pd.DataFrame({"HGNC approved symbol": ["SNOX-1", "NoID"], "HGNC ID": ["5", "#"],
                        "Entrez gene ID": ["105", "#"], "Function": ["x", "y"]})
    ent = E.map_epifactors({"main": main, "histones": hist, "lncrnas": lnc}, synthetic_hgnc_m13)
    assert ent["mapping_rule"].tolist() == ["hgnc_id", "entrez_id", "unmapped", "hgnc_id", "hgnc_id", "hgnc_id",
                                            "hgnc_id", "hgnc_id", "unmapped"]
    assert ent.loc[1, "hgnc_id"] == "HGNC:2"                                   # Entrez fallback
    assert ent["id_discordant"].tolist() == [False] * 5 + [True] + [False] * 3
    g = E.epifactors_gene_level(ent).set_index("hgnc_id")
    assert g.loc["HGNC:1", "chromatin_regulator"] and g.loc["HGNC:1", "chromatin_regulator_no_rna_mod"]
    assert g.loc["HGNC:3", "chromatin_regulator"] and not g.loc["HGNC:3", "chromatin_regulator_no_rna_mod"]
    assert not g.loc["HGNC:8", "chromatin_regulator"] and g.loc["HGNC:8", "chromatin_regulator_incl_histone_lncrna"]
    assert not g.loc["HGNC:5", "chromatin_regulator"]
    assert (g["chromatin_regulator_no_rna_mod"] <= g["chromatin_regulator"]).all()


SYNTHETIC_JATS = """<article><front><article-meta><title-group><article-title>Synthetic title</article-title>
</title-group><abstract><p>for a total of 3 episignatures associated with 4 genetic syndromes.</p></abstract>
</article-meta></front><body><table-wrap id="tbl1"><table><thead><tr><th>Syndrome</th><th>Signature abbreviation</th>
<th>Underlying gene or region</th><th>OMIM</th><th>Samples</th><th>In EpiSign V2 classifier</th></tr></thead><tbody>
<tr><td>S one</td><td>SIG1</td><td>AAA1; OLDA</td><td>1; 2</td><td>5</td><td>yes</td></tr>
<tr><td>S two</td><td>SIG2<sup>a</sup></td><td>Chr7q11.23 deletion</td><td>3</td><td>6</td><td>no</td></tr>
<tr><td>S three</td><td>SIG3</td><td>DALIAS and NOPE</td><td>4</td><td>7</td><td>no</td></tr>
</tbody></table></table-wrap></body></article>"""                           # SYNTHETIC


def test_episignature_parser_synthetic(synthetic_hgnc_m13):
    tab, info = E.parse_levy_table1(SYNTHETIC_JATS)
    assert len(tab) == 3 and info["n_table_rows"] == info["n_episignatures_stated_in_abstract"] == 3
    assert info["n_syndromes_stated_in_abstract"] == 4
    epi = E.map_episignatures(tab, synthetic_hgnc_m13)
    assert epi["token"].tolist() == ["AAA1", "OLDA", "Chr7q11.23 deletion", "DALIAS", "NOPE"]
    assert epi["mapping_rule"].tolist() == ["approved_symbol", "previous_symbol", "region_not_gene",
                                            "alias_symbol", "unmapped"]
    assert epi["hgnc_id"].tolist()[:2] == ["HGNC:1", "HGNC:1"] and epi.loc[2, "hgnc_id"] is None
    assert E.split_gene_tokens("A1; B2, C3/D4 and E5") == ["A1", "B2", "C3", "D4", "E5"]
    assert E.split_gene_tokens("BRAND1") == ["BRAND1"]                         # 'and' inside a symbol is kept
    with pytest.raises(ValueError):
        E.parse_levy_table1(SYNTHETIC_JATS.replace("<th>OMIM</th>", "<th>MIM</th>"))


# ----------------------------------------------------------------- real catalogues from the cache
def _m13_manifest():
    man = json.loads((RAW / "MANIFEST.json").read_text())
    extra = RAW / "MANIFEST_m13_entries.json"
    if extra.exists():
        man = {**json.loads(extra.read_text()), **man}
    return man


def test_cached_catalogues_match_manifest():
    man = _m13_manifest()
    names = ([str(E.GENEIMPRINT_FILE.relative_to(EXTERNAL)), str(E.LEVY_FILE.relative_to(EXTERNAL))]
             + [str(E.epifactors_path(k).relative_to(EXTERNAL)) for k in E.EPIFACTORS_FILES])
    for n in names:
        p = EXTERNAL / n
        assert p.exists(), n
        assert n in man, f"{n} has no manifest entry"
        assert hashlib.sha256(p.read_bytes()).hexdigest() == man[n]["sha256"], n
        assert p.stat().st_size == man[n]["bytes"]
        assert man[n]["url"].startswith("https://") and man[n]["retrieved_utc"]


def test_m13_manifest_entries_file_is_consistent():
    extra = json.loads((RAW / "MANIFEST_m13_entries.json").read_text())
    assert extra, "no M13 manifest entries"
    for n, e in extra.items():
        assert set(e) >= {"url", "sha256", "bytes", "http_status", "retrieved_utc"}
        p = EXTERNAL / n
        assert p.exists() and hashlib.sha256(p.read_bytes()).hexdigest() == e["sha256"], n


def test_real_geneimprint_parse_and_mapping(run_offline):
    res, _, _ = run_offline
    cat = res["catalogues"]
    text = E.GENEIMPRINT_FILE.read_text(encoding="utf-8", errors="replace")
    audit = cat["geneimprint_audit"]
    assert len(audit) == text.count('<td class="status">')          # every table row is parsed
    assert set(audit["status"]) <= set(E.GENEIMPRINT_STATUSES)
    hg = cat["hgnc"]
    valid = set(hg["hgnc_id"])
    mapped = audit.dropna(subset=["hgnc_id"])
    assert set(mapped["hgnc_id"]) <= valid
    chrom = dict(zip(hg["hgnc_id"], hg["location"].map(E.chromosome)))
    ok = [E.chromosome(l) is None or chrom[h] == E.chromosome(l) for h, l in zip(mapped["hgnc_id"], mapped["location"])]
    assert all(ok)                                                    # chromosome agreement for every mapping
    assert (audit["hgnc_id"].isna() == (audit["mapping_rule"] == "unmapped")).all()
    unm = pd.read_csv(OUT / "geneimprint_unmapped.csv")
    assert len(unm) == int(audit["hgnc_id"].isna().sum())
    # lenient mapping (deviation D1) only adds genes
    strict = set(cat["geneimprint_gene"].loc[cat["geneimprint_gene"]["imprinted"], "hgnc_id"])
    lenient = set(cat["geneimprint_gene_lenient"].loc[cat["geneimprint_gene_lenient"]["imprinted"], "hgnc_id"])
    assert strict <= lenient <= valid
    g = cat["geneimprint_gene"]
    assert g["hgnc_id"].is_unique and not (g["imprinted"] & g["imprint_predicted"]).any()


def test_real_epifactors_mapping(run_offline):
    cat = run_offline[0]["catalogues"]
    ent = cat["epifactors_entries"]
    for kind in E.EPIFACTORS_FILES:
        assert (ent["epifactors_table"] == kind).sum() == len(pd.read_csv(E.epifactors_path(kind), dtype=str))
    valid = set(cat["hgnc"]["hgnc_id"])
    assert set(ent["hgnc_id"].dropna()) <= valid
    g = cat["epifactors_gene"]
    assert g["hgnc_id"].is_unique
    assert (g["chromatin_regulator_no_rna_mod"] <= g["chromatin_regulator"]).all()
    assert g["chromatin_regulator_incl_histone_lncrna"].all()


def test_real_episignature_table_verified_against_source(run_offline):
    cat = run_offline[0]["catalogues"]
    info = cat["levy_info"]
    # the number of parsed table rows equals the number of episignatures stated in the article's abstract
    assert info["n_episignatures_stated_in_abstract"] is not None
    assert info["n_table_rows"] == info["n_episignatures_stated_in_abstract"] == len(cat["levy_table"])
    assert "episignatures" in info["article_title"].lower()
    epi = cat["episignature"]
    assert set(epi["mapping_rule"]) <= {"approved_symbol", "previous_symbol", "alias_symbol", "region_not_gene",
                                        "unmapped"}
    assert set(epi["hgnc_id"].dropna()) <= set(cat["hgnc"]["hgnc_id"])
    assert epi["table_row"].nunique() == info["n_table_rows"]       # every row yields at least one token
    assert epi.loc[epi["mapping_rule"] == "region_not_gene", "hgnc_id"].isna().all()


def test_disease_universe_is_the_m0_universe(run_offline):
    ov = pd.read_csv(RESULTS / "m0" / "overlap_enrichment.csv")
    n_m0 = int(ov.loc[ov["analysis"].str.contains("curated disease genes"), "N"].iloc[0])
    summ = json.loads((OUT / "m13_summary.json").read_text())
    assert summ["n_disease_universe"] == n_m0
    uni = pd.read_csv(OUT / "imprinting_vs_universe.csv")
    d = uni[uni["universe"].str.startswith("M0 disease-gene universe")]
    assert (d["n_universe"] == n_m0).all()
    m0row = ov[ov["analysis"].str.contains("curated disease genes")].iloc[0]
    assert int(d.loc[d["gene_set"] == "all_amc", "n_set_in_universe"].iloc[0]) == int(m0row["n"])
    assert int(d.loc[d["gene_set"] == "all_scoliosis", "n_set_in_universe"].iloc[0]) == int(m0row["K"])
    assert int(d.loc[d["gene_set"] == "intersection", "n_set_in_universe"].iloc[0]) == int(m0row["k"])


# ------------------------------------------------------------------------ outputs and invariants
def test_result_files_and_schemas(run_offline):
    for f in RESULT_FILES:
        assert (OUT / f).exists(), f
    for f in M13_PROCESSED:
        assert (PROCESSED / f).exists(), f
    ann = pd.read_parquet(PROCESSED / "m13_gene_annotations.parquet")
    harm = pd.read_parquet(PROCESSED / "harmonized_gene_sets.parquet")
    assert len(ann) == len(harm) == 1116 and ann["hgnc_id"].is_unique
    assert set(ann["hgnc_id"]) == set(harm["hgnc_id"])
    assert ann["partition"].value_counts().to_dict() == {"scoliosis_only": 675, "amc_sc_intersection": 229,
                                                         "amc_only": 212}
    flags = ["imprinted", "imprint_predicted", "imprinted_or_predicted", "imprinted_lenient", "chromatin_regulator",
             "chromatin_regulator_no_rna_mod", "chromatin_regulator_incl_histone_lncrna", "episignature_levy2022"]
    for f in flags:
        assert ann[f].dtype == bool, f
    assert not (ann["imprinted"] & ann["imprint_predicted"]).any()
    assert (ann["imprinted"] <= ann["imprinted_lenient"]).all()
    assert (ann["chromatin_regulator_no_rna_mod"] <= ann["chromatin_regulator"]).all()
    assert (ann["chromatin_regulator"] <= ann["chromatin_regulator_incl_histone_lncrna"]).all()
    for f in RESULT_FILES + ["m13_summary.json"]:
        assert "SYNTHETIC" not in (OUT / f).read_text()


def test_annotations_are_id_joins_of_the_catalogues(run_offline):
    """Flags recomputed independently from the mapped catalogues, by HGNC ID."""
    ann = pd.read_parquet(PROCESSED / "m13_gene_annotations.parquet").set_index("hgnc_id")
    gi = pd.read_parquet(PROCESSED / "m13_geneimprint_hgnc.parquet").dropna(subset=["hgnc_id"])
    imp = set(gi.loc[gi["status"] == "Imprinted", "hgnc_id"])
    pred = set(gi.loc[gi["status"] == "Predicted", "hgnc_id"]) - imp
    assert set(ann.index[ann["imprinted"]]) == imp & set(ann.index)
    assert set(ann.index[ann["imprint_predicted"]]) == pred & set(ann.index)
    ef = pd.read_parquet(PROCESSED / "m13_epifactors_hgnc.parquet").dropna(subset=["hgnc_id"])
    main = set(ef.loc[ef["epifactors_table"] == "main", "hgnc_id"])
    assert set(ann.index[ann["chromatin_regulator"]]) == main & set(ann.index)
    assert set(ann.index[ann["chromatin_regulator_incl_histone_lncrna"]]) == set(ef["hgnc_id"]) & set(ann.index)
    ep = pd.read_parquet(PROCESSED / "m13_episignature_catalogue.parquet").dropna(subset=["hgnc_id"])
    assert set(ann.index[ann["episignature_levy2022"]]) == set(ep["hgnc_id"]) & set(ann.index)
    lst = pd.read_csv(OUT / "episignature_list_genes.csv")
    assert set(lst["hgnc_id"]) == set(ann.index[ann["episignature_levy2022"]])
    assert lst[["syndrome", "signature", "omim", "source"]].notna().all().all()
    summ = pd.read_csv(OUT / "set_content_summary.csv")
    masks = {"intersection": ann["partition"] == "amc_sc_intersection", "amc_only": ann["partition"] == "amc_only",
             "scoliosis_only": ann["partition"] == "scoliosis_only", "all_amc": ann["in_A"],
             "all_scoliosis": ann["in_S"], "all_list_genes": pd.Series(True, index=ann.index)}
    for r in summ.itertuples():
        assert r.n_genes == int(masks[r.gene_set].sum())
        assert r.n_flag == int(ann.loc[masks[r.gene_set], r.flag].sum())


def test_contrast_tables_are_internally_consistent(run_offline):
    res = run_offline[0]
    ann = pd.read_parquet(PROCESSED / "m13_gene_annotations.parquet")
    for f in ("imprinting_contrast.csv", "chromatin_regulator_contrast.csv", "episignature_contrast.csv"):
        t = pd.read_csv(OUT / f)
        assert (t["n_intersection"] + t["n_amc_only"] == t["n_genes"]).all()
        assert (t["n_flag_intersection"] + t["n_flag_amc_only"] == t["n_flag"]).all()
        assert t["p_fisher_two_sided"].between(0, 1).all()
        for r in t.itertuples():
            if "protein-coding genes only" in r.analysis:
                continue
            a = ann[ann["in_A"]]
            inter = a["partition"] == "amc_sc_intersection"
            assert r.n_genes == 441 and r.n_intersection == 229 and r.n_amc_only == 212
            assert r.n_flag_intersection == int((a[r.flag] & inter).sum())
            assert r.n_flag_amc_only == int((a[r.flag] & ~inter).sum())
            ref = E.fisher_2x2(r.n_flag_intersection, 229 - r.n_flag_intersection,
                               r.n_flag_amc_only, 212 - r.n_flag_amc_only)
            assert r.p_fisher_two_sided == pytest.approx(ref["p_fisher"])
            if r.firth_status == "run":
                assert r.or_adj_ci_low <= r.or_adj <= r.or_adj_ci_high and 0 <= r.p_adj <= 1
    # complete-case rule and covariates are those of M0
    m0 = json.loads((RESULTS / "m0" / "m0_summary.json").read_text())
    d = res["design"]
    assert len(d) == m0["n_contrast_complete_cases"]
    assert pd.read_csv(OUT / "imprinting_contrast.csv")["n_complete_cases"].eq(len(d)).all()
    for c in M0.COVARS:
        assert abs(d[c].mean()) < 1e-9 and d[c].std(ddof=0) == pytest.approx(1.0)


def test_adjusted_model_reproduced_with_stats_module(run_offline):
    """The adjusted chromatin-regulator estimate equals a direct Firth fit with the four M0 covariates."""
    d = run_offline[0]["design"]
    ann = pd.read_parquet(PROCESSED / "m13_gene_annotations.parquet")
    x = d["hgnc_id"].map(dict(zip(ann["hgnc_id"], ann["chromatin_regulator"]))).to_numpy(float)
    y = d["in_S"].to_numpy(float)
    assert 0 < x.sum() < len(x), "indicator constant: this invariant test needs a non-constant flag"
    X = d[["const"] + M0.COVARS].assign(cat=x)
    fit = S.firth_logistic(X, y, test=["cat"]).set_index("term").loc["cat"]
    row = pd.read_csv(OUT / "chromatin_regulator_contrast.csv").iloc[0]
    assert row["or_adj"] == pytest.approx(float(np.exp(fit["beta"])), rel=1e-9)
    assert row["p_adj"] == pytest.approx(float(fit["p_plrt"]), rel=1e-9)
    # Firth penalized score is zero at the solution (numerical correctness of the fit)
    from scipy.special import expit
    Xm = X.to_numpy(float)
    beta = S.firth_logistic(X, y, test=[])["beta"].to_numpy()
    pi = expit(Xm @ beta)
    w = pi * (1 - pi)
    h = np.einsum("ij,jk,ik->i", Xm, np.linalg.inv((Xm.T * w) @ Xm), Xm) * w
    assert np.abs(Xm.T @ (y - pi + h * (0.5 - pi))).max() < 1e-7


def test_primary_test_json_schema_and_decision_rule(run_offline):
    p = json.loads((OUT / "m13_primary_test.json").read_text())
    keys = {"step", "question", "primary_test", "design_logged_utc", "n_total", "n_by_group", "effect_name",
            "effect", "ci95", "p_value", "outcome", "reason_if_not_assessable", "covariate_adjusted", "caveats"}
    assert keys <= set(p)
    assert p["step"] == "M13" and p["covariate_adjusted"] is False
    assert p["n_total"] == sum(p["n_by_group"].values()) == 441
    assert p["n_by_group"] == {"intersection": 229, "amc_only": 212}
    assert p["outcome"] in {"supported", "not supported", "not assessable"}
    assert isinstance(p["caveats"], list) and p["caveats"] and len(p["ci95"]) == 2
    row = pd.read_csv(OUT / "imprinting_contrast.csv").iloc[0]
    assert row["role"] == "primary" and row["flag"] == "imprinted"
    m = int(row["n_flag"])
    assert sum(p["n_imprinted_by_group"].values()) == m
    # the decision is the pre-registered rule applied to the table, whatever the data are
    if m < M13.MIN_IMPRINTED_AMC:
        assert p["outcome"] == "not assessable" and p["p_value"] is None and p["effect"] is None
        assert p["reason_if_not_assessable"]
    else:
        assert p["p_value"] == pytest.approx(row["p_fisher_two_sided"])
        expect = "supported" if (row["p_fisher_two_sided"] < 0.05 and row["odds_ratio_fisher"] > 1) else "not supported"
        assert p["outcome"] == expect and p["reason_if_not_assessable"] == ""
    pw = json.loads((OUT / "power_min_detectable_or.json").read_text())
    assert pw["m_imprinted_amc"] == m and pw["alpha"] == 0.05 and pw["power_target"] == 0.80
    if pw["min_detectable_or_greater"] is not None:
        assert E.fisher_power(229, 212, m, pw["min_detectable_or_greater"]) >= 0.80
    else:
        assert m == 0 or E.fisher_power(229, 212, m, 1e6) < 0.80
    json.loads((OUT / "m13_primary_test.json").read_text(), parse_constant=lambda c: pytest.fail(f"non-finite {c}"))


def test_design_was_logged_and_is_referenced(run_offline):
    log = (REPO_ROOT / "CHANGELOG_m13.md").read_text()
    assert f"logged {M13.DESIGN_LOGGED_UTC.replace('+00:00', '')}" in log.replace("+00:00", "")
    assert log.index("## 1. Design (pre-registration)") < log.index("## 2. Deviations")
    p = json.loads((OUT / "m13_primary_test.json").read_text())
    assert p["design_logged_utc"] == M13.DESIGN_LOGGED_UTC
    assert "not assessable if m < 6" in log


def test_named_noncoding_table_schema(run_offline):
    t = pd.read_csv(OUT / "scoliosis_only_noncoding_imprinted_loci.csv")
    assert t["symbol_named_in_task"].tolist() == list(M13.NAMED_NONCODING)
    hg = run_offline[0]["catalogues"]["hgnc"].set_index("hgnc_id")
    for r in t.dropna(subset=["hgnc_id"]).itertuples():
        assert hg.loc[r.hgnc_id, "symbol"] == r.symbol_named_in_task          # looked up, then carried by ID
        assert r.hgnc_locus_group == hg.loc[r.hgnc_id, "locus_group"]
    ann = pd.read_parquet(PROCESSED / "m13_gene_annotations.parquet").set_index("hgnc_id")
    for r in t[t["in_catalogue"]].itertuples():
        assert ann.loc[r.hgnc_id, "partition"] == r.partition


def test_runner_is_offline_and_byte_reproducible(run_offline):
    _, h1, h2 = run_offline
    assert h1 == h2 and len(h1) == len(RESULT_FILES) + len(M13_PROCESSED)


def test_power_by_m_table(run_offline):
    t = pd.read_csv(OUT / "power_by_m.csv")
    assert t["m_imprinted_amc"].tolist() == list(M13.POWER_M_GRID)
    g = t["min_detectable_or_greater"]
    assert g.isna().iloc[0]                                         # m = 5: below the design minimum
    assert g.iloc[1:].notna().all()        # not monotone in m: the exact test is discrete
    for r in t.dropna(subset=["min_detectable_or_greater"]).itertuples():
        assert E.fisher_power(229, 212, r.m_imprinted_amc, r.min_detectable_or_greater) >= 0.80
        assert E.fisher_power(229, 212, r.m_imprinted_amc, r.min_detectable_or_greater * 0.999) < 0.80
        # brute force: smallest count in the intersection that rejects in the pre-stated direction
        k = next(k for k in range(r.m_imprinted_amc + 1) if k > r.m_imprinted_amc * 229 / 441
                 and _fisher_p_brute(k, 229 - k, r.m_imprinted_amc - k, 212 - r.m_imprinted_amc + k) < 0.05)
        assert k == r._4
