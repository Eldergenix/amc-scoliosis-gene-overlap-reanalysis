"""Tests for pw_analysis.py: allele handling, sign conventions, MR estimators, coloc, LD, gates.

Run: PW_WORK=pw_work pytest -q pw_work/test_pw_analysis.py
"""
import math
import os
import sys

import numpy as np
import pandas as pd
import pytest
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pw_analysis as pa  # noqa: E402

CHAIN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "raw/ref/GRCh38_to_GRCh37.chain.gz")


# ------------------------------------------------------------------ allele harmonisation
@pytest.mark.parametrize("exp,out,beta,expected", [
    (("A", "G"), ("A", "G"), 0.3, (0.3, "match")),
    (("A", "G"), ("G", "A"), 0.3, (-0.3, "flip")),
    (("A", "G"), ("T", "C"), 0.3, (0.3, "strand_match")),
    (("A", "G"), ("C", "T"), 0.3, (-0.3, "strand_flip")),
    (("A", "G"), ("A", "C"), 0.3, (None, "mismatch")),
    (("A", "T"), ("A", "T"), 0.3, (None, "palindromic")),
    (("C", "G"), ("G", "C"), 0.3, (None, "palindromic")),
])
def test_harmonise_pair(exp, out, beta, expected):
    b, s = pa.harmonise_pair(exp[0], exp[1], out[0], out[1], beta)
    assert s == expected[1]
    if expected[0] is None:
        assert np.isnan(b)
    else:
        assert b == pytest.approx(expected[0])


def test_palindromic_and_complement():
    assert pa.is_palindromic("A", "T") and pa.is_palindromic("g", "c")
    assert not pa.is_palindromic("A", "G")
    assert not pa.is_palindromic("AT", "A")  # indels never palindromic SNVs
    assert pa.complement("ACGT") == "TGCA"


def test_sign_convention_end_to_end():
    """Exposure ALT raises protein by 0.5 SD; outcome reports the REF allele with log OR +0.1.
    So the ALT allele lowers risk (-0.1) and the per-SD causal estimate must be -0.2."""
    df = pd.DataFrame(dict(exp_ea=["T"], exp_oa=["C"], out_ea=["C"], out_oa=["T"], out_beta=[0.1]))
    h = pa.harmonise_frame(df)
    assert h.by.iloc[0] == pytest.approx(-0.1)
    r = pa.wald_ratio(0.5, h.by.iloc[0], 0.04)
    assert r["beta"] == pytest.approx(-0.2)
    # protein-lowering exposure allele: flipping both sides leaves the causal estimate unchanged
    r2 = pa.wald_ratio(-0.5, 0.1, 0.04)
    assert r2["beta"] == pytest.approx(-0.2)


# ------------------------------------------------------------------ MR estimators
def test_wald_ratio_hand():
    r = pa.wald_ratio(0.5, 0.1, 0.04)
    assert r["beta"] == pytest.approx(0.2)
    assert r["se"] == pytest.approx(0.08)
    assert r["p"] == pytest.approx(2 * stats.norm.sf(2.5))
    assert r["p"] == pytest.approx(0.0124193, rel=1e-5)


def test_ivw_hand_no_overdispersion():
    bx, by, se = [0.2, 0.4], [0.05, 0.06], [0.02, 0.03]
    r = pa.ivw(bx, by, se)
    num = 0.2 * 0.05 / 0.02 ** 2 + 0.4 * 0.06 / 0.03 ** 2       # 25 + 26.6667
    den = 0.2 ** 2 / 0.02 ** 2 + 0.4 ** 2 / 0.03 ** 2          # 100 + 177.7778
    assert r["beta"] == pytest.approx(num / den)               # 0.186
    assert r["beta"] == pytest.approx(0.186, abs=1e-12)
    assert r["se_fixed"] == pytest.approx(1 / math.sqrt(den))  # 0.06
    assert r["se_fixed"] == pytest.approx(0.06, abs=1e-12)
    # Q = ((0.25-0.186)/0.1)^2 + ((0.15-0.186)/0.075)^2 = 0.4096 + 0.2304 = 0.64 < df -> no inflation
    assert r["Q"] == pytest.approx(0.64, abs=1e-10)
    assert r["se"] == pytest.approx(r["se_fixed"])


def test_ivw_random_effects_inflation_and_regression_equivalence():
    bx = np.array([0.2, 0.3, 0.5])
    by = np.array([0.10, -0.05, 0.20])
    se = np.array([0.02, 0.02, 0.03])
    r = pa.ivw(bx, by, se)
    # weighted regression through the origin gives the same point estimate
    w = 1 / se ** 2
    b_reg = np.sum(w * bx * by) / np.sum(w * bx ** 2)
    assert r["beta"] == pytest.approx(b_reg)
    assert r["Q"] > r["Q_df"]
    assert r["se"] == pytest.approx(r["se_fixed"] * math.sqrt(r["Q"] / r["Q_df"]))
    # residual SE of the weighted regression equals sqrt(Q/df)
    resid = (by - b_reg * bx) / se
    assert math.sqrt(np.sum(resid ** 2) / 2) == pytest.approx(math.sqrt(r["Q"] / 2))


def test_mr_estimate_dispatch():
    assert pa.mr_estimate([0.5], [0.1], [0.04])["method"] == "Wald ratio"
    assert pa.mr_estimate([0.5, 0.2], [0.1, 0.05], [0.04, 0.03])["method"].startswith("IVW")


def test_bh_fdr_hand():
    p = np.array([0.01, 0.04, 0.03, 0.20])
    # sorted 0.01,0.03,0.04,0.20 -> 0.04,0.06,0.0533,0.20 -> monotone 0.04,0.0533,0.0533,0.20
    q = pa.bh_fdr(p)
    assert q == pytest.approx([0.04, 0.0533333, 0.0533333, 0.20], rel=1e-5)


# ------------------------------------------------------------------ colocalisation
def test_wakefield_hand():
    beta, se, W = 0.1, 0.05, 0.2
    V = se ** 2
    r = W ** 2 / (V + W ** 2)
    expected = 0.5 * math.log(1 - r) + 0.5 * r * (beta / se) ** 2
    assert pa.wakefield_logabf(beta, se, W) == pytest.approx(expected)


def test_coloc_hand_two_variants():
    l1 = {"a": 10.0}
    l2 = {"a": 5.0, "b": 0.0}
    p1, p2, p12 = 1e-4, 1e-4, 1e-5
    S1, S2, S12 = math.exp(10), math.exp(5) + 1, math.exp(15)
    H = np.array([1, p1 * S1, p2 * S2, p1 * p2 * (S1 * S2 - S12), p12 * S12])
    H = H / H.sum()
    pp = pa.coloc_bf(l1, l2, p1, p2, p12)
    assert [pp[f"PP.H{i}"] for i in range(5)] == pytest.approx(list(H), rel=1e-9)
    assert sum(pp.values()) == pytest.approx(1.0)


def test_coloc_separate_variants_is_h3():
    pp = pa.coloc_bf({"a": 50.0}, {"a": 0.0, "b": 30.0})
    assert pp["PP.H3"] > 0.99 and pp["PP.H4"] < 0.01


def test_coloc_shared_strong_is_h4():
    pp = pa.coloc_bf({"a": 50.0}, {"a": 30.0, "b": 0.0})
    assert pp["PP.H4"] > 0.99


# ------------------------------------------------------------------ liftover
def test_liftover_controls():
    assert os.path.exists(CHAIN), "Ensembl GRCh38_to_GRCh37 chain file must be present"
    # PCSK9 rs11591147: GRCh38 1:55039974 -> GRCh37 1:55505647 (dbSNP)
    assert pa.liftover_38_to_37("1", 55039974, CHAIN)[:2] == ("1", 55505647)
    # a site that also maps to a GRCh37 patch contig keeps the primary-assembly target
    c, p, s = pa.liftover_38_to_37("17", 41990999, CHAIN)
    assert c == "17" and p == 40143017 and s == "+"


# ------------------------------------------------------------------ LD panel reader
def _write_bed(tmp, G):
    """G: variants x samples dosage of bim a2 (0,1,2, -1 missing). Writes SNP-major PLINK1 files."""
    nvar, n = G.shape
    code = {0: 0b00, 1: 0b10, 2: 0b11, -1: 0b01}
    with open(os.path.join(tmp, "chr1.bed"), "wb") as f:
        f.write(b"\x6c\x1b\x01")
        for v in range(nvar):
            by = bytearray((n + 3) // 4)
            for i, g in enumerate(G[v]):
                by[i // 4] |= code[int(g)] << (2 * (i % 4))
            f.write(bytes(by))
    with open(os.path.join(tmp, "chr1.bim"), "w") as f:
        for v in range(nvar):
            f.write(f"1\t1:{100 + v}:A:G\t0\t{100 + v}\tG\tA\n")
    with open(os.path.join(tmp, "chr1.fam"), "w") as f:
        for i in range(n):
            f.write(f"s{i} s{i} 0 0 0 -9\n")


def test_panel_r2_matches_numpy(tmp_path):
    rng = np.random.default_rng(pa.SEED)
    n = 23
    g0 = rng.integers(0, 3, n)
    g1 = np.where(rng.random(n) < 0.8, g0, rng.integers(0, 3, n))
    g2 = rng.integers(0, 3, n)
    G = np.vstack([g0, g1, g2])
    _write_bed(str(tmp_path), G)
    P = pa.Panel(str(tmp_path))
    D = P.dosages("1", [0, 1, 2])
    # bed codes 00 = hom a1 -> dosage 0 of a2 in this reader, 11 = hom a2 -> 2
    assert np.array_equal(D, G.astype(float))
    R = P.r2("1", [0, 1, 2])
    for a in range(3):
        for b in range(3):
            assert R[a, b] == pytest.approx(np.corrcoef(G[a], G[b])[0, 1] ** 2)


def test_panel_all_heterozygous_unusable(tmp_path):
    G = np.vstack([np.ones(10, int), np.array([0, 1, 2, 0, 1, 2, 0, 1, 2, 0])])
    _write_bed(str(tmp_path), G)
    P = pa.Panel(str(tmp_path))
    assert not P.usable("1", 0) and P.usable("1", 1)
    assert np.isnan(P.r2("1", [0, 1])[0, 1])


class _FakePanel:
    def __init__(self, R):
        self.R = R

    def r2(self, chrom, idxs):
        return self.R[np.ix_(idxs, idxs)]


def test_clump_protein_greedy():
    R = np.array([[1, 0.5, 0.001], [0.5, 1, 0.002], [0.001, 0.002, 1]])
    c = pd.DataFrame(dict(variant_id=["v0", "v1", "v2", "v3"], F=[100, 90, 50, 40], chr37=["1"] * 4,
                          panel_idx=[0, 1, 2, np.nan]))
    acc, log = pa.clump_protein(c, _FakePanel(R))
    assert list(acc.variant_id) == ["v0", "v2"]
    st = dict(log)
    assert st["v1"].startswith("rejected_ld") and st["v3"] == "rejected_not_in_panel"


# ------------------------------------------------------------------ Steiger helpers
def test_population_af_and_r2_from_lor():
    assert pa.population_af(0.3, 0.1, 1.0, 0.025) == pytest.approx(0.3)
    assert pa.r2_from_lor([0.0], [0.3], 1000, 9000)[0] == pytest.approx(0.0)
    r = pa.r2_from_lor([0.2], [0.3], 1000, 9000, 0.025)[0]
    assert 0 < r < 0.01
    assert pa.r2_from_z([10.0], 1002)[0] == pytest.approx(100 / 1100)
    s = pa.steiger_test(0.05, 30000, 0.001, 13000)
    assert s["correct_direction"] and s["steiger_p"] < 1e-10


# ------------------------------------------------------------------ outcome loader and gate
def test_load_gcst90179478_effect_allele(tmp_path):
    f = tmp_path / "o.tsv"
    f.write_text("variant_id\tp_value\tchromosome\tbase_pair_location\tRef_Allele\tAlt_Allele\tAlt_Allele.1\tEFFECT_RA\tEFFECT_SE\n"
                 "rs1\t0.5\t1\t100\tC\tG\tC\t0.1\t0.05\n"
                 "rs2\t0.5\t1\t200\tA\tT\tT\t0.2\t0.05\n"
                 "rs3\t0.5\t1\t300\tA\tG\tC\t0.2\t0.05\n")
    d = pa.load_gcst90179478(str(f))
    assert list(d.out_ea) == ["C", "T"] and list(d.out_oa) == ["G", "A"]  # rs3 (allele not in pair) dropped


def test_gate_q1():
    prim = pd.DataFrame(dict(chr37=["1"] * 30, pos37=range(30), out_ea=["A"] * 30, out_oa=["G"] * 30,
                             out_beta=np.linspace(0.1, 0.3, 30), out_se=[0.05] * 30, out_p=[1e-6] * 30))
    ref_same = prim.copy()
    ref_rev = prim.assign(out_ea="G", out_oa="A")  # same effects reported for the other allele
    assert pa.gate_q1(prim, ref_same)[0]["verdict"] == "pass_as_read"
    assert pa.gate_q1(prim, ref_rev)[0]["verdict"] == "pass_reversed"
    assert pa.gate_q1(prim.head(5), ref_same.head(5))[0]["verdict"] == "fail_too_few"


# ------------------------------------------------------------------ later stages
def test_load_mvp_rows_se_from_ci(tmp_path):
    f = tmp_path / "mvp.tsv"
    # OR 0.9624639, CI 0.7716049-1.1991846 -> se = (ln hi - ln lo)/3.919928 ; p printed 0.7308
    row = ["1", "55039974", "T", "G", "0.9624639076034649", "NA", "0.015", "0.7308", "rs11591147", "1.199184554502938",
           "0.7716049382716049", "G", "444589", "0.9854", "3554", "0.9849", "441035", "0.7824", "NA", "NA", "NA", "rs", "11",
           "1_55039974_G_T"]
    f.write_text("#Q\t1:55039974\n" + "\t".join(row) + "\n")
    d = pa.load_mvp_rows(str(f))
    se = (math.log(1.199184554502938) - math.log(0.7716049382716049)) / (2 * 1.959964)
    assert d.out_se.iloc[0] == pytest.approx(se)
    assert d.out_beta.iloc[0] == pytest.approx(math.log(0.9624639076034649))
    assert 2 * stats.norm.sf(abs(d.out_beta.iloc[0] / d.out_se.iloc[0])) == pytest.approx(0.7308, abs=0.01)


def test_match_outcome_38_sign():
    A = pd.DataFrame(dict(study_locus_id=["s1"], chr38=["1"], pos38=[100], ref=["G"], alt=["T"], beta=[0.5]))
    out = pd.DataFrame(dict(chr38=["1"], pos38=[100], out_ea=["G"], out_oa=["T"], out_beta=[0.2], out_se=[0.05]))
    m, nd = pa.match_outcome_38(A, out)
    assert nd == 0 and m.by.iloc[0] == pytest.approx(-0.2) and m.harm_status.iloc[0] == "flip"


def test_match_outcome_drops_ambiguous_duplicates():
    L = pd.DataFrame(dict(study_locus_id=["s1"], chr37=["1"], pos37=[100], ea37=["T"], oa37=["G"], beta=[0.5]))
    out = pd.DataFrame(dict(chr37=["1", "1"], pos37=[100, 100], out_ea=["T", "G"], out_oa=["G", "T"],
                            out_beta=[0.2, 0.3], out_se=[0.05, 0.05]))
    m, nd = pa.match_outcome(L, out)
    assert len(m) == 0 and nd == 2


def test_risk_allele_check_rule():
    RA = pd.DataFrame(dict(chr37=["1", "2", "3"], pos37=[100, 100, 100], risk_allele=["T", "A", "C"], or_value=[1.5, 1.2, 1.1]))
    out = pd.DataFrame(dict(chr37=["1", "2", "3"], pos37=[100, 100, 100], out_ea=["T", "G", "C"], out_oa=["C", "A", "T"],
                            out_beta=[0.4, -0.2, 0.1], out_se=[0.05] * 3, out_p=[1e-6, 1e-4, 5e-4]))
    r, K = pa.risk_allele_check(RA, out)
    assert r["n_loci"] == 3 and r["agreement"] == 1.0 and r["verdict"] == "as_read"
    r2, _ = pa.risk_allele_check(RA, out.assign(out_beta=-out.out_beta))
    assert r2["verdict"] == "reversed"


def test_direction_match_rule():
    assert pa.direction_match("INHIBITOR", 0.5).startswith("matches")
    assert pa.direction_match("INHIBITOR", -0.5).startswith("opposite")
    assert pa.direction_match("AGONIST", -0.5).startswith("matches")
    assert pa.direction_match("BINDING AGENT", 0.5) == "unclear"
