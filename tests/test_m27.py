"""M27 gate: Mendelian randomisation estimators, LD clumping, harmonisation, colocalisation code and the runner.

Tests assert invariants, schemas, agreement with closed-form or brute-force values, and reproducibility.  They never
assert an empirical outcome.  Every fixture built inside this file is SYNTHETIC (random numbers or hand-written
values) and is never written to results/.
"""
import gzip
import hashlib
import io
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import statsmodels.api as sm
from scipy import stats

from amc_sc import EXTERNAL, PROCESSED, RESULTS, coloc, ldpanel as L, m27, mr, mr_data as D, mr_sources as S
from amc_sc import fetch as F

ROOT = Path(__file__).resolve().parents[1]
OUT = RESULTS / "m27"
CACHE = EXTERNAL / "m27"


# ----------------------------------------------------------------------------------------- SYNTHETIC fixtures
def synthetic_summary(n=40, theta=0.4, seed=7, pleiotropy=0.0):
    """SYNTHETIC per-instrument summary statistics with a known causal effect ``theta``."""
    rng = np.random.default_rng(seed)
    bx_true = rng.normal(0.05, 0.015, n) * rng.choice([-1, 1], n)
    sx = np.full(n, 0.004)
    sy = rng.uniform(0.01, 0.03, n)
    bx = bx_true + rng.normal(0, sx)
    by = theta * bx_true + pleiotropy + rng.normal(0, sy)
    return bx, by, sx, sy


def synthetic_genotypes(n_var=120, n=200, block=6, seed=3):
    """SYNTHETIC allele counts with LD inside consecutive blocks of ``block`` variants."""
    rng = np.random.default_rng(seed)
    g = np.empty((n_var, n), dtype=np.int8)
    for b in range(0, n_var, block):
        base = rng.binomial(2, rng.uniform(0.15, 0.5), n)
        for j in range(b, min(b + block, n_var)):
            flip = rng.random(n) < 0.12
            g[j] = np.where(flip, rng.binomial(2, 0.3, n), base)
    return g


def write_plink(prefix: Path, g: np.ndarray, chrom, pos, a1, a2):
    """Write a SYNTHETIC PLINK 1 file set (copies of A1 in ``g``)."""
    with open(prefix.with_suffix(".bed"), "wb") as fh:
        fh.write(L.MAGIC)
        fh.write(L.encode_rows(g).tobytes())
    pd.DataFrame({"chr": chrom, "id": [f"{c}:{p}:{y}:{x}" for c, p, x, y in zip(chrom, pos, a1, a2)], "cm": 0,
                  "pos": pos, "a1": a1, "a2": a2}).to_csv(prefix.with_suffix(".bim"), sep="\t", header=False,
                                                          index=False)
    prefix.with_suffix(".fam").write_text("".join(f"S{i} S{i} 0 0 0 -9\n" for i in range(g.shape[1])))


# --------------------------------------------------------------------------------------------- estimators
def test_ivw_closed_form_two_instruments():
    bx, by, sy = np.array([0.1, 0.2]), np.array([0.05, 0.08]), np.array([0.01, 0.02])
    w = 1 / sy ** 2
    b = (w * bx * by).sum() / (w * bx * bx).sum()          # = (50 + 40) / (100 + 100) = 0.45
    r = mr.ivw(bx, by, sy)
    assert r["b"] == pytest.approx(0.45, abs=1e-12) and b == pytest.approx(0.45, abs=1e-12)
    assert r["se_fixed"] == pytest.approx(1 / np.sqrt(200.0), abs=1e-12)
    q = ((by - 0.45 * bx) ** 2 * w).sum()                  # (0.005/0.01)^2 + (0.01/0.02)^2 = 0.5
    assert r["Q"] == pytest.approx(0.5, abs=1e-10) and q == pytest.approx(0.5, abs=1e-10)
    assert r["se"] == pytest.approx(r["se_fixed"])          # Q / df < 1: no deflation below the fixed-effect SE


def test_ivw_equal_ratios_and_single_instrument():
    bx = np.array([0.1, -0.2, 0.3])
    r = mr.ivw(bx, 0.7 * bx, np.array([0.01, 0.02, 0.03]))
    assert r["b"] == pytest.approx(0.7) and r["Q"] == pytest.approx(0, abs=1e-12) and r["I2"] == 0.0
    one = mr.ivw([0.1], [0.05], [0.02])
    ratio, se1, _ = mr.wald_ratio([0.1], [0.05], [0.01], [0.02])
    assert one["b"] == pytest.approx(ratio[0]) and one["se"] == pytest.approx(se1[0])


def test_ivw_matches_independent_weighted_regression():
    bx, by, sx, sy = synthetic_summary()
    r = mr.ivw(bx, by, sy)
    fit = sm.WLS(by, bx.reshape(-1, 1), weights=1 / sy ** 2).fit()
    sigma = np.sqrt(fit.scale)
    assert r["b"] == pytest.approx(fit.params[0], rel=1e-10)
    assert r["se_fixed"] == pytest.approx(fit.bse[0] / sigma, rel=1e-10)
    assert r["se"] == pytest.approx(fit.bse[0] / min(1.0, sigma), rel=1e-10)
    assert r["Q"] == pytest.approx(sigma ** 2 * (len(bx) - 1), rel=1e-10)
    assert r["Q_p"] == pytest.approx(stats.chi2.sf(r["Q"], len(bx) - 1))
    assert r["se"] >= r["se_fixed"]


def test_ivw_random_effects_inflation():
    bx, by, sx, sy = synthetic_summary(pleiotropy=0.0)
    by = by + np.random.default_rng(1).normal(0, 0.05, len(by))       # SYNTHETIC over-dispersion
    r = mr.ivw(bx, by, sy)
    assert r["phi"] > 1 and r["se"] == pytest.approx(r["se_fixed"] * np.sqrt(r["Q"] / r["Q_df"]))
    assert r["I2"] == pytest.approx((r["Q"] - r["Q_df"]) / r["Q"])


def test_egger_matches_independent_regression_and_exact_line():
    bx, by, sx, sy = synthetic_summary(pleiotropy=0.01)
    r = mr.egger(bx, by, sx, sy)
    sgn = np.sign(bx)
    fit = sm.WLS(by * sgn, sm.add_constant(bx * sgn), weights=1 / sy ** 2).fit()
    sigma = np.sqrt(fit.scale)
    assert r["intercept"] == pytest.approx(fit.params[0], rel=1e-9)
    assert r["b"] == pytest.approx(fit.params[1], rel=1e-9)
    assert r["se"] == pytest.approx(fit.bse[1] / min(1.0, sigma), rel=1e-9)
    assert r["intercept_se"] == pytest.approx(fit.bse[0] / min(1.0, sigma), rel=1e-9)
    assert r["intercept_p"] == pytest.approx(2 * stats.t.sf(abs(r["intercept"] / r["intercept_se"]), len(bx) - 2))
    x = np.array([0.02, 0.05, 0.08, 0.11])
    exact = mr.egger(x, 0.01 + 0.5 * x, np.full(4, 0.001), np.full(4, 0.01))
    assert exact["intercept"] == pytest.approx(0.01, abs=1e-12) and exact["b"] == pytest.approx(0.5, abs=1e-10)
    assert exact["Q"] == pytest.approx(0, abs=1e-12)


def test_egger_invariant_to_allele_coding():
    bx, by, sx, sy = synthetic_summary()
    a = mr.egger(bx, by, sx, sy)
    flip = np.where(np.arange(len(bx)) % 3 == 0, -1.0, 1.0)
    b = mr.egger(bx * flip, by * flip, sx, sy)
    assert a["b"] == pytest.approx(b["b"]) and a["intercept"] == pytest.approx(b["intercept"])
    i1, i2 = mr.ivw(bx, by, sy), mr.ivw(bx * flip, by * flip, sy)
    assert i1["b"] == pytest.approx(i2["b"]) and i1["se"] == pytest.approx(i2["se"])


def test_weighted_median_hand_values():
    assert mr.weighted_median_point([1.0, 2.0, 3.0], [1, 1, 1]) == pytest.approx(2.0)
    assert mr.weighted_median_point([3.0, 1.0, 2.0], [1, 1, 1]) == pytest.approx(2.0)      # order-free
    # weights 1 and 3: cumulative mid-points 0.125 and 0.625 -> 0 + (0.5 - 0.125) / 0.5 = 0.75
    assert mr.weighted_median_point([0.0, 1.0], [1, 3]) == pytest.approx(0.75)
    assert mr.weighted_median_point([5.0], [2]) == 5.0


def test_weighted_median_and_mode_resist_invalid_minority():
    rng = np.random.default_rng(11)
    n = 50
    bx = rng.uniform(0.04, 0.08, n)
    sx, sy = np.full(n, 0.002), np.full(n, 0.004)
    by = 0.3 * bx + rng.normal(0, 0.001, n)
    by[:15] += 0.05                                         # SYNTHETIC: 30 percent invalid instruments
    med = mr.weighted_median(bx, by, sx, sy, n_boot=200)
    mode = mr.weighted_mode(bx, by, sx, sy, n_boot=200)
    assert abs(med["b"] - 0.3) < 0.1 and abs(mode["b"] - 0.3) < 0.1
    assert abs(mr.ivw(bx, by, sy)["b"] - 0.3) > abs(med["b"] - 0.3)


def test_weighted_mode_point_identical_and_bimodal():
    assert mr.weighted_mode_point(np.full(8, 0.25), np.full(8, 0.1)) == pytest.approx(0.25, abs=1e-6)
    b = np.r_[np.full(12, 1.0) + np.linspace(-0.01, 0.01, 12), np.full(5, 3.0) + np.linspace(-0.01, 0.01, 5)]
    assert abs(mr.weighted_mode_point(b, np.full(17, 0.1)) - 1.0) < 0.2


def test_bootstrap_is_seeded():
    bx, by, sx, sy = synthetic_summary()
    a, b = mr.run_all(bx, by, sx, sy, n_boot=100), mr.run_all(bx, by, sx, sy, n_boot=100)
    pd.testing.assert_frame_equal(a, b)
    assert list(a.method) == ["IVW (multiplicative random effects)", "IVW (fixed effect)", "MR-Egger",
                              "Weighted median", "Weighted mode"]
    assert np.allclose(a.ci_hi - a.b, 1.959963984540054 * a.se)


def test_estimators_recover_known_effect_on_synthetic_data():
    bx, by, sx, sy = synthetic_summary(n=400, theta=0.4, seed=5)
    t = mr.run_all(bx, by, sx, sy, n_boot=200).set_index("method")
    for m in ("IVW (multiplicative random effects)", "Weighted median"):
        assert abs(t.loc[m, "b"] - 0.4) < 4 * t.loc[m, "se"] + 0.02


def test_mvmr_reduces_to_ivw_and_matches_regression():
    bx, by, sx, sy = synthetic_summary()
    one = mr.mvmr_ivw(bx.reshape(-1, 1), by, sy)
    r = mr.ivw(bx, by, sy)
    assert one.b[0] == pytest.approx(r["b"]) and one.se[0] == pytest.approx(r["se"])
    rng = np.random.default_rng(2)
    B = np.column_stack([bx, rng.normal(0, 0.05, len(bx))])
    y = B @ np.array([0.4, -0.2])
    exact = mr.mvmr_ivw(B, y, sy, ["a", "b"])
    assert np.allclose(exact.b, [0.4, -0.2])
    noisy = y + rng.normal(0, sy)
    fit = sm.WLS(noisy, B, weights=1 / sy ** 2).fit()
    got = mr.mvmr_ivw(B, noisy, sy)
    assert np.allclose(got.b, fit.params) and np.allclose(got.se, fit.bse / min(1.0, np.sqrt(fit.scale)))


def test_leave_one_out_matches_direct_refits():
    bx, by, sx, sy = synthetic_summary(n=12)
    loo = mr.leave_one_out(bx, by, sy)
    for i in (0, 5, 11):
        m = np.arange(12) != i
        assert loo.b[i] == pytest.approx(mr.ivw(bx[m], by[m], sy[m])["b"])


# --------------------------------------------------------------------------------------------- diagnostics
def test_r2_and_steiger_formulas():
    assert mr.r2_from_z(10.0, 1002)[()] == pytest.approx(100 / 1100)
    n_x, n_y = 100_000, 20_000
    bx, sx = np.array([0.05, 0.04]), np.array([0.005, 0.005])          # z = 10, 8
    by, sy = np.array([0.01, 0.0]), np.array([0.01, 0.01])            # z = 1, 0
    s = mr.steiger(bx, sx, n_x, by, sy, n_y)
    r2x = 100 / (100 + n_x - 2) + 64 / (64 + n_x - 2)
    r2y = 1 / (1 + n_y - 2)
    assert s["r2_exposure"] == pytest.approx(r2x) and s["r2_outcome"] == pytest.approx(r2y)
    z = (np.arctanh(np.sqrt(r2x)) - np.arctanh(np.sqrt(r2y))) / np.sqrt(1 / (n_x - 3) + 1 / (n_y - 3))
    assert s["steiger_z"] == pytest.approx(z) and s["correct_direction"]
    assert list(s["pass_mask"]) == [True, True] and s["share_instruments_correct"] == 1.0


def test_f_statistics_and_variance_explained():
    f = mr.f_statistics([0.1, 0.2], [0.01, 0.04])
    assert f["F_mean"] == pytest.approx((100 + 25) / 2) and f["F_min"] == pytest.approx(25)
    assert mr.variance_explained([0.1], [0.5]) == pytest.approx(2 * 0.25 * 0.01)


def test_power_formula_is_self_consistent():
    r2, nc, nk = 0.02, 1500, 12000
    b = mr.min_detectable_log_or(r2, nc, nk)
    k = nc / (nc + nk)
    assert b == pytest.approx((stats.norm.isf(0.025) + stats.norm.ppf(0.8)) / np.sqrt((nc + nk) * r2 * k * (1 - k)))
    assert mr.power_for_log_or(b, r2, nc, nk) == pytest.approx(0.80, abs=1e-3)
    assert mr.power_for_log_or(0.0, r2, nc, nk) == pytest.approx(0.05, abs=1e-12)
    assert mr.min_detectable_log_or(4 * r2, nc, nk) == pytest.approx(b / 2)


def test_se_from_odds_ratio_and_p():
    beta, se = 0.1, 0.02
    p = 2 * stats.norm.sf(beta / se)
    b, s = mr.se_from_or_p([np.exp(beta), np.exp(-beta), 1.0, 1.2], [p, p, 1.0, 1.0])
    assert b[0] == pytest.approx(beta) and s[0] == pytest.approx(se, rel=1e-9)
    assert b[1] == pytest.approx(-beta) and s[1] == pytest.approx(se, rel=1e-9)
    assert np.isnan(s[2]) and np.isnan(s[3])


# --------------------------------------------------------------------------------------------- harmonisation
def test_allele_relation_and_palindromes():
    rel = mr.allele_relation(["A", "A", "A", "A", "A", "a"], ["G", "G", "G", "G", "G", "g"],
                             ["A", "G", "T", "C", "C", "A"], ["G", "A", "C", "T", "A", "G"])
    assert list(rel) == [1, -1, 1, -1, 0, 1]
    assert list(mr.is_palindromic(["A", "C", "A", "G"], ["T", "G", "G", "T"])) == [True, True, False, False]
    assert list(mr.is_snp_pair(["A", "AT", "C", "A", "N"], ["G", "A", "C", "-", "A"])) == [True, False, False, False,
                                                                                         False]


def test_pos_key_and_keep_mask():
    k = S.pos_key(["1", "22", "X", "chr3", "0", "23"], ["100", "5", "7", "9", "1", "1"])
    assert list(k) == [10**10 + 100, 22 * 10**10 + 5, -1, 3 * 10**10 + 9, -1, -1]
    c = S.SOURCES["grip_r"]["cols"]
    chunk = pd.DataFrame({c["chr"]: ["1", "1", "2", "X"], c["pos"]: ["10", "20", "30", "40"],
                          c["beta"]: ["0.06", "0.01", "0.0", "0.9"], c["se"]: ["0.01", "0.01", "0.01", "0.01"]})
    m = S.keep_mask("grip_r", chunk, np.array([2 * 10**10 + 30]))
    assert list(m) == [True, False, True, True]             # chi2 36 >= 29.7168; position kept; X by chi2 only
    cov = S.keep_mask("height", chunk, np.array([2 * 10**10 + 30]))
    assert list(cov) == [False, False, True, False]
    assert stats.chi2.sf(S.CHI2_GWS, 1) == pytest.approx(5e-8, rel=1e-4)


def test_write_extract_keeps_verbatim_rows(tmp_path, monkeypatch):
    monkeypatch.setattr(S, "EXTERNAL", tmp_path)
    monkeypatch.setattr(F, "MANIFEST", tmp_path / "MANIFEST.json")
    c = S.SOURCES["grip_r"]["cols"]
    head = "\t".join([c["chr"], c["pos"], c["ea"], c["oa"], c["beta"], c["se"], c["eaf"], c["nlp"], "low_confidence"])
    lines = [head, "1\t10\tA\tG\t0.06\t0.01\t0.3\t9\tFalse", "1\t20\tA\tG\t0.001\t0.01\t0.3\t0.1\tFalse",
             "2\t30\tC\tT\t0.0\t0.01\t0.2\t0\tTrue"]
    body = gzip.compress(("\r\n".join(lines) + "\r\n").encode())       # SYNTHETIC file with CRLF line ends
    up = {"sha256": hashlib.sha256(body).hexdigest(), "md5": hashlib.md5(body).hexdigest(), "bytes": len(body),
          "md5_verified_against_publisher": False, "last_modified": None, "retrieved_utc": "SYNTHETIC"}
    p = S.write_extract("grip_r", body, up, np.array([2 * 10**10 + 30]), "SYNTHETIC test filter")
    got = gzip.decompress(p.read_bytes()).decode().split("\r\n")
    assert got == [lines[0], lines[1], lines[3], ""]
    rec = json.loads((tmp_path / "MANIFEST.json").read_text())[S.extract_name("grip_r")]
    assert rec["rows_read"] == 3 and rec["rows_kept"] == 2 and rec["upstream_sha256"] == up["sha256"]
    assert rec["sha256"] == hashlib.sha256(p.read_bytes()).hexdigest()
    assert S.have_extract("grip_r")
    assert list(S.gws_keys("grip_r", body)) == [10**10 + 10]


# --------------------------------------------------------------------------------------------- LD and clumping
def test_bed_round_trip_and_bitwise_decode(tmp_path):
    rng = np.random.default_rng(0)
    g = rng.integers(0, 3, size=(17, 203)).astype(np.int8)
    g[2, 7] = g[9, 202] = -1                                # SYNTHETIC missing genotypes
    packed = L.encode_rows(g)
    assert packed.shape == (17, L.bytes_per_variant(203)) == (17, 51)
    assert (L.decode_rows(packed, 203) == g).all()
    code_to_count = {0: 2, 1: -1, 2: 1, 3: 0}               # PLINK 1: 00 hom A1, 01 missing, 10 het, 11 hom A2
    brute = [[code_to_count[(int(packed[v, s // 4]) >> (2 * (s % 4))) & 3] for s in range(203)] for v in range(17)]
    assert (np.array(brute) == g).all()
    n_var = 17
    write_plink(tmp_path / "syn", g, [1] * n_var, list(range(100, 100 + n_var)), ["A"] * n_var, ["G"] * n_var)
    p = L.Panel(tmp_path / "syn")
    assert p.n == 203 and (p.G == g).all() and (p.key == 10**10 + np.arange(100, 117)).all()
    assert (tmp_path / "syn.bed").stat().st_size == 3 + 17 * 51
    ok = g[2] >= 0
    assert p.a1_freq([2])[0] == pytest.approx(g[2][ok].sum() / (2 * ok.sum()))


def test_r2_matches_numpy_corrcoef():
    g = synthetic_genotypes(30, 150)
    r2 = L.r2_pairs(g, 4, np.arange(30))
    ref = np.array([np.corrcoef(g[4], g[j])[0, 1] ** 2 for j in range(30)])
    assert np.allclose(r2, ref) and r2[4] == pytest.approx(1.0)
    z = L.standardise(g)
    assert np.allclose((z ** 2).sum(axis=1), 1.0) and np.allclose(z.sum(axis=1), 0.0)


def brute_force_clump(chrom, pos, stat, g, thr, window):
    order = sorted(range(len(stat)), key=lambda i: (-stat[i], chrom[i], pos[i]))
    alive, kept = set(order), []
    for i in order:
        if i not in alive:
            continue
        kept.append(i)
        alive.discard(i)
        for j in list(alive):
            if chrom[j] == chrom[i] and abs(pos[j] - pos[i]) <= window \
                    and not (np.corrcoef(g[i], g[j])[0, 1] ** 2 < thr):
                alive.discard(j)
    return kept


@pytest.mark.parametrize("thr,window", [(0.001, 10_000_000), (0.1, 10_000_000), (0.5, 50_000)])
def test_clump_matches_brute_force(thr, window):
    g = synthetic_genotypes()
    rng = np.random.default_rng(9)
    n = len(g)
    chrom = np.repeat([1, 2], n // 2)
    pos = np.tile(np.arange(n // 2) * 20_000 + 1000, 2)
    stat = rng.uniform(30, 200, n)
    kept = L.clump(chrom, pos, stat, L.standardise(g), thr, window)
    assert list(kept) == brute_force_clump(chrom, pos, stat, g, thr, window)
    assert kept[0] == int(np.argmax(stat))
    for a in range(len(kept)):
        for b in range(a):
            i, j = kept[a], kept[b]
            if chrom[i] == chrom[j] and abs(pos[i] - pos[j]) <= window:
                assert np.corrcoef(g[i], g[j])[0, 1] ** 2 < thr


def test_distance_prune():
    chrom = np.array([1, 1, 1, 1, 2])
    pos = np.array([100, 500_000, 1_200_000, 2_500_000, 100])
    stat = np.array([50.0, 90.0, 40.0, 30.0, 10.0])
    kept = L.distance_prune(chrom, pos, stat, 1_000_000)
    assert sorted(kept) == [1, 3, 4]                         # 0 and 2 lie within 1 Mb of the strongest variant


def test_ld_decay_on_synthetic_blocks():
    g = synthetic_genotypes(600, 300, block=5)
    pos = np.arange(600) * 1000
    d = L.ld_decay(L.encode_rows(g), pos, 300, n_variants=60, bins=((0, 30_001), (100_000, 500_000)))
    assert d["pairs_0_30001"] > 0 and 0 <= d["mean_r2_100000_500000"] < 0.05


def test_select_instruments_applies_every_design_rule(tmp_path):
    """SYNTHETIC exposure, outcome and panel: one variant per exclusion rule plus two valid ones."""
    rng = np.random.default_rng(4)
    pos = np.array([1000, 2000, 3000, 4000, 5000, 6000, 7000, 8000, 30_000_000])
    chrom = np.array([1, 1, 1, 1, 1, 1, 1, 1, 6])
    ea = np.array(["A", "A", "A", "A", "A", "A", "C", "A", "A"])
    oa = np.array(["G", "T", "G", "G", "G", "G", "T", "G", "G"])
    x = pd.DataFrame({"key": chrom * 10**10 + pos, "chr": chrom, "pos": pos, "ea": ea, "oa": oa,
                      "b": [0.06, 0.07, 0.01, 0.08, 0.09, 0.065, 0.075, 0.085, 0.1], "se": 0.01,
                      "eaf": [0.3, 0.3, 0.3, 0.3, 0.004, 0.3, 0.3, 0.3, 0.3],
                      "low_conf": [False, False, False, True, False, False, False, False, False]})
    #  0 valid (outcome alleles swapped) | 1 palindromic | 2 not significant | 3 low confidence | 4 MAF < 0.01
    #  5 absent from outcome | 6 outcome alleles incompatible | 7 valid, strand-flipped outcome | 8 MHC
    y = pd.DataFrame({"key": x.key.drop(index=5).to_numpy(), "ea": ["G", "A", "A", "A", "A", "A", "T", "A"],
                      "oa": ["A", "T", "G", "G", "G", "C", "C", "G"],
                      "b": [0.2, 0.1, 0.1, 0.1, 0.1, 0.1, 0.3, 0.1], "se": 0.05})
    g = rng.integers(0, 3, size=(9, 80)).astype(np.int8)     # independent SYNTHETIC genotypes
    write_plink(tmp_path / "p", g, list(chrom), list(pos), list(ea), list(oa))
    panel = L.Panel(tmp_path / "p")
    ins, f = D.select_instruments(x, y, panel, gws=(x.b / x.se).to_numpy() ** 2 >= S.CHI2_GWS, r2=0.9)
    assert f["genome_wide_significant"] == 8 and f["maf_ge_0.01"] == 7 and f["not_low_confidence"] == 6
    assert f["not_palindromic"] == 5 and f["outside_mhc"] == 4 and f["present_in_outcome"] == 3
    assert f["alleles_compatible"] == 2 and f["present_in_panel"] == 2 and f["independent_instruments"] == 2
    assert list(ins.pos) == [1000, 8000]
    assert ins.by.tolist() == pytest.approx([-0.2, 0.3]) and ins.outcome_alleles_swapped.tolist() == [True, False]
    dup = pd.concat([y, y.iloc[[0]]], ignore_index=True)     # duplicated outcome position is dropped
    ins2, _ = D.select_instruments(x, dup, panel, gws=(x.b / x.se).to_numpy() ** 2 >= S.CHI2_GWS, r2=0.9)
    assert list(ins2.pos) == [8000]


def test_exposure_scale_rule():
    f = np.array([0.2, 0.3, 0.5, 0.02])
    n = 10_000.0
    for sd, unit in ((1.0, True), (11.0, False), (0.67, False)):
        x = pd.DataFrame({"eaf": f, "n": n, "se": sd / np.sqrt(2 * f * (1 - f) * n)})
        s = D.exposure_scale(x)
        assert s["s"] == pytest.approx(sd) and s["taken_as_sd_units"] is unit and s["n_variants_used"] == 3
        assert s["divisor"] == pytest.approx(1.0 if unit else sd)


# --------------------------------------------------------------------------------------------- colocalisation
def test_log_abf_equals_ratio_of_normal_densities():
    beta, se, w = 0.12, 0.03, 0.15
    direct = stats.norm.logpdf(beta, 0, np.sqrt(se ** 2 + w ** 2)) - stats.norm.logpdf(beta, 0, se)
    assert coloc.log_abf(beta, se, w) == pytest.approx(direct)


def test_coloc_closed_form_one_and_two_variants():
    a, b = 3.0, 2.0
    p1, p2, p12 = 1e-4, 2e-4, 1e-5
    r = coloc.coloc_abf([a], [b], p1, p2, p12)
    den = 1 + p1 * np.exp(a) + p2 * np.exp(b) + p12 * np.exp(a + b)
    assert r["PP_H0"] == pytest.approx(1 / den) and r["PP_H1"] == pytest.approx(p1 * np.exp(a) / den)
    assert r["PP_H3"] == 0.0 and r["PP_H4"] == pytest.approx(p12 * np.exp(a + b) / den)
    l1, l2 = np.array([4.0, 0.5]), np.array([0.2, 5.0])
    r = coloc.coloc_abf(l1, l2, p1, p2, p12)
    e1, e2 = np.exp(l1), np.exp(l2)
    h = np.array([1, p1 * e1.sum(), p2 * e2.sum(), p1 * p2 * (e1.sum() * e2.sum() - (e1 * e2).sum()),
                  p12 * (e1 * e2).sum()])
    assert np.allclose([r[f"PP_H{i}"] for i in range(5)], h / h.sum())
    assert sum(r[f"PP_H{i}"] for i in range(5)) == pytest.approx(1.0)
    with pytest.raises(ValueError):
        coloc.coloc_abf([1.0, 2.0], [1.0])


# --------------------------------------------------------------------------------------------- runner, real data
@pytest.fixture(scope="module")
def run_twice():
    def digest():
        return {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(OUT.glob("*")) if p.is_file()}
    m27.run()
    first = digest()
    primary = m27.run()
    return first, digest(), primary


def test_run_is_reproducible(run_twice):
    first, second, _ = run_twice
    assert first == second and len(first) >= 12
    for name in ("m27_primary_test.json", "mr_estimates.csv", "mr_analyses.csv", "mr_instruments.csv",
                 "mr_leave_one_out.csv", "mvmr_estimates.csv", "not_assessed.csv", "access_log.csv",
                 "data_sources.csv", "ld_panel_verification.csv", "ld_panel_ensembl_crosscheck.csv",
                 "outcome_allele_orientation.json", "exposure_scale.csv", "exposure_availability.csv"):
        assert name in first
    avail = pd.read_csv(OUT / "exposure_availability.csv")
    assert {"source", "entries", "entries_matching_grip_strength", "note"} <= set(avail.columns) and len(avail) >= 6


def test_primary_record_schema_and_logic(run_twice):
    p = json.loads((OUT / "m27_primary_test.json").read_text())
    for k in ("step", "question", "primary_test", "design_logged_utc", "n_total", "n_by_group", "effect_name",
              "effect", "ci95", "p_value", "outcome", "reason_if_not_assessable", "covariate_adjusted", "caveats"):
        assert k in p
    assert p["step"] == "M27" and p["covariate_adjusted"] is False and isinstance(p["caveats"], list)
    assert p["outcome"] in ("supported", "not supported", "not assessable")
    if p["outcome"] == "not assessable":
        assert p["p_value"] is None and p["reason_if_not_assessable"]
    else:
        assert p["n_total"] >= m27.MIN_INSTRUMENTS and 0 <= p["p_value"] <= 1
        assert (p["outcome"] == "supported") == (p["p_value"] < 0.05)
        assert p["ci95"][0] < p["effect"] < p["ci95"][1]
        est = pd.read_csv(OUT / "mr_estimates.csv")
        row = est[(est.analysis_id == "P_grip_right_on_AIS_EUR")].iloc[0]
        assert row.method.startswith("IVW (multiplicative") and row.p == pytest.approx(p["p_value"], rel=1e-8)
        assert row.odds_ratio == pytest.approx(p["effect"], rel=1e-8)
    design = re.search(r"Design logged \(UTC\): (\S+)", (ROOT / "CHANGELOG_m27.md").read_text()).group(1)
    assert design == p["design_logged_utc"] == m27.DESIGN_UTC


def test_design_precedes_every_download(run_twice):
    man = json.loads((EXTERNAL.parent / "MANIFEST.json").read_text())
    design = pd.Timestamp(m27.DESIGN_UTC)
    stamps = [pd.Timestamp(v["retrieved_utc"]) for k, v in man.items()
              if k.startswith("m27/GCST") or k.startswith("m27/ldpanel")]
    assert stamps and all(t > design for t in stamps)


def test_estimates_table_invariants(run_twice):
    e = pd.read_csv(OUT / "mr_estimates.csv")
    assert list(e.columns) == m27.EST_COLS
    assert set(e["class"]) <= {"primary", "sensitivity", "secondary", "exploratory"}
    assert (e[e["class"] == "primary"].analysis_id == "P_grip_right_on_AIS_EUR").all()
    assert e.p.between(0, 1).all() and (e.se > 0).all() and (e.n_instruments >= m27.MIN_INSTRUMENTS).all()
    assert np.allclose(e.ci_hi - e.b, 1.959963984540054 * e.se) and np.allclose(e.b - e.ci_lo, 1.959963984540054 * e.se)
    binary = e.odds_ratio.notna()
    assert np.allclose(e.odds_ratio[binary], np.exp(e.b[binary]))
    assert (e.groupby("analysis_id").method.nunique() == 5).all()
    assert e.p_value_label.str.contains("uncorrected|raw").all()
    assert not e[e["class"] != "primary"].p_value_label.str.contains("primary test;").any()
    cross = e[e.analysis_id.str.contains("cross_ancestry")]
    assert not cross.ancestry_compatible.any()


def test_instruments_obey_the_design(run_twice):
    ins = pd.read_csv(OUT / "mr_instruments.csv")
    ana = pd.read_csv(OUT / "mr_analyses.csv").set_index("analysis_id")
    assert not mr.is_palindromic(ins.effect_allele, ins.other_allele).any()
    assert mr.is_snp_pair(ins.effect_allele, ins.other_allele).all()
    assert not ((ins.chr == 6) & ins.pos.between(25_000_000, 34_000_000)).any()
    assert (ins.F >= S.CHI2_GWS - 1e-6).all()
    fwd = ins[ins.eaf_exposure.notna()]
    assert (np.minimum(fwd.eaf_exposure, 1 - fwd.eaf_exposure) >= 0.01).all()
    assert not ins.duplicated(["analysis_id", "chr", "pos"]).any()
    counts = ins.groupby("analysis_id").size()
    assert (counts == ana["n_instruments"].reindex(counts.index)).all()
    panels = {"EUR": L.Panel(CACHE / "ldpanel" / "EUR_m27_subset"), "EAS": L.Panel(CACHE / "ldpanel" / "EAS_m27_subset")}
    for aid, d in ins.groupby("analysis_id"):
        sel = ana.loc[aid, "selection"]
        if not sel.startswith("LD clumping"):
            for _, c in d.groupby("chr"):
                assert (np.diff(np.sort(c.pos.to_numpy())) > 1_000_000).all()
            continue
        thr = float(re.search(r"r2 < ([0-9.]+)", sel).group(1))
        panel = panels[re.search(r"\((\w+) panel\)", sel).group(1)]
        lookup = pd.Series(np.arange(len(panel.bim)), index=panel.bim["id"])
        idx = lookup[d.panel_id].to_numpy()
        z = L.standardise(panel.G[idx])
        r2 = (z @ z.T) ** 2
        near = (d.chr.to_numpy()[:, None] == d.chr.to_numpy()[None, :]) & \
               (np.abs(d.pos.to_numpy()[:, None] - d.pos.to_numpy()[None, :]) <= 10_000_000)
        np.fill_diagonal(near, False)
        assert (r2[near] < thr).all(), aid


def test_analysis_table_and_not_assessed(run_twice):
    ana = pd.read_csv(OUT / "mr_analyses.csv")
    assert set(ana.status) <= {"assessed", "not assessable"}
    assert ((ana.status == "assessed") == (ana.n_instruments >= m27.MIN_INSTRUMENTS)).all()
    funnel = [c for c in ana.columns if c.startswith("funnel_")]
    f = ana.dropna(subset=funnel)[funnel].to_numpy()
    assert (np.diff(f[:, 1:], axis=1) <= 0).all()            # each selection step can only remove variants
    na = pd.read_csv(OUT / "not_assessed.csv")
    assert na.item.str.startswith("S5").any() and na.item.str.startswith("S6").any()
    assert na.reason.str.len().min() > 10


def test_orientation_record(run_twice):
    o = json.loads((OUT / "outcome_allele_orientation.json").read_text())
    passing = [c for c, v in o["conventions"].items() if v["n"] >= 10 and v["share_same_sign"] >= 0.90]
    assert o["adopted"] == (passing[0] if len(passing) == 1 else None)
    for v in o["conventions"].values():
        assert 0 <= v["share_same_sign"] <= 1
    c = o["gcst008789_or_refers_to_a1_catalog_check"]
    assert c["n_checked"] >= c.get("n_consistent", 0) >= 0


def test_sources_access_log_and_manifest(run_twice):
    src = pd.read_csv(OUT / "data_sources.csv")
    assert list(src.key) == S.PRIORITY
    got = src[src.retrieved]
    assert got.upstream_sha256.str.fullmatch(r"[0-9a-f]{64}").all() and (got.rows_kept <= got.rows_read).all()
    man = json.loads((EXTERNAL.parent / "MANIFEST.json").read_text())
    mine = json.loads((EXTERNAL.parent / "MANIFEST_m27_entries.json").read_text())
    assert mine and all(man[k] == v for k, v in mine.items())
    for name, rec in mine.items():
        path = EXTERNAL / name
        assert path.exists(), name
        assert F.sha256_file(path) == rec["sha256"], name
    for _, r in got.iterrows():
        assert r.extract in mine and mine[r.extract]["upstream_md5"] == r.upstream_md5
        published = S.SOURCES[r.key]["md5"]
        assert published is None or published == r.upstream_md5
    log = pd.read_csv(OUT / "access_log.csv")
    assert {"utc", "host", "url", "purpose", "outcome"} <= set(log.columns) and len(log) >= 20
    assert not log.host.str.contains("storage.googleapis.com").any()


def test_stored_exposure_rows_satisfy_the_filter(run_twice):
    ais = np.union1d(S.gws_keys("ais_eur"), S.gws_keys("ais_jp"))
    for key in S.CANDIDATE_EXPOSURES:
        if not S.have_extract(key):
            continue
        x = D.load_exposure(key)
        assert ((x.chi2 >= S.CHI2_GWS - 1e-9) | x.key.isin(ais)).all(), key


def test_panel_subsets_are_well_formed(run_twice):
    ver = pd.read_csv(OUT / "ld_panel_verification.csv").set_index("population")
    for pop, n in (("EUR", 503), ("EAS", 504)):
        prefix = CACHE / "ldpanel" / f"{pop}_m27_subset"
        p = L.Panel(prefix)
        assert p.n == n == ver.loc[pop, "samples"] and len(p.bim) == ver.loc[pop, "subset_variants"]
        assert prefix.with_suffix(".bed").stat().st_size == 3 + len(p.bim) * L.bytes_per_variant(n)
        assert (p.bim["id"] == p.bim["chr"].astype(str) + ":" + p.bim["pos"].astype(str) + ":" + p.bim["a2"] + ":"
                + p.bim["a1"]).all()
        assert (p.G >= 0).all() and re.fullmatch(r"[0-9a-f]{64}", ver.loc[pop, "archive_sha256"])
        maf = np.minimum(p.a1_freq(), 1 - p.a1_freq())
        assert maf.min() >= 0.01 - 1e-9                      # panel filter: MAF >= 0.01 within the population
    x = pd.read_csv(OUT / "ld_panel_ensembl_crosscheck.csv")
    assert x.r2_panel.between(0, 1 + 1e-9).all() and x.r2_ensembl.between(0, 1).all()


def test_stopping_rule_r2_terms_absent(run_twice):
    for p in OUT.glob("*"):
        text = p.read_text().lower()
        assert "chondrocyte" not in text and "osteoblast" not in text, p.name
