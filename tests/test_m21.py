"""M21 gate: stability predictions of the hub alleles, mechanism-label contrast, blebbistatin pocket conservation.

Tests assert invariants, schemas, numerical correctness against brute force or independent implementations,
and reproducibility. No test asserts an empirical outcome. Fixtures marked SYNTHETIC are invented inputs used only
to exercise code; they are never written to results/. The predictors themselves (ThermoMPNN in the conda
environment ``m21-stab``, the compiled EvoEF2) are not run by the gate; their output tables are checked.
"""
import gzip
import hashlib
import itertools
import json
import re

import numpy as np
import pandas as pd
import pytest
from scipy import stats as st

from amc_sc import EXTERNAL, PROCESSED, RESULTS, REPO_ROOT
from amc_sc import fetch as F
from amc_sc import m21 as M21
from amc_sc import m21_predict as MP
from amc_sc import pocket as PK
from amc_sc import stabpred as SP
from amc_sc import stabstats as SS

OUT = RESULTS / "m21"
RESULT_FILES = ["variant_stability.csv", "unit_table.csv", "mechanism_contrasts.csv", "entity_class_contrasts.csv",
                "posthoc_contrasts.csv", "per_protein_contrasts.csv", "label_counts.csv", "ddg_descriptive.csv",
                "predictor_agreement.csv", "benchmark_s669.csv", "benchmark_s669_predictions.csv",
                "interface_structures.csv", "pocket_residues_1YV3.csv", "pocket_conservation_long.csv",
                "pocket_conservation_by_isoform.csv", "pocket_conservation_summary.csv", "m21_primary_test.json",
                "m21_sources.json"]

# ----------------------------------------------------------------------------- SYNTHETIC fixtures
SYNTHETIC_PDB = "\n".join([
    "MODEL        1",
    "ATOM      1  N   GLY A   5       0.000   0.000   0.000  1.00 10.00           N",
    "ATOM      2  CA  GLY A   5       1.458   0.000   0.000  1.00 10.00           C",
    "ATOM      3  CA AALA A   6       3.000   1.000   0.000  0.60 10.00           C",
    "ATOM      4  CA BSER A   6       3.100   1.100   0.000  0.40 10.00           C",
    "HETATM    5  CA  MSE A   8       6.000   2.000   0.000  1.00 10.00           C",
    "HETATM    6 SE   MSE A   8       7.000   3.000   0.000  1.00 10.00          SE",
    "ATOM      7  CA  LYS A   8A      9.000   2.000   0.000  1.00 10.00           C",
    "ATOM      8  CA  TRP B   1       0.000   9.000   0.000  1.00 10.00           C",
    "HETATM    9  O   HOH A 101       0.000   5.000   0.000  1.00 10.00           O",
    "ENDMDL",
    "MODEL        2",
    "ATOM      1  CA  GLY A   5       9.000   9.000   9.000  1.00 10.00           C",
    "ENDMDL"]) + "\n"

SYNTHETIC_EVOEF2_STDOUT = """interS_hbscsc_phi     =               -0.00
----------------------------------------------------
Total                 =             -475.68

Time spent: 0.17
"""


def _synthetic_contrast(seed=0, shift=0.0, sizes=((4, 12), (3, 9), (6, 20))):
    """SYNTHETIC stratified two-class data."""
    rng = np.random.default_rng(seed)
    y, x, s = [], [], []
    for k, (n1, n0) in enumerate(sizes):
        y += list(rng.normal(k, 1 + 0.5 * k, n1) + shift) + list(rng.normal(k, 1, n0))
        x += [1] * n1 + [0] * n0
        s += [f"P{k}"] * (n1 + n0)
    return np.array(y), np.array(x), np.array(s)


@pytest.fixture(scope="module")
def result():
    return M21.run()


def _hashes():
    files = [OUT / f for f in RESULT_FILES] + [PROCESSED / "m21_variant_stability.parquet"]
    return {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in files}


# ----------------------------------------------------------------------------- PDB helpers
def test_clean_pdb_chain_on_synthetic_file():
    text, residues = SP.clean_pdb_chain(SYNTHETIC_PDB, "A")
    assert residues == [(5, "", "GLY"), (6, "", "ALA"), (8, "", "MET"), (8, "A", "LYS")]
    lines = text.strip().splitlines()
    assert lines[-1] == "END" and len(lines) == 7                    # second model, chain B, water, altloc B dropped
    assert all(l.startswith("ATOM  ") for l in lines[:-1])
    assert any(l[12:16] == " SD " and l[17:20] == "MET" for l in lines)   # selenium renamed
    assert all(l[16] == " " for l in lines[:-1])
    assert SP.clean_pdb_chain(SYNTHETIC_PDB, "Z")[1] == []


def test_seq_index_map_matches_thermompnn_parser_logic():
    residues = [(5, "", "GLY"), (6, "", "ALA"), (8, "", "MET"), (8, "A", "LYS"), (11, "", "TRP")]
    # brute force: sequence runs over 5..11, missing numbers take one gap position each
    expect, idx = {}, 0
    for num in range(5, 12):
        present = sorted(i for n, i, _ in residues if n == num)
        if not present:
            idx += 1
        for ins in present:
            expect[(num, ins)] = idx
            idx += 1
    assert SP.seq_index_map(residues) == expect == {(5, ""): 0, (6, ""): 1, (8, ""): 3, (8, "A"): 4, (11, ""): 7}


def test_parse_mutation_and_evoef2_output():
    assert SP.parse_mutation("S11A") == ("S", 11, "", "A")
    assert SP.parse_mutation("G44AD") == ("G", 44, "A", "D")
    assert SP.parse_mutation("K-3E") == ("K", -3, "", "E")
    with pytest.raises(ValueError):
        SP.parse_mutation("11A")
    assert SP.parse_evoef2_total(SYNTHETIC_EVOEF2_STDOUT) == -475.68
    with pytest.raises(ValueError):
        SP.parse_evoef2_total("no energy here")


# ----------------------------------------------------------------------------- statistics
def test_fixed_effects_ols_matches_statsmodels_hc3():
    import statsmodels.formula.api as smf
    y, x, s = _synthetic_contrast(seed=1, shift=0.7)
    fit = SS.fe_ols(y, x, s)
    ref = smf.ols("y ~ C(s) + x", pd.DataFrame({"y": y, "x": x, "s": s})).fit(cov_type="HC3", use_t=True)
    assert fit["beta"] == pytest.approx(ref.params["x"], abs=1e-10)
    assert fit["se_hc3"] == pytest.approx(ref.bse["x"], rel=1e-8)
    lo, hi = ref.conf_int().loc["x"]
    assert (fit["ci_lo"], fit["ci_hi"]) == pytest.approx((lo, hi), rel=1e-8)
    assert fit["p_two_sided_t"] == pytest.approx(ref.pvalues["x"], rel=1e-8)
    assert fit["df"] == len(y) - 4
    assert SS.fe_beta(y, x, s) == pytest.approx(fit["beta"], abs=1e-10)       # closed form of the same slope


def test_fixed_effects_ols_with_covariates_matches_statsmodels():
    import statsmodels.formula.api as smf
    y, x, s = _synthetic_contrast(seed=2, shift=0.3)
    rng = np.random.default_rng(5)
    c = rng.normal(size=(len(y), 2))
    fit = SS.fe_ols_cov(y, x, s, c)
    ref = smf.ols("y ~ C(s) + c0 + c1 + x", pd.DataFrame({"y": y, "x": x, "s": s, "c0": c[:, 0], "c1": c[:, 1]})
                  ).fit(cov_type="HC3", use_t=True)
    assert fit["beta"] == pytest.approx(ref.params["x"], abs=1e-10)
    assert fit["se_hc3"] == pytest.approx(ref.bse["x"], rel=1e-8)


def test_stratified_permutation_against_exact_enumeration():
    """SYNTHETIC: two strata small enough to enumerate every within-stratum relabelling."""
    y = np.array([0.1, 1.9, 0.4, 2.2, 0.3, 1.0, 5.0, 4.1, 6.3, 5.5])
    x = np.array([0, 1, 0, 1, 0, 0, 0, 1, 1, 0])
    s = np.array(["a"] * 6 + ["b"] * 4)
    obs = SS.fe_beta(y, x, s)
    exact = []
    for ca in itertools.combinations(range(6), 2):
        for cb in itertools.combinations(range(6, 10), 2):
            xp = np.zeros(10, int)
            xp[list(ca) + list(cb)] = 1
            exact.append(SS.fe_beta(y, xp, s))
    exact = np.array(exact)
    assert len(exact) == 15 * 6
    null = SS.strat_perm(y, x, s, 60000, np.random.default_rng(3))
    assert set(np.round(null, 9)) <= set(np.round(exact, 9))            # only admissible relabellings are drawn
    p_exact = np.mean(exact >= obs - 1e-12)
    assert np.mean(null >= obs - 1e-12) == pytest.approx(p_exact, abs=0.01)
    assert null.mean() == pytest.approx(exact.mean(), abs=0.02) and abs(exact.mean()) < 1e-12
    assert SS.perm_p_upper(obs, null) == (1 + np.sum(null >= obs - 1e-12)) / (len(null) + 1)
    assert SS.perm_p_two_sided(obs, null) >= SS.perm_p_upper(abs(obs), null) - 1e-12


def test_van_elteren_reduces_to_wilcoxon_in_one_stratum_and_handles_ties():
    rng = np.random.default_rng(4)
    a, b = np.round(rng.normal(0.5, 1, 9), 1), np.round(rng.normal(0, 1, 15), 1)      # SYNTHETIC, with ties
    y, x = np.concatenate([a, b]), np.array([1] * 9 + [0] * 15)
    ve = SS.van_elteren(y, x, np.array(["s"] * 24))
    ref = st.mannwhitneyu(a, b, alternative="greater", method="asymptotic", use_continuity=False)
    assert ve["p_one_sided"] == pytest.approx(ref.pvalue, rel=1e-9)
    y2, x2, s2 = _synthetic_contrast(seed=6, shift=0.0)
    flipped = SS.van_elteren(-y2, x2, s2)
    assert SS.van_elteren(y2, x2, s2)["z"] == pytest.approx(-flipped["z"], abs=1e-12)


def test_informative_strata_rule():
    s = ["a"] * 5 + ["b"] * 4 + ["c"] * 3
    x = [1, 1, 0, 0, 0] + [1, 0, 0, 0] + [0, 0, 0]
    assert SS.informative_strata(s, x, 2) == ["a"]
    assert SS.informative_strata(s, x, 1) == ["a", "b"]


def test_contrast_is_calibrated_and_detects_a_planted_shift():
    """SYNTHETIC: uniform p-values under no difference, small p-values under a planted difference."""
    ps0, ps1 = [], []
    for k in range(120):
        for shift, store in ((0.0, ps0), (1.5, ps1)):
            y, x, s = _synthetic_contrast(seed=100 + k, shift=shift)
            null = SS.strat_perm(y, x, s, 400, np.random.default_rng(k))
            store.append(SS.perm_p_upper(SS.fe_beta(y, x, s), null))
    assert 0.0 <= np.mean(np.array(ps0) < 0.05) <= 0.13                 # nominal 0.05, binomial tolerance
    assert np.mean(np.array(ps1) < 0.05) > 0.8


def test_contrast_function_minimum_counts_and_schema():
    y, x, s = _synthetic_contrast(seed=7, shift=1.0, sizes=((4, 12), (1, 9), (6, 20)))   # SYNTHETIC
    d = pd.DataFrame({"gene": s, "x": x, "v": y})
    r = M21.contrast(d, "v", "x", analysis="t", stream=99, min_per_class=10, B=500)
    assert r["strata"] == "P0;P2" and r["n_class1"] == 10 and r["n_class0"] == 32 and r["status"] == "assessed"
    assert r["ci95_lo"] < r["beta"] < r["ci95_hi"] and 0 < r["p_permutation"] <= 1
    r2 = M21.contrast(d, "v", "x", analysis="t", stream=99, min_per_class=11, B=500)
    assert r2["status"].startswith("not assessable") and np.isnan(r2["beta"]) and np.isnan(r2["p_permutation"])
    again = M21.contrast(d, "v", "x", analysis="t", stream=99, min_per_class=10, B=500)
    assert again["p_permutation"] == r["p_permutation"]                # seeded


def test_benchmark_metrics_against_scipy():
    rng = np.random.default_rng(8)                                     # SYNTHETIC
    m = rng.normal(1, 1.5, 200)
    p = 0.5 * m + rng.normal(0, 1, 200)
    g = rng.integers(0, 20, 200)
    out = SS.benchmark_metrics(p, m, g, np.random.default_rng(1), n_boot=200)
    assert out["pearson_r"] == pytest.approx(st.pearsonr(p, m).statistic)
    assert out["spearman_rho"] == pytest.approx(st.spearmanr(p, m).statistic)
    assert out["rmse_kcal_per_mol"] == pytest.approx(np.sqrt(np.mean((p - m) ** 2)))
    assert out["sign_agreement"] == pytest.approx(np.mean(np.sign(p) == np.sign(m)))
    z = np.arctanh(out["pearson_r"])
    assert out["pearson_ci_fisher_lo"] == pytest.approx(np.tanh(z - 1.959964 / np.sqrt(197)))
    assert out["pearson_ci_boot_lo"] < out["pearson_r"] < out["pearson_ci_boot_hi"]


# ----------------------------------------------------------------------------- labels
def test_label_rule_truth_table():
    f = M21.allele_label
    tok = M21.inheritance_tokens
    assert tok("AD|AR|HP:0003829") == {"AD", "AR"} and tok("AD|HP:0003829") == {"AD"} and tok("") == set()
    assert f(tok("AR"), "HGNC:1", "OMIM:1", True, False)[0] == M21.LOSS
    assert f(tok("AR"), "HGNC:1", "OMIM:1", False, True)[0] == M21.UNLAB          # no loss-of-function evidence
    assert f(tok("AD"), "HGNC:1", "OMIM:1", True, True)[0] == M21.GAIN
    assert f(tok("AD"), "HGNC:1", "OMIM:1", True, False)[0] == M21.UNLAB          # no gain / DN evidence
    assert f(tok("AD|AR"), "HGNC:1", "OMIM:1", True, True)[0] == M21.UNLAB        # both inheritance modes
    assert f(tok(""), "HGNC:1", "", True, True)[0] == M21.UNLAB
    assert f(tok("AD"), M21.RYR1_HGNC, "OMIM:145600|MedGen:C1", True, False)[0] == M21.GAIN
    assert f(tok("AD"), M21.RYR1_HGNC, "OMIM:619542", True, False)[0] == M21.UNLAB
    assert f(tok("AD"), "HGNC:1", "OMIM:145600", True, False)[0] == M21.UNLAB     # the entity rule is RYR1 only
    assert M21.unit_label([M21.LOSS, M21.UNLAB]) == M21.LOSS
    assert M21.unit_label([M21.LOSS, M21.GAIN]) == M21.CONFLICT
    assert M21.unit_label([M21.UNLAB]) == M21.UNLAB


def test_labels_recomputed_independently(result):
    """Brute-force recomputation of every allele label from the M12 and M7 tables with separate code."""
    m12 = pd.read_parquet(PROCESSED / "m12_allele_labels.parquet")
    m7 = pd.read_parquet(PROCESSED / "m7_gene_mechanism_inheritance.parquet").set_index("hgnc_id")
    a = result["alleles"]
    a = a[a["in_clinvar_plp_m3"]].set_index("clinvar_variation_id")
    n = 0
    for r in m12[m12["in_clinvar_plp_m3"]].itertuples():
        parts = [t for t in r.entity_inheritance.split("|") if t]
        dom, rec = "AD" in parts, "AR" in parts
        want = M21.UNLAB
        if rec and not dom and bool(m7.loc[r.hgnc_id, "has_lof_evidence"]):
            want = M21.LOSS
        elif dom and not rec:
            if bool(m7.loc[r.hgnc_id, "has_gof_evidence"]) or bool(m7.loc[r.hgnc_id, "has_dn_evidence"]):
                want = M21.GAIN
            elif r.gene == "RYR1" and "OMIM:145600" in r.source_condition_ids.split("|"):
                want = M21.GAIN
        assert a.loc[r.clinvar_variation_id, "mechanism_label"] == want
        n += 1
    assert n == 448
    # no loss-type label in a gene without M7 loss-of-function evidence, and unit labels follow the allele labels
    for unit, g in a.groupby("unit_id"):
        assert g["unit_mechanism_label"].nunique() == 1
        assert g["unit_mechanism_label"].iloc[0] == M21.unit_label(g["mechanism_label"])
    extra = result["alleles"][~result["alleles"]["in_clinvar_plp_m3"]]
    assert len(extra) == 10 and set(extra["mechanism_label"]) == {M21.UNLAB}


# ----------------------------------------------------------------------------- predictor tables and assembly
def test_hub_input_residues_match_the_alphafold_models():
    """Every substitution addresses a residue of the stated model whose amino acid equals the reference."""
    inp = pd.read_csv(MP.HUB_INPUT)
    assert len(inp) == 448 and not inp.duplicated(["uniprot_acc", "position", "ref", "alt"]).any()
    pd.testing.assert_frame_equal(inp, MP.hub_input().reset_index(drop=True), check_dtype=False)
    for mf, g in inp.groupby("model_file"):
        ca = {}
        for line in SP.read_text(EXTERNAL / "alphafold" / mf).splitlines():
            if line.startswith("ATOM") and line[12:16] == " CA ":
                ca[int(line[22:26])] = SP.THREE2ONE[line[17:20]]
        assert all(ca[r.resseq] == r.ref for r in g.itertuples())
        assert all(m == f"{r}{q}{a}" for m, r, q, a in zip(g["mutation"], g["ref"], g["resseq"], g["alt"]))


def test_predictor_tables_cover_all_inputs():
    inp = pd.read_csv(MP.HUB_INPUT)
    for path in (MP.HUB_TM, MP.HUB_EV):
        t = pd.read_csv(path)
        assert len(t) == len(inp) and not t.duplicated(["model_file", "mutation"]).any()
        assert set(zip(t["model_file"], t["mutation"])) == set(zip(inp["model_file"], inp["mutation"]))
        assert ((t["status"] == "ok") == t["ddg"].notna()).all()
    s = MP.s669_table()
    assert len(s) == 669 and s["pdb_id"].nunique() == 94
    raw = pd.read_csv(MP.S669_CSV, index_col=0)
    assert np.allclose(s["ddg_measured"], -raw["DDG"])                  # benchmark file: negative = destabilising
    for path in (MP.S669_TM, MP.S669_EV):
        t = pd.read_csv(path, dtype={"pdb_id": str, "chain": str})
        assert len(t) == 669 and ((t["status"] == "ok") == t["ddg"].notna()).all()
        assert set(zip(t["pdb_id"], t["chain"], t["mutation"])) == set(zip(s["pdb_id"], s["chain"], s["mutation"]))
    assert all((MP.S669_DIR / f"{i}.pdb").exists() for i in s["pdb_id"].unique())


def test_myh3_saturation_matrix_agrees_with_the_allele_table(result):
    m = pd.read_parquet(MP.SSM_MYH3).set_index("uniprot_position")
    seq = PK.read_fasta((EXTERNAL / "uniprot/m21_P11055.fasta").read_text())[1]
    assert len(m) == len(seq) == 1940 and "".join(m["wild_type"]) == seq
    a = result["alleles"]
    for r in a[a["gene"] == "MYH3"].itertuples():
        assert m.loc[r.uniprot_position, "wild_type"] == r.ref
        assert m.loc[r.uniprot_position, f"ddg_{r.alt}"] == pytest.approx(r.ddg_thermompnn, abs=2e-4)
    wt = np.array([m.loc[i + 1, f"ddg_{aa}"] for i, aa in enumerate(seq)])
    assert np.allclose(wt, 0.0)                                         # substitution to the wild type has ddG 0


def test_allele_table_invariants(result):
    a = result["alleles"]
    coords = pd.read_parquet(RESULTS / "m3" / "variant_coordinates.parquet")
    cv = a[a["in_clinvar_plp_m3"]]
    assert len(a) == 458 and len(cv) == 448 and cv["clinvar_variation_id"].is_unique
    assert set(cv["clinvar_variation_id"]) == set(coords["clinvar_variation_id"])
    assert cv.groupby("gene").size().to_dict() == coords.groupby("gene").size().to_dict()
    c = coords.set_index("clinvar_variation_id")
    assert (cv["uniprot_position"].to_numpy() == c.loc[cv["clinvar_variation_id"], "position"].to_numpy()).all()
    assert np.allclose(cv["plddt"], c.loc[cv["clinvar_variation_id"], "plddt"])
    assert a["ddg_thermompnn"].notna().all() and a["ddg_evoef2"].notna().all()
    assert set(a["mechanism_label"]) <= {M21.LOSS, M21.GAIN, M21.UNLAB}
    assert set(a["unit_mechanism_label"]) <= {M21.LOSS, M21.GAIN, M21.UNLAB, M21.CONFLICT}
    assert set(a["interface"]) <= {"yes", "no", "not assessed"} and set(a["core"]) <= {"yes", "no", "not assessed"}
    assert set(a.loc[a["gene"].isin(["MYH3", "RYR1", "FBN2"]), "interface"]) == {"not assessed"}
    assert ((cv["core"] == "yes") == (cv["rsa"] < 0.20)).all()
    assert (a["cysteine_change"] == ((a["ref"] == "C") | (a["alt"] == "C"))).all()
    u = result["units"]
    assert len(u) == 438 and u["unit_id"].is_unique and int(u["n_alleles"].sum()) == 448
    saved = pd.read_parquet(PROCESSED / "m21_variant_stability.parquet")
    assert list(saved.columns) == list(a.columns) and len(saved) == 458
    for col in ("gene", "uniprot_acc", "uniprot_position", "ref", "alt", "ddg_thermompnn", "ddg_evoef2", "plddt",
                "rsa", "core", "interface", "mechanism_label", "entity_class"):
        assert col in saved.columns


def test_label_counts_are_consistent(result):
    c, a, u = result["counts"], result["alleles"], result["units"]
    assert int(c["n_alleles"].sum()) == 448 and int(c["n_units"].sum()) == 438
    for r in c.itertuples():
        uu = u[(u["gene"] == r.gene) & (u["unit_mechanism_label"] == r.mechanism_label)]
        assert r.n_units == len(uu) and r.n_units_plddt_ge_70 == int((uu["plddt"] >= 70).sum())
        assert r.n_units_plddt_ge_90 <= r.n_units_plddt_ge_70 <= r.n_units


# ----------------------------------------------------------------------------- contrasts on the real tables
def _primary_frame(result):
    u = result["units"]
    d = u[u["unit_mechanism_label"].isin([M21.LOSS, M21.GAIN]) & (u["plddt"] >= 70)].copy()
    d["x"] = (d["unit_mechanism_label"] == M21.LOSS).astype(int)
    keep = [g for g, s in d.groupby("gene") if s["x"].sum() >= 2 and (1 - s["x"]).sum() >= 2]
    return d[d["gene"].isin(keep)]


def test_primary_estimate_recomputed_with_independent_code(result):
    row = result["contrasts"].iloc[0]
    assert row["analysis"] == "PRIMARY" and row["response"] == "ddg_thermompnn"
    d = _primary_frame(result)
    assert row["n_class1"] == int(d["x"].sum()) and row["n_class0"] == int((1 - d["x"]).sum())
    assert row["strata"] == ";".join(sorted(d["gene"].unique()))
    if row["status"] != "assessed":
        assert row["n_class1"] < M21.MIN_PER_CLASS or row["n_class0"] < M21.MIN_PER_CLASS
        return
    import statsmodels.formula.api as smf
    ref = smf.ols("ddg_thermompnn ~ C(gene) + x", d).fit(cov_type="HC3", use_t=True)
    assert row["beta"] == pytest.approx(ref.params["x"], abs=1e-9)
    lo, hi = ref.conf_int().loc["x"]
    assert (row["ci95_lo"], row["ci95_hi"]) == pytest.approx((lo, hi), rel=1e-7)
    # permutation p with explicit loops and another random stream agrees within Monte Carlo error
    rng, B, hits = np.random.default_rng(2024), 4000, 0
    y, x, g = d["ddg_thermompnn"].to_numpy(), d["x"].to_numpy(), d["gene"].to_numpy()
    obs = SS.fe_beta(y, x, g)
    for _ in range(B):
        xp = x.copy()
        for lev in np.unique(g):
            m = g == lev
            xp[m] = rng.permutation(x[m])
        hits += SS.fe_beta(y, xp, g) >= obs - 1e-12
    p = (1 + hits) / (B + 1)
    tol = 5 * np.sqrt(max(row["p_permutation"] * (1 - row["p_permutation"]), 1e-4) / B) + 2 / B
    assert abs(p - row["p_permutation"]) < tol


def test_contrast_tables_schema_and_logic(result):
    for name in ("contrasts", "posthoc", "entity"):
        t = result[name]
        assert {"analysis", "class1", "class0", "response", "n_class1", "n_class0", "strata", "beta", "ci95_lo",
                "ci95_hi", "p_permutation", "status", "sidedness", "min_per_class"} <= set(t.columns)
        for r in t.itertuples():
            if r.status == "assessed":
                assert r.ci95_lo <= r.beta <= r.ci95_hi and r.n_class1 >= r.min_per_class <= r.n_class0
                assert np.isnan(r.p_permutation) == bool(r.covariates)
                if not r.covariates:
                    assert 0 < r.p_permutation <= 1
            else:
                assert r.status.startswith("not assessable") and np.isnan(r.beta) and np.isnan(r.p_permutation)
    c = result["contrasts"]
    assert list(c["analysis"].str.split(" ").str[0]) == ["PRIMARY", "S1", "S2", "S3a", "S3b", "S4", "S6a", "S6b", "S6c"]
    assert "RYR1" not in c.iloc[1]["strata"] and "PIEZO2" not in c.iloc[2]["strata"]
    assert c.iloc[3]["n_total"] >= c.iloc[0]["n_total"] >= c.iloc[4]["n_total"]      # nested pLDDT filters
    assert (result["posthoc"]["label"] == "post hoc exploratory, uncorrected").all()
    pp = result["per_protein"]
    d = _primary_frame(result)
    for r in pp[pp["predictor"] == "ddg_thermompnn"].itertuples():
        if r.status == "assessed":
            g = d[d["gene"] == r.gene]
            want = g[g["x"] == 1]["ddg_thermompnn"].mean() - g[g["x"] == 0]["ddg_thermompnn"].mean()
            assert r.mean_difference == pytest.approx(want)


def test_primary_test_record(result):
    rec = json.loads((OUT / "m21_primary_test.json").read_text())
    for k in ("step", "question", "primary_test", "design_logged_utc", "n_total", "n_by_group", "effect_name",
              "effect", "ci95", "p_value", "outcome", "reason_if_not_assessable", "covariate_adjusted", "caveats"):
        assert k in rec
    assert rec["step"] == "M21" and rec["covariate_adjusted"] is False and isinstance(rec["caveats"], list)
    assert rec["outcome"] in ("supported", "not supported", "not assessable")
    row = result["contrasts"].iloc[0]
    assert rec["n_total"] == row["n_total"] == rec["n_by_group"]["loss_type"] + rec["n_by_group"]["gain_or_dn"]
    if rec["outcome"] == "not assessable":
        assert rec["p_value"] is None and rec["effect"] is None and rec["reason_if_not_assessable"]
    else:
        assert rec["predictor"]["validity_condition_met"] is True
        assert rec["p_value"] == pytest.approx(row["p_permutation"]) and rec["effect"] == pytest.approx(row["beta"])
        assert rec["ci95"][0] <= rec["effect"] <= rec["ci95"][1]
        assert (rec["outcome"] == "supported") == (rec["p_value"] < 0.05 and rec["effect"] > 0)
        assert rec["reason_if_not_assessable"] == ""
    text = (REPO_ROOT / "CHANGELOG_m21.md").read_text()
    assert f"## 1. Design, logged {rec['design_logged_utc']} (UTC)" in text
    assert rec["design_logged_utc"] == M21.DESIGN_LOGGED_UTC


def test_benchmark_table_recomputed(result):
    b, rows = result["benchmark"].set_index("predictor"), pd.read_csv(OUT / "benchmark_s669_predictions.csv")
    assert len(rows) == 669
    for name in ("ThermoMPNN", "EvoEF2"):
        col = f"ddg_{name.lower()}"
        ok = rows[col].notna()
        assert b.loc[name, "n_mapped_and_predicted"] == int(ok.sum())
        r = st.pearsonr(rows.loc[ok, col], rows.loc[ok, "ddg_measured"]).statistic
        assert b.loc[name, "pearson_r"] == pytest.approx(r, abs=1e-9)
        assert b.loc[name, "spearman_rho"] == pytest.approx(
            st.spearmanr(rows.loc[ok, col], rows.loc[ok, "ddg_measured"]).statistic, abs=1e-9)
        assert bool(b.loc[name, "valid_for_primary"]) == bool(b.loc[name, "pearson_ci_fisher_lo"] > 0)
    assert np.isnan(b.loc["EvoEF2", "rmse_kcal_per_mol"])              # EvoEF2 units are not kcal/mol


# ----------------------------------------------------------------------------- pocket
def test_pocket_on_synthetic_atoms_and_alignment():
    atoms = pd.DataFrame({                                             # SYNTHETIC
        "group": ["ATOM", "ATOM", "ATOM", "ATOM", "HETATM", "HETATM", "ATOM"],
        "element": ["C"] * 7, "atom": ["CA", "CB", "CA", "CA", "C1", "C1", "CA"], "alt": ["."] * 7,
        "comp": ["ALA", "ALA", "GLY", "LEU", "LIG", "HOH", "SER"], "asym": ["A"] * 6 + ["B"],
        "label_seq": ["1", "1", "2", "3", ".", ".", "1"], "auth_seq": ["11", "11", "12", "13", "900", "901", "1"],
        "x": [0.0, 1.0, 5.0, 20.0, 0.0, 20.0, 0.0], "y": [0.0, 0.0, 0.0, 0.0, 3.0, 1.0, 3.5], "z": [0.0] * 7,
        "model": ["1"] * 7, "entity": ["1"] * 4 + ["2", "3", "1"]})
    pk = PK.pocket_residues(atoms, "LIG", "A", cutoff=4.5)
    assert list(pk["label_seq"]) == [1] and list(pk["auth_seq"]) == [11]      # GLY at 5.83, LEU far, chain B ignored
    assert pk["min_distance"].iloc[0] == pytest.approx(3.0) and pk["n_atoms_in_contact"].iloc[0] == 2
    assert list(PK.pocket_residues(atoms, "LIG", "A", cutoff=6.0)["label_seq"]) == [1, 2]
    with pytest.raises(ValueError):
        PK.pocket_residues(atoms, "XXX", "A")
    q = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ"
    m, _ = PK.local_map(q, "GGGGG" + q + "PPPP")
    assert (m == np.arange(1, len(q) + 1) + 5).all()
    m2, _ = PK.local_map(q, q[:15] + "WWW" + q[15:])                    # insertion in the target
    assert (m2[:15] == np.arange(1, 16)).all() and (m2[15:] == np.arange(16, len(q) + 1) + 3).all()
    assert PK.read_fasta(">sp|X|Y test\nMKT\nAYI\n") == ("sp|X|Y test", "MKTAYI")
    assert PK.motor_identity(q, q, q) == 1.0


def test_pocket_recomputed_with_biopython_structure_parser(result):
    """Independent implementation: Bio.PDB structure object and NeighborSearch."""
    from Bio.PDB import MMCIFParser, NeighborSearch
    s = MMCIFParser(QUIET=True).get_structure("x", str(EXTERNAL / f"rcsb/{M21.POCKET_PDB}.cif"))
    chain = s[0][M21.POCKET_CHAIN]
    lig = [a for r in chain for a in r if r.get_resname() == M21.POCKET_LIGAND and a.element != "H"]
    prot = [a for r in chain for a in r if r.id[0] == " " and a.element != "H"]
    ns = NeighborSearch(prot)
    want = sorted({a.get_parent().id[1] for l in lig for a in ns.search(l.coord, PK.POCKET_CUTOFF)})
    pk = result["pocket"]["pocket"]
    assert len(lig) == result["pocket"]["n_ligand_atoms"] > 0
    assert list(pk["auth_seq"]) == want
    assert (pk["min_distance"] <= PK.POCKET_CUTOFF).all() and (pk["n_atoms_in_contact"] >= 1).all()
    assert all(SP.THREE2ONE[c] == r for c, r in zip(pk["residue_name"], pk["structure_residue"]))
    names = {r.id[1]: r.get_resname() for r in chain if r.id[0] == " "}
    assert all(names[a] == c for a, c in zip(pk["auth_seq"], pk["residue_name"]))


def test_pocket_conservation_tables(result):
    pk = result["pocket"]
    long, wide, summ = pk["long"], pk["wide"], pk["summary"]
    n = len(pk["pocket"])
    assert set(long["target"]) == set(M21.MYOSIN_ACC) and len(long) == n * 14 and len(wide) == n and len(summ) == 14
    seqs = {g: PK.read_fasta((EXTERNAL / f"uniprot/m21_{a}.fasta").read_text())[1] for g, a in M21.MYOSIN_ACC.items()}
    for g, a in M21.MYOSIN_ACC.items():
        header = (EXTERNAL / f"uniprot/m21_{a}.fasta").read_text().splitlines()[0]
        assert f"|{a}|" in header and "OX=9606" in header and f"GN={g}" in header
    for r in long.itertuples():
        if r.aligned:
            assert seqs[r.target][int(r.target_position) - 1] == r.target_residue
            assert r.identical_to_structure == (r.target_residue == r.structure_residue)
    myh3 = long[long["target"] == "MYH3"].set_index("pocket_label_seq")["target_residue"]
    for r in long.itertuples():
        assert r.identical_to_MYH3 == (r.aligned and r.target_residue == myh3[r.pocket_label_seq])
    s = summ.set_index("isoform")
    assert s.loc["MYH3", "n_identical_to_MYH3"] == s.loc["MYH3", "n_aligned"]
    assert s.loc["MYH3", "motor_domain_identity_to_MYH3"] == 1.0
    for g in M21.MYOSIN_ACC:
        assert s.loc[g, "n_identical_to_MYH3"] == int(long[long["target"] == g]["identical_to_MYH3"].sum())
        ndiff = len([x for x in str(s.loc[g, "pocket_differences_from_MYH3"]).split("; ") if x and x != "nan"])
        assert ndiff == s.loc[g, "n_pocket_positions"] - s.loc[g, "n_identical_to_MYH3"]
    dicty = PK.read_fasta((EXTERNAL / f"uniprot/m21_{M21.DICTY_ACC}.fasta").read_text())
    assert "Dictyostelium" in dicty[0]
    p = pk["pocket"]
    assert all(dicty[1][i - 1] == r for i, r in zip(p["p08799_position"], p["p08799_residue"]) if i)


def test_interface_structures_table(result):
    t = result["interface"]
    assert set(t["gene"]) == set(M21.HUBS)
    for r in t.itertuples():
        if r.pdb_id:
            assert r.status.startswith("assessed") and r.title and r.pdb_id in M21.interface_pdb_ids(r.uniprot_acc)
        else:
            assert r.status.startswith("not assessed")
    a = result["alleles"]
    assessed = set(t.loc[t["pdb_id"] != "", "gene"])
    assert set(a.loc[a["interface"] != "not assessed", "gene"]) <= assessed


# ----------------------------------------------------------------------------- provenance and reproducibility
def test_new_raw_files_are_in_the_manifest():
    man = F._load_manifest()
    names = [k for k in man if k.startswith(("thermompnn/", "evoef2/", "rcsb/", "uniprot/m21_", "pdbe/m21_",
                                             "europepmc/m21_"))]
    assert len(names) >= 94 + 15 + 11
    need = ["thermompnn/models/thermoMPNN_default.pt", "thermompnn/vanilla_model_weights/v_48_020.pt",
            "thermompnn/data_all/testing/s669_clean_dir.csv", SP.EVOEF2_TARBALL, "rcsb/1YV3.cif",
            "pdbe/m21_entry_summary_1yv3.json"] + [f"uniprot/m21_{a}.fasta" for a in M21.MYOSIN_ACC.values()]
    for k in need:
        assert k in man
    for k in names:
        p = EXTERNAL / k
        assert p.exists() and man[k]["bytes"] == p.stat().st_size and man[k]["sha256"] == F.sha256_file(p)
    summary = json.loads((EXTERNAL / "pdbe/m21_entry_summary_1yv3.json").read_text())["1yv3"][0]
    assert "blebbistatin" in summary["title"].lower()
    src = json.loads((OUT / "m21_sources.json").read_text())
    for name, digest in src["predictor_tables_sha256"].items():
        assert hashlib.sha256((PROCESSED / name).read_bytes()).hexdigest() == digest


def test_runner_is_offline_and_byte_reproducible(result, monkeypatch):
    """A second run with every network call disabled regenerates all outputs byte for byte."""
    import requests

    def no_network(*a, **k):
        raise AssertionError("run() must not use the network")

    assert sorted(p.name for p in OUT.iterdir()) == sorted(RESULT_FILES)
    first = _hashes()
    assert len(first) == len(RESULT_FILES) + 1
    for name in ("request", "get", "post"):
        monkeypatch.setattr(requests, name, no_network)
    monkeypatch.setattr(requests.Session, "request", no_network)
    M21.run()
    assert _hashes() == first
