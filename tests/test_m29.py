"""Gate of M29 (registration package; no hypothesis test).

Real-file tests check hashes, schemas, completeness of the scoring rules, the absence of existing outcome data and
byte-identical regeneration.  The scorer is tested on SYNTHETIC fixtures only (written to pytest's tmp_path, never to
results/); synthetic numbers are checked against brute force or the repository's own implementations, never against
an empirical outcome.
"""
import gzip
import hashlib
import io
import json
import subprocess
import sys
import tarfile

import numpy as np
import pandas as pd
import pytest
from scipy import stats as st

from amc_sc import EXTERNAL, PROCESSED, REPO_ROOT, RESULTS
from amc_sc import burden as B
from amc_sc import firthx as FX
from amc_sc import m0 as M0
from amc_sc import m29 as M
from amc_sc import registration as G
from amc_sc import registration_items as R

OUT = RESULTS / "m29"
SC = M.scorer_module()


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


@pytest.fixture(scope="module")
def manifest():
    return pd.read_csv(OUT / "registration_manifest.csv", dtype={"bytes": int})


@pytest.fixture(scope="module")
def package_members():
    with tarfile.open(OUT / "m29_registration_package.tar.gz") as t:
        return {m.name: t.extractfile(m).read() for m in t.getmembers() if m.isfile()}


# ===================================================================================== registration content
def test_every_item_has_a_complete_scoring_rule():
    problems = [p for it in R.ITEMS for p in G.validate_item(it)]
    assert problems == []
    implemented = set(SC.MEASUREMENT_RULES) | set(SC.RELEASE_RULES)
    for it in R.ITEMS:
        if it["registrable"]:
            assert it["rule_type"] in implemented, it["item_id"]
            for k in ("confirmed_if", "refuted_if", "not_assessable_if", "min_counts", "statistic"):
                assert len(it[k]) > 10, (it["item_id"], k)
        else:
            assert it["reason_not_registrable"] and it["rule_type"] == "not_registrable"


def test_model_rows_biject_with_frozen_tables():
    for step, col, n in (("m19", "prediction_id", 10), ("m20", "id", 8), ("m22", "id", 14)):
        rows = list(pd.read_csv(RESULTS / step / "predictions.csv")[col])
        spec = [it["source_row"] for it in R.ITEMS if it["source_step"] == step.upper()]
        assert len(rows) == n and sorted(rows) == sorted(spec)
    assert sum(it["registrable"] for it in R.ITEMS) == 25 and len(R.ITEMS) == 36


def test_model_rows_labelled_dimensionless():
    for it in R.ITEMS:
        if it["source_step"] in ("M19", "M20", "M22"):
            assert "dimensionless" in it["model_level"]


def test_no_item_references_existing_outcome_data():
    rs = json.loads((OUT / "release_status_at_registration.json").read_text())
    assert rs["impc"]["reference_release_R0"] == "release-25.0" == rs["impc"]["latest_release"]
    assert rs["hpo"]["reference_release_R0"] == "v2026-09-01" == rs["hpo"]["latest_release_tag"]
    assert rs["hpo"]["releases_after_v2026_09_01"] == []
    for it in R.ITEMS:
        if not it["registrable"]:
            continue
        assert it["earliest_scoring_date"] > R.FREEZE_DATE
        for ex in R.EXISTING_DATA:
            assert ex not in it["scoring_source"] or "Exclud" in it["scoring_source"], (it["item_id"], ex)
    # only release LISTINGS were fetched by this step, never release files
    assert sorted(p.name for p in (EXTERNAL / "m29").iterdir()) == ["hpo_github_releases_page1.json",
                                                                     "impc_all_data_releases_index.html"]


def test_r25_universe_definition_check():
    rr = json.loads((PROCESSED / "m29_r25_xray_reproduction.json").read_text())
    assert rr["input_sha256"] == rr["input_sha256_in_manifest"]
    assert rr["n_frozen_list"] == 5846 and rr["exact_name_rule_identical"] is True
    assert rr["n_frozen_only"] == 0 and rr["n_in_both"] == rr["n_frozen_list"]
    excl = pd.read_csv(PROCESSED / "m29_r25_xray_done_case_insensitive.csv", dtype=str)["mgi_id"]
    frozen = set(pd.read_csv(M.REG / "cg_impc_r25_xray_genes.csv", dtype=str)["mgi_id"])
    assert len(excl) == rr["n_xray_done_by_scorer_rule"] and frozen <= set(excl) and excl.is_monotonic_increasing


def test_kit_covariates_equal_m0_for_amc_genes():
    c = json.loads((OUT / "definition_checks.json").read_text())["kit_vs_m0_covariates_amc_genes"]
    for v in c.values():
        assert v["amc_genes"] == 441 and v["differ"] == 0


# ============================================================================================== hashes
def test_copies_match_sources_and_artifact_versions():
    src = pd.read_csv(M.REG / "SOURCES.csv", dtype={"bytes": int})
    prov = json.loads((PROCESSED / "m29_artifact_provenance.json").read_text())
    known = {v["version_id"]: v["sha256"] for v in prov["input_artifact_versions"] + prov["specificity_and_kit_versions"]}
    assert len(src) == 10
    for _, r in src.iterrows():
        p = M.REG / r["file"]
        assert sha(p) == r["sha256"] and p.stat().st_size == r["bytes"]
        if not r["artifact_filename"].startswith("amc_sc_analysis_kit"):
            assert known[r["version_id"]] == r["sha256"]


def test_manifest_hashes_match_repository_and_package(manifest, package_members):
    assert set(manifest["item"]) == {it["item_id"] for it in R.ITEMS} | {"supporting"}
    for _, r in manifest.iterrows():
        p = REPO_ROOT / r["repository_path"]
        assert sha(p) == r["sha256"] and p.stat().st_size == r["bytes"]
        assert hashlib.sha256(package_members[r["package_path"]]).hexdigest() == r["sha256"]
        assert str(r["frozen_utc"])[:10] <= R.FREEZE_DATE


def test_package_contents(package_members):
    root = M.PKG_ROOT
    for f in ("REGISTRATION.md", "registration_manifest.csv", "scoring_rules.csv", "scripts/score_registered.py",
              "release_status_at_registration.json", "definition_checks.json"):
        assert f"{root}/{f}" in package_members
    assert package_members[f"{root}/scripts/score_registered.py"] == M.SCORER.read_bytes()
    assert package_members[f"{root}/REGISTRATION.md"] == (OUT / "REGISTRATION.md").read_bytes()
    pc = pd.read_csv(OUT / "package_contents.csv")
    assert set(pc["member"]) == set(package_members)
    for _, r in pc.iterrows():
        assert hashlib.sha256(package_members[r["member"]]).hexdigest() == r["sha256"]


def test_package_is_deterministic_archive():
    raw = (OUT / "m29_registration_package.tar.gz").read_bytes()
    assert raw[4:8] == b"\x00\x00\x00\x00"                      # gzip mtime 0
    with tarfile.open(fileobj=io.BytesIO(gzip.decompress(raw))) as t:
        ms = t.getmembers()
    assert all(m.mtime == 0 and m.uid == 0 and m.gid == 0 for m in ms)
    assert [m.name for m in ms] == sorted(m.name for m in ms)


def test_frozen_times_and_followup_order():
    inv = pd.read_csv(OUT / "frozen_prediction_inventory.csv")
    assert inv["item_id"].is_unique and len(inv) == 36
    t = inv.set_index("item_id")["frozen_utc"]
    assert t["D-HPO-FWD"] == "2026-11-30T05:11:47.091Z" and t["CG-IMPC"] == "2026-11-30T06:23:45.972Z"
    assert t["M17-IMPC"] == t["M26-REPL"] == M.DESIGN_UTC
    prov = json.loads((PROCESSED / "m29_artifact_provenance.json").read_text())
    cg = {v["version"]: v["created_utc"] for v in prov["input_artifact_versions"] if v["filename"] == "CG_results.md"}
    pre = {v["version"]: v["created_utc"] for v in prov["input_artifact_versions"] if v["filename"] == "CG_preregistration.md"}
    assert pre[1] < cg[1]                                       # CG design v1 saved before the first CG report


def test_primary_record_schema():
    d = json.loads((OUT / "m29_primary_test.json").read_text())
    keys = {"step", "question", "primary_test", "design_logged_utc", "n_total", "n_by_group", "effect_name", "effect",
            "ci95", "p_value", "outcome", "reason_if_not_assessable", "covariate_adjusted", "caveats"}
    assert keys <= set(d)
    assert d["outcome"] == "not assessable" and d["p_value"] is None
    assert d["reason_if_not_assessable"] == "no test by design (registration step)"
    assert d["design_logged_utc"] == M.DESIGN_UTC and d["n_total"] == 36


def test_design_logged_in_changelog():
    t = (REPO_ROOT / "CHANGELOG_m29.md").read_text()
    assert f"## 0. Design (logged {M.DESIGN_UTC}" in t
    for it in R.ITEMS:
        assert f"#### {it['item_id']} " in t


def test_registration_md_structure():
    t = (OUT / "REGISTRATION.md").read_text()
    for h in ("## 1. Study information", "### 1.3 Hypotheses", "## 2. Design plan", "## 3. Sampling plan",
              "## 4. Inference criteria", "## 5. Data and files", "## 6. Timeline",
              "## 7. Deviations and disclosures known at registration", "## 8. How to score"):
        assert h in t
    for it in R.ITEMS:
        assert it["item_id"] in t
    for s in ("design-before-merge breach", "M15 was not an unseen test", "Not yet registered externally",
              "DIMENSIONLESS"):
        assert s in t


def test_scoring_rules_csv_roundtrip():
    rules = SC.load_rules(OUT / "scoring_rules.csv")
    assert set(rules) == {it["item_id"] for it in R.ITEMS}
    for it in R.ITEMS:
        assert rules[it["item_id"]]["params"] == json.loads(json.dumps(it["params"]))


def test_runner_never_reads_lineage_scores():
    """Rule R2: the runner copies genomewide_specificity.parquet as bytes and never loads it or a limb_z_* column."""
    src = (REPO_ROOT / "src" / "amc_sc" / "m29.py").read_text()
    assert "limb_z" not in src
    assert not [ln for ln in src.splitlines() if "read_parquet" in ln and "specificity" in ln]


def test_rerun_is_byte_identical():
    before = {p.name: sha(p) for p in sorted(OUT.iterdir()) if p.is_file()}
    M.run()
    after = {p.name: sha(p) for p in sorted(OUT.iterdir()) if p.is_file()}
    assert before == after and len(before) == 9


def test_cli_lists_all_items():
    r = subprocess.run([sys.executable, str(M.SCORER), "--list", "--rules", str(OUT / "scoring_rules.csv")],
                       capture_output=True, text=True, check=True)
    assert len(r.stdout.strip().splitlines()) == 36


# ======================================================================== scorer: copies equal the repository
@pytest.fixture(scope="module")
def synthetic_logit():
    """SYNTHETIC logistic data."""
    rng = np.random.default_rng(42)
    X = np.column_stack([np.ones(300), rng.normal(size=(300, 3))])
    y = (rng.random(300) < 1 / (1 + np.exp(-(X @ [-1.0, 0.8, -0.4, 0.0])))).astype(float)
    return X, y


def test_scorer_firth_equals_repository(synthetic_logit):
    X, y = synthetic_logit
    a, b = SC.firth_fit(X, y), FX.firth_fit(X, y)
    assert np.allclose(a["beta"], b["beta"], rtol=0, atol=1e-12) and abs(a["pll"] - b["pll"]) < 1e-10
    assert np.allclose(SC.profile_ci(X, y, None, 1), FX.profile_ci(X, y, None, 1), atol=1e-9)
    assert abs(SC.plrt(X, y, None, [2])["p"] - FX.plrt(X, y, None, [2])["p"]) < 1e-12


def test_scorer_burden_functions_equal_repository():
    rng = np.random.default_rng(42)                             # SYNTHETIC
    df = pd.DataFrame({"id": [f"G{i:05d}" for i in range(800)], "a": rng.normal(size=800), "b": rng.normal(size=800)})
    c1, c2 = SC.nested_cells(df, ["a", "b"], [10, 5], "id"), B.nested_cells(df, ["a", "b"], [10, 5], "id")
    assert (c1 == c2).all()
    x, g = np.round(rng.normal(size=800), 2), (rng.random(800) < 0.1).astype(int)
    v1, v2 = SC.van_elteren(x, g, c1), B.van_elteren(x, g, c2)
    for k in ("theta", "z", "p_one_sided", "cells_used", "cells_dropped"):
        assert v1[k] == pytest.approx(v2[k], abs=1e-12)
    assert SC.bootstrap_theta_ci(x, g, c1, 200, 42) == pytest.approx(B.bootstrap_theta_ci(x, g, c2, 200, 42), abs=1e-12)
    p, be = rng.random(50), rng.normal(size=50)
    assert np.allclose(SC.signed_z(p, be), B.signed_z(p, be))


def test_scorer_m0_design_equals_repository():
    gc = pd.read_parquet(REPO_ROOT / "data" / "processed" / "gene_covariates.parquet")
    a, b = SC.m0_design(gc), M0.design(gc)
    assert (a.index == b.index).all() and np.allclose(a[SC.COVARS].to_numpy(), b[SC.COVARS].to_numpy())


# ============================================================================ scorer: measurement rules (SYNTHETIC)
def _arms(xs, ps, n):
    return pd.DataFrame({"x": xs, "events": [round(p * n) for p in ps], "n": n})


def test_trend_logistic_synthetic():
    p = dict(direction="negative", min_groups=2, min_per_group=20, min_events=5, min_nonevents=5)
    assert SC.trend_logistic(_arms(np.log([1, 2, 4, 8]), [0.8, 0.6, 0.3, 0.1], 40), p)["verdict"] == "confirmed"
    assert SC.trend_logistic(_arms(np.log([1, 2, 4, 8]), [0.3, 0.3, 0.3, 0.3], 40), p)["verdict"] == "refuted"
    assert SC.trend_logistic(_arms(np.log([1, 2]), [0.5, 0.3], 10), p)["verdict"] == "not assessable"
    q = dict(direction="positive", min_groups=1, min_per_group=50, min_events=10, min_nonevents=10)
    rng = np.random.default_rng(42)
    x = rng.normal(size=80)
    d = pd.DataFrame({"x": x, "y": (rng.random(80) < 1 / (1 + np.exp(-(2 * x)))).astype(int)})
    assert SC.trend_logistic(d, q)["verdict"] == "confirmed"
    assert SC.trend_logistic(d.head(40), q)["verdict"] == "not assessable"


def test_u_shape_synthetic():
    p = dict(min_groups=4, min_span_factor=30.0, min_per_group=20, min_events=10, min_nonevents=10)
    x = np.log([0.5, 1, 2, 4, 8, 16])
    assert SC.u_shape(_arms(x, [0.7, 0.4, 0.1, 0.1, 0.4, 0.7], 60), p)["verdict"] == "confirmed"
    assert SC.u_shape(_arms(x, [0.7, 0.6, 0.5, 0.4, 0.3, 0.2], 60), p)["verdict"] == "refuted"
    assert SC.u_shape(_arms(np.log([1, 2, 4, 8]), [0.6, 0.2, 0.2, 0.6], 60), p)["verdict"] == "not assessable"


def test_two_group_fisher_and_binomial_and_existence():
    p = dict(higher_group="constant", lower_group="early", min_per_group=20, min_events=5)
    d = pd.DataFrame({"group": ["early", "constant"], "events": [2, 12], "n": [30, 30]})
    r = SC.two_group_fisher(d, p)
    assert r["p_one_sided"] == pytest.approx(st.fisher_exact([[12, 18], [2, 28]], alternative="greater")[1])
    assert r["verdict"] == "confirmed"
    b = SC.binomial_proportion(pd.DataFrame({"events": [9], "n": [12]}), dict(p0=0.5, alternative="greater", min_n=10))
    assert b["p_one_sided"] == pytest.approx(st.binomtest(9, 12, 0.5, alternative="greater").pvalue)
    assert SC.binomial_proportion(pd.DataFrame({"events": [3], "n": [8]}), dict(p0=0.5, alternative="less", min_n=10))[
        "verdict"] == "not assessable"
    assert SC.existence_count(pd.DataFrame({"events": [0], "n": [30]}), dict(min_n=30))["verdict"] == "refuted"
    assert SC.existence_count(pd.DataFrame({"events": [2], "n": [31]}), dict(min_n=30))["verdict"] == "confirmed"


def test_mh_stratified_equals_statsmodels():
    from statsmodels.stats.contingency_tables import StratifiedTable
    rows, tabs = [], []
    for s, (a, n1, c, n0) in enumerate([(8, 20, 3, 20), (12, 25, 6, 25), (5, 15, 2, 15)]):
        rows += [{"stratum": s, "group": "exposed", "events": a, "n": n1},
                 {"stratum": s, "group": "reference", "events": c, "n": n0}]
        tabs.append(np.array([[a, n1 - a], [c, n0 - c]]))
    r = SC.mh_stratified(pd.DataFrame(rows), dict(min_per_group_in_stratum=10, min_events=5))
    t = StratifiedTable(tabs)
    assert r["mh_odds_ratio"] == pytest.approx(t.oddsratio_pooled)
    assert r["z"] ** 2 == pytest.approx(t.test_null_odds(correction=False).statistic)
    assert r["verdict"] == "confirmed" and r["strata_used"] == 3


def test_interval_rule_synthetic():
    p = dict(threshold=2.0, side="below", labels=["p.R672C", "p.R672H"])
    d = pd.DataFrame({"label": ["p.R672C", "p.R672H", "p.X1"], "estimate": [1.1, 1.3, 5],
                      "ci_low": [0.9, 1.0, 4], "ci_high": [1.4, 1.8, 6]})
    r = SC.interval_vs_threshold(d, p)
    assert r["verdict"] == "confirmed" and r["ignored"] == ["p.X1"]
    d.loc[1, ["ci_low", "ci_high"]] = [2.1, 2.9]
    assert SC.interval_vs_threshold(d, p)["verdict"] == "refuted"
    d.loc[1, ["ci_low", "ci_high"]] = [1.5, 2.5]
    assert SC.interval_vs_threshold(d, p)["verdict"] == "not assessable"
    q = dict(threshold=1.0, side_by_label={"p.R672H": "above", "p.T178I": "below"}, labels=["p.R672H", "p.T178I"])
    e = pd.DataFrame({"label": ["p.R672H", "p.T178I"], "estimate": [2.5, 0.8], "ci_low": [1.5, 0.6], "ci_high": [3, 0.95]})
    assert SC.interval_vs_threshold(e, q)["verdict"] == "confirmed"


def test_slope_threshold_and_coef_difference_synthetic():
    p = dict(slope_threshold=-3.1699250014423126, min_groups=4, min_per_group=20, min_events=10, min_nonevents=10)
    dose = np.log([1.0, 1.2, 1.44, 1.728, 2.0736])
    steep = _arms(dose, [0.98, 0.85, 0.5, 0.15, 0.02], 200)
    shallow = _arms(np.log([1, 4, 16, 64, 256]), [0.9, 0.7, 0.5, 0.3, 0.1], 100)
    assert SC.logistic_slope_threshold(steep, p)["verdict"] == "confirmed"
    assert SC.logistic_slope_threshold(shallow, p)["verdict"] == "refuted"
    rng = np.random.default_rng(42)
    slow, fast = rng.normal(size=300), rng.normal(size=300)
    y = (rng.random(300) < 1 / (1 + np.exp(-(1.5 * slow + 0.0 * fast)))).astype(int)
    d = pd.DataFrame({"slow": slow, "fast": fast, "y": y, "n_measures": 4})
    q = dict(min_n=50, min_measures=3, min_events=10, min_nonevents=10)
    assert SC.logistic_coef_difference(d, q)["verdict"] == "confirmed"
    d["n_measures"] = 2
    assert SC.logistic_coef_difference(d, q)["verdict"] == "not assessable"


def test_threshold_response_synthetic():
    p = dict(min_levels=3, min_per_group=20, min_events=5)
    thr = pd.DataFrame({"level": [0, 1, 2, 3], "events": [1, 1, 8, 20], "n": [40, 40, 40, 40]})
    graded = pd.DataFrame({"level": [0, 1, 2, 3], "events": [0, 10, 18, 25], "n": [40, 40, 40, 40]})
    assert SC.threshold_response(thr, p)["verdict"] == "confirmed"
    assert SC.threshold_response(graded, p)["verdict"] == "refuted"


def test_ols_interaction_equals_statsmodels():
    import statsmodels.api as sm
    rng = np.random.default_rng(42)
    x1, x2 = rng.uniform(5, 95, 120), rng.uniform(10, 60, 120)
    y = 0.1 * x1 + 0.004 * x1 * x2 + rng.normal(size=120)
    d = pd.DataFrame({"x1": x1, "x2": x2, "y": y})
    r = SC.ols_interaction(d, dict(min_n=40, x1_range=[10.0, 90.0]))
    k = d[(d.x1 >= 10) & (d.x1 < 90)]
    f = sm.OLS(k.y, sm.add_constant(np.column_stack([k.x1, k.x2, k.x1 * k.x2]))).fit(cov_type="HC3")
    assert r["interaction"] == pytest.approx(f.params.iloc[3]) and r["se_hc3"] == pytest.approx(f.bse.iloc[3])
    assert r["n"] == len(k) and r["verdict"] == "confirmed"


def test_dispatch_refuses_pre_freeze_reports(tmp_path):
    item = {"item_id": "M19-P4", "rule_type": "binomial_proportion", "params": dict(p0=0.5, alternative="greater", min_n=10)}
    f = tmp_path / "SYNTHETIC_m19p4.csv"
    pd.DataFrame({"events": [12], "n": [14]}).to_csv(f, index=False)
    assert SC.score(item, {"data_csv": str(f), "publication_date": "2026-11-30"})["verdict"] == "not assessable"
    assert SC.score(item, {"data_csv": str(f), "publication_date": "2027-03-01"})["verdict"] == "confirmed"
    assert SC.score({"item_id": "M22-P14", "rule_type": "not_registrable", "params": {}}, {})["verdict"] == "not assessable"


def test_cli_scores_synthetic_measurement(tmp_path):
    f = tmp_path / "SYNTHETIC_m19p5.csv"
    pd.DataFrame({"group": ["early", "constant"], "events": [1, 11], "n": [25, 25]}).to_csv(f, index=False)
    cfg = tmp_path / "cfg.json"
    cfg.write_text(json.dumps({"data_csv": str(f), "publication_date": "2027-06-01"}))
    out = tmp_path / "res.json"
    subprocess.run([sys.executable, str(M.SCORER), "M19-P5", "--config", str(cfg), "--rules",
                    str(OUT / "scoring_rules.csv"), "--out", str(out)], check=True, capture_output=True)
    assert json.loads(out.read_text())["verdict"] == "confirmed"


# =============================================================================== scorer: release rules (SYNTHETIC)
SYN_OBO = """format-version: 1.2
data-version: hp/releases/2028-01-15

[Term]
id: HP:0000118
name: SYNTHETIC phenotypic abnormality

[Term]
id: HP:0002650
name: SYNTHETIC root
is_a: HP:0000118

[Term]
id: HP:9000001
name: SYNTHETIC child
alt_id: HP:9000099
is_a: HP:0002650

[Term]
id: HP:9000002
name: SYNTHETIC grandchild
is_a: HP:9000001

[Term]
id: HP:9000010
name: SYNTHETIC unrelated
is_a: HP:0000118
"""


@pytest.fixture()
def synthetic_hpo(tmp_path):
    rng = np.random.default_rng(42)
    n = 120
    rk = pd.DataFrame({"hgnc_id": [f"HGNC:{90000 + i}" for i in range(n)], "entrez_id": [str(800000 + i) for i in range(n)],
                       "score": rng.random(n), "scoliosis_rows_only_absent_2026": False})
    gain = rk["score"] + rng.normal(0, 0.25, n) > 0.75
    terms = ["HP:0002650", "HP:9000099", "HP:9000002"]
    rows = []
    for i, (e, gflag) in enumerate(zip(rk["entrez_id"], gain)):
        rows.append([e, "SYN", "HP:9000010", "x", "-", "OMIM:1"])
        if gflag:
            rows.append([e, "SYN", terms[i % 3], "x", "1/2", "OMIM:1"])
        elif i % 10 == 0:
            rows.append([e, "SYN", "HP:0002650", "x", "0/4", "OMIM:1"])      # absent row: must not count
    g2p = pd.DataFrame(rows, columns=["ncbi_gene_id", "gene_symbol", "hpo_id", "hpo_name", "frequency", "disease_id"])
    (tmp_path / "hp.obo").write_text(SYN_OBO)
    g2p.to_csv(tmp_path / "g2p.txt", sep="\t", index=False)
    rk.to_csv(tmp_path / "rank.csv", index=False)
    cfg = {"ranking_csv": str(tmp_path / "rank.csv"), "g2p": str(tmp_path / "g2p.txt"), "obo": str(tmp_path / "hp.obo"),
           "release_tag": "v2028-01-15", "release_published_utc": "2028-01-16T00:00:00Z"}
    return cfg, rk, gain.to_numpy(), g2p, tmp_path


def test_release_auroc_hpo_synthetic(synthetic_hpo):
    cfg, rk, gain, g2p, tmp = synthetic_hpo
    p = R.ITEMS[0]["params"]
    r = SC.release_auroc_hpo(cfg, p)
    assert r["events"] == int(gain.sum()) and r["branch_terms"] == 3
    s, y = rk["score"].to_numpy(), gain.astype(int)
    brute = np.mean([(a > b) + 0.5 * (a == b) for a in s[y == 1] for b in s[y == 0]])
    assert r["auroc"] == pytest.approx(brute)
    assert r["p_one_sided"] == pytest.approx(st.mannwhitneyu(s[y == 1], s[y == 0], alternative="greater",
                                                             method="asymptotic", use_continuity=False).pvalue)
    assert r["verdict"] == "confirmed"
    assert SC.count_events_hpo(cfg)["events"] == r["events"]
    old = {**cfg, "release_published_utc": "2026-11-01T00:00:00Z"}
    assert SC.release_auroc_hpo(old, p)["verdict"] == "not assessable"
    # reference release R0 that already holds 5 of the gainers: they leave the scored set
    first = g2p[g2p["ncbi_gene_id"].isin(rk.loc[gain, "entrez_id"].head(5)) & (g2p["frequency"] == "1/2")]
    first.to_csv(tmp / "r0.txt", sep="\t", index=False)
    r0 = SC.release_auroc_hpo({**cfg, "r0_g2p": str(tmp / "r0.txt"), "r0_obo": cfg["obo"]}, p)
    assert r0["removed_annotated_in_R0"] == 5 and r0["events"] == r["events"] - 5
    few = SC.release_auroc_hpo(cfg, {**p, "min_events": 1000})
    assert few["verdict"] == "not assessable"
    from sklearn.metrics import average_precision_score
    assert r["secondary"]["auprc"] == pytest.approx(average_precision_score(y, s))
    dep = SC.release_auroc_hpo({**cfg, "depth_g2p": cfg["g2p"], "depth_obo": cfg["obo"]}, p)["secondary"]["depth_comparison"]
    kept = g2p[~g2p["frequency"].str.match(r"^0/\d+$")]
    depth = kept.groupby("ncbi_gene_id")["hpo_id"].nunique()     # all synthetic terms except the root lie below HP:0000118
    dv = np.log10(1 + rk["entrez_id"].map(depth).fillna(0).to_numpy(float))
    assert dep["auroc_depth"] == pytest.approx(SC.auroc(dv, y)) and dep["auroc_frozen"] == pytest.approx(brute)


@pytest.fixture()
def synthetic_impc(tmp_path):
    """SYNTHETIC IMPC release files, MGI reports and gene tables in the real column layouts."""
    rng = np.random.default_rng(42)
    n = 400
    mgi = [f"MGI:{9000000 + i}" for i in range(n)]
    hg = [f"HGNC:{70000 + i}" for i in range(n)]
    ez = [str(600000 + i) for i in range(n)]
    ens = [f"ENSG{90000000000 + i:011d}" for i in range(n)]
    proc = np.where(np.arange(n) % 4 == 0, "Body Weight", "Body Weight|X-ray")
    proc[1] = "X-Ray (GMC)"
    pd.DataFrame({"Gene Accession Id": mgi, "Procedure Name: Successful": proc, "Other": "SYN"}).to_csv(
        tmp_path / "pc.csv.gz", index=False, compression="gzip")
    r25 = pd.DataFrame({"mgi_id": mgi[:40]})
    r25.to_csv(tmp_path / "r25.csv", index=False)
    pd.DataFrame({"mgi_id": mgi[:40] + [mgi[1], mgi[41]]}).drop_duplicates().to_csv(tmp_path / "r25x.csv", index=False)
    chond = rng.normal(size=n)
    y = rng.random(n) < 1 / (1 + np.exp(-(-1.6 + 0.9 * chond)))
    a = [[m, "X-ray", "MP:0000160"] for m, yy in zip(mgi, y) if yy]
    a += [[mgi[i], "Body Weight", "MP:0000001"] for i in range(0, n, 7)]
    pd.DataFrame(a, columns=["marker_accession_id", "procedure_name", "mp_term_id"]).to_csv(
        tmp_path / "gpa.csv.gz", index=False, compression="gzip")
    hmd = pd.DataFrame({0: "HSYN", 1: ez, 2: "msyn", 3: mgi, 4: "x"})
    hmd.loc[45, 1] = ez[46]                                            # many-to-one pair: genes 45 and 46 drop out
    hmd.to_csv(tmp_path / "hmd.rpt", sep="\t", header=False, index=False)
    cov = pd.DataFrame({"hgnc_id": hg, "symbol": "SYN", "locus_group": "protein-coding gene", "entrez_id": ez,
                        "ensembl_gene_id": ens, "location": "1p", "pubmed_count_raw": 1,
                        "pubmed_count": rng.integers(0, 500, n), "cds_length": rng.integers(300, 9000, n),
                        "LOEUF": rng.uniform(0.1, 2, n), "gtex_tau": rng.uniform(0, 1, n)})
    cov.loc[47, "locus_group"] = "non-coding RNA"
    cov.to_parquet(tmp_path / "cov.parquet")
    pd.DataFrame({"ensembl_gene_id": ens, "limb_z_chondrocyte": chond}).to_parquet(tmp_path / "spec.parquet")
    gs = pd.DataFrame({"hgnc_id": hg[:120], "in_A": [i % 3 == 0 for i in range(120)], "in_S": [i % 3 == 1 for i in range(120)],
                       "ensembl_gene_id": ens[:120]})
    gs.to_parquet(tmp_path / "gs.parquet")
    alliance = pd.DataFrame({"MGI Accession ID": mgi, "Marker Symbol": "msyn", "HGNC ID": hg})
    alliance.to_csv(tmp_path / "alliance.rpt", sep="\t", index=False)
    part = np.where(np.arange(n) % 2 == 0, "amc_sc_intersection", "amc_only")
    gcov = cov.assign(in_A=True, partition=part)
    gcov.to_parquet(tmp_path / "gcov.parquet")
    cfg = {"completeness": str(tmp_path / "pc.csv.gz"), "assertions": str(tmp_path / "gpa.csv.gz"),
           "hmd": str(tmp_path / "hmd.rpt"), "alliance": str(tmp_path / "alliance.rpt"), "r25_list": str(tmp_path / "r25.csv"),
           "r25_exclusion_list": str(tmp_path / "r25x.csv"), "covariates": str(tmp_path / "cov.parquet"),
           "specificity": str(tmp_path / "spec.parquet"), "gene_sets": str(tmp_path / "gs.parquet"),
           "gene_covariates": str(tmp_path / "gcov.parquet"), "release_name": "release-26.0",
           "release_readme_date": "2027-05-01"}
    return cfg, dict(mgi=mgi, hg=hg, proc=proc, y=y, chond=chond, n=n, cov=cov)


def test_release_firth_cg_synthetic(synthetic_impc):
    cfg, s = synthetic_impc
    p = R.ITEMS[1]["params"]
    d = SC.cg_frame(cfg, p)
    i = np.arange(s["n"])
    expect = (i >= 42) & (i % 4 != 0) & ~np.isin(i, [45, 46, 47]) & ~((i < 120) & (i % 3 != 2))
    assert set(d["hgnc_id"]) == {s["hg"][k] for k in np.flatnonzero(expect)}
    r = SC.release_firth_cg(cfg, p)
    k = np.flatnonzero(expect)
    cov = s["cov"].iloc[k]
    Z = [SC.zs(s["chond"][k])] + [SC.zs(v) for v in (np.log10(cov.cds_length), np.log10(1 + cov.pubmed_count),
                                                    cov.gtex_tau, cov.LOEUF)]
    X = np.column_stack([np.ones(len(k))] + Z)
    ref = FX.firth_table(pd.DataFrame(X, columns=["c", "x", "a", "b", "t", "l"]), s["y"][k].astype(float), ["x"]).iloc[0]
    assert r["events"] == int(s["y"][k].sum()) >= 20
    assert r["odds_ratio"] == pytest.approx(ref["odds_ratio"], rel=1e-9)
    assert r["ci95_low"] == pytest.approx(ref["ci95_low"], rel=1e-7)
    assert r["p_two_sided"] == pytest.approx(ref["p_plrt"], rel=1e-9)
    assert SC.release_firth_cg({**cfg, "release_name": "release-25.0"}, p)["verdict"] == "not assessable"
    assert SC.release_firth_cg(cfg, {**p, "min_events": 10_000})["verdict"] == "not assessable"
    assert s["mgi"][1] not in set(d.get("mgi_id", []))                 # 'X-Ray (GMC)' gene of release 25.0 excluded
    mp = cfg["completeness"].replace("pc.csv.gz", "mp.obo")
    with open(mp, "w") as fh:                                          # SYNTHETIC MP ontology with one extra descendant
        fh.write("format-version: 1.2\n\n[Term]\nid: MP:0004174\nname: S\n\n[Term]\nid: MP:0000160\nname: S\n"
                 "is_a: MP:0004174\n\n[Term]\nid: MP:9999999\nname: S\nis_a: MP:0000160\n")
    sec = SC.release_firth_cg({**cfg, "mp_obo": mp}, p)["secondary"]
    assert sec["mp_closure_at_scoring"] == ["MP:0000160", "MP:0004174", "MP:9999999"]
    assert "mp_closure_at_scoring_terms" in sec and "cg_literal_exact_xray_universe" in sec


def test_release_firth_m17_synthetic(synthetic_impc):
    cfg, s = synthetic_impc
    p = R.ITEMS[2]["params"]
    r = SC.release_firth_m17(cfg, p)
    i = np.arange(s["n"])
    new = (i >= 42) & (i % 4 != 0)
    assert r["n"] == int(new.sum()) and r["x1"] == int(s["y"][new].sum())
    assert r["n_intersection"] == int((new & (i % 2 == 0)).sum())
    assert r["verdict"] in ("confirmed", "refuted") and 0 < r["adjusted"]["p_one_sided"] < 1
    t = r["table_x_by_intersection"]
    assert r["fisher_one_sided"] == pytest.approx(st.fisher_exact(t, alternative="greater")[1])
    assert SC.release_firth_m17(cfg, {**p, "min_x1": 10_000})["verdict"] == "not assessable"


@pytest.fixture()
def synthetic_burden(tmp_path):
    rng = np.random.default_rng(42)
    n = 6000
    ens = [f"ENSG{80000000000 + i:011d}" for i in range(n)]
    cov = pd.DataFrame({"ensembl_gene_id": ens, "cds_length": rng.integers(300, 9000, n), "LOEUF": rng.uniform(0.1, 2, n)})
    cov.to_parquet(tmp_path / "cov.parquet")
    amc = np.zeros(n, bool)
    amc[:300] = True
    sonly = np.zeros(n, bool)
    sonly[300:500] = True
    pd.DataFrame({"hgnc_id": [f"HGNC:{i}" for i in range(500)], "ensembl_gene_id": ens[:500], "in_A": amc[:500]}).to_parquet(
        tmp_path / "gs.parquet")

    def table(shift, seed):
        r = np.random.default_rng(seed)
        z = r.normal(size=n) + shift * amc
        return pd.DataFrame({"ensembl_gene_id": [e + ".7" for e in ens], "p_burden": 2 * st.norm.sf(np.abs(z)), "beta_burden": z})

    table(0.6, 1).to_csv(tmp_path / "burden.csv", index=False)
    (tmp_path / "ctrl").mkdir()
    rows = []
    for k in range(25):
        rid = f"SYN{k:03d}"
        table(0.0, 100 + k).to_csv(tmp_path / "ctrl" / f"{rid}.csv", index=False)
        rows.append({"record_id": rid, "n_cases": 1500 + 40 * k, "excluded_spine_code": k == 0})
    pd.DataFrame(rows).to_csv(tmp_path / "ctrl_cases.csv", index=False)
    cfg = {"burden": str(tmp_path / "burden.csv"), "covariates": str(tmp_path / "cov.parquet"),
           "gene_sets": str(tmp_path / "gs.parquet"), "n_cases": 2000, "release_date": "2028-02-01",
           "control_cases_csv": str(tmp_path / "ctrl_cases.csv"), "control_burden_dir": str(tmp_path / "ctrl")}
    return cfg, amc, sonly


def test_van_elteren_calibrated_synthetic(synthetic_burden, tmp_path):
    cfg, amc, sonly = synthetic_burden
    p = R.ITEMS[3]["params"]
    r = SC.van_elteren_calibrated(cfg, p)
    d = SC.burden_analysis_set(pd.read_csv(cfg["burden"]), pd.read_parquet(cfg["covariates"]), pd.read_parquet(cfg["gene_sets"]))
    assert len(d) == 6000 - 200 and d["g"].sum() == 300                    # scoliosis-only genes left out
    cell = B.nested_cells(d, ["log_cds", "LOEUF"], [10, 5], "ensembl_gene_id")
    ref = B.van_elteren(d["x"].to_numpy(), d["g"].to_numpy(), cell)
    assert r["primary"]["theta"] == pytest.approx(ref["theta"], abs=1e-12)
    assert r["n_ctrl"] == 24 and r["calibration"] == "C-a other phenotypes"
    assert r["verdict"] == "confirmed" and r["p_calibrated_empirical"] == pytest.approx(1 / 25)
    assert r["secondary"]["scoliosis_only_kept"]["n_universe"] == 6000
    rng = np.random.default_rng(7)                                     # SYNTHETIC M0 table for the 300 AMC genes
    gs = pd.read_parquet(cfg["gene_sets"])
    amc_ids = list(gs.loc[gs["in_A"], "ensembl_gene_id"])
    gcov = pd.DataFrame({"hgnc_id": [f"HGNC:{i}" for i in range(300)], "ensembl_gene_id": amc_ids, "in_A": True,
                         "partition": np.where(np.arange(300) % 2 == 0, "amc_sc_intersection", "amc_only"),
                         "cds_length": rng.integers(300, 9000, 300), "LOEUF": rng.uniform(0.1, 2, 300),
                         "pubmed_count": rng.integers(0, 500, 300), "gtex_tau": rng.uniform(0, 1, 300)})
    gcov.to_parquet(tmp_path / "SYNTHETIC_gcov.parquet")
    sec = SC.burden_secondaries({**cfg, "gene_covariates": str(tmp_path / "SYNTHETIC_gcov.parquet")},
                                pd.read_parquet(cfg["covariates"]), gs, p)
    bz = pd.read_csv(cfg["burden"])
    bz["ensembl_gene_id"] = bz["ensembl_gene_id"].str.split(".").str[0]
    d = M0.design(gcov.merge(bz.assign(sz=SC.signed_z(bz.p_burden, bz.beta_burden))[["ensembl_gene_id", "sz"]],
                             on="ensembl_gene_id"))
    X = d[["const"] + SC.COVARS].assign(x=SC.zs(d["sz"]))
    ref = FX.firth_table(X, (d["partition"] == "amc_sc_intersection").to_numpy(float), ["x"]).iloc[0]
    got = sec["intersection_vs_amc_only_adjusted"]
    assert got["n"] == 300 and got["odds_ratio_per_sd"] == pytest.approx(ref["odds_ratio"], rel=1e-9)
    assert got["p_two_sided"] == pytest.approx(ref["p_plrt"], rel=1e-9)
    assert SC.van_elteren_calibrated({**cfg, "release_date": "2026-06-01"}, p)["verdict"] == "not assessable"
    assert SC.van_elteren_calibrated({**cfg, "n_cases": 900}, p)["verdict"] == "not assessable"
    j = tmp_path / "thetas.json"
    j.write_text(json.dumps({"thetas": [0.5] * 999}))
    cb = {k: v for k, v in cfg.items() if not k.startswith("control")} | {"control_thetas_json": str(j)}
    assert SC.van_elteren_calibrated(cb, p)["verdict"] == "not assessable"
