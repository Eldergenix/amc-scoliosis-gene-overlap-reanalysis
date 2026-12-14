"""M28 gate: integration of Tier 3 (M15-M27).

Checks that the Tier 3 steps fit together: every step that ran passed its gate without skips, every empirical step has
a primary-test record with a design timestamp that is also in its changelog, the family table applies
Benjamini-Hochberg with the fixed family size of eight, the M15 test carries its "not unseen" flag and the family is
shown under the alternatives, modelling steps carry no p-value, the step that was not run (M23) has no results, the
lead's independent recomputations agree with the step records, the clean re-run record is complete, and the main
changelog and manuscript cover M15-M28. No test asserts an empirical outcome.
"""
import importlib.util
import json
import re
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
EMPIRICAL = [15, 16, 17, 21, 24, 25, 26, 27]
NO_TEST = [18, 19, 20, 22]            # re-expression (M18) and modelling steps (M19, M20, M22)
NOT_RUN = [23]
RAN = sorted(EMPIRICAL + NO_TEST)
REQUIRED = ["step", "primary_test", "design_logged_utc", "n_total", "effect_name", "effect", "ci95", "p_value", "outcome",
            "reason_if_not_assessable", "covariate_adjusted", "caveats"]


def _pt(k):
    return json.loads((RES / f"m{k}" / f"m{k}_primary_test.json").read_text())


def _primary_tests_module():
    spec = importlib.util.spec_from_file_location("primary_tests", ROOT / "scripts" / "primary_tests.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.mark.parametrize("k", RAN)
def test_step_gate_passed_without_skips(k):
    rec = json.loads((RES / "gates" / f"m{k}.json").read_text())
    assert rec["gate_passed"] is True
    assert rec["tests"] > 0 and rec["failures"] == 0 and rec["errors"] == 0 and rec["skipped"] == 0


@pytest.mark.parametrize("k", EMPIRICAL)
def test_primary_test_record_schema(k):
    d = _pt(k)
    missing = [key for key in REQUIRED if key not in d]
    assert not missing, missing
    assert d["outcome"] in ("supported", "not supported", "not assessable")
    if d["outcome"] == "not assessable":
        assert d["p_value"] is None and d["reason_if_not_assessable"]
    else:
        assert isinstance(d["p_value"], float) and 0.0 <= d["p_value"] <= 1.0
        lo, hi = d["ci95"]
        assert lo <= hi
    if d["outcome"] == "supported":
        assert d["p_value"] < 0.05


@pytest.mark.parametrize("k", RAN)
def test_design_timestamp_is_in_step_changelog(k):
    stamp = _pt(k)["design_logged_utc"]
    core = re.match(r"(\d{4}-\d{2}-\d{2}T\d{2}:\d{2})", stamp)
    assert core, stamp
    datetime.fromisoformat(stamp.replace("Z", "+00:00"))
    assert core.group(1) in (ROOT / f"CHANGELOG_m{k}.md").read_text(), f"design timestamp not found in CHANGELOG_m{k}.md"


@pytest.mark.parametrize("k", NO_TEST)
def test_steps_without_a_test_carry_no_p_value(k):
    d = _pt(k)
    assert d["outcome"] == "not assessable" and d["p_value"] is None
    assert re.search(r"modelling step|no new test", d["reason_if_not_assessable"])


def test_step_not_run_has_no_results_and_is_declared():
    for k in NOT_RUN:
        assert not (RES / f"m{k}").exists(), f"results/m{k} exists although the step was not run"
        assert not (RES / "gates" / f"m{k}.json").exists()
    text = (ROOT / "CHANGELOG_RESEARCH.md").read_text()
    assert "## M23 " in text and "not run" in text.split("## M23 ")[1][:1500]
    assert "M23" in (ROOT / "paper/manuscript.md").read_text().split("8.8 Rod-model")[1][:6000]


def test_bh_fixed_family_of_eight_matches_reference_implementation():
    """SYNTHETIC p-values: fixed-family rule with m = 8 equals Benjamini-Hochberg with not-assessable tests as p = 1."""
    pt = _primary_tests_module()
    rng = np.random.default_rng(42)
    for _ in range(200):
        p = [None if rng.random() < 0.4 else float(rng.random() ** 3) for _ in range(8)]
        q = pt.bh_fixed_family(p, 8)
        ref = multipletests([1.0 if x is None else x for x in p], method="fdr_bh")[1]
        for qi, pi, ri in zip(q, p, ref):
            assert (qi is None) if pi is None else abs(qi - ri) < 1e-12


def test_family_table_is_current_and_complete():
    pt = _primary_tests_module()
    fresh = pt.table("tier3")
    saved = pd.read_csv(RES / "m28" / "primary_tests_tier3.csv")
    assert list(saved["step"]) == [f"M{k}" for k in EMPIRICAL]
    assert (saved["family_size"] == 8).all() and (saved["status"] == "ok").all()
    np.testing.assert_allclose(saved["p_value"].to_numpy(float), fresh["p_value"].to_numpy(float), rtol=0, atol=1e-15, equal_nan=True)
    np.testing.assert_allclose(saved["bh_q"].to_numpy(float), fresh["bh_q"].to_numpy(float), rtol=0, atol=1e-12, equal_nan=True)
    assert list(saved["outcome_after_correction"]) == list(fresh["outcome_after_correction"])
    for _, r in saved.iterrows():
        if r.outcome_after_correction == "supported":
            assert r.bh_q < 0.05 and r.p_value < 0.05
        if r.outcome_after_correction == "not assessable":
            assert np.isnan(r.p_value) and np.isnan(r.bh_q)


def test_m15_is_flagged_as_not_unseen_and_family_variants_are_shown():
    d = _pt(15)
    assert d.get("previously_seen_in_project") is True and d.get("seen_note")
    opt = pd.read_csv(RES / "m28" / "primary_tests_tier3_options.csv", keep_default_na=False)
    assert (opt.changed_step == "M15").sum() == 2 and opt.option.iloc[0] == "family as entered"
    assert (opt[["n_supported", "n_supported_before_correction_only", "n_not_supported", "n_not_assessable"]].sum(axis=1) == 8).all()
    md = (ROOT / "paper/manuscript.md").read_text()
    assert "not an unseen test" in md or "not unseen" in md


def test_family_entry_decisions_are_recorded_and_applied():
    """A step record and its family entry may differ only through a recorded decision of the lead."""
    dec = {k: v for k, v in json.loads((RES / "m28" / "family_entry_decisions.json").read_text()).items() if not k.startswith("_")}
    saved = pd.read_csv(RES / "m28" / "primary_tests_tier3.csv").set_index("step")
    for k in EMPIRICAL:
        rec = _pt(k)
        if f"M{k}" in dec:
            assert dec[f"M{k}"]["enter_as"] == "not assessable" and dec[f"M{k}"]["reason"]
            assert saved.loc[f"M{k}", "outcome_step"] == "not assessable" and isinstance(saved.loc[f"M{k}", "entry_note"], str) and saved.loc[f"M{k}", "entry_note"]
        else:
            assert saved.loc[f"M{k}", "outcome_step"] == rec["outcome"]


def test_lead_recomputations_agree_with_step_records():
    """The lead re-derived the two supported estimates with independent code (scripts/lead_audit.py)."""
    a = json.loads((RES / "m28" / "lead_audit.json").read_text())
    p17, p21 = _pt(17), _pt(21)
    assert abs(a["m17"]["odds_ratio"] - p17["effect"]) < 1e-3 * p17["effect"]
    assert abs(a["m17"]["p_one_sided"] - p17["p_value"]) < 0.02 * p17["p_value"]
    assert a["m17"]["mouse_label_identical_to_step_table"] is True
    assert abs(a["m21"]["beta"] - p21["effect"]) < 1e-6
    assert 0.5 < a["m21"]["p_permutation_one_sided"] / p21["p_value"] < 2.0      # two Monte Carlo estimates of one p-value


def test_rerun_record_present_and_explained():
    rec = json.loads((RES / "m28" / "reproducibility.json").read_text())
    assert rec["runner_failures"] == 0
    assert rec["regenerated_identical"] + len(rec["changed"]) == rec["regenerated"] > 0
    unexplained = [f for f in rec["changed"] if f not in rec["changed_explained"]]
    assert not unexplained, unexplained
    assert set(rec["steps"]) | set(rec["steps_not_rerun"]) == {f"m{k}" for k in RAN}
    for k, why in rec["steps_not_rerun"].items():
        assert why


def test_main_changelog_and_manuscript_cover_tier3():
    text = (ROOT / "CHANGELOG_RESEARCH.md").read_text()
    for k in list(range(15, 29)):
        assert f"## M{k} " in text, f"M{k} section missing"
    md = (ROOT / "paper/manuscript.md").read_text()
    for h in ["8 Tier 3", "8.1 ", "8.2 ", "8.3 ", "8.4 ", "8.5 ", "8.6 ", "8.7 ", "8.8 ", "8.9 ", "8.10 "]:
        assert f"# {h}" in md, h
    saved = pd.read_csv(RES / "m28" / "primary_tests_tier3.csv")
    sec = md.split("8.9 Primary tests of Tier 3")[1]
    for r in saved.itertuples():
        assert f"| {r.step} |" in sec


def test_m22_image_cells_second_reading_agrees_with_curated_table():
    """Nine cells of Walklate 2016 Table 1 exist only as an image; the lead's separate reading is stored and compared."""
    import ast as _ast
    aud = pd.read_csv(ROOT / "results/m28/lead_audit_m22_image_cells.csv")
    cur = pd.read_csv(ROOT / "data/processed/m22_variant_kinetics_curated.csv").set_index("measurement_id")
    assert len(aud) == 9 and set(aud["measurement_id"]) == set(cur.index[cur["source_form"] == "table_image"])
    for r in aud.itertuples():
        lead = _ast.literal_eval(r.lead_read_of_image)
        got = tuple(float(cur.loc[r.measurement_id, c]) for c in ("value_mut", "err_mut", "value_wt", "err_wt"))
        assert got == pytest.approx(lead, abs=1e-12), r.measurement_id


def test_tier3_notes_are_current_with_m22_results(tmp_path):
    """The M22 paragraph of the manuscript is derived from result files; the stored notes equal a fresh derivation."""
    import importlib.util
    spec = importlib.util.spec_from_file_location("tier3_notes", ROOT / "scripts/tier3_notes.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    stored = (ROOT / "results/m28/tier3_notes.json").read_text()
    mod.R = ROOT / "results"
    out = ROOT / "results/m28/tier3_notes.json"
    mod.main()
    assert out.read_text() == stored
    notes = json.loads(stored)
    md = (ROOT / "paper/manuscript.md").read_text()
    assert notes["m22_text"][:120] in md



FOLLOWUP = ROOT / "data/external/followup"


def test_followup_eleven_tests_have_their_own_table_matching_the_digest():
    """The follow-up session's 11 tests are cited (not re-run) in their own table; verdicts equal the session's digest."""
    cited = pd.read_csv(FOLLOWUP / "followup_tests.csv", keep_default_na=False)
    assert list(cited.number) == list(range(1, 12))
    assert cited.verdict_class.value_counts().to_dict() == {"not supported": 6, "supported": 3, "marginal": 2}
    dg = (FOLLOWUP / "FOLLOWUP_HANDOFF_TO_PIPELINE.md").read_text(encoding="utf-8")
    i = dg.index("| # | Test | Result | Verdict |")
    rows = dg[i:dg.index("\n\n", i)].splitlines()[2:]
    digest = {int(l.split("|")[1]): l.split("|")[4].strip().replace("NOT ", "not ") for l in rows}
    assert digest == dict(zip(cited.number, cited.verdict_digest))
    assert digest[2] == digest[6] == "marginal" and sum(v.startswith("supported") for v in digest.values()) == 3
    md = (ROOT / "paper/manuscript.md").read_text(encoding="utf-8")
    sec = md[md.index("## 9 Follow-up session: 11 pre-registered tests (cited, not re-run)"):]
    assert "not part of either correction family" in sec
    for r in cited.itertuples():
        assert f"| {r.number} | {r.item}: " in sec and r.estimate in sec, r.item
    fam = pd.read_csv(ROOT / "results/m28/primary_tests_tier3.csv")
    assert not set(cited.item) & set(fam.step)


def test_gcst006902_never_enters_with_effect_signs(tmp_path):
    """GCST006902's deposited file has inverted allele labels: it may be used only through p-values and positions.
    SYNTHETIC fixture: a two-row file with an extra beta column must come back without it."""
    import gzip
    import re
    from amc_sc import gwas as G, m9
    cols = G.STUDIES["GCST006902"]["cols"]
    assert set(cols) <= {"chr", "pos", "p", "rsid"}
    assert "GCST006902" not in m9.STUDY_COLS
    f = tmp_path / "synthetic_sumstats.tsv.gz"
    with gzip.open(f, "wt") as fh:
        fh.write("chromosome\tbase_pair_location\tp_value\tvariant_id\tbeta\teffect_allele\n")
        fh.write("10\t102979207\t1e-20\trs11190870\t-0.4\tT\n10\t102979999\t0.5\trs0000001\t0.1\tA\n")
    snps, _ = G.read_sumstats(f, "\t", cols)
    assert not {"beta", "effect_allele"} & set(snps.columns)
    users = set()
    for p in list((ROOT / "src/amc_sc").glob("*.py")) + list((ROOT / "scripts").glob("*.py")):
        if re.search(r"GCST006902|Genomewide_Summmary_Stats_TSRH", p.read_text(encoding="utf-8")):
            users.add(p.name)
    assert users <= {"gwas.py", "m9.py", "generate_report.py", "generate_report_tier3.py"}, users


def test_m27_outcome_allele_convention_matches_followup_session():
    """M27 and follow-up test 11 read GCST90179478 the same way (effect allele in column 'Alt_Allele.1')."""
    o = json.loads((ROOT / "results/m27/outcome_allele_orientation.json").read_text())
    assert o["adopted"] == "allele7" and o["conventions"]["allele7"]["share_same_sign"] >= 0.90
    assert '"Alt_Allele.1"' in (ROOT / "src/amc_sc/mr_data.py").read_text(encoding="utf-8")
    assert "`Alt_Allele.1` is the risk (effect) allele" in (FOLLOWUP / "FOLLOWUP_HANDOFF_TO_PIPELINE.md").read_text(encoding="utf-8")
