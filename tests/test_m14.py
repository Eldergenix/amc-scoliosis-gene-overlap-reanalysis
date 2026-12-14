"""M14 gate: integration of the extension steps M7-M13.

Checks that the seven steps fit together: every step gate passed without skips, every step has a primary-test record
with a design timestamp that also appears in its changelog, the family table applies Benjamini-Hochberg with the
fixed family size of seven, the clean re-run record is complete, and the main changelog covers M7-M14.
No test asserts an empirical outcome.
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
STEPS = [7, 8, 9, 10, 11, 12, 13]
REQUIRED = ["step", "primary_test", "design_logged_utc", "n_total", "effect_name", "effect", "ci95", "p_value", "outcome",
            "reason_if_not_assessable", "covariate_adjusted", "caveats"]


def _pt(k):
    return json.loads((RES / f"m{k}" / f"m{k}_primary_test.json").read_text())


def _primary_tests_module():
    spec = importlib.util.spec_from_file_location("primary_tests", ROOT / "scripts" / "primary_tests.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.mark.parametrize("k", STEPS)
def test_step_gate_passed_without_skips(k):
    rec = json.loads((RES / "gates" / f"m{k}.json").read_text())
    assert rec["gate_passed"] is True
    assert rec["tests"] > 0 and rec["failures"] == 0 and rec["errors"] == 0 and rec["skipped"] == 0


@pytest.mark.parametrize("k", STEPS)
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


@pytest.mark.parametrize("k", STEPS)
def test_design_timestamp_is_in_step_changelog(k):
    """The design of each step was logged with a UTC timestamp; the same timestamp must be in its changelog."""
    stamp = _pt(k)["design_logged_utc"]
    core = re.match(r"(\d{4}-\d{2}-\d{2}T\d{2}:\d{2})", stamp)
    assert core, stamp
    datetime.fromisoformat(stamp.replace("Z", "+00:00"))
    text = (ROOT / f"CHANGELOG_m{k}.md").read_text()
    assert core.group(1) in text, f"design timestamp {core.group(1)} not found in CHANGELOG_m{k}.md"


def test_bh_fixed_family_matches_reference_implementation():
    """SYNTHETIC p-values: the fixed-family rule equals Benjamini-Hochberg with not-assessable tests entered as p = 1."""
    pt = _primary_tests_module()
    rng = np.random.default_rng(42)
    for _ in range(200):
        m = int(rng.integers(2, 12))
        p = [None if rng.random() < 0.3 else float(rng.random() ** 2) for _ in range(m)]
        q = pt.bh_fixed_family(p, m)
        ref = multipletests([1.0 if x is None else x for x in p], method="fdr_bh")[1]
        for qi, pi, ri in zip(q, p, ref):
            if pi is None:
                assert qi is None
            else:
                assert abs(qi - ri) < 1e-12


def test_family_table_is_current_and_complete():
    pt = _primary_tests_module()
    fresh = pt.table("m7_m13")
    saved = pd.read_csv(RES / "m14" / "primary_tests_m7_m13.csv")
    assert list(saved["step"]) == [f"M{k}" for k in STEPS]
    assert (saved["family_size"] == 7).all()
    assert (saved["status"] == "ok").all()
    np.testing.assert_allclose(saved["p_value"].to_numpy(float), fresh["p_value"].to_numpy(float), rtol=0, atol=1e-15, equal_nan=True)
    np.testing.assert_allclose(saved["bh_q"].to_numpy(float), fresh["bh_q"].to_numpy(float), rtol=0, atol=1e-12, equal_nan=True)
    assert list(saved["outcome_after_correction"]) == list(fresh["outcome_after_correction"])
    for _, r in saved.iterrows():
        if r.outcome_after_correction == "supported":
            assert r.bh_q < 0.05 and r.p_value < 0.05
        if r.outcome_after_correction == "not assessable":
            assert np.isnan(r.p_value) and np.isnan(r.bh_q)


def test_extension_rerun_record_present_and_explained():
    rec = json.loads((RES / "m14" / "reproducibility.json").read_text())
    assert rec["runner_failures"] == 0
    assert rec["regenerated_identical"] == rec["regenerated"] > 0
    unexplained = [f for f in rec["changed"] if f not in rec["changed_explained"]]
    assert not unexplained, unexplained
    assert set(rec["steps"]) == {f"m{k}" for k in STEPS}


def test_main_changelog_covers_extension():
    text = (ROOT / "CHANGELOG_RESEARCH.md").read_text()
    for k in STEPS + [14]:
        assert f"## M{k} " in text, f"M{k} section missing"
    assert "## Extension M7–M28 — protocol" in text


FOLLOWUP = ROOT / "data/external/followup"


def test_followup_citations_match_their_source_reports():
    """Results of the separate follow-up session are cited, not re-run: every quoted estimate must be present in
    the unchanged copy of the cited report, and the copies must match their recorded SHA-256 values."""
    import hashlib
    src = pd.read_csv(FOLLOWUP / "SOURCES.csv")
    for r in src.itertuples():
        assert hashlib.sha256((FOLLOWUP / r.file).read_bytes()).hexdigest() == r.sha256, r.file
    cited = pd.read_csv(FOLLOWUP / "followup_tests.csv", keep_default_na=False)
    assert len(cited) == 11 and cited.item.is_unique and list(cited.number) == list(range(1, 12))
    for r in cited.itertuples():
        assert r.source in set(src.file)
        assert r.quote in (FOLLOWUP / r.source).read_text(encoding="utf-8"), r.item


def test_manuscript_cites_followup_as_not_rerun():
    md = (ROOT / "paper/manuscript.md").read_text(encoding="utf-8")
    assert "7.9 Follow-up tests run in a separate session (cited, not re-run)" in md
    cited = pd.read_csv(FOLLOWUP / "followup_tests.csv", keep_default_na=False)
    for r in cited.itertuples():
        assert r.estimate in md, r.item
