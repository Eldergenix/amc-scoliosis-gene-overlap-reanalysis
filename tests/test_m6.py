"""M6 gate: integration checks on the assembled repository.

These tests do not re-derive science; they check that the pieces produced by M0-M5 fit together:
every earlier gate passed without skips, the invariants named in the project instructions each have a
test, the cached raw files still match the manifest, the manuscript is in sync with the result files,
all figures exist, and the clean re-run record is present and explained.
"""
import ast
import hashlib
import importlib.util
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
MILESTONES = ["m0", "m1", "m2", "m3", "m4", "m5"]

# invariant named in the project instructions -> (test file, test function) that checks it
NAMED_INVARIANTS = {
    "Laplacian positive semi-definiteness": ("test_m1.py", "test_laplacian_positive_semidefinite"),
    "probability conservation": ("test_m1.py", "test_probability_conservation_stochastic_rwr"),
    "HGNC bijection": ("test_m0.py", "test_hgnc_bijection"),
    "sign-filter rejection of curarizing agents on CHRNG": ("test_m5.py", "test_negative_control_curarizing_agents_rejected"),
    "bifurcation threshold convergence": ("test_m4.py", "test_bifurcation_threshold_converges_to_analytic_value"),
}
FIGURES = ["fig1_m0_overlap_and_contrast", "fig2_m1_crossvalidation_and_chr5", "fig3_m2_persistent_homology",
           "fig4_m3_variants_and_gwas", "fig5_m4_rod_model", "fig6_m5_sign_filter"]


def _report_module():
    spec = importlib.util.spec_from_file_location("generate_report", ROOT / "scripts" / "generate_report.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.mark.parametrize("m", MILESTONES)
def test_earlier_gate_passed_without_skips(m):
    rec = json.loads((RES / "gates" / f"{m}.json").read_text())
    assert rec["gate_passed"] is True
    assert rec["tests"] > 0 and rec["failures"] == 0 and rec["errors"] == 0 and rec["skipped"] == 0


@pytest.mark.parametrize("invariant", sorted(NAMED_INVARIANTS))
def test_named_invariant_has_a_test(invariant):
    fname, func = NAMED_INVARIANTS[invariant]
    tree = ast.parse((ROOT / "tests" / fname).read_text())
    funcs = {n.name: n for n in ast.walk(tree) if isinstance(n, ast.FunctionDef)}
    assert func in funcs, f"{invariant}: {func} missing from {fname}"
    node = funcs[func]
    assert any(isinstance(n, ast.Assert) for n in ast.walk(node)), f"{func} contains no assertion"
    skip_marks = [d for d in node.decorator_list if "skip" in ast.unparse(d)]
    assert not skip_marks, f"{func} carries a skip marker"


def test_every_milestone_has_a_targets_file_with_recorded_outcomes():
    for m in MILESTONES[1:]:
        assert (RES / m / f"{m}_targets.json").stat().st_size > 0
    assert (RES / "m0" / "m0_summary.json").stat().st_size > 0


def test_cached_raw_files_match_manifest():
    """Every manifest entry that is present on disk must have the recorded SHA-256; absent entries are the
    large files listed in README.md ('Files that are not in the cache bundles')."""
    manifest = json.loads((ROOT / "data" / "raw" / "MANIFEST.json").read_text())
    base = ROOT / "data" / "raw" / "external"
    present, mismatched = 0, []
    for rel, meta in manifest.items():
        p = (base / rel).resolve()
        if not p.is_file():
            continue
        present += 1
        h = hashlib.sha256()
        with p.open("rb") as fh:
            for chunk in iter(lambda: fh.read(1 << 22), b""):
                h.update(chunk)
        if h.hexdigest() != meta["sha256"]:
            mismatched.append(rel)
    assert present >= 100, f"only {present} manifest files are present"
    assert not mismatched, mismatched[:10]


def test_manuscript_is_in_sync_with_results():
    """paper/manuscript.md and .tex must be exactly what the generator produces from the current results."""
    gr = _report_module()
    B = gr.blocks(gr.load())
    assert (ROOT / "paper" / "manuscript.md").read_text() == gr.render_md(B)
    assert (ROOT / "paper" / "manuscript.tex").read_text() == gr.final_tex(B)


def test_target_table_counts_are_consistent_with_abstract():
    import re
    md = (ROOT / "paper" / "manuscript.md").read_text()
    m = re.search(r"Of (\d+) pre-stated targets, (\d+) were met \(one of them by calibration\), (\d+) were not met and (\d+) could not be assessed", md)
    assert m, "abstract target sentence not found"
    total, met, unmet, na = map(int, m.groups())
    assert total == met + unmet + na
    # the same counts must be recoverable from the target table printed in the manuscript
    rows = [l for l in md.splitlines() if l.startswith("|") and l.rstrip().endswith(("| met |", "| unmet |", "| not assessed |", "| met by calibration |"))]
    assert len(rows) == total, (len(rows), total)
    assert sum(l.rstrip().endswith("| unmet |") for l in rows) == unmet
    assert sum(l.rstrip().endswith("| not assessed |") for l in rows) == na


@pytest.mark.parametrize("stem", FIGURES)
def test_figure_exists_in_both_formats(stem):
    for ext in ("pdf", "png"):
        p = ROOT / "figures" / f"{stem}.{ext}"
        assert p.is_file() and p.stat().st_size > 10_000, p
    assert (ROOT / "figures" / f"{stem}.pdf").read_bytes()[:5] == b"%PDF-"


def test_changelog_covers_every_milestone():
    text = (ROOT / "CHANGELOG_RESEARCH.md").read_text()
    for tag in ("## M0", "## M1", "## M2", "## M3", "## M4", "## M5", "## M6"):
        assert tag in text, tag


def test_clean_rerun_record_present_and_explained():
    """results/m6/reproducibility.json records the clean re-run of all runners. Every file whose bytes changed
    must be listed with a stated reason; only files removed on purpose may be missing; no runner may have failed."""
    rec = json.loads((RES / "m6" / "reproducibility.json").read_text())
    assert rec["runner_failures"] == 0
    assert set(rec["missing_after"]) <= set(rec["removed_before_rerun"])     # only files removed on purpose, each with a reason
    assert rec["regenerated_identical"] == rec["regenerated"] > 0
    assert rec["identical"] > 0
    unexplained = [f for f in rec["changed"] if f not in rec["changed_explained"]]
    assert not unexplained, unexplained
