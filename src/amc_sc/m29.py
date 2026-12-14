"""M29 runner: registration package of the project's frozen predictions (no new analysis, no test).

build()  once, needs data/raw/external/impc/procedureCompletenessAndPhenotypeHits.csv.gz (M17 cache, release 25.0):
         writes data/processed/m29_r25_xray_reproduction.json (definition check; two columns read, no phenotype column).
run()    offline: regenerates every file under results/m29/ byte-identically from the copies in
         data/external/registration/, the repository prediction tables, the cached release listings and the
         m29_ intermediates.
"""
from __future__ import annotations

import csv
import importlib.util
import io
import json
import re
from pathlib import Path

from datetime import datetime, timezone

import numpy as np
import pandas as pd

from . import EXTERNAL, PROCESSED, REPO_ROOT, RESULTS
from . import registration as G
from . import registration_items as R

OUT = RESULTS / "m29"
REG = REPO_ROOT / "data" / "external" / "registration"
SCORER = REPO_ROOT / "scripts" / "score_registered.py"
DESIGN_UTC = "2026-12-01T05:10:53Z"
DESIGN_ARTIFACT = "CHANGELOG_m29.md design-only version 2292384d-4033-4163-ba10-da9f308c1bb9"
PKG_ROOT = "m29_registration_package"
R25_RAW = EXTERNAL / "impc" / "procedureCompletenessAndPhenotypeHits.csv.gz"

# package name -> (repository path, package sub-folder)
FILES = {
    "gp_forward_predictions_2026.csv": ("data/external/registration/gp_forward_predictions_2026.csv", "predictions"),
    "cg_impc_r25_xray_genes.csv": ("data/external/registration/cg_impc_r25_xray_genes.csv", "predictions"),
    "r25_xray_done_case_insensitive.csv": ("data/processed/m29_r25_xray_done_case_insensitive.csv", "frozen_inputs"),
    "CG_preregistration_v1.md": ("data/external/registration/CG_preregistration_v1.md", "predictions"),
    "CG_preregistration.md": ("data/external/registration/CG_preregistration.md", "predictions"),
    "m19_predictions.csv": ("results/m19/predictions.csv", "predictions"),
    "m20_predictions.csv": ("results/m20/predictions.csv", "predictions"),
    "m22_predictions.csv": ("results/m22/predictions.csv", "predictions"),
    "genomewide_specificity.parquet": ("data/external/registration/genomewide_specificity.parquet", "frozen_inputs"),
    "genomewide_covariates.parquet": ("data/external/registration/genomewide_covariates.parquet", "frozen_inputs"),
    "harmonized_gene_sets.parquet": ("data/processed/harmonized_gene_sets.parquet", "frozen_inputs"),
    "gene_covariates.parquet": ("data/processed/gene_covariates.parquet", "frozen_inputs"),
    "gp_preregistration.md": ("data/external/registration/gp_preregistration.md", "supporting"),
    "gp_results.md": ("data/external/registration/gp_results.md", "supporting"),
    "CG_results.md": ("data/external/registration/CG_results.md", "supporting"),
    "HIGH_NOVELTY_TRACKS_SUMMARY.md": ("data/external/registration/HIGH_NOVELTY_TRACKS_SUMMARY.md", "supporting"),
    "SOURCES.csv": ("data/external/registration/SOURCES.csv", "supporting"),
}
SUPPORTING = ["gp_preregistration.md", "gp_results.md", "CG_results.md", "HIGH_NOVELTY_TRACKS_SUMMARY.md", "SOURCES.csv"]
STEP_DESIGN_UTC = {"M19": "2026-11-30T14:09:15Z", "M20": "2026-11-30T13:49:15Z", "M22": "2026-11-30T18:09:19Z"}


def scorer_module():
    spec = importlib.util.spec_from_file_location("score_registered", SCORER)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _csv_bytes(df: pd.DataFrame) -> bytes:
    buf = io.StringIO()
    df.to_csv(buf, index=False, lineterminator="\n", quoting=csv.QUOTE_MINIMAL)
    return buf.getvalue().encode()


def _json_bytes(obj) -> bytes:
    return (json.dumps(obj, indent=2, sort_keys=True, default=float) + "\n").encode()


# ------------------------------------------------------------------------------------------------ provenance
def provenance() -> dict:
    return json.loads((PROCESSED / "m29_artifact_provenance.json").read_text())


def file_frozen_times() -> dict:
    """package name -> (frozen_utc, basis)."""
    prov = provenance()
    src = pd.read_csv(REG / "SOURCES.csv", dtype=str).set_index("file")
    out = {}
    for name in FILES:
        if name in src.index:
            r = src.loc[name]
            basis = f"creation of artifact version {r['version_id']} ({r['artifact_filename']} v{r['version_number']})"
            if name == "genomewide_covariates.parquet":
                basis += "; upper bound (the kit was built from earlier pipeline tables)"
            out[name] = (r["created_utc"], basis)
    for name in ("harmonized_gene_sets.parquet", "gene_covariates.parquet"):
        g = prov["gene_tables"][name]
        out[name] = (g["created_utc"], f"earliest byte-identical member: repository archive version {g['archive_version_id']} "
                                       f"(v{g['archive_version']})")
    found = pd.DataFrame(prov["prediction_tables"]["found"])
    for step in ("m19", "m20", "m22"):
        f = found[(found["step"] == step) & found["identical"]].sort_values("created_utc").iloc[0]
        out[f"{step}_predictions.csv"] = (f["created_utc"], f"earliest byte-identical member: {f['bundle']} version "
                                                            f"{f['version_id']} (v{f['version']}); step design "
                                                            f"{STEP_DESIGN_UTC[step.upper()]}")
    out["SOURCES.csv"] = (DESIGN_UTC, "written by M29")
    rr = json.loads((PROCESSED / "m29_r25_xray_reproduction.json").read_text())
    out["r25_xray_done_case_insensitive.csv"] = (rr["built_utc"], "derived by M29 build() from the release-25.0 "
                                                 "procedure-completeness file (M17 cache); content fixed by release 25.0")
    return out


def item_frozen(it: dict, ft: dict) -> tuple[str, str]:
    if it["item_id"] == "D-HPO-FWD":
        return ft["gp_forward_predictions_2026.csv"][0], "creation of the forward-ranking artifact version (generated_utc 2026-11-30T05:10:17Z inside the file)"
    if it["item_id"] == "CG-IMPC":
        return ft["CG_preregistration_v1.md"][0], "creation of CG_preregistration.md v1 with the frozen r25 list (design text 2026-11-30T06:23:41Z)"
    if it["item_id"] in ("M17-IMPC", "M26-REPL"):
        return DESIGN_UTC, "M29 design (" + DESIGN_ARTIFACT + ")"
    f = it["prediction_files"][0]
    return ft[f][0], ft[f][1]


# --------------------------------------------------------------------------------------------- inventories
def model_rows() -> dict:
    out = {}
    for step, col, pred, meas in (("M19", "prediction_id", "prediction", "measurement_that_would_test_it"),
                                  ("M20", "id", "prediction", "measurement_that_would_test_it"),
                                  ("M22", "id", "prediction", "measurement_that_would_test_it")):
        d = pd.read_csv(REPO_ROOT / FILES[f"{step.lower()}_predictions.csv"][0])
        for _, r in d.iterrows():
            out[f"{step}-{r[col]}"] = (str(r[pred]), str(r[meas]))
    return out


def inventory(ft: dict) -> pd.DataFrame:
    rows, mr = [], model_rows()
    for it in R.ITEMS:
        fu, basis = item_frozen(it, ft)
        txt, meas = mr.get(it["item_id"], ("", ""))
        rows.append({"item_id": it["item_id"], "group": "release" if it["rule_type"].startswith(("release", "van"))
                     else "model row", "registrable": it["registrable"], "origin": it["origin"],
                     "source_step": it["source_step"], "source_row": it["source_row"],
                     "files": "|".join(it["prediction_files"]), "frozen_utc": fu, "frozen_utc_basis": basis,
                     "claim_as_registered": it["claim"] if it["registrable"] else "",
                     "frozen_row_text": txt, "frozen_measurement_that_would_test_it": meas,
                     "direction": it["direction"], "model_level": it["model_level"],
                     "rule_type": it["rule_type"], "earliest_scoring_date": it["earliest_scoring_date"],
                     "last_scoring_date": it["last_scoring_date"],
                     "status_at_registration": "pending (no outcome data yet)" if it["registrable"]
                     else "not assessable (not an empirical prediction)",
                     "reason_not_registrable": it["reason_not_registrable"]})
    return pd.DataFrame(rows)


def manifest(ft: dict) -> pd.DataFrame:
    rows = []
    for it in R.ITEMS:
        for f in it["prediction_files"]:
            p = REPO_ROOT / FILES[f][0]
            rows.append({"item": it["item_id"], "file": f, "repository_path": FILES[f][0],
                         "package_path": f"{PKG_ROOT}/{FILES[f][1]}/{f}", "sha256": G.sha256_file(p),
                         "bytes": p.stat().st_size, "frozen_utc": ft[f][0], "frozen_utc_basis": ft[f][1],
                         "scoring_source": it["scoring_source"] if it["registrable"] else "none (not registrable)",
                         "earliest_scoring_date": it["earliest_scoring_date"] if it["registrable"] else ""})
    for f in SUPPORTING:
        p = REPO_ROOT / FILES[f][0]
        rows.append({"item": "supporting", "file": f, "repository_path": FILES[f][0],
                     "package_path": f"{PKG_ROOT}/supporting/{f}", "sha256": G.sha256_file(p),
                     "bytes": p.stat().st_size, "frozen_utc": ft[f][0], "frozen_utc_basis": ft[f][1],
                     "scoring_source": "none (design or report document)", "earliest_scoring_date": ""})
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------------------------- releases
def release_status() -> dict:
    probes = [json.loads(line) for line in (PROCESSED / "m29_probe_log.jsonl").read_text().splitlines() if line]
    h = (EXTERNAL / "m29" / "impc_all_data_releases_index.html").read_text()
    names = sorted(set(re.findall(r'href="release-([0-9.]+)/?"', h)), key=lambda s: tuple(int(x) for x in s.split(".")))
    dates = dict(re.findall(r'href="(release-[0-9.]+)/?".*?(\d{4}-\d{2}-\d{2} \d{2}:\d{2})', h, flags=re.S))
    latest = re.search(r'href="latest/?".*?(\d{4}-\d{2}-\d{2} \d{2}:\d{2})', h, flags=re.S)
    j = json.loads((EXTERNAL / "m29" / "hpo_github_releases_page1.json").read_text())
    rel = [r for r in j if not r.get("draft") and not r.get("prerelease")]
    rel = sorted(rel, key=lambda r: r["published_at"], reverse=True)
    top = rel[0]
    return {
        "probes": probes,
        "impc": {"latest_release": f"release-{names[-1]}", "latest_directory_listing_date": dates.get(f"release-{names[-1]}"),
                 "latest_symlink_listing_date": latest.group(1) if latest else None,
                 "release_files_dated_m17": "2026-11-13 (README.md, results files of release-25.0)",
                 "last_five_releases": [f"release-{n}" for n in names[-5:]],
                 "reference_release_R0": f"release-{names[-1]}"},
        "hpo": {"latest_release_tag": top["tag_name"], "latest_published_at": top["published_at"],
                "latest_has_genes_to_phenotype": any(a["name"] == "genes_to_phenotype.txt" for a in top["assets"]),
                "last_five_tags": [[r["tag_name"], r["published_at"]] for r in rel[:5]],
                "reference_release_R0": top["tag_name"],
                "releases_after_v2026_09_01": [r["tag_name"] for r in rel if r["tag_name"] > "v2026-09-01"]},
        "note": ("Listing probes only; no release file was downloaded. R0 = latest release existing at the probe. "
                 "D-HPO-FWD and the IMPC items are scored only on releases published after the freeze."),
    }


# ---------------------------------------------------------------------------------------- definition checks
def build() -> dict:
    """One-time: does the scorer's X-ray-done rule reproduce the frozen release-25.0 list? (universe definition only)"""
    sc = scorer_module()
    pc = sc.read_completeness(R25_RAW)
    done, exact = sc.xray_done_ids(pc), sc.xray_done_ids(pc, exact=True)
    frozen = set(pd.read_csv(REG / "cg_impc_r25_xray_genes.csv", dtype=str)["mgi_id"])
    (PROCESSED / "m29_r25_xray_done_case_insensitive.csv").write_bytes(
        _csv_bytes(pd.DataFrame({"mgi_id": sorted(done)})))
    man = json.loads((REPO_ROOT / "data" / "raw" / "MANIFEST.json").read_text())
    rec = {"input": "impc/procedureCompletenessAndPhenotypeHits.csv.gz (release 25.0, M17 cache)",
           "input_sha256": G.sha256_file(R25_RAW),
           "input_sha256_in_manifest": man["impc/procedureCompletenessAndPhenotypeHits.csv.gz"]["sha256"],
           "columns_read": ["Gene Accession Id", "Procedure Name: Successful"],
           "n_xray_done_by_scorer_rule": len(done), "n_frozen_list": len(frozen),
           "n_in_both": len(done & frozen), "n_scorer_only": len(done - frozen), "n_frozen_only": len(frozen - done),
           "identical": done == frozen, "exact_name_rule_n": len(exact), "exact_name_rule_identical": exact == frozen,
           "resolution": ("the frozen list is the exact-name rule ('X-ray'); M29 excludes all 6,012 any-spelling "
                          "release-25.0 genes from the new-release universes (data/processed/"
                          "m29_r25_xray_done_case_insensitive.csv)"),
           "built_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
           "examples_scorer_only": sorted(done - frozen)[:10], "examples_frozen_only": sorted(frozen - done)[:10]}
    (PROCESSED / "m29_r25_xray_reproduction.json").write_bytes(_json_bytes(rec))
    return rec


def definition_checks() -> dict:
    src = pd.read_csv(REG / "SOURCES.csv", dtype=str)
    copies = {r["file"]: G.sha256_file(REG / r["file"]) == r["sha256"] for _, r in src.iterrows()}
    gc = pd.read_parquet(REPO_ROOT / FILES["gene_covariates.parquet"][0])
    gc = gc[gc["in_A"].astype(bool)]
    kit = pd.read_parquet(REG / "genomewide_covariates.parquet")
    m = gc.merge(kit, on="hgnc_id", how="left", suffixes=("_m0", "_kit"))
    agree = {}
    for c in ("cds_length", "LOEUF", "pubmed_count", "gtex_tau"):
        a, b = m[f"{c}_m0"].astype(float), m[f"{c}_kit"].astype(float)
        both_na = a.isna() & b.isna()
        eq = np.isclose(a, b, rtol=0, atol=1e-12) | both_na
        agree[c] = {"amc_genes": int(len(m)), "equal_or_both_missing": int(eq.sum()), "differ": int((~eq).sum())}
    return {"copies_match_sources_csv": copies, "all_copies_match": all(copies.values()),
            "kit_vs_m0_covariates_amc_genes": agree,
            "r25_xray_list_reproduction": json.loads((PROCESSED / "m29_r25_xray_reproduction.json").read_text())}


def primary_record(n_items: int, n_reg: int) -> dict:
    return {"step": "M29", "question": ("Which predictions of the project were frozen before their outcome data "
                                        "exist, and how will each be scored?"),
            "primary_test": "none: registration step without a hypothesis test",
            "design_logged_utc": DESIGN_UTC, "n_total": n_items,
            "n_by_group": {"registered_items": n_reg, "inventoried_not_registrable": n_items - n_reg},
            "effect_name": None, "effect": None, "ci95": None, "p_value": None, "outcome": "not assessable",
            "reason_if_not_assessable": "no test by design (registration step)", "covariate_adjusted": False,
            "caveats": ["Nothing was uploaded, registered or submitted (rule R3); the user chooses the destination.",
                        "Model rows are predictions of a dimensionless model whose parameters are assumptions.",
                        "Not part of any correction family."]}


# ---------------------------------------------------------------------------------------------- documents
def registration_md(inv: pd.DataFrame, man: pd.DataFrame, rs: dict, checks: dict) -> str:
    reg = inv[inv["registrable"]]
    nreg = inv[~inv["registrable"]]
    lines = [
        "# Registration of frozen predictions: AMC-SC MechanoGenomics (re-analysis of Latypova et al. 2021, Genes 12:1052)",
        "",
        f"Prepared by step M29 of the project pipeline. Internal freeze {R.FREEZE_DATE} (design logged {DESIGN_UTC}). "
        "**Not yet registered externally**: nothing has been uploaded. The user decides the registry (OSF or a public "
        "repository release) and the upload date; the external timestamp is the registry's. Research information only; "
        "nothing here is clinical or treatment guidance.",
        "",
        "## 1. Study information",
        "### 1.1 Title",
        "Prospective scoring of frozen gene-level and model-level predictions on genes shared between arthrogryposis "
        "multiplex congenita (AMC) and scoliosis.",
        "### 1.2 Description",
        "The project is a gated computational re-analysis of the AMC/scoliosis gene catalogue of Latypova et al. 2021. "
        "Some of its outputs are predictions whose outcome data do not exist yet: two gene-level predictions frozen by a "
        "follow-up session (a ranking of 4,047 genes for future HPO scoliosis annotations; a prospective IMPC test of the "
        "skeletal-lineage lead), two forward predictions implied by finished steps M17 and M26, and 32 rows of three "
        "prediction tables of a dimensionless spinal-rod model (M19, M20, M22). This document fixes, for each, the data "
        "that will score it, the statistic, the threshold, the minimum counts and what counts as confirmed, refuted or "
        "not assessable.",
        "### 1.3 Hypotheses",
        f"{len(reg)} registered items ({(reg['group'] == 'release').sum()} scored on database releases or new cohorts, "
        f"{(reg['group'] == 'model row').sum()} model rows scored on future measurements); {len(nreg)} model rows "
        "are inventoried but not registrable (reasons in Section 3).",
        "",
        "| Item | Claim (direction) | Frozen (UTC) | Earliest scoring |",
        "|---|---|---|---|",
    ]
    for _, r in reg.iterrows():
        lines.append(f"| {r['item_id']} | {r['claim_as_registered']} ({r['direction']}) | {r['frozen_utc']} | "
                     f"{r['earliest_scoring_date']} |")
    lines += [
        "",
        "## 2. Design plan",
        "- Study type: registration of frozen predictions; observational scoring on secondary data (database releases, "
        "published measurements, summary statistics). No data are collected by the project.",
        "- Blinding: no outcome data exist at the freeze for any registered item. Reference releases existing at the "
        f"freeze (HPO {rs['hpo']['reference_release_R0']}, IMPC {rs['impc']['reference_release_R0']}) were named from "
        "listing probes and not opened. Look rules count events without reading predictors.",
        "- Model rows: predictions of a DIMENSIONLESS rod model (M4 family) with assumed, not fitted, parameters; M22 "
        "feeds it measured MYH3 kinetics through a cross-bridge model. Only qualitative or ordinal content is scored; "
        "numerical model values are shown next to measurements for comparison.",
        "",
        "## 3. Sampling plan, variables and analysis plan (one block per item)",
        "",
        G.render_items(),
        "## 4. Inference criteria",
        f"- Alpha {R.ALPHA}, one-sided in the registered direction unless the item uses the interval rule. 'Confirmed' "
        "and 'refuted' are defined per item above; 'refuted' for a directional test means the prediction failed at the "
        "registered threshold, not that the opposite was shown. No multiplicity correction is pre-specified across "
        "items; any later family correction is reported next to the raw verdicts.",
        f"- Every item becomes 'not assessable' if it is not scorable by {R.LAST_SCORING_DATE}.",
        f"- {R.POST_FREEZE}",
        f"- External timestamp: {R.EXTERNAL_TIMESTAMP_RULE}",
        "",
        "## 5. Data and files (SHA-256; `registration_manifest.csv` lists every file per item)",
        "",
        "| File | Package path | Bytes | SHA-256 | Frozen (UTC) |",
        "|---|---|---|---|---|",
    ]
    seen = set()
    for _, r in man.iterrows():
        if r["file"] in seen:
            continue
        seen.add(r["file"])
        lines.append(f"| {r['file']} | {r['package_path']} | {r['bytes']} | `{r['sha256']}` | {r['frozen_utc']} |")
    rr = checks["r25_xray_list_reproduction"]
    lines += [
        "",
        "Definition checks on frozen inputs (no outcome data): copies byte-identical to their artifact versions: "
        f"{checks['all_copies_match']}; the scorer's X-ray rule on the release-25.0 completeness file gives "
        f"{rr['n_xray_done_by_scorer_rule']} MGI genes against {rr['n_frozen_list']} in the frozen list "
        f"(identical: {rr['identical']}); the exact-name rule ('X-ray') gives {rr['exact_name_rule_n']} "
        f"(identical: {rr['exact_name_rule_identical']}). Resolution: {rr['resolution']}.",
        "",
        "## 6. Timeline",
        f"- 2026-11-30: D ranking (05:11Z) and CG design with the release-25.0 list (06:23Z) frozen; M20, M19, M22 tables "
        "frozen (16:53Z, 17:55Z, 21:17Z).",
        f"- {DESIGN_UTC}: M29 design (M17-IMPC, M26-REPL written; scoring rules fixed).",
        "- Upload by the user: date to be recorded in the registry (see the external timestamp rule).",
        "- IMPC items: each IMPC release after 25.0; D-HPO-FWD: HPO releases from 2027-12-01; M26-REPL: when a "
        "qualifying cohort is analysed; model rows: when a qualifying report appears.",
        f"- {R.LAST_SCORING_DATE}: last scoring date.",
        "",
        "## 7. Deviations and disclosures known at registration",
        "1. CG design-before-merge breach: the chondrocyte column was merged into the zebrafish label table to count "
        "missing values before the CG design was saved (no association computed); disclosed in CG_preregistration.md v2. "
        "An unsaved first CG draft used a miscounted universe; it concerns CG Part 1, not the frozen Part 2 test.",
        "2. M15 was not an unseen test (the follow-up session's results were known); M15 contributes no registered "
        "item. The D ranking was trained on outcomes already seen (2022->2026 gains) by design; only its forward use "
        "is prospective.",
        "3. M29 addendum to CG Part 2 (not in the CG text): cumulative re-counting at later IMPC releases if the first "
        "release after 25.0 gives fewer than 20 events; M29 clarifications: one-to-one orthology by the kit rule, "
        "'in the limb atlas' read as a non-missing chondrocyte score, outcome calls from any procedure as the CG text "
        "says (X-ray only as a secondary).",
        "4. M17-IMPC uses lower minimum counts than M17 (5/10/15 instead of 10/10/30) because the forward set is "
        "bounded; it is expected to stay not assessable for several releases.",
        "5. M26's calibration against unrelated diagnoses was post hoc in M26; here it is part of the registered rule.",
        "6. Two parameters stated in the logged rule text were added to the parameter dictionaries after the design "
        "time stamp and before any data existed (M19-P8 min_measures = 3; M20-P5 Cobb range 10-90 deg).",
        "7. Model rows rest on assumed parameters; several measurement types may already exist in the literature for "
        "other populations; only reports published after the freeze count.",
        "8. Stopping rule R2: CG-IMPC is the only item that uses a chondrocyte or osteoblast score.",
        "9. Release-25.0 exclusion list (changed after the M29 design, before any outcome data exist): the frozen CG "
        "list holds genes with a procedure named exactly 'X-ray' (5,846); 166 more genes had only 'X-Ray' or "
        "'X-Ray (GMC)' in release 25.0. The M29 design said a failed definition check would leave the rule text "
        "unchanged; it was changed because the unchanged text would admit these 166 genes, whose release-25.0 X-ray "
        "data exist, into the prospective universes of CG-IMPC and M17-IMPC. The change only removes genes.",
        "",
        "## 8. How to score",
        "`python scripts/score_registered.py --list` shows the inputs per item; `python scripts/score_registered.py "
        "ITEM --config inputs.json --out result.json` applies the registered rule (parameters read from "
        "`scoring_rules.csv`). The scorer was tested on SYNTHETIC fixtures only.",
        "",
    ]
    return "\n".join(lines)


def package(files: dict) -> str:
    members = [(f"{PKG_ROOT}/{k}", v) for k, v in files.items()]
    return G.deterministic_targz(members, OUT / "m29_registration_package.tar.gz")


def run() -> dict:
    OUT.mkdir(parents=True, exist_ok=True)
    problems = [p for it in R.ITEMS for p in G.validate_item(it)]
    if problems:
        raise ValueError(problems)
    ft = file_frozen_times()
    inv, man, rules = inventory(ft), manifest(ft), G.rules_frame()
    rs, checks = release_status(), definition_checks()
    n_reg = int(inv["registrable"].sum())
    outputs = {
        "frozen_prediction_inventory.csv": _csv_bytes(inv), "registration_manifest.csv": _csv_bytes(man),
        "scoring_rules.csv": _csv_bytes(rules), "release_status_at_registration.json": _json_bytes(rs),
        "definition_checks.json": _json_bytes(checks), "m29_primary_test.json": _json_bytes(primary_record(len(inv), n_reg)),
        "REGISTRATION.md": registration_md(inv, man, rs, checks).encode(),
    }
    for k, v in outputs.items():
        (OUT / k).write_bytes(v)
    pkg = {k: outputs[k] for k in ("REGISTRATION.md", "registration_manifest.csv", "scoring_rules.csv",
                                   "release_status_at_registration.json", "definition_checks.json")}
    for name, (rel, sub) in FILES.items():
        pkg[f"{sub}/{name}"] = (REPO_ROOT / rel).read_bytes()
    pkg["scripts/score_registered.py"] = SCORER.read_bytes()
    sha = package(pkg)
    (OUT / "package_contents.csv").write_bytes(_csv_bytes(pd.DataFrame(
        [{"member": f"{PKG_ROOT}/{k}", "bytes": len(v), "sha256": G.sha256_bytes(v)} for k, v in sorted(pkg.items())])))
    return {"n_items": len(inv), "n_registered": n_reg, "package_sha256": sha}
