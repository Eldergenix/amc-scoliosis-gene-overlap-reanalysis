"""M27 runner: Mendelian randomisation of muscle strength, lean mass and bone density on adolescent idiopathic
scoliosis (AIS).  ``run()`` regenerates every file under results/m27/ offline from the cached extracts in
data/raw/external/m27/ (see CHANGELOG_m27.md for the pre-registered design; section numbers below refer to it).
"""
from __future__ import annotations

import json

import numpy as np
import pandas as pd

from . import EXTERNAL, PROCESSED, RESULTS
from . import fetch as F
from . import ldpanel as L
from . import mr
from . import mr_data as D
from . import mr_sources as S

OUT = RESULTS / "m27"
CACHE = EXTERNAL / "m27"
DESIGN_UTC = "2026-11-30T18:13:06+00:00"
MIN_INSTRUMENTS = D.MIN_INSTRUMENTS
N_BOOT = 1000
QUESTION = ("Is there evidence that muscle strength (hand-grip strength) causally affects the risk of adolescent "
            "idiopathic scoliosis?")
PRIMARY_STATEMENT = ("Two-sample Mendelian randomisation, inverse-variance weighted (multiplicative random effects), "
                     "two-sided: effect of genetically predicted right-hand grip strength (Pan-UK Biobank, European, "
                     "GCST90691861) on adolescent idiopathic scoliosis (GCST90179478, European, 1,358 cases and "
                     "12,507 controls); instruments = independent genome-wide significant variants (LD clumping, "
                     "r2 < 0.001 within 10 Mb, 1000 Genomes EUR panel); at least 10 instruments required.")
EST_COLS = ["analysis_id", "class", "p_value_label", "exposure", "outcome", "ancestry_compatible", "selection",
            "method", "n_instruments", "b", "se", "ci_lo", "ci_hi", "p", "odds_ratio", "or_ci_lo", "or_ci_hi",
            "Q", "Q_df", "Q_p", "I2", "egger_intercept", "egger_intercept_se", "egger_intercept_p"]
P_LABEL = {"primary": "raw (primary test; family correction by the lead)",
           "sensitivity": "uncorrected (sensitivity analysis of the primary test)",
           "secondary": "uncorrected (secondary)", "exploratory": "uncorrected (exploratory)"}


# ------------------------------------------------------------------------------------------------- helpers
def _csv(df: pd.DataFrame, name: str) -> None:
    df.to_csv(OUT / name, index=False, float_format="%.10g", lineterminator="\n")


def _json(obj, name: str) -> None:
    def clean(o):
        if isinstance(o, dict):
            return {str(k): clean(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [clean(v) for v in o]
        if isinstance(o, (np.floating, float)):
            return None if not np.isfinite(o) else float(f"{float(o):.10g}")
        if isinstance(o, np.integer):
            return int(o)
        if isinstance(o, np.bool_):
            return bool(o)
        return o
    (OUT / name).write_text(json.dumps(clean(obj), indent=1, sort_keys=True) + "\n")


def _panel(pop: str):
    prefix = CACHE / "ldpanel" / f"{pop}_m27_subset"
    return L.Panel(prefix) if prefix.with_suffix(".bed").exists() else None


def _estimate_rows(spec: dict, ins: pd.DataFrame, selection: str, binary: bool) -> pd.DataFrame:
    t = mr.run_all(ins.bx, ins.by, ins.sx, ins.sy, N_BOOT, mr.SEED)
    t = t.rename(columns={"n": "n_instruments", "intercept": "egger_intercept", "intercept_se": "egger_intercept_se",
                          "intercept_p": "egger_intercept_p"})
    for k in ("analysis_id", "class", "exposure", "outcome", "ancestry_compatible"):
        t[k] = spec[k]
    t["p_value_label"] = P_LABEL[spec["class"]]
    t["selection"] = selection
    for a, b in (("odds_ratio", "b"), ("or_ci_lo", "ci_lo"), ("or_ci_hi", "ci_hi")):
        t[a] = np.exp(t[b]) if binary else np.nan
    return t.reindex(columns=EST_COLS + ["I2_GX"])


def analyse(spec: dict, x: pd.DataFrame, gws: np.ndarray, y: pd.DataFrame, panel, *, scale_x: float = 1.0,
            scale_y: float = 1.0, mode: str = "clump", r2: float = D.R2_PRIMARY) -> dict:
    """One exposure-outcome analysis: instruments, estimates, diagnostics, leave-one-out."""
    ins, funnel = D.select_instruments(x, y, panel, gws=gws, r2=r2, mode=mode)
    ins[["bx", "sx"]] = ins[["bx", "sx"]] / scale_x
    ins[["by", "sy"]] = ins[["by", "sy"]] / scale_y
    ins.insert(0, "analysis_id", spec["analysis_id"])
    ins["F"] = (ins.bx / ins.sx) ** 2
    ins["ratio"] = ins.by / ins.bx
    selection = (f"LD clumping r2 < {r2:g} within 10 Mb ({spec['panel']} panel)" if mode == "clump"
                 else "distance-only pruning, 1 Mb (no LD information)")
    n = len(ins)
    binary = spec["binary_outcome"]
    summ = {"analysis_id": spec["analysis_id"], "class": spec["class"], "exposure": spec["exposure"],
            "outcome": spec["outcome"], "ancestry_compatible": spec["ancestry_compatible"], "selection": selection,
            **{f"funnel_{k}": v for k, v in funnel.items()}, "n_instruments": n,
            "status": "assessed" if n >= MIN_INSTRUMENTS else "not assessable",
            "reason": "" if n >= MIN_INSTRUMENTS else f"{n} independent instruments; minimum is {MIN_INSTRUMENTS}"}
    est = loo = None
    if n > 0:
        summ.update(mr.f_statistics(ins.bx, ins.sx))
        st = mr.steiger(ins.bx, ins.sx, spec["n_x"], ins.by, ins.sy, spec["n_y"])
        ins["steiger_pass"] = st.pop("pass_mask")
        summ.update({f"steiger_{k}" if not k.startswith("steiger") else k: v for k, v in st.items()})
        # descriptive aid (added after results were seen): outcome r2 summed over n null variants, E[z^2] = 1
        summ["outcome_r2_expected_from_noise_alone"] = n / (spec["n_y"] - 1.0)
        if binary and ins.eaf_exposure.notna().all():
            r2x = mr.variance_explained(ins.bx, ins.eaf_exposure)
            mde = mr.min_detectable_log_or(r2x, spec["n_cases"], spec["n_controls"])
            summ.update({"r2_exposure_sd_units": r2x, "min_detectable_log_or_80pct": mde,
                         "min_detectable_or_80pct": float(np.exp(mde)),
                         "power_for_or_1.2": mr.power_for_log_or(np.log(1.2), r2x, spec["n_cases"],
                                                                 spec["n_controls"])})
    if n >= MIN_INSTRUMENTS:
        est = _estimate_rows(spec, ins, selection, binary)
        summ["I2_GX"] = float(est.loc[est.method == "MR-Egger", "I2_GX"].iloc[0])
        loo = mr.leave_one_out(ins.bx, ins.by, ins.sy)
        loo.insert(0, "analysis_id", spec["analysis_id"])
        loo["chr"], loo["pos"] = ins.chr.to_numpy(), ins.pos.to_numpy()
        est = est.drop(columns="I2_GX")
    return {"spec": spec, "instruments": ins, "summary": summ, "estimates": est, "loo": loo}


def _spec(aid, cls, exposure_key, outcome_key, panel, compatible, *, reverse=False):
    xs, ys = S.SOURCES[exposure_key], S.SOURCES[outcome_key]
    n = lambda s: s["n"] if "n" in s else s["n_cases"] + s["n_controls"]                  # noqa: E731
    return {"analysis_id": aid, "class": cls, "exposure_key": exposure_key, "outcome_key": outcome_key,
            "exposure": f"{xs['trait']} ({xs['accession']}, {xs['ancestry']})",
            "outcome": f"{ys['trait']} ({ys['accession']}, {ys['ancestry']})",
            "ancestry_compatible": compatible, "panel": panel, "n_x": n(xs), "n_y": n(ys),
            "binary_outcome": ys["kind"] == "outcome", "n_cases": ys.get("n_cases"),
            "n_controls": ys.get("n_controls"), "reverse": reverse}


# ------------------------------------------------------------------------------------------------- checks
def outcome_orientation(eur_raw: pd.DataFrame, jp: pd.DataFrame) -> dict:
    res = D.orientation_evidence(eur_raw, jp)
    res["rule"] = ("adopt the single convention with >= 90 percent sign concordance with GCST008789 on >= 10 "
                   "variants (p < 5e-8 in GCST008789, p < 1e-4 in GCST90179478); otherwise undetermined")
    res["effect_column_nonnegative_share"] = float((eur_raw.b >= 0).mean())
    res["allele7_equals_alt_share"] = float((eur_raw.allele7 == eur_raw.alt).mean())
    res["allele7_equals_ref_share"] = float((eur_raw.allele7 == eur_raw.ref).mean())
    from scipy import stats
    ok = (eur_raw.p > 0) & (eur_raw.se > 0) & (eur_raw.b > 0)
    pw = 2 * stats.norm.sf(np.abs(eur_raw.b[ok] / eur_raw.se[ok]))
    res["wald_check_median_abs_log10_p_ratio"] = float(np.median(np.abs(np.log10(pw) - np.log10(eur_raw.p[ok]))))
    assoc, var = CACHE / "gwas_catalog_associations_GCST008789.json", CACHE / "ensembl_variation_GCST008789_GRCh37.json"
    if assoc.exists() and var.exists():
        rs_pos = {}
        for rid, rec in json.loads(var.read_text()).items():
            for m in rec.get("mappings", []):
                if m.get("assembly_name") == "GRCh37":
                    for name in [rid] + list(rec.get("synonyms", [])):
                        rs_pos.setdefault(name, set()).add((str(m.get("seq_region_name")), int(m.get("start"))))
        res["gcst008789_or_refers_to_a1_catalog_check"] = D.catalog_risk_allele_check(jp, assoc, rs_pos)
    else:
        res["gcst008789_or_refers_to_a1_catalog_check"] = {"n_checked": 0, "note": "catalog files not in the cache"}
    return res


def ld_crosscheck(eur_panel) -> pd.DataFrame:
    """Panel r^2 against the Ensembl REST LD endpoint (1000 Genomes phase 3 EUR) for the cached variant pairs."""
    cols = ["rsid_1", "rsid_2", "chr", "pos_1", "pos_2", "r2_panel", "r2_ensembl", "abs_difference"]
    pairs_file = CACHE / "ensembl_ld" / "pairs.json"
    if eur_panel is None or not pairs_file.exists():
        return pd.DataFrame(columns=cols)
    rows = []
    for p in json.loads(pairs_file.read_text()):
        f = CACHE / "ensembl_ld" / f"{p['rsid_1']}_{p['rsid_2']}.json"
        i = np.flatnonzero(eur_panel.key == p["key_1"])
        j = np.flatnonzero(eur_panel.key == p["key_2"])
        if not f.exists() or len(i) != 1 or len(j) != 1:
            continue
        ans = json.loads(f.read_text())
        if not ans:
            continue
        r2p = float(L.r2_pairs(eur_panel.G, int(i[0]), [int(j[0])])[0])
        r2e = float(ans[0]["r2"])
        rows.append({"rsid_1": p["rsid_1"], "rsid_2": p["rsid_2"], "chr": p["key_1"] // 10**10,
                     "pos_1": p["key_1"] % 10**10, "pos_2": p["key_2"] % 10**10, "r2_panel": r2p, "r2_ensembl": r2e,
                     "abs_difference": abs(r2p - r2e)})
    return pd.DataFrame(rows, columns=cols)


def panel_verification() -> pd.DataFrame:
    rows = []
    for pop in ("EUR", "EAS"):
        f = CACHE / "ldpanel" / f"{pop}_panel_verification.json"
        if not f.exists():
            continue
        v = json.loads(f.read_text())
        d = v["ld_decay_chr22"]
        rows.append({"population": pop, "archive_sha256": v["archive_sha256"], "archive_bytes": v["archive_bytes"],
                     "chromosomes": v["chromosomes"], "variants_total": v["variants_total"],
                     "samples": v["per_chromosome"][0]["n_samples"],
                     "variant_counts_match_manifest": v["all_variant_counts_match_manifest"],
                     "sample_counts_match_manifest": v["all_sample_counts_match_manifest"],
                     "ids_are_chr_pos_ref_alt": v["all_ids_are_chr_pos_a2_a1"],
                     "chr22_mean_r2_within_10kb": d["mean_r2_0_10000"],
                     "chr22_mean_r2_100_200kb": d["mean_r2_100000_200000"],
                     "chr22_mean_r2_1_2Mb": d["mean_r2_1000000_2000000"],
                     "unlinked_expectation_1_over_n": v["unlinked_expectation_1_over_n"],
                     "subset_variants": v["subset_variants"], "positions_wanted": v["positions_wanted"]})
    return pd.DataFrame(rows)


def access_log() -> pd.DataFrame:
    rows = [json.loads(ln) for ln in (PROCESSED / "m27_source_probes.jsonl").read_text().splitlines() if ln.strip()]
    d = pd.DataFrame(rows)
    d["host"] = d.url.str.extract(r"https?://([^/]+)/")
    d["outcome"] = np.where(d.status.isna(), "blocked or failed: " + d.get("error", pd.Series("", index=d.index))
                            .fillna("").str.slice(0, 80), "HTTP " + d.status.astype("Int64").astype(str))
    return d.reindex(columns=["utc", "host", "url", "purpose", "outcome", "bytes"])


def data_sources() -> pd.DataFrame:
    man = F._load_manifest()
    rows = []
    for key in S.PRIORITY:
        s = S.SOURCES[key]
        e = man.get(S.extract_name(key))
        have = e is not None and S.extract_path(key).exists()
        rows.append({"key": key, "accession": s["accession"], "trait": s["trait"], "ancestry": s["ancestry"],
                     "role": s["role"], "n": s.get("n", np.nan), "n_cases": s.get("n_cases", np.nan),
                     "n_controls": s.get("n_controls", np.nan), "url": s["url"],
                     "retrieved": bool(have), "upstream_bytes": e["upstream_bytes"] if have else np.nan,
                     "upstream_sha256": e["upstream_sha256"] if have else "",
                     "upstream_md5": e["upstream_md5"] if have else "",
                     "md5_verified_against_publisher": e["upstream_md5_verified_against_publisher"] if have else "",
                     "rows_read": e["rows_read"] if have else np.nan, "rows_kept": e["rows_kept"] if have else np.nan,
                     "extract": S.extract_name(key) if have else "", "extract_sha256": e["sha256"] if have else "",
                     "extract_filter": e["filter"] if have else ""})
    return pd.DataFrame(rows)


def exposure_availability() -> pd.DataFrame:
    """What the cached public listings (data/raw/external/m27/probes/) say about East Asian exposure GWAS and fetal
    eQTL data.  Basis of 'not assessable' for S5 and 'not assessed' for S6; rebuilt offline."""
    d = CACHE / "probes"
    rows = []
    grip = r"grip|muscle strength|dynamomet"
    other = r"bone|BMD|QUS|T.?score|stiffness|lean|fat.?free|muscle mass"
    for label, f in (("BioBank Japan PheWeb", "pheweb_jp_phenotypes.json"), ("KoGES PheWeb", "koges_phenotypes.json"),
                     ("China Kadoorie Biobank PheWeb", "ckb_phenotypes.json"),
                     ("Taiwan Biobank PheWeb", "twb_phenotypes.json")):
        if not (d / f).exists():
            continue
        t = pd.DataFrame(json.loads((d / f).read_text()))
        name = t["phenostring"].astype(str) if "phenostring" in t else t["phenocode"].astype(str)
        hit = t[name.str.contains(other, case=False, regex=True)]
        n = hit["num_samples"].fillna(hit.get("num_cases", np.nan)) if len(hit) else []
        note = "; ".join(f"{c} (n={int(v) if pd.notna(v) else 'NA'})" for c, v in zip(hit["phenocode"], n))
        if "HGS" in set(t["phenocode"]):
            m = t[t.phenocode == "HGS"].num_samples.iloc[0]
            note += (f"phenocode HGS has n={int(m)}, shared by {int((t.num_samples == m).sum())} phenocodes that are "
                     "gene symbols (read as the HGS protein, not hand-grip strength)")
        rows.append({"source": label, "listing": f, "entries": len(t),
                     "entries_matching_grip_strength": int(name.str.contains(grip, case=False, regex=True).sum()),
                     "with_full_summary_statistics": np.nan, "east_asian_with_full_summary_statistics": np.nan,
                     "bone_or_lean_mass_entries_or_note": note})
    for trait in ("grip_strength", "appendicular_lean_mass", "lean_body_mass", "heel_bone_mineral_density",
                  "femoral_neck_bone_mineral_density", "spine_bone_mineral_density"):
        f = d / f"gwas_catalog_{trait}_studies.csv"
        if not f.exists():
            continue
        t = pd.read_csv(f)
        full = t["full"].astype(str).eq("True")
        ea = t["anc"].astype(str).str.contains("East Asian") & full
        only = ea & ~t["anc"].astype(str).str.contains("European|African|Hispanic|South Asian|Middle East|Other")
        mixed = "; ".join(t.acc[ea & ~only])
        rows.append({"source": "GWAS Catalog, trait " + trait.replace("_", " "), "listing": f.name, "entries": len(t),
                     "entries_matching_grip_strength": len(t) if trait == "grip_strength" else np.nan,
                     "with_full_summary_statistics": int(full.sum()),
                     "east_asian_with_full_summary_statistics": int(only.sum()),
                     "bone_or_lean_mass_entries_or_note":
                         ("mixed-ancestry studies including East Asian samples: " + mixed) if mixed else ""})
    f = d / "twb_download_note.html"
    if f.exists():
        txt = f.read_text(errors="replace")
        rows.append({"source": "Taiwan Biobank download note", "listing": f.name, "entries": np.nan,
                     "bone_or_lean_mass_entries_or_note":
                         "states 'PheWeb data is not available for download': "
                         + str("PheWeb data is not available for download" in txt)})
    f = d / "eqtl_catalogue_dataset_metadata_r7.tsv"
    if f.exists():
        t = pd.read_csv(f, sep="\t")
        text = t.astype(str).agg(" ".join, axis=1)
        fetal = t[text.str.contains(r"fetal|foetal|embry|prenatal|placenta|progenitor", case=False, regex=True)]
        rows.append({"source": "eQTL Catalogue release 7 dataset table", "listing": f.name, "entries": len(t),
                     "bone_or_lean_mass_entries_or_note": "fetal-derived or gestational entries: "
                     + "; ".join(sorted(set(fetal.study_label + " / " + fetal.tissue_label)))})
    cols = ["source", "listing", "entries", "entries_matching_grip_strength", "with_full_summary_statistics",
            "east_asian_with_full_summary_statistics", "bone_or_lean_mass_entries_or_note"]
    return pd.DataFrame(rows).reindex(columns=cols).rename(columns={"bone_or_lean_mass_entries_or_note": "note"})


# ------------------------------------------------------------------------------------------------- runner
def run() -> dict:
    OUT.mkdir(parents=True, exist_ok=True)
    have = {k: S.have_extract(k) for k in S.PRIORITY}
    eur, eas = _panel("EUR"), _panel("EAS")
    not_assessed = [
        {"item": "S5 East Asian exposures (grip strength, lean mass, bone density) on Japanese AIS (GCST008789)",
         "status": "not assessable",
         "reason": "no East Asian exposure GWAS with retrievable full summary statistics (GWAS Catalog, BioBank "
                   "Japan, KoGES and China Kadoorie Biobank PheWeb have none for grip strength; Taiwan Biobank "
                   "states that PheWeb data are not available for download)"},
        {"item": "S6 colocalisation of AIS loci with fetal expression QTL", "status": "not assessed",
         "reason": "no openly retrievable fetal eQTL data set from a pre-specified tissue (eQTL Catalogue release 7: "
                   "only cultured neural progenitors, iPSC-derived floor-plate progenitors and placenta); the "
                   "colocalisation code is verified on a SYNTHETIC fixture only"},
        {"item": "MR-PRESSO and other outlier-removal estimators", "status": "not run", "reason": "not in the design"},
        {"item": "conditional instrument strength for the multivariable analysis (E1)", "status": "not computed",
         "reason": "needs the phenotypic covariance of the exposures, which summary statistics do not give"}]
    results, mv_rows, scales = [], [], {}
    orient = None
    eur_out = jp_out = None
    if have["ais_eur"] and have["ais_jp"]:
        eur_raw, jp_raw = D.load_ais_eur(), D.load_ais_jp()
        orient = outcome_orientation(eur_raw, jp_raw)
        if orient["adopted"]:
            eur_out = D.orient_ais_eur(eur_raw, orient["adopted"])
        if eas is not None:
            jp_out = D.jp_standard_errors(jp_raw, eas)
            orient["gcst008789_se_derivation"] = {
                "k_by_number_of_studies": jp_out.attrs["k_by_n_studies"], "n_calibration": jp_out.attrs["n_calibration"],
                "rows_se_from_ratio": int((jp_out.se_source == "ratio").sum()),
                "rows_se_predicted": int((jp_out.se_source == "predicted").sum()),
                "rows_without_se": int((jp_out.se_source == "none").sum())}
        _json(orient, "outcome_allele_orientation.json")
    xs = {}
    for k in S.CANDIDATE_EXPOSURES + S.COVARIATE_EXPOSURES:
        if have[k]:
            xs[k] = D.load_exposure(k)
            scales[k] = D.exposure_scale(xs[k])
    outcomes = {"ais_eur": (eur_out, eur, "EUR"), "ais_jp": (jp_out, eur, "EUR")}

    def forward(aid, cls, xk, yk, compatible, **kw):
        y, panel, pop = outcomes[yk]
        why = (f"exposure file {S.SOURCES[xk]['accession']} not retrieved" if xk not in xs else
               "outcome table not usable (file missing, allele orientation undetermined or standard errors "
               "not derivable)" if y is None else "LD panel subset missing" if panel is None else None)
        if why:
            not_assessed.append({"item": aid, "status": "not assessed", "reason": why})
            return None
        spec = _spec(aid, cls, xk, yk, pop, compatible)
        r = analyse(spec, xs[xk], (xs[xk].chi2 >= S.CHI2_GWS).to_numpy(), y, panel,
                    scale_x=scales[xk]["divisor"], **kw)
        results.append(r)
        return r

    prim = forward("P_grip_right_on_AIS_EUR", "primary", "grip_r", "ais_eur", True)
    forward("P_sens_r2_0.01", "sensitivity", "grip_r", "ais_eur", True, r2=0.01)
    forward("P_sens_distance_1Mb", "sensitivity", "grip_r", "ais_eur", True, mode="distance")
    if prim is not None and prim["estimates"] is not None:
        ins = prim["instruments"]
        keep = ins[ins.steiger_pass]
        spec = dict(prim["spec"], analysis_id="P_sens_steiger_filtered", **{"class": "sensitivity"})
        if len(keep) >= MIN_INSTRUMENTS:
            est = _estimate_rows(spec, keep, prim["summary"]["selection"] + "; instruments failing the Steiger "
                                 "filter removed", True).drop(columns="I2_GX")
            results.append({"spec": spec, "instruments": None, "estimates": est, "loo": None,
                            "summary": {"analysis_id": spec["analysis_id"], "class": "sensitivity",
                                        "exposure": spec["exposure"], "outcome": spec["outcome"],
                                        "ancestry_compatible": True, "n_instruments": len(keep),
                                        "selection": est.selection.iloc[0], "status": "assessed", "reason": ""}})
        else:
            not_assessed.append({"item": "P_sens_steiger_filtered", "status": "not assessable",
                                 "reason": f"{len(keep)} instruments pass the Steiger filter; minimum is "
                                           f"{MIN_INSTRUMENTS}"})
    forward("S1_lean_mass_on_AIS_EUR", "secondary", "alm", "ais_eur", True)
    forward("S2_bone_density_on_AIS_EUR", "secondary", "ebmd", "ais_eur", True)
    forward("S3a_grip_right_on_AIS_JP_cross_ancestry", "secondary", "grip_r", "ais_jp", False)
    forward("S3b_lean_mass_on_AIS_JP_cross_ancestry", "secondary", "alm", "ais_jp", False)
    forward("S3c_bone_density_on_AIS_JP_cross_ancestry", "secondary", "ebmd", "ais_jp", False)
    forward("E2_grip_left_on_AIS_EUR", "exploratory", "grip_l", "ais_eur", True)

    # S4 reverse direction: AIS instruments on right-hand grip strength
    for aid, yk, src, panel, pop, compatible in (
            ("S4a_AIS_EUR_on_grip_right_reverse", "ais_eur", eur_out, eur, "EUR", True),
            ("S4b_AIS_JP_on_grip_right_reverse_cross_ancestry", "ais_jp", jp_out, eas, "EAS", False)):
        if src is None or panel is None or "grip_r" not in xs:
            not_assessed.append({"item": aid, "status": "not assessed", "reason": "a required table is missing"})
            continue
        spec = _spec(aid, "secondary", yk, "grip_r", pop, compatible, reverse=True)
        xa = src[np.isfinite(src.b) & (src.se > 0)].copy()
        results.append(analyse(spec, xa, (xa.p < 5e-8).to_numpy(), xs["grip_r"], panel,
                               scale_y=scales["grip_r"]["divisor"]))

    # E1 multivariable IVW: grip strength adjusted for height and BMI, grip-strength instruments only
    for r in [x for x in results if x["spec"]["analysis_id"] in ("P_grip_right_on_AIS_EUR",
                                                                  "S3a_grip_right_on_AIS_JP_cross_ancestry")]:
        aid = "E1_mvmr_" + r["spec"]["analysis_id"]
        if "height" not in xs or "bmi" not in xs or r["estimates"] is None:
            not_assessed.append({"item": aid, "status": "not assessed",
                                 "reason": "height or BMI file not retrieved, or fewer than 10 instruments"})
            continue
        ins = r["instruments"].copy()
        ins["key"] = ins.chr.astype(np.int64) * 10**10 + ins.pos.astype(np.int64)
        cols = {}
        for k in ("height", "bmi"):
            c = xs[k].drop_duplicates("key", keep=False)
            m = ins[["key", "effect_allele", "other_allele"]].merge(c[["key", "ea", "oa", "b"]], on="key", how="left")
            rel = mr.allele_relation(m.effect_allele, m.other_allele, m.ea.fillna("N"), m.oa.fillna("N"))
            cols[k] = np.where(rel != 0, rel * m.b / scales[k]["divisor"], np.nan)
        ok = np.isfinite(cols["height"]) & np.isfinite(cols["bmi"])
        t = mr.mvmr_ivw(np.column_stack([ins.bx[ok], cols["height"][ok], cols["bmi"][ok]]), ins.by[ok], ins.sy[ok],
                        ["grip strength (right)", "standing height", "body mass index"])
        t.insert(0, "analysis_id", aid)
        t["class"], t["p_value_label"] = "exploratory", P_LABEL["exploratory"]
        t["outcome"] = r["spec"]["outcome"]
        t["n_instruments_dropped_missing_covariate"] = int((~ok).sum())
        t["odds_ratio"], t["or_ci_lo"], t["or_ci_hi"] = (np.exp(t.b), np.exp(t.b - 1.959963984540054 * t.se),
                                                         np.exp(t.b + 1.959963984540054 * t.se))
        mv_rows.append(t)

    # ------------------------------------------------------------------------------------------- tables
    est = [r["estimates"] for r in results if r["estimates"] is not None]
    _csv(pd.concat(est, ignore_index=True) if est else pd.DataFrame(columns=EST_COLS), "mr_estimates.csv")
    summ = pd.DataFrame([r["summary"] for r in results])
    _csv(summ, "mr_analyses.csv")
    ins_all = [r["instruments"] for r in results if r["instruments"] is not None and len(r["instruments"])]
    ins_cols = ["analysis_id", "chr", "pos", "effect_allele", "other_allele", "eaf_exposure", "bx", "sx", "by", "sy",
                "outcome_alleles_swapped", "panel_id", "F", "ratio", "steiger_pass"]
    _csv(pd.concat(ins_all, ignore_index=True).reindex(columns=ins_cols) if ins_all
         else pd.DataFrame(columns=ins_cols), "mr_instruments.csv")
    loo = [r["loo"] for r in results if r["loo"] is not None]
    _csv(pd.concat(loo, ignore_index=True) if loo else pd.DataFrame(columns=["analysis_id", "left_out", "b", "se",
                                                                              "p", "chr", "pos"]),
         "mr_leave_one_out.csv")
    _csv(pd.concat(mv_rows, ignore_index=True) if mv_rows else pd.DataFrame(columns=["analysis_id", "exposure"]),
         "mvmr_estimates.csv")
    for r in results:
        if r["estimates"] is None and r["summary"]["status"] == "not assessable":
            not_assessed.append({"item": r["summary"]["analysis_id"], "status": "not assessable",
                                 "reason": r["summary"]["reason"]})
    _csv(pd.DataFrame(not_assessed), "not_assessed.csv")
    _csv(pd.DataFrame([{"exposure_key": k, "accession": S.SOURCES[k]["accession"], **v} for k, v in scales.items()]),
         "exposure_scale.csv")
    _csv(panel_verification(), "ld_panel_verification.csv")
    _csv(ld_crosscheck(eur), "ld_panel_ensembl_crosscheck.csv")
    _csv(access_log(), "access_log.csv")
    _csv(exposure_availability(), "exposure_availability.csv")
    _csv(data_sources(), "data_sources.csv")
    primary = primary_record(prim, orient, have)
    _json(primary, "m27_primary_test.json")
    return primary


def primary_record(prim, orient, have) -> dict:
    caveats = [
        "Outcome GWAS has 1,358 cases: power is low (see min_detectable_or_80pct).",
        "Exposure is adult hand-grip strength in UK Biobank, not fetal or adolescent muscle force; MR estimates the "
        "effect of a lifelong genetic predisposition.",
        "Absolute grip strength scales with body size; height and BMI are possible pleiotropic paths (analysis E1).",
        "Instruments were selected in the exposure GWAS itself (winner's curse biases toward the null).",
        "DEVIATION D2 (affects this test): the effect allele of GCST90179478 is not documented in the deposit. The "
        "design named two candidate conventions (Alt_Allele, Ref_Allele) and said 'not assessable' if neither reached "
        "90 percent sign concordance with GCST008789; neither did (0.76, 0.24). After the outcome file was opened, and "
        "before any exposure-outcome estimate was computed, a third convention was added (effect allele = seventh "
        "column, the risk allele; EFFECT_RA is never negative) and passed the same rule (0.95). Under the literal "
        "text of the design this test would be 'not assessable'; the lead decides which label enters the family "
        "(results/m27/outcome_allele_orientation.json, CHANGELOG_m27.md section 2).",
        "The primary outcome GWAS is GCST90179478 (ancestry-matched), not M3's primary study GCST008789; the "
        "cross-ancestry analysis with GCST008789 is a labelled secondary.",
        "LD panel has 503 samples; r2 < 0.001 is at the sampling-noise floor and discards some independent variants.",
        "A multi-allelic site is recognised only among stored rows of each extract."]
    base = {"step": "M27", "question": QUESTION, "primary_test": PRIMARY_STATEMENT, "design_logged_utc": DESIGN_UTC,
            "direction": "two-sided", "covariate_adjusted": False, "caveats": caveats,
            "outcome_under_literal_design_text": "not assessable (deviation D2: outcome effect-allele convention "
                                                 "outside the two named in the design)",
            "minimum_instruments": MIN_INSTRUMENTS, "effect_name": "odds ratio of AIS per 1 SD higher genetically "
            "predicted right-hand grip strength (IVW)"}
    reason = None
    if not (have["grip_r"] and have["ais_eur"]):
        reason = "exposure or outcome summary statistics not retrieved"
    elif orient is None or not orient["adopted"]:
        reason = "effect allele of the outcome file GCST90179478 could not be determined"
    elif prim is None:
        reason = "LD panel subset missing"
    elif prim["estimates"] is None:
        reason = prim["summary"]["reason"]
    if reason:
        n = prim["summary"]["n_instruments"] if prim is not None else 0
        return dict(base, n_total=n, n_by_group={"instruments": n}, effect=None, ci95=[None, None], p_value=None,
                    outcome="not assessable", reason_if_not_assessable=reason)
    e = prim["estimates"].iloc[0]
    s = prim["summary"]
    return dict(base, n_total=int(e.n_instruments),
                n_by_group={"instruments": int(e.n_instruments), "exposure_gwas_n": prim["spec"]["n_x"],
                            "outcome_cases": prim["spec"]["n_cases"], "outcome_controls": prim["spec"]["n_controls"]},
                effect=float(e.odds_ratio), ci95=[float(e.or_ci_lo), float(e.or_ci_hi)], p_value=float(e.p),
                log_odds_ratio=float(e.b), log_odds_ratio_se=float(e.se),
                outcome="supported" if e.p < 0.05 else "not supported", reason_if_not_assessable=None,
                heterogeneity={"Q": float(e.Q), "Q_df": int(e.Q_df), "Q_p": float(e.Q_p), "I2": float(e.I2)},
                instrument_strength={"F_mean": s["F_mean"], "F_min": s["F_min"]},
                min_detectable_or_80pct=s.get("min_detectable_or_80pct"),
                variance_explained_in_exposure=s.get("r2_exposure_sd_units"))


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
