"""M13 runner: epigenetic regulation (imprinting, chromatin regulators, methylation episignatures).

Run with ``python scripts/run_milestone.py m13``. Works offline from the cache (data/raw/external/); the
catalogues are fetched with ``amc_sc.epigenetics.fetch_all()``. Design: CHANGELOG_m13.md, section 1.
No random step is used (SEED is recorded for completeness).
"""
from __future__ import annotations

import json
import math

import numpy as np
import pandas as pd

from . import PROCESSED, RAW, RESULTS, SEED
from . import epigenetics as E
from . import hygiene as H
from . import m0 as M0

OUT = RESULTS / "m13"
DESIGN_LOGGED_UTC = "2026-11-30T01:27:54+00:00"
ALPHA = 0.05
POWER_TARGET = 0.80
MIN_IMPRINTED_AMC = 6          # fixed in the design from the margins 229 / 212 alone
SPARSE_BELOW = 10
POWER_GRID = (2.0, 3.0, 5.0, 10.0)
POWER_M_GRID = (5, 6, 8, 10, 15, 20, 30)   # margin-only table, deviation D4
NAMED_NONCODING = ("H19", "KCNQ1OT1", "SNHG14", "SNORD115-1", "SNORD116-1", "PWAR1", "PWRN1")
SETS = {"intersection": "amc_sc_intersection", "amc_only": "amc_only", "scoliosis_only": "scoliosis_only"}
QUESTION = ("Is imprinting or chromatin regulation over-represented among scoliosis-associated genes of the "
            "Latypova et al. 2021 catalogue?")
PRIMARY_STATEMENT = ("Among the 441 AMC genes, imprinted genes (Geneimprint status 'Imprinted', mapped to HGNC) "
                     "are more frequent in the AMC-and-scoliosis intersection (229) than in the AMC-only set "
                     "(212): two-sided Fisher exact test, conditional odds ratio with exact 95% interval; "
                     "supported if p < 0.05 and odds ratio > 1; not assessable if fewer than 6 imprinted genes "
                     "are among the AMC genes.")


def _clean(o):
    """JSON-safe copy: numpy scalars to Python, non-finite floats to None."""
    if isinstance(o, dict):
        return {str(k): _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, (np.bool_, bool)):
        return bool(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating, float)):
        f = float(o)
        return f if math.isfinite(f) else None
    return o


def _dump(path, obj):
    path.write_text(json.dumps(_clean(obj), indent=2) + "\n")


# ------------------------------------------------------------------------------ catalogues
def build_catalogues(hgnc: pd.DataFrame | None = None) -> dict:
    """Parse the cached catalogues and map them to HGNC IDs."""
    hgnc = H.load_hgnc() if hgnc is None else hgnc
    gi = E.parse_geneimprint(E.GENEIMPRINT_FILE.read_text(encoding="utf-8", errors="replace"))
    gi_audit = E.map_geneimprint(gi, hgnc)
    gi_gene = E.geneimprint_gene_level(gi_audit)
    gi_audit_len = E.map_geneimprint(gi, hgnc, lenient=True)          # deviation D1 (post hoc sensitivity)
    gi_gene_len = E.geneimprint_gene_level(gi_audit_len)
    tabs = {k: pd.read_csv(E.epifactors_path(k), dtype=str) for k in E.EPIFACTORS_FILES}
    ef_ent = E.map_epifactors(tabs, hgnc)
    ef_gene = E.epifactors_gene_level(ef_ent)
    levy, levy_info = E.parse_levy_table1(E.LEVY_FILE.read_text(encoding="utf-8"))
    epi = E.map_episignatures(levy, hgnc)
    return {"hgnc": hgnc, "geneimprint_audit": gi_audit, "geneimprint_gene": gi_gene,
            "geneimprint_audit_lenient": gi_audit_len, "geneimprint_gene_lenient": gi_gene_len,
            "epifactors_entries": ef_ent,
            "epifactors_gene": ef_gene, "levy_table": levy, "levy_info": levy_info, "episignature": epi}


def annotate(cov: pd.DataFrame, cat: dict) -> pd.DataFrame:
    """Per-gene flags for the 1,116 list genes (joined by HGNC ID)."""
    g = cov[["hgnc_id", "approved_symbol", "partition", "in_A", "in_S", "locus_group", "location"]].copy()
    gi = cat["geneimprint_gene"].set_index("hgnc_id")
    for c in ("imprinted", "imprint_predicted"):
        g[c] = g["hgnc_id"].isin(set(gi.index[gi[c]]))
    g["geneimprint_statuses"] = g["hgnc_id"].map(gi["geneimprint_statuses"])
    g["geneimprint_alleles"] = g["hgnc_id"].map(gi["geneimprint_alleles"])
    g["imprinted_or_predicted"] = g["imprinted"] | g["imprint_predicted"]
    gil = cat["geneimprint_gene_lenient"].set_index("hgnc_id")
    g["imprinted_lenient"] = g["hgnc_id"].isin(set(gil.index[gil["imprinted"]]))            # D1, post hoc
    g["geneimprint_statuses_lenient"] = g["hgnc_id"].map(gil["geneimprint_statuses"])
    g["imprinted_protein_coding"] = g["imprinted"] & (g["locus_group"] == "protein-coding gene")
    ef = cat["epifactors_gene"].set_index("hgnc_id")
    for c in ("chromatin_regulator", "chromatin_regulator_no_rna_mod", "chromatin_regulator_incl_histone_lncrna"):
        g[c] = g["hgnc_id"].isin(set(ef.index[ef[c]]))
    g["epifactors_function"] = g["hgnc_id"].map(ef["epifactors_function"])
    epi_ids = set(cat["episignature"]["hgnc_id"].dropna())
    g["episignature_levy2022"] = g["hgnc_id"].isin(epi_ids)
    return g


# --------------------------------------------------------------------------------- contrasts
def contrast_row(ann: pd.DataFrame, design: pd.DataFrame, flag: str, label: str, role: str,
                 restrict: pd.Series | None = None) -> dict:
    """Intersection vs AMC-only for one binary flag: Fisher on all AMC genes, Firth naive and adjusted on
    the M0 complete cases. ``restrict`` (boolean, indexed like ann) limits the population (sensitivity)."""
    a = ann[ann["in_A"]] if restrict is None else ann[ann["in_A"] & restrict]
    inter = a["partition"] == "amc_sc_intersection"
    x = a[flag].to_numpy(bool)
    fi = E.fisher_2x2(int((x & inter).sum()), int((~x & inter).sum()),
                      int((x & ~inter).sum()), int((~x & ~inter).sum()))
    row = {"analysis": label, "role": role, "flag": flag, "n_genes": int(len(a)),
           "n_intersection": int(inter.sum()), "n_amc_only": int((~inter).sum()),
           "n_flag": int(x.sum()), "n_flag_intersection": fi["a"], "n_flag_amc_only": fi["c"],
           "odds_ratio_fisher": fi["odds_ratio"], "or_fisher_ci_low": fi["ci_low"],
           "or_fisher_ci_high": fi["ci_high"], "p_fisher_two_sided": fi["p_fisher"]}
    d = design[design["hgnc_id"].isin(set(a["hgnc_id"]))]
    xd = d["hgnc_id"].map(dict(zip(ann["hgnc_id"], ann[flag]))).to_numpy(float)
    yd = d["in_S"].to_numpy(float)
    row.update({"n_complete_cases": int(len(d)), "n_flag_complete_cases": int(xd.sum()),
                "sparse": bool(xd.sum() < SPARSE_BELOW)})
    keys = ["or_naive", "or_naive_ci_low", "or_naive_ci_high", "p_naive", "or_adj", "or_adj_ci_low",
            "or_adj_ci_high", "p_adj"]
    if restrict is None and 0 < xd.sum() < len(d):
        c = M0.contrast_one(d, yd, xd)
        row.update({k: float(c[k]) for k in keys})
        row["firth_status"] = "run"
    else:
        row.update({k: np.nan for k in keys})
        row["firth_status"] = ("not run: indicator constant among complete cases" if restrict is None
                               else "not run: restricted population (covariates are z-scored on all AMC genes)")
    return row


def universe_table(ann: pd.DataFrame, flags: dict[str, set], universes: dict[str, set]) -> pd.DataFrame:
    sets = {"intersection": set(ann.loc[ann["partition"] == "amc_sc_intersection", "hgnc_id"]),
            "amc_only": set(ann.loc[ann["partition"] == "amc_only", "hgnc_id"]),
            "all_amc": set(ann.loc[ann["in_A"], "hgnc_id"]),
            "scoliosis_only": set(ann.loc[ann["partition"] == "scoliosis_only", "hgnc_id"]),
            "all_scoliosis": set(ann.loc[ann["in_S"], "hgnc_id"])}
    rows = []
    for fname, fset in flags.items():
        for uname, u in universes.items():
            for sname, s in sets.items():
                rows.append({"flag": fname, "universe": uname, "gene_set": sname, "n_set_total": len(s),
                             **E.set_vs_universe(s, fset, u)})
    return pd.DataFrame(rows)


def power_report(n1: int, n2: int, m: int) -> dict:
    out = {"n_intersection": n1, "n_amc_only": n2, "m_imprinted_amc": m, "alpha": ALPHA,
           "power_target": POWER_TARGET, "method": "two-sided Fisher exact test, conditional on the margins; "
           "Fisher non-central hypergeometric distribution"}
    if m == 0:
        out.update({"min_detectable_or_greater": None, "min_detectable_or_less": None,
                    "power_at_or": {str(o): 0.0 for o in POWER_GRID},
                    "note": "no imprinted gene among the AMC genes: the test cannot reject at any odds ratio"})
        return out
    g = E.min_detectable_or(n1, n2, m, ALPHA, POWER_TARGET, "greater")
    l = E.min_detectable_or(n1, n2, m, ALPHA, POWER_TARGET, "less")
    out["min_detectable_or_greater"] = g if math.isfinite(g) else None
    out["min_detectable_or_less"] = l if l > 0 else None
    out["power_at_or"] = {str(o): E.fisher_power(n1, n2, m, o, ALPHA) for o in POWER_GRID}
    lo_k = max(0, m - n2)
    out["rejection_region_k_intersection"] = [int(lo_k + i) for i, pv in enumerate(E.fisher_p_by_k(n1, n2, m))
                                              if pv < ALPHA]
    out["max_power_or_to_infinity"] = E.fisher_power(n1, n2, m, 1e6, ALPHA)
    out["note"] = ("null = power target not attainable at any odds ratio up to 1e6" if not math.isfinite(g) or l == 0
                   else "")
    return out


def _manifest_info() -> dict:
    man = json.loads((RAW / "MANIFEST.json").read_text())
    extra = RAW / "MANIFEST_m13_entries.json"
    if extra.exists():
        man = {**json.loads(extra.read_text()), **man}
    names = ([str(E.GENEIMPRINT_FILE.relative_to(E.EXTERNAL)), str(E.LEVY_FILE.relative_to(E.EXTERNAL))]
             + [str(E.epifactors_path(k).relative_to(E.EXTERNAL)) for k in E.EPIFACTORS_FILES])
    return {n: {k: man[n][k] for k in ("url", "sha256", "bytes", "retrieved_utc")} if n in man
            else {"sha256": __import__("hashlib").sha256((E.EXTERNAL / n).read_bytes()).hexdigest(),
                  "note": "not in MANIFEST.json of this checkout; see data/raw/MANIFEST_m13_entries.json"}
            for n in names}


# ------------------------------------------------------------------------------------ runner
def run() -> dict:
    np.random.seed(SEED)
    OUT.mkdir(parents=True, exist_ok=True)
    cov = pd.read_parquet(PROCESSED / "gene_covariates.parquet")
    cat = build_catalogues()
    hgnc = cat["hgnc"]
    ann = annotate(cov, cat)

    # intermediates
    cat["geneimprint_audit"].to_parquet(PROCESSED / "m13_geneimprint_hgnc.parquet", index=False)
    cat["geneimprint_audit_lenient"].to_parquet(PROCESSED / "m13_geneimprint_hgnc_lenient.parquet", index=False)
    cat["epifactors_entries"].to_parquet(PROCESSED / "m13_epifactors_hgnc.parquet", index=False)
    cat["episignature"].to_parquet(PROCESSED / "m13_episignature_catalogue.parquet", index=False)
    ann.to_parquet(PROCESSED / "m13_gene_annotations.parquet", index=False)

    gi_a = cat["geneimprint_audit"]
    unm = gi_a[gi_a["hgnc_id"].isna()][["gene", "aliases", "location", "status", "expressed_allele",
                                         "mapping_note"]]
    unm.to_csv(OUT / "geneimprint_unmapped.csv", index=False)
    mapping = {"geneimprint_rows": int(len(gi_a)),
               "geneimprint_rows_by_status": gi_a["status"].value_counts().sort_index().to_dict(),
               "geneimprint_unmapped_by_status": unm["status"].value_counts().sort_index().to_dict(),
               "geneimprint_mapped_by_rule": gi_a["mapping_rule"].value_counts().sort_index().to_dict(),
               "geneimprint_imprinted_rows": int((gi_a["status"] == "Imprinted").sum()),
               "geneimprint_imprinted_rows_unmapped": int(((gi_a["status"] == "Imprinted") & gi_a["hgnc_id"].isna()).sum()),
               "geneimprint_predicted_rows_unmapped": int(((gi_a["status"] == "Predicted") & gi_a["hgnc_id"].isna()).sum()),
               "geneimprint_imprinted_hgnc_genes": int(cat["geneimprint_gene"]["imprinted"].sum()),
               "geneimprint_predicted_hgnc_genes": int(cat["geneimprint_gene"]["imprint_predicted"].sum()),
               "geneimprint_imprinted_hgnc_genes_lenient_D1": int(cat["geneimprint_gene_lenient"]["imprinted"].sum()),
               "epifactors_id_discordant_rows": int(cat["epifactors_entries"]["id_discordant"].sum()),
               "epifactors_rows_by_table": cat["epifactors_entries"]["epifactors_table"].value_counts().sort_index().to_dict(),
               "epifactors_unmapped_by_table": cat["epifactors_entries"].loc[
                   cat["epifactors_entries"]["hgnc_id"].isna(), "epifactors_table"].value_counts().sort_index().to_dict(),
               "epifactors_mapped_by_rule": cat["epifactors_entries"]["mapping_rule"].value_counts().sort_index().to_dict(),
               "epifactors_main_hgnc_genes": int(cat["epifactors_gene"]["chromatin_regulator"].sum()),
               "episignature_table": cat["levy_info"],
               "episignature_tokens_by_rule": cat["episignature"]["mapping_rule"].value_counts().sort_index().to_dict(),
               "episignature_hgnc_genes": int(cat["episignature"]["hgnc_id"].nunique())}

    # M0 design (complete cases among AMC genes), unchanged
    design = M0.design(cov[cov["in_A"]])

    # ---- imprinting contrasts
    pc = ann["locus_group"] == "protein-coding gene"
    imp_rows = [contrast_row(ann, design, "imprinted", "primary definition: Geneimprint 'Imprinted'", "primary"),
                contrast_row(ann, design, "imprinted_or_predicted", "sensitivity: 'Imprinted' or 'Predicted'",
                             "secondary"),
                contrast_row(ann, design, "imprint_predicted", "'Predicted' only", "secondary"),
                contrast_row(ann, design, "imprinted", "sensitivity: 'Imprinted', protein-coding genes only",
                             "secondary", restrict=pc),
                contrast_row(ann, design, "imprinted_lenient",
                             "post hoc (deviation D1): 'Imprinted' with lenient symbol mapping", "post hoc")]
    imp = pd.DataFrame(imp_rows)
    imp.to_csv(OUT / "imprinting_contrast.csv", index=False)

    chrom_rows = [contrast_row(ann, design, "chromatin_regulator", "S1a: EpiFactors v2.1 main table", "secondary"),
                  contrast_row(ann, design, "chromatin_regulator_no_rna_mod",
                               "S1b: main table without RNA-modification-only entries", "secondary"),
                  contrast_row(ann, design, "chromatin_regulator_incl_histone_lncrna",
                               "S1c: main + histones + lncRNAs", "secondary")]
    chrom = pd.DataFrame(chrom_rows)
    chrom.to_csv(OUT / "chromatin_regulator_contrast.csv", index=False)

    epi_row = pd.DataFrame([contrast_row(ann, design, "episignature_levy2022",
                                         "exploratory: gene with an episignature in Levy et al. 2022 Table 1",
                                         "exploratory")])

    # ---- second reference: M0 disease-gene universe, and HGNC protein-coding as context
    hg_full = pd.read_csv(H.HGNC_FILE, sep="\t", dtype=str, low_memory=False)
    hg_full = hg_full[hg_full["status"] == "Approved"]
    pc_univ = set(hg_full.loc[hg_full["locus_group"] == "protein-coding gene", "hgnc_id"])
    disease = set(hg_full.loc[(hg_full["locus_group"] == "protein-coding gene") & hg_full["gencc"].notna(),
                              "hgnc_id"])
    universes = {"M0 disease-gene universe (protein-coding with a GenCC record)": disease,
                 "HGNC approved protein-coding genes (context)": pc_univ}
    gig, efg = cat["geneimprint_gene"], cat["epifactors_gene"]
    gil = cat["geneimprint_gene_lenient"]
    flag_sets = {"imprinted": set(gig.loc[gig["imprinted"], "hgnc_id"]),
                 "imprinted_lenient": set(gil.loc[gil["imprinted"], "hgnc_id"]),
                 "imprinted_or_predicted": set(gig.loc[gig["imprinted"] | gig["imprint_predicted"], "hgnc_id"]),
                 "chromatin_regulator": set(efg.loc[efg["chromatin_regulator"], "hgnc_id"]),
                 "chromatin_regulator_no_rna_mod": set(efg.loc[efg["chromatin_regulator_no_rna_mod"], "hgnc_id"]),
                 "episignature_levy2022": set(cat["episignature"]["hgnc_id"].dropna())}
    uni = universe_table(ann, flag_sets, universes)
    uni[uni["flag"].str.startswith("imprinted")].to_csv(OUT / "imprinting_vs_universe.csv", index=False)
    uni[uni["flag"].str.startswith("chromatin")].to_csv(OUT / "chromatin_regulator_vs_universe.csv", index=False)
    uni[uni["flag"].str.startswith("episignature")].to_csv(OUT / "episignature_vs_universe.csv", index=False)

    # ---- post hoc exploratory (deviation D3): scoliosis-only versus all AMC genes inside the catalogue,
    # with the M0 covariates (z-scored on the complete cases of all 1,116 list genes)
    d_all = M0.design(cov)
    y_all = (d_all["partition"] == "scoliosis_only").to_numpy(float)
    prow = []
    for f in ("imprinted", "imprinted_or_predicted", "chromatin_regulator", "chromatin_regulator_no_rna_mod",
              "episignature_levy2022"):
        x = d_all["hgnc_id"].map(dict(zip(ann["hgnc_id"], ann[f]))).to_numpy(float)
        c = M0.contrast_one(d_all, y_all, x)
        prow.append({"analysis": "post hoc exploratory (D3): scoliosis-only vs all AMC genes, complete cases",
                     "flag": f, "n_genes": c["n_genes"], "n_scoliosis_only": int(y_all.sum()),
                     "n_amc": int((1 - y_all).sum()), "n_flag": c["n_in_category"],
                     "n_flag_scoliosis_only": c["n_cat_intersection"], "n_flag_amc": c["n_cat_amc_only"],
                     **{k: float(c[k]) for k in ("or_naive", "or_naive_ci_low", "or_naive_ci_high", "p_naive",
                                                 "or_adj", "or_adj_ci_low", "or_adj_ci_high", "p_adj")}})
    posthoc = pd.DataFrame(prow)
    posthoc.to_csv(OUT / "posthoc_scoliosis_only_vs_amc.csv", index=False)

    # ---- gene tables
    cols = ["hgnc_id", "approved_symbol", "partition", "locus_group", "location"]
    ann.loc[ann["imprinted_or_predicted"] | ann["imprinted_lenient"],
            cols + ["imprinted", "imprint_predicted", "imprinted_lenient", "geneimprint_statuses",
                    "geneimprint_statuses_lenient", "geneimprint_alleles"]] \
        .sort_values(["partition", "approved_symbol"]).to_csv(OUT / "imprinted_list_genes.csv", index=False)
    ann.loc[ann["chromatin_regulator_incl_histone_lncrna"],
            cols + ["chromatin_regulator", "chromatin_regulator_no_rna_mod", "epifactors_function"]] \
        .sort_values(["partition", "approved_symbol"]).to_csv(OUT / "chromatin_regulator_list_genes.csv", index=False)
    epi = cat["episignature"].dropna(subset=["hgnc_id"])
    epi_list = (ann[cols].merge(epi[["hgnc_id", "syndrome", "signature", "gene_or_region", "omim", "n_samples",
                                     "in_episign_v2"]], on="hgnc_id", how="inner")
                .sort_values(["partition", "approved_symbol", "signature"]))
    epi_list.insert(len(cols), "imprinted", epi_list["hgnc_id"].map(dict(zip(ann["hgnc_id"], ann["imprinted"]))))
    epi_list.insert(len(cols) + 1, "chromatin_regulator",
                    epi_list["hgnc_id"].map(dict(zip(ann["hgnc_id"], ann["chromatin_regulator"]))))
    epi_list["source"] = E.LEVY_CITATION
    epi_list.to_csv(OUT / "episignature_list_genes.csv", index=False)
    epi_row.to_csv(OUT / "episignature_contrast.csv", index=False)

    # ---- per-set content summary (all layers, all partitions)
    flags = ["imprinted", "imprint_predicted", "imprinted_or_predicted", "imprinted_lenient", "chromatin_regulator",
             "chromatin_regulator_no_rna_mod", "chromatin_regulator_incl_histone_lncrna", "episignature_levy2022"]
    groups = {"intersection": ann["partition"] == "amc_sc_intersection", "amc_only": ann["partition"] == "amc_only",
              "scoliosis_only": ann["partition"] == "scoliosis_only", "all_amc": ann["in_A"],
              "all_scoliosis": ann["in_S"], "all_list_genes": pd.Series(True, index=ann.index)}
    srows = []
    for gname, mask in groups.items():
        for f in flags:
            k, n = int(ann.loc[mask, f].sum()), int(mask.sum())
            srows.append({"gene_set": gname, "flag": f, "n_genes": n, "n_flag": k, "fraction": k / n,
                          "symbols": "|".join(sorted(ann.loc[mask & ann[f], "approved_symbol"]))
                          if f != "chromatin_regulator_incl_histone_lncrna" and k <= 60 else ""})
    summ = pd.DataFrame(srows)
    summ.to_csv(OUT / "set_content_summary.csv", index=False)

    # ---- named non-coding entries at imprinted loci (looked up in HGNC, joined by ID)
    sym2id = dict(zip(hgnc["symbol"], hgnc["hgnc_id"]))
    gi_idx = gig.set_index("hgnc_id")
    gil_idx = gil.set_index("hgnc_id")
    by_id = ann.set_index("hgnc_id")
    hg_idx = hgnc.set_index("hgnc_id")
    nrows = []
    for s in NAMED_NONCODING:
        hid = sym2id.get(s)
        in_list = hid in by_id.index
        nrows.append({"symbol_named_in_task": s, "hgnc_id": hid,
                      "hgnc_locus_group": hg_idx.loc[hid, "locus_group"] if hid else None,
                      "hgnc_locus_type": hg_idx.loc[hid, "locus_type"] if hid else None,
                      "hgnc_location": hg_idx.loc[hid, "location"] if hid else None,
                      "in_catalogue": bool(in_list),
                      "partition": by_id.loc[hid, "partition"] if in_list else None,
                      "in_geneimprint": bool(hid in gi_idx.index),
                      "geneimprint_statuses": gi_idx.loc[hid, "geneimprint_statuses"] if hid in gi_idx.index else None,
                      "geneimprint_alleles": gi_idx.loc[hid, "geneimprint_alleles"] if hid in gi_idx.index else None,
                      "geneimprint_statuses_lenient_D1": gil_idx.loc[hid, "geneimprint_statuses"]
                      if hid in gil_idx.index else None,
                      "imprinted_lenient_D1": bool(hid in gil_idx.index and gil_idx.loc[hid, "imprinted"])})
    named = pd.DataFrame(nrows)
    named.to_csv(OUT / "scoliosis_only_noncoding_imprinted_loci.csv", index=False)

    # ---- primary test
    p = imp.iloc[0]
    n1, n2, m = int(p["n_intersection"]), int(p["n_amc_only"]), int(p["n_flag"])
    m_min = E.min_m_for_support(n1, n2, ALPHA)
    assert m_min == MIN_IMPRINTED_AMC, "design threshold no longer matches the margins"
    power = power_report(n1, n2, m)
    _dump(OUT / "power_min_detectable_or.json", power)
    # margin-only table (deviation D4): what a list with m imprinted AMC genes could detect; no outcome data used
    pm = []
    for mm in POWER_M_GRID:
        g = E.min_detectable_or(n1, n2, mm, ALPHA, POWER_TARGET, "greater")
        l = E.min_detectable_or(n1, n2, mm, ALPHA, POWER_TARGET, "less")
        lo_k = max(0, mm - n2)
        rej = [lo_k + i for i, pv in enumerate(E.fisher_p_by_k(n1, n2, mm)) if pv < ALPHA]
        pm.append({"m_imprinted_amc": mm, "n_intersection": n1, "n_amc_only": n2,
                   "min_k_intersection_for_p_lt_0.05_or_gt_1": min([k for k in rej if k > mm * n1 / (n1 + n2)],
                                                                    default=np.nan),
                   "min_detectable_or_greater": g if math.isfinite(g) else np.nan,
                   "min_detectable_or_less": l if l > 0 else np.nan,
                   **{f"power_at_or_{o:g}": E.fisher_power(n1, n2, mm, o, ALPHA) for o in POWER_GRID}})
    pd.DataFrame(pm).to_csv(OUT / "power_by_m.csv", index=False)
    assessable = m >= MIN_IMPRINTED_AMC
    if assessable:
        outcome = "supported" if (p["p_fisher_two_sided"] < ALPHA and p["odds_ratio_fisher"] > 1) else "not supported"
        reason = ""
    else:
        outcome = "not assessable"
        reason = (f"{m} imprinted gene(s) among the 441 AMC genes; the design requires at least "
                  f"{MIN_IMPRINTED_AMC} (below that, no allocation in the pre-stated direction reaches p < 0.05).")
    caveats = [
        "No patient methylation data: enrichment only, no mechanism.",
        "Unadjusted Fisher test as fixed by the roadmap; the covariate-adjusted Firth estimate is in "
        "adjusted_companion (complete cases; imprinted non-coding genes have no CDS length or LOEUF).",
        "Geneimprint has no versioned release; statuses are curator calls. Entries that could not be mapped to "
        f"HGNC: {mapping['geneimprint_imprinted_rows_unmapped']} of {mapping['geneimprint_imprinted_rows']} "
        "'Imprinted' rows.",
        "Low power: see minimum_detectable_odds_ratio.",
    ]
    if assessable and p["p_fisher_two_sided"] < ALPHA and p["odds_ratio_fisher"] < 1:
        caveats.append("Two-sided p < 0.05 with odds ratio < 1: opposite to the pre-stated direction.")
    if not np.isfinite(p["or_fisher_ci_high"]) or not np.isfinite(p["odds_ratio_fisher"]):
        caveats.append("null in effect / ci95 stands for an unbounded (infinite) or undefined value.")
    primary = {
        "step": "M13", "question": QUESTION, "primary_test": PRIMARY_STATEMENT,
        "design_logged_utc": DESIGN_LOGGED_UTC, "direction": "odds ratio > 1 (intersection richer); test two-sided",
        "n_total": int(p["n_genes"]), "n_by_group": {"intersection": n1, "amc_only": n2},
        "n_imprinted_by_group": {"intersection": int(p["n_flag_intersection"]), "amc_only": int(p["n_flag_amc_only"])},
        "effect_name": "conditional maximum-likelihood odds ratio (imprinted: intersection vs AMC-only)",
        "effect": p["odds_ratio_fisher"] if assessable else None,
        "ci95": [p["or_fisher_ci_low"], p["or_fisher_ci_high"]] if assessable else [None, None],
        "p_value": p["p_fisher_two_sided"] if assessable else None,
        "outcome": outcome, "reason_if_not_assessable": reason, "covariate_adjusted": False,
        "descriptive_if_not_assessable": None if assessable else {
            "odds_ratio": p["odds_ratio_fisher"], "ci95": [p["or_fisher_ci_low"], p["or_fisher_ci_high"]],
            "p_fisher_two_sided_descriptive": p["p_fisher_two_sided"],
            "note": "descriptive only; not a test result under the pre-registered rule"},
        "adjusted_companion": {"model": "Firth logistic regression as in M0 (covariates: log10 CDS length, "
                                        "log10(1+publications), GTEx tau, LOEUF gnomAD v2.1.1)",
                               "status": p["firth_status"], "n_complete_cases": int(p["n_complete_cases"]),
                               "n_imprinted_complete_cases": int(p["n_flag_complete_cases"]),
                               "or_naive": p["or_naive"], "or_naive_ci95": [p["or_naive_ci_low"], p["or_naive_ci_high"]],
                               "p_naive": p["p_naive"], "or_adjusted": p["or_adj"],
                               "or_adjusted_ci95": [p["or_adj_ci_low"], p["or_adj_ci_high"]], "p_adjusted": p["p_adj"],
                               "label": "secondary, uncorrected"},
        "minimum_imprinted_required": MIN_IMPRINTED_AMC,
        "minimum_detectable_odds_ratio": power,
        "caveats": caveats,
    }
    _dump(OUT / "m13_primary_test.json", primary)

    summary = {"step": "M13", "seed": SEED, "design_logged_utc": DESIGN_LOGGED_UTC,
               "sources": {"geneimprint": {"url": E.GENEIMPRINT_URL, "release": "none (unversioned web table)"},
                           "epifactors": {"url": E.EPIFACTORS_BASE, "release": E.EPIFACTORS_VERSION},
                           "episignature": {"citation": E.LEVY_CITATION, "url": E.LEVY_URL},
                           "files": _manifest_info()},
               "mapping": mapping,
               "n_disease_universe": len(disease), "n_hgnc_protein_coding": len(pc_univ),
               "primary_outcome": outcome,
               "counts": {r["gene_set"] + "/" + r["flag"]: r["n_flag"] for r in srows}}
    _dump(OUT / "m13_summary.json", summary)
    return {"ann": ann, "catalogues": cat, "imprinting": imp, "chromatin": chrom, "episignature_contrast": epi_row,
            "universe": uni, "summary_table": summ, "named": named, "primary": _clean(primary),
            "power": power, "summary": _clean(summary), "posthoc": posthoc, "episignature_list": epi_list, "design": design}


if __name__ == "__main__":
    r = run()
    print(json.dumps(r["primary"], indent=2))
