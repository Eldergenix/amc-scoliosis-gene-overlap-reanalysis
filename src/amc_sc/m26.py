"""M26 runner: rare-variant burden for scoliosis phenotypes in AMC genes versus matched genes.

Run with ``python scripts/run_milestone.py m26``.  Works offline from the cache (data/raw/external/m26/ plus the gnomAD
v2.1.1 constraint file of M0); the sources are fetched with ``amc_sc.burden_sources.fetch_all()``.  Design and the single
primary test: CHANGELOG_m26.md, sections 0-1 (logged before any gene-level scoliosis statistic was downloaded).
"""
from __future__ import annotations

import json
import math

import numpy as np
import pandas as pd
from scipy import stats as st

from . import EXTERNAL, PROCESSED, RESULTS, SEED
from . import burden as B
from . import burden_sources as BS
from . import covariates as C
from . import m0 as M0
from . import stats as S

OUT = RESULTS / "m26"
GENE_BURDEN_FILE = PROCESSED / "m26_gene_burden.parquet"
ACCESS_LOG_FILE = PROCESSED / "m26_access_log.csv"
OT_FILE = EXTERNAL / "m26" / "opentargets_gene_burden_scoliosis.json"
DESIGN_DRAFT_UTC = "2026-11-30T17:51:02+00:00"
DESIGN_LOGGED_UTC = "2026-11-30T18:28:08+00:00"
PRIMARY_RECORD, PRIMARY_MASK = "M41_scoliosis", "pLoF"
PRIMARY_GRID = (10, 5)
MIN_UNIVERSE, MIN_AMC, MIN_CASES = 5000, 200, 1000
N_BOOT, N_PERM = 2000, 10000
STOUFFER = "pLoF+missense|LC (Stouffer)"
QUESTION = ("Do AMC genes carry more rare-variant burden signal for scoliosis phenotypes in biobank exomes than genes "
            "matched on coding length and constraint?")
PRIMARY_STATEMENT = (
    "Among genes tested by Genebass (UK Biobank exomes) for ICD-10 M41 scoliosis (first-occurrence field 131906; 2,323 "
    "cases) with the pLoF mask, the 441 AMC genes have higher signed burden z-scores (carriers have more scoliosis) "
    "than genes of no Latypova list in the same cell of 10 deciles of CDS length x 5 nested quintiles of LOEUF (gnomAD "
    "v2.1.1). Van Elteren stratified Wilcoxon test, one-sided (AMC higher); effect = stratified probability of "
    "superiority (0.5 = no difference); 'supported' if one-sided p < 0.05 and effect > 0.5.")
CAVEAT_CALIBRATION = (
    "POST HOC calibration: the identical test on 40 other first-occurrence ICD-10 records of similar size (1,995 to "
    "2,692 cases) gives theta above 0.5 in {n_above} of 40 (mean {mean:.3f}, SD {sd:.3f}; {n_sig} with one-sided "
    "p < 0.05), so the nominal p-value is not calibrated: AMC genes have a positive pLoF burden estimate more often "
    "than matched genes for unrelated diagnoses too. Scoliosis (theta {theta:.3f}) is the largest of the 41 records "
    "(empirical one-sided p {p_emp:.3f}, the smallest value 40 controls allow; against the control mean p {p_shift:.3f}). "
    "The excess is in the sign of the estimates, not in the tail: the unsigned burden p is not smaller in AMC genes, "
    "the share of genes with one-sided p < 0.05 is not higher, and no gene is individually significant.")
CAVEATS = [
    "One biobank (UK Biobank, Genebass; 2,323 M41 cases among 394,841 exomes): ICD-10 M41 in adult hospital and "
    "primary-care records is mostly adult degenerative or unspecified scoliosis, not the congenital or syndromic "
    "scoliosis of AMC patients; the test addresses population-level scoliosis diagnoses only.",
    "Carriers of severe AMC alleles are depleted in a volunteer adult cohort; recessive genes contribute almost nothing "
    "to a heterozygous-carrier burden test, so a null does not bear on the Mendelian gene-disease relations.",
    "With about 2,300 cases most genes have few or no case carriers; the per-gene statistic is noisy and partly "
    "discrete, which is why the comparison is made within cells of CDS length and LOEUF.",
    "The roadmap's second mask (pLoF + deleterious missense) is not served by Genebass; missense|LC and a Stouffer "
    "composite stand in for it (secondary).",
    "The AstraZeneca portal (p <= 0.1 subset), FinnGen (p < 0.001 subset, imputed array data) and Open Targets "
    "(significant associations only) could not be used for a competitive test; they are look-ups only.",
    "The matching covers CDS length and LOEUF only (as fixed by the roadmap); other gene properties are not balanced.",
    "AMC-only genes are 'not annotated with scoliosis in the Latypova catalogue', which is not 'no scoliosis'.",
]


def _clean(o):
    if isinstance(o, dict):
        return {str(k): _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, (np.bool_, bool)):
        return bool(o)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (float, np.floating)):
        f = float(o)
        return None if math.isnan(f) or math.isinf(f) else f
    return o


def _dump(path, obj):
    path.write_text(json.dumps(_clean(obj), indent=2, sort_keys=True) + "\n")


def _csv(df: pd.DataFrame, path):
    df.to_csv(path, index=False, float_format="%.10g")


# ----------------------------------------------------------------------------------------------- tables
def build_gene_burden() -> pd.DataFrame:
    """Long table of every gene returned by Genebass for the fixed (record, mask) pairs, with the signed burden z."""
    parts = []
    for record, mask in BS.PAIRS:
        df = BS.load_gene_results(record, mask)
        df.insert(0, "mask", mask)
        df.insert(0, "record", record)
        df["z_signed"] = B.signed_z(df["Pvalue_Burden"], df["BETA_Burden"])
        parts.append(df)
    out = pd.concat(parts, ignore_index=True)
    out["chrom"] = out["chrom"].astype(str)
    return out.sort_values(["record", "mask", "ensembl_gene_id"]).reset_index(drop=True)


def wide_statistics(long: pd.DataFrame, record: str) -> pd.DataFrame:
    """One row per gene for one record: signed z, burden p and SKAT-O p per mask, plus the Stouffer composite."""
    sub = long[long["record"] == record]
    out = None
    for mask, d in sub.groupby("mask", sort=True):
        tag = BS._safe(mask)
        d = d[["ensembl_gene_id", "z_signed", "Pvalue_Burden", "Pvalue", "BETA_Burden"]].rename(columns={
            "z_signed": f"z_{tag}", "Pvalue_Burden": f"p_burden_{tag}", "Pvalue": f"p_skato_{tag}",
            "BETA_Burden": f"beta_{tag}"})
        out = d if out is None else out.merge(d, on="ensembl_gene_id", how="outer")
    if {"z_pLoF", "z_missense_LC"} <= set(out.columns):
        out["z_stouffer"] = (out["z_pLoF"] + out["z_missense_LC"]) / math.sqrt(2.0)
    return out.sort_values("ensembl_gene_id").reset_index(drop=True)


def gene_frame(long: pd.DataFrame, record: str, harm: pd.DataFrame, g2: pd.DataFrame, qc: pd.DataFrame) -> pd.DataFrame:
    """Universe frame of one record: Genebass genes joined by Ensembl ID to gnomAD v2.1.1 constraint, the Genebass pLoF
    QC table and the Latypova partition.  No row is dropped here."""
    w = wide_statistics(long, record)
    sym = long[long["record"] == record].drop_duplicates("ensembl_gene_id")[["ensembl_gene_id", "gene_symbol"]]
    f = w.merge(sym, on="ensembl_gene_id", how="left") \
         .merge(g2[["ensembl_gene_id", "cds_length", "LOEUF"]], on="ensembl_gene_id", how="left") \
         .merge(qc, on="ensembl_gene_id", how="left") \
         .merge(harm[["ensembl_gene_id", "hgnc_id", "approved_symbol", "in_A", "in_S", "partition"]],
                on="ensembl_gene_id", how="left")
    assert f["ensembl_gene_id"].is_unique
    f["in_A"] = f["in_A"].eq(True)
    f["in_S"] = f["in_S"].eq(True)
    f["partition"] = f["partition"].fillna("none")
    f["log10_cds"] = np.log10(f["cds_length"].astype(float))
    f["log10_caf"] = np.log10(f["CAF"].where(f["CAF"] > 0))
    f["qc_pass"] = f["keep_gene_coverage"].eq(True) & f["keep_gene_n_var"].eq(True) & f["keep_gene_burden"].eq(True)
    return f.sort_values("ensembl_gene_id").reset_index(drop=True)


GROUPS = {
    "AMC": lambda f: f["in_A"],
    "intersection": lambda f: f["partition"] == "amc_sc_intersection",
    "AMC-only": lambda f: f["partition"] == "amc_only",
    "scoliosis-only": lambda f: f["partition"] == "scoliosis_only",
    "scoliosis list (in_S)": lambda f: f["in_S"],
}


def analysis_set(f: pd.DataFrame, stat: str, group: str, keep_scoliosis_only: bool = False, qc_filter: bool = False,
                 need: tuple[str, ...] = ("log10_cds", "LOEUF")) -> pd.DataFrame:
    """List genes of ``group`` plus comparison genes (in no Latypova list), with the statistic and matching covariates."""
    g = GROUPS[group](f)
    comp = f["partition"] == "none"
    if keep_scoliosis_only:
        comp = comp | ((f["partition"] == "scoliosis_only") & ~g)
    d = f[(g | comp)].copy()
    d["g"] = g[d.index].astype(int)
    d = d.dropna(subset=[stat, *need])
    if qc_filter:
        d = d[d["qc_pass"]]
    return d.reset_index(drop=True)


def matched_test(f: pd.DataFrame, stat: str, group: str = "AMC", grid: tuple[int, ...] = PRIMARY_GRID,
                 cols: tuple[str, ...] = ("log10_cds", "LOEUF"), perm: bool = False, transform=None, **kw) -> dict:
    d = analysis_set(f, stat, group, need=cols, **kw)
    x = d[stat].to_numpy(float)
    if transform is not None:
        x = transform(x)
    g = d["g"].to_numpy(int)
    if g.sum() == 0 or g.sum() == len(g):
        return {"n_list": int(g.sum()), "n_comparison": int(len(g) - g.sum()), "theta": np.nan}
    cell = B.nested_cells(d, list(cols), list(grid), "ensembl_gene_id")
    res = B.van_elteren(x, g, cell)
    lo, hi = B.bootstrap_theta_ci(x, g, cell, N_BOOT, SEED)
    res.update(ci_low=lo, ci_high=hi, detectable_theta_80=B.detectable_theta(res) if res["var_T"] == res["var_T"]
               else np.nan)
    if perm:
        res.update(B.permutation_p(x, g, cell, N_PERM, SEED))
    return res


def _neglog(p):
    return -np.log10(np.clip(p, B.P_MIN, 1.0))


def run_matched_tests(frames: dict) -> pd.DataFrame:
    fp = frames[PRIMARY_RECORD]
    spec = [  # analysis, role, record, statistic label, column, transform, kwargs
        ("primary", "PRIMARY", PRIMARY_RECORD, "signed burden z, pLoF", "z_pLoF", None, {"perm": True}),
        ("mask_missense_LC", "secondary", PRIMARY_RECORD, "signed burden z, missense|LC", "z_missense_LC", None, {}),
        ("mask_stouffer", "secondary", PRIMARY_RECORD, f"signed burden z, {STOUFFER}", "z_stouffer", None, {}),
        ("mask_synonymous_negative_control", "secondary (negative control)", PRIMARY_RECORD,
         "signed burden z, synonymous", "z_synonymous", None, {}),
        ("stat_unsigned_burden_p", "secondary", PRIMARY_RECORD, "-log10 burden p, pLoF", "p_burden_pLoF", _neglog, {}),
        ("stat_skato_p", "secondary", PRIMARY_RECORD, "-log10 SKAT-O p, pLoF", "p_skato_pLoF", _neglog, {}),
        ("record_M40", "secondary (451 cases)", "M40_kyphosis_lordosis", "signed burden z, pLoF", "z_pLoF", None, {}),
        ("record_Q76", "secondary (582 cases)", "Q76_congenital_spine", "signed burden z, pLoF", "z_pLoF", None, {}),
        ("record_selfreport", "secondary (260 cases)", "selfreport_scoliosis", "signed burden z, pLoF", "z_pLoF", None,
         {}),
        ("grid_5x5", "sensitivity", PRIMARY_RECORD, "signed burden z, pLoF", "z_pLoF", None, {"grid": (5, 5)}),
        ("grid_10x10", "sensitivity", PRIMARY_RECORD, "signed burden z, pLoF", "z_pLoF", None, {"grid": (10, 10)}),
        ("grid_20x5", "sensitivity", PRIMARY_RECORD, "signed burden z, pLoF", "z_pLoF", None, {"grid": (20, 5)}),
        ("grid_10x5x3_with_CAF", "sensitivity", PRIMARY_RECORD, "signed burden z, pLoF", "z_pLoF", None,
         {"grid": (10, 5, 3), "cols": ("log10_cds", "LOEUF", "log10_caf")}),
        ("qc_flag_filter", "sensitivity", PRIMARY_RECORD, "signed burden z, pLoF", "z_pLoF", None, {"qc_filter": True}),
        ("scoliosis_only_kept_in_comparison", "sensitivity", PRIMARY_RECORD, "signed burden z, pLoF", "z_pLoF", None,
         {"keep_scoliosis_only": True}),
        ("group_intersection", "secondary (context)", PRIMARY_RECORD, "signed burden z, pLoF", "z_pLoF", None,
         {"group": "intersection"}),
        ("group_amc_only", "secondary (context)", PRIMARY_RECORD, "signed burden z, pLoF", "z_pLoF", None,
         {"group": "AMC-only"}),
        ("group_scoliosis_only", "secondary (context)", PRIMARY_RECORD, "signed burden z, pLoF", "z_pLoF", None,
         {"group": "scoliosis-only"}),
        ("group_scoliosis_list", "secondary (context)", PRIMARY_RECORD, "signed burden z, pLoF", "z_pLoF", None,
         {"group": "scoliosis list (in_S)"}),
    ]
    rows = []
    for name, role, record, label, col, tf, kw in spec:
        kw = dict(kw)
        res = matched_test(frames[record], col, transform=tf, **kw)
        grid = kw.get("grid", PRIMARY_GRID)
        rows.append({"analysis": name, "role": role, "record": record, "statistic": label,
                     "list_group": kw.get("group", "AMC"),
                     "comparison": "genes in no Latypova list" + (" + scoliosis-only genes"
                                                                  if kw.get("keep_scoliosis_only") else ""),
                     "grid": "x".join(str(b) for b in grid),
                     "matching": " | ".join(kw.get("cols", ("log10_cds", "LOEUF"))),
                     "qc_flag_filter": bool(kw.get("qc_filter", False)), **res})
    cols = ["analysis", "role", "record", "statistic", "list_group", "comparison", "grid", "matching", "qc_flag_filter",
            "n_list", "n_comparison", "cells_used", "cells_dropped", "theta", "ci_low", "ci_high", "z", "p_one_sided",
            "n_perm", "n_perm_ge", "p_perm_one_sided", "detectable_theta_80", "T", "E_T", "var_T", "sum_weights"]
    out = pd.DataFrame(rows)
    for c in cols:
        if c not in out.columns:
            out[c] = np.nan
    assert fp is frames[PRIMARY_RECORD]
    return out[cols]


def run_regression(f: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for col, label in (("z_pLoF", "signed burden z, pLoF"), ("z_missense_LC", "signed burden z, missense|LC")):
        d = analysis_set(f, col, "AMC")
        zc = (d["log10_cds"] - d["log10_cds"].mean()) / d["log10_cds"].std(ddof=0)
        zl = (d["LOEUF"] - d["LOEUF"].mean()) / d["LOEUF"].std(ddof=0)
        X = np.column_stack([np.ones(len(d)), d["g"].to_numpy(float), zc, zl])
        r = B.ols_hc3(d[col].to_numpy(float), X, 1)
        X0 = np.column_stack([np.ones(len(d)), d["g"].to_numpy(float)])
        r0 = B.ols_hc3(d[col].to_numpy(float), X0, 1)
        rows.append({"analysis": "regression", "role": "secondary", "record": PRIMARY_RECORD, "statistic": label,
                     "term": "AMC membership", "model": "adjusted: log10 CDS length + LOEUF (z-scored)", **r})
        rows.append({"analysis": "regression", "role": "secondary", "record": PRIMARY_RECORD, "statistic": label,
                     "term": "AMC membership", "model": "unadjusted", **r0})
    return pd.DataFrame(rows)


def run_tail(f: pd.DataFrame) -> pd.DataFrame:
    rows = []
    d = analysis_set(f, "z_pLoF", "AMC")
    cell = B.nested_cells(d, ["log10_cds", "LOEUF"], list(PRIMARY_GRID), "ensembl_gene_id")
    p1 = B.one_sided_p_from_z(d["z_pLoF"].to_numpy(float))
    for thr in (0.05, 0.01):
        r = B.mantel_haenszel((p1 < thr).astype(int), d["g"].to_numpy(int), cell)
        rows.append({"analysis": f"tail_one_sided_p_lt_{thr}", "role": "secondary", "record": PRIMARY_RECORD,
                     "statistic": "one-sided burden p (risk-increasing), pLoF", "threshold": thr, **r,
                     "share_list": r["k_list"] / r["n_list"], "share_comparison": r["k_comparison"] / r["n_comparison"]})
    return pd.DataFrame(rows)


def run_balance(f: pd.DataFrame) -> pd.DataFrame:
    d = analysis_set(f, "z_pLoF", "AMC")
    cell = B.nested_cells(d, ["log10_cds", "LOEUF"], list(PRIMARY_GRID), "ensembl_gene_id")
    rows = []
    for col in ("log10_cds", "LOEUF", "log10_caf"):
        dd = d.dropna(subset=[col])
        c = cell[d[col].notna().to_numpy()]
        r = B.weighted_smd(dd[col].to_numpy(float), dd["g"].to_numpy(int), c)
        rows.append({"covariate": col, "used_for_matching": col != "log10_caf", "n": len(dd),
                     "mean_list": dd.loc[dd["g"] == 1, col].mean(), "mean_comparison": dd.loc[dd["g"] == 0, col].mean(),
                     **r})
    return pd.DataFrame(rows)


def run_partition_contrast(f: pd.DataFrame, cov: pd.DataFrame) -> pd.DataFrame:
    """Intersection vs AMC-only within AMC genes: Firth logistic regression on the burden z (per SD), with and without
    the four M0 covariates (design matrix of amc_sc.m0.design)."""
    rows = []
    for col, label in (("z_pLoF", "signed burden z, pLoF"), ("z_missense_LC", "signed burden z, missense|LC"),
                       ("z_stouffer", f"signed burden z, {STOUFFER}")):
        a = cov[cov["in_A"]].merge(f[["ensembl_gene_id", col]], on="ensembl_gene_id", how="left")
        n_amc, n_stat = len(a), int(a[col].notna().sum())
        d = M0.design(a.dropna(subset=[col]))
        y = d["in_S"].to_numpy(float)
        x = (d[col] - d[col].mean()) / d[col].std(ddof=0)
        for tag, X in (("adjusted (M0 covariates)", d[["const"] + M0.COVARS].assign(x=x)),
                       ("unadjusted", pd.DataFrame({"const": 1.0, "x": x}, index=d.index))):
            r = S.firth_logistic(X, y, test=["x"]).set_index("term").loc["x"]
            rows.append({"analysis": "intersection_vs_amc_only", "role": "secondary", "record": PRIMARY_RECORD,
                         "statistic": label, "model": tag, "n_amc_genes": n_amc, "n_with_statistic": n_stat,
                         "n": len(d), "n_intersection": int(y.sum()), "n_amc_only": int(len(y) - y.sum()),
                         "or_per_sd": float(np.exp(r["beta"])), "ci_low": float(np.exp(r["ci_low"])),
                         "ci_high": float(np.exp(r["ci_high"])), "p_two_sided_plrt": float(r["p_plrt"]),
                         "mean_z_intersection": float(d.loc[y == 1, col].mean()),
                         "mean_z_amc_only": float(d.loc[y == 0, col].mean())})
    return pd.DataFrame(rows)


POSTHOC_GRIDS = [(("log10_caf",), (20,)), (("log10_caf",), (50,)), (("log10_caf",), (100,)),
                 (("log10_caf", "LOEUF"), (25, 4)), (("log10_caf", "log10_cds", "LOEUF"), (20, 3, 3)),
                 (("log10_caf", "LOEUF", "log10_cds"), (40, 2, 2))]
RELATED_CHAPTERS = ("M", "Q", "G")


def run_posthoc_caf(f: pd.DataFrame) -> pd.DataFrame:
    """POST HOC (CHANGELOG_m26.md section 2a): the primary statistic under finer matching on the pLoF cumulative allele
    frequency, and the share of genes with a positive burden estimate (list vs matched genes) in the same cells."""
    rows = []
    for cols, grid in [(("log10_cds", "LOEUF"), PRIMARY_GRID), (("log10_cds", "LOEUF", "log10_caf"), (10, 5, 3))] \
            + POSTHOC_GRIDS:
        d = analysis_set(f, "z_pLoF", "AMC", need=cols)
        cell = B.nested_cells(d, list(cols), list(grid), "ensembl_gene_id")
        g = d["g"].to_numpy(int)
        res = B.van_elteren(d["z_pLoF"].to_numpy(float), g, cell)
        lo, hi = B.bootstrap_theta_ci(d["z_pLoF"].to_numpy(float), g, cell, N_BOOT, SEED)
        ok = d["log10_caf"].notna().to_numpy()
        smd = B.weighted_smd(d["log10_caf"].to_numpy(float)[ok], g[ok], cell[ok])
        mh = B.mantel_haenszel((d["beta_pLoF"] > 0).astype(int), g, cell)
        prereg = cols[0] == "log10_cds"
        rows.append({"label": "pre-registered (repeated for comparison)" if prereg else "POST HOC",
                     "matching": " | ".join(cols), "grid": "x".join(str(b) for b in grid),
                     "n_list": res["n_list"], "n_comparison": res["n_comparison"], "cells_used": res["cells_used"],
                     "cells_dropped": res["cells_dropped"], "theta": res["theta"], "ci_low": lo, "ci_high": hi,
                     "p_one_sided": res["p_one_sided"], "log10_caf_smd_raw": smd["smd_raw"],
                     "log10_caf_smd_matched": smd["smd_matched"],
                     "share_positive_estimate_list": mh["k_list"] / mh["n_list"],
                     "share_positive_estimate_comparison": mh["k_comparison"] / mh["n_comparison"],
                     "positive_estimate_or_mh": mh["or_mh"], "positive_estimate_or_ci_low": mh["ci_low"],
                     "positive_estimate_or_ci_high": mh["ci_high"]})
    return pd.DataFrame(rows)


def run_calibration(harm: pd.DataFrame, g2: pd.DataFrame, qc: pd.DataFrame, theta_primary: float,
                    se_null: float) -> tuple[pd.DataFrame, dict]:
    """POST HOC (CHANGELOG_m26.md section 2b): the identical primary test on 40 other first-occurrence ICD-10 records
    of similar size.  Returns the per-record table and the summary of the control distribution."""
    rows = []
    for _, r in BS.calibration_records().iterrows():
        df = BS.load_calibration(r["phenocode"])
        df.insert(0, "mask", BS.CALIBRATION_MASK)
        df.insert(0, "record", r["phenocode"])
        df["z_signed"] = B.signed_z(df["Pvalue_Burden"], df["BETA_Burden"])
        f = gene_frame(df, r["phenocode"], harm, g2, qc)
        res = matched_test(f, "z_pLoF")
        d = analysis_set(f, "z_pLoF", "AMC")
        rows.append({"label": "POST HOC", **r.to_dict(),
                     "related_chapter_M_Q_G": r["icd_chapter_letter"] in RELATED_CHAPTERS,
                     **{k: res[k] for k in ("n_list", "n_comparison", "cells_used", "cells_dropped", "theta", "ci_low",
                                            "ci_high", "z", "p_one_sided")},
                     "share_positive_estimate_list": float((d.loc[d["g"] == 1, "beta_pLoF"] > 0).mean()),
                     "share_positive_estimate_comparison": float((d.loc[d["g"] == 0, "beta_pLoF"] > 0).mean())})
    t = pd.DataFrame(rows).sort_values("analysis_id").reset_index(drop=True)

    def summ(sub: pd.DataFrame) -> dict:
        th = sub["theta"].to_numpy(float)
        ge = int((th >= theta_primary).sum())
        sd = float(th.std(ddof=1))
        return {"n_records": int(len(th)), "theta_mean": float(th.mean()), "theta_median": float(np.median(th)),
                "theta_sd": sd, "theta_min": float(th.min()), "theta_max": float(th.max()),
                "mean_ci95_low": float(th.mean() - 2.0227 * sd / math.sqrt(len(th))) if len(th) == 40 else None,
                "mean_ci95_high": float(th.mean() + 2.0227 * sd / math.sqrt(len(th))) if len(th) == 40 else None,
                "n_records_theta_above_0.5": int((th > 0.5).sum()),
                "n_records_one_sided_p_lt_0.05": int((sub["p_one_sided"] < 0.05).sum()),
                "n_records_theta_ge_primary": ge, "empirical_p_one_sided": (1 + ge) / (len(th) + 1),
                "primary_theta_minus_control_mean": float(theta_primary - th.mean()),
                "primary_theta_z_against_controls": float((theta_primary - th.mean()) / sd),
                "centre_shifted_z": float((theta_primary - th.mean()) / math.sqrt(se_null ** 2 + sd ** 2 / len(th))),
                "centre_shifted_p_one_sided": float(st.norm.sf(
                    (theta_primary - th.mean()) / math.sqrt(se_null ** 2 + sd ** 2 / len(th))))}
    info = {"label": "POST HOC", "theta_primary_M41": float(theta_primary), "null_se_theta_primary": float(se_null),
            "definitions": {"empirical_p_one_sided": "(1 + number of control records with theta >= theta(M41)) / "
                                                     "(number of control records + 1)",
                            "centre_shifted_p_one_sided": "normal test of theta(M41) against the MEAN theta of the "
                                                          "control records instead of 0.5; standard error = "
                                                          "sqrt(null SE of theta(M41)^2 + SD(control)^2 / n)"},
            "all_40_records": summ(t),
            "excluding_chapters_M_Q_G": summ(t[~t["related_chapter_M_Q_G"]]),
            "note": "control records overlap in participants and in genes, so their thetas are not independent; "
                    "the interval of the mean (t, 39 df) ignores this"}
    return t, info


def counts_table(frames: dict, harm: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for record, f in frames.items():
        for tag in ("pLoF", "missense_LC", "synonymous"):
            col = f"z_{tag}"
            if col not in f.columns:
                continue
            has = f[col].notna()
            cons = f["cds_length"].notna() & f["LOEUF"].notna()
            ok = has & cons
            rows.append({"record": record, "mask": tag, "genes_returned": int(f[f"p_skato_{tag}"].notna().sum()),
                         "with_burden_statistic": int(has.sum()),
                         "with_statistic_and_constraint": int(ok.sum()),
                         "lost_no_constraint": int((has & ~cons).sum()),
                         "amc_genes_in_list": int(harm["in_A"].sum()),
                         "amc_returned": int((f["in_A"] & f[f"p_skato_{tag}"].notna()).sum()),
                         "amc_in_analysis_set": int((ok & f["in_A"]).sum()),
                         "intersection_in_analysis_set": int((ok & (f["partition"] == "amc_sc_intersection")).sum()),
                         "amc_only_in_analysis_set": int((ok & (f["partition"] == "amc_only")).sum()),
                         "scoliosis_only_in_analysis_set": int((ok & (f["partition"] == "scoliosis_only")).sum()),
                         "comparison_in_analysis_set": int((ok & (f["partition"] == "none")).sum()),
                         "p_burden_clipped": int(((f[f"p_burden_{tag}"] <= 0) | (f[f"p_burden_{tag}"] >= 1)).sum())})
    return pd.DataFrame(rows)


def exploratory_genes(f: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """List genes with their M41 burden statistics, and the strongest genes (exploratory; many tests)."""
    keep = ["ensembl_gene_id", "hgnc_id", "approved_symbol", "gene_symbol", "partition", "in_A", "in_S", "cds_length",
            "LOEUF", "CAF", "qc_pass", "beta_pLoF", "p_burden_pLoF", "p_skato_pLoF", "z_pLoF", "beta_missense_LC",
            "p_burden_missense_LC", "p_skato_missense_LC", "z_missense_LC", "z_stouffer"]
    g = f[keep].copy()
    meta = {}
    for tag in ("pLoF", "missense_LC"):
        p = g[f"p_burden_{tag}"]
        tested = p.notna()
        amc = tested & g["in_A"]
        meta[tag] = {"genes_tested": int(tested.sum()), "amc_genes_tested": int(amc.sum()),
                     "bonferroni_all_genes": 0.05 / int(tested.sum()), "bonferroni_amc_genes": 0.05 / int(amc.sum()),
                     "n_all_genes_below_bonferroni": int((p[tested] < 0.05 / int(tested.sum())).sum()),
                     "n_amc_genes_below_bonferroni_amc": int((p[amc] < 0.05 / int(amc.sum())).sum()),
                     "min_p_all_genes": float(p[tested].min()), "min_p_amc_genes": float(p[amc].min())}
        g[f"bh_q_all_genes_{tag}"] = np.nan
        g.loc[tested, f"bh_q_all_genes_{tag}"] = S.bh_fdr(p[tested].to_numpy(float))
        g[f"bh_q_amc_genes_{tag}"] = np.nan
        g.loc[amc, f"bh_q_amc_genes_{tag}"] = S.bh_fdr(p[amc].to_numpy(float))
        meta[tag]["n_amc_genes_bh_q_lt_0.05"] = int((g.loc[amc, f"bh_q_amc_genes_{tag}"] < 0.05).sum())
        meta[tag]["n_all_genes_bh_q_lt_0.05"] = int((g.loc[tested, f"bh_q_all_genes_{tag}"] < 0.05).sum())
    lists = g[g["partition"] != "none"].sort_values(["p_burden_pLoF", "ensembl_gene_id"], na_position="last")
    top = []
    for tag in ("pLoF", "missense_LC"):
        for scope, sub in (("AMC genes", g[g["in_A"]]), ("all genes tested", g)):
            t = sub.dropna(subset=[f"p_burden_{tag}"]).sort_values([f"p_burden_{tag}", "ensembl_gene_id"]).head(15)
            for rank, (_, r) in enumerate(t.iterrows(), 1):
                top.append({"label": "EXPLORATORY", "mask": tag.replace("_", "|"), "scope": scope, "rank": rank,
                            "ensembl_gene_id": r["ensembl_gene_id"], "gene_symbol": r["gene_symbol"],
                            "hgnc_id": r["hgnc_id"], "partition": r["partition"], "beta_burden": r[f"beta_{tag}"],
                            "p_burden": r[f"p_burden_{tag}"], "p_skato": r[f"p_skato_{tag}"],
                            "bh_q_amc_genes": r[f"bh_q_amc_genes_{tag}"], "bh_q_all_genes": r[f"bh_q_all_genes_{tag}"],
                            "CAF_pLoF_mask": r["CAF"], "qc_pass_pLoF_mask": r["qc_pass"]})
    return lists.reset_index(drop=True), pd.DataFrame(top), meta


def external_lookups(harm: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    """Thresholded sources as look-ups (exploratory): FinnGen R12 LoF burden rows of M13_SCOLIOSIS (p < 0.001 subset;
    symbols mapped to HGNC IDs through approved symbols only) and Open Targets gene-burden evidence, if cached."""
    from . import hygiene as H
    rows, info = [], {}
    lof = BS.load_finngen_lof()
    info["finngen_rows_total"] = int(len(lof))
    info["finngen_max_p"] = float(lof["p_value"].max())
    sub = lof[lof["pheno"] == BS.FINNGEN_ENDPOINT].copy()
    hg = pd.read_csv(EXTERNAL / "hgnc" / "hgnc_complete_set.txt", sep="\t", low_memory=False,
                     usecols=["hgnc_id", "symbol", "status"])
    hg = hg[hg["status"] == "Approved"].drop_duplicates("symbol").set_index("symbol")["hgnc_id"]
    part = harm.set_index("hgnc_id")["partition"]
    for _, r in sub.sort_values(["p_value", "gene"]).iterrows():
        hid = hg.get(r["gene"])
        rows.append({"label": "EXPLORATORY look-up", "source": "FinnGen R12 /api/lof (p < 0.001 subset)",
                     "phenotype": r["pheno"], "gene_symbol_source": r["gene"], "hgnc_id": hid,
                     "ensembl_gene_id": None,
                     "partition": part.get(hid, "none") if hid is not None else "symbol not an approved HGNC symbol",
                     "beta": r["beta"], "p_value": r["p_value"], "detail": str(r["variants"])[:200]})
    info["finngen_rows_scoliosis"] = int(len(sub))
    info["opentargets_cached"] = OT_FILE.exists()
    if OT_FILE.exists():
        ot = json.loads(OT_FILE.read_text())
        info["opentargets_query"] = ot.get("query_description")
        epart = harm.dropna(subset=["ensembl_gene_id"]).set_index("ensembl_gene_id")
        for row in sorted(ot.get("rows", []), key=lambda z: (z["disease_id"], z["ensembl_gene_id"])):
            e = row["ensembl_gene_id"]
            rows.append({"label": "EXPLORATORY look-up", "source": "Open Targets Platform gene_burden datasource",
                         "phenotype": f'{row["disease_id"]} {row.get("disease_name", "")}'.strip(),
                         "gene_symbol_source": row.get("approved_symbol"),
                         "hgnc_id": epart["hgnc_id"].get(e), "ensembl_gene_id": e,
                         "partition": epart["partition"].get(e, "none"), "beta": None, "p_value": None,
                         "detail": f'gene_burden datasource score {row.get("gene_burden_score")}'})
        info["opentargets_rows"] = len(ot.get("rows", []))
    cols = ["label", "source", "phenotype", "gene_symbol_source", "hgnc_id", "ensembl_gene_id", "partition", "beta",
            "p_value", "detail"]
    return pd.DataFrame(rows, columns=cols), info


# ----------------------------------------------------------------------------------------------- runner
def primary_json(row: pd.Series, records: pd.DataFrame, counts: pd.DataFrame) -> dict:
    cases = int(records.set_index("record").loc[PRIMARY_RECORD, "n_cases"])
    n_univ = int(row["n_list"] + row["n_comparison"]) if row["n_list"] == row["n_list"] else 0
    reason = None
    if cases < MIN_CASES:
        reason = f"record has {cases} cases (< {MIN_CASES})"
    elif n_univ < MIN_UNIVERSE:
        reason = f"analysis set has {n_univ} genes (< {MIN_UNIVERSE})"
    elif row["n_list"] < MIN_AMC:
        reason = f"analysis set has {int(row['n_list'])} AMC genes (< {MIN_AMC})"
    elif not (row["p_one_sided"] == row["p_one_sided"]):
        reason = "test statistic undefined"
    if reason:
        outcome, p = "not assessable", None
    else:
        p = float(row["p_one_sided"])
        outcome = "supported" if (p < 0.05 and row["theta"] > 0.5) else "not supported"
    return {"step": "M26", "question": QUESTION, "primary_test": PRIMARY_STATEMENT,
            "design_logged_utc": DESIGN_LOGGED_UTC, "design_draft_utc": DESIGN_DRAFT_UTC,
            "n_total": n_univ, "n_by_group": {"AMC genes": int(row["n_list"]),
                                              "matched comparison genes": int(row["n_comparison"])},
            "effect_name": "stratified probability of superiority (AMC gene has the higher signed burden z than a "
                           "matched gene; 0.5 = no difference)",
            "effect": None if reason else float(row["theta"]),
            "ci95": [None, None] if reason else [float(row["ci_low"]), float(row["ci_high"])],
            "ci95_method": f"stratified bootstrap percentile, {N_BOOT} replicates, seed {SEED}",
            "p_value": p, "p_value_sidedness": "one-sided (AMC genes higher), van Elteren normal approximation",
            "p_value_permutation_check": None if reason else float(row["p_perm_one_sided"]),
            "direction_prestated": "AMC genes higher (theta > 0.5)", "outcome": outcome,
            "reason_if_not_assessable": reason, "covariate_adjusted": True,
            "covariate_adjustment": "exact stratification on CDS length (deciles) and LOEUF (nested quintiles), gnomAD "
                                    "v2.1.1; the four M0 covariates enter the intersection vs AMC-only contrast",
            "cells_used": int(row["cells_used"]), "cells_dropped": int(row["cells_dropped"]),
            "n_cases": cases, "source": "Genebass API (UK Biobank exomes), analysis_id "
                                        + BS.RECORDS[PRIMARY_RECORD]["analysis_id"] + ", burdenSet pLoF",
            "multiplicity": "raw p; the lead applies Benjamini-Hochberg across the Tier 3 family",
            "caveats": CAVEATS}


def run() -> dict:
    OUT.mkdir(parents=True, exist_ok=True)
    harm = pd.read_parquet(PROCESSED / "harmonized_gene_sets.parquet")
    cov = pd.read_parquet(PROCESSED / "gene_covariates.parquet")
    g2 = C.gnomad_constraint_v2()
    qc = BS.load_gene_qc("pLoF")
    long = build_gene_burden()
    long.to_parquet(GENE_BURDEN_FILE, index=False)
    records = BS.phenotype_records()
    frames = {r: gene_frame(long, r, harm, g2, qc) for r in BS.RECORDS}
    fp = frames[PRIMARY_RECORD]

    tests = run_matched_tests(frames)
    reg = run_regression(fp)
    tail = run_tail(fp)
    bal = run_balance(fp)
    part = run_partition_contrast(fp, cov)
    counts = counts_table(frames, harm)
    lists, top, meta = exploratory_genes(fp)
    look, look_info = external_lookups(harm)
    access = pd.read_csv(ACCESS_LOG_FILE)
    prim = primary_json(tests.set_index("analysis").loc["primary"], records, counts)
    posthoc = run_posthoc_caf(fp)
    prow = tests.set_index("analysis").loc["primary"]
    calib, calib_info = run_calibration(harm, g2, qc, float(prow["theta"]),
                                        float(math.sqrt(prow["var_T"]) / prow["sum_weights"]))
    prim["posthoc_phenotype_calibration"] = calib_info
    prim["p_value_posthoc_calibrated"] = {
        "label": "POST HOC, not the pre-registered p-value",
        "empirical_40_control_records": calib_info["all_40_records"]["empirical_p_one_sided"],
        "centre_shifted": calib_info["all_40_records"]["centre_shifted_p_one_sided"]}
    a40 = calib_info["all_40_records"]
    prim["caveats"] = [CAVEAT_CALIBRATION.format(
        n_above=a40["n_records_theta_above_0.5"], mean=a40["theta_mean"], sd=a40["theta_sd"],
        n_sig=a40["n_records_one_sided_p_lt_0.05"], theta=float(prow["theta"]), p_emp=a40["empirical_p_one_sided"],
        p_shift=a40["centre_shifted_p_one_sided"])] + CAVEATS
    prim["outcome_note"] = (
        "'supported' follows the pre-stated rule (raw one-sided p < 0.05, theta > 0.5). POST HOC calibration shows that "
        "the same test is shifted upwards for unrelated diagnoses of similar size (see caveat 1), so the raw p-value "
        "overstates the evidence for a scoliosis-specific burden signal.")

    _csv(records, OUT / "phenotype_records.csv")
    _csv(tests, OUT / "matched_tests.csv")
    _csv(reg, OUT / "regression.csv")
    _csv(tail, OUT / "tail_enrichment.csv")
    _csv(bal, OUT / "covariate_balance.csv")
    _csv(part, OUT / "intersection_vs_amc_only.csv")
    _csv(counts, OUT / "analysis_set_counts.csv")
    _csv(lists, OUT / "list_gene_burden.csv")
    _csv(top, OUT / "top_genes_exploratory.csv")
    _csv(look, OUT / "external_lookups_exploratory.csv")
    _csv(access, OUT / "access_log.csv")
    _csv(posthoc, OUT / "posthoc_carrier_frequency_matching.csv")
    _csv(calib, OUT / "posthoc_phenotype_calibration.csv")
    _dump(OUT / "m26_primary_test.json", prim)
    p = tests.set_index("analysis").loc["primary"]
    summary = {"step": "M26", "primary": {k: prim[k] for k in ("outcome", "effect", "ci95", "p_value", "n_total",
                                                                "n_by_group", "p_value_permutation_check")},
               "power": {"detectable_theta_80pct_power_one_sided_alpha_0.05": p["detectable_theta_80"],
                         "note": "normal approximation from the null variance of the van Elteren statistic"},
               "posthoc_phenotype_calibration": calib_info, "exploratory_gene_level": meta, "external_lookups": look_info,
               "records": records.set_index("record")[["n_cases", "n_controls"]].to_dict("index"),
               "sources_qualifying_for_competitive_test": ["Genebass"],
               "sources_not_assessed": {"AstraZeneca PheWAS portal": "gene-level associations served only for p <= 0.1",
                                        "FinnGen R12 LoF burden": "served only for p < 0.001; imputed array data",
                                        "Open Targets": "significant associations only (look-up)"}}
    _dump(OUT / "m26_summary.json", summary)
    return {"primary": prim, "tests": tests, "summary": summary, "calibration": calib, "posthoc": posthoc}
