"""M30 analysis pipeline: the M26 statistic in a sequenced cohort with individual-level data.

RUN THIS ONLY INSIDE THE APPROVED USER'S NIST SP 800-171-COMPLIANT ENVIRONMENT (or on an NIH-supported platform the
approved user has named in the data access request).  In this repository the code is exercised on SYNTHETIC data only
(tests/test_m30.py); no controlled-access data have been requested, downloaded or processed here.

What it computes (design: CHANGELOG_m30.md section 0.4; statistic and matching identical to M26):
1. Per gene and mask, carrier status of every sample (mode V: VEP-annotated VCF -> mode C: carrier counts) or a
   gene-level result table (mode G).
2. Per gene: two-sided Fisher exact test of carriers in cases vs controls; signed z = sign(case carrier fraction -
   control carrier fraction) x Phi^-1(1 - p/2) (``amc_sc.burden.signed_z``).
3. AMC genes vs genes of no Latypova list in 10 x 5 nested cells of log10 CDS length x LOEUF (gnomAD v2.1.1): van Elteren
   test, theta, bootstrap interval, gene-label permutation - by calling the M26 functions unchanged.
4. Calibration: (K1) sample-label permutation (theta recomputed on permuted case labels); (K2) negative-control
   phenotypes; (K3) the synonymous mask.
5. Aim 2: intersection vs AMC-only (M26 secondary 5, Firth with the M0 covariates); Aim 3: allelic-series tests.

Mask definitions are those of Genebass (Karczewski et al. 2022, Cell Genomics; PMC9903662, Methods 'Annotations' and
'Association testing'): pLoF = LOFTEE high-confidence LoF; missense|LC = missense, in-frame insertions and deletions and
LOFTEE low-confidence LoF; synonymous = all synonymous variants; SAIGE-GENE maxMAFforGroupTest = 0.01; genotype filters
depth >= 10 (5 for haploid calls), GQ >= 20, minor allele balance > 0.2 for heterozygous calls (VEP v95, GRCh38).
"""
from __future__ import annotations

import gzip
import hashlib
import json
import math
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
from scipy import stats as st

from . import PROCESSED, REPO_ROOT, SEED
from . import burden as B
from . import m26 as M26

MASKS = ("pLoF", "missense|LC", "synonymous")
MASK_TAG = {"pLoF": "pLoF", "missense|LC": "missense_LC", "synonymous": "synonymous"}
SEVERITY = {"pLoF": 3, "missense|LC": 2, "synonymous": 1}
MISSENSE_LIKE = frozenset({"missense_variant", "inframe_insertion", "inframe_deletion"})
SYNONYMOUS = "synonymous_variant"
MAX_MAF_GROUP = 0.01
GT_MIN_DP, GT_MIN_DP_HAPLOID, GT_MIN_GQ, GT_MIN_AB = 10, 5, 20, 0.2
PRIMARY_GRID = M26.PRIMARY_GRID
MIN_UNIVERSE, MIN_AMC, MIN_CASES = M26.MIN_UNIVERSE, M26.MIN_AMC, M26.MIN_CASES
N_SAMPLE_PERM = 1000
ALLELIC_MIN_PER_GROUP, ALLELIC_N_PERM = 5, 1000
HUB_GENES = ("MYH3", "PIEZO2", "RYR1", "FBN2", "TNNI2")
REFERENCE_FILE = PROCESSED / "m30_gene_reference.parquet"
COVARIATE_FILE = PROCESSED / "gene_covariates.parquet"
FORBIDDEN_SOURCES = ("GCST006902",)
PRIMARY_STATEMENT = (
    "Among genes with at least one pLoF carrier in {cohort} ({phenotype} cases versus controls), the AMC genes have higher "
    "signed burden z-scores (two-sided Fisher exact test per gene; sign = case minus control carrier fraction) than "
    "genes of no Latypova list in the same cell of 10 deciles of CDS length x 5 nested quintiles of LOEUF (gnomAD "
    "v2.1.1). Van Elteren stratified Wilcoxon test, one-sided (AMC higher); effect = stratified probability of "
    "superiority theta; M26 outcome rule (one-sided p < 0.05 and theta > 0.5; minimums 5,000 genes, 200 AMC genes, "
    "1,000 cases). Calibrated p from 1,000 sample-label permutations reported next to the nominal p.")
SOURCES = {
    "masks_and_filters": "Karczewski et al. 2022 Cell Genomics 2:100168, PMC9903662 (Europe PMC full text), Methods",
    "statistic_and_matching": "CHANGELOG_m26.md section 1; amc_sc.m26 / amc_sc.burden (this repository)",
}


# ------------------------------------------------------------------------------------------------ guards
def guard_paths(*paths) -> None:
    """Refuse inputs whose path names a forbidden source (the GCST006902 AIS GWAS file has inverted allele labels;
    no GWAS effect sign is used by this pipeline)."""
    for p in paths:
        if p is None:
            continue
        for tok in FORBIDDEN_SOURCES:
            if tok.lower() in str(p).lower():
                raise ValueError(f"input {p} names {tok}: GWAS effect signs of this file must not be used")


def guard_out_dir(out_dir) -> Path:
    """Cohort outputs are data derivatives: they must stay in the compliant environment and never enter this
    repository's results/ or data/ folders."""
    out = Path(out_dir).resolve()
    for forbidden in (REPO_ROOT / "results", REPO_ROOT / "data"):
        f = forbidden.resolve()
        if out == f or f in out.parents:
            raise ValueError(f"output directory {out} lies inside {f}; write cohort outputs outside the repository")
    out.mkdir(parents=True, exist_ok=True)
    return out


def sha256(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# ------------------------------------------------------------------------------------------------ annotation (mode V)
def classify(consequence: str, lof: str | None) -> str | None:
    """Genebass mask of one VEP consequence entry: LOFTEE 'HC' -> pLoF; LOFTEE 'LC', missense or in-frame indel ->
    missense|LC; synonymous -> synonymous; anything else -> None."""
    terms = set((consequence or "").split("&"))
    lof = (lof or "").strip().upper()
    if lof == "HC":
        return "pLoF"
    if lof == "LC" or terms & MISSENSE_LIKE:
        return "missense|LC"
    if SYNONYMOUS in terms:
        return "synonymous"
    return None


def _open(path):
    return gzip.open(path, "rt") if str(path).endswith((".gz", ".bgz")) else open(path)


def _csq_fields(header_line: str) -> list[str]:
    m = re.search(r'Format: ([^"]+)"', header_line)
    if not m:
        raise ValueError("CSQ header without 'Format:' field list")
    return m.group(1).strip().split("|")


def _protein_position(s: str) -> float:
    m = re.match(r"\s*(\d+)", s or "")
    return float(m.group(1)) if m else float("nan")


def _genotype(fmt: list[str], val: str) -> tuple[int | None, int]:
    """(alt allele count or None if missing/filtered, ploidy) of one biallelic sample field, after the Genebass
    genotype filters (applied only when DP / GQ / AD are present)."""
    parts = val.split(":")
    d = dict(zip(fmt, parts))
    gt = d.get("GT", ".").replace("|", "/").split("/")
    if any(a in (".", "") for a in gt):
        return None, len(gt)
    try:
        alleles = [int(a) for a in gt]
    except ValueError:
        return None, len(gt)
    ploidy = len(alleles)
    alt = sum(1 for a in alleles if a == 1)
    if any(a > 1 for a in alleles):
        raise ValueError("multi-allelic genotype: split records first (bcftools norm -m-)")
    if "DP" in d and d["DP"] not in (".", ""):
        if int(d["DP"]) < (GT_MIN_DP_HAPLOID if ploidy == 1 else GT_MIN_DP):
            return None, ploidy
    if "GQ" in d and d["GQ"] not in (".", ""):
        if int(d["GQ"]) < GT_MIN_GQ:
            return None, ploidy
    if ploidy == 2 and alt == 1 and "AD" in d and d["AD"] not in (".", ""):
        ad = [int(x) if x not in (".", "") else 0 for x in d["AD"].split(",")]
        tot = sum(ad[:2])
        if tot == 0 or min(ad[:2]) / tot <= GT_MIN_AB:
            return None, ploidy
    return alt, ploidy


def read_vcf(vcf_path, sample_ids=None, max_maf: float = MAX_MAF_GROUP, canonical_only: bool = True):
    """Mode V -> carrier-level table.  Input: biallelic, VEP-annotated VCF (CSQ with Allele, Consequence, Gene and the
    LOFTEE 'LoF' field; Protein_position and CANONICAL used if present).  Variants with minor allele frequency (computed
    on the called genotypes of ``sample_ids``) above ``max_maf`` or equal to 0 are skipped.  A sample carries the minor
    allele (alt if AF <= 0.5, else ref).  Per (variant, gene) the most severe mask over the gene's CSQ entries is used
    (canonical transcripts only if a CANONICAL field exists and ``canonical_only``).
    Returns (carrier_variants, variants): carrier_variants has one row per (sample, gene, variant) with columns
    sample_id, ensembl_gene_id, variant_id, mask, protein_position, n_alleles."""
    guard_paths(vcf_path)
    csq, samples, cols = None, None, None
    keep = None
    cv_rows, var_rows = [], []
    with _open(vcf_path) as fh:
        for line in fh:
            if line.startswith("##INFO=<ID=CSQ"):
                csq = _csq_fields(line)
                continue
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                cols = line.rstrip("\n").split("\t")
                samples = cols[9:]
                keep = np.array([True] * len(samples)) if sample_ids is None else \
                    np.array([s in set(sample_ids) for s in samples])
                continue
            if csq is None or samples is None:
                raise ValueError("VCF lacks a CSQ header or the #CHROM line")
            f = line.rstrip("\n").split("\t")
            chrom, pos, vid, ref, alt = f[0], f[1], f[2], f[3], f[4]
            if "," in alt:
                raise ValueError(f"multi-allelic record at {chrom}:{pos}: split records first (bcftools norm -m-)")
            info = dict(kv.split("=", 1) if "=" in kv else (kv, True) for kv in f[7].split(";"))
            if "CSQ" not in info:
                continue
            fmt = f[8].split(":")
            calls = [_genotype(fmt, v) for v in f[9:]]
            alt_n = np.array([c[0] if c[0] is not None else -1 for c in calls])
            ploidy = np.array([c[1] for c in calls])
            called = (alt_n >= 0) & keep
            an = int(ploidy[called].sum())
            if an == 0:
                continue
            ac = int(alt_n[called].sum())
            af = ac / an
            maf = min(af, 1.0 - af)
            if maf == 0 or maf > max_maf:
                continue
            minor = np.where(af <= 0.5, alt_n, ploidy - alt_n)
            carriers = np.flatnonzero(called & (minor > 0))
            variant_id = vid if vid not in (".", "") else f"{chrom}:{pos}:{ref}:{alt}"
            entries = [dict(zip(csq, e.split("|"))) for e in str(info["CSQ"]).split(",")]
            by_gene: dict[str, list[dict]] = {}
            for e in entries:
                g = (e.get("Gene") or "").split(".")[0]
                if g:
                    by_gene.setdefault(g, []).append(e)
            for g, es in sorted(by_gene.items()):
                if canonical_only and "CANONICAL" in csq:
                    es = [e for e in es if (e.get("CANONICAL") or "").upper() == "YES"]
                masks = [(classify(e.get("Consequence"), e.get("LoF")), e) for e in es]
                masks = [(m, e) for m, e in masks if m is not None]
                if not masks:
                    continue
                m, e = max(masks, key=lambda t: SEVERITY[t[0]])
                pp = _protein_position(e.get("Protein_position", ""))
                var_rows.append({"variant_id": variant_id, "ensembl_gene_id": g, "mask": m, "maf": maf, "ac": ac,
                                 "an": an, "protein_position": pp, "n_carriers": int(len(carriers))})
                for i in carriers:
                    cv_rows.append({"sample_id": samples[i], "ensembl_gene_id": g, "variant_id": variant_id,
                                    "mask": m, "protein_position": pp, "n_alleles": int(minor[i])})
    cv = pd.DataFrame(cv_rows, columns=["sample_id", "ensembl_gene_id", "variant_id", "mask", "protein_position",
                                        "n_alleles"])
    vt = pd.DataFrame(var_rows, columns=["variant_id", "ensembl_gene_id", "mask", "maf", "ac", "an",
                                         "protein_position", "n_carriers"])
    return cv, vt


def collapse(carrier_variants: pd.DataFrame) -> pd.DataFrame:
    """Mode C table: one row per (sample, gene, mask) with the number of qualifying minor alleles."""
    out = carrier_variants.groupby(["sample_id", "ensembl_gene_id", "mask"], as_index=False)["n_alleles"].sum()
    return out.sort_values(["ensembl_gene_id", "mask", "sample_id"]).reset_index(drop=True)


# ------------------------------------------------------------------------------------------------ manifest
def load_manifest(manifest: pd.DataFrame, phenotype: str = "scoliosis") -> pd.DataFrame:
    """Validate the sample manifest: unique sample_id, phenotype coded 1 (case) / 0 (control); rows with a missing
    phenotype are dropped (counted in attrs['n_dropped_missing'])."""
    if "sample_id" not in manifest or phenotype not in manifest:
        raise ValueError(f"manifest needs columns sample_id and {phenotype}")
    if manifest["sample_id"].duplicated().any():
        raise ValueError("duplicated sample_id in manifest")
    m = manifest.dropna(subset=[phenotype]).copy()
    vals = set(pd.unique(m[phenotype]))
    if not vals <= {0, 1, 0.0, 1.0, True, False}:
        raise ValueError(f"phenotype {phenotype} must be coded 0/1, found {sorted(map(str, vals))}")
    m[phenotype] = m[phenotype].astype(int)
    m = m.sort_values("sample_id").reset_index(drop=True)
    m.attrs["n_dropped_missing"] = int(len(manifest) - len(m))
    return m


# ------------------------------------------------------------------------------------------------ per-gene statistic
def carrier_matrix(counts: pd.DataFrame, samples: list[str], mask: str):
    """(genes, CSR matrix genes x samples of carrier status (0/1), qualifying-allele totals per gene) for one mask;
    only genes with at least one carrier among ``samples``."""
    idx = {s: i for i, s in enumerate(samples)}
    d = counts[(counts["mask"] == mask) & counts["sample_id"].isin(idx) & (counts["n_alleles"] > 0)]
    genes = np.array(sorted(d["ensembl_gene_id"].unique()))
    gi = {g: i for i, g in enumerate(genes)}
    rows = d["ensembl_gene_id"].map(gi).to_numpy()
    cols = d["sample_id"].map(idx).to_numpy()
    M = sparse.csr_matrix((np.ones(len(d), dtype=np.int64), (rows, cols)), shape=(len(genes), len(samples)))
    M.data[:] = 1
    M.sum_duplicates()
    M.data[:] = 1
    alleles = d.groupby("ensembl_gene_id")["n_alleles"].sum().reindex(genes).to_numpy(float)
    return genes, M, alleles


def fisher_two_sided_table(N: int, n1: int, K: int) -> tuple[int, np.ndarray]:
    """Two-sided Fisher exact p for every attainable count a of carriers among n1 cases (N samples, K carriers), with
    the convention of scipy.stats.fisher_exact (SciPy 1.17: sum of hypergeometric probabilities <= P(a) x (1 + 1e-14);
    p = 1 when P(a) equals the probability of the mode within that tolerance).
    Returns (lowest attainable a, array of p indexed by a - lowest)."""
    lo, hi = max(0, K - (N - n1)), min(K, n1)
    x = np.arange(lo, hi + 1)
    pmf = st.hypergeom.pmf(x, N, K, n1)
    order = np.sort(pmf)
    cum = np.cumsum(order)
    pos = np.searchsorted(order, pmf * (1.0 + 1e-14), side="right")
    p = np.minimum(1.0, cum[pos - 1])
    pmax = pmf.max()
    p[np.abs(pmf - pmax) / pmax <= 1e-14] = 1.0
    return lo, p


class FisherLookup:
    """Cache of two-sided Fisher p-values for fixed N and n1 (the number of cases never changes under label
    permutation, and neither does each gene's carrier count K)."""

    def __init__(self, N: int, n1: int):
        self.N, self.n1, self._t = N, n1, {}

    def p(self, a: np.ndarray, K: np.ndarray) -> np.ndarray:
        out = np.empty(len(a), float)
        for k in np.unique(K):
            if k not in self._t:
                self._t[k] = fisher_two_sided_table(self.N, self.n1, int(k))
            lo, tab = self._t[k]
            sel = K == k
            out[sel] = tab[a[sel] - lo]
        return out


def gene_statistics(M, case: np.ndarray, lookup: FisherLookup) -> dict:
    """Per-gene Fisher statistic for a 0/1 case vector over the columns of M."""
    case = np.asarray(case, np.int64)
    K = np.asarray(M.sum(axis=1)).ravel().astype(np.int64)
    a = np.asarray(M @ case).ravel().astype(np.int64)
    n1 = int(case.sum())
    n0 = len(case) - n1
    diff = a / n1 - (K - a) / n0
    p = lookup.p(a, K)
    return {"a_case_carriers": a, "c_control_carriers": K - a, "carriers": K, "p": p, "diff": diff,
            "z": B.signed_z(p, diff)}


def permute_within(case: np.ndarray, strata: np.ndarray | None, rng) -> np.ndarray:
    out = np.array(case, copy=True)
    if strata is None:
        return rng.permutation(out)
    for s in np.unique(strata):
        idx = np.flatnonzero(strata == s)
        out[idx] = rng.permutation(out[idx])
    return out


def firth_gene_statistics(M, genes, manifest: pd.DataFrame, phenotype: str, covariates: list[str]) -> pd.DataFrame:
    """SECONDARY per-gene statistic: Firth logistic regression of case status on carrier status plus covariates
    (penalized LRT p; sign of the log OR).  Slow (one fit per gene); intended for the secure environment."""
    from . import stats as S
    y = manifest[phenotype].to_numpy(float)
    base = pd.DataFrame({"const": 1.0}, index=manifest.index)
    for c in covariates:
        v = manifest[c].astype(float)
        base[c] = (v - v.mean()) / v.std(ddof=0)
    rows = []
    for i, g in enumerate(genes):
        x = np.asarray(M[i].todense()).ravel().astype(float)
        X = base.assign(carrier=x)
        r = S.firth_logistic(X, y, test=["carrier"]).set_index("term").loc["carrier"]
        rows.append({"ensembl_gene_id": g, "beta_firth": float(r["beta"]), "p_firth": float(r["p_plrt"])})
    out = pd.DataFrame(rows)
    out["z_firth"] = B.signed_z(out["p_firth"], out["beta_firth"])
    return out


# ------------------------------------------------------------------------------------------------ gene frame
def load_reference(path=REFERENCE_FILE) -> pd.DataFrame:
    ref = pd.read_parquet(path)
    need = {"ensembl_gene_id", "hgnc_id", "cds_length", "LOEUF", "in_A", "in_S", "partition"}
    if not need <= set(ref.columns):
        raise ValueError(f"reference lacks {sorted(need - set(ref.columns))}")
    return ref


def reference_from_gnomad(gnomad_path, harmonized: pd.DataFrame) -> pd.DataFrame:
    """Rebuild the reference from the public gnomAD v2.1.1 constraint file (all gnomAD genes, as in M26) and the
    harmonized Latypova partition (joined by Ensembl gene ID)."""
    from . import covariates as C
    g2 = C.gnomad_constraint_v2(gnomad_path)[["ensembl_gene_id", "gnomad_symbol", "cds_length", "LOEUF"]]
    h = harmonized[["ensembl_gene_id", "hgnc_id", "in_A", "in_S", "partition"]].dropna(subset=["ensembl_gene_id"])
    ref = g2.merge(h, on="ensembl_gene_id", how="left")
    ref["in_A"] = ref["in_A"].eq(True)
    ref["in_S"] = ref["in_S"].eq(True)
    ref["partition"] = ref["partition"].fillna("none")
    return ref.sort_values("ensembl_gene_id").reset_index(drop=True)


def build_gene_frame(stats_by_mask: dict, ref: pd.DataFrame, n_samples: int) -> pd.DataFrame:
    """Frame in the column layout of amc_sc.m26.gene_frame, so the M26 test functions run unchanged.
    stats_by_mask[mask] = DataFrame(ensembl_gene_id, z, p, beta[, alleles])."""
    out = None
    for mask in MASKS:
        if mask not in stats_by_mask:
            continue
        tag = MASK_TAG[mask]
        d = stats_by_mask[mask].rename(columns={"z": f"z_{tag}", "p": f"p_burden_{tag}", "beta": f"beta_{tag}",
                                                "p_skato": f"p_skato_{tag}", "alleles": f"alleles_{tag}",
                                                "a_case_carriers": f"case_carriers_{tag}",
                                                "c_control_carriers": f"control_carriers_{tag}"})
        keep = [c for c in d.columns if c == "ensembl_gene_id" or c.endswith(f"_{tag}")]
        d = d[keep]
        out = d if out is None else out.merge(d, on="ensembl_gene_id", how="outer")
    if {"z_pLoF", "z_missense_LC"} <= set(out.columns):
        out["z_stouffer"] = (out["z_pLoF"] + out["z_missense_LC"]) / math.sqrt(2.0)
    if "p_skato_pLoF" not in out.columns:
        out["p_skato_pLoF"] = np.nan
    f = out.merge(ref[["ensembl_gene_id", "hgnc_id", "cds_length", "LOEUF", "in_A", "in_S", "partition"]],
                  on="ensembl_gene_id", how="left")
    f["in_A"] = f["in_A"].eq(True)
    f["in_S"] = f["in_S"].eq(True)
    f["partition"] = f["partition"].fillna("none")
    f["log10_cds"] = np.log10(f["cds_length"].astype(float))
    caf = f["alleles_pLoF"] / (2.0 * n_samples) if "alleles_pLoF" in f else pd.Series(np.nan, index=f.index)
    f["CAF"] = caf
    f["log10_caf"] = np.log10(caf.where(caf > 0))
    f["qc_pass"] = True
    assert f["ensembl_gene_id"].is_unique
    return f.sort_values("ensembl_gene_id").reset_index(drop=True)


def frame_from_gene_results(results: pd.DataFrame, ref: pd.DataFrame) -> pd.DataFrame:
    """Mode G: gene-level results (columns ensembl_gene_id, mask, p_burden, beta_burden[, p_skato][, caf])."""
    need = {"ensembl_gene_id", "mask", "p_burden", "beta_burden"}
    if not need <= set(results.columns):
        raise ValueError(f"gene results need columns {sorted(need)}")
    sm = {}
    for mask, d in results.groupby("mask"):
        if mask not in MASKS:
            raise ValueError(f"unknown mask {mask}")
        e = pd.DataFrame({"ensembl_gene_id": d["ensembl_gene_id"].str.split(".").str[0],
                          "z": B.signed_z(d["p_burden"], d["beta_burden"]), "p": d["p_burden"].to_numpy(float),
                          "beta": d["beta_burden"].to_numpy(float)})
        if "p_skato" in d:
            e["p_skato"] = d["p_skato"].to_numpy(float)
        if "caf" in d:
            e["alleles"] = d["caf"].to_numpy(float) * 2.0     # so that alleles / (2 x 1) = caf
        sm[mask] = e
    return build_gene_frame(sm, ref, n_samples=1)


# ------------------------------------------------------------------------------------------------ tests on the frame
def matched_tests(f: pd.DataFrame, label: str, perm: bool = True) -> pd.DataFrame:
    """Primary and the M26 secondary / sensitivity tests that are defined for a cohort (no Genebass QC flags)."""
    spec = [("primary", "PRIMARY", "z_pLoF", None, {"perm": perm}),
            ("mask_missense_LC", "secondary", "z_missense_LC", None, {}),
            ("mask_stouffer", "secondary", "z_stouffer", None, {}),
            ("mask_synonymous_negative_control", "secondary (negative control, K3)", "z_synonymous", None, {}),
            ("stat_unsigned_burden_p", "secondary", "p_burden_pLoF", M26._neglog, {}),
            ("grid_5x5", "sensitivity", "z_pLoF", None, {"grid": (5, 5)}),
            ("grid_10x10", "sensitivity", "z_pLoF", None, {"grid": (10, 10)}),
            ("grid_20x5", "sensitivity", "z_pLoF", None, {"grid": (20, 5)}),
            ("grid_10x5x3_with_CAF", "sensitivity", "z_pLoF", None,
             {"grid": (10, 5, 3), "cols": ("log10_cds", "LOEUF", "log10_caf")}),
            ("scoliosis_only_kept_in_comparison", "sensitivity", "z_pLoF", None, {"keep_scoliosis_only": True}),
            ("group_intersection", "secondary (aim 2)", "z_pLoF", None, {"group": "intersection"}),
            ("group_amc_only", "secondary (aim 2)", "z_pLoF", None, {"group": "AMC-only"}),
            ("group_scoliosis_only", "secondary (context)", "z_pLoF", None, {"group": "scoliosis-only"}),
            ("group_scoliosis_list", "secondary (context)", "z_pLoF", None, {"group": "scoliosis list (in_S)"})]
    rows = []
    for name, role, col, tf, kw in spec:
        if col not in f.columns or f[col].notna().sum() == 0:
            rows.append({"analysis": name, "role": role, "statistic": col, "note": "statistic not available"})
            continue
        kw = dict(kw)
        if "log10_caf" in kw.get("cols", ()) and f["log10_caf"].notna().sum() == 0:
            rows.append({"analysis": name, "role": role, "statistic": col, "note": "carrier frequency not available"})
            continue
        res = M26.matched_test(f, col, transform=tf, **kw)
        rows.append({"analysis": name, "role": role, "phenotype": label, "statistic": col,
                     "list_group": kw.get("group", "AMC"), "grid": "x".join(str(b) for b in kw.get("grid", PRIMARY_GRID)),
                     "matching": " | ".join(kw.get("cols", ("log10_cds", "LOEUF"))),
                     "scoliosis_only_in_comparison": bool(kw.get("keep_scoliosis_only", False)), **res})
    return pd.DataFrame(rows)


def primary_cells(f: pd.DataFrame, stat: str = "z_pLoF"):
    d = M26.analysis_set(f, stat, "AMC")
    cell = B.nested_cells(d, ["log10_cds", "LOEUF"], list(PRIMARY_GRID), "ensembl_gene_id")
    return d, cell


def calibration_summary(theta_primary: float, thetas: np.ndarray, se_null: float) -> dict:
    """M26 definitions (run_calibration): empirical one-sided p and the centre-shifted p."""
    th = np.asarray(thetas, float)
    th = th[~np.isnan(th)]
    k = len(th)
    if k < 2:
        return {"n_controls": k, "empirical_p_one_sided": None, "centre_shifted_p_one_sided": None}
    ge = int((th >= theta_primary).sum())
    sd = float(th.std(ddof=1))
    zc = (theta_primary - th.mean()) / math.sqrt(se_null ** 2 + sd ** 2 / k)
    return {"n_controls": k, "theta_mean": float(th.mean()), "theta_sd": sd, "n_theta_ge_primary": ge,
            "empirical_p_one_sided": (1 + ge) / (k + 1), "centre_shifted_z": float(zc),
            "centre_shifted_p_one_sided": float(st.norm.sf(zc))}


def sample_permutation_calibration(M, genes, case, strata, f: pd.DataFrame, n_perm: int = N_SAMPLE_PERM,
                                   seed: int = SEED) -> tuple[pd.DataFrame, dict]:
    """K1: permute case labels across samples (within strata), recompute the per-gene Fisher z of the pLoF mask on the
    same genes, and theta on the same analysis set and cells.  Calibrated one-sided p = (1 + #(theta* >= theta)) /
    (n_perm + 1)."""
    d, cell = primary_cells(f)
    pos = pd.Series(np.arange(len(genes)), index=genes).reindex(d["ensembl_gene_id"]).to_numpy()
    if np.isnan(pos.astype(float)).any():
        raise ValueError("analysis-set genes missing from the carrier matrix")
    g = d["g"].to_numpy(int)
    sub = M[pos.astype(int)]
    lookup = FisherLookup(len(case), int(np.sum(case)))
    theta_obs = B.van_elteren(d["z_pLoF"].to_numpy(float), g, cell)["theta"]
    rng = np.random.default_rng(seed)
    thetas = np.empty(n_perm)
    for b in range(n_perm):
        z = gene_statistics(sub, permute_within(case, strata, rng), lookup)["z"]
        thetas[b] = B.van_elteren(z, g, cell)["theta"]
    ge = int((thetas >= theta_obs - 1e-12).sum())
    info = {"n_perm": n_perm, "seed": seed, "theta_observed": float(theta_obs), "n_perm_theta_ge_observed": ge,
            "p_calibrated_one_sided": (1 + ge) / (n_perm + 1), "theta_perm_mean": float(thetas.mean()),
            "theta_perm_sd": float(thetas.std(ddof=1)) if n_perm > 1 else None}
    return pd.DataFrame({"permutation": np.arange(n_perm), "theta": thetas}), info


# ------------------------------------------------------------------------------------------------ aim 3
def allelic_series(carrier_variants: pd.DataFrame, manifest: pd.DataFrame, phenotype: str, genes: list[str],
                   domains: pd.DataFrame | None = None, min_per_group: int = ALLELIC_MIN_PER_GROUP,
                   n_perm: int = ALLELIC_N_PERM, seed: int = SEED) -> pd.DataFrame:
    """Within each gene, carriers of pLoF or missense|LC variants grouped by phenotype (1 vs 0):
    (a) Fisher exact test of the carrier's most severe class (pLoF vs missense|LC) by group;
    (b) two-sample Kolmogorov-Smirnov statistic of protein positions (carrier-variant pairs) between groups, with a
        carrier-label permutation p = (1 + #(D* >= D)) / (n_perm + 1);
    (c) if ``domains`` (ensembl_gene_id, start, end) is given: Fisher test of inside vs outside any domain by group.
    'not assessable' for a gene with fewer than ``min_per_group`` carriers in either group."""
    ph = manifest.set_index("sample_id")[phenotype]
    cv = carrier_variants[carrier_variants["mask"].isin(["pLoF", "missense|LC"])
                          & carrier_variants["sample_id"].isin(ph.index)].copy()
    cv["group"] = cv["sample_id"].map(ph).astype(int)
    rng = np.random.default_rng(seed)
    rows = []
    for gene in genes:
        d = cv[cv["ensembl_gene_id"] == gene]
        car = d.groupby("sample_id").agg(group=("group", "first"),
                                         severe=("mask", lambda s: max(s, key=SEVERITY.get)))
        n1, n0 = int((car["group"] == 1).sum()), int((car["group"] == 0).sum())
        row = {"ensembl_gene_id": gene, "n_carriers_cases": n1, "n_carriers_controls": n0}
        if min(n1, n0) < min_per_group:
            rows.append({**row, "outcome": "not assessable", "reason": f"fewer than {min_per_group} carriers in a group"})
            continue
        t = [[int(((car.group == 1) & (car.severe == "pLoF")).sum()), int(((car.group == 1) & (car.severe != "pLoF")).sum())],
             [int(((car.group == 0) & (car.severe == "pLoF")).sum()), int(((car.group == 0) & (car.severe != "pLoF")).sum())]]
        orr, pc = st.fisher_exact(t)
        row.update(plof_cases=t[0][0], missense_cases=t[0][1], plof_controls=t[1][0], missense_controls=t[1][1],
                   class_or=float(orr), class_p_two_sided=float(pc))
        dp = d.dropna(subset=["protein_position"])
        if dp["group"].nunique() == 2:
            sids = np.array(sorted(dp["sample_id"].unique()))
            lab = pd.Series(car["group"]).reindex(sids).to_numpy()
            pos_by = {s: dp.loc[dp["sample_id"] == s, "protein_position"].to_numpy(float) for s in sids}

            def ks(labels):
                x1 = np.concatenate([pos_by[s] for s, l in zip(sids, labels) if l == 1] or [np.array([])])
                x0 = np.concatenate([pos_by[s] for s, l in zip(sids, labels) if l == 0] or [np.array([])])
                return st.ks_2samp(x1, x0).statistic if len(x1) and len(x0) else np.nan
            d_obs = ks(lab)
            perm = np.array([ks(rng.permutation(lab)) for _ in range(n_perm)])
            row.update(position_ks=float(d_obs), position_perm_p=float((1 + np.sum(perm >= d_obs - 1e-12)) / (n_perm + 1)),
                       position_n_perm=n_perm)
        if domains is not None:
            dom = domains[domains["ensembl_gene_id"] == gene]
            if len(dom) and len(dp):
                inside = dp["protein_position"].apply(lambda p: bool(((dom["start"] <= p) & (p <= dom["end"])).any()))
                t2 = [[int((inside & (dp.group == 1)).sum()), int((~inside & (dp.group == 1)).sum())],
                      [int((inside & (dp.group == 0)).sum()), int((~inside & (dp.group == 0)).sum())]]
                o2, p2 = st.fisher_exact(t2)
                row.update(domain_or=float(o2), domain_p_two_sided=float(p2))
        rows.append({**row, "outcome": "assessed", "reason": ""})
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------------------------ driver
def _clean(o):
    return M26._clean(o)


def analyse_phenotype(counts: pd.DataFrame, manifest: pd.DataFrame, phenotype: str, ref: pd.DataFrame,
                      strata_col: str | None = None):
    """Per-gene statistics for every mask and the gene frame of one phenotype."""
    m = load_manifest(manifest, phenotype)
    samples = m["sample_id"].tolist()
    case = m[phenotype].to_numpy(int)
    n1 = int(case.sum())
    if n1 == 0 or n1 == len(case):
        raise ValueError(f"phenotype {phenotype} has no cases or no controls")
    lookup = FisherLookup(len(case), n1)
    sm, mats = {}, {}
    for mask in MASKS:
        genes, M, alleles = carrier_matrix(counts, samples, mask)
        if len(genes) == 0:
            continue
        r = gene_statistics(M, case, lookup)
        sm[mask] = pd.DataFrame({"ensembl_gene_id": genes, "z": r["z"], "p": r["p"], "beta": r["diff"],
                                 "alleles": alleles, "a_case_carriers": r["a_case_carriers"],
                                 "c_control_carriers": r["c_control_carriers"]})
        mats[mask] = (genes, M)
    f = build_gene_frame(sm, ref, n_samples=len(samples))
    strata = m[strata_col].to_numpy() if strata_col else None
    return {"manifest": m, "case": case, "strata": strata, "frame": f, "stats": sm, "matrices": mats}


def outcome_rule(res: dict, n_universe: int, n_amc: int, n_cases: int) -> tuple[str, str]:
    if n_universe < MIN_UNIVERSE or n_amc < MIN_AMC or n_cases < MIN_CASES:
        return "not assessable", (f"minimums not met: universe {n_universe} (min {MIN_UNIVERSE}), AMC genes {n_amc} "
                                  f"(min {MIN_AMC}), cases {n_cases} (min {MIN_CASES})")
    if res.get("p_one_sided") is not None and res["p_one_sided"] < 0.05 and res["theta"] > 0.5:
        return "supported", ""
    return "not supported", ""


def run_cohort(manifest: pd.DataFrame, out_dir, counts: pd.DataFrame | None = None, vcf=None,
               carrier_variants: pd.DataFrame | None = None, phenotype: str = "scoliosis",
               negative_controls: tuple[str, ...] = (), strata_col: str | None = None, ref: pd.DataFrame | None = None,
               covariates: pd.DataFrame | None = None, n_sample_perm: int = N_SAMPLE_PERM, hub_genes=None,
               domains: pd.DataFrame | None = None, cohort_label: str = "cohort") -> dict:
    """Full analysis of one cohort (modes V or C).  Writes CSV/JSON files to ``out_dir`` (outside the repository)."""
    out = guard_out_dir(out_dir)
    guard_paths(vcf)
    ref = load_reference() if ref is None else ref
    if vcf is not None:
        carrier_variants, variants = read_vcf(vcf, sample_ids=set(manifest["sample_id"]))
        variants.to_csv(out / "variants_qualifying.csv", index=False, float_format="%.10g")
    if counts is None:
        if carrier_variants is None:
            raise ValueError("give vcf, carrier_variants or counts")
        counts = collapse(carrier_variants)
    A = analyse_phenotype(counts, manifest, phenotype, ref, strata_col)
    f = A["frame"]
    tests = matched_tests(f, phenotype)
    prow = tests.set_index("analysis").loc["primary"]
    d, cell = primary_cells(f)
    n_universe = int(f.dropna(subset=["z_pLoF", "log10_cds", "LOEUF"]).shape[0])
    n_amc = int(d["g"].sum())
    n_cases = int(A["case"].sum())
    outcome, reason = outcome_rule(prow.to_dict(), n_universe, n_amc, n_cases)
    genes, M = A["matrices"]["pLoF"]
    perm_tab, perm_info = sample_permutation_calibration(M, genes, A["case"], A["strata"], f, n_sample_perm)
    se_null = float(math.sqrt(prow["var_T"]) / prow["sum_weights"])
    neg_rows = []
    for ph in negative_controls:
        An = analyse_phenotype(counts, manifest, ph, ref, strata_col)
        r = M26.matched_test(An["frame"], "z_pLoF")
        neg_rows.append({"phenotype": ph, "n_cases": int(An["case"].sum()), **{k: r.get(k) for k in (
            "n_list", "n_comparison", "theta", "ci_low", "ci_high", "z", "p_one_sided")}})
    neg = pd.DataFrame(neg_rows, columns=["phenotype", "n_cases", "n_list", "n_comparison", "theta", "ci_low",
                                          "ci_high", "z", "p_one_sided"])
    neg_info = calibration_summary(float(prow["theta"]), neg["theta"].to_numpy(float), se_null)
    extra = {"tail": M26.run_tail(f), "regression": M26.run_regression(f), "balance": M26.run_balance(f)}
    if covariates is not None:
        extra["partition_contrast"] = M26.run_partition_contrast(f, covariates)
    for k, v in extra.items():
        if "record" in v.columns:
            v["record"] = phenotype
        v.to_csv(out / f"{k}.csv", index=False, float_format="%.10g")
    if hub_genes is not None and carrier_variants is not None:
        allelic_series(carrier_variants, A["manifest"], phenotype, list(hub_genes), domains).to_csv(
            out / "allelic_series.csv", index=False, float_format="%.10g")
    tests.to_csv(out / "matched_tests.csv", index=False, float_format="%.10g")
    perm_tab.to_csv(out / "sample_permutation_thetas.csv", index=False, float_format="%.10g")
    neg.to_csv(out / "negative_control_phenotypes.csv", index=False, float_format="%.10g")
    f.to_csv(out / "gene_statistics_DATA_DERIVATIVE.csv", index=False, float_format="%.10g")
    primary = {"cohort": cohort_label, "phenotype": phenotype, "statement": PRIMARY_STATEMENT.format(cohort=cohort_label,
                                                                                                   phenotype=phenotype),
               "n_cases": n_cases, "n_controls": int(len(A["case"]) - n_cases), "n_universe_genes": n_universe,
               "n_amc_genes": n_amc, "theta": prow["theta"], "ci95": [prow["ci_low"], prow["ci_high"]],
               "p_one_sided_nominal": prow["p_one_sided"], "p_gene_label_permutation": prow.get("p_perm_one_sided"),
               "p_calibrated_sample_permutation": perm_info["p_calibrated_one_sided"],
               "negative_control_calibration": neg_info, "outcome_by_m26_rule": outcome,
               "reason_if_not_assessable": reason, "minimums": {"universe": MIN_UNIVERSE, "amc": MIN_AMC,
                                                                "cases": MIN_CASES},
               "sample_permutation": perm_info, "masks": list(MASKS), "max_maf_group": MAX_MAF_GROUP,
               "sources": SOURCES, "warning": "gene_statistics_DATA_DERIVATIVE.csv and every per-gene file are data "
                                              "derivatives of controlled-access data: keep them in the compliant "
                                              "environment; release only what the DAC / NIH terms allow."}
    (out / "m30_cohort_primary.json").write_text(json.dumps(_clean(primary), indent=2, sort_keys=True) + "\n")
    return {"primary": primary, "tests": tests, "frame": f, "permutation": perm_tab, "negative_controls": neg,
            **extra}
