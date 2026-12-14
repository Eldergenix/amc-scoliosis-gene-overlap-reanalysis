"""AIS GWAS gene-level aggregation and competitive gene-set tests (track M3, part B).

No LD reference panel is used.  The gene statistics here are therefore NOT LD-aware gene tests (MAGMA / VEGAS):
``mean_chi2`` has null expectation 1 irrespective of LD but a variance that depends on LD and SNP count;
``minp_adj`` is -log10(min p) residualised on SNP count and gene length.  Gene-set comparisons are competitive
tests on these statistics; they are not heritability enrichment.
"""
from __future__ import annotations

import gzip

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy import stats as st

from . import EXTERNAL, SEED
from . import fetch as F
from . import remote as R

FTP = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/"
API = "https://www.ebi.ac.uk/gwas/rest/api/v2/studies/{acc}"
STUDIES = {
    "GCST008789": {
        "role": "primary", "pmid": 31417091,
        "dir": FTP + "GCST008001-GCST009000/GCST008789/",
        "file": "AIS_ImputationMETA.RSQR03_MAF005.txt.gz", "sep": r"\s+",
        "cols": {"chr": "CHR", "pos": "BP", "p": "P"},
        "p_note": "fixed-effect meta-analysis p (column P); the random-effects column P(R) is not used",
    },
    "GCST90179478": {
        "role": "secondary", "pmid": 38277211,
        "dir": FTP + "GCST90179001-GCST90180000/GCST90179478/",
        "file": "GCST90179478_buildGRCh37.tsv.gz", "sep": "\t",
        "cols": {"chr": "chromosome", "pos": "base_pair_location", "p": "p_value", "rsid": "variant_id"},
        "p_note": "column p_value",
    },
    "GCST006902": {
        "role": "secondary", "pmid": 30395268,
        "dir": FTP + "GCST006001-GCST007000/GCST006902/",
        "file": "Genomewide_Summmary_Stats_TSRH.tsv.valid.gz", "sep": "\t",
        "cols": {"chr": "chromosome", "pos": "base_pair_location", "p": "p_value", "rsid": "variant_id"},
        "p_note": "column p_value",
    },
}
NOT_ANALYSED = {"GCST008788": "female-only subset of the primary study GCST008789 (same cohort)"}
WINDOW = 10_000
MIN_SNPS = 5
MHC = (6, 25_000_000, 34_000_000)
P_FLOOR = 1e-300
B_PERM = 10000
GWS_P = 5e-8
LDSC_URL = "https://data.broadinstitute.org/alkesgroup/LDSCORE/eas_ldscores.tar.bz2"


# ----------------------------------------------------------------------------- sources
def study_metadata(acc: str) -> dict:
    import json
    return json.loads(F.fetch(API.format(acc=acc), f"gwas/{acc}/study_api_v2.json").read_text())


def publisher_md5(acc: str) -> str:
    s = STUDIES[acc]
    txt = F.fetch(s["dir"] + "md5sum.txt", f"gwas/{acc}/md5sum.txt").read_text()
    for line in txt.splitlines():
        parts = line.split()
        if len(parts) == 2 and parts[1] == s["file"]:
            return parts[0]
    raise F.FetchError(f"{acc}: no md5 for {s['file']}")


def sumstats_path(acc: str):
    s = STUDIES[acc]
    return R.fetch_ranged(s["dir"] + s["file"], f"gwas/{acc}/{s['file']}", md5=publisher_md5(acc))


def read_sumstats(path, sep: str, cols: dict) -> tuple[pd.DataFrame, dict]:
    """Return SNP table (chr int 1-22, pos int, p float[, rsid]) and QC counts."""
    use = list(cols.values())
    with gzip.open(path, "rt") as fh:
        df = pd.read_csv(fh, sep=sep, usecols=use, dtype=str, engine="c")
    df = df.rename(columns={v: k for k, v in cols.items()})
    qc = {"rows": int(len(df))}
    chrom = pd.to_numeric(df["chr"].str.replace("chr", "", regex=False), errors="coerce")
    pos = pd.to_numeric(df["pos"], errors="coerce")
    p = pd.to_numeric(df["p"], errors="coerce")
    ok_chr = chrom.between(1, 22)
    ok_p = p.notna() & (p >= 0) & (p <= 1) & pos.notna()
    qc["non_autosomal_or_unparsed_chr"] = int((~ok_chr).sum())
    qc["invalid_p_or_position"] = int((ok_chr & ~ok_p).sum())
    keep = ok_chr & ok_p
    out = pd.DataFrame({"chr": chrom[keep].astype(np.int16), "pos": pos[keep].astype(np.int64),
                        "p": p[keep].astype(float)})
    if "rsid" in df:
        out["rsid"] = df.loc[keep, "rsid"].to_numpy()
    qc["p_below_floor"] = int((out["p"] < P_FLOOR).sum())
    out["p"] = out["p"].clip(lower=P_FLOOR)
    qc["snps_used"] = int(len(out))
    qc["duplicated_chr_pos"] = int(out.duplicated(["chr", "pos"]).sum())
    chi2 = st.chi2.isf(out["p"].to_numpy(), 1)
    qc["mean_chi2"] = float(chi2.mean())
    qc["lambda_gc"] = float(np.median(chi2) / st.chi2.ppf(0.5, 1))
    qc["min_p"] = float(out["p"].min())
    qc["n_p_below_5e-8"] = int((out["p"] < 5e-8).sum())
    return out.sort_values(["chr", "pos"], kind="stable").reset_index(drop=True), qc


# ----------------------------------------------------------------------------- genome build
ENSEMBL_VARIATION = {"GRCh37": "https://grch37.rest.ensembl.org/variation/homo_sapiens",
                     "GRCh38": "https://rest.ensembl.org/variation/homo_sapiens"}


def sentinel_rsids(snps: pd.DataFrame, n: int = 60) -> pd.DataFrame:
    """``n`` evenly spaced rsID rows of a (chr, pos)-sorted SNP table (deterministic)."""
    d = snps[snps["rsid"].astype(str).str.fullmatch(r"rs\d+")]
    idx = np.linspace(0, len(d) - 1, n).round().astype(int)
    return d.iloc[np.unique(idx)][["rsid", "chr", "pos"]].reset_index(drop=True)


def ensembl_positions(rsids: list[str], assembly: str, tag: str) -> dict[str, set]:
    """rsID -> set of (chromosome, start) on ``assembly`` from the Ensembl REST variation endpoint."""
    import json
    p = F.fetch(ENSEMBL_VARIATION[assembly], f"ensembl/variation_{tag}_{assembly}.json", method="POST",
                data=json.dumps({"ids": sorted(rsids)}), retries=8,
                headers={"Content-Type": "application/json", "Accept": "application/json"})
    out: dict[str, set] = {}
    for rid, rec in json.loads(p.read_text()).items():
        for m in rec.get("mappings", []):
            if m.get("assembly_name") == assembly:
                out.setdefault(rid, set()).add((str(m.get("seq_region_name")), int(m.get("start"))))
        for syn in rec.get("synonyms", []):
            if syn in rsids and rid in out:
                out.setdefault(syn, set()).update(out[rid])
    return out


def build_check_rsids(acc: str, snps: pd.DataFrame) -> dict:
    """Fraction of sentinel rsIDs whose file position equals the Ensembl position on GRCh37 / GRCh38."""
    sent = sentinel_rsids(snps)
    res = {"n_sentinel_rsids": int(len(sent))}
    for asm in ("GRCh37", "GRCh38"):
        pos = ensembl_positions(sent["rsid"].tolist(), asm, acc)
        found = sent["rsid"].isin(pos)
        hit = [(str(c), int(q)) in pos.get(r, set()) for r, c, q in zip(sent["rsid"], sent["chr"], sent["pos"])]
        res[f"found_in_ensembl_{asm}"] = int(found.sum())
        res[f"fraction_matching_{asm}"] = float(np.sum(hit) / max(1, found.sum()))
    return res


def position_overlap(a: pd.DataFrame, b: pd.DataFrame) -> dict:
    """Fraction of the (chr, pos) pairs of ``a`` present in ``b``, and the same after shifting ``a`` by 1 kb."""
    ka = a["chr"].to_numpy().astype(np.int64) * 10**10 + a["pos"].to_numpy()
    kb = np.unique(b["chr"].to_numpy().astype(np.int64) * 10**10 + b["pos"].to_numpy())
    return {"fraction_positions_shared": float(np.isin(ka, kb).mean()),
            "fraction_shared_after_1kb_shift": float(np.isin(ka + 1000, kb).mean())}


def top_locus(snps: pd.DataFrame, genes: pd.DataFrame, flank: int = 250_000) -> dict:
    """Most significant SNP and the genes (GRCh37 gene model) within ``flank`` bp of it."""
    i = int(snps["p"].to_numpy().argmin())
    c, q, p = int(snps["chr"].iloc[i]), int(snps["pos"].iloc[i]), float(snps["p"].iloc[i])
    near = genes[(genes["chr"] == c) & (genes["end"] >= q - flank) & (genes["start"] <= q + flank)]
    return {"chr": c, "pos": q, "p": p, "genes_within_250kb_in_grch37_model": sorted(near["symbol"])}


# ----------------------------------------------------------------------------- genes
def gene_model(hgnc: pd.DataFrame, path=EXTERNAL / "gnomad/gnomad.v2.1.1.lof_metrics.by_gene.txt.bgz") -> tuple[pd.DataFrame, dict]:
    """GRCh37 gene coordinates (gnomAD v2.1.1 canonical transcripts) joined to HGNC by Ensembl gene ID."""
    g = pd.read_csv(path, sep="\t", compression="gzip", low_memory=False,
                    usecols=["gene", "gene_id", "gene_type", "chromosome", "start_position", "end_position"])
    info = {"gnomad_rows": int(len(g))}
    g = g.rename(columns={"gene_id": "ensembl_gene_id", "start_position": "start", "end_position": "end",
                          "gene": "gnomad_symbol"})
    g = g.dropna(subset=["ensembl_gene_id", "start", "end"]).drop_duplicates("ensembl_gene_id")
    h = hgnc[hgnc["locus_group"] == "protein-coding gene"][["hgnc_id", "symbol", "ensembl_gene_id"]].dropna()
    m = g.merge(h, on="ensembl_gene_id", how="inner").drop_duplicates("hgnc_id")
    info["mapped_to_hgnc_protein_coding"] = int(len(m))
    m["chr"] = pd.to_numeric(m["chromosome"], errors="coerce")
    m = m[m["chr"].between(1, 22)].copy()
    info["autosomal"] = int(len(m))
    m["chr"] = m["chr"].astype(int)
    m["start"], m["end"] = m["start"].astype(np.int64), m["end"].astype(np.int64)
    in_mhc = (m["chr"] == MHC[0]) & (m["end"] >= MHC[1]) & (m["start"] <= MHC[2])
    info["excluded_extended_mhc"] = int(in_mhc.sum())
    m = m[~in_mhc]
    m["length"] = m["end"] - m["start"] + 1
    info["gene_universe"] = int(len(m))
    cols = ["hgnc_id", "symbol", "ensembl_gene_id", "chr", "start", "end", "length"]
    return m[cols].sort_values(["chr", "start", "hgnc_id"]).reset_index(drop=True), info


def aggregate(snps: pd.DataFrame, genes: pd.DataFrame, window: int = WINDOW, min_snps: int = MIN_SNPS) -> pd.DataFrame:
    """Per gene: number of SNPs in [start - window, end + window], mean chi-square(1) and minimum p."""
    out = genes.copy()
    n = np.zeros(len(genes), dtype=np.int64)
    mean = np.full(len(genes), np.nan)
    minp = np.full(len(genes), np.nan)
    gi = {c: np.flatnonzero(genes["chr"].to_numpy() == c) for c in np.unique(genes["chr"])}
    for c, s in snps.groupby("chr", sort=True):
        idx = gi.get(c)
        if idx is None:
            continue
        pos = s["pos"].to_numpy()
        order = np.argsort(pos, kind="stable")
        pos, p = pos[order], s["p"].to_numpy()[order]
        chi2 = st.chi2.isf(p, 1)
        cs = np.concatenate([[0.0], np.cumsum(chi2)])
        lo = np.searchsorted(pos, genes["start"].to_numpy()[idx] - window, side="left")
        hi = np.searchsorted(pos, genes["end"].to_numpy()[idx] + window, side="right")
        k = hi - lo
        n[idx] = k
        with np.errstate(invalid="ignore", divide="ignore"):
            mean[idx] = np.where(k > 0, (cs[hi] - cs[lo]) / k, np.nan)
        p_ext = np.concatenate([p, [np.inf]])
        pairs = np.column_stack([lo, hi]).ravel()
        mins = np.minimum.reduceat(p_ext, pairs)[::2]
        minp[idx] = np.where(k > 0, mins, np.nan)
    out["n_snps"], out["mean_chi2"], out["min_p"] = n, mean, minp
    out["scored"] = out["n_snps"] >= min_snps
    out.loc[~out["scored"], ["mean_chi2", "min_p"]] = np.nan
    return out


def inverse_normal(x: pd.Series) -> pd.Series:
    """Rank-based inverse normal transform (Blom offsets, average ranks); NaN stays NaN."""
    r = x.rank(method="average")
    n = x.notna().sum()
    return pd.Series(st.norm.ppf((r - 0.375) / (n + 0.25)), index=x.index)


def add_scores(g: pd.DataFrame) -> pd.DataFrame:
    """Add covariates, the SNP-count/length-adjusted min-p statistic and inverse-normal scores (scored genes)."""
    g = g.copy()
    s = g["scored"]
    g["log10_length"] = np.log10(g["length"].astype(float))
    g["log10_n_snps"] = np.where(g["n_snps"] > 0, np.log10(g["n_snps"].clip(lower=1).astype(float)), np.nan)
    g["neglog10_min_p"] = -np.log10(g["min_p"])
    X = np.column_stack([np.ones(s.sum()), g.loc[s, "log10_n_snps"], g.loc[s, "log10_n_snps"] ** 2,
                         g.loc[s, "log10_length"]])
    y = g.loc[s, "neglog10_min_p"].to_numpy()
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    g["minp_adj"] = np.nan
    g.loc[s, "minp_adj"] = y - X @ beta
    g["int_mean_chi2"] = inverse_normal(g["mean_chi2"])
    g["int_minp_adj"] = inverse_normal(g["minp_adj"])
    return g


# ----------------------------------------------------------------------------- tests
def compare_sets(g: pd.DataFrame, in_set: np.ndarray, in_ref: np.ndarray, stat: str,
                 extra_covariates: tuple[str, ...] = (), B: int = B_PERM, seed: int = SEED) -> dict:
    """Competitive comparison of ``stat`` between a gene set and a reference set (both boolean masks over g).

    Returns the one-sided Mann-Whitney p (set greater), the one-sided p of the set indicator in an OLS of the
    inverse-normal score on indicator + log10(length) + log10(n_snps) [+ extras] with HC3 errors, and a
    label-permutation p within quintiles of n_snps.
    """
    ok = g["scored"].to_numpy() & g[stat].notna().to_numpy()
    for c in extra_covariates:
        ok &= g[c].notna().to_numpy()
    a, b = np.asarray(in_set) & ok, np.asarray(in_ref) & ok
    out = {"statistic": stat, "n_set": int(a.sum()), "n_ref": int(b.sum()),
           "n_set_requested": int(np.asarray(in_set).sum()), "n_ref_requested": int(np.asarray(in_ref).sum())}
    if a.sum() < 5 or b.sum() < 5:
        out["status"] = "not assessed (fewer than 5 scored genes in a group)"
        return out
    x, y = g.loc[a, stat].to_numpy(), g.loc[b, stat].to_numpy()
    out.update({"status": "assessed", "median_set": float(np.median(x)), "median_ref": float(np.median(y)),
                "mean_set": float(x.mean()), "mean_ref": float(y.mean())})
    u = st.mannwhitneyu(x, y, alternative="greater")
    out["mannwhitney_u"], out["mannwhitney_p_one_sided"] = float(u.statistic), float(u.pvalue)
    out["auc"] = float(u.statistic / (len(x) * len(y)))
    z = "int_" + stat
    d = g.loc[a | b]
    ind = a[a | b].astype(float)
    covs = ["log10_length", "log10_n_snps", *extra_covariates]
    X = sm.add_constant(np.column_stack([ind] + [d[c].to_numpy(dtype=float) for c in covs]))
    fit = sm.OLS(d[z].to_numpy(), X).fit(cov_type="HC3")
    out["regression_beta"], out["regression_se"] = float(fit.params[1]), float(fit.bse[1])
    out["regression_z"] = float(fit.tvalues[1])
    out["regression_p_one_sided"] = float(st.norm.sf(fit.tvalues[1]))
    out["regression_covariates"] = covs
    # matched permutation: labels shuffled within quintiles of n_snps
    rng = np.random.default_rng(seed)
    strata = pd.qcut(d["n_snps"].rank(method="first"), 5, labels=False).to_numpy()
    zv = d[z].to_numpy()
    n1 = ind.sum()
    obs = zv[ind == 1].mean() - zv[ind == 0].mean()
    tot = zv.sum()
    s1 = np.zeros(B)
    for q in np.unique(strata):
        m = strata == q
        k = int(ind[m].sum())
        if k == 0:
            continue
        vals = zv[m]
        perm = rng.permuted(np.tile(vals, (B, 1)), axis=1)[:, :k]
        s1 += perm.sum(1)
    null = s1 / n1 - (tot - s1) / (len(zv) - n1)
    out["perm_diff_mean_int"] = float(obs)
    out["perm_p_one_sided"] = float((1 + np.sum(null >= obs - 1e-12)) / (B + 1))
    return out


def indicator_z_hc3(z: np.ndarray, C: np.ndarray, IND: np.ndarray) -> np.ndarray:
    """HC3 z-value of each indicator row of ``IND`` in OLS  z ~ C + indicator  (Frisch-Waugh, vectorised).

    ``C`` must contain the constant column.  Equivalent to statsmodels OLS(...).fit(cov_type="HC3").
    """
    Q, _ = np.linalg.qr(C)
    hC = (Q ** 2).sum(1)
    zt = z - Q @ (Q.T @ z)
    IND = np.atleast_2d(IND).astype(float)
    Dt = IND - (IND @ Q) @ Q.T
    dd = (Dt ** 2).sum(1, keepdims=True)
    beta = (Dt @ zt)[:, None] / dd
    e = zt[None, :] - beta * Dt
    h = hC[None, :] + Dt ** 2 / dd
    var = ((Dt ** 2) * e ** 2 / (1.0 - h) ** 2).sum(1, keepdims=True) / dd ** 2
    return (beta / np.sqrt(var)).ravel()


def calibration(g: pd.DataFrame, pool: np.ndarray, size: int, stat: str, n_draws: int = 2000,
                seed: int = SEED, batch: int = 250) -> dict:
    """Type-I error of the regression test: random gene sets of ``size`` drawn from ``pool`` vs the rest."""
    ok = g["scored"].to_numpy() & g[stat].notna().to_numpy() & np.asarray(pool)
    d = g.loc[ok]
    z = d["int_" + stat].to_numpy()
    C = sm.add_constant(d[["log10_length", "log10_n_snps"]].to_numpy(dtype=float))
    rng = np.random.default_rng(seed)
    n = len(d)
    k = min(size, n - 5)
    zs = []
    for start in range(0, n_draws, batch):
        m = min(batch, n_draws - start)
        IND = np.zeros((m, n))
        cols = np.argsort(rng.random((m, n)), axis=1)[:, :k]
        np.put_along_axis(IND, cols, 1.0, axis=1)
        zs.append(indicator_z_hc3(z, C, IND))
    ps = st.norm.sf(np.concatenate(zs))
    return {"statistic": stat, "set_size": int(k), "n_draws": int(n_draws),
            "fraction_p_below_0.05": float((ps < 0.05).mean()), "fraction_p_below_0.01": float((ps < 0.01).mean()),
            "ks_p_uniform": float(st.kstest(ps, "uniform").pvalue)}


def probe_ld_scores(cache=None) -> dict:
    """Try the LDSC project's published LD-score location once and record what happened.

    The outcome is cached in data/processed/ld_score_probe.json so that re-runs are deterministic and offline.
    Nothing is substituted for the LD scores.
    """
    import json
    from . import PROCESSED
    cache = cache or PROCESSED / "ld_score_probe.json"
    if cache.exists():
        return json.loads(cache.read_text())
    try:
        F.fetch(LDSC_URL, "ldsc/eas_ldscores.tar.bz2", retries=2)
        res = {"url": LDSC_URL, "obtained": True}
    except F.FetchError as exc:
        res = {"url": LDSC_URL, "obtained": False, "error": str(exc)[:300]}
    cache.write_text(json.dumps(res, indent=2, sort_keys=True) + "\n")
    return res
