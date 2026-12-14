"""M9 - Regulatory DNA and the allelic-series hypothesis.

Question: do common AIS risk variants lie in regulatory elements of the genes whose rare coding variants cause AMC?
Design, definitions and the single primary test are fixed in CHANGELOG_m9.md section 1 (logged before any GWAS
statistic was read).  Every result is NOT LD-aware: variants are grouped by fixed distance windows only.

``build()``  needs the raw downloads (GWAS summary statistics, ENCODE link files, cCRE registry, fetal atlas, chain
             file) and writes the intermediates ``data/processed/m9_*``.
``run()``    regenerates every file under ``results/m9/`` and ``data/processed/m9_ais_locus_gene_links.parquet``
             from those intermediates and the M0-M6 cache, offline and deterministically.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from . import EXTERNAL, PROCESSED, RESULTS
from . import fetch as F
from . import gwas as G
from . import m0 as M0
from . import m3 as M3
from . import regulatory as RG
from . import stats as S

OUT = RESULTS / "m9"
DESIGN_LOGGED_UTC = "2026-11-29T22:52:26+00:00"
PRIMARY_STUDY = "GCST008789"
ALPHA = 5e-8
ALPHA_SUGGESTIVE = 1e-5
GAP = 500_000
MIN_POSITIVE_GENES, MIN_LOCI, MIN_AMC = 20, 5, 100
MIN_AMC_POSITIVE_S1 = 5
NAMED = {"HGNC:13841": "ADGRG6", "HGNC:30988": "BNC2", "HGNC:16960": "LBX1", "HGNC:1753": "CDH13"}
NAMED_FLANK = 500_000
M3_WINDOW = G.WINDOW
MIN_CHAIN_CONCORDANCE = 0.99
COVARS = ["z_log10_length", "z_expression", "z_log2_n_elements"]
SENTINEL_PAIRS = [("ensembl/variation_GCST006902_GRCh37.json", "ensembl/variation_GCST006902_GRCh38.json"),
                  ("ensembl/variation_GCST90179478_GRCh37.json", "ensembl/variation_GCST90179478_GRCh38.json")]
STUDY_COLS = {"GCST008789": {"rsid": "SNP"}}          # extra column read here (M3 did not need rsIDs for this file)
INTERMEDIATES = ["m9_tissue_set.csv", "m9_links_rE2G.parquet", "m9_links_ABC.parquet", "m9_gwas_variants.parquet",
                 "m9_named_gene_best_variants.csv", "m9_build_report.json"]
LABEL = "not LD-aware (fixed 500 kb distance windows; no clumping, no fine-mapping)"


def _dump(obj, path: Path) -> None:
    path.write_text(json.dumps(obj, indent=2, sort_keys=True, default=M3._json_default, allow_nan=False) + "\n")


def _csv(df: pd.DataFrame, path: Path) -> None:
    df.to_csv(path, index=False, float_format="%.10g", lineterminator="\n")


def _clean(x):
    """NaN / inf -> None for JSON."""
    if isinstance(x, dict):
        return {k: _clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_clean(v) for v in x]
    if isinstance(x, (float, np.floating)):
        return None if not np.isfinite(x) else float(x)
    return x


# ============================================================================= build (needs raw files)
def gene_table() -> tuple[pd.DataFrame, dict]:
    return G.gene_model(M3.load_hgnc_table())


def build_tissue_set() -> pd.DataFrame:
    ts = RG.select_tissue_set(RG.encode_annotations())
    ex = RG.experiment_life_stage(sorted(set("|".join(ts["experiment"]).split("|"))))
    ts = ts.merge(ex, on="experiment", how="left", validate="m:1")
    assert ts["life_stage"].notna().all() and ts["annotation"].is_unique
    return ts


def build_links(ts: pd.DataFrame, model: str, ccre: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    """All thresholded links of the tissue set for one model, autosomes only, with a cCRE-overlap flag."""
    parts = []
    for r in ts.itertuples():
        p = RG.fetch_encode_file(getattr(r, f"{model}_file"), RG.link_file_name(model, getattr(r, f"{model}_file")),
                                 getattr(r, f"{model}_md5"))
        parts.append(RG.read_links(p, model).assign(annotation=r.annotation))
    d = pd.concat(parts, ignore_index=True)
    info = {"rows_in_files": int(len(d)), "rows_without_gene_id": int(d["ensembl_gene_id"].isna().sum())}
    chrom = pd.to_numeric(d["chrom"].str.replace("chr", "", regex=False), errors="coerce")
    keep = chrom.between(1, 22) & d["ensembl_gene_id"].notna()
    info["rows_not_on_autosomes"] = int((~chrom.between(1, 22)).sum())
    d = d[keep].copy()
    d["chrom"] = chrom[keep].astype(np.int8)
    el = d[["chrom", "start", "end"]].drop_duplicates()
    c = ccre[ccre["chrom"].isin([f"chr{i}" for i in range(1, 23)])]
    el["in_ccre"] = RG.intervals_overlapping(el["chrom"].to_numpy(), el["start"], el["end"],
                                             c["chrom"].str[3:].astype(np.int8).to_numpy(), c["start"], c["end"])
    d = d.merge(el, on=["chrom", "start", "end"], how="left", validate="m:1")
    d = d.sort_values(["chrom", "start", "end", "annotation", "ensembl_gene_id"], kind="stable").reset_index(drop=True)
    d["start"], d["end"] = d["start"].astype(np.int32), d["end"].astype(np.int32)
    d["score"] = d["score"].astype(np.float32)
    for col in ("annotation", "element_class", "ensembl_gene_id"):
        d[col] = pd.Categorical(d[col], categories=sorted(d[col].unique()))
    dup = d.duplicated(["annotation", "chrom", "start", "end", "ensembl_gene_id"], keep=False)
    info.update({"rows_with_repeated_element_gene_pair": int(dup.sum()),
                 "ensembl_ids_with_repeated_pairs": int(d.loc[dup, "ensembl_gene_id"].nunique()),
                 "rows_kept": int(len(d)), "distinct_elements": int(len(el)),
                 "distinct_elements_overlapping_ccre": int(el["in_ccre"].sum()),
                 "distinct_target_genes": int(d["ensembl_gene_id"].nunique())})
    cols = ["annotation", "chrom", "start", "end", "element_class", "ensembl_gene_id", "self_promoter", "score",
            "in_ccre"]
    return d[cols], info


def write_links(d: pd.DataFrame, path: Path) -> None:
    """Compact Parquet (delta-encoded coordinates, byte-stream-split scores, zstd)."""
    import pyarrow as pa
    import pyarrow.parquet as pq
    pq.write_table(pa.Table.from_pandas(d, preserve_index=False), path, compression="zstd", compression_level=19,
                   use_dictionary=["annotation", "element_class", "ensembl_gene_id"],
                   column_encoding={"start": "DELTA_BINARY_PACKED", "end": "DELTA_BINARY_PACKED",
                                    "score": "BYTE_STREAM_SPLIT"})


def in_mhc(chrom: np.ndarray, pos: np.ndarray) -> np.ndarray:
    return (np.asarray(chrom) == G.MHC[0]) & (np.asarray(pos) >= G.MHC[1]) & (np.asarray(pos) <= G.MHC[2])


def atlas_flags(chrom: np.ndarray, pos: np.ndarray, master: pd.DataFrame, spec: pd.DataFrame) -> pd.DataFrame:
    """Per variant (GRCh37): fetal-atlas master site containing it, and muscle-lineage cell types for which
    that site is among the top 10,000 specific sites."""
    cname = np.array([f"chr{int(c)}" for c in chrom], dtype=object)
    out = pd.DataFrame({"atlas_site": [""] * len(pos), "atlas_muscle_cell_types": [""] * len(pos)})
    pi, ii = RG.points_in_intervals(cname, pos, master["chrom"].to_numpy(), master["start"], master["end"])
    site = pd.Series(master["peak"].to_numpy()[ii]).groupby(pi).agg(lambda s: ";".join(sorted(s)))
    out.loc[site.index, "atlas_site"] = site.to_numpy()
    sm = spec[spec["cell_type"].map(RG.is_muscle_lineage)]
    pi, ii = RG.points_in_intervals(cname, pos, sm["chrom"].to_numpy(), sm["start"], sm["end"])
    ct = pd.Series(sm["cell_type"].to_numpy()[ii]).groupby(pi).agg(lambda s: ";".join(sorted(set(s))))
    out.loc[ct.index, "atlas_muscle_cell_types"] = ct.to_numpy()
    return out


def collapse_variants(snps: pd.DataFrame) -> pd.DataFrame:
    """One row per (chr, pos): the smallest p (ties: first in file order)."""
    return (snps.sort_values(["chr", "pos", "p"], kind="stable").drop_duplicates(["chr", "pos"])
                .reset_index(drop=True))


def build_gwas(chain: RG.Chain, genes: pd.DataFrame, master: pd.DataFrame, spec: pd.DataFrame):
    """Read the three summary-statistic files; lift every variant; keep p < 1e-5 outside the MHC."""
    kept, best, report = [], [], {}
    named = genes[genes["hgnc_id"].isin(NAMED)]
    for acc, s in G.STUDIES.items():
        path = G.sumstats_path(acc)
        snps, qc = G.read_sumstats(path, s["sep"], {**s["cols"], **STUDY_COLS.get(acc, {})})
        n0 = len(snps)
        snps = collapse_variants(snps)
        chrom, pos, p = snps["chr"].to_numpy(), snps["pos"].to_numpy(), snps["p"].to_numpy()
        mhc = in_mhc(chrom, pos)
        pos38, status = RG.lift_table(chain, chrom, pos)

        def counts(mask):
            return {RG.LIFT_STATUS[k]: int((status[mask] == k).sum()) for k in RG.LIFT_STATUS} | {"n": int(mask.sum())}

        man = F._load_manifest()[f"gwas/{acc}/{s['file']}"]
        report[acc] = {
            "role": s["role"], "pmid": s["pmid"], "p_column": s["p_note"],
            "source": {k: man.get(k) for k in ("url", "sha256", "md5", "md5_verified_against_publisher", "bytes")},
            "rows_after_read_sumstats": int(n0), "duplicate_positions_collapsed": int(n0 - len(snps)),
            "variants": int(len(snps)), "variants_in_extended_mhc": int(mhc.sum()),
            "n_p_below_5e-8": int((p < ALPHA).sum()), "n_p_below_5e-8_outside_mhc": int(((p < ALPHA) & ~mhc).sum()),
            "n_p_below_1e-5_outside_mhc": int(((p < ALPHA_SUGGESTIVE) & ~mhc).sum()),
            "min_p": float(p.min()), "lambda_gc": qc["lambda_gc"],
            "liftover": {"all_variants": counts(np.ones(len(p), bool)),
                         "p_below_1e-5_outside_mhc": counts((p < ALPHA_SUGGESTIVE) & ~mhc),
                         "p_below_5e-8_outside_mhc": counts((p < ALPHA) & ~mhc)}}
        k = (p < ALPHA_SUGGESTIVE) & ~mhc
        v = pd.DataFrame({"study": acc, "chr": chrom[k].astype(np.int8), "pos_grch37": pos[k],
                          "rsid": snps["rsid"].to_numpy()[k] if "rsid" in snps else None, "p": p[k],
                          "pos_grch38": pos38[k], "lift_status": [RG.LIFT_STATUS[int(x)] for x in status[k]]})
        v = pd.concat([v, atlas_flags(v["chr"].to_numpy(), v["pos_grch37"].to_numpy(), master, spec)], axis=1)
        kept.append(v)
        for g in named.itertuples():
            w = (chrom == g.chr) & (pos >= g.start - NAMED_FLANK) & (pos <= g.end + NAMED_FLANK)
            row = {"study": acc, "hgnc_id": g.hgnc_id, "n_variants_in_window": int(w.sum())}
            if w.any():
                i = np.flatnonzero(w)[np.lexsort((pos[w], p[w]))[0]]
                row.update({"best_pos_grch37": int(pos[i]), "best_p": float(p[i]),
                            "best_rsid": snps["rsid"].iloc[i] if "rsid" in snps else None,
                            "best_pos_grch38": int(pos38[i]), "best_lift_status": RG.LIFT_STATUS[int(status[i])]})
            best.append(row)
    v = pd.concat(kept, ignore_index=True)
    v["rsid"] = v["rsid"].astype("string")
    return v, pd.DataFrame(best), report


def build() -> dict:
    """Download (or reuse) the raw files and write data/processed/m9_* (needs network or a complete raw cache)."""
    genes, _ = gene_table()
    ts = build_tissue_set()
    _csv(ts, PROCESSED / "m9_tissue_set.csv")
    ccre_path = RG.fetch_encode_file(RG.CCRE_FILE["accession"], f"encode/ccre/{RG.CCRE_FILE['accession']}.bed.gz",
                                     RG.CCRE_FILE["md5"])
    ccre = RG.read_ccres(ccre_path)
    report = {"label": LABEL, "tissue_set": {"annotations": int(len(ts)),
                                             "by_tissue_group": ts["tissue_group"].value_counts().sort_index().to_dict(),
                                             "by_life_stage": ts["life_stage"].value_counts().sort_index().to_dict()},
              "ccre": {"file": RG.CCRE_FILE["accession"], "annotation": RG.CCRE_FILE["annotation"],
                       "elements": int(len(ccre))}, "links": {}}
    for model in RG.LINK_MODELS:
        d, info = build_links(ts, model, ccre)
        write_links(d, PROCESSED / f"m9_links_{model}.parquet")
        report["links"][model] = info
    chain_path = F.fetch(RG.CHAIN_URL, RG.CHAIN_NAME)
    chain = RG.Chain(chain_path)
    man = F._load_manifest()
    report["chain"] = {"url": RG.CHAIN_URL, "sha256": man[RG.CHAIN_NAME]["sha256"], "blocks": chain.n_blocks,
                       "overlapping_source_blocks": chain.source_overlaps(),
                       "verification": RG.verify_chain(chain, [(EXTERNAL / a, EXTERNAL / b) for a, b in SENTINEL_PAIRS])}
    atlas = {k: F.fetch(RG.GEO_ATLAS + v, f"geo/GSE149683/{v}") for k, v in RG.ATLAS_FILES.items()}
    master, spec = RG.read_atlas(atlas["master"], atlas["specificity"])
    report["fetal_atlas"] = {"master_sites": int(len(master)),
                             "cell_types": sorted(spec["cell_type"].unique()),
                             "muscle_lineage_cell_types": sorted(c for c in spec["cell_type"].unique()
                                                                 if RG.is_muscle_lineage(c))}
    v, best, greport = build_gwas(chain, genes, master, spec)
    v.to_parquet(PROCESSED / "m9_gwas_variants.parquet", index=False, compression="zstd")
    _csv(best, PROCESSED / "m9_named_gene_best_variants.csv")
    report["gwas"] = greport
    _dump(report, PROCESSED / "m9_build_report.json")
    return report


# ============================================================================= analysis helpers
def expression_level(path=EXTERNAL / "gtex/GTEx_v8_gene_median_tpm.gct.gz") -> pd.DataFrame:
    """Mean over the 54 GTEx v8 tissues of log2(TPM + 1), per Ensembl gene (ID handling as in M0)."""
    df = pd.read_csv(path, sep="\t", skiprows=2)
    df["ensembl_gene_id"] = df["Name"].str.split(".").str[0]
    df = df[~df["Name"].str.contains("_PAR_Y")].drop_duplicates("ensembl_gene_id")
    tissues = [c for c in df.columns if c not in ("Name", "Description", "ensembl_gene_id")]
    return pd.DataFrame({"ensembl_gene_id": df["ensembl_gene_id"].to_numpy(),
                         "expression": np.log2(df[tissues].to_numpy(float) + 1.0).mean(axis=1)})


def zscore(x: pd.Series) -> pd.Series:
    return (x - x.mean()) / x.std(ddof=0)


def linked_element_counts(links: pd.DataFrame) -> pd.Series:
    """Per target gene: number of union elements (overlapping elements merged across biosamples) linked to it."""
    union = RG.merge_intervals(links["chrom"].to_numpy(), links["start"].to_numpy(), links["end"].to_numpy())
    u = RG.assign_union(union, links["chrom"].to_numpy(), links["start"].to_numpy())
    assert (u >= 0).all()
    d = pd.DataFrame({"g": links["ensembl_gene_id"].astype(str).to_numpy(), "u": u}).drop_duplicates()
    return d.groupby("g").size()


def universe_table(links: pd.DataFrame, genes: pd.DataFrame, expr: pd.DataFrame, amc: set) -> tuple[pd.DataFrame, dict]:
    """Universe U: gene-model genes with >= 1 link and an expression value; covariates z-scored within U."""
    n = linked_element_counts(links)
    g = genes.merge(n.rename("n_elements"), left_on="ensembl_gene_id", right_index=True, how="left")
    g = g.merge(expr, on="ensembl_gene_id", how="left")
    info = {"gene_model_genes": int(len(genes)), "link_target_genes": int(len(n)),
            "link_target_genes_in_gene_model": int(g["n_elements"].notna().sum()),
            "linked_without_expression": int((g["n_elements"].notna() & g["expression"].isna()).sum())}
    u = g[g["n_elements"].notna() & g["expression"].notna()].copy()
    u["n_elements"] = u["n_elements"].astype(int)
    u["amc"] = u["hgnc_id"].isin(amc).astype(float)
    u["z_log10_length"] = zscore(np.log10(u["length"].astype(float)))
    u["z_expression"] = zscore(u["expression"])
    u["z_log2_n_elements"] = zscore(np.log2(u["n_elements"].astype(float)))
    info.update({"universe": int(len(u)), "amc_in_universe": int(u["amc"].sum())})
    return u.sort_values(["chr", "start", "hgnc_id"], kind="stable").reset_index(drop=True), info


def variant_link_hits(variants: pd.DataFrame, links: pd.DataFrame) -> pd.DataFrame:
    """All (variant, link) pairs where the lifted variant lies in the link's element.  ``variants`` needs
    chr, pos_grch38 and lift_status; returns the variant row index ``v`` plus the link columns."""
    ok = variants[variants["lift_status"] == "lifted"]
    pts = ok[["chr", "pos_grch38"]].drop_duplicates().reset_index(drop=True)
    el = links[["chrom", "start", "end"]].drop_duplicates().reset_index(drop=True)
    pi, ei = RG.points_in_intervals(pts["chr"].to_numpy(), pts["pos_grch38"].to_numpy(), el["chrom"].to_numpy(),
                                    el["start"].to_numpy(), el["end"].to_numpy())
    pairs = pd.DataFrame({"chr": pts["chr"].to_numpy()[pi], "pos_grch38": pts["pos_grch38"].to_numpy()[pi],
                          "chrom": el["chrom"].to_numpy()[ei], "start": el["start"].to_numpy()[ei],
                          "end": el["end"].to_numpy()[ei]})
    pairs = pairs.merge(links, on=["chrom", "start", "end"], how="inner")
    v = ok[["chr", "pos_grch38"]].reset_index().rename(columns={"index": "v"})
    out = v.merge(pairs, on=["chr", "pos_grch38"], how="inner").drop(columns=["chrom"])
    for col in ("annotation", "element_class", "ensembl_gene_id"):
        out[col] = out[col].astype(str)
    return out.sort_values(["v", "start", "end", "annotation", "ensembl_gene_id"], kind="stable").reset_index(drop=True)


def add_loci(variants: pd.DataFrame, alpha: float, column: str) -> pd.DataFrame:
    """Add a locus identifier (fixed-gap single linkage within study) for variants with p < alpha; '' otherwise."""
    variants = variants.copy()
    variants[column] = ""
    for acc, d in variants[variants["p"] < alpha].groupby("study", sort=True):
        lid = RG.distance_loci(d["chr"].to_numpy(), d["pos_grch37"].to_numpy(), GAP)
        span = d.assign(l=lid).groupby("l").agg(c=("chr", "first"), a=("pos_grch37", "min"), b=("pos_grch37", "max"))
        names = {i: f"{acc}:chr{int(r.c)}:{int(r.a)}-{int(r.b)}" for i, r in span.iterrows()}
        variants.loc[d.index, column] = [names[i] for i in lid]
    return variants


def enrichment(u: pd.DataFrame, y: np.ndarray, covars: list[str], n_loci: int) -> dict:
    """Firth logistic y ~ AMC (+ covariates): counts, unadjusted and adjusted odds ratio, Wald CI, PLRT p."""
    y = np.asarray(y, float)
    a = u["amc"].to_numpy(float)
    out = {"n_total": int(len(u)), "n_amc": int(a.sum()), "n_other": int((1 - a).sum()), "n_positive": int(y.sum()),
           "n_amc_positive": int((a * y).sum()), "n_other_positive": int(((1 - a) * y).sum()), "n_loci": int(n_loci)}
    out["assessable"] = bool(out["n_positive"] >= MIN_POSITIVE_GENES and n_loci >= MIN_LOCI and out["n_amc"] >= MIN_AMC)
    reasons = []
    if out["n_positive"] < MIN_POSITIVE_GENES:
        reasons.append(f"{out['n_positive']} genes with y = 1 (minimum {MIN_POSITIVE_GENES})")
    if n_loci < MIN_LOCI:
        reasons.append(f"{n_loci} contributing loci (minimum {MIN_LOCI})")
    if out["n_amc"] < MIN_AMC:
        reasons.append(f"{out['n_amc']} AMC genes in the universe (minimum {MIN_AMC})")
    out["reason_if_not_assessable"] = "; ".join(reasons)
    nan = float("nan")
    b_, c_, d_ = out["n_amc"] - out["n_amc_positive"], out["n_other_positive"], out["n_other"] - out["n_other_positive"]
    out["or_crude"] = (out["n_amc_positive"] * d_) / (b_ * c_) if b_ * c_ > 0 else nan
    for tag in ("unadj", "adj"):
        out.update({f"or_{tag}": nan, f"or_{tag}_ci_low": nan, f"or_{tag}_ci_high": nan, f"p_{tag}": nan})
    if 0 < y.sum() < len(y) and 0 < a.sum() < len(a):
        X0 = pd.DataFrame({"const": 1.0, "amc": a})
        X1 = X0.assign(**{c: u[c].to_numpy(float) for c in covars})
        for tag, X in (("unadj", X0), ("adj", X1)):
            r = S.firth_logistic(X, y, test=["amc"]).set_index("term").loc["amc"]
            out.update({f"or_{tag}": float(np.exp(r["beta"])), f"or_{tag}_ci_low": float(np.exp(r["ci_low"])),
                        f"or_{tag}_ci_high": float(np.exp(r["ci_high"])), f"p_{tag}": float(r["p_plrt"])})
    return out


def circular_shift_test(u: pd.DataFrame, y: np.ndarray, covars: list[str]) -> dict:
    """S9: score statistic T = sum_AMC (y - p_hat) with p_hat from the covariate-only Firth model; null from all
    circular shifts of the AMC labels along the genomic order of ``u`` (rows must be in genomic order)."""
    y = np.asarray(y, float)
    a = u["amc"].to_numpy(float)
    X = pd.DataFrame({"const": 1.0, **{c: u[c].to_numpy(float) for c in covars}})
    fit = S.firth_logistic(X, y, test=[])
    p_hat = 1.0 / (1.0 + np.exp(-(X.to_numpy(float) @ fit["beta"].to_numpy(float))))
    T = shift_statistics(a, y - p_hat)
    n = len(a)
    ge = int((T[1:] >= T[0] - 1e-9).sum())
    return {"statistic": float(T[0]), "n_shifts": int(n - 1), "n_shifts_ge_observed": ge,
            "p_one_sided": float((1 + ge) / n), "null_mean": float(T[1:].mean()), "null_sd": float(T[1:].std(ddof=0))}


def shift_statistics(a: np.ndarray, r: np.ndarray) -> np.ndarray:
    """T[k] = sum_i a[(i - k) mod n] * r[i] for k = 0 .. n-1 (k = 0 is the observed labelling), by FFT."""
    n = len(a)
    return np.fft.irfft(np.fft.rfft(r) * np.conj(np.fft.rfft(a)), n)


def nearest_gene_table(variants: pd.DataFrame, genes: pd.DataFrame) -> pd.DataFrame:
    """Nearest gene-model gene(s) of each variant (GRCh37 gene bodies)."""
    vi, gi, d = RG.nearest_genes(variants["chr"].to_numpy(), variants["pos_grch37"].to_numpy(), genes)
    return pd.DataFrame({"v": variants.index.to_numpy()[vi], "hgnc_id": genes["hgnc_id"].to_numpy()[gi],
                         "distance": d})


def genes_within_window(variants: pd.DataFrame, genes: pd.DataFrame, window: int) -> pd.DataFrame:
    """(variant, gene) pairs where the variant lies within the gene body +/- ``window`` bp (GRCh37)."""
    pi, ii = RG.points_in_intervals(variants["chr"].to_numpy(), variants["pos_grch37"].to_numpy(),
                                    genes["chr"].to_numpy(), genes["start"].to_numpy() - window - 1,
                                    genes["end"].to_numpy() + window)
    return pd.DataFrame({"v": variants.index.to_numpy()[pi], "hgnc_id": genes["hgnc_id"].to_numpy()[ii]})


# ============================================================================= run (offline, deterministic)
def load_intermediates(processed: Path) -> dict:
    missing = [f for f in INTERMEDIATES if not (processed / f).exists()]
    if missing:
        raise FileNotFoundError(f"M9 intermediates missing ({missing}); run amc_sc.m9.build() with the raw files")
    return {"tissue": pd.read_csv(processed / "m9_tissue_set.csv"),
            "links": {m: pd.read_parquet(processed / f"m9_links_{m}.parquet") for m in RG.LINK_MODELS},
            "variants": pd.read_parquet(processed / "m9_gwas_variants.parquet"),
            "best": pd.read_csv(processed / "m9_named_gene_best_variants.csv"),
            "report": json.loads((processed / "m9_build_report.json").read_text())}


def _join(values) -> str:
    return ";".join(sorted({str(v) for v in values if v is not None and str(v) != ""}))


def run(out: Path | str = OUT, processed: Path | str = PROCESSED, links_out: Path | str | None = None) -> dict:
    out, processed = Path(out), Path(processed)
    out.mkdir(parents=True, exist_ok=True)
    links_out = Path(links_out) if links_out is not None else PROCESSED / "m9_ais_locus_gene_links.parquet"
    I = load_intermediates(processed)
    ts, report = I["tissue"], I["report"]
    genes, ginfo = gene_table()
    harm = pd.read_parquet(PROCESSED / "harmonized_gene_sets.parquet")
    cov = pd.read_parquet(PROCESSED / "gene_covariates.parquet")
    expr = expression_level()
    amc = set(harm.loc[harm["in_A"], "hgnc_id"])
    part = harm.set_index("hgnc_id")["partition"]
    sym = genes.set_index("hgnc_id")["symbol"]
    ens2hgnc = genes.set_index("ensembl_gene_id")["hgnc_id"]
    embryonic = set(ts.loc[ts["life_stage"] == "embryonic", "annotation"])
    tgroup = ts.set_index("annotation")["tissue_group"]

    chain_ok = (report["chain"]["verification"]["concordance"] or 0) >= MIN_CHAIN_CONCORDANCE

    # ---- variants, loci, hits
    V = I["variants"].reset_index(drop=True)
    V = add_loci(V, ALPHA, "locus_gws")
    V = add_loci(V, ALPHA_SUGGESTIVE, "locus_suggestive")
    hits = {}
    for m, L in I["links"].items():
        h = variant_link_hits(V, L)
        h["hgnc_id"] = h["ensembl_gene_id"].map(ens2hgnc)
        h["study"], h["p"] = V["study"].to_numpy()[h["v"]], V["p"].to_numpy()[h["v"]]
        h["embryonic"] = h["annotation"].isin(embryonic)
        hits[m] = h
    nearest = nearest_gene_table(V, genes)
    in_element = {m: np.isin(np.arange(len(V)), hits[m]["v"].unique()) for m in hits}

    # ---- universes
    def subset(L, name):
        if name == "all":
            return L
        if name == "ccre":
            return L[L["in_ccre"]]
        if name == "distal":
            return L[L["element_class"].astype(str) != "promoter"]
        if name == "embryonic":
            return L[L["annotation"].astype(str).isin(embryonic)]
        raise ValueError(name)

    def hit_filter(h, name):
        return {"all": np.ones(len(h), bool), "ccre": h["in_ccre"].to_numpy(),
                "distal": (h["element_class"] != "promoter").to_numpy(), "embryonic": h["embryonic"].to_numpy()}[name]

    universes, uinfo = {}, {}
    for m, name in (("rE2G", "all"), ("ABC", "all"), ("rE2G", "ccre"), ("rE2G", "distal"), ("rE2G", "embryonic")):
        universes[(m, name)], uinfo[f"{m}|{name}"] = universe_table(subset(I["links"][m], name), genes, expr, amc)

    def outcome(u, m, name, study, alpha):
        h = hits[m]
        k = (h["study"] == study).to_numpy() & (h["p"] < alpha).to_numpy() & hit_filter(h, name) \
            & h["hgnc_id"].isin(set(u["hgnc_id"])).to_numpy()
        pos = set(h.loc[k, "hgnc_id"])
        col = "locus_gws" if alpha == ALPHA else "locus_suggestive"
        n_loci = V.loc[h.loc[k, "v"].unique(), col].nunique()
        return u["hgnc_id"].isin(pos).to_numpy().astype(float), int(n_loci)

    rows = []

    def add(analysis, description, u, y, n_loci, study, alpha, source, element_filter, covars=COVARS, extra=None):
        r = {"analysis": analysis, "description": description, "study": study, "alpha": alpha,
             "link_source": source, "element_filter": element_filter, "covariates": "+".join(covars),
             **enrichment(u, y, covars, n_loci), "ld_label": LABEL}
        r.update(extra or {})
        rows.append(r)
        return r

    U = universes[("rE2G", "all")]
    y_primary, loci_primary = outcome(U, "rE2G", "all", PRIMARY_STUDY, ALPHA)
    prim = add("primary", "AMC genes among genes linked (ENCODE-rE2G, tissue set) to an element containing a "
               "p < 5e-8 variant", U, y_primary, loci_primary, PRIMARY_STUDY, ALPHA, "rE2G", "all")
    for acc in G.STUDIES:
        if acc == PRIMARY_STUDY:
            continue
        y, nl = outcome(U, "rE2G", "all", acc, ALPHA)
        add("S2", f"primary model in secondary GWAS {acc}", U, y, nl, acc, ALPHA, "rE2G", "all")
    # S3 nearest gene
    for acc in G.STUDIES:
        vg = V[(V["study"] == acc) & (V["p"] < ALPHA)]
        va = vg[in_element["rE2G"][vg.index]]
        ng = set(nearest.loc[nearest["v"].isin(va.index), "hgnc_id"])
        add("S3a", "nearest gene of p < 5e-8 variants that lie in a tissue-set element", U,
            U["hgnc_id"].isin(ng).to_numpy().astype(float), va["locus_gws"].nunique(), acc, ALPHA,
            "nearest gene (elements: rE2G)", "all")
        allg = genes.merge(expr, on="ensembl_gene_id", how="inner").sort_values(["chr", "start", "hgnc_id"],
                                                                                kind="stable").reset_index(drop=True)
        allg["amc"] = allg["hgnc_id"].isin(amc).astype(float)
        allg["z_log10_length"] = zscore(np.log10(allg["length"].astype(float)))
        allg["z_expression"] = zscore(allg["expression"])
        ng = set(nearest.loc[nearest["v"].isin(vg.index), "hgnc_id"])
        add("S3b", "nearest gene of every p < 5e-8 variant (no element requirement); all gene-model genes", allg,
            allg["hgnc_id"].isin(ng).to_numpy().astype(float), vg["locus_gws"].nunique(), acc, ALPHA,
            "nearest gene (no elements)", "none", covars=["z_log10_length", "z_expression"])
    y, nl = outcome(U, "rE2G", "all", PRIMARY_STUDY, ALPHA_SUGGESTIVE)
    add("S4", "suggestive threshold p < 1e-5", U, y, nl, PRIMARY_STUDY, ALPHA_SUGGESTIVE, "rE2G", "all")
    keep = ~U["hgnc_id"].map(part).eq("scoliosis_only").to_numpy()
    U5 = U[keep].reset_index(drop=True)
    for c, raw in (("z_log10_length", np.log10(U5["length"].astype(float))), ("z_expression", U5["expression"]),
                   ("z_log2_n_elements", np.log2(U5["n_elements"].astype(float)))):
        U5[c] = zscore(raw)
    y5, nl5 = outcome(U5, "rE2G", "all", PRIMARY_STUDY, ALPHA)
    add("S5", "comparison group without the scoliosis-only list genes", U5, y5, nl5, PRIMARY_STUDY, ALPHA, "rE2G",
        "all")
    for tag, m, name, desc in (("S6", "ABC", "all", "link source: ENCODE activity-by-contact thresholded links"),
                               ("S7a", "rE2G", "ccre", "elements overlapping an ENCODE cCRE"),
                               ("S7b", "rE2G", "distal", "elements of class other than promoter"),
                               ("S8", "rE2G", "embryonic", "biosamples with ENCODE life stage embryonic only")):
        u = universes[(m, name)]
        y, nl = outcome(u, m, name, PRIMARY_STUDY, ALPHA)
        add(tag, desc, u, y, nl, PRIMARY_STUDY, ALPHA, m, name)
    sec = pd.DataFrame(rows)
    _csv(sec, out / "secondary_tests.csv")

    # ---- S9 circular shift (primary configuration; also for the two secondary studies)
    s9 = {"label": LABEL, "description": "score statistic of the primary model under circular shifts of the AMC "
          "labels along genomic order (chromosome, start) of the universe; one-sided"}
    for acc in G.STUDIES:
        y, _ = outcome(U, "rE2G", "all", acc, ALPHA)
        s9[acc] = circular_shift_test(U, y, COVARS) if 0 < y.sum() < len(y) else None
    y4, _ = outcome(U, "rE2G", "all", PRIMARY_STUDY, ALPHA_SUGGESTIVE)
    s9["post_hoc_S4_suggestive_threshold"] = {
        "note": "POST HOC, exploratory: added after the secondary results had been seen, because S4 was nominally "
                "significant; same statistic with y defined at p < 1e-5 in the primary study",
        **circular_shift_test(U, y4, COVARS)} if 0 < y4.sum() < len(y4) else None
    _dump(_clean(s9), out / "s9_circular_shift.json")

    # ---- S1 intersection vs AMC-only among AMC genes of U (M0 covariates, as M0)
    s1 = []
    d = M0.design(cov[cov["in_A"] & cov["hgnc_id"].isin(set(U["hgnc_id"]))])
    n_amc_u = int(U["amc"].sum())
    for acc in G.STUDIES:
        yy, _ = outcome(U, "rE2G", "all", acc, ALPHA)
        pos = set(U.loc[yy == 1, "hgnc_id"])
        x = d["hgnc_id"].isin(pos).to_numpy().astype(float)
        yS = d["in_S"].to_numpy(float)
        allA = U[U["amc"] == 1]
        row = {"analysis": "S1", "study": acc, "alpha": ALPHA, "n_amc_in_universe": n_amc_u,
               "n_amc_linked": int(allA["hgnc_id"].isin(pos).sum()),
               "n_intersection_linked": int((allA["hgnc_id"].isin(pos) & allA["hgnc_id"].map(part).eq("amc_sc_intersection")).sum()),
               "n_amc_only_linked": int((allA["hgnc_id"].isin(pos) & allA["hgnc_id"].map(part).eq("amc_only")).sum()),
               "n_complete_cases": int(len(d)), "n_linked_complete_cases": int(x.sum()),
               "linked_genes": _join(sym.reindex(sorted(pos & set(allA["hgnc_id"]))).tolist()),
               "status": "assessed", "ld_label": LABEL}
        if x.sum() >= MIN_AMC_POSITIVE_S1 and 0 < yS[x == 1].sum() + yS[x == 0].sum() < len(yS):
            c = M0.contrast_one(d, yS, x)
            row.update({k: c[k] for k in ("n_cat_intersection", "n_cat_amc_only", "or_naive", "or_naive_ci_low",
                                          "or_naive_ci_high", "p_naive", "or_adj", "or_adj_ci_low",
                                          "or_adj_ci_high", "p_adj")})
        else:
            row["status"] = f"not assessable: {int(x.sum())} linked AMC genes with complete covariates (minimum {MIN_AMC_POSITIVE_S1})"
        s1.append(row)
    s1 = pd.DataFrame(s1)
    _csv(s1, out / "s1_intersection_vs_amc_only.csv")

    # ---- gene-level table of the primary universe
    gl = U[["hgnc_id", "symbol", "ensembl_gene_id", "chr", "start", "end", "length", "expression", "n_elements",
            "amc"] + COVARS].copy()
    gl["partition"] = gl["hgnc_id"].map(part).fillna("background")
    for acc in G.STUDIES:
        gl[f"y_{acc}"] = outcome(U, "rE2G", "all", acc, ALPHA)[0].astype(int)
    gl[f"y_{PRIMARY_STUDY}_suggestive"] = outcome(U, "rE2G", "all", PRIMARY_STUDY, ALPHA_SUGGESTIVE)[0].astype(int)
    gl["amc"] = gl["amc"].astype(int)
    gl.to_parquet(out / "gene_level_table.parquet", index=False)

    # ---- reusable link table (both link sources, all three studies, p < 1e-5)
    frames = []
    for m, h in hits.items():
        v = V.loc[h["v"].to_numpy()].reset_index(drop=True)
        frames.append(pd.DataFrame({
            "gwas_accession": v["study"], "locus_id_gws": v["locus_gws"], "locus_id_suggestive": v["locus_suggestive"],
            "chr": v["chr"].astype(np.int8), "pos_grch37": v["pos_grch37"], "pos_grch38": v["pos_grch38"],
            "rsid": v["rsid"], "p": v["p"], "genome_wide_significant": v["p"] < ALPHA,
            "element_grch38": "chr" + v["chr"].astype(str) + ":" + h["start"].astype(str) + "-" + h["end"].astype(str),
            "element_start_grch38": h["start"].to_numpy(), "element_end_grch38": h["end"].to_numpy(),
            "element_class": h["element_class"].to_numpy(), "element_overlaps_ccre": h["in_ccre"].to_numpy(),
            "encode_annotation": h["annotation"].to_numpy(),
            "biosample_term": h["annotation"].map(ts.set_index("annotation")["term"]).to_numpy(),
            "tissue_group": h["annotation"].map(tgroup).to_numpy(),
            "life_stage": h["annotation"].map(ts.set_index("annotation")["life_stage"]).to_numpy(),
            "link_source": m, "link_score": h["score"].to_numpy().astype(np.float32),
            "self_promoter": h["self_promoter"].to_numpy(),
            "ensembl_gene_id": h["ensembl_gene_id"].to_numpy(), "hgnc_id": h["hgnc_id"].to_numpy(),
            "in_gene_model": h["hgnc_id"].notna().to_numpy(),
            "partition": h["hgnc_id"].map(part).fillna("background").where(h["hgnc_id"].notna(), None).to_numpy(),
            "fetal_atlas_site": v["atlas_site"], "fetal_atlas_muscle_cell_types": v["atlas_muscle_cell_types"],
            "ld_label": LABEL}))
    reusable = pd.concat(frames, ignore_index=True).sort_values(
        ["gwas_accession", "chr", "pos_grch37", "link_source", "element_start_grch38", "encode_annotation",
         "ensembl_gene_id"], kind="stable").reset_index(drop=True)
    reusable.to_parquet(links_out, index=False, compression="zstd")

    # ---- per-locus tables (S10)
    Vg = V[V["p"] < ALPHA]
    within = genes_within_window(Vg, genes, M3_WINDOW)
    near_g = nearest[nearest["v"].isin(Vg.index)]
    list_ids = set(harm["hgnc_id"])
    loc_rows, list_rows = [], []
    for (acc, lid), d in Vg.groupby(["study", "locus_gws"], sort=True):
        idx = set(d.index)
        lead = d.sort_values(["p", "pos_grch37"], kind="stable").iloc[0]
        ev = {}
        row = {"study": acc, "locus_id": lid, "chr": int(lead["chr"]), "start_grch37": int(d["pos_grch37"].min()),
               "end_grch37": int(d["pos_grch37"].max()), "n_variants": int(len(d)),
               "n_variants_lift_failed": int((d["lift_status"] != "lifted").sum()),
               "lead_pos_grch37": int(lead["pos_grch37"]), "lead_pos_grch38": int(lead["pos_grch38"]),
               "lead_rsid": lead["rsid"] if isinstance(lead["rsid"], str) else "", "lead_p": float(lead["p"]),
               "n_variants_in_fetal_atlas_site": int((d["atlas_site"] != "").sum()),
               "n_variants_in_muscle_specific_atlas_site": int((d["atlas_muscle_cell_types"] != "").sum())}
        for m, h in hits.items():
            hh = h[h["v"].isin(idx)]
            row[f"n_variants_in_{m}_element"] = int(hh["v"].nunique())
            row[f"n_{m}_elements_with_variant"] = int(len(RG.merge_intervals(np.zeros(len(hh), int), hh["start"], hh["end"])))
            row[f"{m}_tissue_groups"] = _join(hh["annotation"].map(tgroup))
            row[f"{m}_n_annotations"] = int(hh["annotation"].nunique())
            hg = hh[hh["hgnc_id"].notna()]
            row[f"{m}_linked_genes"] = _join(hg["hgnc_id"].map(sym))
            row[f"{m}_linked_targets_outside_gene_model"] = int(hh.loc[hh["hgnc_id"].isna(), "ensembl_gene_id"].nunique())
            for g, x in hg.groupby("hgnc_id"):
                e = ev.setdefault(g, {})
                e[f"linked_{m}"] = True
                e[f"{m}_n_elements_with_variant"] = int(len(RG.merge_intervals(np.zeros(len(x), int), x["start"], x["end"])))
                e[f"{m}_n_annotations"] = int(x["annotation"].nunique())
                e[f"{m}_tissue_groups"] = _join(x["annotation"].map(tgroup))
                e[f"{m}_min_p_linked_variant"] = float(x["p"].min())
        ng = near_g[near_g["v"].isin(idx)]
        row["nearest_genes_of_lead"] = _join(ng.loc[ng["v"] == lead.name, "hgnc_id"].map(sym))
        row["nearest_genes_of_any_variant"] = _join(ng["hgnc_id"].map(sym))
        wg = within[within["v"].isin(idx)]
        row["genes_within_10kb_of_a_variant"] = _join(wg["hgnc_id"].map(sym))
        for g in set(ng["hgnc_id"]):
            ev.setdefault(g, {})["nearest_gene"] = True
        for g in set(wg["hgnc_id"]):
            ev.setdefault(g, {})["within_10kb"] = True
        lg = sorted(g for g in ev if g in list_ids)
        row["list_genes"] = ";".join(f"{sym[g]} [{part[g]}]" for g in sorted(lg, key=lambda g: sym[g]))
        row["ld_label"] = LABEL
        loc_rows.append(row)
        for g in lg:
            e = ev[g]
            list_rows.append({"study": acc, "locus_id": lid, "lead_p": float(lead["p"]), "hgnc_id": g,
                              "symbol": sym[g], "partition": part[g], "in_A": bool(g in amc),
                              "linked_rE2G": bool(e.get("linked_rE2G", False)),
                              "rE2G_n_elements_with_variant": e.get("rE2G_n_elements_with_variant", 0),
                              "rE2G_n_annotations": e.get("rE2G_n_annotations", 0),
                              "rE2G_tissue_groups": e.get("rE2G_tissue_groups", ""),
                              "rE2G_min_p_linked_variant": e.get("rE2G_min_p_linked_variant", np.nan),
                              "linked_ABC": bool(e.get("linked_ABC", False)),
                              "ABC_n_elements_with_variant": e.get("ABC_n_elements_with_variant", 0),
                              "ABC_n_annotations": e.get("ABC_n_annotations", 0),
                              "ABC_tissue_groups": e.get("ABC_tissue_groups", ""),
                              "nearest_gene_of_a_variant": bool(e.get("nearest_gene", False)),
                              "within_10kb_of_a_variant": bool(e.get("within_10kb", False)), "ld_label": LABEL})
    loc_cols = ["study", "locus_id", "chr", "start_grch37", "end_grch37", "n_variants", "n_variants_lift_failed",
                "lead_pos_grch37", "lead_pos_grch38", "lead_rsid", "lead_p", "n_variants_in_fetal_atlas_site",
                "n_variants_in_muscle_specific_atlas_site"] \
        + [f"{pre}{m}{suf}" for m in hits for pre, suf in (("n_variants_in_", "_element"), ("n_", "_elements_with_variant"),
                                                          ("", "_tissue_groups"), ("", "_n_annotations"),
                                                          ("", "_linked_genes"), ("", "_linked_targets_outside_gene_model"))] \
        + ["nearest_genes_of_lead", "nearest_genes_of_any_variant", "genes_within_10kb_of_a_variant", "list_genes",
           "ld_label"]
    loci = pd.DataFrame(loc_rows, columns=loc_cols)
    _csv(loci, out / "locus_table.csv")
    list_cols = ["study", "locus_id", "lead_p", "hgnc_id", "symbol", "partition", "in_A", "linked_rE2G",
                 "rE2G_n_elements_with_variant", "rE2G_n_annotations", "rE2G_tissue_groups",
                 "rE2G_min_p_linked_variant", "linked_ABC", "ABC_n_elements_with_variant", "ABC_n_annotations",
                 "ABC_tissue_groups", "nearest_gene_of_a_variant", "within_10kb_of_a_variant", "ld_label"]
    lgl = pd.DataFrame(list_rows, columns=list_cols)
    _csv(lgl, out / "list_genes_at_gws_loci.csv")

    # ---- the four named genes in every study
    best = I["best"]
    named_rows = []
    for hid, name in NAMED.items():
        g = genes[genes["hgnc_id"] == hid]
        for acc in G.STUDIES:
            b = best[(best["study"] == acc) & (best["hgnc_id"] == hid)]
            row = {"gene": name, "hgnc_id": hid, "study": acc, "partition": part.get(hid, "not in the lists"),
                   "in_gene_model": bool(len(g))}
            if len(g):
                gr = g.iloc[0]
                row.update({"chr": int(gr["chr"]), "gene_start_grch37": int(gr["start"]),
                            "gene_end_grch37": int(gr["end"])})
                near = loci[(loci["study"] == acc) & (loci["chr"] == gr["chr"])
                            & (loci["end_grch37"] >= gr["start"] - NAMED_FLANK)
                            & (loci["start_grch37"] <= gr["end"] + NAMED_FLANK)]
                row["gws_loci_within_500kb"] = ";".join(near["locus_id"])
                row["gws_locus_lead_p"] = float(near["lead_p"].min()) if len(near) else np.nan
                e = lgl[(lgl["study"] == acc) & (lgl["hgnc_id"] == hid)]
                for col in ("linked_rE2G", "linked_ABC", "nearest_gene_of_a_variant", "within_10kb_of_a_variant"):
                    row[f"gws_{col}"] = bool(e[col].any()) if len(e) else False
                row["gws_rE2G_tissue_groups"] = _join(e["rE2G_tissue_groups"].str.split(";").explode()) if len(e) else ""
                row["gws_rE2G_n_elements_with_variant"] = int(e["rE2G_n_elements_with_variant"].sum()) if len(e) else 0
                hs = hits["rE2G"]
                hs = hs[(hs["study"] == acc) & (hs["hgnc_id"] == hid)]
                row["suggestive_rE2G_n_variants_in_linked_elements"] = int(hs["v"].nunique())
                row["suggestive_rE2G_min_p_linked_variant"] = float(hs["p"].min()) if len(hs) else np.nan
            if len(b):
                br = b.iloc[0]
                row.update({"n_variants_within_500kb": int(br["n_variants_in_window"]),
                            "best_pos_grch37": br.get("best_pos_grch37"), "best_rsid": br.get("best_rsid"),
                            "best_p_within_500kb": br.get("best_p"),
                            "best_variant_is_gws": bool(br.get("best_p") < ALPHA) if pd.notna(br.get("best_p")) else False})
            row["ld_label"] = LABEL
            named_rows.append(row)
    named = pd.DataFrame(named_rows)
    for col in ("best_pos_grch37",):
        if col in named:
            named[col] = named[col].astype("Int64")
    _csv(named, out / "named_gene_loci.csv")

    # ---- reports
    lift = {"label": LABEL, "chain_file": report["chain"], "chain_verified": bool(chain_ok),
            "minimum_concordance": MIN_CHAIN_CONCORDANCE,
            "per_study": {acc: r["liftover"] for acc, r in report["gwas"].items()},
            "status_definitions": {"lifted": "one block, same chromosome", "not_in_chain": "position in no chain block",
                                   "multiple_blocks": "position in more than one block",
                                   "different_chromosome": "lifted to another sequence"}}
    _dump(lift, out / "liftover_report.json")
    in_model = harm["hgnc_id"].isin(set(genes["hgnc_id"]))
    summary = {"label": LABEL, "gene_model": ginfo, "universes": uinfo,
               "tissue_set": report["tissue_set"], "links": report["links"], "ccre": report["ccre"],
               "fetal_atlas": report["fetal_atlas"],
               "gwas": {acc: {k: v for k, v in r.items() if k != "liftover"} for acc, r in report["gwas"].items()},
               "list_genes": {"harmonized": int(len(harm)), "in_gene_model": int(in_model.sum()),
                              "amc_total": int(harm["in_A"].sum()), "amc_in_gene_model": int((harm["in_A"] & in_model).sum()),
                              "amc_in_primary_universe": int(U["amc"].sum()),
                              "amc_not_in_gene_model": sorted(harm.loc[harm["in_A"] & ~in_model, "hgnc_id"])},
               "loci_gws": {acc: int((loci["study"] == acc).sum()) for acc in G.STUDIES},
               "variants_p_below_5e-8_in_rE2G_element": {acc: int(in_element["rE2G"][Vg[Vg["study"] == acc].index].sum())
                                                         for acc in G.STUDIES},
               "reusable_link_table_rows": int(len(reusable))}
    _dump(_clean(summary), out / "universe_summary.json")
    _csv(ts, out / "tissue_set.csv")

    # ---- primary test record
    assessable = bool(prim["assessable"] and chain_ok)
    reason = prim["reason_if_not_assessable"]
    if not chain_ok:
        reason = "; ".join([x for x in (reason, "chain file not verified") if x])
    s9p = s9.get(PRIMARY_STUDY)
    if assessable:
        outcome_label = "supported" if (prim["p_adj"] < 0.05 and prim["or_adj"] > 1) else "not supported"
    else:
        outcome_label = "not assessable"
    caveats = [
        LABEL,
        "Genes at one locus are not independent (shared elements and windows), so the regression p-value is "
        "anti-conservative; see the circular-shift check (S9).",
        "The scoliosis list contains genes listed because of AIS GWAS hits: intersection genes can be enriched by "
        "construction and the comparison group contains GWAS-derived scoliosis-only genes (S5).",
        "Variants with p < 5e-8 at a locus are the LD shadow of the causal variant(s); an overlap with an element "
        "does not show that the variant is causal.",
        "Autosomes only; chrX genes and the extended MHC are not analysed.",
        "Elements are DNase-accessible candidate elements of bulk tissues and cultured cells; cartilage, bone and "
        "spinal cord contribute few biosamples compared with fetal skeletal muscle.",
        "Wald interval from the Firth fit; the p-value is a penalized likelihood-ratio test. With very few "
        "linked AMC genes the Firth penalty moves the odds ratio away from the crude ratio of the counts.",
    ]
    if s9p is not None and assessable and ((prim["p_adj"] < 0.05) != (s9p["p_one_sided"] < 0.05)):
        caveats.append(f"The circular-shift check (S9, one-sided p = {s9p['p_one_sided']:.4g}) and the regression "
                       f"p-value disagree at the 0.05 level.")
    primary = {
        "step": "M9", "question": "Do common AIS risk variants lie in regulatory elements of the genes whose rare "
        "coding variants cause AMC?",
        "primary_test": "Among protein-coding genes with at least one ENCODE-rE2G enhancer-gene link in the tissue "
        "set (skeletal muscle, cartilage, bone, spinal cord, embryonic limb; 81 biosamples), are the AMC genes "
        "over-represented among genes linked to an accessible element that contains a GCST008789 variant with "
        "p < 5e-8? Firth logistic regression of the linked indicator on AMC membership, adjusted for log10 gene "
        "length, mean GTEx log2(TPM+1) and log2 number of linked elements; penalized likelihood-ratio test; "
        "pre-stated direction odds ratio > 1.",
        "design_logged_utc": DESIGN_LOGGED_UTC, "study": PRIMARY_STUDY, "alpha": ALPHA,
        "universe": "gene-model genes (HGNC protein-coding, autosomal, outside the extended MHC, gnomAD v2.1.1 "
        "coordinates) with >= 1 ENCODE-rE2G link in the tissue set and a GTEx expression value",
        "n_total": prim["n_total"],
        "n_by_group": {"amc": prim["n_amc"], "other": prim["n_other"], "amc_linked": prim["n_amc_positive"],
                       "other_linked": prim["n_other_positive"], "linked_total": prim["n_positive"],
                       "contributing_loci": prim["n_loci"]},
        "effect_name": "odds ratio (AMC vs other genes), covariate-adjusted",
        "effect": prim["or_adj"] if assessable else None,
        "ci95": [prim["or_adj_ci_low"], prim["or_adj_ci_high"]] if assessable else [None, None],
        "p_value": prim["p_adj"] if assessable else None,
        "direction_pre_stated": "odds ratio > 1",
        "crude_odds_ratio_from_counts": prim["or_crude"],
        "unadjusted": {"odds_ratio": prim["or_unadj"], "ci95": [prim["or_unadj_ci_low"], prim["or_unadj_ci_high"]],
                       "p_value": prim["p_unadj"]} if assessable else None,
        "descriptive_estimates_if_not_assessable": None if assessable else {
            "odds_ratio_adjusted": prim["or_adj"], "ci95": [prim["or_adj_ci_low"], prim["or_adj_ci_high"]],
            "note": "computed for the record only; below the pre-registered minimum sample size, not a test result"},
        "circular_shift_check_S9": s9p,
        "outcome": outcome_label, "reason_if_not_assessable": reason if not assessable else "",
        "covariate_adjusted": True, "ld_aware": False, "caveats": caveats,
    }
    _dump(_clean(primary), out / "m9_primary_test.json")
    return {"primary": primary, "secondary": sec, "s1": s1, "s9": s9, "loci": loci, "list_genes": lgl, "named": named,
            "universe": U, "summary": summary}


if __name__ == "__main__":
    r = run()
    print(json.dumps({k: r["primary"][k] for k in ("n_total", "n_by_group", "effect", "ci95", "p_value", "outcome")},
                     indent=2))
