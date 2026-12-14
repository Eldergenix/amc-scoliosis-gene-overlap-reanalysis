"""M24 disease / model expression signatures: dataset loaders, contrasts, differential expression, QC.

Contrasts, filters and methods are those fixed in CHANGELOG_m24.md section 0 before any expression value was read.
Every loader returns a ``Contrast``: values (source genes x samples), a sample table with ``group`` (and ``block``),
the kind of data ("counts", "norm" = TPM / FPKM, "array") and the kind of gene identifier.
"""
from __future__ import annotations

import gzip
import io
import re
from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from . import dexpr as DX
from . import m24_sources as S

GEO = S.GEO


@dataclass
class Contrast:
    dataset: str
    contrast: str                 # short name, unique within the dataset
    role: str                     # P = AIS vs reference, A = asymmetry, H = hub-gene model, C = comparator
    organism: str                 # human | mouse
    tissue: str
    data_kind: str                # counts | norm | array
    id_kind: str                  # entrez | ensembl | symbol
    values: pd.DataFrame          # source genes x units
    group: list[str]
    first: str
    second: str
    block: list[str] | None = None
    hub_gene: str | None = None
    notes: list[str] = field(default_factory=list)

    @property
    def name(self) -> str:
        return f"{self.dataset}|{self.contrast}"


# ------------------------------------------------------------------------------------------------ helpers
def _characteristic(sample: dict, key: str) -> str:
    for c in sample.get("Sample_characteristics_ch1", []):
        if c.lower().startswith(key.lower() + ":"):
            return c.split(":", 1)[1].strip()
    return ""


def _ncbi_counts(acc: str) -> pd.DataFrame:
    df = pd.read_csv(GEO / acc / f"{acc}_raw_counts_GRCh38.p13_NCBI.tsv.gz", sep="\t", dtype={"GeneID": str})
    return df.set_index("GeneID")


def _collapse_probes(expr: pd.DataFrame, gene_of_probe: dict[str, str]) -> pd.DataFrame:
    """Keep annotated probes; for several probes per gene keep the probe with the highest mean over all samples."""
    e = expr[expr.index.isin(list(gene_of_probe))].copy()
    e["_gene"] = [gene_of_probe[i] for i in e.index]
    e["_mean"] = e.drop(columns="_gene").mean(axis=1)
    e = e.sort_values(["_gene", "_mean"], ascending=[True, False], kind="mergesort")
    e = e.drop_duplicates("_gene").set_index("_gene").drop(columns="_mean")
    e.index.name = None
    return e.sort_index()


def _array_matrix(path, notes: list[str]) -> pd.DataFrame:
    m = S.series_matrix(path)
    n0 = len(m)
    m = m.dropna(axis=0, how="any")
    q99 = float(np.nanquantile(m.to_numpy(), 0.99))
    if q99 > 30:
        m = np.log2(m.clip(lower=1.0))
        notes.append(f"series matrix taken as linear (99th percentile {q99:.4g}); log2(max(x, 1)) applied")
    else:
        notes.append(f"series matrix taken as log scale (99th percentile {q99:.4g})")
    notes.append(f"{n0 - len(m)} of {n0} probes dropped for a missing value")
    return m


def _agilent_gene_map(gpl: str) -> dict[str, str]:
    t = S.platform_table(gpl, ["ID", "GENE"])
    t = t[t["GENE"].str.fullmatch(r"\d+")]
    return dict(zip(t["ID"], t["GENE"]))


def _affy_gene_map(gpl: str) -> dict[str, str]:
    t = S.platform_table(gpl, ["ID", "gene_assignment"])
    t["entrez"] = [S.entrez_from_gene_assignment(x) for x in t["gene_assignment"]]
    t = t.dropna(subset=["entrez"])
    return dict(zip(t["ID"], t["entrez"]))


# ------------------------------------------------------------------------------------------------ loaders
def load_gse110359() -> list[Contrast]:
    _, gsm = S.geo_series("GSE110359")
    notes: list[str] = []
    m = _array_matrix(GEO / "GSE110359" / "GSE110359_series_matrix.txt.gz", notes)
    m = _collapse_probes(m, _affy_gene_map("GPL17586"))
    grp = {e["_id"]: _characteristic(e, "disease state") for e in gsm}
    cols = [c for c in m.columns if grp.get(c) in ("AIS", "healthy")]
    return [Contrast("GSE110359", "AIS_vs_healthy", "P", "human", "bone-marrow stromal cells", "array", "entrez",
                     m[cols], [grp[c] for c in cols], "AIS", "healthy", notes=notes)]


ALIGN_MIN_RHO = 0.7      # integrity rule (c), CHANGELOG_m24.md section 2: fixed after the first QC pass


def gse311180_alignment() -> pd.DataFrame:
    """Spearman correlation of every column of the deposited TPM table with an external paraspinal-muscle profile.

    Reference = mean log2(CPM + 1) of the NCBI-generated counts of GSE254300, genes matched through HGNC IDs.
    Columns whose rows are not aligned with the gene names of the table show a low correlation.
    """
    from scipy.stats import spearmanr
    tpm = pd.read_csv(GEO / "GSE311180" / "GSE311180_TPM_allSamples.txt.gz", sep="\t").dropna(subset=["gene_name"])
    ref = _ncbi_counts("GSE254300")
    refv = pd.Series(np.log2(DX.cpm(ref.to_numpy(float)).mean(1) + 1.0), index=ref.index.map(S.human_map("entrez")))
    refv = refv[refv.index.notna()]
    refv = refv[~refv.index.duplicated()]
    t = tpm.assign(h=tpm["gene_name"].map(S.human_map("symbol"))).dropna(subset=["h"]).drop_duplicates("h")
    t = t.set_index("h").drop(columns="gene_name")
    common = sorted(set(t.index) & set(refv.index))
    rows = [{"column": c, "column_sum": float(tpm[c].sum()),
             "spearman_with_external_muscle_reference": float(spearmanr(t.loc[common, c], refv.loc[common]).statistic),
             "n_genes": len(common)} for c in t.columns]
    out = pd.DataFrame(rows)
    out["aligned_with_gene_names"] = out["spearman_with_external_muscle_reference"] >= ALIGN_MIN_RHO
    return out


def load_gse311180() -> list[Contrast]:
    _, gsm = S.geo_series("GSE311180")
    tpm = pd.read_csv(GEO / "GSE311180" / "GSE311180_TPM_allSamples.txt.gz", sep="\t").dropna(subset=["gene_name"])
    tpm = tpm.groupby("gene_name", sort=True).sum()
    align = gse311180_alignment()
    good = set(align.loc[align["aligned_with_gene_names"], "column"])
    notes = ["TPM table with gene symbols only (id_source = symbol)",
             "header column RD112 taken as GEO library DR112 (only unmatched pair); columns DR132, DR136, DR82 have "
             "no GEO sample record and are not used",
             f"{len(align) - len(good)} columns (all convex-side samples) are not aligned with the gene names of the "
             "deposited table (Spearman with an external paraspinal-muscle profile below 0.7) and are not used; "
             "the concave - convex contrast is therefore not computed"]
    lib, patient = {}, {}
    for e in gsm:
        name = e["Sample_description"][0].replace("Library name:", "").strip()
        name = "RD112" if name == "DR112" else name
        title = e["Sample_title"][0]
        num = re.search(r"patient (\d+)", title).group(1)
        patient[name] = f"AIS{num}" if title.startswith("AIS") else f"CTRL{num}"
        lib[name] = e["_id"]
    cols = sorted((c for c in tpm.columns if c in lib and c in good), key=lambda c: patient[c])
    logx = np.log2(tpm[cols] + 1.0)
    unit = logx.T.groupby([patient[c] for c in cols], sort=True).mean().T
    ugrp = ["AIS" if u.startswith("AIS") else "control" for u in unit.columns]
    return [Contrast("GSE311180", "AIS_vs_control", "P", "human", "paraspinal muscle", "norm", "symbol",
                     unit, ugrp, "AIS", "control",
                     notes=notes + ["unit = patient; AIS samples are the concave-side samples only (deviation from "
                                    "the design, forced by the alignment defect); controls are adults (age "
                                    "confounded)"])]


def load_gse324067() -> list[Contrast]:
    _, gsm = S.geo_series("GSE324067")
    members = S.tar_members(GEO / "GSE324067" / "GSE324067_RAW.tar")
    cols = {}
    for name, blob in sorted(members.items()):
        gsm_id = name.split("_")[0]
        d = pd.read_csv(io.BytesIO(gzip.decompress(blob)), sep="\t")
        cols[gsm_id] = d.groupby(d.columns[0], sort=True)[d.columns[1]].sum()
    counts = pd.DataFrame(cols).fillna(0.0)
    info = {}
    for e in gsm:
        title = e["Sample_title"][0]
        fname = e["Sample_supplementary_file_1"][0].split("/")[-1]
        pat = re.search(r"SC0*(\d+)", title).group(1)
        t_side = "noncurve" if "non-curve" in title.lower() else ("convex" if "convex" in title.lower() else "concave")
        f_side = "noncurve" if "non-curve" in fname.lower() else ("convex" if "convex" in fname.lower() else "concave")
        info[e["_id"]] = (f"SC{pat}", t_side, f_side)
    order = sorted(counts.columns, key=lambda c: (info[c][0], info[c][1]))
    notes = ["featureCounts tables with gene symbols only (id_source = symbol); duplicated symbols summed"]
    grp = ["noncurve" if info[c][1] == "noncurve" else "apex" for c in order]
    out = [Contrast("GSE324067", "apex_vs_noncurve", "P", "human", "facet-joint osteoblasts (primary culture)",
                    "counts", "symbol", counts[order], grp, "apex", "noncurve", block=[info[c][0] for c in order],
                    notes=notes + ["apex = convex and concave samples of a patient (two samples per patient), "
                                   "patient as blocking factor; unaffected by the convex / concave label conflict"])]
    ok = [c for c in order if info[c][1] != "noncurve" and info[c][1] == info[c][2]]
    pats = sorted({info[c][0] for c in ok if sum(info[d][0] == info[c][0] for d in ok) == 2})
    keep = [c for c in ok if info[c][0] in pats]
    out.append(Contrast("GSE324067", "concave_vs_convex", "A", "human", "facet-joint osteoblasts (primary culture)",
                        "counts", "symbol", counts[keep], [info[c][1] for c in keep], "concave", "convex",
                        block=[info[c][0] for c in keep],
                        notes=notes + [f"only patients whose side label agrees between sample title and file name "
                                       f"({', '.join(pats)}); SC1 and SC3 conflict and are excluded (rule 3)"]))
    return out


def load_gse254300() -> list[Contrast]:
    _, gsm = S.geo_series("GSE254300")
    counts = _ncbi_counts("GSE254300")
    out = []
    for dis, role, label in (("IS", "A", "idiopathic"), ("CS", "C", "congenital")):
        info = {}
        for e in gsm:
            m = re.match(r"(IS|CS)(\d+)([AT])", e["Sample_title"][0])
            if m and m.group(1) == dis:
                info[e["_id"]] = (f"{dis}{m.group(2)}", "concave" if m.group(3) == "A" else "convex")
        keep = sorted(info, key=lambda c: info[c])
        out.append(Contrast("GSE254300", f"{label}_concave_vs_convex", role, "human", "paraspinal muscle", "counts",
                            "entrez", counts[keep], [info[c][1] for c in keep], "concave", "convex",
                            block=[info[c][0] for c in keep],
                            notes=["NCBI-generated raw counts (Entrez IDs); A = concave, T = convex (series record)"]))
    return out


def load_gse100331() -> list[Contrast]:
    out = []
    for muscle, tag in (("quadriceps", "Quad"), ("tibialis_anterior", "TA"), ("gastrocnemius", "Gastroc"),
                        ("diaphragm", "Dia")):
        df = S.xlsx_frame(GEO / "GSE100331" / f"GSE100331_KO_{tag}_vs_WT_{tag}.xlsx", 0)
        ccols = [c for c in df.columns if c.startswith("Counts ")]
        counts = df[ccols].apply(pd.to_numeric, errors="coerce")
        counts.index = df["Alt Name"].astype(str)
        counts = counts[counts.index.str.fullmatch(r"ENSMUSG\d+")].dropna()
        counts = counts.groupby(level=0, sort=True).sum()
        grp = ["KO" if "_KO_" in c else "WT" for c in ccols]
        out.append(Contrast("GSE100331", f"Myh3_KO_vs_WT_{muscle}", "H", "mouse", f"neonatal {muscle} muscle",
                            "counts", "ensembl", counts, grp, "KO", "WT", hub_gene="MYH3",
                            notes=["author count columns of the supplementary workbook (sheet 'Analyzed Genes')"]))
    return out


def _agilent(acc: str, gpl: str):
    notes: list[str] = []
    m = _array_matrix(GEO / acc / f"{acc}_series_matrix.txt.gz", notes)
    return _collapse_probes(m, _agilent_gene_map(gpl)), notes


def load_gse103853() -> list[Contrast]:
    _, gsm = S.geo_series("GSE103853")
    m, notes = _agilent("GSE103853", "GPL7202")
    out = []
    for tissue, tag in (("Soleo muscle", "soleus"), ("EDL muscle", "EDL")):
        ids = [e["_id"] for e in gsm if _characteristic(e, "tissue") == tissue and e["_id"] in m.columns]
        grp = ["mutant" if _characteristic(e, "mutation") != "--" else "WT"
               for e in gsm if e["_id"] in ids]
        out.append(Contrast("GSE103853", f"Ryr1_I4898T_vs_WT_{tag}", "H", "mouse", f"{tag} muscle", "array",
                            "entrez", m[ids], grp, "mutant", "WT", hub_gene="RYR1", notes=notes))
    return out


def load_gse103854() -> list[Contrast]:
    _, gsm = S.geo_series("GSE103854")
    m, notes = _agilent("GSE103854", "GPL13497")
    person = {e["_id"]: e["Sample_source_name_ch1"][0] for e in gsm if e["_id"] in m.columns}
    unit = m[list(person)].T.groupby([person[c] for c in person], sort=True).mean().T
    grp = ["patient" if u.startswith("Patient") else "control" for u in unit.columns]
    return [Contrast("GSE103854", "RYR1_patients_vs_controls", "H", "human", "skeletal muscle biopsy", "array",
                     "entrez", unit, grp, "patient", "control", hub_gene="RYR1",
                     notes=notes + ["technical replicates averaged per individual (5 patients, 3 controls)"])]


def load_gse32401() -> list[Contrast]:
    _, gsm = S.geo_series("GSE32401")
    notes: list[str] = []
    m = _array_matrix(GEO / "GSE32401" / "GSE32401-GPL6246_series_matrix.txt.gz", notes)
    m = _collapse_probes(m, _affy_gene_map("GPL6246"))
    grp = {e["_id"]: ("mutant" if "mutant" in _characteristic(e, "genotype/variation") else "WT")
           for e in gsm if e["_id"] in m.columns}
    ids = list(grp)
    return [Contrast("GSE32401", "Tnni2_K175del_vs_WT_bone", "H", "mouse", "newborn bone", "array", "entrez",
                     m[ids], [grp[c] for c in ids], "mutant", "WT", hub_gene="TNNI2",
                     notes=notes + ["series matrix deposited with 8,997 probe sets only (submitter filter)"])]


def load_gse208171() -> list[Contrast]:
    _, gsm = S.geo_series("GSE208171")
    counts = _ncbi_counts("GSE208171")
    grp = {e["_id"]: ("knockdown" if "knockdown" in _characteristic(e, "treatment") else "control") for e in gsm}
    ids = [c for c in counts.columns if c in grp]
    return [Contrast("GSE208171", "ZC4H2_knockdown_vs_control", "H", "human", "neural stem cells", "counts",
                     "entrez", counts[ids], [grp[c] for c in ids], "knockdown", "control", hub_gene="ZC4H2",
                     notes=["NCBI-generated raw counts; whether the three knockdown samples are independent "
                            "cultures is not stated in the record"])]


def load_gse256369() -> list[Contrast]:
    _, gsm = S.geo_series("GSE256369")
    df = S.xlsx_frame(GEO / "GSE256369" / "GSE256369_DESeq2_Piezo2_20230206_092546.xlsx", 0)
    raw = [c for c in df.columns if c.endswith(".raw")]
    counts = df[raw].apply(pd.to_numeric, errors="coerce")
    counts.index = df.iloc[:, 0].astype(str)
    counts = counts.dropna().groupby(level=0, sort=True).sum()
    counts.columns = [c[:-4] for c in raw]
    geno = {e["Sample_description"][0]: _characteristic(e, "genotype") for e in gsm}
    out = []
    for tag, muscle in (("Sol", "soleus"), ("Gas", "gastrocnemius")):
        ids = [c for c in counts.columns if c.endswith(tag) and geno[c] in ("Piezo2flox/flox", "PVCre;Piezo2flox/flox")]
        grp = ["cKO" if geno[c].startswith("PVCre") else "control" for c in ids]
        out.append(Contrast("GSE256369", f"Piezo2_cKO_vs_control_{muscle}", "H", "mouse", f"{muscle} muscle",
                            "counts", "symbol", counts[ids], grp, "cKO", "control", hub_gene="PIEZO2",
                            notes=["raw-count columns of the author workbook; gene symbols only (id_source = symbol);"
                                   " heterozygous PVCre;Piezo2flox/+ animal excluded as fixed in the design;"
                                   " knockout is in parvalbumin-expressing (proprioceptive) neurons, tissue is muscle"]))
    return out


LOADERS = [load_gse110359, load_gse311180, load_gse324067, load_gse254300, load_gse100331, load_gse103853,
           load_gse103854, load_gse32401, load_gse208171, load_gse256369]


# ------------------------------------------------------------------------------------------------ analysis
def n_units(c: Contrast) -> tuple[int, int]:
    """Independent biological units per group (pairs for blocked designs)."""
    if c.block is None:
        return c.group.count(c.first), c.group.count(c.second)
    b1 = {b for b, g in zip(c.block, c.group) if g == c.first}
    b2 = {b for b, g in zip(c.block, c.group) if g == c.second}
    return len(b1), len(b2)


def differential_expression(c: Contrast) -> tuple[pd.DataFrame, dict]:
    """Signature table (one row per source gene) and a QC record for one contrast."""
    x, cvec = DX.design_groups(c.group, c.first, c.second, c.block)
    k = min(c.group.count(c.first), c.group.count(c.second))
    v = c.values
    if c.data_kind == "counts":
        mat = v.to_numpy(float)
        keep = DX.filter_expressed(DX.cpm(mat), 1.0, k)
        mat = mat[keep]
        nf = DX.tmm_factors(mat)
        y, w, _ = DX.voom_weights(mat, x, nf)
        fit = DX.lm_fit(y, x, w)
        genes = v.index[keep]
    elif c.data_kind == "norm":
        keep = DX.filter_expressed(2.0 ** v.to_numpy(float) - 1.0, 1.0 - 1e-9, k)
        y = v.to_numpy(float)[keep]
        fit = DX.lm_fit(y, x)
        genes = v.index[keep]
    else:
        y = v.to_numpy(float)
        fit = DX.lm_fit(y, x)
        genes = v.index
    eb = DX.ebayes(fit, cvec)
    qc = DX.sample_qc(y)
    sig = pd.DataFrame({"source_gene_id": genes.astype(str), "mean_log_expression": y.mean(1),
                        "logfc": eb["logfc"], "statistic": eb["t"], "p": eb["p"], "q": eb["q"]})
    rec = {"n_genes_tested": int(len(sig)), "df_prior": float(eb["df_prior"]), "s2_prior": float(eb["s2_prior"]),
           "df_total": float(eb["df_total"]), "samples": list(map(str, v.columns)),
           "median_corr": qc["median_corr"].tolist(), "outlier": qc["outlier"].tolist(),
           "corr": qc["corr"]}
    return sig, rec


def map_to_hgnc(sig: pd.DataFrame, organism: str, id_kind: str) -> pd.DataFrame:
    """Add ``hgnc_id``; several source genes per HGNC ID -> the one with the highest mean expression is kept."""
    mp = S.human_map(id_kind) if organism == "human" else S.mouse_map(id_kind)
    out = sig.copy()
    out["hgnc_id"] = out["source_gene_id"].map(mp)
    out = out.dropna(subset=["hgnc_id"])
    out = out.sort_values(["hgnc_id", "mean_log_expression", "source_gene_id"], ascending=[True, False, True],
                          kind="mergesort").drop_duplicates("hgnc_id")
    return out.reset_index(drop=True)
