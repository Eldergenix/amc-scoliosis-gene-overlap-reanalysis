"""M31 data layer: proprioceptive-arc atlases (author labels only), per-type aggregation, ID mapping.

Datasets (design CHANGELOG_m31.md section 0.3): D1 Sharma et al. 2020 adult mouse DRG scRNA-seq (GSM4130750), D2 Zheng
et al. 2019 FACS-purified mouse DRG subtypes (GSE131230), D3 Yu et al. 2024 human DRG single-soma RNA-seq (GSE249746),
D4 Bornstein et al. 2023 mouse muscle spindle vs extrafusal muscle bulk RNA-seq (GSE208147).  Author labels are used as
deposited; nothing is clustered here.  The specificity score is the M8 definition (celltype_atlas.specificity).
"""
from __future__ import annotations

import gzip
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

from . import EXTERNAL, RAW
from . import celltype_atlas as CA
from . import fetch as F
from . import modelorg as MO

DIR = EXTERNAL / "m31"
GEO = "https://ftp.ncbi.nlm.nih.gov/geo"
SOURCES = {
    "m31/GSM4130750_WT_1.csv.gz": f"{GEO}/samples/GSM4130nnn/GSM4130750/suppl/GSM4130750_WT_1.csv.gz",
    "m31/GSE131230_rpkm.csv.gz": f"{GEO}/series/GSE131nnn/GSE131230/suppl/GSE131230_rpkm.csv.gz",
    "m31/GSE131230_counts_official.csv.gz": f"{GEO}/series/GSE131nnn/GSE131230/suppl/GSE131230_counts_official.csv.gz",
    "m31/GSE131230_project-summary.csv.gz": f"{GEO}/series/GSE131nnn/GSE131230/suppl/GSE131230_project-summary.csv.gz",
    "m31/GSE249746_Expression_matrix_raw_counts.csv.gz":
        f"{GEO}/series/GSE249nnn/GSE249746/suppl/GSE249746_Expression_matrix_raw_counts.csv.gz",
    "m31/GSE249746_series_matrix.txt.gz": f"{GEO}/series/GSE249nnn/GSE249746/matrix/GSE249746_series_matrix.txt.gz",
    "m31/GSE208147_Deseq_all_results.xlsx": f"{GEO}/series/GSE208nnn/GSE208147/suppl/GSE208147_Deseq_all_results.xlsx",
    "m31/MGI_EntrezGene.rpt": "https://www.informatics.jax.org/downloads/reports/MGI_EntrezGene.rpt",
}
REUSED = {"mgi/HGNC_AllianceHomology.rpt": "cache part 3 (M17)", "hgnc/hgnc_complete_set.txt": "cache part 1 (M0)"}

MIN_CELLS = 20                      # design 0.5: single-cell label types need >= 20 cells
EXPRESSED_FRAC = 0.10               # design 0.7 (6a)
D1_EXCLUDE, D3_EXCLUDE = ("Unknown",), ("Glia.cont",)
PROP = {"d1": "Proprioceptors", "d2": "Proprioceptor", "d3": "hPropr"}
NPN = {"d1": "Nonpeptidergic nociceptors", "d2": "Nonpeptidergic Nociceptor", "d3": "hNP1"}
MOUSE_REPORT = EXTERNAL / "mgi" / "HGNC_AllianceHomology.rpt"
HGNC_FILE = EXTERNAL / "hgnc" / "hgnc_complete_set.txt"


def path(name: str) -> Path:
    return EXTERNAL / name


def fetch_all(force: bool = False) -> dict:
    """Download (or confirm cached) every M31 source through the fetch adapter. Not called by run()."""
    return {n: F.fetch(u, n, force=force, timeout=600) for n, u in SOURCES.items()}


def manifest_entries() -> dict:
    man = F._load_manifest()
    return {n: man.get(n) for n in SOURCES}


def write_manifest_side_file() -> Path:
    """data/raw/MANIFEST_m31_entries.json = the MANIFEST.json entries added by M31 (same schema)."""
    import json
    ent = manifest_entries()
    if any(v is None for v in ent.values()):
        raise RuntimeError("a source has no manifest entry")
    out = RAW / "MANIFEST_m31_entries.json"
    out.write_text(json.dumps(ent, indent=2, sort_keys=True) + "\n")
    return out


# ------------------------------------------------------------------------------------------- per-type aggregation
def aggregate_sc(counts: sp.csr_matrix, labels: np.ndarray, types: list[str], scale: float = 1e4
                 ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Genes x cells raw counts -> (E, Fr, n_cells): E[g, t] = mean over cells of type t of ln(1 + scale u / U_c),
    Fr[g, t] = share of those cells with u > 0.  U_c = column total over ALL rows of ``counts``."""
    counts = sp.csr_matrix(counts, dtype=np.float64)
    U = np.asarray(counts.sum(axis=0)).ravel()
    if (U <= 0).any():
        raise ValueError("a cell has zero total count")
    X = counts @ sp.diags(scale / U)
    X = X.tocsr()
    X.data = np.log1p(X.data)
    B = (counts > 0).astype(np.float64)
    ind = np.zeros((len(labels), len(types)))
    for j, t in enumerate(types):
        ind[:, j] = labels == t
    n = ind.sum(0)
    if (n == 0).any():
        raise ValueError("a requested type has no cells")
    return np.asarray(X @ ind) / n, np.asarray(B @ ind) / n, n.astype(int)


def included_types(labels: np.ndarray, exclude: tuple[str, ...], min_cells: int = MIN_CELLS) -> list[str]:
    vc = pd.Series(labels).value_counts()
    return sorted(t for t, k in vc.items() if t not in exclude and k >= min_cells)


def celltype_table(dataset: str, labels: np.ndarray, types: list[str], unit: str) -> pd.DataFrame:
    vc = pd.Series(labels).value_counts()
    return pd.DataFrame({"dataset": dataset, "label": vc.index, "n": vc.to_numpy(), "unit": unit,
                         "included": [t in types for t in vc.index]}).sort_values(["dataset", "label"])


# ---------------------------------------------------------------------------------------------------- D1 Sharma
def read_sharma(p: Path | None = None, chunk: int = 2000) -> tuple[np.ndarray, np.ndarray, sp.csr_matrix]:
    """(gene symbols, author cell identity per cell, genes x cells CSR counts) from GSM4130750_WT_1.csv.gz.
    Layout: row 1 'Cell identity', row 2 'Cell Barcode', row 3 empty, then one row per gene symbol."""
    p = p or path("m31/GSM4130750_WT_1.csv.gz")
    with gzip.open(p, "rt") as fh:
        ident = fh.readline().rstrip("\n").split(",")
        barcode = fh.readline().rstrip("\n").split(",")
    if ident[0] != "Cell identity" or barcode[0] != "Cell Barcode":
        raise ValueError("unexpected header layout in the Sharma file")
    labels = np.array(ident[1:], dtype=object)
    syms, blocks = [], []
    for df in pd.read_csv(p, skiprows=3, header=None, chunksize=chunk, dtype={0: str}):
        syms.append(df.iloc[:, 0].to_numpy(dtype=object))
        blocks.append(sp.csr_matrix(df.iloc[:, 1:].to_numpy(np.int32)))
    M = sp.vstack(blocks).tocsr()
    if M.shape[1] != len(labels):
        raise ValueError("count columns and identity labels differ in length")
    return np.concatenate(syms), labels, M


# ---------------------------------------------------------------------------------------------------- D2 Zheng
def read_zheng(p: Path | None = None) -> tuple[pd.DataFrame, pd.DataFrame]:
    """(gene table [ensembl_mouse, symbol], E = mean over replicates of log2(1 + RPKM) per author subtype).
    Subtype = column name before the last '_' (author labels, e.g. 'Proprioceptor_1')."""
    rp = pd.read_csv(p or path("m31/GSE131230_rpkm.csv.gz"))
    genes = rp[["ensemblID", "geneSymbol"]].rename(columns={"ensemblID": "ensembl_mouse", "geneSymbol": "symbol"})
    vals = rp.drop(columns=[rp.columns[0], "ensemblID", "geneSymbol"])
    typ = pd.Index([c.rsplit("_", 1)[0] for c in vals.columns])
    L = np.log2(1 + vals.to_numpy(float))
    E = pd.DataFrame({t: L[:, typ == t].mean(1) for t in sorted(set(typ))})
    return genes, E


def zheng_replicates(p: Path | None = None) -> pd.Series:
    rp = pd.read_csv(p or path("m31/GSE131230_rpkm.csv.gz"), nrows=1)
    cols = [c for c in rp.columns if c not in (rp.columns[0], "ensemblID", "geneSymbol")]
    return pd.Series([c.rsplit("_", 1)[0] for c in cols]).value_counts().sort_index()


# ------------------------------------------------------------------------------------------------------- D3 Yu
def yu_labels(p: Path | None = None) -> pd.Series:
    """Author 'cell identity' per sample title, parsed column-wise from the series matrix (the characteristic rows
    are not aligned across samples)."""
    lines = gzip.open(p or path("m31/GSE249746_series_matrix.txt.gz"), "rt").read().splitlines()
    titles = [t.strip('"') for t in next(l for l in lines if l.startswith("!Sample_title")).split("\t")[1:]]
    rows = [l.split("\t")[1:] for l in lines if l.startswith("!Sample_characteristics_ch1")]
    out = []
    for j in range(len(titles)):
        hit = [r[j].strip('"')[len("cell identity: "):] for r in rows if r[j].strip('"').startswith("cell identity: ")]
        if len(hit) != 1:
            raise ValueError(f"sample {titles[j]}: {len(hit)} 'cell identity' fields")
        out.append(hit[0])
    s = pd.Series(out, index=titles, name="cell_identity")
    if not s.index.is_unique:
        raise ValueError("duplicate sample titles")
    return s


def read_yu(p: Path | None = None) -> tuple[np.ndarray, np.ndarray, sp.csr_matrix]:
    df = pd.read_csv(p or path("m31/GSE249746_Expression_matrix_raw_counts.csv.gz"), index_col=0)
    lab = yu_labels()
    if set(df.columns) != set(lab.index):
        raise ValueError("count-matrix columns and series-matrix samples differ")
    return df.index.to_numpy(dtype=object), lab.reindex(df.columns).to_numpy(dtype=object), \
        sp.csr_matrix(df.to_numpy(np.float64))


# -------------------------------------------------------------------------------------------------- D4 Bornstein
def read_bornstein(p: Path | None = None) -> pd.DataFrame:
    """Per gene symbol: s = mean_spindle log2(1 + normalised) - mean_muscle log2(1 + normalised), the authors'
    log2FoldChange, and the undetected flag (all 11 normalised counts 0)."""
    d = pd.read_excel(p or path("m31/GSE208147_Deseq_all_results.xlsx"), sheet_name="Deseq_all_results")
    d = d.rename(columns={d.columns[0]: "symbol"})
    sp_cols = sorted(c for c in d.columns if c.endswith("_Spindle.normalized"))
    mu_cols = sorted(c for c in d.columns if c.endswith("_Muscle.normalized"))
    if (len(sp_cols), len(mu_cols)) != (5, 6):
        raise ValueError("expected 5 spindle and 6 muscle normalised-count columns")
    S, M = d[sp_cols].to_numpy(float), d[mu_cols].to_numpy(float)
    out = pd.DataFrame({"symbol": d["symbol"].astype(str),
                        "s_spindle": np.log2(1 + S).mean(1) - np.log2(1 + M).mean(1),
                        "log2fc_author": d["Spindle_Muscle.log2FoldChange"].astype(float),
                        "undetected": (np.concatenate([S, M], 1) == 0).all(1)})
    out.loc[out["undetected"], "s_spindle"] = 0.0
    return out


# ------------------------------------------------------------------------------------------------- ID mapping
def mgi_report() -> pd.DataFrame:
    return pd.read_csv(MOUSE_REPORT, sep="\t", dtype=str, index_col=False)


def mgi_synonyms(p: Path | None = None) -> pd.DataFrame:
    """(synonym, mgi_id) pairs of current markers (status 'O') from MGI_EntrezGene.rpt (no header; column 10)."""
    df = pd.read_csv(p or path("m31/MGI_EntrezGene.rpt"), sep="\t", header=None, dtype=str, quoting=3,
                     usecols=[0, 1, 2, 9], names=["mgi_id", "symbol", "status", "synonyms"])
    df = df[(df["status"] == "O") & df["synonyms"].notna()]
    s = df.assign(synonym=df["synonyms"].str.split("|")).explode("synonym")
    s["synonym"] = s["synonym"].str.strip()
    return s.loc[s["synonym"] != "", ["synonym", "mgi_id"]].drop_duplicates().reset_index(drop=True)


def _resolve_targets(out: pd.DataFrame, id_col: str) -> pd.DataFrame:
    """Rows mapping to the same target ID are all set unmapped (route 'duplicate_target')."""
    ok = out[id_col].notna()
    dup = ok & out[id_col].duplicated(keep=False)
    out.loc[dup, "route"] = "duplicate_target"
    out.loc[dup, id_col] = None
    return out


def map_mouse_symbols(symbols, report: pd.DataFrame, synonyms: pd.DataFrame | None) -> pd.DataFrame:
    """Design 0.4: exact current MGI symbol, else a synonym naming exactly one MGI ID; duplicated input symbols and
    duplicate targets are dropped."""
    sym = pd.Series(list(symbols), dtype=object)
    cur = report.drop_duplicates("Marker Symbol").set_index("Marker Symbol")["MGI Accession ID"]
    out = pd.DataFrame({"row": np.arange(len(sym)), "symbol": sym, "mgi_id": None, "route": "unmapped"})
    dsym = sym.duplicated(keep=False).to_numpy()
    out.loc[dsym, "route"] = "duplicate_symbol"
    hit = ~dsym & sym.isin(cur.index).to_numpy()
    out.loc[hit, "mgi_id"] = sym[hit].map(cur).to_numpy()
    out.loc[hit, "route"] = "current_symbol"
    if synonyms is not None:
        n_ids = synonyms.groupby("synonym")["mgi_id"].nunique()
        uniq = synonyms[synonyms["synonym"].map(n_ids) == 1].drop_duplicates("synonym").set_index("synonym")["mgi_id"]
        rest = (out["route"] == "unmapped").to_numpy()
        amb = rest & sym.map(n_ids).fillna(0).gt(1).to_numpy()
        out.loc[amb, "route"] = "ambiguous_synonym"
        hs = rest & sym.isin(uniq.index).to_numpy()
        out.loc[hs, "mgi_id"] = sym[hs].map(uniq).to_numpy()
        out.loc[hs, "route"] = "synonym"
    return _resolve_targets(out, "mgi_id")


def map_mouse_ensembl(ids, report: pd.DataFrame) -> pd.DataFrame:
    ens = report.dropna(subset=["Ensembl Gene ID"])
    n = ens.groupby("Ensembl Gene ID")["MGI Accession ID"].nunique()
    one = ens[ens["Ensembl Gene ID"].map(n) == 1].drop_duplicates("Ensembl Gene ID") \
        .set_index("Ensembl Gene ID")["MGI Accession ID"]
    s = pd.Series(list(ids), dtype=object)
    out = pd.DataFrame({"row": np.arange(len(s)), "ensembl_mouse": s, "mgi_id": s.map(one).to_numpy(),
                        "route": np.where(s.isin(one.index), "ensembl_id", "unmapped")})
    out.loc[s.duplicated(keep=False).to_numpy(), ["mgi_id", "route"]] = [None, "duplicate_id"]
    return _resolve_targets(out, "mgi_id")


def one_to_one_pairs() -> pd.DataFrame:
    """hgnc_id <-> mgi_id pairs where the human gene has exactly one mouse orthologue and that mouse gene exactly one
    human orthologue (modelorg.to_human 'one_to_one')."""
    p = MO.load_mouse_orthology()
    n_h = p.groupby("mgi_id")["hgnc_id"].transform("size")
    n_m = p.groupby("hgnc_id")["mgi_id"].transform("size")
    return p[(n_h == 1) & (n_m == 1)].reset_index(drop=True)


def map_human_symbols(symbols, hg: pd.DataFrame) -> pd.DataFrame:
    """Design 0.4: approved symbol, else unique previous symbol, else unique alias (Approved entries only)."""
    a = hg[hg["status"] == "Approved"]
    s = pd.Series(list(symbols), dtype=object)
    out = pd.DataFrame({"row": np.arange(len(s)), "symbol": s, "hgnc_id": None, "route": "unmapped"})
    appr = a.drop_duplicates("symbol").set_index("symbol")["hgnc_id"]
    hit = s.isin(appr.index).to_numpy()
    out.loc[hit, "hgnc_id"] = s[hit].map(appr).to_numpy()
    out.loc[hit, "route"] = "approved_symbol"
    for col, route in (("prev_symbol", "previous_symbol"), ("alias_symbol", "alias_symbol")):
        pairs = a[["hgnc_id", col]].dropna().assign(x=lambda d: d[col].str.split("|")).explode("x")
        pairs["x"] = pairs["x"].str.strip()
        n = pairs.groupby("x")["hgnc_id"].nunique()
        uniq = pairs[pairs["x"].map(n) == 1].drop_duplicates("x").set_index("x")["hgnc_id"]
        rest = (out["route"] == "unmapped").to_numpy() & s.isin(uniq.index).to_numpy()
        out.loc[rest, "hgnc_id"] = s[rest].map(uniq).to_numpy()
        out.loc[rest, "route"] = route
    out.loc[s.duplicated(keep=False).to_numpy(), ["hgnc_id", "route"]] = [None, "duplicate_symbol"]
    return _resolve_targets(out, "hgnc_id")


def mouse_to_human(mapped: pd.DataFrame, values: pd.DataFrame, pairs: pd.DataFrame) -> pd.DataFrame:
    """Attach per-row ``values`` (same row order as ``mapped``) to one-to-one human genes; one row per hgnc_id."""
    m = pd.concat([mapped[["mgi_id"]].reset_index(drop=True), values.reset_index(drop=True)], axis=1)
    m = m.dropna(subset=["mgi_id"]).merge(pairs, on="mgi_id", how="inner")
    if not m["hgnc_id"].is_unique:
        raise RuntimeError("one-to-one mapping produced duplicate hgnc_id")
    return m


def specificity_frame(E: np.ndarray, types: list[str]) -> tuple[pd.DataFrame, pd.Series]:
    """M8 score: celltype_atlas.specificity on a genes x types matrix."""
    return CA.specificity(pd.DataFrame(E, columns=types))
