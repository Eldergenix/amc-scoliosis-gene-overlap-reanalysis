"""M8 developmental-window layer: Evo-Devo time series (E-MTAB-6814, Expression Atlas median TPM per organ and
stage), the M8 window variable, fetal-restricted calls and paralogue replacement of the CHRNG -> CHRNE type.

Definitions and thresholds are fixed in CHANGELOG_m8.md section 0 (items 5-7). M5 parsed the same resource in
``amc_sc.mechanism``; its helpers (assay groups, median extraction) are reused.
"""
from __future__ import annotations

import gzip
import json
import re

import numpy as np
import pandas as pd

from . import EXTERNAL
from . import fetch as F
from . import mechanism as ME

EVODEVO_ALL = "evodevo/E-MTAB-6814-tpms_all_genes.tsv.gz"       # complete table (M8)
EVODEVO_AMC = "evodevo/E-MTAB-6814-tpms_amc_genes.tsv.gz"       # 441 AMC genes (M5)
EVODEVO_HEADER = "evodevo/E-MTAB-6814-tpms_first16kB.tsv.gz"
GTEX = EXTERNAL / "gtex/GTEx_v8_gene_median_tpm.gct.gz"
PARALOGUE_URL = ("https://rest.ensembl.org/homology/id/homo_sapiens/{gene}"
                 "?type=paralogues;format=condensed;content-type=application/json")

WINDOWS = {"W1 embryonic (4-8 wpc)": [f"{w} week post conception" for w in (4, 5, 6, 7, 8)],
           "W2 early fetal (9-13 wpc)": [f"{w} week post conception" for w in (9, 10, 11, 12, 13)],
           "W3 mid fetal (16-19 wpc)": [f"{w} week post conception" for w in (16, 18, 19)],
           "W4 infancy/childhood": ["neonate", "infant", "toddler", "school age child"],
           "W5 adolescent/adult": ["adolescent", "young adult", "middle adult", "elderly"]}
WINDOW_ORDER = list(WINDOWS)
PRENATAL_WINDOWS = WINDOW_ORDER[:3]
ORGANS5 = ["forebrain", "heart", "kidney", "liver", "testis"]   # organs with pre- and postnatal samples
STAGE_ORDER = [s for w in WINDOW_ORDER for s in WINDOWS[w]]
TPM_EXPRESSED = 1.0        # 'expressed' threshold (same value as M5)
TPM_FETAL = 5.0            # fetal-restricted: prenatal/fetal maximum >= 5 TPM ...
TPM_ADULT_MAX = 1.0        # ... and postnatal/adult maximum < 1 TPM
REPLACEMENT_FOLD = 2.0     # paralogue: postnatal/adult maximum >= 1 TPM and >= 2 x its prenatal/fetal maximum
MIN_WINDOW_GENES = 5


def evodevo_wide() -> tuple[pd.DataFrame, str]:
    """Raw Expression Atlas table (GeneID, Gene Name, g1..g119) and which cache file it came from."""
    full = EXTERNAL / EVODEVO_ALL
    if full.exists():
        t = pd.read_csv(full, sep="\t", dtype=str)
        if t.columns[0] != "GeneID":
            raise RuntimeError("Evo-Devo full table: unexpected header")
        return t, "complete table"
    with gzip.open(EXTERNAL / EVODEVO_HEADER, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
    t = pd.read_csv(EXTERNAL / EVODEVO_AMC, sep="\t", header=None, dtype=str)
    if t.shape[1] != len(header) or header[0] != "GeneID":
        raise RuntimeError("Evo-Devo AMC extract does not match the header of the source file")
    t.columns = header
    return t, "AMC-gene extract cached by M5"


def evodevo_tidy(wide: pd.DataFrame, groups: pd.DataFrame) -> pd.DataFrame:
    """gene x organ x stage: median TPM (missing cell = 0, as in M5). Stages outside the M8 windows raise."""
    gcols = [c for c in wide.columns if c in set(groups["group"])]
    if len(gcols) != len(groups):
        raise RuntimeError("Evo-Devo assay groups in the TPM table do not match the configuration file")
    vals = wide[gcols].apply(lambda col: col.map(ME._median_value)).fillna(0.0)
    vals.index = wide["GeneID"].to_numpy()
    vals = vals[~vals.index.duplicated()]
    long = vals.rename_axis(index="ensembl_gene_id", columns="group").stack().rename("median_tpm").reset_index()
    long = long.merge(groups[["group", "stage", "organ", "prenatal"]], on="group", how="left")
    unknown = sorted(set(long["stage"]) - set(STAGE_ORDER))
    if unknown:
        raise RuntimeError(f"Evo-Devo stages without an M8 window: {unknown}")
    w = {s: k for k, ss in WINDOWS.items() for s in ss}
    long["window"] = long["stage"].map(w)
    long["stage_index"] = long["stage"].map({s: i for i, s in enumerate(STAGE_ORDER)})
    return long.sort_values(["ensembl_gene_id", "organ", "stage_index"]).reset_index(drop=True)[
        ["ensembl_gene_id", "organ", "stage", "stage_index", "window", "prenatal", "group", "median_tpm"]]


def window_table(tidy: pd.DataFrame) -> pd.DataFrame:
    """Per gene: window profile M(w), peak window, expressed flag, prenatal-bias index (five organs)."""
    t = tidy[tidy["organ"].isin(ORGANS5)].assign(x=lambda d: np.log2(1 + d["median_tpm"]))
    per = t.groupby(["ensembl_gene_id", "organ", "window"])["x"].mean()
    M = per.groupby(["ensembl_gene_id", "window"]).mean().unstack("window")[WINDOW_ORDER]
    peak = pd.Series(np.array(WINDOW_ORDER)[np.argmax(M.to_numpy(), axis=1)], index=M.index)   # ties: earliest
    mx = t.groupby("ensembl_gene_id")["median_tpm"].max()
    pp = t.groupby(["ensembl_gene_id", "organ", "prenatal"])["x"].mean().unstack("prenatal")
    pb = (pp[True] - pp[False]).groupby("ensembl_gene_id").mean()
    out = M.add_prefix("M_").assign(max_tpm_5organs=mx, expressed=mx >= TPM_EXPRESSED, peak_window=peak,
                                    prenatal_bias=pb)
    out.loc[~out["expressed"], "peak_window"] = "not expressed"
    out["peak_prenatal"] = out["peak_window"].isin(PRENATAL_WINDOWS)
    return out.reset_index()


def merge_small_windows(peak: pd.Series, min_genes: int = MIN_WINDOW_GENES) -> pd.Series:
    """Merge peak-window categories with fewer than ``min_genes`` genes into the neighbouring window (the next
    later one; the last window merges into the previous one). Repeats until every category is large enough."""
    order = [w for w in WINDOW_ORDER]
    lab = {w: w for w in order}
    cur = peak.map(lab)
    while True:
        counts = cur.value_counts()
        cats = sorted(set(cur), key=lambda c: min(order.index(w) for w in order if lab[w] == c))
        small = [c for c in cats if counts[c] < min_genes]
        if not small or len(cats) <= 1:
            return cur
        c = small[0]
        k = cats.index(c)
        target = cats[k + 1] if k + 1 < len(cats) else cats[k - 1]
        merged = " + ".join(sorted({c, target}, key=lambda z: z))
        for w in order:
            if lab[w] in (c, target):
                lab[w] = merged
        cur = peak.map(lab)


def organ_extremes(tidy: pd.DataFrame) -> pd.DataFrame:
    """Per gene and organ (five organs): maximum prenatal and maximum postnatal median TPM."""
    t = tidy[tidy["organ"].isin(ORGANS5)]
    e = t.groupby(["ensembl_gene_id", "organ", "prenatal"])["median_tpm"].max().unstack("prenatal")
    return e.rename(columns={True: "prenatal_max_tpm", False: "postnatal_max_tpm"}).reset_index()


def fetal_restricted(fetal_max, adult_max) -> np.ndarray:
    return (np.asarray(fetal_max, float) >= TPM_FETAL) & (np.asarray(adult_max, float) < TPM_ADULT_MAX)


def replacement(fetal_max, adult_max) -> np.ndarray:
    f, a = np.asarray(fetal_max, float), np.asarray(adult_max, float)
    return (a >= TPM_EXPRESSED) & (a >= REPLACEMENT_FOLD * f)


def gtex_muscle() -> pd.Series:
    """GTEx v8 median TPM in 'Muscle - Skeletal' by Ensembl gene ID (version removed; PAR_Y rows dropped)."""
    g = pd.read_csv(GTEX, sep="\t", skiprows=2, usecols=["Name", "Muscle - Skeletal"])
    g = g[~g["Name"].str.contains("_PAR_Y")]
    s = pd.Series(g["Muscle - Skeletal"].to_numpy(float), index=g["Name"].str.split(".").str[0])
    return s[~s.index.duplicated()].rename("gtex_muscle_tpm")


def paralogue_name(gene: str) -> str:
    return f"ensembl/paralogues/{gene}.json"


def fetch_paralogues(genes: list[str]) -> dict[str, str]:
    """Ensembl Compara paralogues (REST), one cached response per gene. Returns failures {gene: error}."""
    fails = {}
    for g in genes:
        try:
            F.fetch(PARALOGUE_URL.format(gene=g), paralogue_name(g), timeout=120)
        except F.FetchError as exc:
            fails[g] = str(exc)[:200]
    return fails


def load_paralogues(genes: list[str]) -> tuple[pd.DataFrame, list[str]]:
    """(gene, paralogue, type, taxonomy level) from the cache; second value: genes without a cached response."""
    rows, missing = [], []
    for g in genes:
        p = EXTERNAL / paralogue_name(g)
        if not p.exists():
            missing.append(g)
            continue
        data = json.loads(p.read_text()).get("data", [])
        for h in (data[0]["homologies"] if data else []):
            if h.get("species") == "homo_sapiens" and re.fullmatch(r"ENSG\d{11}", h.get("id", "")):
                rows.append({"ensembl_gene_id": g, "paralogue_ensembl_id": h["id"], "paralogue_type": h.get("type"),
                             "taxonomy_level": h.get("taxonomy_level")})
    cols = ["ensembl_gene_id", "paralogue_ensembl_id", "paralogue_type", "taxonomy_level"]
    df = pd.DataFrame(rows, columns=cols).drop_duplicates(cols[:2]).reset_index(drop=True)
    return df, missing
