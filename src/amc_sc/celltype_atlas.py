"""M8 cell-type atlas layer: load fetal atlas aggregates, un-roll ontology roll-ups, specificity scores, panel map
and the omnibus test. Pure processing: every input is read from the cache under data/raw/external/.

Atlas C: Cao et al. 2020 (GEO GSE156793 S6/S7, author aggregates per organ-specific cell type).
Atlas L: human embryonic limb cell atlas (CELLxGENE dataset e595c979-...), CZ CELLxGENE Discover summary cube,
         tissues forelimb + hindlimb (reduced API responses cached by the M8 fetch layer).
The design (panel map, score, test) is fixed in CHANGELOG_m8.md section 0.
"""
from __future__ import annotations

import gzip
import json
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.stats as st

from . import EXTERNAL, SEED
from . import stats as S

CAO_DIR = EXTERNAL / "cao2020"
CAO_EXPR = CAO_DIR / "GSE156793_S6_gene_expression_celltype.txt.gz"
CAO_FRAC = CAO_DIR / "GSE156793_S7_gene_fraction_celltype.txt.gz"
WMG_DIR = EXTERNAL / "cellxgene"
LIMB_TISSUES = {"UBERON:0002102": "forelimb", "UBERON:0002103": "hindlimb"}
LIMB_DATASET_ID = "e595c979-c2de-4dad-8c02-8334a8e56de6"
CL_FILE = WMG_DIR / "CL-ontology-v2024-04-05.json.gz"
MIN_CELLS = 50                      # atlas L: minimum own cells (pooled) for a cell type to enter the reference set

PANEL = ["skeletal myocyte", "tenocyte/fibroblast", "chondrocyte", "osteoblast", "notochord/sclerotome",
         "motor neuron", "proprioceptive sensory neuron", "Schwann cell"]
# Panel entry -> own Cell Ontology terms pooled (atlas L). Fixed in the design before outcomes were joined.
PANEL_L = {"skeletal myocyte": ["CL:0000187"],
           "tenocyte/fibroblast": ["CL:0000388", "CL:0000057", "CL:1001609"],
           "chondrocyte": ["CL:0000138", "CL:1001607", "CL:0000743"],
           "osteoblast": ["CL:0000062"],
           "Schwann cell": ["CL:0002573"]}
# Alternative maps (secondary sensitivity 3c)
PANEL_L_ALT = {**PANEL_L, "skeletal myocyte": ["CL:0000187", "CL:0000515", "CL:0000056"],
               "tenocyte/fibroblast": ["CL:0000388"]}
PANEL_C = {"skeletal myocyte": "Muscle-Skeletal muscle cells", "tenocyte/fibroblast": "Muscle-Stromal cells",
           "Schwann cell": "Muscle-Schwann cells"}
NOT_ASSESSED_REASON = {
    "notochord/sclerotome": "no notochord or sclerotome label in either atlas",
    "motor neuron": "no motor-neuron label: the limb contains no motor-neuron somata and Cao 2020 sampled no spinal cord",
    "proprioceptive sensory neuron": "no dorsal-root-ganglion or proprioceptor label in either atlas"}
MARKERS = {"skeletal myocyte": ["MYOG", "ACTC1", "MYH3"], "tenocyte/fibroblast": ["SCX", "TNMD", "COL1A1"],
           "chondrocyte": ["SOX9", "ACAN", "COL2A1"], "osteoblast": ["RUNX2", "SP7"], "Schwann cell": ["SOX10", "MPZ"]}


# ----------------------------------------------------------------------------------------------- atlas C (Cao 2020)
def load_cao() -> tuple[pd.DataFrame, pd.DataFrame]:
    """(TPM-like expression, fraction of cells expressing): genes (Ensembl ID without version) x 172 cell types."""
    out = []
    for p in (CAO_EXPR, CAO_FRAC):
        t = pd.read_csv(p)
        t.index = t.pop("RowID").str.split(".").str[0].rename("ensembl_gene_id")
        if not t.index.is_unique:
            raise RuntimeError("Cao 2020: Ensembl IDs are not unique after removing the version suffix")
        out.append(t.astype(float))
    if list(out[0].columns) != list(out[1].columns) or not out[0].index.equals(out[1].index):
        raise RuntimeError("Cao 2020: S6 and S7 do not share rows and columns")
    return out[0], out[1]


# ------------------------------------------------------------------------------- ontology roll-up and its inversion
def descendant_matrix(terms: list[str], ancestors: dict[str, set[str]]) -> np.ndarray:
    """B[d, c] = 1 if term d equals c or c is an ancestor of d (d's cells are counted in c's rolled-up value)."""
    B = np.zeros((len(terms), len(terms)))
    for i, d in enumerate(terms):
        for j, c in enumerate(terms):
            if d == c or c in ancestors.get(d, ()):
                B[i, j] = 1.0
    return B


def unroll(rolled: np.ndarray, B: np.ndarray) -> np.ndarray:
    """Invert rolled = own @ B (rows: genes or a single vector; columns: terms)."""
    return np.linalg.solve(B.T, np.atleast_2d(rolled).T).T


def load_cl_ancestors(path: Path = CL_FILE) -> dict[str, set[str]]:
    with gzip.open(path, "rt") as fh:
        cl = json.load(fh)
    return {k: set(v.get("ancestors", ())) for k, v in cl.items()}


def limb_batches() -> list[Path]:
    return sorted((WMG_DIR / "wmg_limb").glob("batch_*.json.gz"))


def parse_limb(payloads: list[dict], annotated: dict[str, dict[str, str]], ancestors: dict[str, set[str]]
               ) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """Un-roll and pool the limb tissues.

    payloads: reduced API responses (snapshot_id, expression_summary[gene][tissue][term].aggregated{me,n,pc}).
    annotated: tissue -> {term id: label} as listed by /filters.
    Returns (long table gene x own cell type: sum_expr, n_expr; cell-type table: cl_id, label, n_cells per tissue;
    check record). Raises if the per-gene closure (own expressing cells sum to the tissue total) fails.
    """
    snaps = {p["snapshot_id"] for p in payloads}
    if len(snaps) != 1:
        raise RuntimeError(f"CELLxGENE batches come from different snapshots: {sorted(snaps)}")
    genes = sorted({g for p in payloads for g in p["expression_summary"]})
    gi = {g: k for k, g in enumerate(genes)}
    frames, ct_rows = [], []
    check = {"snapshot_id": snaps.pop(), "n_genes": len(genes), "tissues": {}}
    for tis, tname in LIMB_TISSUES.items():
        terms = sorted(annotated[tname])
        ti = {c: k for k, c in enumerate(terms)}
        Sr = np.zeros((len(genes), len(terms)))            # rolled sum of normalized expression
        Nr = np.zeros((len(genes), len(terms)))            # rolled number of expressing cells
        tot_n = np.zeros(len(genes))                       # expressing cells in the tissue (tissue_stats)
        totals: dict[str, set[int]] = {}
        for p in payloads:
            for g, d in p["expression_summary"].items():
                for c, v in d.get(tis, {}).items():
                    a = v["aggregated"]
                    if c == "tissue_stats":
                        tot_n[gi[g]] = a["n"]
                    elif c in ti:
                        Nr[gi[g], ti[c]] = a["n"]
                        Sr[gi[g], ti[c]] = a["me"] * a["n"]
                        if a["n"] > 0 and a.get("pc", 0) > 0:
                            totals.setdefault(c, set()).add(int(round(a["n"] / a["pc"])))
        # Cells per term = n / pc. For a term without annotated descendants this is the same for every gene. For a
        # rolled-up term the API's denominator counts only the descendant cell types in which the gene is detected,
        # so n / pc varies and its maximum (a gene detected in every descendant type) is the rolled-up total; the
        # totals are checked against the API's own label counts and by the closure below.
        B = descendant_matrix(terms, ancestors)
        leaf = B.sum(0) == 1
        amb = {c: sorted(v) for c, v in totals.items() if len(v) > 1 and leaf[ti[c]]}
        if amb:
            raise RuntimeError(f"{tname}: inconsistent cell totals n/pc for terms {amb}")
        rolled_total = np.array([max(totals[c]) if c in totals else 0 for c in terms], float)
        lab = {}
        for p in payloads:
            for c, v in p.get("cell_type_labels", {}).get(tis, {}).items():
                lab[c] = v.get("aggregated", v).get("total_count")
        bad = {c: (int(rolled_total[ti[c]]), lab[c]) for c in terms if lab.get(c) is not None
               and lab[c] != rolled_total[ti[c]]}
        if bad:
            raise RuntimeError(f"{tname}: cell totals differ from the API label counts: {bad}")
        own_total = unroll(rolled_total, B)[0]
        if "tissue_stats" in lab and lab["tissue_stats"] is not None and round(own_total.sum()) != lab["tissue_stats"]:
            raise RuntimeError(f"{tname}: own cell counts sum to {own_total.sum()}, tissue has {lab['tissue_stats']}")
        No, So = unroll(Nr, B), unroll(Sr, B)
        if np.abs(No - np.round(No)).max() > 1e-6 or No.min() < -1e-6 or own_total.min() < -1e-6:
            raise RuntimeError(f"{tname}: un-rolled counts are not non-negative integers (ontology version mismatch)")
        if So.min() < -1e-6 * max(1.0, Sr.max()):
            raise RuntimeError(f"{tname}: un-rolled expression sums are negative")
        No, So = np.round(No), np.clip(So, 0.0, None)
        So[No == 0] = 0.0                 # no expressing cell: the sum is exactly zero (removes float residue)
        if not np.array_equal(No.sum(1), tot_n):
            bad = int((No.sum(1) != tot_n).sum())
            raise RuntimeError(f"{tname}: closure failed for {bad} genes (own expressing cells != tissue total)")
        if (No > own_total[None, :] + 1e-9).any():
            raise RuntimeError(f"{tname}: more expressing cells than cells in a cell type")
        check["tissues"][tname] = {"n_annotated_terms": len(terms), "cells": int(round(own_total.sum())),
                                   "genes_closure_checked": int(len(genes))}
        for c in terms:
            ct_rows.append({"tissue": tname, "cl_id": c, "label": annotated[tname][c],
                            "n_cells": int(round(own_total[ti[c]])), "n_cells_rolled_up": int(rolled_total[ti[c]])})
        f = pd.DataFrame({"ensembl_gene_id": np.repeat(genes, len(terms)), "cl_id": np.tile(terms, len(genes)),
                          "sum_expr": So.ravel(), "n_expr": No.ravel()})
        frames.append(f)
    long = pd.concat(frames).groupby(["ensembl_gene_id", "cl_id"], as_index=False, sort=True)[["sum_expr", "n_expr"]].sum()
    cts = pd.DataFrame(ct_rows)
    return long, cts, check


def load_limb() -> tuple[pd.DataFrame, pd.DataFrame, dict] | None:
    """Atlas L from the cache; None if no batch has been retrieved."""
    files = limb_batches()
    if not files or not CL_FILE.exists():
        return None
    annotated = {}
    for tname in LIMB_TISSUES.values():
        fd = json.loads((WMG_DIR / f"wmg_filters_{tname}.json").read_text())["filter_dims"]
        ds = [d["id"] for d in fd["datasets"]]
        if ds != [LIMB_DATASET_ID]:
            raise RuntimeError(f"tissue {tname} is not a single-dataset tissue any more: {ds}")
        annotated[tname] = {k: v for d in fd["cell_type_terms"] for k, v in d.items()}
    payloads = []
    for p in files:
        with gzip.open(p, "rt") as fh:
            payloads.append(json.load(fh))
    return parse_limb(payloads, annotated, load_cl_ancestors())


def limb_matrices(long: pd.DataFrame, cts: pd.DataFrame, groups: dict[str, list[str]], min_cells: int = MIN_CELLS
                  ) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Pool own terms into panel groups and return (mean expression over all cells, fraction of cells expressing,
    cell-type table) for the reference set: panel groups plus every other own term with >= min_cells cells."""
    n_cells = cts.groupby("cl_id")["n_cells"].sum()
    label = cts.drop_duplicates("cl_id").set_index("cl_id")["label"]
    member = {c: g for g, cs in groups.items() for c in cs}
    key = long["cl_id"].map(lambda c: member.get(c, c))
    agg = long.assign(cell_type=key).groupby(["ensembl_gene_id", "cell_type"], sort=True)[["sum_expr", "n_expr"]].sum()
    tot = n_cells.groupby(lambda c: member.get(c, c)).sum()
    keep = sorted(c for c in tot.index if c in groups or tot[c] >= min_cells)
    keep = [c for c in keep if tot[c] > 0]
    sums = agg["sum_expr"].unstack("cell_type")[keep]
    nexp = agg["n_expr"].unstack("cell_type")[keep]
    E, Fr = sums / tot[keep], nexp / tot[keep]
    names = {c: (c if c in groups else f"{label[c]} [{c}]") for c in keep}
    table = pd.DataFrame({"cell_type": [names[c] for c in keep], "n_cells": [int(tot[c]) for c in keep],
                          "panel_entry": [c if c in groups else "" for c in keep],
                          "cl_terms": ["|".join(groups[c]) if c in groups else c for c in keep]})
    return E.rename(columns=names), Fr.rename(columns=names), table


# ----------------------------------------------------------------------------------------------- specificity score
def specificity(E: pd.DataFrame) -> tuple[pd.DataFrame, pd.Series]:
    """z-score of each gene's expression across cell types (population SD). Genes with SD 0 get z = 0 and are
    flagged undetected (second return value)."""
    X = E.to_numpy(float)
    mu, sd = X.mean(1, keepdims=True), X.std(1, ddof=0, keepdims=True)
    flat = sd[:, 0] == 0
    Z = np.where(flat[:, None], 0.0, (X - mu) / np.where(sd == 0, 1.0, sd))
    return pd.DataFrame(Z, index=E.index, columns=E.columns), pd.Series(flat, index=E.index, name="undetected")


# -------------------------------------------------------------------------------------------------- omnibus test
def block_test(X: pd.DataFrame, y: np.ndarray, block: list[str]) -> dict:
    """Penalized likelihood-ratio test that the coefficients of ``block`` are jointly zero (Firth model; the
    restricted fit keeps the Jeffreys penalty of the full design)."""
    cols = list(X.columns)
    Xm, y = X.to_numpy(float), np.asarray(y, float)
    beta, cov, pll, _ = S._firth_fit(Xm, y)
    idx = tuple(cols.index(c) for c in block)
    _, _, pll0, _ = S._firth_fit(Xm, y, fixed_zero=idx)
    lr = max(0.0, 2 * (pll - pll0))
    b = beta[list(idx)]
    Sx = np.atleast_2d(np.cov(Xm[:, list(idx)], rowvar=False, ddof=1))
    sd_lp = float(np.sqrt(max(0.0, b @ Sx @ b)))
    return {"chi2": float(lr), "df": len(block), "p": float(st.chi2.sf(lr, len(block))),
            "composite_log_or_per_sd": sd_lp, "composite_or_per_sd": float(np.exp(sd_lp)),
            "partial_r2_cox_snell": float(1 - np.exp(-lr / len(y))), "beta": dict(zip(cols, beta.tolist()))}


def composite_bootstrap(X: pd.DataFrame, y: np.ndarray, block: list[str], B: int = 2000, seed: int = SEED) -> dict:
    """Percentile interval of the composite odds ratio per SD; rows resampled within each outcome group."""
    rng = np.random.default_rng(seed)
    cols = list(X.columns)
    idx = [cols.index(c) for c in block]
    Xm, y = X.to_numpy(float), np.asarray(y, float)
    i1, i0 = np.flatnonzero(y == 1), np.flatnonzero(y == 0)
    vals, failed = [], 0
    for _ in range(B):
        take = np.concatenate([rng.choice(i1, len(i1)), rng.choice(i0, len(i0))])
        try:
            beta, *_ = S._firth_fit(Xm[take], y[take])
        except (RuntimeError, np.linalg.LinAlgError):
            failed += 1
            continue
        b = beta[idx]
        Sx = np.atleast_2d(np.cov(Xm[take][:, idx], rowvar=False, ddof=1))
        vals.append(np.exp(np.sqrt(max(0.0, b @ Sx @ b))))
    lo, hi = np.percentile(vals, [2.5, 97.5]) if vals else (np.nan, np.nan)
    return {"ci_low": float(lo), "ci_high": float(hi), "B": B, "failed_replicates": failed}


def null_calibration(X: pd.DataFrame, y: np.ndarray, block: list[str], B: int = 2000, seed: int = SEED) -> dict:
    """Parametric bootstrap of the block statistic under the fitted null (block coefficients held at zero):
    outcomes are redrawn from the restricted fit and the penalized LR statistic is recomputed. Checks the
    chi-square reference distribution of ``block_test``. Added after the primary result was seen (see changelog)."""
    rng = np.random.default_rng(seed)
    cols = list(X.columns)
    idx = tuple(cols.index(c) for c in block)
    Xm, y = X.to_numpy(float), np.asarray(y, float)
    obs = block_test(X, y, block)["chi2"]
    beta0, *_ = S._firth_fit(Xm, y, fixed_zero=idx)
    p0 = 1.0 / (1.0 + np.exp(-(Xm @ beta0)))
    stats, failed = [], 0
    for _ in range(B):
        ys = (rng.random(len(y)) < p0).astype(float)
        try:
            _, _, pll, _ = S._firth_fit(Xm, ys)
            _, _, pll_r, _ = S._firth_fit(Xm, ys, fixed_zero=idx)
        except (RuntimeError, np.linalg.LinAlgError):
            failed += 1
            continue
        stats.append(max(0.0, 2 * (pll - pll_r)))
    stats = np.array(stats)
    return {"p_parametric_bootstrap": float((1 + (stats >= obs).sum()) / (1 + len(stats))),
            "null_mean_chi2": float(stats.mean()), "null_q95_chi2": float(np.quantile(stats, 0.95)),
            "chi2_q95_reference": float(st.chi2.ppf(0.95, len(block))), "B": B, "failed_replicates": failed}
