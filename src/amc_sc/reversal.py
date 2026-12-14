"""Signature reversal scoring against L1000 level-5 profiles and the M24 class comparison (CHANGELOG_m24.md 0.6-0.7).

reversal = -Spearman correlation between a disease signature (moderated t) and a drug signature (level-5 z-scores)
over the landmark genes present in both.  Positive = the drug moves expression opposite to the disease contrast.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import rankdata


# ------------------------------------------------------------------------------------------------- scores
def _row_standardise(x: np.ndarray) -> np.ndarray:
    x = x - x.mean(1, keepdims=True)
    norm = np.sqrt((x ** 2).sum(1, keepdims=True))
    norm[norm == 0] = np.nan
    return x / norm


def reversal_spearman(disease: np.ndarray, profiles: np.ndarray, block: int = 20000) -> np.ndarray:
    """-Spearman(disease, profile) for every row of ``profiles`` (signatures x genes, same gene order)."""
    d = rankdata(np.asarray(disease, float))
    d = (d - d.mean()) / np.sqrt(((d - d.mean()) ** 2).sum())
    out = np.empty(profiles.shape[0])
    for a in range(0, profiles.shape[0], block):
        r = rankdata(np.asarray(profiles[a:a + block], np.float64), axis=1)
        out[a:a + block] = -(_row_standardise(r) @ d)
    return out


def reversal_cosine(disease: np.ndarray, profiles: np.ndarray, block: int = 20000) -> np.ndarray:
    """-cosine(disease, profile) for every row of ``profiles``."""
    d = np.asarray(disease, float)
    d = d / np.sqrt((d ** 2).sum())
    out = np.empty(profiles.shape[0])
    for a in range(0, profiles.shape[0], block):
        p = np.asarray(profiles[a:a + block], np.float64)
        n = np.sqrt((p ** 2).sum(1))
        n[n == 0] = np.nan
        out[a:a + block] = -(p @ d) / n
    return out


def parse_dose_um(s: pd.Series) -> pd.Series:
    """Numeric dose in micromolar from LINCS ``pert_idose`` strings such as '10.0 um' (other units -> NaN)."""
    parts = s.astype(str).str.strip().str.extract(r"^([0-9.]+)\s*(um|µm)$", flags=2)
    return pd.to_numeric(parts[0], errors="coerce")


def aggregate_to_drug(score: np.ndarray, sig: pd.DataFrame, rule: str = "max_dose") -> pd.Series:
    """Drug-level score (index = pert_id).

    ``sig`` has one row per signature in the order of ``score`` with columns pert_id, cell_id, dose_um.
    max_dose : within a cell line the mean over the signatures at the highest dose tested there (all time points),
               then the median over cell lines.
    all_doses: within a cell line the median over all signatures, then the median over cell lines.
    """
    df = sig[["pert_id", "cell_id", "dose_um"]].copy()
    df["score"] = score
    df = df[np.isfinite(df["score"])]
    if rule == "max_dose":
        df = df[np.isfinite(df["dose_um"])]
        top = df.groupby(["pert_id", "cell_id"], sort=True)["dose_um"].transform("max")
        per_cell = df[df["dose_um"] == top].groupby(["pert_id", "cell_id"], sort=True)["score"].mean()
    elif rule == "all_doses":
        per_cell = df.groupby(["pert_id", "cell_id"], sort=True)["score"].median()
    else:
        raise ValueError(rule)
    return per_cell.groupby(level="pert_id", sort=True).median()


def standardise(s: pd.Series) -> pd.Series:
    """z-score over all compounds (population standard deviation)."""
    return (s - s.mean()) / s.std(ddof=0)


# ------------------------------------------------------------------------------------------------ classes
def drug_classes(pairs: pd.DataFrame, relevant_hgnc: set[str]) -> pd.DataFrame:
    """Class of every M5 database drug for a set of relevant genes.

    passing  = at least one SAFE row and no REJECTED row among the relevant genes;
    rejected = at least one REJECTED row and no SAFE row; both = at least one of each.
    Drugs with only NEEDS_MANUAL_REVIEW rows get no class and are not returned.
    """
    d = pairs[(pairs["source_type"] == "database") & pairs["hgnc_id"].isin(relevant_hgnc)
              & pairs["filter_status"].isin(["SAFE", "REJECTED"])]
    g = d.groupby("chembl_id", sort=True)

    def genes(status: str) -> pd.Series:
        sub = d[d["filter_status"] == status].groupby("chembl_id", sort=True)["target_gene"].apply(
            lambda s: ";".join(sorted(set(s))))
        return sub

    out = pd.DataFrame({"drug": g["drug"].first(),
                        "n_safe_rows": g["filter_status"].apply(lambda s: int((s == "SAFE").sum())),
                        "n_rejected_rows": g["filter_status"].apply(lambda s: int((s == "REJECTED").sum()))})
    out["safe_genes"] = genes("SAFE").reindex(out.index).fillna("")
    out["rejected_genes"] = genes("REJECTED").reindex(out.index).fillna("")
    out["drug_class"] = np.where((out["n_safe_rows"] > 0) & (out["n_rejected_rows"] > 0), "both",
                                 np.where(out["n_safe_rows"] > 0, "passing", "rejected"))
    return out.reset_index()


# -------------------------------------------------------------------------------------------------- tests
def auroc(x: np.ndarray, y: np.ndarray) -> float:
    """P(X > Y) + 0.5 P(X = Y) = Mann-Whitney U / (n_x n_y)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    r = rankdata(np.concatenate([x, y]))
    u = r[: x.size].sum() - x.size * (x.size + 1) / 2.0
    return float(u / (x.size * y.size))


def mwu_permutation(x: np.ndarray, y: np.ndarray, n_perm: int = 200_000, seed=42, batch: int = 5000) -> dict:
    """One-sided Mann-Whitney test (x greater) with a label-permutation p-value: (1 + #(U* >= U)) / (B + 1)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    n1, n2 = x.size, y.size
    r = rankdata(np.concatenate([x, y]))
    u = r[:n1].sum() - n1 * (n1 + 1) / 2.0
    rng = np.random.default_rng(seed)
    ge = 0
    done = 0
    while done < n_perm:
        b = min(batch, n_perm - done)
        idx = np.argsort(rng.random((b, n1 + n2)), axis=1)[:, :n1]
        u_star = r[idx].sum(1) - n1 * (n1 + 1) / 2.0
        ge += int((u_star >= u - 1e-9).sum())
        done += b
    return {"u": float(u), "auroc": float(u / (n1 * n2)), "p_one_sided": (1 + ge) / (n_perm + 1),
            "n_perm": int(n_perm), "n_x": int(n1), "n_y": int(n2)}


def auroc_bootstrap_ci(x: np.ndarray, y: np.ndarray, n_boot: int = 10_000, seed=(42, 24, 1)) -> tuple[float, float]:
    """Percentile 95 % interval of the AUROC; units resampled within class."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    rng = np.random.default_rng(list(seed) if isinstance(seed, (tuple, list)) else seed)
    vals = np.empty(n_boot)
    for b in range(n_boot):
        vals[b] = auroc(x[rng.integers(0, x.size, x.size)], y[rng.integers(0, y.size, y.size)])
    lo, hi = np.quantile(vals, [0.025, 0.975])
    return float(lo), float(hi)
