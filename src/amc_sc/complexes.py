"""M11 secondary analyses: physical complexes (CORUM, Complex Portal), physical interaction network
(BioPlex 3.0, HuRI as deposited in IntAct) and fetal protein detection (Human Proteome Map)."""
from __future__ import annotations

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats as st
from scipy.sparse.csgraph import connected_components

from . import stats as S

MIN_AMC_PER_COMPLEX = 3
MIN_EXPOSED = 10
B_PERM = 10_000


# ----------------------------------------------------------------------------------------------------------------
# Complexes
# ----------------------------------------------------------------------------------------------------------------
def membership_matrix(long: pd.DataFrame, genes: list[str]) -> tuple[sp.csr_matrix, list[str]]:
    """Binary genes x complexes matrix for the complexes that contain at least one of ``genes``."""
    sub = long[long["hgnc_id"].isin(set(genes))].drop_duplicates(["complex_id", "hgnc_id"])
    cids = sorted(sub["complex_id"].unique())
    gi = {g: i for i, g in enumerate(genes)}
    ci = {c: i for i, c in enumerate(cids)}
    M = sp.csr_matrix((np.ones(len(sub)), (sub["hgnc_id"].map(gi).to_numpy(), sub["complex_id"].map(ci).to_numpy())),
                      shape=(len(genes), len(cids)))
    return M, cids


def cocomplex_adjacency(M: sp.csr_matrix) -> np.ndarray:
    """A[i, j] = 1 if genes i != j share at least one complex."""
    A = np.asarray((M @ M.T).todense()) > 0
    np.fill_diagonal(A, False)
    return A.astype(float)


def pair_density(A: np.ndarray, member: np.ndarray) -> np.ndarray:
    """Share of within-set gene pairs that are adjacent in A. ``member``: (B x n) or (n,) 0/1 labels."""
    L = np.atleast_2d(np.asarray(member, float))
    k = L.sum(axis=1)
    pairs = np.einsum("bi,ij,bj->b", L, A, L) / 2.0
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(k > 1, pairs / (k * (k - 1) / 2.0), np.nan)


def pair_density_contrast(A: np.ndarray, y: np.ndarray, rng: np.random.Generator, B: int = B_PERM) -> dict:
    """density(intersection) - density(AMC-only) against unrestricted label permutations among the AMC genes."""
    y = np.asarray(y, float)
    obs_i, obs_a = float(pair_density(A, y)[0]), float(pair_density(A, 1 - y)[0])
    perm = np.vstack([rng.permutation(y) for _ in range(B)])
    null = pair_density(A, perm) - pair_density(A, 1 - perm)
    obs = obs_i - obs_a
    p_up = float((1 + (null >= obs).sum()) / (B + 1))
    p_lo = float((1 + (null <= obs).sum()) / (B + 1))
    return {"density_intersection": obs_i, "density_amc_only": obs_a, "difference": obs,
            "pairs_intersection": int(round(float(y @ A @ y) / 2)), "pairs_amc_only": int(round(float((1 - y) @ A @ (1 - y)) / 2)),
            "n_intersection": int(y.sum()), "n_amc_only": int((1 - y).sum()),
            "null_mean": float(null.mean()), "null_sd": float(null.std(ddof=1)), "p_upper": p_up, "p_lower": p_lo,
            "p_two_sided": float(min(1.0, 2 * min(p_up, p_lo))), "B": int(B)}


def complex_scan(long: pd.DataFrame, genes: list[str], y: np.ndarray, min_amc: int = MIN_AMC_PER_COMPLEX
                 ) -> pd.DataFrame:
    """Per-complex Fisher exact test (two-sided) of intersection vs AMC-only membership among ``genes``.
    Complexes with identical member sets among ``genes`` are merged into one test."""
    y = np.asarray(y, int)
    M, cids = membership_matrix(long, genes)
    names = long.drop_duplicates("complex_id").set_index("complex_id")["complex_name"]
    Md = np.asarray(M.todense()).astype(bool)
    seen: dict[bytes, list[int]] = {}
    for j in range(Md.shape[1]):
        if Md[:, j].sum() >= min_amc:
            seen.setdefault(Md[:, j].tobytes(), []).append(j)
    n1, n0 = int(y.sum()), int((1 - y).sum())
    rows = []
    for cols in seen.values():
        m = Md[:, cols[0]]
        a, b = int((m & (y == 1)).sum()), int((m & (y == 0)).sum())
        odds, p = st.fisher_exact([[a, b], [n1 - a, n0 - b]], alternative="two-sided")
        rows.append({"complex_id": cids[cols[0]], "complex_name": names[cids[cols[0]]],
                     "merged_complex_ids": "|".join(cids[j] for j in cols), "n_merged": len(cols),
                     "n_amc_genes": a + b, "n_intersection": a, "n_amc_only": b,
                     "odds_ratio_sample": float(odds), "p_fisher": float(p),
                     "member_hgnc_ids": ";".join(g for g, f in zip(genes, m) if f)})
    out = pd.DataFrame(rows, columns=["complex_id", "complex_name", "merged_complex_ids", "n_merged", "n_amc_genes",
                                      "n_intersection", "n_amc_only", "odds_ratio_sample", "p_fisher",
                                      "member_hgnc_ids"])
    out["q_bh_within_scan"] = S.bh_fdr(out["p_fisher"].to_numpy(float)) if len(out) else []
    return out.sort_values(["p_fisher", "complex_id"]).reset_index(drop=True)


# ----------------------------------------------------------------------------------------------------------------
# Physical interaction network
# ----------------------------------------------------------------------------------------------------------------
def union_graph(pair_tables: dict[str, pd.DataFrame]) -> tuple[pd.DataFrame, pd.DataFrame, sp.csr_matrix, dict]:
    """Union of gene-pair tables -> (edge table with one flag per source, node table, adjacency of the largest
    connected component, counts). Unweighted."""
    allp = pd.concat([t.assign(source=k) for k, t in pair_tables.items()], ignore_index=True)
    e = allp.drop_duplicates(["g1", "g2"])[["g1", "g2"]].sort_values(["g1", "g2"]).reset_index(drop=True)
    for k, t in pair_tables.items():
        key = set(zip(t["g1"], t["g2"]))
        e[f"in_{k}"] = [(a, b) in key for a, b in zip(e["g1"], e["g2"])]
    ids = np.unique(np.r_[e["g1"].to_numpy(), e["g2"].to_numpy()])
    pos = pd.Series(np.arange(len(ids)), index=ids)
    i, j = pos[e["g1"]].to_numpy(), pos[e["g2"]].to_numpy()
    n = len(ids)
    W = sp.coo_matrix((np.ones(2 * len(e)), (np.r_[i, j], np.r_[j, i])), shape=(n, n)).tocsr()
    ncomp, lab = connected_components(W, directed=False)
    keep = np.where(lab == np.argmax(np.bincount(lab)))[0]
    W = W[keep][:, keep].tocsr()
    W.sort_indices()
    nodes = pd.DataFrame({"hgnc_id": ids[keep], "degree": np.diff(W.indptr)})
    counts = {"pairs_per_source": {k: int(len(t)) for k, t in pair_tables.items()}, "pairs_union": int(len(e)),
              "nodes_union": int(n), "components": int(ncomp), "nodes_largest_component": int(len(keep)),
              "edges_largest_component": int(W.nnz // 2)}
    return e, nodes, W, counts


# ----------------------------------------------------------------------------------------------------------------
# Fetal protein detection
# ----------------------------------------------------------------------------------------------------------------
def fetal_detection(values: pd.DataFrame, groups: pd.DataFrame, genes: pd.DataFrame) -> pd.DataFrame:
    """One row per gene of ``genes`` (hgnc_id, approved_symbol, partition): detection (value > 0) in every fetal
    assay group of the proteome map; genes without a row in the map are 'not detected'."""
    fetal = groups[groups["fetal"]]
    out = genes[["hgnc_id", "approved_symbol", "partition"]].copy()
    out["has_row_in_map"] = out["hgnc_id"].isin(values.index)
    v = values.reindex(out["hgnc_id"]).fillna(0.0)
    for g, lab in zip(fetal["group"], fetal["label"]):
        tissue = lab.split(";")[1].strip().replace(" ", "_")
        out[f"detected_fetal_{tissue}"] = (v[g].to_numpy() > 0)
    cols = [c for c in out.columns if c.startswith("detected_fetal_")]
    out["n_fetal_tissues_detected"] = out[cols].sum(axis=1).astype(int)
    out["detected_any_fetal_tissue"] = out["n_fetal_tissues_detected"] > 0
    adult = groups[~groups["fetal"]]["group"].tolist()
    out["detected_any_adult_sample"] = (v[adult].to_numpy() > 0).any(axis=1)
    return out.reset_index(drop=True)
