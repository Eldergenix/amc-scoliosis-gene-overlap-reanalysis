"""M2-A: persistent homology of disease gene sets on the primary interactome.

Metrics: diffusion distance (heat kernel of the normalized Laplacian, expm_multiply) and weighted
shortest-path distance (edge length -log w). Vietoris-Rips persistence with ripser; statistics,
Betti curves, Wasserstein distances, equal-size subsampling, degree-matched nulls, and
representative H1 cycles (shortest loop through the birth edge).
"""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp
from scipy.optimize import linear_sum_assignment
from scipy.sparse.csgraph import dijkstra
from scipy.sparse.linalg import expm_multiply

from . import SEED

R_SUBSAMPLES = 20          # equal-size subsamples of the larger set (fixed in CHANGELOG_m2 section 0)
N_CONTRAST_BINS = 10       # degree bins among the AMC genes for the contrast null
N_BACKGROUND_BINS = 20     # genome-wide degree bins for the background null (M1 convention)
N_GRID = 256               # Betti-curve grid points
STREAM_CONTRAST, STREAM_OBSERVED = 1, 0   # seed-sequence stream identifiers


# ------------------------------------------------------------------ distances
def heat_columns(L: sp.csr_matrix, idx: np.ndarray, t: float, chunk: int = 512) -> np.ndarray:
    """Columns exp(-tL) e_i for i in idx, shape (n, len(idx)); Al-Mohy & Higham action algorithm."""
    n = L.shape[0]
    idx = np.asarray(idx)
    out = np.empty((n, len(idx)))
    A = (-t * L).tocsr()
    for s in range(0, len(idx), chunk):
        cols = idx[s:s + chunk]
        E = np.zeros((n, len(cols)))
        E[cols, np.arange(len(cols))] = 1.0
        out[:, s:s + len(cols)] = expm_multiply(A, E)
    return out


def gram_to_distance(G: np.ndarray) -> np.ndarray:
    """Euclidean distances from a Gram matrix: d_ij^2 = g_ii + g_jj - 2 g_ij (clipped at 0)."""
    g = np.diag(G)
    D2 = g[:, None] + g[None, :] - 2.0 * G
    D2 = 0.5 * (D2 + D2.T)
    np.maximum(D2, 0.0, out=D2)
    D = np.sqrt(D2)
    np.fill_diagonal(D, 0.0)
    return D


def diffusion_distance(Hcols: np.ndarray) -> np.ndarray:
    """Pairwise diffusion distance between the nodes whose heat-kernel columns are given (n x k)."""
    return gram_to_distance(Hcols.T @ Hcols)


def edge_length_graph(W: sp.csr_matrix) -> sp.csr_matrix:
    """Edge length -log(w); weights must lie in (0, 1)."""
    if W.data.min() <= 0 or W.data.max() >= 1:
        raise ValueError("edge weights must lie strictly between 0 and 1 for -log(w) lengths")
    G = W.copy().tocsr()
    G.data = -np.log(G.data)
    return G


def shortest_path_rows(G: sp.csr_matrix, sources: np.ndarray) -> np.ndarray:
    """Weighted shortest-path lengths from ``sources`` to every node (Dijkstra)."""
    return dijkstra(G, directed=False, indices=np.asarray(sources))


def symmetrize(D: np.ndarray) -> np.ndarray:
    D = 0.5 * (D + D.T)
    np.fill_diagonal(D, 0.0)
    return D


# ------------------------------------------------------------------ persistence
def rips(D: np.ndarray, maxdim: int = 1) -> list[np.ndarray]:
    """Vietoris-Rips persistence diagrams (list over dimensions, rows = (birth, death))."""
    from ripser import ripser
    return [np.asarray(d, float).reshape(-1, 2) for d in ripser(D, distance_matrix=True, maxdim=maxdim)["dgms"]]


def finite_bars(dgm: np.ndarray) -> np.ndarray:
    dgm = np.asarray(dgm, float).reshape(-1, 2)
    return dgm[np.isfinite(dgm[:, 1])]


def lifetimes(dgm: np.ndarray) -> np.ndarray:
    f = finite_bars(dgm)
    return f[:, 1] - f[:, 0]


def total_persistence(dgm: np.ndarray) -> float:
    return float(lifetimes(dgm).sum())


def persistence_entropy(dgm: np.ndarray) -> float:
    """E = -sum (l_i / L) log(l_i / L) over finite bars with positive length; 0 for an empty diagram."""
    l = lifetimes(dgm)
    l = l[l > 0]
    if len(l) == 0:
        return 0.0
    p = l / l.sum()
    return float(-(p * np.log(p)).sum())


def betti_curve(dgm: np.ndarray, grid: np.ndarray) -> np.ndarray:
    """Number of bars alive at each grid value: birth <= eps < death (infinite bars never die)."""
    dgm = np.asarray(dgm, float).reshape(-1, 2)
    if len(dgm) == 0:
        return np.zeros(len(grid), int)
    return ((dgm[:, 0][None, :] <= grid[:, None]) & (grid[:, None] < dgm[:, 1][None, :])).sum(1)


def wasserstein(dgm1: np.ndarray, dgm2: np.ndarray, q: float = 1.0) -> float:
    """Order-q Wasserstein distance between two diagrams (finite bars), Euclidean ground metric,
    unmatched points sent to the diagonal: (min over matchings of sum cost^q)^(1/q).
    q = 1 is persim.wasserstein's definition."""
    a, b = finite_bars(dgm1), finite_bars(dgm2)
    n, m = len(a), len(b)
    if n == 0 and m == 0:
        return 0.0
    da = (a[:, 1] - a[:, 0]) / np.sqrt(2.0)          # distance to the diagonal
    db = (b[:, 1] - b[:, 0]) / np.sqrt(2.0)
    C = np.zeros((n + m, n + m))
    if n and m:
        C[:n, :m] = np.sqrt(((a[:, None, :] - b[None, :, :]) ** 2).sum(-1)) ** q
    C[:n, m:] = (da ** q)[:, None]
    C[n:, :m] = (db ** q)[None, :]
    r, c = linear_sum_assignment(C)
    return float(C[r, c].sum() ** (1.0 / q))


def diagram_statistics(dgms: list[np.ndarray], D: np.ndarray) -> dict:
    """Scalar statistics of one point set."""
    iu = np.triu_indices(len(D), 1)
    mpd = float(D[iu].mean())
    out = {"n_points": int(len(D)), "mean_pairwise_distance": mpd}
    for k, dg in enumerate(dgms):
        l = lifetimes(dg)
        out[f"h{k}_n_bars"] = int(len(l))
        out[f"h{k}_total_persistence"] = float(l.sum())
        out[f"h{k}_max_persistence"] = float(l.max()) if len(l) else 0.0
        out[f"h{k}_entropy"] = persistence_entropy(dg)
    if len(dgms) > 1:
        out["h1_total_persistence_normalized"] = out["h1_total_persistence"] / mpd
    return out


def stat_keys(maxdim: int) -> list[str]:
    keys = ["mean_pairwise_distance"]
    for k in range(maxdim + 1):
        keys += [f"h{k}_n_bars", f"h{k}_total_persistence", f"h{k}_max_persistence", f"h{k}_entropy"]
    return keys + ["h1_total_persistence_normalized"]


W_KEYS = ["w1_h0", "w1_h1", "w2_h0", "w2_h1"]


def wasserstein_block(dg_a: list[np.ndarray], dg_b: list[np.ndarray]) -> dict:
    return {"w1_h0": wasserstein(dg_a[0], dg_b[0], 1), "w1_h1": wasserstein(dg_a[1], dg_b[1], 1),
            "w2_h0": wasserstein(dg_a[0], dg_b[0], 2), "w2_h1": wasserstein(dg_a[1], dg_b[1], 2)}


# ------------------------------------------------------------------ between-set contrast
def contrast_statistics(D: np.ndarray, pos: np.ndarray, neg: np.ndarray, rng: np.random.Generator,
                        maxdim_full: int = 1, n_sub: int = R_SUBSAMPLES) -> dict:
    """Between-set statistics for index sets ``pos`` and ``neg`` into the distance matrix ``D``.

    full_*  : statistic(pos) - statistic(neg) on the complete sets, and Wasserstein distances.
    sub_*   : the larger set is subsampled ``n_sub`` times to the size of the smaller set; the
              differences (pos minus neg) and the Wasserstein distances are averaged.
    """
    Dp, Dn = D[np.ix_(pos, pos)], D[np.ix_(neg, neg)]
    dgp, dgn = rips(Dp, maxdim_full), rips(Dn, maxdim_full)
    sp_, sn_ = diagram_statistics(dgp, Dp), diagram_statistics(dgn, Dn)
    out = {f"full_diff_{k}": sp_[k] - sn_[k] for k in stat_keys(maxdim_full)}
    out.update({f"full_{k}": v for k, v in wasserstein_block(dgp, dgn).items()})
    big, small, sign = (pos, neg, 1.0) if len(pos) >= len(neg) else (neg, pos, -1.0)
    m = len(small)
    if len(big) == m:
        subs = [big]
    else:
        subs = [np.sort(rng.choice(big, size=m, replace=False)) for _ in range(n_sub)]
    Ds = D[np.ix_(small, small)]
    dgs = [d for d in (dgn if sign > 0 else dgp)[:2]]
    ss = diagram_statistics(dgs, Ds)
    keys = stat_keys(1)
    acc = {k: 0.0 for k in keys + W_KEYS}
    for sub in subs:
        Db = D[np.ix_(sub, sub)]
        dgb = rips(Db, 1)
        sb = diagram_statistics(dgb, Db)
        for k in keys:
            acc[k] += sign * (sb[k] - ss[k])
        for k, v in wasserstein_block(dgb, dgs).items():
            acc[k] += v
    out.update({f"sub_diff_{k}": acc[k] / len(subs) for k in keys})
    out.update({f"sub_{k}": acc[k] / len(subs) for k in W_KEYS})
    return out


def task_rng(stream: int, b: int) -> np.random.Generator:
    """Independent, reproducible generator for task ``b`` of a named stream."""
    return np.random.default_rng([SEED, stream, b])


def empirical_p(null: np.ndarray, observed: float) -> dict:
    """Upper- and lower-tail empirical p with the +1 correction, null mean/sd and z."""
    null = np.asarray(null, float)
    B = len(null)
    sd = float(null.std(ddof=1)) if B > 1 else float("nan")
    return {"observed": float(observed), "null_mean": float(null.mean()), "null_sd": sd,
            "z": float((observed - null.mean()) / sd) if sd and sd > 0 else float("nan"),
            "p_upper": float((1 + (null >= observed).sum()) / (B + 1)),
            "p_lower": float((1 + (null <= observed).sum()) / (B + 1)), "B": int(B)}


def _contrast_task(D, pos, neg, b, maxdim_full):
    return contrast_statistics(D, pos, neg, task_rng(STREAM_CONTRAST, b), maxdim_full)


def contrast_null(D: np.ndarray, perm_pos: list[np.ndarray], perm_neg: list[np.ndarray],
                  maxdim_full: int = 1, n_jobs: int = 1) -> list[dict]:
    """Recompute the between-set statistics for each label permutation (local indices into D)."""
    from joblib import Parallel, delayed
    return Parallel(n_jobs=n_jobs, max_nbytes=None)(delayed(_contrast_task)(D, p, q, b, maxdim_full)
                                   for b, (p, q) in enumerate(zip(perm_pos, perm_neg)))


def _set_task(D, maxdim):
    return diagram_statistics(rips(D, maxdim), D)


def set_null(distance_matrices, maxdim: int = 1, n_jobs: int = 1) -> list[dict]:
    """Own statistics of each null set (iterable of distance matrices)."""
    from joblib import Parallel, delayed
    return Parallel(n_jobs=n_jobs, max_nbytes=None)(delayed(_set_task)(D, maxdim) for D in distance_matrices)


# ------------------------------------------------------------------ representative cycles
def h1_generators(D: np.ndarray, dgm1: np.ndarray, top: int = 5) -> list[dict]:
    """Representative cycles of the ``top`` longest-lived H1 classes.

    Method: the birth edge (u, v) of a class born at b is the pair whose distance equals b
    (ripser works in float32, so the match is made in float32). The cycle is that edge plus the
    shortest path (summed distance) from u to v in the Rips graph of edges shorter than b.
    A cycle through the birth edge is a class born at b; it coincides with the persistence
    generator only modulo earlier-born classes. Generators are not unique.
    """
    f = finite_bars(dgm1)
    if len(f) == 0:
        return []
    order = np.argsort(-(f[:, 1] - f[:, 0]), kind="stable")[:top]
    D32 = D.astype(np.float32)
    iu = np.triu_indices(len(D), 1)
    out = []
    for rank, o in enumerate(order, 1):
        b, d = f[o]
        diff = np.abs(D32[iu].astype(float) - b)
        j = int(np.argmin(diff))
        u, v = int(iu[0][j]), int(iu[1][j])
        ties = int((diff == diff[j]).sum())
        A = np.where(D32 < np.float32(b), D, 0.0)          # strictly earlier edges; 0 = no edge
        A[u, v] = A[v, u] = 0.0
        dist, pred = dijkstra(sp.csr_matrix(A), directed=False, indices=u, return_predecessors=True)
        if not np.isfinite(dist[v]):
            raise RuntimeError("birth-edge endpoints are not connected below the birth value")
        path = [v]
        while path[-1] != u:
            path.append(int(pred[path[-1]]))
        cyc = path[::-1]                                   # u ... v, closed by the birth edge (v, u)
        out.append({"rank": rank, "birth": float(b), "death": float(d), "persistence": float(d - b),
                    "birth_edge": [u, v], "birth_edge_ties": ties, "cycle": cyc,
                    "path_length": float(dist[v]), "birth_edge_length": float(D[u, v])})
    return out
