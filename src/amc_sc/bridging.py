"""M11: network modules, participation coefficient and set-level bridging statistics.

Definitions (fixed in CHANGELOG_m11.md, section 0):
  modules           Louvain modularity optimisation (networkx), weighted, R runs with consecutive seeds
  P_i               1 - sum_m (s_im / s_i)^2   (Guimera & Amaral 2005; s_im = weight from node i into module m)
  z_i               (s_i,own - mean_own) / sd_own, the within-module strength z-score
  T(S)              median over runs of the mean of P_i over the genes of S
"""
from __future__ import annotations

import networkx as nx
import numpy as np
import pandas as pd
import scipy.sparse as sp

from . import SEED
from . import stats as S

N_RUNS = 25
SEEDS = tuple(range(SEED, SEED + N_RUNS))
RESOLUTION = 1.0
RESOLUTION_SENSITIVITY = (0.5, 2.0)
LOUVAIN_THRESHOLD = 1e-7
B_NULL = 10_000
B_BOOT = 10_000
N_BINS = 20                       # genome-wide degree bins (M2 background-null convention)
N_BINS_FINE = 50
N_CONTRAST_BINS = 10              # degree bins among AMC genes (M2 contrast convention)
MIN_SET = 50
CONNECTOR_P = 0.62                # Guimera-Amaral boundary between peripheral (R2) and connector (R3) nodes
HUB_Z = 2.5
STREAMS = {"primary_null": 0, "bootstrap": 1, "amc_only_null": 2, "contrast": 3, "physical": 4,
           "complex_pairs": 5, "strength_bins": 6, "fine_bins": 7, "bootstrap_amc_only": 8}


def rng_for(stream: str, sub: int = 0) -> np.random.Generator:
    return np.random.default_rng([SEED, 11, STREAMS[stream], sub] if sub else [SEED, 11, STREAMS[stream]])


# ----------------------------------------------------------------------------------------------------------------
# Modules
# ----------------------------------------------------------------------------------------------------------------
def to_graph(W: sp.spmatrix) -> nx.Graph:
    return nx.from_scipy_sparse_array(sp.csr_matrix(W), edge_attribute="weight")


def canonical_labels(communities, n: int) -> np.ndarray:
    """Module index per node; modules are numbered by decreasing size, ties by smallest member index."""
    order = sorted(communities, key=lambda c: (-len(c), min(c)))
    lab = np.full(n, -1, dtype=np.int32)
    for k, c in enumerate(order):
        lab[np.fromiter(c, dtype=np.int64)] = k
    if (lab < 0).any():
        raise ValueError("partition does not cover every node")
    return lab


def louvain_labels(G: nx.Graph, seed: int, resolution: float = RESOLUTION) -> np.ndarray:
    com = nx.community.louvain_communities(G, weight="weight", resolution=resolution,
                                           threshold=LOUVAIN_THRESHOLD, seed=seed)
    return canonical_labels(com, G.number_of_nodes())


def modularity(W: sp.spmatrix, labels: np.ndarray, resolution: float = 1.0) -> float:
    """Newman modularity Q = sum_m [ w_in_m / (2m) - resolution * (s_m / 2m)^2 ] for a weighted undirected graph."""
    W = sp.csr_matrix(W)
    two_m = W.sum()
    M = membership(labels)
    S_ = W @ M                                               # node x module weights
    within = float(np.asarray(M.multiply(S_).sum()))        # = sum_m sum_{i in m} s_im  (each edge twice)
    s_mod = np.asarray(M.T @ np.asarray(W.sum(axis=1)).ravel()).ravel()
    return float(within / two_m - resolution * np.sum((s_mod / two_m) ** 2))


def membership(labels: np.ndarray) -> sp.csr_matrix:
    n, k = len(labels), int(labels.max()) + 1
    return sp.csr_matrix((np.ones(n), (np.arange(n), labels)), shape=(n, k))


def module_weights(W: sp.spmatrix, labels: np.ndarray, weighted: bool = True) -> np.ndarray:
    """Dense node x module matrix of summed edge weights (or edge counts if ``weighted`` is False)."""
    W = sp.csr_matrix(W)
    if not weighted:
        W = W.copy()
        W.data = np.ones_like(W.data)
    return np.asarray((W @ membership(labels)).todense())


def participation_coefficient(W: sp.spmatrix, labels: np.ndarray, weighted: bool = True) -> np.ndarray:
    """P_i = 1 - sum_m (s_im / s_i)^2; 0 for an isolated node."""
    Sm = module_weights(W, labels, weighted)
    s = Sm.sum(axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        frac = np.where(s[:, None] > 0, Sm / s[:, None], 0.0)
    return np.where(s > 0, 1.0 - (frac ** 2).sum(axis=1), 0.0)


def within_module_z(W: sp.spmatrix, labels: np.ndarray, weighted: bool = True) -> np.ndarray:
    """Within-module strength z-score; 0 where the module has zero variance (including single-node modules)."""
    Sm = module_weights(W, labels, weighted)
    own = Sm[np.arange(len(labels)), labels]
    z = np.zeros(len(labels))
    for m in np.unique(labels):
        idx = labels == m
        sd = own[idx].std(ddof=0)
        if sd > 0:
            z[idx] = (own[idx] - own[idx].mean()) / sd
    return z


def run_partitions(W: sp.spmatrix, seeds=SEEDS, resolution: float = RESOLUTION, n_jobs: int = 1) -> np.ndarray:
    """Label matrix (nodes x runs)."""
    G = to_graph(W)
    if n_jobs == 1:
        labs = [louvain_labels(G, s, resolution) for s in seeds]
    else:
        from joblib import Parallel, delayed
        labs = Parallel(n_jobs=n_jobs)(delayed(louvain_labels)(G, s, resolution) for s in seeds)
    return np.column_stack(labs)


def participation_matrix(W: sp.spmatrix, labels: np.ndarray, weighted: bool = True) -> np.ndarray:
    return np.column_stack([participation_coefficient(W, labels[:, r], weighted) for r in range(labels.shape[1])])


def stability(labels: np.ndarray, W: sp.spmatrix, resolution: float) -> dict:
    from sklearn.metrics import adjusted_rand_score
    R = labels.shape[1]
    ari = [adjusted_rand_score(labels[:, a], labels[:, b]) for a in range(R) for b in range(a + 1, R)]
    q = [modularity(W, labels[:, r], resolution) for r in range(R)]
    nmod = [int(labels[:, r].max()) + 1 for r in range(R)]
    return {"n_runs": int(R), "resolution": resolution, "n_modules_per_run": nmod,
            "n_modules_median": float(np.median(nmod)), "modularity_per_run": q,
            "pairwise_ari_mean": float(np.mean(ari)) if ari else None,
            "pairwise_ari_min": float(np.min(ari)) if ari else None,
            "pairwise_ari_max": float(np.max(ari)) if ari else None,
            "reference_run": int(np.argmax(q))}              # argmax returns the first (lowest seed) maximum


# ----------------------------------------------------------------------------------------------------------------
# Set statistics
# ----------------------------------------------------------------------------------------------------------------
def set_statistic(P: np.ndarray, idx: np.ndarray) -> float:
    """T(S) = median over runs (columns of P) of the mean of P over the nodes ``idx``."""
    return float(np.median(P[np.asarray(idx)].mean(axis=0)))


def set_statistics_many(P: np.ndarray, sets: np.ndarray, chunk: int = 500) -> np.ndarray:
    """T for every row of ``sets`` (B x m node indices)."""
    sets = np.asarray(sets)
    out = np.empty(len(sets))
    for lo in range(0, len(sets), chunk):
        blk = sets[lo:lo + chunk]
        out[lo:lo + len(blk)] = np.median(P[blk].mean(axis=1), axis=1)
    return out


def matched_sets(rng: np.random.Generator, bins: np.ndarray, idx: np.ndarray, B: int) -> np.ndarray:
    """B x m array of random node sets with the degree-bin composition of ``idx`` (amc_sc.diffusion convention)."""
    from . import diffusion as DF
    return np.vstack(DF.matched_random_sets(rng, bins, np.asarray(idx), B))


def empirical(null: np.ndarray, observed: float) -> dict:
    null = np.asarray(null, float)
    B = len(null)
    sd = float(null.std(ddof=1))
    return {"observed": float(observed), "null_mean": float(null.mean()), "null_sd": sd,
            "null_q025": float(np.quantile(null, 0.025)), "null_q975": float(np.quantile(null, 0.975)),
            "effect": float(observed - null.mean()),
            "z": float((observed - null.mean()) / sd) if sd > 0 else None,
            "p_upper": float((1 + (null >= observed).sum()) / (B + 1)),
            "p_lower": float((1 + (null <= observed).sum()) / (B + 1)), "B": int(B)}


def two_sided(e: dict) -> float:
    return float(min(1.0, 2 * min(e["p_upper"], e["p_lower"])))


def bootstrap_interval(P: np.ndarray, idx: np.ndarray, null_mean: float, rng: np.random.Generator,
                       B: int = B_BOOT) -> list[float]:
    """Percentile 95% interval of T* - null_mean over resamples of the set's genes with replacement."""
    idx = np.asarray(idx)
    draws = idx[rng.integers(0, len(idx), size=(B, len(idx)))]
    t = set_statistics_many(P, draws) - null_mean
    return [float(np.quantile(t, 0.025)), float(np.quantile(t, 0.975))]


def set_vs_matched_null(P: np.ndarray, idx: np.ndarray, bins: np.ndarray, rng: np.random.Generator,
                        B: int = B_NULL, null_sets: np.ndarray | None = None) -> tuple[dict, np.ndarray, np.ndarray]:
    """Observed T, degree-matched null and empirical summary. Returns (summary, null values, null sets)."""
    if null_sets is None:
        null_sets = matched_sets(rng, bins, idx, B)
    null = set_statistics_many(P, null_sets)
    return empirical(null, set_statistic(P, idx)), null, null_sets


def contrast_permutation(P: np.ndarray, pos: np.ndarray, neg: np.ndarray, bins: np.ndarray,
                         rng: np.random.Generator, B: int = B_NULL) -> dict:
    """T(pos) - T(neg) against label permutations within degree bins (bins indexed like the nodes)."""
    from . import diffusion as DF
    pp, pn = DF.permute_labels_within_bins(rng, bins, np.asarray(pos), np.asarray(neg), B)
    null = set_statistics_many(P, np.vstack(pp)) - set_statistics_many(P, np.vstack(pn))
    e = empirical(null, set_statistic(P, pos) - set_statistic(P, neg))
    e["p_two_sided"] = two_sided(e)
    return e


# ----------------------------------------------------------------------------------------------------------------
# Regression contrast (intersection vs AMC-only), M0 covariate transformation
# ----------------------------------------------------------------------------------------------------------------
M0_COVARS = ["z_log_cds", "z_log_pubmed", "z_tau", "z_loeuf"]


def zscore(x) -> np.ndarray:
    x = np.asarray(x, float)
    sd = x.std(ddof=0)
    return (x - x.mean()) / sd if sd > 0 else np.zeros_like(x)


def firth_contrast(d: pd.DataFrame, y: np.ndarray, x: np.ndarray, label: str, extra: dict | None = None,
                   min_exposed: int | None = None) -> list[dict]:
    """Firth log-odds of intersection membership for predictor ``x``: unadjusted, adjusted for the M0 covariates
    (columns of ``d`` as built by amc_sc.m0.design), and adjusted for those plus each entry of ``extra``.
    ``min_exposed``: for a binary predictor, the minimum number of exposed and of unexposed genes."""
    y = np.asarray(y, float)
    x = np.asarray(x, float)
    base = {"predictor": label, "n": int(len(y)), "n_intersection": int(y.sum()), "n_amc_only": int((1 - y).sum())}
    binary = set(np.unique(x)) <= {0.0, 1.0}
    if binary:
        base.update(n_exposed=int(x.sum()), n_exposed_intersection=int((x * y).sum()),
                    n_exposed_amc_only=int((x * (1 - y)).sum()))
    models = [("unadjusted", pd.DataFrame({"const": 1.0, "x": x}, index=d.index)),
              ("adjusted_m0_covariates", d[["const"] + M0_COVARS].assign(x=x))]
    for name, col in (extra or {}).items():
        models.append((f"adjusted_m0_covariates_plus_{name}", d[["const"] + M0_COVARS].assign(**{name: col}, x=x)))
    rows = []
    for name, X in models:
        row = {**base, "model": name, "covariate_adjusted": name != "unadjusted"}
        too_few = binary and min_exposed is not None and min(x.sum(), (1 - x).sum()) < min_exposed
        if too_few or len(np.unique(x)) < 2:
            row.update(status="not assessable", reason=f"fewer than {min_exposed} exposed or unexposed genes"
                       if too_few else "predictor is constant", odds_ratio=None, ci_low=None, ci_high=None,
                       log_or=None, se=None, p_plrt=None)
        else:
            r = S.firth_logistic(X, y, test=["x"]).set_index("term").loc["x"]
            row.update(status="ok", reason="", odds_ratio=float(np.exp(r["beta"])),
                       ci_low=float(np.exp(r["ci_low"])), ci_high=float(np.exp(r["ci_high"])),
                       log_or=float(r["beta"]), se=float(r["se"]), p_plrt=float(r["p_plrt"]))
        rows.append(row)
    return rows
