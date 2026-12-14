"""M1 diffusion: heat kernel, random walk with restart (symmetric and stochastic forms),
signed-contrast seeds, degree-matched permutation nulls."""
from __future__ import annotations

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import expm_multiply

HEAT_T = (0.05, 0.1, 0.25, 0.5, 1.0, 2.0)          # blueprint 4.2, Model 1
RESTART_R = (0.1, 0.3, 0.5, 0.7)                   # blueprint 4.2, Model 2 (alpha = 1 - r)
CG_TOL = 1e-10


def seed_matrix(n: int, index_sets: list[np.ndarray]) -> np.ndarray:
    """Columns are unit-mass uniform seed vectors."""
    F0 = np.zeros((n, len(index_sets)))
    for k, idx in enumerate(index_sets):
        F0[idx, k] = 1.0 / len(idx)
    return F0


def signed_seed_matrix(n: int, pos_sets: list[np.ndarray], neg_sets: list[np.ndarray]) -> np.ndarray:
    """Zero-sum signed seeds: +1/|pos| on positives, -1/|neg| on negatives (blueprint Model 3)."""
    F0 = np.zeros((n, len(pos_sets)))
    for k, (p, q) in enumerate(zip(pos_sets, neg_sets)):
        F0[p, k] = 1.0 / len(p)
        F0[q, k] = -1.0 / len(q)
    return F0


def heat_kernel(L: sp.csr_matrix, F0: np.ndarray, t: float) -> np.ndarray:
    """exp(-t L) F0 by the Al-Mohy & Higham action algorithm (no eigendecomposition)."""
    return expm_multiply(-t * L, F0)


def cg_multi(matvec, B: np.ndarray, tol: float = CG_TOL, max_iter: int = 2000):
    """Conjugate gradients for several right-hand sides at once (SPD operator).
    Returns (X, iterations, max relative residual)."""
    X = np.zeros_like(B)
    R = B.copy()
    P = R.copy()
    rs = np.einsum("ij,ij->j", R, R)
    bnorm = np.sqrt(np.einsum("ij,ij->j", B, B))
    bnorm[bnorm == 0] = 1.0
    for it in range(1, max_iter + 1):
        AP = matvec(P)
        denom = np.einsum("ij,ij->j", P, AP)
        active = rs > 0
        a = np.where(active, rs / np.where(denom == 0, 1.0, denom), 0.0)
        X += P * a
        R -= AP * a
        rs_new = np.einsum("ij,ij->j", R, R)
        rel = np.sqrt(rs_new) / bnorm
        if rel.max() < tol:
            return X, it, float(rel.max())
        P = R + P * np.where(active, rs_new / np.where(rs == 0, 1.0, rs), 0.0)
        rs = rs_new
    raise RuntimeError(f"CG did not converge: max relative residual {rel.max():.2e}")


def rwr_sym(Wt: sp.csr_matrix, F0: np.ndarray, alpha: float, tol: float = CG_TOL, info: dict | None = None):
    """f = (1 - alpha) (I - alpha W~)^-1 f0, solved by CG (I - alpha W~ is SPD for 0 < alpha < 1)."""
    if not 0 < alpha < 1:
        raise ValueError("alpha must be in (0, 1)")
    B = (1 - alpha) * np.atleast_2d(F0.T).T
    X, it, res = cg_multi(lambda V: V - alpha * (Wt @ V), B, tol)
    if info is not None:
        info.update(iterations=it, max_rel_residual=res)
    return X


def rwr_stochastic(W: sp.csr_matrix, F0: np.ndarray, alpha: float, tol: float = CG_TOL):
    """Random walk with restart on the column-stochastic matrix P^T = W D^-1:
    p = (1 - alpha)(I - alpha W D^-1)^-1 p0. Conserves total probability.
    Computed through the symmetric form: p = D^1/2 [(1-alpha)(I - alpha W~)^-1] D^-1/2 p0."""
    d = np.asarray(W.sum(axis=1)).ravel()
    sq = np.sqrt(d)
    dis = sp.diags(1.0 / sq)
    Wt = (dis @ W @ dis).tocsr()
    F0 = np.atleast_2d(F0.T).T
    return sq[:, None] * rwr_sym(Wt, F0 / sq[:, None], alpha, tol)


def degree_bins(degree: np.ndarray, n_bins: int = 20) -> np.ndarray:
    """Equal-frequency degree bins (ties kept together), labelled 0..k-1."""
    q = np.unique(np.quantile(degree, np.linspace(0, 1, n_bins + 1)))
    return np.clip(np.searchsorted(q, degree, side="right") - 1, 0, len(q) - 2)


def matched_random_sets(rng: np.random.Generator, bins: np.ndarray, seed_idx: np.ndarray, B: int,
                        pool: np.ndarray | None = None) -> list[np.ndarray]:
    """B random node sets with the same degree-bin composition as ``seed_idx``."""
    pool = np.arange(len(bins)) if pool is None else pool
    by_bin = {b: pool[bins[pool] == b] for b in np.unique(bins[seed_idx])}
    need = {b: int((bins[seed_idx] == b).sum()) for b in by_bin}
    out = []
    for _ in range(B):
        out.append(np.concatenate([rng.choice(by_bin[b], size=k, replace=False) for b, k in need.items()]))
    return out


def permute_labels_within_bins(rng: np.random.Generator, bins: np.ndarray, pos: np.ndarray,
                               neg: np.ndarray, B: int):
    """Shuffle positive/negative labels among pos U neg within degree bins."""
    allidx = np.concatenate([pos, neg])
    is_pos = np.r_[np.ones(len(pos), bool), np.zeros(len(neg), bool)]
    outp, outn = [], []
    for _ in range(B):
        lab = is_pos.copy()
        for b in np.unique(bins[allidx]):
            m = np.where(bins[allidx] == b)[0]
            lab[m] = rng.permutation(lab[m])
        outp.append(allidx[lab])
        outn.append(allidx[~lab])
    return outp, outn


def null_statistics(score_fn, observed: np.ndarray, null_seed_matrices, eps: float = 1e-12,
                    exclude_seeded: bool = True) -> dict:
    """Gene-wise null mean/sd, z and empirical one-sided p, accumulated over batches of null
    seed matrices (an iterable of n x b arrays). ``score_fn`` maps a seed matrix to scores.

    With ``exclude_seeded`` (default) a draw does not contribute to gene i's null when gene i
    is itself a seed in that draw. A candidate is by definition not a seed; leaving such draws
    in puts a floor of about |seeds|/n under every empirical p and inflates the null variance.
    ``B`` is then gene-specific (``B_eff``).
    """
    n = len(observed)
    s1, s2, ge, B = np.zeros(n), np.zeros(n), np.zeros(n), np.zeros(n)
    for F0 in null_seed_matrices:
        Fn = score_fn(F0)
        keep = (F0 == 0) if exclude_seeded else np.ones(F0.shape, bool)
        Fk = np.where(keep, Fn, 0.0)
        s1 += Fk.sum(1)
        s2 += (Fk ** 2).sum(1)
        ge += ((Fn >= observed[:, None]) & keep).sum(1)
        B += keep.sum(1)
    with np.errstate(invalid="ignore", divide="ignore"):
        mu = s1 / B
        sd = np.sqrt(np.maximum(s2 / B - mu ** 2, 0.0) * B / (B - 1))
        z = (observed - mu) / (sd + eps)
        p = (1 + ge) / (B + 1)
    bad = B < 2
    for a in (mu, sd, z, p):
        a[bad] = np.nan
    return {"null_mean": mu, "null_sd": sd, "z": z, "p_emp": p, "B_eff": B}
