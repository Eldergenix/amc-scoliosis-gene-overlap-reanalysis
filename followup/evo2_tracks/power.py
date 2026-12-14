"""Power of the evA primary test (matched-set percentile statistic, locus-weighted), by simulation.

Model: per locus j there are m_j case variants; with probability pi_in one of them is the causal variant whose
Evo 2 |score| beats a matched control with probability A (AUROC); the other cases are null. Null cases in a
locus share a regional component (correlation rho). Each case has k matched controls (iid N(0,1) latent).
u_i = (#controls below case + 0.5 ties)/k; T = mean over loci of the mean u_i within the locus.
p_cons: each locus mean treated as one U(0,1) draw (valid under any within-locus correlation): Irwin-Hall.
p_lib : every case rank independent uniform on {0,1/k,...,1} (ignores LD/regional correlation; anti-conservative).
"""
from __future__ import annotations

import json, math, sys
import numpy as np
from scipy import stats as st
from scipy.special import comb

SEED = 20261130


def irwin_hall_sf(x_sum: float, n: int) -> float:
    """P(sum of n U(0,1) >= x_sum)."""
    k = np.arange(0, int(np.floor(x_sum)) + 1)
    cdf = np.sum((-1.0) ** k * comb(n, k) * (x_sum - k) ** n) / math.factorial(n) if x_sum < n else 1.0
    return float(max(0.0, min(1.0, 1.0 - cdf)))


def auroc_to_delta(a: float) -> float:
    return float(np.sqrt(2) * st.norm.ppf(a))


def auprc_binormal(delta: float, prev: float = 0.1, n: int = 200001) -> float:
    """AUPRC of an equal-variance binormal classifier at the given prevalence."""
    t = np.linspace(-8, 8 + delta, n)
    tpr = st.norm.sf(t - delta); fpr = st.norm.sf(t)
    prec = prev * tpr / (prev * tpr + (1 - prev) * fpr + 1e-300)
    order = np.argsort(tpr)
    return float(np.trapezoid(prec[order], tpr[order]))


def simulate(m: list[int], k: int, A: float, rho: float, pi_in: float = 1.0, n_sim: int = 20000,
             null_lib: np.ndarray | None = None, rng=None) -> dict:
    rng = rng or np.random.default_rng(SEED)
    L = len(m); d = auroc_to_delta(A)
    T = np.zeros(n_sim)
    for j, mj in enumerate(m):
        reg = rng.standard_normal((n_sim, 1))
        e = rng.standard_normal((n_sim, mj))
        x = np.sqrt(rho) * reg + np.sqrt(1 - rho) * e
        has = rng.random(n_sim) < pi_in
        x[has, 0] = rng.standard_normal(has.sum()) + d          # causal variant: marginal shift d vs controls
        c = rng.standard_normal((n_sim, mj, k))
        u = ((c < x[:, :, None]).sum(axis=2)) / k
        T += u.mean(axis=1) / L
    p_cons = np.array([irwin_hall_sf(t * L, L) for t in T])
    out = {"A": A, "rho": rho, "pi_in": pi_in, "power_conservative": float((p_cons < 0.05).mean()),
           "mean_T": float(T.mean())}
    if null_lib is not None:
        crit = np.quantile(null_lib, 0.95)
        out["power_liberal"] = float((T > crit).mean()); out["liberal_crit_T"] = float(crit)
    return out


def null_liberal(m: list[int], k: int, n_sim: int = 50000, rng=None) -> np.ndarray:
    rng = rng or np.random.default_rng(SEED + 1)
    L = len(m); T = np.zeros(n_sim)
    for mj in m:
        T += (rng.integers(0, k + 1, size=(n_sim, mj)) / k).mean(axis=1) / L
    return T


def run(scenarios: dict[str, list[int]], k: int = 9, A_grid=(0.58, 0.66, 0.75, 0.85, 0.95),
        rhos=(0.0, 0.5)) -> list[dict]:
    rows = []
    for name, m in scenarios.items():
        nl = null_liberal(m, k)
        for A in A_grid:
            for rho in rhos:
                r = simulate(m, k, A, rho, null_lib=nl, rng=np.random.default_rng(SEED + int(A * 1000) + int(rho * 10)))
                r.update({"scenario": name, "m_per_locus": m, "k": k}); rows.append(r)
    return rows


def min_detectable_A(m: list[int], k: int, key: str, rho: float = 0.0, target: float = 0.8) -> float | None:
    nl = null_liberal(m, k)
    for A in np.arange(0.55, 1.0001, 0.01):
        r = simulate(m, k, float(A), rho, null_lib=nl, n_sim=4000, rng=np.random.default_rng(SEED + 7))
        if r[key] >= target:
            return round(float(A), 2)
    return None


if __name__ == "__main__":
    scen = json.loads(sys.argv[1]) if len(sys.argv) > 1 else {"oracle_4_loci": [1, 1, 1, 1]}
    print(json.dumps(run(scen), indent=1))
