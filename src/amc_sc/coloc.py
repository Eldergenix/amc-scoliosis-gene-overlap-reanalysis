"""Colocalisation with approximate Bayes factors under one causal variant per trait (M27, secondary S6).

Wakefield approximate Bayes factor per variant: with z = beta / se, V = se^2 and prior effect variance W,
r = W / (V + W) and log ABF = 0.5 * (log(1 - r) + r z^2).  The five hypotheses H0..H4 (no association; trait 1
only; trait 2 only; both, different variants; both, one shared variant) are combined with prior probabilities
p1, p2 (a variant is causal for trait 1 / trait 2) and p12 (for both).
"""
from __future__ import annotations

import numpy as np
from scipy.special import logsumexp


def log_abf(beta, se, prior_sd: float) -> np.ndarray:
    beta, se = np.asarray(beta, dtype=float), np.asarray(se, dtype=float)
    v, w = se ** 2, prior_sd ** 2
    r = w / (v + w)
    return 0.5 * (np.log(1 - r) + r * (beta / se) ** 2)


def _logdiff(a: float, b: float) -> float:
    """log(exp(a) - exp(b)) for a >= b."""
    if b >= a:
        return -np.inf
    return a + np.log1p(-np.exp(b - a))


def coloc_abf(l1, l2, p1: float = 1e-4, p2: float = 1e-4, p12: float = 1e-5) -> dict:
    """Posterior probabilities of H0..H4 from per-variant log ABFs of two traits over the same variants."""
    l1, l2 = np.asarray(l1, dtype=float), np.asarray(l2, dtype=float)
    if l1.shape != l2.shape:
        raise ValueError("the two traits must be given on the same variants")
    s1, s2, s12 = logsumexp(l1), logsumexp(l2), logsumexp(l1 + l2)
    lh = np.array([0.0, np.log(p1) + s1, np.log(p2) + s2,
                   np.log(p1) + np.log(p2) + _logdiff(s1 + s2, s12), np.log(p12) + s12])
    pp = np.exp(lh - logsumexp(lh))
    return {f"PP_H{i}": float(pp[i]) for i in range(5)} | {"n_variants": int(l1.size)}
