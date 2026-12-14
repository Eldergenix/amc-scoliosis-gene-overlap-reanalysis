"""M15: positive-unlabelled learning on the AMC gene list.

Parts
* network on a dated STRING release with the M1 construction, and leave-self-out / fold-restricted diffusion
  features from the kernel K = (1 - alpha)(I - alpha W~)^-1 (``diffusion.rwr_sym``);
* non-traditional classifier of Elkan & Noto (2008) with out-of-fold scores and the class-prior correction;
* AUROC with DeLong covariance and a Monte Carlo permutation test.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats as st
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedKFold

from . import SEED
from . import diffusion as DF
from . import network as NW

ALPHA = 0.7                 # modal M1 selection (results/m1/m1_params.json); not re-tuned
N_REPEATS, N_SPLITS, C_REG = 20, 5, 1.0
N_PERM = 100_000
FLOOR = 1e-15               # guard for log10 of a kernel mean


# ------------------------------------------------------------------------------------------------- network
def protein_to_hgnc_by_value(hgnc: pd.DataFrame, aliases_path) -> pd.Series:
    """STRING protein -> HGNC ID through STRING's alias file, recognising aliases by value: an alias that is a
    current HGNC ID first, otherwise an alias that is an Ensembl gene ID of the HGNC table (as
    ``network.protein_to_hgnc``, whose alias source names exist in v12.0 only)."""
    al = pd.read_csv(aliases_path, sep="\t", comment="#", header=None, names=["protein", "alias", "source"], dtype=str)
    valid = set(hgnc["hgnc_id"])
    out: dict[str, str] = {}
    by_hid = al[al["alias"].str.startswith("HGNC:", na=False)]
    for p, a in zip(by_hid["protein"], by_hid["alias"]):
        if a in valid:
            out.setdefault(p, a)
    ensg = dict(zip(hgnc["ensembl_gene_id"].dropna(), hgnc.loc[hgnc["ensembl_gene_id"].notna(), "hgnc_id"]))
    by_gene = al[al["alias"].str.startswith("ENSG", na=False)]
    for p, a in zip(by_gene["protein"], by_gene["alias"]):
        if p not in out and a in ensg:
            out[p] = ensg[a]
    return pd.Series(out, name="hgnc_id")


def edges_from_links(p2g: pd.Series, links_path, threshold: float = 0.40) -> tuple[pd.DataFrame, dict]:
    """Same steps as ``network.build_edges`` with the protein map passed in."""
    kept, n_rows, n_pairs_any = [], 0, 0
    for ch in pd.read_csv(links_path, sep=" ", chunksize=2_000_000):
        n_rows += len(ch)
        ch = ch[ch["protein1"] < ch["protein2"]]
        n_pairs_any += len(ch)
        s = NW.no_textmining_score(ch)
        ch = ch.loc[s >= threshold, ["protein1", "protein2"]].assign(score=s[s >= threshold])
        ch["g1"] = ch["protein1"].map(p2g)
        ch["g2"] = ch["protein2"].map(p2g)
        ch = ch.dropna(subset=["g1", "g2"])
        kept.append(ch[ch["g1"] != ch["g2"]][["g1", "g2", "score"]])
    e = pd.concat(kept, ignore_index=True)
    lo = np.where(e["g1"] < e["g2"], e["g1"], e["g2"])
    hi = np.where(e["g1"] < e["g2"], e["g2"], e["g1"])
    e = pd.DataFrame({"g1": lo, "g2": hi, "score": e["score"].to_numpy()})
    e = e.groupby(["g1", "g2"], as_index=False)["score"].max()
    return e, {"string_rows": int(n_rows), "string_protein_pairs": int(n_pairs_any),
               "proteins_mapped_to_hgnc": int(len(p2g)), "gene_edges": int(len(e)), "threshold": threshold}


def kernel_columns(Wt, cols: np.ndarray, alpha: float = ALPHA, batch: int = 128) -> np.ndarray:
    """K[:, cols] for K = (1 - alpha)(I - alpha W~)^-1."""
    n = Wt.shape[0]
    out = np.empty((n, len(cols)))
    for a in range(0, len(cols), batch):
        c = cols[a:a + batch]
        F0 = np.zeros((n, len(c)))
        F0[c, np.arange(len(c))] = 1.0
        out[:, a:a + len(c)] = DF.rwr_sym(Wt, F0, alpha)
    return out


def network_block(nodes: pd.DataFrame, W, amc_ids: list[str], pos_ids: list[str], sonly_ids: list[str],
                  alpha: float = ALPHA) -> dict:
    """Kernel quantities needed for leak-free features.

    Returns node table (strength, k_int_all = mean_j K[i, j] over all positives j, k_sonly = the same over the
    scoliosis-only seeds) and K_AP = K[AMC genes in network, positives in network] with the two ID lists.
    """
    Wt, _ = NW.normalized_operators(W)
    pos = pd.Series(np.arange(len(nodes)), index=nodes["hgnc_id"])
    p_in = [g for g in pos_ids if g in pos.index]
    a_in = [g for g in amc_ids if g in pos.index]
    s_in = [g for g in sonly_ids if g in pos.index]
    KP = kernel_columns(Wt, pos[p_in].to_numpy(), alpha)
    ks = DF.rwr_sym(Wt, DF.seed_matrix(len(nodes), [pos[s_in].to_numpy()]), alpha)[:, 0]
    tab = pd.DataFrame({"hgnc_id": nodes["hgnc_id"].to_numpy(), "strength": nodes["strength"].to_numpy(float),
                        "k_int_all": KP.mean(axis=1), "k_sonly": ks})
    return {"nodes": tab, "K_AP": KP[pos[a_in].to_numpy()], "rows": np.array(a_in), "cols": np.array(p_in),
            "n_pos_seeds": len(p_in), "n_sonly_seeds": len(s_in), "alpha": alpha}


def rwr_int_feature(K_AP: np.ndarray, rows: np.ndarray, cols: np.ndarray, amc_ids: np.ndarray,
                    train: np.ndarray) -> np.ndarray:
    """log10 mean_{j in positives, j in train, j != i} K[i, j] for every gene of ``amc_ids`` (NaN if not a node).

    ``train`` is a boolean mask over ``amc_ids``. A gene never seeds its own feature, and genes outside the
    training mask never seed anybody's feature.
    """
    where = {g: k for k, g in enumerate(amc_ids)}
    col_train = np.array([train[where[g]] for g in cols])
    tot = K_AP[:, col_train].sum(axis=1)
    cnt = np.full(len(rows), int(col_train.sum()), float)
    colpos = {g: k for k, g in enumerate(cols)}
    for r, g in enumerate(rows):
        k = colpos.get(g)
        if k is not None and col_train[k]:
            tot[r] -= K_AP[r, k]
            cnt[r] -= 1
    out = np.full(len(amc_ids), np.nan)
    with np.errstate(divide="ignore", invalid="ignore"):
        val = np.log10(np.maximum(tot / cnt, FLOOR))
    out[[where[g] for g in rows]] = val
    return out


# ----------------------------------------------------------------------------------------------- classifier
def _prep(Xtr: np.ndarray):
    med = np.nanmedian(Xtr, axis=0)
    med = np.where(np.isnan(med), 0.0, med)
    Xi = np.where(np.isnan(Xtr), med, Xtr)
    mu, sd = Xi.mean(0), Xi.std(0, ddof=0)
    sd = np.where(sd == 0, 1.0, sd)
    return med, mu, sd


def _apply(X: np.ndarray, med, mu, sd) -> np.ndarray:
    return (np.where(np.isnan(X), med, X) - mu) / sd


def fit_logistic(X: np.ndarray, s: np.ndarray, C: float = C_REG) -> dict:
    """Median imputation, standardisation and L2 logistic regression; parameters from ``X`` only."""
    med, mu, sd = _prep(X)
    lr = LogisticRegression(C=C, solver="lbfgs", max_iter=5000, tol=1e-10)
    lr.fit(_apply(X, med, mu, sd), s)
    return {"med": med, "mu": mu, "sd": sd, "coef": lr.coef_[0].copy(), "intercept": float(lr.intercept_[0])}


def predict(fit: dict, X: np.ndarray) -> np.ndarray:
    z = _apply(X, fit["med"], fit["mu"], fit["sd"]) @ fit["coef"] + fit["intercept"]
    return 1.0 / (1.0 + np.exp(-z))


def assemble(static: pd.DataFrame, columns: list[str], net: dict | None, train: np.ndarray) -> np.ndarray:
    """Feature matrix in the order of ``columns``; 'net_rwr_int' is computed for the given training mask."""
    cols = []
    for c in columns:
        if c == "net_rwr_int":
            cols.append(rwr_int_feature(net["K_AP"], net["rows"], net["cols"], static.index.to_numpy(), train))
        else:
            cols.append(static[c].to_numpy(float))
    return np.column_stack(cols)


def oof_scores(static: pd.DataFrame, columns: list[str], s: np.ndarray, net: dict | None = None,
               n_repeats: int = N_REPEATS, n_splits: int = N_SPLITS, seed: int = SEED, C: float = C_REG) -> np.ndarray:
    """(n_repeats x n_genes) out-of-fold g(x) = P(s = 1 | x). Every quantity that touches labels or other genes
    (seeds of the network feature, imputation medians, scaling, coefficients) comes from the training fold."""
    n = len(static)
    out = np.full((n_repeats, n), np.nan)
    for r in range(n_repeats):
        skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=seed + r)
        for tr, te in skf.split(np.zeros(n), s):
            mask = np.zeros(n, bool)
            mask[tr] = True
            X = assemble(static, columns, net, mask)
            out[r, te] = predict(fit_logistic(X[tr], s[tr], C), X[te])
    return out


def elkan_noto(g: np.ndarray, s: np.ndarray) -> dict:
    """c = mean g over labelled genes (estimator e1); p = P(y = 1 | x, s = 0) = (1 - c)/c * g/(1 - g), capped at 1."""
    c = float(g[s == 1].mean())
    with np.errstate(divide="ignore"):
        p = np.minimum(1.0, (1 - c) / c * g / (1 - g))
    return {"c": c, "p": p, "share_positive_among_unlabelled": float(p[s == 0].mean())}


def elkan_noto_bootstrap(g: np.ndarray, s: np.ndarray, B: int = 2000, seed: int = SEED) -> dict:
    """Percentile intervals for c and the implied share, resampling genes (scores held fixed: no refit)."""
    rng = np.random.default_rng(seed)
    n = len(g)
    cs, sh = np.empty(B), np.empty(B)
    for b in range(B):
        i = rng.integers(0, n, n)
        e = elkan_noto(g[i], s[i])
        cs[b], sh[b] = e["c"], e["share_positive_among_unlabelled"]
    q = lambda a: [float(np.quantile(a, 0.025)), float(np.quantile(a, 0.975))]
    return {"c_ci95": q(cs), "share_ci95": q(sh), "B": B}


# ----------------------------------------------------------------------------------------------------- AUROC
def auroc(score: np.ndarray, y: np.ndarray) -> float:
    r = st.rankdata(score)
    n1 = int(y.sum())
    n0 = len(y) - n1
    return float((r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def delong(scores: np.ndarray, y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """AUROCs of k score vectors (rows) on the same cases and their covariance matrix (DeLong et al. 1988)."""
    S = np.atleast_2d(np.asarray(scores, float))
    y = np.asarray(y).astype(bool)
    Xp, Xn = S[:, y], S[:, ~y]
    m, n = Xp.shape[1], Xn.shape[1]
    psi = (Xp[:, :, None] > Xn[:, None, :]) + 0.5 * (Xp[:, :, None] == Xn[:, None, :])
    v10, v01 = psi.mean(axis=2), psi.mean(axis=1)
    auc = v10.mean(axis=1)
    s10 = np.atleast_2d(np.cov(v10, ddof=1))
    s01 = np.atleast_2d(np.cov(v01, ddof=1))
    return auc, s10 / m + s01 / n


def delong_ci(score: np.ndarray, y: np.ndarray, level: float = 0.95) -> tuple[float, float, float]:
    auc, cov = delong(score, y)
    z = st.norm.ppf(0.5 + level / 2)
    se = float(np.sqrt(cov[0, 0]))
    return float(auc[0]), max(0.0, float(auc[0] - z * se)), min(1.0, float(auc[0] + z * se))


def delong_paired(a: np.ndarray, b: np.ndarray, y: np.ndarray) -> dict:
    auc, cov = delong(np.vstack([a, b]), y)
    d = float(auc[0] - auc[1])
    var = float(cov[0, 0] + cov[1, 1] - 2 * cov[0, 1])
    if var <= 0:
        return {"auroc_a": float(auc[0]), "auroc_b": float(auc[1]), "difference": d, "ci95": [d, d],
                "p_two_sided": None, "p_one_sided_a_above_b": None}
    se = np.sqrt(var)
    z = d / se
    return {"auroc_a": float(auc[0]), "auroc_b": float(auc[1]), "difference": d,
            "ci95": [float(d - 1.959963984540054 * se), float(d + 1.959963984540054 * se)],
            "p_two_sided": float(2 * st.norm.sf(abs(z))), "p_one_sided_a_above_b": float(st.norm.sf(z))}


def perm_p_auroc(score: np.ndarray, y: np.ndarray, B: int = N_PERM, seed: int = SEED, chunk: int = 10_000) -> dict:
    """One-sided Monte Carlo permutation p for AUROC > 0.5: p = (1 + #{null >= observed}) / (B + 1)."""
    r = st.rankdata(score)
    n1 = int(y.sum())
    n0 = len(y) - n1
    obs = (r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)
    rng = np.random.default_rng(seed)
    ge = 0
    for a in range(0, B, chunk):
        b = min(chunk, B - a)
        perm = rng.permuted(np.tile(r, (b, 1)), axis=1)[:, :n1]
        null = (perm.sum(axis=1) - n1 * (n1 + 1) / 2) / (n1 * n0)
        ge += int((null >= obs - 1e-12).sum())
    return {"auroc": float(obs), "p_one_sided": float((1 + ge) / (B + 1)), "n_perm": B, "n_pos": n1, "n_neg": n0}


def evaluate(score: np.ndarray, y: np.ndarray, comparator: np.ndarray | None = None, B: int = N_PERM,
             seed: int = SEED) -> dict:
    """AUROC, DeLong interval, permutation p and (optionally) the paired DeLong comparison."""
    y = np.asarray(y).astype(int)
    out = {"n": int(len(y)), "n_events": int(y.sum())}
    if y.sum() == 0 or y.sum() == len(y):
        return {**out, "auroc": None, "ci95": [None, None], "p_perm_one_sided": None}
    a, lo, hi = delong_ci(score, y)
    pp = perm_p_auroc(score, y, B, seed)
    out.update({"auroc": a, "ci95": [lo, hi], "p_perm_one_sided": pp["p_one_sided"]})
    if comparator is not None:
        d = delong_paired(score, comparator, y)
        out.update({"auroc_comparator": d["auroc_b"], "difference": d["difference"], "difference_ci95": d["ci95"],
                    "p_difference_two_sided": d["p_two_sided"], "p_difference_one_sided": d["p_one_sided_a_above_b"]})
    return out
