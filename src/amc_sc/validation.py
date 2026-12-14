"""M1 validation: nested, stratified cross-validation of diffusion rankings.

Task 1  A-intersect-S vs background: held-out intersection genes ranked against all
        non-intersection genes, seeded with the training intersection genes only.
Task 2  A-intersect-S vs A-only inside AMC: signed seeds from training AMC genes, held-out
        AMC genes scored.
Hyperparameters are chosen by inner CV on training genes only; held-out genes never
enter seeds, selection, or the edge weights (which use no labels at all).
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats as st
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import StratifiedKFold

from . import SEED
from . import diffusion as DF

TOPK = (25, 50, 100, 200)
METHODS = {"heat": [("heat", t) for t in DF.HEAT_T], "rwr": [("rwr", 1 - r) for r in DF.RESTART_R]}


def run_method(ops: dict, kind: str, param: float, F0: np.ndarray) -> np.ndarray:
    if kind == "heat":
        return DF.heat_kernel(ops["L"], F0, param)
    return DF.rwr_sym(ops["Wt"], F0, param)


def pct_among(neg_scores_sorted: np.ndarray, x: np.ndarray) -> np.ndarray:
    """Fraction of negatives scoring below x (ties count one half): per-positive AUROC term."""
    lo = np.searchsorted(neg_scores_sorted, x, side="left")
    hi = np.searchsorted(neg_scores_sorted, x, side="right")
    return (lo + 0.5 * (hi - lo)) / len(neg_scores_sorted)


def _folds(idx: np.ndarray, strata: np.ndarray, k: int, seed: int):
    skf = StratifiedKFold(n_splits=k, shuffle=True, random_state=seed)
    return [(idx[tr], idx[te]) for tr, te in skf.split(idx, strata)]


def merge_small_strata(strata: np.ndarray, min_size: int) -> np.ndarray:
    s = pd.Series(strata).astype(str)
    small = s.map(s.value_counts()) < min_size
    s[small] = "other"
    if (s == "other").sum() < min_size:                    # fold 'other' into the largest class
        s[s == "other"] = s[s != "other"].value_counts().index[0]
    return s.to_numpy()


def task1(ops: dict, pos: np.ndarray, strata: np.ndarray, strength: np.ndarray, n_repeats: int = 5,
          exclude_from_neg: np.ndarray | None = None, seed: int = SEED) -> dict:
    n = len(strength)
    neg_mask = np.ones(n, bool)
    neg_mask[pos] = False
    neg_strict = neg_mask.copy()
    if exclude_from_neg is not None:
        neg_strict[exclude_from_neg] = False
    strata = merge_small_strata(strata, 10)
    spos = dict(zip(pos, strata))
    fold_rows, gene_rows = [], []
    rng = np.random.default_rng(seed)
    for rep in range(n_repeats):
        outer = _folds(pos, strata, 5, seed + rep)
        # ---- inner selection: one batched solve per hyper-parameter over all inner folds
        inner_specs = []
        for k, (tr, te) in enumerate(outer):
            for tri, vali in _folds(tr, np.array([spos[i] for i in tr]), 4, seed + 100 * rep + k):
                inner_specs.append((k, tri, vali))
        F_in = DF.seed_matrix(n, [s[1] for s in inner_specs])
        chosen = {}
        for fam, grid in METHODS.items():
            auc = np.zeros((len(grid), 5))
            for g, (kind, param) in enumerate(grid):
                Sc = run_method(ops, kind, param, F_in)
                for c, (k, tri, vali) in enumerate(inner_specs):
                    negs = np.sort(Sc[neg_mask, c])
                    auc[g, k] += pct_among(negs, Sc[vali, c]).mean() / 4
            for k in range(5):
                chosen[(fam, k)] = grid[int(np.argmax(auc[:, k]))]
        # ---- outer evaluation with the selected hyper-parameter
        F_out = DF.seed_matrix(n, [tr for tr, _ in outer])
        scores = {"degree": np.repeat(strength[:, None], 5, 1), "random": rng.random((n, 5))}
        for fam in METHODS:
            Sc = np.zeros((n, 5))
            for kp in set(chosen[(fam, k)] for k in range(5)):
                cols = [k for k in range(5) if chosen[(fam, k)] == kp]
                Sc[:, cols] = run_method(ops, kp[0], kp[1], F_out[:, cols])
            scores[fam] = Sc
        for name, Sc in scores.items():
            for k, (tr, te) in enumerate(outer):
                s = Sc[:, k]
                u = pct_among(np.sort(s[neg_mask]), s[te])
                u_strict = pct_among(np.sort(s[neg_strict]), s[te])
                ev = np.r_[te, np.where(neg_mask)[0]]
                y = np.r_[np.ones(len(te)), np.zeros(neg_mask.sum())]
                order = ev[np.argsort(-s[ev], kind="stable")]
                row = {"task": "A∩S vs background", "repeat": rep, "fold": k, "method": name,
                       "auroc": u.mean(), "auroc_strict_background": u_strict.mean(),
                       "auprc": average_precision_score(y, s[ev]),
                       "auprc_chance": len(te) / len(ev), "n_test_pos": len(te),
                       "param": chosen.get((name, k), (None, None))[1]}
                for K in TOPK:
                    row[f"recall_at_{K}"] = np.isin(te, order[:K]).mean()
                fold_rows.append(row)
                gene_rows += [{"repeat": rep, "fold": k, "method": name, "node": int(i), "u": float(ui)}
                              for i, ui in zip(te, u)]
    return {"folds": pd.DataFrame(fold_rows), "genes": pd.DataFrame(gene_rows)}


def paired_gene_test(genes: pd.DataFrame, a: str, b: str) -> dict:
    """Wilcoxon signed-rank test on held-out rank percentiles of the same genes under two
    methods (averaged over repeats). Negatives are treated as fixed."""
    w = genes.groupby(["node", "method"])["u"].mean().unstack()
    diff = w[a] - w[b]
    res = st.wilcoxon(diff, alternative="greater")
    return {"a": a, "b": b, "mean_auroc_a": float(w[a].mean()), "mean_auroc_b": float(w[b].mean()),
            "mean_diff": float(diff.mean()), "p_one_sided": float(res.pvalue), "n_genes": int(len(w))}


def task2(ops: dict, pos: np.ndarray, neg: np.ndarray, strength: np.ndarray, n_repeats: int = 5,
          seed: int = SEED, n_perm: int = 10000, n_boot: int = 2000) -> dict:
    n = len(strength)
    a_idx = np.r_[pos, neg]
    y_all = np.r_[np.ones(len(pos), int), np.zeros(len(neg), int)]
    ylab = dict(zip(a_idx, y_all))
    fold_rows, held = [], []
    for rep in range(n_repeats):
        outer = _folds(a_idx, y_all, 5, seed + rep)
        inner_specs = []
        for k, (tr, te) in enumerate(outer):
            ytr = np.array([ylab[i] for i in tr])
            for tri, vali in _folds(tr, ytr, 4, seed + 100 * rep + k):
                inner_specs.append((k, tri, vali))

        def split(idx):
            lab = np.array([ylab[i] for i in idx])
            return idx[lab == 1], idx[lab == 0]
        seeds = {"signed": DF.signed_seed_matrix(n, [split(s[1])[0] for s in inner_specs],
                                                 [split(s[1])[1] for s in inner_specs]),
                 "unsigned": DF.seed_matrix(n, [split(s[1])[0] for s in inner_specs])}
        chosen = {}
        for sname, F_in in seeds.items():
            for fam, grid in METHODS.items():
                auc = np.zeros((len(grid), 5))
                for g, (kind, param) in enumerate(grid):
                    Sc = run_method(ops, kind, param, F_in)
                    for c, (k, tri, vali) in enumerate(inner_specs):
                        yv = np.array([ylab[i] for i in vali])
                        auc[g, k] += roc_auc_score(yv, Sc[vali, c]) / 4
                for k in range(5):
                    chosen[(sname, fam, k)] = grid[int(np.argmax(auc[:, k]))]
        outs = {"signed": DF.signed_seed_matrix(n, [split(tr)[0] for tr, _ in outer],
                                                [split(tr)[1] for tr, _ in outer]),
                "unsigned": DF.seed_matrix(n, [split(tr)[0] for tr, _ in outer])}
        scores = {"degree": np.repeat(strength[:, None], 5, 1)}
        for sname, F_out in outs.items():
            for fam in METHODS:
                Sc = np.zeros((n, 5))
                for kp in set(chosen[(sname, fam, k)] for k in range(5)):
                    cols = [k for k in range(5) if chosen[(sname, fam, k)] == kp]
                    Sc[:, cols] = run_method(ops, kp[0], kp[1], F_out[:, cols])
                scores[f"{sname}_{fam}"] = Sc
        for name, Sc in scores.items():
            for k, (tr, te) in enumerate(outer):
                yt = np.array([ylab[i] for i in te])
                fold_rows.append({"task": "A∩S vs A\\S", "repeat": rep, "fold": k, "method": name,
                                  "auroc": roc_auc_score(yt, Sc[te, k]),
                                  "auprc": average_precision_score(yt, Sc[te, k]),
                                  "auprc_chance": yt.mean(), "n_test": len(te),
                                  "param": chosen.get((*name.split("_"), k), (None, None))[1]
                                  if "_" in name else None})
                held += [{"repeat": rep, "fold": k, "method": name, "node": int(i), "y": int(yy),
                          "score": float(sc)} for i, yy, sc in zip(te, yt, Sc[te, k])]
    folds, held = pd.DataFrame(fold_rows), pd.DataFrame(held)
    # significance on repeat 0: permute held-out labels within folds; bootstrap vs degree
    rng = np.random.default_rng(seed)
    h0 = held[held["repeat"] == 0]

    def mean_fold_auc(df, ycol="y"):
        return np.mean([roc_auc_score(g[ycol], g["score"]) for _, g in df.groupby("fold")])
    sig = []
    for name in sorted(h0["method"].unique()):
        hm = h0[h0["method"] == name].reset_index(drop=True)
        obs = mean_fold_auc(hm)
        groups = [g.index.to_numpy() for _, g in hm.groupby("fold")]
        yv, sv = hm["y"].to_numpy(), hm["score"].to_numpy()
        null = np.empty(n_perm)
        for b in range(n_perm):
            null[b] = np.mean([roc_auc_score(rng.permutation(yv[g]), sv[g]) for g in groups])
        hd = h0[h0["method"] == "degree"].reset_index(drop=True)
        dv = hd["score"].to_numpy()
        diffs = np.empty(n_boot)
        for b in range(n_boot):
            acc_m, acc_d = [], []
            for g in groups:
                p_ = g[yv[g] == 1]
                q_ = g[yv[g] == 0]
                bs = np.r_[rng.choice(p_, len(p_)), rng.choice(q_, len(q_))]
                acc_m.append(roc_auc_score(yv[bs], sv[bs]))
                acc_d.append(roc_auc_score(yv[bs], dv[bs]))
            diffs[b] = np.mean(acc_m) - np.mean(acc_d)
        sig.append({"method": name, "mean_fold_auroc_repeat0": obs,
                    "p_perm_vs_chance": float((1 + (null >= obs).sum()) / (n_perm + 1)),
                    "diff_vs_degree": float(obs - mean_fold_auc(hd)),
                    "diff_vs_degree_ci95": [float(np.quantile(diffs, 0.025)), float(np.quantile(diffs, 0.975))]})
    return {"folds": folds, "held": held, "significance": pd.DataFrame(sig)}


def summarize(folds: pd.DataFrame) -> pd.DataFrame:
    cols = [c for c in folds.columns if c.startswith(("auroc", "auprc", "recall"))]
    g = folds.groupby(["task", "method"])[cols]
    out = g.mean().add_suffix("_mean").join(g.std(ddof=1)[[c for c in cols if c.startswith("auroc")]].add_suffix("_sd"))
    return out.reset_index()
