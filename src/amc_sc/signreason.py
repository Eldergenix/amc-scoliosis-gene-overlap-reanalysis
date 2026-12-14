"""Signed causal reasoning from start nodes to transcription factors (M25, part 1).

* mechanosensor list from Gene Ontology annotations (term + is_a / part_of descendants, non-IEA, no NOT qualifier);
* transcription-factor activity from a signature: signed weighted sum of rank-normal scores over DoRothEA targets;
* predicted sign of a TF downstream of an activated start node: majority sign of the shortest directed paths;
* concordance score with a permutation p-value.
Settings are fixed in CHANGELOG_m25.md, section 0.6.  numpy / scipy only; no external solver.
"""
from __future__ import annotations

import collections

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats as st

GO_CLASSES = {"mechanosensitive_channel": "GO:0008381", "integrin": "GO:0008305", "hippo_yap_taz": "GO:0035329"}
HUB_CONTROLS = ("MYH3", "PIEZO2", "RYR1", "TNNI2", "ZC4H2")
MAX_LEN = 3
MIN_TARGETS = 10
MIN_PREDICTED = 5
MIN_TFS = 20
N_PERM = 10_000
CALL_Z = 1.96


# -------------------------------------------------------------------------------------------------- Gene Ontology
def parse_obo(path) -> tuple[dict, dict]:
    """go-basic.obo -> (names of non-obsolete terms, children map over is_a and part_of)."""
    names, children = {}, collections.defaultdict(set)
    with open(path, encoding="utf-8") as fh:
        blocks = fh.read().split("\n[Term]\n")[1:]
    for blk in blocks:
        blk = blk.split("\n[Typedef]")[0]
        tid, name, parents, obsolete = None, None, [], False
        for ln in blk.split("\n"):
            if ln.startswith("id: "):
                tid = ln[4:].strip()
            elif ln.startswith("name: "):
                name = ln[6:].strip()
            elif ln.startswith("is_a: "):
                parents.append(ln[6:].split(" ! ")[0].strip())
            elif ln.startswith("relationship: part_of "):
                parents.append(ln.split()[2])
            elif ln.startswith("is_obsolete: true"):
                obsolete = True
        if tid is None or obsolete:
            continue
        names[tid] = name
        for p in parents:
            children[p].add(tid)
    return names, dict(children)


def descendants(term: str, children: dict) -> set:
    out, stack = {term}, [term]
    while stack:
        for c in children.get(stack.pop(), ()):
            if c not in out:
                out.add(c)
                stack.append(c)
    return out


def go_gene_classes(gaf: pd.DataFrame, children: dict, up2hgnc: dict, classes: dict = GO_CLASSES) -> pd.DataFrame:
    """Rows (hgnc_id, go_class, root_term, n_annotations, evidence_codes) from a GAF table with columns db, acc,
    qualifier, go, evidence."""
    rows = []
    g = gaf[(gaf["db"] == "UniProtKB") & ~gaf["qualifier"].str.contains("NOT", na=False) & (gaf["evidence"] != "IEA")]
    for cls, root in classes.items():
        sub = g[g["go"].isin(descendants(root, children))].copy()
        sub["hgnc_id"] = sub["acc"].map(up2hgnc)
        sub = sub.dropna(subset=["hgnc_id"])
        for hid, s in sub.groupby("hgnc_id", sort=True):
            rows.append({"hgnc_id": hid, "go_class": cls, "root_term": root, "n_annotations": int(len(s)),
                         "evidence_codes": "|".join(sorted(set(s["evidence"])))})
    return pd.DataFrame(rows, columns=["hgnc_id", "go_class", "root_term", "n_annotations", "evidence_codes"])


def read_gaf(path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", comment="!", header=None, dtype=str, usecols=[0, 1, 3, 4, 6],
                       names=["db", "acc", "qualifier", "go", "evidence"])


# ---------------------------------------------------------------------------------------------- graph predictions
def adjacency(edges: pd.DataFrame, nodes: list[str]) -> sp.csr_matrix:
    """Signed adjacency, entry (i, j) = sign of edge i -> j (one edge per ordered pair expected)."""
    idx = {n: i for i, n in enumerate(nodes)}
    r = edges["source_hgnc"].map(idx).to_numpy()
    c = edges["target_hgnc"].map(idx).to_numpy()
    return sp.csr_matrix((edges["sign"].to_numpy(float), (r, c)), shape=(len(nodes), len(nodes)))


def predicted_signs(A: sp.csr_matrix, starts: np.ndarray, max_len: int = MAX_LEN) -> tuple[np.ndarray, np.ndarray]:
    """For each start node (row index) and every node: (predicted sign, shortest distance).

    Walks of length k from m: net = e_m A^k (positive minus negative), total = e_m |A|^k.  The first k with
    total > 0 is the shortest-path length and every walk of that length is a shortest path.  sign = sign(net) at
    that k (0 = tie).  Distance 0 (the start itself) and unreachable nodes get sign 0 and distance -1.
    """
    absA = abs(A)
    n = A.shape[0]
    net = np.zeros((len(starts), n))
    net[np.arange(len(starts)), starts] = 1.0
    tot = net.copy()
    sign = np.zeros((len(starts), n), dtype=np.int8)
    dist = np.full((len(starts), n), -1, dtype=np.int16)
    done = tot > 0                                            # the start nodes
    for k in range(1, max_len + 1):
        net = np.asarray(net @ A)
        tot = np.asarray(tot @ absA)
        new = (tot > 0) & ~done
        sign[new] = np.sign(net[new]).astype(np.int8)
        dist[new] = k
        done |= new
    return sign, dist


# ---------------------------------------------------------------------------------------------------- TF activity
def rank_normal(x: np.ndarray) -> np.ndarray:
    """Blom rank-based inverse normal transform with average ranks."""
    r = st.rankdata(x, method="average")
    return st.norm.ppf((r - 0.375) / (len(x) + 0.25))


def tf_activity(u: pd.Series, regulons: pd.DataFrame, min_targets: int = MIN_TARGETS) -> pd.DataFrame:
    """``u``: rank-normal score per HGNC ID; ``regulons``: columns source_hgnc, target_hgnc, sign.
    activity = sum(sign * u_target) / sqrt(n measured targets)."""
    r = regulons[regulons["target_hgnc"].isin(u.index)]
    val = r["sign"].to_numpy(float) * u.reindex(r["target_hgnc"]).to_numpy()
    g = pd.DataFrame({"tf": r["source_hgnc"].to_numpy(), "v": val}).groupby("tf", sort=True)["v"]
    out = pd.DataFrame({"n_targets_measured": g.size(), "activity": g.sum() / np.sqrt(g.size())}).reset_index()
    out["measured"] = out["n_targets_measured"] >= min_targets
    out.loc[~out["measured"], "activity"] = np.nan
    out["p_normal_two_sided"] = 2 * st.norm.sf(np.abs(out["activity"]))
    return out


# ----------------------------------------------------------------------------------------------------- concordance
def concordance(pred: np.ndarray, act: np.ndarray, perm_act: np.ndarray) -> dict:
    """``pred``: predicted signs over the measured TFs (-1, 0, +1); ``act``: their activities; ``perm_act``:
    (B x n) permuted activity vectors.  Score = pred . act / sqrt(#pred != 0); two-sided permutation p."""
    k = int((pred != 0).sum())
    if k == 0:
        return {"n_predicted": 0, "score": np.nan, "p_perm": np.nan}
    p = pred.astype(float)
    s = float(p @ act / np.sqrt(k))
    sp_ = perm_act @ p / np.sqrt(k)
    pv = (1 + int((np.abs(sp_) >= abs(s) - 1e-12).sum())) / (len(sp_) + 1)
    return {"n_predicted": k, "score": s, "p_perm": float(pv)}


def permutations(act: np.ndarray, n_perm: int, seed) -> np.ndarray:
    rng = np.random.default_rng(seed)
    return np.stack([act[rng.permutation(len(act))] for _ in range(n_perm)])


def bh(p: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg q-values; NaN stays NaN."""
    p = np.asarray(p, float)
    q = np.full_like(p, np.nan)
    ok = np.flatnonzero(~np.isnan(p))
    if len(ok):
        order = ok[np.argsort(p[ok], kind="stable")]
        ranked = p[order] * len(ok) / np.arange(1, len(ok) + 1)
        q[order] = np.minimum(1.0, np.minimum.accumulate(ranked[::-1])[::-1])
    return q
