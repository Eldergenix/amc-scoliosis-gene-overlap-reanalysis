"""M1 network: STRING v12 without the text-mining channel, optional tissue reweighting,
normalized Laplacian. Nodes are HGNC IDs; proteins are mapped through Ensembl gene IDs."""
from __future__ import annotations

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components

from . import EXTERNAL, PROCESSED

STRING_LINKS = EXTERNAL / "string" / "9606.protein.links.detailed.v12.0.txt.gz"
STRING_ALIASES = EXTERNAL / "string" / "9606.protein.aliases.v12.0.txt.gz"
NO_TM_CHANNELS = ["neighborhood", "fusion", "cooccurence", "coexpression", "experimental", "database"]
P0 = 0.041               # STRING prior
LAMBDA_BASE = 0.2        # blueprint 4.1: floor of the tissue reweighting


def no_textmining_score(df: pd.DataFrame) -> np.ndarray:
    """Blueprint 4.1: s = 1 - prod_m (1 - ((s_m - p0)/(1 - p0))_+) over non-text-mining channels.
    Channel scores in the STRING file are integers in [0, 1000]."""
    prod = np.ones(len(df))
    for ch in NO_TM_CHANNELS:
        s = np.clip((df[ch].to_numpy(float) / 1000.0 - P0) / (1 - P0), 0.0, None)
        prod *= 1.0 - s
    return 1.0 - prod


def protein_to_hgnc(hgnc: pd.DataFrame, aliases_path=STRING_ALIASES) -> pd.Series:
    """STRING protein ID -> HGNC ID, via STRING's own Ensembl gene and HGNC-ID aliases."""
    al = pd.read_csv(aliases_path, sep="\t")
    al.columns = ["protein", "alias", "source"]
    out = {}
    by_hid = al[al["source"] == "Ensembl_HGNC_hgnc_id"]
    valid = set(hgnc["hgnc_id"])
    for p, a in zip(by_hid["protein"], by_hid["alias"]):
        if a in valid:
            out.setdefault(p, a)
    ensg = dict(zip(hgnc["ensembl_gene_id"].dropna(), hgnc.loc[hgnc["ensembl_gene_id"].notna(), "hgnc_id"]))
    by_gene = al[al["source"] == "Ensembl_gene"]
    for p, a in zip(by_gene["protein"], by_gene["alias"]):
        if p not in out and a in ensg:
            out[p] = ensg[a]
    return pd.Series(out, name="hgnc_id")


def build_edges(hgnc: pd.DataFrame, threshold: float = 0.40, links_path=STRING_LINKS) -> tuple[pd.DataFrame, dict]:
    """Undirected gene-level edges with no-text-mining score >= threshold."""
    p2g = protein_to_hgnc(hgnc)
    kept, n_rows, n_pairs_any = [], 0, 0
    for ch in pd.read_csv(links_path, sep=" ", chunksize=2_000_000):
        n_rows += len(ch)
        ch = ch[ch["protein1"] < ch["protein2"]]                     # file lists both directions
        n_pairs_any += len(ch)
        s = no_textmining_score(ch)
        ch = ch.loc[s >= threshold, ["protein1", "protein2"]].assign(score=s[s >= threshold])
        ch["g1"] = ch["protein1"].map(p2g)
        ch["g2"] = ch["protein2"].map(p2g)
        ch = ch.dropna(subset=["g1", "g2"])
        kept.append(ch[ch["g1"] != ch["g2"]][["g1", "g2", "score"]])
    e = pd.concat(kept, ignore_index=True)
    lo = np.where(e["g1"] < e["g2"], e["g1"], e["g2"])
    hi = np.where(e["g1"] < e["g2"], e["g2"], e["g1"])
    e = pd.DataFrame({"g1": lo, "g2": hi, "score": e["score"].to_numpy()})
    e = e.groupby(["g1", "g2"], as_index=False)["score"].max()       # several proteins per gene
    meta = {"string_rows": int(n_rows), "string_protein_pairs": int(n_pairs_any),
            "proteins_mapped_to_hgnc": int(len(p2g)), "gene_edges": int(len(e)),
            "threshold": threshold}
    return e, meta


def assemble(edges: pd.DataFrame, expr: pd.Series | None = None):
    """Return (nodes, W) on the largest connected component. If ``expr`` (HGNC ID ->
    expression in [0, 1]) is given, apply w = s * (lambda + (1 - lambda) * sqrt(e_i e_j));
    genes without expression data get the median."""
    ids = np.unique(np.r_[edges["g1"].to_numpy(), edges["g2"].to_numpy()])
    pos = pd.Series(np.arange(len(ids)), index=ids)
    i, j = pos[edges["g1"]].to_numpy(), pos[edges["g2"]].to_numpy()
    w = edges["score"].to_numpy(float)
    if expr is not None:
        ev = expr.reindex(ids)
        ev = ev.fillna(ev.median()).to_numpy(float)
        w = w * (LAMBDA_BASE + (1 - LAMBDA_BASE) * np.sqrt(ev[i] * ev[j]))
    n = len(ids)
    W = sp.coo_matrix((np.r_[w, w], (np.r_[i, j], np.r_[j, i])), shape=(n, n)).tocsr()
    ncomp, lab = connected_components(W, directed=False)
    big = np.argmax(np.bincount(lab))
    keep = np.where(lab == big)[0]
    W = W[keep][:, keep].tocsr()
    W.sort_indices()
    nodes = pd.DataFrame({"hgnc_id": ids[keep]})
    nodes["degree"] = np.diff(W.indptr)
    nodes["strength"] = np.asarray(W.sum(axis=1)).ravel()
    return nodes, W, {"n_nodes_before_lcc": int(n), "n_components": int(ncomp), "n_nodes": int(len(keep)),
                      "n_edges": int(W.nnz // 2)}


def normalized_operators(W: sp.csr_matrix):
    """Return (W_tilde, L_sym) with W_tilde = D^-1/2 W D^-1/2 and L_sym = I - W_tilde."""
    d = np.asarray(W.sum(axis=1)).ravel()
    if (d <= 0).any():
        raise ValueError("isolated node: degree must be positive for the normalized Laplacian")
    dis = sp.diags(1.0 / np.sqrt(d))
    Wt = (dis @ W @ dis).tocsr()
    L = (sp.identity(W.shape[0], format="csr") - Wt).tocsr()
    return Wt, L


def save_network(nodes: pd.DataFrame, W: sp.csr_matrix, tag: str):
    sp.save_npz(PROCESSED / f"interactome_W_{tag}.npz", W)
    nodes.to_parquet(PROCESSED / f"interactome_nodes_{tag}.parquet", index=False)


def load_network(tag: str):
    return (pd.read_parquet(PROCESSED / f"interactome_nodes_{tag}.parquet"),
            sp.load_npz(PROCESSED / f"interactome_W_{tag}.npz").tocsr())
