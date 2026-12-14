"""M1 chr5 CNV dissection (DECIPHER patient 260667): gene content, leave-locus-out
candidate scores, and multi-module coverage against random genomic windows."""
from __future__ import annotations

import json

import numpy as np
import pandas as pd
from scipy import stats as st

from . import EXTERNAL
from . import diffusion as DF
from .fetch import fetch

ENSEMBL = "https://rest.ensembl.org"
HIT_PCT = 0.95            # a gene 'reaches' a module if its degree-matched proximity percentile >= this
N_WINDOWS = 1000


def _ens(path: str, name: str):
    p = fetch(ENSEMBL + path, name, headers={"Content-Type": "application/json"}, retries=4, timeout=60)
    return json.loads(p.read_text())


def overlap_genes(chrom: str, start: int, end: int, tag: str) -> pd.DataFrame:
    """Ensembl (GRCh38) genes overlapping an interval; the endpoint allows <= 5 Mb per call."""
    rows = []
    for a in range(start, end + 1, 4_000_000):
        b = min(a + 4_000_000 - 1, end)
        rows += _ens(f"/overlap/region/human/{chrom}:{a}-{b}?feature=gene",
                     f"ensembl/overlap_grch38_chr{chrom}_{a}_{b}.json")
    return pd.DataFrame(rows).drop_duplicates("gene_id").assign(reading=tag)


def interval_gene_content(chrom: str, start: int, end: int) -> tuple[pd.DataFrame, dict]:
    """Gene content under both readings of the coordinates (as GRCh38, and as GRCh37 lifted
    to GRCh38 through the Ensembl assembly-mapping endpoint)."""
    mp = _ens(f"/map/human/GRCh37/{chrom}:{start}..{end}:1/GRCh38?", f"ensembl/map_chr{chrom}_grch37_to_grch38.json")
    segs = [m["mapped"] for m in mp["mappings"] if m["mapped"]["seq_region_name"] == chrom]
    ms, me = min(s["start"] for s in segs), max(s["end"] for s in segs)
    g38 = overlap_genes(chrom, start, end, "GRCh38")
    g37 = overlap_genes(chrom, ms, me, "GRCh37")
    allg = pd.concat([g37, g38]).drop_duplicates("gene_id")
    allg["in_grch38_reading"] = allg["gene_id"].isin(g38["gene_id"])
    allg["in_grch37_reading"] = allg["gene_id"].isin(g37["gene_id"])
    meta = {"interval_as_given": f"chr{chrom}:{start}-{end}", "grch37_lifted_to_grch38": f"chr{chrom}:{ms}-{me}",
            "n_mapping_segments": len(mp["mappings"]),
            "n_genes_grch38_reading": int(len(g38)), "n_protein_coding_grch38_reading": int((g38["biotype"] == "protein_coding").sum()),
            "n_genes_grch37_reading": int(len(g37)), "n_protein_coding_grch37_reading": int((g37["biotype"] == "protein_coding").sum())}
    return allg[["gene_id", "external_name", "biotype", "start", "end", "in_grch37_reading", "in_grch38_reading"]], meta


def normal_score(x: pd.Series, reference: pd.Series) -> pd.Series:
    """Phi^-1 of the percentile of x within ``reference`` (ties averaged, clipped away from 0/1)."""
    ref = np.sort(reference.dropna().to_numpy())
    lo = np.searchsorted(ref, x.to_numpy(), side="left")
    hi = np.searchsorted(ref, x.to_numpy(), side="right")
    pct = np.clip((lo + hi) / 2 / len(ref), 0.5 / len(ref), 1 - 0.5 / len(ref))
    out = pd.Series(st.norm.ppf(pct), index=x.index)
    out[x.isna()] = np.nan
    return out


def bin_percentile(f: np.ndarray, bins: np.ndarray, genes: np.ndarray, members: dict) -> np.ndarray:
    """Percentile of f[g] among nodes in g's degree bin."""
    out = np.empty(len(genes))
    for k, g in enumerate(genes):
        ref = f[members[bins[g]]]
        out[k] = ((ref < f[g]).sum() + 0.5 * (ref == f[g]).sum()) / len(ref)
    return out


def module_coverage(K_seed: np.ndarray, seed_nodes: np.ndarray, modules: dict, genes: np.ndarray,
                    bins: np.ndarray, members: dict) -> pd.DataFrame:
    """Degree-matched proximity percentile of each gene in ``genes`` to each module, with the
    genes themselves removed from every module's seed set (leave-set-out).
    K_seed[:, j] is the RWR kernel column of seed_nodes[j]."""
    col = {s: j for j, s in enumerate(seed_nodes)}
    gset = set(genes.tolist())
    out = {}
    for name, mem in modules.items():
        use = [col[s] for s in mem if s not in gset]
        if len(use) < 3:
            out[name] = np.full(len(genes), np.nan)
            continue
        out[name] = bin_percentile(K_seed[:, use].mean(axis=1), bins, genes, members)
    return pd.DataFrame(out, index=genes)


def coverage_stats(pct: pd.DataFrame) -> dict:
    best = pct.max(axis=0)
    return {"n_modules_reached": int((best >= HIT_PCT).sum()), "sum_best_percentile": float(best.sum()),
            "n_genes": int(len(pct))}


def random_windows(rng: np.random.Generator, coords: pd.DataFrame, length: int, n: int,
                   chrom_len: dict, exclude: tuple[str, int, int] | None = None) -> list[np.ndarray]:
    """Node sets of genes overlapping random windows of the given length. ``coords`` has
    columns node, chromosome, start, end (one row per network gene). Windows are placed
    uniformly over all valid start positions; empty windows are redrawn."""
    chroms = [c for c in chrom_len if chrom_len[c] > length]
    w = np.array([chrom_len[c] - length for c in chroms], float)
    by_chr = {c: g for c, g in coords.groupby("chromosome")}
    out = []
    while len(out) < n:
        c = chroms[rng.choice(len(chroms), p=w / w.sum())]
        s = int(rng.integers(0, chrom_len[c] - length))
        if exclude and c == exclude[0] and s <= exclude[2] and s + length >= exclude[1]:
            continue
        g = by_chr[c]
        hit = g[(g["end"] >= s) & (g["start"] <= s + length)]["node"].to_numpy()
        if len(hit) >= 1:
            out.append(hit)
    return out
