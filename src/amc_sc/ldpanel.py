"""PLINK 1 binary genotype access, LD (r^2), LD clumping and distance pruning for M27.

The reference panel is the project artifact built from 1000 Genomes Phase 3 v5b (GRCh37): one .bed/.bim/.fam set
per chromosome and population inside a tar.gz archive, variant identifiers chrom:pos:ref:alt.  The archive is read
as a stream and never unpacked to disk; the variants an analysis needs are copied into a small PLINK subset.
"""
from __future__ import annotations

import io
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd

MAGIC = b"\x6c\x1b\x01"                       # PLINK 1 .bed, SNP-major
# two-bit genotype code -> copies of allele A1 (.bim column 5); code 1 = missing
_A1_COUNT = np.array([2, -1, 1, 0], dtype=np.int8)
_LUT = np.array([[_A1_COUNT[(b >> s) & 3] for s in (0, 2, 4, 6)] for b in range(256)], dtype=np.int8)


def bytes_per_variant(n_samples: int) -> int:
    return (n_samples + 3) // 4


def decode_rows(raw: np.ndarray, n_samples: int) -> np.ndarray:
    """Packed rows (n_variants x bytes_per_variant, uint8) -> copies of A1 (int8; -1 = missing)."""
    raw = np.asarray(raw, dtype=np.uint8)
    return _LUT[raw].reshape(raw.shape[0], -1)[:, :n_samples]


def encode_rows(a1_count: np.ndarray) -> np.ndarray:
    """Inverse of ``decode_rows`` (used for SYNTHETIC test fixtures and round-trip checks)."""
    g = np.asarray(a1_count)
    code = np.select([g == 2, g == 1, g == 0], [0, 2, 3], default=1).astype(np.uint8)
    n_var, n = code.shape
    pad = (-n) % 4
    if pad:
        code = np.concatenate([code, np.zeros((n_var, pad), dtype=np.uint8)], axis=1)
    c = code.reshape(n_var, -1, 4)
    return (c[:, :, 0] | (c[:, :, 1] << 2) | (c[:, :, 2] << 4) | (c[:, :, 3] << 6)).astype(np.uint8)


def read_bim(src) -> pd.DataFrame:
    b = pd.read_csv(src, sep=r"\s+", header=None, names=["chr", "id", "cm", "pos", "a1", "a2"],
                    dtype={"chr": str, "id": str, "a1": str, "a2": str})
    return b


def read_bed(path: Path, n_samples: int, n_variants: int) -> np.ndarray:
    raw = np.fromfile(path, dtype=np.uint8)
    if bytes(raw[:3]) != MAGIC:
        raise ValueError(f"{path}: not a SNP-major PLINK 1 .bed file")
    bpv = bytes_per_variant(n_samples)
    if raw.size != 3 + n_variants * bpv:
        raise ValueError(f"{path}: size {raw.size} != 3 + {n_variants} x {bpv}")
    return raw[3:].reshape(n_variants, bpv)


class Panel:
    """A PLINK subset held in memory: ``bim`` (DataFrame) and ``G`` (variants x samples, copies of A1)."""

    def __init__(self, prefix: Path):
        prefix = Path(prefix)
        self.fam = pd.read_csv(prefix.with_suffix(".fam"), sep=r"\s+", header=None, dtype=str)
        self.n = len(self.fam)
        self.bim = read_bim(prefix.with_suffix(".bim"))
        self.bim["chr"] = self.bim["chr"].astype(int)
        self.G = decode_rows(read_bed(prefix.with_suffix(".bed"), self.n, len(self.bim)), self.n)
        self.key = (self.bim["chr"].to_numpy(np.int64) * 10**10 + self.bim["pos"].to_numpy(np.int64))

    def a1_freq(self, idx=None) -> np.ndarray:
        g = self.G if idx is None else self.G[idx]
        ok = g >= 0
        return np.where(ok, g, 0).sum(axis=1) / (2.0 * ok.sum(axis=1))


def standardise(G: np.ndarray) -> np.ndarray:
    """Rows centred and scaled to unit sum of squares (missing genotypes set to the row mean)."""
    g = G.astype(np.float64)
    miss = G < 0
    if miss.any():
        mean = np.where(miss, 0, g).sum(axis=1) / (~miss).sum(axis=1)
        g = np.where(miss, mean[:, None], g)
    g -= g.mean(axis=1, keepdims=True)
    ss = np.sqrt((g ** 2).sum(axis=1, keepdims=True))
    ss[ss == 0] = np.nan
    return g / ss


def r2_pairs(G: np.ndarray, i: int, js) -> np.ndarray:
    """Squared Pearson correlation of allele counts between variant ``i`` and variants ``js``."""
    z = standardise(G[np.r_[i, np.asarray(js, dtype=int)]])
    return (z[1:] @ z[0]) ** 2


def clump(chrom, pos, stat, Z: np.ndarray, r2_threshold: float = 0.001, window: int = 10_000_000) -> np.ndarray:
    """Greedy LD clumping.  ``Z`` = standardised genotype rows (``standardise``) aligned with chrom/pos/stat.

    Variants are visited by decreasing ``stat`` (ties: chromosome, position); a visited variant that has not been
    removed is kept and every remaining variant on the same chromosome within ``window`` bp with
    r^2 >= ``r2_threshold`` is removed.  Returns the kept indices in visiting order.
    """
    chrom, pos, stat = np.asarray(chrom), np.asarray(pos), np.asarray(stat, dtype=float)
    order = np.lexsort((pos, chrom, -stat))
    alive = np.ones(len(stat), dtype=bool)
    kept = []
    by_chr = {c: np.flatnonzero(chrom == c) for c in np.unique(chrom)}
    for i in order:
        if not alive[i]:
            continue
        kept.append(i)
        alive[i] = False
        cand = by_chr[chrom[i]]
        cand = cand[alive[cand] & (np.abs(pos[cand] - pos[i]) <= window)]
        if len(cand):
            r2 = (Z[cand] @ Z[i]) ** 2
            alive[cand[~(r2 < r2_threshold)]] = False          # NaN r^2 (monomorphic) is removed, not kept
    return np.asarray(kept, dtype=int)


def distance_prune(chrom, pos, stat, window: int = 1_000_000) -> np.ndarray:
    """Strongest variant first; every variant within ``window`` bp of a kept one is removed (no LD used)."""
    chrom, pos, stat = np.asarray(chrom), np.asarray(pos), np.asarray(stat, dtype=float)
    order = np.lexsort((pos, chrom, -stat))
    alive = np.ones(len(stat), dtype=bool)
    kept = []
    for i in order:
        if not alive[i]:
            continue
        kept.append(i)
        alive[(chrom == chrom[i]) & (np.abs(pos - pos[i]) <= window)] = False
    return np.asarray(kept, dtype=int)


# ---------------------------------------------------------------------------------------------- archive reader
def iter_panel_archive(tar_path: Path):
    """Yield (chromosome, bim DataFrame, packed rows uint8 [variants x bytes], n_samples) per chromosome.

    The tar.gz is read sequentially in memory; nothing is unpacked to disk.
    """
    held: dict[str, dict] = {}
    n_samples = None
    with tarfile.open(tar_path, mode="r|gz") as tf:
        for m in tf:
            if not m.isfile():
                continue
            if m.name.rsplit("/", 1)[-1].startswith("._") or "." not in m.name:
                continue                                       # AppleDouble side files in the archive
            stem, ext = m.name.rsplit(".", 1)
            if ext not in ("bed", "bim", "fam"):
                continue
            data = tf.extractfile(m).read()
            d = held.setdefault(stem, {})
            d[ext] = data
            if len(d) == 3:
                fam_n = d["fam"].count(b"\n")
                n_samples = fam_n
                bim = read_bim(io.BytesIO(d["bim"]))
                raw = np.frombuffer(d["bed"], dtype=np.uint8)
                bpv = bytes_per_variant(fam_n)
                if bytes(raw[:3]) != MAGIC or raw.size != 3 + len(bim) * bpv:
                    raise ValueError(f"{m.name}: .bed header or size inconsistent with .bim/.fam")
                yield stem, bim, raw[3:].reshape(len(bim), bpv), fam_n, d["fam"]
                del held[stem]
    if held:
        raise ValueError(f"incomplete file sets in archive: {sorted(held)}")


def ld_decay(packed: np.ndarray, pos: np.ndarray, n_samples: int, n_variants: int = 3000,
             bins=((0, 10_000), (100_000, 200_000), (1_000_000, 2_000_000))) -> dict:
    """Mean r^2 by distance bin among every 10th of the first ``10 * n_variants`` variants (sanity check)."""
    idx = np.arange(0, min(len(pos), 10 * n_variants), 10)
    Z = standardise(decode_rows(packed[idx], n_samples))
    ok = ~np.isnan(Z).any(axis=1)
    Z, p = Z[ok], pos[idx][ok]
    r2 = (Z @ Z.T) ** 2
    d = np.abs(p[:, None] - p[None, :])
    iu = np.triu_indices(len(p), 1)
    out = {}
    for lo, hi in bins:
        m = (d[iu] >= lo) & (d[iu] < hi)
        out[f"mean_r2_{lo}_{hi}"] = float(r2[iu][m].mean()) if m.any() else float("nan")
        out[f"pairs_{lo}_{hi}"] = int(m.sum())
    return out
