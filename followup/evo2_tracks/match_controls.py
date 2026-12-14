"""Matched control selection for evA (pre-registered in evA_preregistration.md, section 3 / S2).

Eligibility: same chromosome; EAS panel + EAS LD-score file; GCST008789 p >= 0.1; > 1 Mb from every GCST008789
variant with p < 1e-5; outside chr6:25-34 Mb; REF equals GRCh37 base; no N in the 8,192-bp window.
Tolerances: |dMAF| <= 0.02; LD-score ratio in [1/1.2, 1.2]; |d log10(TSS+1)| <= 0.10; |dGC| <= 0.015;
widened x1.5 then x2.0 if fewer than k eligible. Without replacement across the track; seed 20261130.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

import evalib as E
import build_cases as BC

SEED = 20261130
TOL = {"maf": 0.02, "ldr": np.log(1.2), "tss": 0.10, "gc": 0.015}
WIDEN = [1.0, 1.5, 2.0]


def gc_windows(chrom: int, pos: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """GC fraction (over ACGT), N count and REF base of the 8,192-bp window for each 1-based position."""
    s = E.chrom_seq(chrom).upper()
    a = np.frombuffer(s.encode(), dtype=np.uint8)
    gc = np.concatenate([[0], np.cumsum((a == ord("G")) | (a == ord("C")))])
    nn = np.concatenate([[0], np.cumsum(a == ord("N"))])
    lo = pos - 1 - E.HALF; hi = pos - 1 + E.HALF
    ok = (lo >= 0) & (hi <= len(a))
    lo = np.clip(lo, 0, len(a)); hi = np.clip(hi, 0, len(a))
    n_n = (nn[hi] - nn[lo]).astype(float)
    g = (gc[hi] - gc[lo]) / np.maximum(1, (hi - lo) - n_n)
    n_n[~ok] = np.inf
    refb = np.array([chr(a[p - 1]) if 0 < p <= len(a) else "?" for p in pos])
    return g, n_n, refb


def annotate(df: pd.DataFrame, chrom: int, ldsc: pd.DataFrame, tss: pd.DataFrame) -> pd.DataFrame:
    df = df.merge(ldsc[["SNP", "MAF", "L2"]].rename(columns={"SNP": "id", "MAF": "maf", "L2": "l2"}), on="id", how="left")
    df["tss_dist"] = E.tss_distance(tss, chrom, df.pos.to_numpy())
    g, n_n, refb = gc_windows(chrom, df.pos.to_numpy())
    df["gc"], df["n_in_window"], df["fasta_ref"] = g, n_n, refb
    return df


def candidate_pool(g: pd.DataFrame, chrom: int, bim: pd.DataFrame, ldsc: pd.DataFrame, tss: pd.DataFrame,
                   case_pos: np.ndarray) -> tuple[pd.DataFrame, dict]:
    gc_ = g[g.chr == chrom]
    sig = np.sort(g[(g.chr == chrom) & (g.p < 1e-5)].pos.to_numpy())
    j = BC.join_panel(gc_[gc_.p >= 0.1], bim)
    info = {"panel_gwas_p_ge_0.1": int(len(j))}
    if len(sig):
        i = np.searchsorted(sig, j.pos.to_numpy())
        d = np.minimum(np.abs(j.pos.to_numpy() - sig[np.clip(i - 1, 0, len(sig) - 1)]),
                       np.abs(sig[np.clip(i, 0, len(sig) - 1)] - j.pos.to_numpy()))
        j = j[d > 1_000_000]
    info["after_1Mb_exclusion"] = int(len(j))
    if chrom == 6:
        j = j[~j.pos.between(25_000_000, 34_000_000)]
    j = j[j.id.isin(ldsc.SNP)]
    info["in_ldscore_file"] = int(len(j))
    j = annotate(j, chrom, ldsc, tss)
    j = j[(j.fasta_ref.str.upper() == j.ref) & (j.n_in_window == 0)]
    info["after_ref_and_N_checks"] = int(len(j))
    return j.reset_index(drop=True), info


def match(cases: pd.DataFrame, pool: pd.DataFrame, k_by_locus: dict, used: set, rng) -> pd.DataFrame:
    out = []
    P = pool
    lmaf, l2, ltss, lgc = P.maf.to_numpy(), np.log(P.l2.to_numpy()), np.log10(P.tss_dist.to_numpy() + 1), P.gc.to_numpy()
    for _, c in cases.sort_values(["gene", "pos"]).iterrows():
        k = k_by_locus[c.gene]
        for lev, w in enumerate(WIDEN):
            ok = ((np.abs(lmaf - c.maf) <= TOL["maf"] * w) & (np.abs(l2 - np.log(c.l2)) <= TOL["ldr"] * w)
                  & (np.abs(ltss - np.log10(c.tss_dist + 1)) <= TOL["tss"] * w) & (np.abs(lgc - c.gc) <= TOL["gc"] * w))
            idx = [i for i in np.flatnonzero(ok) if P.id.iat[i] not in used]
            if len(idx) >= k or w == WIDEN[-1]:
                break
        pick = rng.choice(idx, size=min(k, len(idx)), replace=False) if idx else []
        for i in pick:
            used.add(P.id.iat[i])
            out.append({"gene": c.gene, "case_id": c.id, "control_id": P.id.iat[i], "chr": int(P.chr.iat[i]) if "chr" in P else None,
                        "pos": int(P.pos.iat[i]), "ref": P.ref.iat[i], "alt": P.alt.iat[i], "p": float(P.p.iat[i]),
                        "maf": float(lmaf[i]), "l2": float(P.l2.iat[i]), "tss_dist": int(P.tss_dist.iat[i]),
                        "gc": float(lgc[i]), "widen_level": w, "n_eligible": len(idx)})
    return pd.DataFrame(out)
