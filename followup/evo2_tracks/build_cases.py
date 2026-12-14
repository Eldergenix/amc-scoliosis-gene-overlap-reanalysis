"""Case-set construction for evA (outcome side only: GWAS p-values + panel LD; no Evo 2 scores involved)."""
from __future__ import annotations

import gzip
from pathlib import Path

import numpy as np
import pandas as pd

import evalib as E

GWAS = {"GCST008789": E.ROOT / "raw/gwas/GCST008789/AIS_ImputationMETA.RSQR03_MAF005.txt.gz"}
MHC = (6, 25_000_000, 34_000_000)


def read_gcst008789() -> pd.DataFrame:
    df = pd.read_csv(GWAS["GCST008789"], sep=r"\s+", usecols=["CHR", "BP", "A1", "A2", "P", "OR"],
                     dtype={"CHR": str, "A1": str, "A2": str})
    df = df.rename(columns={"CHR": "chr", "BP": "pos", "P": "p", "OR": "or"})
    df["chr"] = pd.to_numeric(df["chr"], errors="coerce")
    df = df[df["chr"].between(1, 22) & df["p"].between(0, 1)].copy()
    df["chr"] = df["chr"].astype(int)
    df["p"] = df["p"].clip(lower=1e-300)
    df = df.sort_values("p").drop_duplicates(["chr", "pos", "A1", "A2"]).sort_values(["chr", "pos"])
    return df.reset_index(drop=True)


def join_panel(g: pd.DataFrame, bim: pd.DataFrame) -> pd.DataFrame:
    """Join GWAS rows to panel rows by position and unordered allele pair (v5b has no rsIDs)."""
    g = g.copy(); b = bim.copy()
    g["akey"] = [":".join(sorted((a.upper(), c.upper()))) for a, c in zip(g.A1, g.A2)]
    b["akey"] = [":".join(sorted((a, c))) for a, c in zip(b.ref, b.alt)]
    return g.merge(b[["pos", "akey", "id", "ref", "alt", "row"]], on=["pos", "akey"], how="inner")


def chain_loci(v: pd.DataFrame, gap: int = 500_000) -> pd.DataFrame:
    """Single-linkage chaining of significant variants per chromosome (M9 rule, max gap 500 kb)."""
    v = v.sort_values(["chr", "pos"]).copy()
    new = (v.chr.diff() != 0) | (v.pos.diff() > gap)
    v["locus"] = np.cumsum(new.to_numpy())
    return v


def case_set(g_chr: pd.DataFrame, bim: pd.DataFrame, pop: str, chrom: int, lead_pos_hint: int,
             p_thr: float, r2_thr: float = 0.8, flank: int = 500_000) -> tuple[pd.DataFrame, dict]:
    """Lead = smallest-p GWAS variant within +-flank of the hint that is present in the panel and not defective;
    cases = panel-matched variants with p < p_thr and r2 >= r2_thr with the lead (within +-flank of the lead)."""
    reg = g_chr[(g_chr.pos >= lead_pos_hint - flank) & (g_chr.pos <= lead_pos_hint + flank)]
    j = join_panel(reg, bim)
    G = E.genotypes(pop, chrom, j.row.to_numpy())
    bad = E.defect_mask(G)
    info = {"gwas_rows_in_window": int(len(reg)), "gwas_sig_in_window": int((reg.p < p_thr).sum()),
            "panel_matched": int(len(j)), "panel_matched_sig": int((j.p < p_thr).sum()),
            "dropped_defective": int(bad.sum()), "dropped_defective_sig": int((bad & (j.p < p_thr).to_numpy()).sum())}
    j = j.loc[~bad].reset_index(drop=True); G = G[~bad]
    li = int(np.argmin(j.p.to_numpy()))
    lead = j.iloc[li]
    r2 = E.r2_to(G, G[li])
    j["r2_lead"] = r2
    j["maf_panel"] = E.maf_from(G)
    keep = (j.p < p_thr) & (j.r2_lead >= r2_thr) & (np.abs(j.pos - lead.pos) <= flank)
    info.update({"lead_id": lead.id, "lead_pos": int(lead.pos), "lead_p": float(lead.p),
                 "lead_is_hint": bool(lead.pos == lead_pos_hint), "n_cases": int(keep.sum()),
                 "n_sig_r2_lt_thr": int(((j.p < p_thr) & ~(j.r2_lead >= r2_thr)).sum())})
    return j.loc[keep].assign(lead_id=lead.id), info
