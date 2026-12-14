"""M15: publication counts restricted to papers that existed at a cut-off date.

PMIDs are close to monotone in the PubMed entry date. The cut-off PMID is calibrated with E-utilities esummary
records (history status 'entrez'), cached through the fetch adapter; nothing is taken from memory.
"""
from __future__ import annotations

import json
from datetime import date

import numpy as np
import pandas as pd

from . import EXTERNAL, SEED
from . import fetch as F
from .covariates import PUBMED_MAX_GENES_PER_PAPER

ESUMMARY = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
CUTOFF_DATE = date(2021, 4, 13)
COARSE = (33_500_000, 34_200_000, 10_000)
FINE_STEP = 250
CHECK_HALF_WIDTH, CHECK_N = 50_000, 400


def esummary(pmids: list[int], name: str, download: bool) -> dict[int, date | None]:
    """{pmid: entry date or None (no record)}; the raw JSON is cached as eutils/<name>."""
    path = EXTERNAL / f"eutils/{name}"
    if download:
        path = F.fetch(ESUMMARY, f"eutils/{name}", method="POST",
                       data={"db": "pubmed", "id": ",".join(map(str, pmids)), "retmode": "json"})
    res = json.loads(path.read_text())["result"]
    out = {}
    for p in pmids:
        rec = res.get(str(p))
        d = None
        if rec and "error" not in rec:
            for h in rec.get("history", []):
                if h.get("pubstatus") == "entrez":
                    y, m, dd = h["date"].split(" ")[0].split("/")
                    d = date(int(y), int(m), int(dd))
        out[p] = d
    return out


def pick_bracket(dates: dict[int, date | None], cutoff: date) -> tuple[int, int]:
    """(largest grid PMID such that it and all dated grid PMIDs below are <= cutoff, next dated grid PMID)."""
    dated = [(p, d) for p, d in sorted(dates.items()) if d is not None]
    lo = None
    for k, (p, d) in enumerate(dated):
        if d > cutoff:
            if lo is None:
                raise ValueError("grid starts after the cut-off date")
            return lo, p
        lo = p
    raise ValueError("grid ends before the cut-off date")


def calibrate(download: bool = False, cutoff: date = CUTOFF_DATE) -> dict:
    coarse = list(range(COARSE[0], COARSE[1] + 1, COARSE[2]))
    dc = esummary(coarse, "m15_esummary_coarse.json", download)
    lo, hi = pick_bracket(dc, cutoff)
    fine = list(range(lo, hi + 1, FINE_STEP))
    df = esummary(fine, "m15_esummary_fine.json", download)
    cut, nxt = pick_bracket(df, cutoff)
    rng = np.random.default_rng(SEED)
    sample = sorted(int(x) for x in rng.choice(np.arange(cut - CHECK_HALF_WIDTH, cut + CHECK_HALF_WIDTH + 1),
                                               CHECK_N, replace=False))
    ds = {}
    for k in range(0, CHECK_N, 200):
        ds.update(esummary(sample[k:k + 200], f"m15_esummary_random_{k // 200}.json", download))
    dated = {p: d for p, d in ds.items() if d is not None}
    below = [p for p in dated if p <= cut]
    above = [p for p in dated if p > cut]
    dcd = [(p, d) for p, d in sorted(dc.items()) if d is not None]
    return {"cutoff_date": cutoff.isoformat(), "pmid_cutoff": int(cut), "next_fine_grid_pmid_after_cutoff": int(nxt),
            "coarse_grid": list(COARSE), "coarse_n_dated": len(dcd),
            "coarse_monotone": bool(all(a[1] <= b[1] for a, b in zip(dcd, dcd[1:]))),
            "coarse_bracket": [int(lo), int(hi)], "fine_step": FINE_STEP,
            "fine_n_dated": int(sum(d is not None for d in df.values())),
            "check_n_sampled": CHECK_N, "check_n_dated": len(dated),
            "check_below_cutoff_dated_after": int(sum(dated[p] > cutoff for p in below)),
            "check_n_below": len(below),
            "check_above_cutoff_dated_on_or_before": int(sum(dated[p] <= cutoff for p in above)),
            "check_n_above": len(above)}


def counts_at_cutoff(pmid_cutoff: int, path=EXTERNAL / "ncbi/gene2pubmed.gz") -> pd.DataFrame:
    """M0 rule (``covariates.pubmed_counts``) applied to human gene2pubmed rows with PMID <= cut-off."""
    chunks = []
    for ch in pd.read_csv(path, sep="\t", chunksize=5_000_000, dtype={"#tax_id": "int32"}):
        chunks.append(ch.loc[(ch["#tax_id"] == 9606) & (ch["PubMed_ID"] <= pmid_cutoff), ["GeneID", "PubMed_ID"]])
    g2p = pd.concat(chunks, ignore_index=True).drop_duplicates()
    per_paper = g2p.groupby("PubMed_ID")["GeneID"].transform("size")
    out = pd.DataFrame({"pubmed_count_cut_raw": g2p.groupby("GeneID").size(),
                        "pubmed_count_cut": g2p[per_paper <= PUBMED_MAX_GENES_PER_PAPER].groupby("GeneID").size()}
                       ).fillna(0).astype(int)
    out.index = out.index.astype(str)
    out.index.name = "entrez_id"
    return out.reset_index()
