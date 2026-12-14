"""Ligand-receptor pair sets and cell-type pair participation (M25, part 2).

Sources: OmniPath ``interactions`` (dataset ``ligrecextra``) and ``intercell`` (categories ligand, receptor), cached
through ``m5_fetch.fetch_gz``.  A pair is stored as (ligand side, receptor side); each side is a tuple of HGNC IDs
(one gene for a single protein, all members for a complex).  Definitions: CHANGELOG_m25.md, section 0.3.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats as st

from . import EXTERNAL
from . import firthx as FX

LIGREC_NAME = "omnipath/m25_interactions_ligrecextra.tsv.gz"
INTERCELL_NAME = "omnipath/m25_intercell_ligand_receptor.tsv.gz"
ABOUT_NAME = "omnipath/m25_about.txt.gz"
URLS = {
    ABOUT_NAME: "https://omnipathdb.org/about?format=text",
    LIGREC_NAME: ("https://omnipathdb.org/interactions?datasets=ligrecextra&genesymbols=1"
                  "&fields=sources,references,curation_effort,datasets,type&license=academic&organisms=9606"),
    INTERCELL_NAME: "https://omnipathdb.org/intercell?categories=ligand,receptor&entity_types=protein&license=academic",
    "m25_refs/cellphonedb_README.md.gz": "https://raw.githubusercontent.com/ventolab/CellphoneDB/master/README.md",
    "m25_refs/cellphonedb_RESULTS-DOCUMENTATION.md.gz":
        "https://raw.githubusercontent.com/ventolab/CellphoneDB/master/docs/RESULTS-DOCUMENTATION.md",
    "m25_refs/cellxgene_gene_expression_data_processing.mdx.gz":
        ("https://raw.githubusercontent.com/chanzuckerberg/single-cell-data-portal/main/frontend/doc-site/"
         "04__Analyze%20Public%20Data/4_2__Gene%20Expression%20Documentation/"
         "4_2_3__Gene%20Expression%20Data%20Processing.mdx"),
}
THRESHOLD = 0.10            # fraction of cells expressing (CellPhoneDB default, verified in the cached documentation)
MIN_RESOURCES = 2


def fetch_all() -> dict:
    """Download the M25 sources into the cache (network).  The runner itself only reads the cache."""
    from .m5_fetch import fetch_gz
    return {name: str(fetch_gz(url, name)) for name, url in URLS.items()}


# ------------------------------------------------------------------------------------------------------ pair sets
def n_resources(sources: str) -> int:
    """Distinct primary resources in an OmniPath ``sources`` string: 'HPRD_LRdb;HPRD;LRdb' -> {HPRD, LRdb} = 2."""
    return len({s.split("_", 1)[0] for s in str(sources).split(";") if s})


def composite_roles(intercell: pd.DataFrame) -> tuple[set, set]:
    """UniProt accessions with a generic composite 'ligand' / 'receptor' record."""
    ic = intercell[(intercell["scope"] == "generic") & (intercell["source"] == "composite")
                   & (intercell["entity_type"] == "protein")]
    return (set(ic.loc[ic["category"] == "ligand", "uniprot"]), set(ic.loc[ic["category"] == "receptor", "uniprot"]))


def _side(endpoint: str, up2hgnc: dict, coding: set):
    """Endpoint -> (tuple of HGNC IDs or None, is_complex)."""
    is_cx = endpoint.startswith("COMPLEX:")
    accs = endpoint.split(":", 1)[1].split("_") if is_cx else [endpoint]
    ids = [up2hgnc.get(a) for a in accs]
    if any(i is None or i not in coding for i in ids):
        return None, is_cx
    return tuple(sorted(set(ids))), is_cx


def build_pairs(ligrec: pd.DataFrame, intercell: pd.DataFrame, up2hgnc: dict, coding: set, *,
                min_resources: int = MIN_RESOURCES, role_filter: bool = True, complexes: bool = False
                ) -> tuple[pd.DataFrame, dict]:
    """Collapse ``ligrecextra`` rows to pairs (ligand side, receptor side) of HGNC-ID tuples.

    Single-protein endpoints must carry the composite role when ``role_filter``; complex endpoints (only kept when
    ``complexes``) are taken by position and need every member mapped to a protein-coding gene.
    """
    lig_acc, rec_acc = composite_roles(intercell)
    counts = {"rows": int(len(ligrec)), "dropped_complex_endpoint": 0, "dropped_unmapped_or_noncoding": 0,
              "dropped_role_filter": 0, "dropped_resources": 0, "dropped_shared_gene": 0}
    recs = []
    for src, tgt, sources in zip(ligrec["source"], ligrec["target"], ligrec["sources"]):
        ls, lcx = _side(src, up2hgnc, coding)
        rs, rcx = _side(tgt, up2hgnc, coding)
        if (lcx or rcx) and not complexes:
            counts["dropped_complex_endpoint"] += 1
            continue
        if ls is None or rs is None:
            counts["dropped_unmapped_or_noncoding"] += 1
            continue
        if role_filter and ((not lcx and src not in lig_acc) or (not rcx and tgt not in rec_acc)):
            counts["dropped_role_filter"] += 1
            continue
        nres = n_resources(sources)
        if nres < min_resources:
            counts["dropped_resources"] += 1
            continue
        if set(ls) & set(rs):
            counts["dropped_shared_gene"] += 1
            continue
        recs.append((ls, rs, nres, lcx or rcx))
    df = pd.DataFrame(recs, columns=["ligand", "receptor", "n_resources", "has_complex"])
    counts["rows_kept"] = int(len(df))
    if len(df):
        df = (df.groupby(["ligand", "receptor"], as_index=False, sort=True)
                .agg(n_resources=("n_resources", "max"), has_complex=("has_complex", "max")))
    counts["pairs"] = int(len(df))
    return df, counts


# ------------------------------------------------------------------------------------------- activity and gene table
def restrict_to_atlas(pairs: pd.DataFrame, atlas_genes: set) -> tuple[pd.DataFrame, int]:
    """Drop pairs with a member gene that has no atlas row (cannot be assessed); returns pairs and the number dropped."""
    ok = np.array([all(g in atlas_genes for g in l + r) for l, r in zip(pairs["ligand"], pairs["receptor"])], bool)
    return pairs[ok].reset_index(drop=True), int((~ok).sum())


def active_directions(pairs: pd.DataFrame, frac: pd.DataFrame, cells: list[str], thr: float = THRESHOLD
                      ) -> pd.DataFrame:
    """Boolean column 'X->Y' for every ordered pair of distinct cell types: all ligand-side genes expressed in X and
    all receptor-side genes expressed in Y (``frac``: genes x cell types, fraction of cells expressing)."""
    exv = (frac[cells] >= thr).to_numpy()
    row = {g: exv[i] for i, g in enumerate(frac.index)}
    lig_ok = np.array([np.all([row[g] for g in side], axis=0) for side in pairs["ligand"]],
                      bool).reshape(len(pairs), len(cells))
    rec_ok = np.array([np.all([row[g] for g in side], axis=0) for side in pairs["receptor"]],
                      bool).reshape(len(pairs), len(cells))
    out = pd.DataFrame(index=pairs.index)
    for i, x in enumerate(cells):
        for j, y in enumerate(cells):
            if i != j:
                out[f"{x}->{y}"] = lig_ok[:, i] & rec_ok[:, j]
    return out


def gene_table(pairs: pd.DataFrame, frac: pd.DataFrame, expr: pd.DataFrame, cell_pairs: list[tuple[str, str]],
               thr: float = THRESHOLD, directions: str = "both") -> pd.DataFrame:
    """One row per universe gene (member of at least one pair).

    ``cell_pairs``: unordered cell-type pairs (A, B); ``directions``: 'both', 'forward' (A -> B only) or 'reverse'.
    Columns: is_ligand, is_receptor, role, n_partners, ex_<cell>, e_<cell>, expressed_any, y.
    """
    cells = sorted({c for p in cell_pairs for c in p}, key=[c for p in cell_pairs for c in p].index)
    act = active_directions(pairs, frac, cells, thr)
    cols = []
    for a, b in cell_pairs:
        if directions in ("both", "forward"):
            cols.append(f"{a}->{b}")
        if directions in ("both", "reverse"):
            cols.append(f"{b}->{a}")
    pair_active = act[cols].any(axis=1).to_numpy()
    lig_genes, rec_genes, partners, y = set(), set(), {}, set()
    for l, r, a in zip(pairs["ligand"], pairs["receptor"], pair_active):
        lig_genes.update(l)
        rec_genes.update(r)
        for g in l:
            partners.setdefault(g, set()).update(r)
        for g in r:
            partners.setdefault(g, set()).update(l)
        if a:
            y.update(l)
            y.update(r)
    genes = sorted(lig_genes | rec_genes)
    t = pd.DataFrame({"hgnc_id": genes})
    t["is_ligand"] = t["hgnc_id"].isin(lig_genes)
    t["is_receptor"] = t["hgnc_id"].isin(rec_genes)
    t["role"] = np.where(t["is_ligand"] & t["is_receptor"], "both", np.where(t["is_ligand"], "ligand", "receptor"))
    t["n_partners"] = [len(partners[g]) for g in genes]
    for c in cells:
        t[f"ex_{c}"] = (frac.loc[genes, c].to_numpy() >= thr)
        t[f"e_{c}"] = expr.loc[genes, c].to_numpy()
    t["expressed_any"] = t[[f"ex_{c}" for c in cells]].any(axis=1)
    t["y"] = t["hgnc_id"].isin(y).astype(int)
    return t


# ------------------------------------------------------------------------------------------------------ statistics
def _z(v: pd.Series) -> pd.Series:
    sd = v.std(ddof=0)
    return (v - v.mean()) / sd if sd > 0 else v * 0.0


def matched_design(t: pd.DataFrame, cells: list[str], extra: dict[str, pd.Series] | None = None) -> pd.DataFrame:
    """Design matrix of the matched model on the analysed set (rows of ``t`` with expressed_any).

    Two cell types: role dummies (reference ligand only), pattern dummies (reference first cell type only), z(e) per
    cell type.  More than two: an expressed-indicator per cell type instead of pattern dummies.  Constant columns are
    dropped (listed in ``attrs['dropped']``)."""
    d = t[t["expressed_any"]].copy()
    X = pd.DataFrame({"const": 1.0, "amc": d["amc"].astype(float)}, index=d.index)
    X["role_receptor_only"] = (d["role"] == "receptor").astype(float)
    X["role_both"] = (d["role"] == "both").astype(float)
    if len(cells) == 2:
        a, b = cells
        X["pattern_second_only"] = (~d[f"ex_{a}"] & d[f"ex_{b}"]).astype(float)
        X["pattern_both"] = (d[f"ex_{a}"] & d[f"ex_{b}"]).astype(float)
    else:
        for c in cells:
            X[f"ex_{c}"] = d[f"ex_{c}"].astype(float)
    for c in cells:
        X[f"z_e_{c}"] = _z(d[f"e_{c}"].astype(float))
    for name, v in (extra or {}).items():
        X[name] = _z(v.loc[d.index].astype(float))
    dropped = [c for c in X.columns if c not in ("const", "amc") and X[c].std(ddof=0) == 0]
    X = X.drop(columns=dropped)
    X.attrs["dropped"] = dropped
    return X


def one_sided_p(p_two: float, beta: float) -> float:
    """One-sided p for H1: beta > 0 from a two-sided likelihood-ratio p-value."""
    return p_two / 2 if beta > 0 else 1 - p_two / 2


def firth_amc(X: pd.DataFrame, y: np.ndarray) -> dict:
    """Firth fit; odds ratio, profile interval, two- and one-sided penalized LR p of the 'amc' coefficient."""
    r = FX.firth_table(X, y, ["amc"]).iloc[0]
    return {"odds_ratio": float(r["odds_ratio"]), "ci95_low": float(r["ci95_low"]), "ci95_high": float(r["ci95_high"]),
            "beta": float(r["beta"]), "se_wald": float(r["se_wald"]), "p_two_sided": float(r["p_plrt"]),
            "p_one_sided": float(one_sided_p(r["p_plrt"], r["beta"]))}


def counts_2x2(a: np.ndarray, y: np.ndarray) -> dict:
    a, y = np.asarray(a, bool), np.asarray(y, bool)
    return {"n": int(len(a)), "n_amc": int(a.sum()), "n_other": int((~a).sum()), "n_y1": int(y.sum()),
            "n_amc_y1": int((a & y).sum()), "n_other_y1": int((~a & y).sum())}


def mantel_haenszel(a: np.ndarray, y: np.ndarray, strata: np.ndarray) -> dict:
    """Mantel-Haenszel common odds ratio (Robins-Breslow-Greenland interval) and the Cochran-Mantel-Haenszel
    chi-square (no continuity correction) over strata; strata lacking an exposure level or an outcome level are
    uninformative and dropped."""
    a, y = np.asarray(a, bool), np.asarray(y, bool)
    num = den = 0.0
    s_o = s_e = s_v = 0.0
    P = Q = R = S = PR = PSQR = QS = 0.0
    used = 0
    for s in pd.unique(strata):
        m = strata == s
        n11 = float((a & y & m).sum()); n10 = float((a & ~y & m).sum())
        n01 = float((~a & y & m).sum()); n00 = float((~a & ~y & m).sum())
        n = n11 + n10 + n01 + n00
        r1, r0, c1, c0 = n11 + n10, n01 + n00, n11 + n01, n10 + n00
        if min(r1, r0, c1, c0) == 0:
            continue
        used += 1
        num += n11 * n00 / n
        den += n10 * n01 / n
        s_o += n11
        s_e += r1 * c1 / n
        s_v += r1 * r0 * c1 * c0 / (n * n * (n - 1))
        p_, q_ = (n11 + n00) / n, (n10 + n01) / n
        r_, s_ = n11 * n00 / n, n10 * n01 / n
        PR += p_ * r_; PSQR += p_ * s_ + q_ * r_; QS += q_ * s_
    out = {"n_strata_used": used, "odds_ratio": np.nan, "ci95_low": np.nan, "ci95_high": np.nan,
           "chi2": np.nan, "p_two_sided": np.nan, "p_one_sided": np.nan}
    if used and s_v > 0:
        chi2 = (s_o - s_e) ** 2 / s_v
        p2 = float(st.chi2.sf(chi2, 1))
        out.update({"chi2": float(chi2), "p_two_sided": p2, "p_one_sided": p2 / 2 if s_o > s_e else 1 - p2 / 2})
    if used and num > 0 and den > 0:
        orr = num / den
        var = PR / (2 * num ** 2) + PSQR / (2 * num * den) + QS / (2 * den ** 2)
        out.update({"odds_ratio": float(orr), "ci95_low": float(np.exp(np.log(orr) - 1.959963984540054 * np.sqrt(var))),
                    "ci95_high": float(np.exp(np.log(orr) + 1.959963984540054 * np.sqrt(var)))})
    return out
