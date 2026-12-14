"""M27 tables: loaders for the cached extracts, outcome allele orientation, instrument selection (design 1.4)."""
from __future__ import annotations

import json

import numpy as np
import pandas as pd
from scipy import stats

from . import EXTERNAL
from . import ldpanel as L
from . import mr
from . import mr_sources as S

MHC = (6, 25_000_000, 34_000_000)
MIN_INSTRUMENTS = 10
R2_PRIMARY, WINDOW = 0.001, 10_000_000


def _num(s):
    return pd.to_numeric(s, errors="coerce")


def _base(t: pd.DataFrame, c: dict) -> pd.DataFrame:
    out = pd.DataFrame({"key": S.pos_key(t[c["chr"]], t[c["pos"]])})
    out["chr"] = out["key"] // 10**10
    out["pos"] = out["key"] % 10**10
    return out


def load_exposure(key: str) -> pd.DataFrame:
    """Stored rows of an exposure GWAS: key, chr, pos, ea, oa, b, se, eaf, low_conf, n, chi2 (autosomes only)."""
    s = S.SOURCES[key]
    c = s["cols"]
    t = pd.read_csv(S.extract_path(key), sep=c["sep"], dtype=str)
    out = _base(t, c)
    out["ea"], out["oa"] = t[c["ea"]].str.upper(), t[c["oa"]].str.upper()
    out["b"], out["se"], out["eaf"] = _num(t[c["beta"]]), _num(t[c["se"]]), _num(t[c["eaf"]])
    out["low_conf"] = t["low_confidence"].str.strip().eq("True") if "low_confidence" in t else False
    out["n"] = _num(t["N"]) if "N" in t else float(s["n"])
    out = out[(out.key >= 0) & np.isfinite(out.b) & (out.se > 0)].reset_index(drop=True)
    out["chi2"] = (out.b / out.se) ** 2
    return out


def exposure_scale(x: pd.DataFrame) -> dict:
    """Design 1.4: s = median of se * sqrt(2 f (1 - f) N) over stored variants with MAF >= 0.05."""
    maf = np.minimum(x.eaf, 1 - x.eaf)
    m = (maf >= 0.05) & np.isfinite(x.eaf)
    s = float(np.median(x.se[m] * np.sqrt(2 * x.eaf[m] * (1 - x.eaf[m]) * x.n[m])))
    in_sd = 0.8 <= s <= 1.1
    return {"s": s, "taken_as_sd_units": bool(in_sd), "divisor": 1.0 if in_sd else s, "n_variants_used": int(m.sum())}


def load_ais_eur() -> pd.DataFrame:
    """GCST90179478 stored rows.  ``b`` = EFFECT_RA, ``allele7`` = the seventh column (header 'Alt_Allele.1')."""
    t = pd.read_csv(S.extract_path("ais_eur"), sep="\t", dtype=str)
    out = _base(t, S.SOURCES["ais_eur"]["cols"])
    out["rsid"] = t["variant_id"]
    out["ref"], out["alt"], out["allele7"] = (t[k].str.upper() for k in ("Ref_Allele", "Alt_Allele", "Alt_Allele.1"))
    out["b"], out["se"], out["p"] = _num(t["EFFECT_RA"]), _num(t["EFFECT_SE"]), _num(t["p_value"])
    return out[out.key >= 0].reset_index(drop=True)


def orient_ais_eur(eur: pd.DataFrame, convention: str) -> pd.DataFrame:
    """Add ea / oa under one of the conventions 'alt', 'ref', 'allele7' (effect allele = that column)."""
    e = eur.copy()
    if convention == "alt":
        e["ea"], e["oa"] = e["alt"], e["ref"]
    elif convention == "ref":
        e["ea"], e["oa"] = e["ref"], e["alt"]
    elif convention == "allele7":
        e["ea"] = e["allele7"]
        e["oa"] = np.where(e["allele7"] == e["alt"], e["ref"], np.where(e["allele7"] == e["ref"], e["alt"], "N"))
    else:
        raise ValueError(convention)
    return e


def load_ais_jp() -> pd.DataFrame:
    """GCST008789 stored rows: ea = A1, oa = A2, b = ln(OR) for A1, se_ratio = |ln OR| / |z(P)|."""
    t = pd.read_csv(S.extract_path("ais_jp"), sep=r"\s+", dtype=str)
    out = _base(t, S.SOURCES["ais_jp"]["cols"])
    out["ea"], out["oa"] = t["A1"].str.upper(), t["A2"].str.upper()
    out["n_studies"] = _num(t["N"])
    out["p"], out["or"] = _num(t["P"]), _num(t["OR"])
    out["b"], out["se_ratio"] = mr.se_from_or_p(out["or"].to_numpy(), out["p"].to_numpy())
    return out[out.key >= 0].reset_index(drop=True)


def panel_match(t: pd.DataFrame, panel: L.Panel) -> np.ndarray:
    """Index into the panel of the variant with the same position and allele pair as each row of ``t`` (-1: none)."""
    bim = panel.bim
    idx = pd.DataFrame({"key": panel.key, "i": np.arange(len(bim)), "a1": bim["a1"].to_numpy(),
                        "a2": bim["a2"].to_numpy()})
    m = t[["key", "ea", "oa"]].reset_index(drop=True).reset_index().merge(idx, on="key", how="inner")
    rel = mr.allele_relation(m["ea"], m["oa"], m["a1"], m["a2"])
    m = m[rel != 0].assign(rel=rel[rel != 0]).drop_duplicates("index")
    out = np.full(len(t), -1, dtype=int)
    out[m["index"].to_numpy()] = m["i"].to_numpy()
    rel_out = np.zeros(len(t), dtype=int)
    rel_out[m["index"].to_numpy()] = m["rel"].to_numpy()
    return out, rel_out


def jp_standard_errors(jp: pd.DataFrame, eas: L.Panel) -> pd.DataFrame:
    """Design 1.4: se = se_ratio when |ln OR| >= 0.002; otherwise k_N / sqrt(2 f (1 - f)) from the EAS panel."""
    j = jp.copy()
    snp = mr.is_snp_pair(j.ea, j.oa)
    pi, rel = panel_match(j.assign(ea=np.where(snp, j.ea, "N")), eas)
    f1 = np.full(len(j), np.nan)
    ok = pi >= 0
    fa1 = eas.a1_freq(pi[ok])
    f1[ok] = np.where(rel[ok] == 1, fa1, 1 - fa1)
    j["eaf_eas_panel"] = f1
    het = np.sqrt(2 * f1 * (1 - f1))
    calib = (np.abs(j.b) >= 0.01) & np.isfinite(j.se_ratio) & np.isfinite(het) & (het > 0)
    k = (j.se_ratio * het)[calib].groupby(j.n_studies[calib]).median()
    pred = j.n_studies.map(k).to_numpy() / het
    small = ~(np.abs(j.b) >= 0.002)
    j["se"] = np.where(small, pred, j.se_ratio)
    j["se_source"] = np.where(small, "predicted", "ratio")
    j.loc[~np.isfinite(j.se) | ~(j.se > 0), ["se", "se_source"]] = [np.nan, "none"]
    j.attrs["k_by_n_studies"] = {int(a): float(b) for a, b in k.items()}
    j.attrs["n_calibration"] = int(calib.sum())
    return j


def orientation_evidence(eur: pd.DataFrame, jp: pd.DataFrame) -> dict:
    """Sign concordance of GCST90179478 with GCST008789 under each candidate effect-allele convention.

    Variant set fixed in the design: p < 5e-8 in GCST008789 and p < 1e-4 in GCST90179478; SNP, non-palindromic,
    compatible allele pairs only.  No exposure data are involved.
    """
    a = jp[(jp.p < 5e-8) & mr.is_snp_pair(jp.ea, jp.oa) & ~mr.is_palindromic(jp.ea, jp.oa)]
    b = eur[(eur.p < 1e-4)]
    m = a.merge(b, on="key", suffixes=("_jp", "_eur"))
    res = {"n_variants_p_rule": int(len(m)), "conventions": {}}
    for conv in ("alt", "ref", "allele7"):
        e = orient_ais_eur(m.rename(columns={"b_eur": "b"}), conv)
        rel = mr.allele_relation(m["ea"], m["oa"], e["ea"], e["oa"])
        use = (rel != 0) & (e["b"].to_numpy() != 0) & (m["b_jp"].to_numpy() != 0)
        agree = np.sign(m["b_jp"].to_numpy()[use]) == np.sign(rel[use] * e["b"].to_numpy()[use])
        res["conventions"][conv] = {"n": int(use.sum()), "share_same_sign": float(agree.mean()) if use.any() else None,
                                    "n_loci_1mb": int(len(np.unique(m["key"].to_numpy()[use] // 10**6)))}
    passing = [c for c, v in res["conventions"].items() if v["n"] >= 10 and v["share_same_sign"] >= 0.90]
    res["adopted"] = passing[0] if len(passing) == 1 else None
    return res


def catalog_risk_allele_check(jp: pd.DataFrame, assoc_json, rs_pos: dict) -> dict:
    """Does 'OR refers to A1' reproduce the risk alleles curated by the GWAS Catalog for GCST008789?"""
    rows = []
    by_key = jp.drop_duplicates("key", keep=False).set_index("key")
    for a in json.loads(assoc_json.read_text())["_embedded"]["associations"]:
        for sa in a.get("snp_allele", []):
            rs, allele = sa.get("rs_id"), str(sa.get("effect_allele", "?")).upper()
            try:
                orv = float(a.get("or_value"))
            except (TypeError, ValueError):
                continue
            for (c, q) in sorted(rs_pos.get(rs, [])):
                if not str(c).isdigit():
                    continue
                k = int(c) * 10**10 + int(q)
                if k in by_key.index and allele in "ACGT" and len(allele) == 1 and orv != 1:
                    r = by_key.loc[k]
                    if allele not in (r.ea, r.oa) or not np.isfinite(r.b) or r.b == 0:
                        continue
                    file_or_for_risk = r["or"] if r.ea == allele else 1.0 / r["or"]
                    rows.append({"rsid": rs, "risk_allele": allele, "catalog_or": orv, "file_a1": r.ea,
                                 "file_or_a1": float(r["or"]),
                                 "consistent_with_or_for_a1": bool((file_or_for_risk > 1) == (orv > 1))})
    d = pd.DataFrame(rows)
    return {"n_checked": int(len(d)), "n_consistent": int(d.consistent_with_or_for_a1.sum()) if len(d) else 0,
            "share_consistent": float(d.consistent_with_or_for_a1.mean()) if len(d) else None,
            "rows": d.to_dict("records")}


def select_instruments(x: pd.DataFrame, y: pd.DataFrame, panel: L.Panel, *, gws: np.ndarray,
                       r2: float = R2_PRIMARY, window: int = WINDOW, mode: str = "clump",
                       distance_window: int = 1_000_000):
    """Design 1.4.  ``x``: exposure-side rows (key, chr, pos, ea, oa, b, se, optional eaf / low_conf);
    ``gws``: boolean genome-wide-significance mask for ``x``; ``y``: outcome-side rows (key, ea, oa, b, se).

    Returns (instruments DataFrame with by signed to the exposure effect allele, funnel dict).
    """
    f = {"stored_rows": int(len(x)), "genome_wide_significant": int(gws.sum())}
    c = x[gws].copy()
    c = c[mr.is_snp_pair(c.ea, c.oa)]
    f["biallelic_snp"] = len(c)
    if "eaf" in c:
        c = c[np.minimum(c.eaf, 1 - c.eaf) >= 0.01]
    f["maf_ge_0.01"] = len(c)
    if "low_conf" in c:
        c = c[~c.low_conf.astype(bool)]
    f["not_low_confidence"] = len(c)
    c = c[~mr.is_palindromic(c.ea, c.oa)]
    f["not_palindromic"] = len(c)
    c = c[~((c.chr == MHC[0]) & (c.pos >= MHC[1]) & (c.pos <= MHC[2]))]
    f["outside_mhc"] = len(c)
    dup_x = x.key[x.key.duplicated(keep=False)].unique()
    c = c[~c.key.isin(dup_x)]
    f["unique_position_exposure"] = len(c)
    yy = y[~y.key.duplicated(keep=False)]
    yy = yy[np.isfinite(yy.b) & (yy.se > 0)]
    m = c.merge(yy[["key", "ea", "oa", "b", "se"]], on="key", suffixes=("", "_y"))
    f["present_in_outcome"] = len(m)
    rel = mr.allele_relation(m.ea, m.oa, m.ea_y, m.oa_y)
    m = m.assign(rel=rel)[rel != 0].reset_index(drop=True)
    f["alleles_compatible"] = len(m)
    pi, _ = panel_match(m, panel)
    m = m.assign(panel_i=pi)[pi >= 0].reset_index(drop=True)
    f["present_in_panel"] = len(m)
    stat = (m.b / m.se) ** 2
    if len(m) == 0:
        kept = np.empty(0, dtype=int)
    elif mode == "clump":
        kept = L.clump(m.chr.to_numpy(), m.pos.to_numpy(), stat.to_numpy(),
                       L.standardise(panel.G[m.panel_i.to_numpy()]), r2, window)
    elif mode == "distance":
        kept = L.distance_prune(m.chr.to_numpy(), m.pos.to_numpy(), stat.to_numpy(), distance_window)
    else:
        raise ValueError(mode)
    ins = m.iloc[np.sort(kept)].copy()
    f["independent_instruments"] = len(ins)
    ins["panel_id"] = panel.bim["id"].to_numpy()[ins.panel_i.to_numpy()]
    out = pd.DataFrame({"chr": ins.chr, "pos": ins.pos, "effect_allele": ins.ea, "other_allele": ins.oa,
                        "eaf_exposure": ins["eaf"] if "eaf" in ins else np.nan, "bx": ins.b, "sx": ins.se,
                        "by": ins.rel * ins.b_y, "sy": ins.se_y, "outcome_alleles_swapped": ins.rel == -1,
                        "panel_id": ins.panel_id}).sort_values(["chr", "pos"]).reset_index(drop=True)
    return out, {k: int(v) for k, v in f.items()}
