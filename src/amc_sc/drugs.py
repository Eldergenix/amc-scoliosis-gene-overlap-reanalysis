"""M5: drug-target action table, sign / time-window filtering and reversal scoring."""
from __future__ import annotations

import numpy as np
import pandas as pd

from . import causal as ca
from . import mechanism as mech

MUSCLE_NACHR = {"HGNC:1955": "CHRNA1", "HGNC:1967": "CHRNG"}          # subunits named in the negative control
CURARE_NAME_STEMS = ("CURONIUM", "CURIUM", "CURARINE", "CURINE", "GALLAMINE", "ALCURONIUM")
PHD_HGNC = {"HGNC:1232": "EGLN1", "HGNC:14660": "EGLN2", "HGNC:14661": "EGLN3"}
# Subunits of the muscle-type nicotinic receptor (adult and fetal), for the functional-direction override
NMJ_RECEPTOR_SYMBOLS = ("CHRNA1", "CHRNB1", "CHRND", "CHRNE", "CHRNG")
OVERRIDE_LABEL = "inhibiting (functional override: depolarizing neuromuscular blocker)"


# ----------------------------------------------------------------------------------------------------------------
# Drug - gene action table
# ----------------------------------------------------------------------------------------------------------------
def build_drug_table(mechanisms: pd.DataFrame, targets: pd.DataFrame, molecules: pd.DataFrame,
                     up2hgnc: dict, symbols: dict, chembl_version: str) -> tuple[pd.DataFrame, dict]:
    """One row per (parent molecule, HGNC gene): ChEMBL action types as given, direction tau, phase, sources."""
    t = targets.copy()
    t["hgnc_id"] = t["accession"].map(up2hgnc)
    human = t["target_organism"].eq("Homo sapiens")
    counts = {"mechanism_rows": int(len(mechanisms)),
              "mechanism_rows_without_target": int(mechanisms["target_chembl_id"].isna().sum()),
              "targets": int(t["target_chembl_id"].nunique()),
              "targets_non_human": int(t.loc[~human, "target_chembl_id"].nunique()),
              "target_components_unmapped_to_hgnc": int((human & t["accession"].notna() & t["hgnc_id"].isna()).sum())}
    t = t[human & t["hgnc_id"].notna()]
    m = mechanisms.copy()
    m["drug_id"] = m["parent_molecule_chembl_id"].fillna(m["molecule_chembl_id"])
    m["tau_row"] = m["action_type"].map(ca.action_direction).astype(int)
    m["action_type"] = m["action_type"].fillna("NOT STATED")
    j = m.merge(t[["target_chembl_id", "target_pref_name", "target_type", "hgnc_id"]].drop_duplicates(),
                on="target_chembl_id", how="inner")
    counts["mechanism_rows_mapped_to_human_gene"] = int(j["mec_id"].nunique())
    join = lambda x: ";".join(sorted({str(v) for v in x if pd.notna(v) and str(v) != ""}))

    def refs(col):
        out = set()
        for lst in col:
            for r in (lst if isinstance(lst, (list, tuple, np.ndarray)) else []):
                if isinstance(r, dict) and r.get("ref_type") and r.get("ref_id"):
                    out.add(f"{r['ref_type']}:{r['ref_id']}")
        return ";".join(sorted(out))

    g = j.groupby(["drug_id", "hgnc_id"], sort=True)
    d = g.agg(action_type=("action_type", join), n_pos=("tau_row", lambda s: int((s > 0).sum())),
              n_neg=("tau_row", lambda s: int((s < 0).sum())), mechanism_of_action=("mechanism_of_action", join),
              target_chembl_id=("target_chembl_id", join), target_type=("target_type", join),
              target_pref_name=("target_pref_name", join), mec_ids=("mec_id", join),
              mechanism_comment=("mechanism_comment", join),
              mechanism_max_phase=("max_phase", lambda s: pd.to_numeric(s, errors="coerce").max()),
              references=("mechanism_refs", refs)).reset_index()
    d["tau"] = np.where((d["n_pos"] > 0) & (d["n_neg"] == 0), 1, np.where((d["n_neg"] > 0) & (d["n_pos"] == 0), -1, 0))
    d["direction"] = np.where(d["tau"] == 1, "activating", np.where(d["tau"] == -1, "inhibiting",
                              np.where((d["n_pos"] > 0) & (d["n_neg"] > 0), "conflicting", "undirected")))
    mol = molecules.drop_duplicates("molecule_chembl_id").set_index("molecule_chembl_id")
    d["drug"] = d["drug_id"].map(mol["pref_name"]) if len(mol) else None
    d["molecule_type"] = d["drug_id"].map(mol["molecule_type"]) if len(mol) else None
    mp = pd.to_numeric(d["drug_id"].map(mol["molecule_max_phase"]), errors="coerce") if len(mol) else np.nan
    d["clinical_phase"] = pd.Series(mp, index=d.index).fillna(d["mechanism_max_phase"])
    d["atc_codes"] = d["drug_id"].map(mol["atc_codes"]).fillna("") if "atc_codes" in mol else ""
    d["gene"] = d["hgnc_id"].map(symbols)
    d["via_complex_or_family"] = ~d["target_type"].eq("SINGLE PROTEIN")
    d["source"] = f"{chembl_version} mechanism table (mec_id " + d["mec_ids"] + ")"
    d["source_type"] = "database"
    d = d.rename(columns={"drug_id": "chembl_id"}).drop(columns=["n_pos", "n_neg", "mechanism_max_phase"])
    counts.update(drug_gene_pairs=int(len(d)), drugs=int(d["chembl_id"].nunique()), genes=int(d["hgnc_id"].nunique()),
                  pairs_activating=int((d["tau"] == 1).sum()), pairs_inhibiting=int((d["tau"] == -1).sum()),
                  pairs_undirected=int((d["direction"] == "undirected").sum()),
                  pairs_conflicting=int((d["direction"] == "conflicting").sum()))
    return d, counts


def apply_functional_overrides(d: pd.DataFrame, nmj_hgnc: set[str]) -> pd.DataFrame:
    """Functional direction where ChEMBL's molecular action type is the opposite of the net effect.

    Depolarizing neuromuscular blockers are annotated as (partial) agonists of the muscle-type nicotinic receptor,
    but their net effect is a block of neuromuscular transmission. A drug - subunit pair with tau = +1 is set to
    tau = -1 when ChEMBL itself classifies the drug as a peripherally acting muscle relaxant (ATC group M03A) or
    annotates the mechanism as depolarizing (``mechanism_comment``). The action type is kept as given.
    """
    d = d.copy()
    atc = d["atc_codes"].fillna("").str.contains(r"(?:^|;)M03A")
    depol = d["mechanism_comment"].fillna("").str.contains("depolari", case=False)
    hit = d["hgnc_id"].isin(nmj_hgnc) & (d["tau"] == 1) & (atc | depol) & (d["source_type"] == "database")
    d["functional_override"] = hit
    d.loc[hit, "tau"] = -1
    d.loc[hit, "direction"] = OVERRIDE_LABEL
    return d


def curated_drug_rows(symbols: dict, chembl_lookup: dict) -> pd.DataFrame:
    """Literature-curated drug - gene rows (flagged; never counted as database-derived)."""
    rows = []
    for name, sym, hid, tau, action, key, quote in mech.LIT_DRUGS:
        if symbols.get(hid) != sym:
            raise RuntimeError(f"curated HGNC ID / symbol mismatch for {hid}")
        rows.append({"chembl_id": chembl_lookup.get(name, "not found in ChEMBL by name"), "hgnc_id": hid,
                     "action_type": action, "mechanism_of_action": action, "target_chembl_id": "",
                     "target_type": "literature", "target_pref_name": sym, "mec_ids": "",
                     "mechanism_comment": "", "references":
                     f"PMID:{mech.LIT_SOURCES[key]['pmid']}", "tau": tau,
                     "direction": "inhibiting" if tau < 0 else "activating", "drug": name, "molecule_type": "",
                     "clinical_phase": np.nan, "atc_codes": "", "gene": sym, "via_complex_or_family": False,
                     "source": f"{mech._cite(key)}: \"{quote}\"", "source_type": "literature_curated"})
    return pd.DataFrame(rows)


def flag_curarizing(d: pd.DataFrame) -> pd.Series:
    """Neuromuscular-blocking nicotinic antagonists: tau = -1 on a muscle-type receptor subunit named in the
    negative control and either ATC group M03A (peripherally acting muscle relaxants) or a curare-type name."""
    name = d["drug"].fillna("").str.upper()
    by_name = name.apply(lambda s: any(k in s for k in CURARE_NAME_STEMS))
    by_atc = d["atc_codes"].fillna("").str.contains(r"(?:^|;)M03A")
    override = d["functional_override"] if "functional_override" in d else False
    return d["hgnc_id"].isin(MUSCLE_NACHR) & (d["tau"] == -1) & (by_name | by_atc) & ~override


# ----------------------------------------------------------------------------------------------------------------
# Pairs and filters
# ----------------------------------------------------------------------------------------------------------------
def build_pairs(drug_table: pd.DataFrame, mech_table: pd.DataFrame, windows: pd.DataFrame) -> pd.DataFrame:
    """One row per (drug, gene, documented allele class) for genes in the mechanism table, with the sign filter
    and the time-window filter applied."""
    mt = mech_table.set_index("hgnc_id")
    wt = windows.set_index("hgnc_id")
    d = drug_table[drug_table["hgnc_id"].isin(mt.index)]
    rows = []
    for r in d.itertuples(index=False):
        m = mt.loc[r.hgnc_id]
        w = wt.loc[r.hgnc_id]
        for label, mval in ca.allele_classes(m["call"], bool(m["has_lof_evidence"]), bool(m["has_gof_evidence"])):
            status, reason = ca.sign_filter(int(r.tau), mval, m["call"])
            week = None if pd.isna(w["prenatal_until_week"]) else int(w["prenatal_until_week"])
            post_ok, label_w = ca.window_filter(w["window_class"], week, "postnatal")
            pre_ok, _ = ca.window_filter(w["window_class"], week, "prenatal")
            if w["window_class"] == "developmental_perinatal":
                label_w = "Prenatal to early postnatal (developmental isoform)"
            rows.append({"drug": r.drug, "chembl_id": r.chembl_id, "target_gene": r.gene, "hgnc_id": r.hgnc_id,
                         "action": r.action_type, "direction": r.direction, "tau": int(r.tau),
                         "mechanism_call": m["call"], "allele_class": label, "m": mval,
                         "mechanism_source": m["source"], "table1_category": m["table1_category"],
                         "partition": m["partition"], "filter_status": status, "filter_reason": reason,
                         "window_class": w["window_class"], "prenatal_until_week": week,
                         "intervention_window": label_w, "prenatal_dosing_allowed": bool(pre_ok),
                         "postnatal_dosing_allowed": bool(post_ok), "window_source": w["source"],
                         "clinical_phase": r.clinical_phase, "via_complex_or_family": bool(r.via_complex_or_family),
                         "target_type": r.target_type, "drug_source": r.source, "source_type": r.source_type,
                         "is_curarizing": bool(getattr(r, "is_curarizing", False)),
                         "functional_override": bool(getattr(r, "functional_override", False))})
    p = pd.DataFrame(rows)
    p["subtype"] = np.where(p["allele_class"].isin(["LoF", "GoF"]),
                            p["table1_category"].fillna("uncategorised") + "|" + p["allele_class"], "")
    return p.sort_values(["hgnc_id", "allele_class", "chembl_id"],
                         key=lambda s: s.str[5:].astype(int) if s.name == "hgnc_id" else s).reset_index(drop=True)


def rejected_table(pairs: pd.DataFrame) -> pd.DataFrame:
    """Every rejection with its reason: sign-consistency (any dosing window) and time-window (postnatal)."""
    cols = ["drug", "chembl_id", "target_gene", "hgnc_id", "action", "tau", "mechanism_call", "allele_class",
            "source_type", "is_curarizing", "functional_override"]
    s = pairs.loc[pairs["filter_status"] == ca.REJECTED, cols + ["filter_reason", "intervention_window"]].copy()
    s["dosing_window"] = "any"
    s["reason"] = s.pop("filter_reason")
    s["rejected_by"] = "sign_consistency"
    w = pairs.loc[~pairs["postnatal_dosing_allowed"], cols + ["intervention_window", "prenatal_until_week",
                                                             "filter_status"]].copy()
    w["dosing_window"] = "postnatal"
    w["reason"] = ("time_window: target expressed only prenatally before week "
                   + w.pop("prenatal_until_week").astype("Int64").astype(str)
                   + np.where(w.pop("filter_status") == ca.REJECTED, " (pair also rejected by the sign filter)", ""))
    w["rejected_by"] = "time_window"
    out = pd.concat([s, w], ignore_index=True)
    return out[cols + ["dosing_window", "rejected_by", "reason", "intervention_window"]].sort_values(
        ["target_gene", "allele_class", "chembl_id", "dosing_window"]).reset_index(drop=True)


# ----------------------------------------------------------------------------------------------------------------
# Scoring
# ----------------------------------------------------------------------------------------------------------------
def drug_matrix(drug_table: pd.DataFrame, drug_ids: list[str], nodes: list[str]) -> np.ndarray:
    """V[node, drug] = tau over the directed target genes of each drug (undirected / conflicting = 0)."""
    idx = {n: i for i, n in enumerate(nodes)}
    col = {d: i for i, d in enumerate(drug_ids)}
    V = np.zeros((len(nodes), len(drug_ids)))
    d = drug_table[drug_table["chembl_id"].isin(col) & (drug_table["tau"] != 0) & drug_table["hgnc_id"].isin(idx)]
    V[d["hgnc_id"].map(idx).to_numpy(), d["chembl_id"].map(col).to_numpy()] = d["tau"].to_numpy(float)
    return V


def subtype_vectors(mech_table: pd.DataFrame, nodes: list[str]) -> tuple[np.ndarray, list[str]]:
    """Category subtypes: Table 1 category x allele class, v = m_g on genes with a definite call."""
    idx = {n: i for i, n in enumerate(nodes)}
    m = mech_table[mech_table["call"].isin(["-1", "+1"])].copy()
    m["subtype"] = m["table1_category"].fillna("uncategorised") + "|" + np.where(m["call"] == "-1", "LoF", "GoF")
    names = sorted(m["subtype"].unique())
    V = np.zeros((len(nodes), len(names)))
    for j, s in enumerate(names):
        sub = m[m["subtype"] == s]
        V[sub["hgnc_id"].map(idx).to_numpy(), j] = np.where(sub["call"] == "-1", -1.0, 1.0)
    return V, names


def score_pairs(pairs: pd.DataFrame, drug_table: pd.DataFrame, mech_table: pd.DataFrame, A, nodes: list[str],
                beta: float) -> pd.DataFrame:
    """Add category-subtype and gene-subtype reversal scores (K, k = 1..3), the K0 sensitivity (k = 0..3) and the
    leave-target-out variants to every pair row."""
    idx = {n: i for i, n in enumerate(nodes)}
    drugs = sorted(pairs["chembl_id"].unique())
    dcol = {d: i for i, d in enumerate(drugs)}
    Vd = drug_matrix(drug_table, drugs, nodes)
    Vs, snames = subtype_vectors(mech_table, nodes)
    scol = {s: i for i, s in enumerate(snames)}
    genes = sorted(pairs["hgnc_id"].unique())
    gcol = {g: i for i, g in enumerate(genes)}
    Eg = np.zeros((len(nodes), len(genes)))
    Eg[[idx[g] for g in genes], np.arange(len(genes))] = 1.0
    out = pairs.copy()
    di = out["chembl_id"].map(dcol).to_numpy()
    gi = out["hgnc_id"].map(gcol).to_numpy()
    tau = out["tau"].to_numpy(float)
    mval = out["m"].to_numpy(float)
    si = out["subtype"].map(scol)
    Vd_off = Vd.copy()                                             # drug vectors without any disease-gene target
    Vd_off[[idx[g] for g in mech_table["hgnc_id"] if g in idx], :] = 0.0
    for tag, ident in (("", False), ("_k0", True)):
        KVd = ca.katz_apply(A, Vd, beta, include_identity=ident)
        KVd_off = ca.katz_apply(A, Vd_off, beta, include_identity=ident)
        KVs = ca.katz_apply(A, Vs, beta, include_identity=ident)
        KEg = ca.katz_apply(A, Eg, beta, include_identity=ident)
        cat = np.full(len(out), np.nan)
        cat_off = np.full(len(out), np.nan)
        cat_lto = np.full(len(out), np.nan)
        gene = np.full(len(out), np.nan)
        for lo in range(0, len(out), 2000):
            sl = slice(lo, lo + 2000)
            Kd = KVd[:, di[sl]]
            Kd_lto = Kd - KEg[:, gi[sl]] * tau[sl]                 # tested gene removed from the drug vector
            Kg = KEg[:, gi[sl]] * mval[sl]
            ok_g = np.isfinite(mval[sl])
            num = -(Kd * Kg).sum(0)
            den = np.linalg.norm(Kd, axis=0) * np.linalg.norm(Kg, axis=0)
            with np.errstate(invalid="ignore", divide="ignore"):
                gene[sl] = np.where(ok_g & (den > 0), num / den, np.nan)
            s_idx = si.iloc[sl].to_numpy()
            has = ~pd.isna(s_idx)
            if has.any():
                Ks = KVs[:, s_idx[has].astype(int)]
                for arr, K in ((cat, Kd[:, has]), (cat_lto, Kd_lto[:, has]),
                               (cat_off, KVd_off[:, di[sl]][:, has])):
                    den = np.linalg.norm(K, axis=0) * np.linalg.norm(Ks, axis=0)
                    with np.errstate(invalid="ignore", divide="ignore"):
                        v = np.where(den > 1e-300, -(K * Ks).sum(0) / den, np.nan)
                    tmp = arr[sl]
                    tmp[has] = v
                    arr[sl] = tmp
        # a leave-target-out vector that is numerically zero is undefined, not a tiny cosine
        out[f"reversal_score{tag}"] = np.clip(cat, -1, 1)
        out[f"reversal_score_gene{tag}"] = np.clip(gene, -1, 1)
        out[f"reversal_score_leave_target_out{tag}"] = np.clip(cat_lto, -1, 1)
        out[f"reversal_score_off_disease_targets{tag}"] = np.clip(cat_off, -1, 1)
    n_dir = drug_table[drug_table["tau"] != 0].groupby("chembl_id")["hgnc_id"].nunique()
    out["n_directed_targets_of_drug"] = out["chembl_id"].map(n_dir).fillna(0).astype(int)
    single = (out["n_directed_targets_of_drug"] <= 1) & (out["tau"] != 0)
    out.loc[single | (out["tau"] == 0) & (out["n_directed_targets_of_drug"] == 0),
            ["reversal_score_leave_target_out", "reversal_score_leave_target_out_k0"]] = np.nan
    return out


def auroc(pos: np.ndarray, neg: np.ndarray) -> float:
    """Mann-Whitney AUROC, P(score_pos > score_neg) + 0.5 P(tie); NaN if a group is empty."""
    pos, neg = np.asarray(pos, float), np.asarray(neg, float)
    pos, neg = pos[np.isfinite(pos)], neg[np.isfinite(neg)]
    if len(pos) == 0 or len(neg) == 0:
        return float("nan")
    from scipy.stats import rankdata
    r = rankdata(np.concatenate([pos, neg]))
    return float((r[:len(pos)].sum() - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg)))


def separation_check(scored: pd.DataFrame) -> dict:
    """Does the reversal score separate SAFE from sign-REJECTED pairs on its own?

    Pair-level AUROC, and a gene-level AUROC on the median score per (gene, allele class): pairs of one gene share
    the disease vector and mostly the drug class, so pairs are not independent observations.
    """
    from scipy.stats import mannwhitneyu
    safe = scored[scored["filter_status"] == ca.SAFE]
    rej = scored[scored["filter_status"] == ca.REJECTED]
    out = {"n_safe": int(len(safe)), "n_sign_rejected": int(len(rej)),
           "n_safe_genes": int(safe["hgnc_id"].nunique()), "n_sign_rejected_genes": int(rej["hgnc_id"].nunique())}
    for col in [c for c in scored.columns if c.startswith("reversal_score")]:
        a, b = safe[col].to_numpy(float), rej[col].to_numpy(float)
        ga = safe.groupby(["hgnc_id", "allele_class"])[col].median().dropna().to_numpy(float)
        gb = rej.groupby(["hgnc_id", "allele_class"])[col].median().dropna().to_numpy(float)
        p = float(mannwhitneyu(ga, gb, alternative="two-sided").pvalue) if len(ga) and len(gb) else float("nan")
        out[col] = {"auroc_safe_vs_rejected": auroc(a, b), "n_safe_defined": int(np.isfinite(a).sum()),
                    "n_rejected_defined": int(np.isfinite(b).sum()),
                    "median_safe": float(np.nanmedian(a)) if np.isfinite(a).any() else None,
                    "median_rejected": float(np.nanmedian(b)) if np.isfinite(b).any() else None,
                    "gene_level_auroc": auroc(ga, gb), "gene_level_n_safe": int(len(ga)),
                    "gene_level_n_rejected": int(len(gb)), "gene_level_mannwhitney_p": p}
    return out
