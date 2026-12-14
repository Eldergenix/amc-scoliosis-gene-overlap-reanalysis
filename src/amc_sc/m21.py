"""M21 - Variant-level chemistry: predicted folding-stability change of the hub alleles, loss-type versus
gain-of-function / dominant-negative contrast, and conservation of the blebbistatin pocket across myosin II isoforms.

``run()`` regenerates every file under results/m21/ and data/processed/m21_variant_stability.parquet offline from
(a) the predictor output tables written by ``amc_sc.m21_predict`` (data/processed/m21_hub_*.csv, m21_s669_*.csv),
(b) outputs of M3, M7, M11 and M12, and (c) cached raw files. Design: CHANGELOG_m21.md, section 1.
Research hypotheses only; nothing here is treatment guidance.
"""
from __future__ import annotations

import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats as st

from . import EXTERNAL, PROCESSED, RESULTS
from . import m21_predict as MP
from . import pocket as PK
from . import stabpred as SP
from . import stabstats as SS

OUT = RESULTS / "m21"
STEP = "M21"
DESIGN_LOGGED_UTC = "2026-11-30T14:07:00Z"
SEED = (42, 21)
B_PERM = 100_000
PLDDT_MIN, PLDDT_HIGH = 70.0, 90.0
MIN_PER_CLASS, MIN_PER_CLASS_SMALL, MIN_PER_STRATUM = 10, 5, 2
DESTAB_CUT = 1.0                                   # kcal/mol, descriptive only
LOSS, GAIN, UNLAB, CONFLICT = "loss_type", "gain_or_dn", "unlabelled", "conflict"
HUBS = ["MYH3", "PIEZO2", "RYR1", "FBN2", "TNNI2"]
# entity-level mechanism statement added in M21 (not in M7 / M12); see CHANGELOG_m21.md 1.2
RYR1_HGNC, RYR1_GAIN_ENTITY = "HGNC:10483", "OMIM:145600"
RYR1_SOURCE = {"pmid": "42948550", "journal": "Hum Mutat", "year": 2026, "level": "abstract (Europe PMC)",
               "quote": "Gain of function RYR1 mutations usually affect the biophysical properties of the calcium "
                        "channel and are associated with malignant hyperthermia susceptibility trait with or "
                        "without a myopathy."}
POCKET_PDB, POCKET_LIGAND, POCKET_CHAIN, POCKET_ENTITY = "1YV3", "BIT", "A", "1"
POCKET_CITATION = {"pdb_id": "1YV3", "title": "The structural basis of blebbistatin inhibition and specificity for "
                   "myosin II", "pmid": "15750603", "doi": "10.1038/nsmb908", "journal": "Nat Struct Mol Biol",
                   "year": 2005}
SARCOMERIC = ["MYH1", "MYH2", "MYH3", "MYH4", "MYH6", "MYH7", "MYH7B", "MYH8", "MYH13", "MYH15"]
NONSARCOMERIC = ["MYH9", "MYH10", "MYH11", "MYH14"]
MYOSIN_ACC = {"MYH1": "P12882", "MYH2": "Q9UKX2", "MYH3": "P11055", "MYH4": "Q9Y623", "MYH6": "P13533",
              "MYH7": "P12883", "MYH7B": "A7E2Y1", "MYH8": "P13535", "MYH13": "Q9UKX3", "MYH15": "Q9Y2K3",
              "MYH9": "P35579", "MYH10": "P35580", "MYH11": "P35749", "MYH14": "Q7Z406"}   # HGNC table of M0
DICTY_ACC = "P08799"
INTERFACE_ACC = {"PIEZO2": "Q9H5I5", "TNNI2": "P48788", "MYH3": "P11055", "RYR1": "P21817", "FBN2": "P35556"}


# ----------------------------------------------------------------------------- small helpers
def _dump(obj, path: Path) -> None:
    path.write_text(json.dumps(obj, indent=2, sort_keys=True, default=_json_default) + "\n")


def _json_default(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    raise TypeError(type(o))


def _csv(df: pd.DataFrame, path: Path) -> None:
    df.to_csv(path, index=False, float_format="%.10g", lineterminator="\n")


def _sha(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _rng(stream: int) -> np.random.Generator:
    return np.random.default_rng([*SEED, stream])


# ----------------------------------------------------------------------------- labels (label tables only)
def inheritance_tokens(entity_inheritance: str) -> frozenset:
    return frozenset(t for t in str(entity_inheritance or "").split("|") if t in ("AD", "AR"))


def allele_label(tokens, hgnc_id: str, condition_ids: str, has_lof: bool, any_gof_or_dn: bool) -> tuple[str, str]:
    """(label, basis) under the rule of CHANGELOG_m21.md 1.2."""
    ids = set(str(condition_ids or "").split("|"))
    if tokens == {"AR"} and has_lof:
        return LOSS, "M12 recessive entities only; M7 loss-of-function evidence"
    if tokens == {"AD"}:
        if any_gof_or_dn:
            return GAIN, "M12 dominant entities only; M7 gain-of-function or dominant-negative evidence"
        if hgnc_id == RYR1_HGNC and RYR1_GAIN_ENTITY in ids:
            return GAIN, "M12 dominant entities only incl. OMIM:145600; M21 source PMID 42948550"
    return UNLAB, ""


def label_table(m12: pd.DataFrame, m7: pd.DataFrame) -> pd.DataFrame:
    """Mechanism label per row of the M12 allele table (458 rows). Reads no structural or predictor column."""
    g = m7.set_index("hgnc_id")
    lof, gofdn = g["has_lof_evidence"].astype(bool).to_dict(), g["any_gof_or_dn"].astype(bool).to_dict()
    keep = ["gene", "hgnc_id", "uniprot_acc", "uniprot_position", "ref", "alt", "protein_change",
            "clinvar_variation_id", "in_clinvar_plp_m3", "entity_inheritance", "source_condition_ids",
            "entity_class_scheme", "entity_class", "entity_class_clinvar"]
    t = m12[keep].copy()
    lab = [allele_label(inheritance_tokens(e), h, c, lof.get(h, False), gofdn.get(h, False))
           for e, h, c in zip(t["entity_inheritance"], t["hgnc_id"], t["source_condition_ids"])]
    t["mechanism_label"] = [a for a, _ in lab]
    t["mechanism_label_basis"] = [b for _, b in lab]
    t["uniprot_position"] = t["uniprot_position"].astype(int)
    return t


def unit_label(labels) -> str:
    s = set(labels) - {UNLAB}
    return CONFLICT if len(s) > 1 else (s.pop() if s else UNLAB)


# ----------------------------------------------------------------------------- assembly
def interface_pdb_ids(acc: str) -> list[str]:
    p = EXTERNAL / f"pdbe/interface_residues_{acc}.json.gz"
    if not p.exists():
        return []
    j = json.loads(gzip.open(p, "rt").read())
    s = set()
    for part in j.get(acc, {}).get("data", []):
        for r in part.get("residues", []):
            s.update(r.get("allPDBEntries", []))
    return sorted(s)


def load_inputs() -> dict:
    return {"coords": pd.read_parquet(RESULTS / "m3" / "variant_coordinates.parquet"),
            "m11": pd.read_csv(RESULTS / "m11" / "hub_variant_alphamissense_location.csv"),
            "m12": pd.read_parquet(PROCESSED / "m12_allele_labels.parquet"),
            "m7": pd.read_parquet(PROCESSED / "m7_gene_mechanism_inheritance.parquet"),
            "hub_input": pd.read_csv(MP.HUB_INPUT), "tm": pd.read_csv(MP.HUB_TM), "ev": pd.read_csv(MP.HUB_EV)}


def structure_table(inp: dict) -> pd.DataFrame:
    """One row per allele (448 M3 alleles + the UniProt-only alleles of M12) with predictor values and
    structural covariates. No mechanism label is read here."""
    c = inp["coords"][["gene", "hgnc_id", "uniprot_acc", "clinvar_variation_id", "protein_change", "position",
                       "ref", "alt", "model_id", "fragment", "plddt", "domain_class"]].copy()
    c["in_clinvar_plp_m3"] = True
    m11 = inp["m11"][["clinvar_variation_id", "am_pathogenicity", "am_class", "sasa", "rsa", "buried_rsa_lt_0.20",
                      "interface_partners", "interface_status", "location_class"]]
    c = c.merge(m11, on="clinvar_variation_id", how="left", validate="one_to_one")
    u = inp["m12"][~inp["m12"]["in_clinvar_plp_m3"]]
    u = pd.DataFrame({"gene": u["gene"], "hgnc_id": u["hgnc_id"], "uniprot_acc": u["uniprot_acc"],
                      "clinvar_variation_id": np.nan, "protein_change": u["protein_change"],
                      "position": u["uniprot_position"].astype(int), "ref": u["ref"], "alt": u["alt"],
                      "model_id": u["model_id"], "fragment": u["model_id"].str.extract(r"-F(\d+)$")[0].astype(int),
                      "plddt": u["plddt"], "domain_class": u["domain_class"], "in_clinvar_plp_m3": False})
    t = pd.concat([c, u], ignore_index=True)
    t["position"] = t["position"].astype(int)
    key = ["uniprot_acc", "position", "ref", "alt"]
    hi = inp["hub_input"][key + ["model_file", "resseq", "mutation"]]
    t = t.merge(hi, on=key, how="left", validate="many_to_one")
    for name, tab in (("thermompnn", inp["tm"]), ("evoef2", inp["ev"])):
        p = tab.rename(columns={"ddg": f"ddg_{name}", "status": f"status_{name}"})
        t = t.merge(p, on=["model_file", "mutation"], how="left", validate="many_to_one")
    assessed = t["interface_status"].fillna("").str.startswith("assessed")
    t["interface"] = np.where(~t["in_clinvar_plp_m3"], "not assessed",
                              np.where(~assessed, "not assessed",
                                       np.where(t["interface_partners"].fillna("") != "", "yes", "no")))
    t["core"] = np.where(t["rsa"].isna(), "not assessed", np.where(t["rsa"] < 0.20, "yes", "no"))
    t["cysteine_change"] = (t["ref"] == "C") | (t["alt"] == "C")
    t["unit_id"] = t["gene"] + ":" + t["ref"] + t["position"].astype(str) + t["alt"]
    return t


def allele_table(inp: dict) -> pd.DataFrame:
    """The reusable table: structure_table joined with the mechanism labels (first and only label merge)."""
    s = structure_table(inp)
    lab = label_table(inp["m12"], inp["m7"])
    a = lab[lab["in_clinvar_plp_m3"]][["clinvar_variation_id", "entity_inheritance", "source_condition_ids",
                                       "entity_class_scheme", "entity_class", "entity_class_clinvar",
                                       "mechanism_label", "mechanism_label_basis"]]
    b = lab[~lab["in_clinvar_plp_m3"]].rename(columns={"uniprot_position": "position"})[
        ["uniprot_acc", "position", "ref", "alt", "entity_inheritance", "source_condition_ids",
         "entity_class_scheme", "entity_class", "entity_class_clinvar", "mechanism_label", "mechanism_label_basis"]]
    s1 = s[s["in_clinvar_plp_m3"]].copy()
    s1["clinvar_variation_id"] = s1["clinvar_variation_id"].astype("int64")
    s1 = s1.merge(a, on="clinvar_variation_id", how="left", validate="one_to_one")
    s2 = s[~s["in_clinvar_plp_m3"]].merge(b, on=["uniprot_acc", "position", "ref", "alt"], how="left",
                                          validate="one_to_one")
    t = pd.concat([s1, s2], ignore_index=True)
    # UniProt-only alleles have no ClinVar submission: they carry an M12 entity class but no mechanism label here
    t.loc[~t["in_clinvar_plp_m3"], ["mechanism_label", "mechanism_label_basis"]] = [UNLAB, ""]
    ul = t[t["in_clinvar_plp_m3"]].groupby("unit_id")["mechanism_label"].agg(unit_label)
    t["unit_mechanism_label"] = np.where(t["in_clinvar_plp_m3"], t["unit_id"].map(ul), UNLAB)
    cols = ["gene", "hgnc_id", "uniprot_acc", "position", "ref", "alt", "protein_change", "unit_id",
            "clinvar_variation_id", "in_clinvar_plp_m3", "model_id", "fragment", "model_file", "resseq",
            "ddg_thermompnn", "status_thermompnn", "ddg_evoef2", "status_evoef2", "plddt", "sasa", "rsa", "core",
            "interface", "interface_partners", "interface_status", "location_class", "am_pathogenicity", "am_class",
            "domain_class", "cysteine_change", "entity_inheritance", "source_condition_ids", "mechanism_label",
            "mechanism_label_basis", "unit_mechanism_label", "entity_class_scheme", "entity_class",
            "entity_class_clinvar"]
    t = t[cols].rename(columns={"position": "uniprot_position"})
    t["clinvar_variation_id"] = t["clinvar_variation_id"].astype("Int64")
    return t.sort_values(["gene", "uniprot_position", "alt", "in_clinvar_plp_m3", "clinvar_variation_id"],
                         ascending=[True, True, True, False, True]).reset_index(drop=True)


def unit_table(alleles: pd.DataFrame, clinvar_only: bool = True, class_col: str | None = None) -> pd.DataFrame:
    """One row per unique residue substitution. With ``class_col`` the unit class is the union of that column over
    the unit's alleles (conflicting classes -> 'conflict')."""
    a = alleles[alleles["in_clinvar_plp_m3"]] if clinvar_only else alleles
    first = a.sort_values("in_clinvar_plp_m3", ascending=False).drop_duplicates("unit_id")
    u = first[["unit_id", "gene", "uniprot_acc", "uniprot_position", "ref", "alt", "model_file", "ddg_thermompnn",
               "ddg_evoef2",
               "plddt", "rsa", "core", "interface", "location_class", "am_pathogenicity", "domain_class",
               "cysteine_change", "unit_mechanism_label"]].copy()
    u["n_alleles"] = u["unit_id"].map(a.groupby("unit_id").size())
    if class_col is not None:
        def agg(v):
            s = {x for x in v if x in CLASS_PAIRS_FLAT}
            return CONFLICT if len(s) > 1 else (s.pop() if s else UNLAB)
        u["unit_class"] = u["unit_id"].map(a.groupby("unit_id")[class_col].agg(agg))
    return u.sort_values(["gene", "uniprot_position", "alt"]).reset_index(drop=True)


CLASS_PAIRS = {"MYH3": ("vertebral_fusion", "distal_arthrogryposis"), "PIEZO2": ("recessive_daipt", "dominant_da")}
CLASS_PAIRS_FLAT = {c for p in CLASS_PAIRS.values() for c in p}


# ----------------------------------------------------------------------------- contrasts
def contrast(d: pd.DataFrame, value: str, x_col: str, *, analysis: str, stream: int, min_per_class: int,
             sided: str = "upper", B: int = B_PERM, covariates: list[str] | None = None,
             stratum: str = "gene") -> dict:
    """Stratified contrast of ``value`` between x = 1 and x = 0 units; strata = ``stratum`` column (protein unless
    stated). ``d`` is already filtered."""
    d = d[d[value].notna()].copy()
    d["gene"] = d[stratum]
    if covariates:
        d = d.dropna(subset=covariates)
    strata = SS.informative_strata(d["gene"], d[x_col], MIN_PER_STRATUM) if len(d) else []
    d = d[d["gene"].isin(strata)]
    n1, n0 = int(d[x_col].sum()), int((1 - d[x_col]).sum())
    per = {g: f"{int(s[x_col].sum())}/{int((1 - s[x_col]).sum())}" for g, s in d.groupby("gene")}
    row = {"analysis": analysis, "response": value, "n_class1": n1, "n_class0": n0, "n_total": n1 + n0,
           "strata": ";".join(strata), "n_class1_class0_by_stratum": ";".join(f"{g}:{v}" for g, v in per.items()),
           "min_per_class": min_per_class, "sidedness": "one-sided (class 1 higher)" if sided == "upper" else "two-sided",
           "covariates": ";".join(covariates or []), "beta": np.nan, "ci95_lo": np.nan, "ci95_hi": np.nan,
           "se_hc3": np.nan, "p_permutation": np.nan, "p_t_two_sided": np.nan, "van_elteren_z": np.nan,
           "van_elteren_p_one_sided": np.nan, "mean_class1": np.nan, "mean_class0": np.nan, "n_permutations": B}
    if not strata or n1 < min_per_class or n0 < min_per_class:
        row["status"] = (f"not assessable (class 1 n = {n1}, class 0 n = {n0} in informative strata; "
                         f"minimum {min_per_class} per class)")
        return row
    y, x, s = d[value].to_numpy(float), d[x_col].to_numpy(int), d["gene"].to_numpy()
    try:
        fit = SS.fe_ols_cov(y, x, s, d[covariates].to_numpy(float)) if covariates else SS.fe_ols(y, x, s)
    except (ValueError, np.linalg.LinAlgError) as exc:
        row["status"] = f"not assessable (model not estimable: {exc})"
        return row
    row.update(beta=fit["beta"], ci95_lo=fit["ci_lo"], ci95_hi=fit["ci_hi"], se_hc3=fit["se_hc3"],
               p_t_two_sided=fit["p_two_sided_t"], mean_class1=float(y[x == 1].mean()),
               mean_class0=float(y[x == 0].mean()), status="assessed")
    if not covariates:
        null = SS.strat_perm(y, x, s, B, _rng(stream))
        obs = SS.fe_beta(y, x, s)
        row["p_permutation"] = SS.perm_p_upper(obs, null) if sided == "upper" else SS.perm_p_two_sided(obs, null)
        ve = SS.van_elteren(y, x, s)
        row["van_elteren_z"], row["van_elteren_p_one_sided"] = ve["z"], ve["p_one_sided"]
    return row


def mech_frame(units: pd.DataFrame, plddt_min: float | None, genes=None) -> pd.DataFrame:
    d = units[units["unit_mechanism_label"].isin([LOSS, GAIN])].copy()
    if plddt_min is not None:
        d = d[d["plddt"] >= plddt_min]
    if genes is not None:
        d = d[d["gene"].isin(genes)]
    d["x"] = (d["unit_mechanism_label"] == LOSS).astype(int)
    return d


def contrasts_table(units: pd.DataFrame) -> pd.DataFrame:
    rows = []
    base = mech_frame(units, PLDDT_MIN)
    rows.append(contrast(base, "ddg_thermompnn", "x", analysis="PRIMARY", stream=0, min_per_class=MIN_PER_CLASS))
    rows.append(contrast(mech_frame(units, PLDDT_MIN, [g for g in HUBS if g != "RYR1"]), "ddg_thermompnn", "x",
                         analysis="S1 labels from M7 and M12 only (RYR1 excluded)", stream=1,
                         min_per_class=MIN_PER_CLASS_SMALL))
    rows.append(contrast(mech_frame(units, PLDDT_MIN, [g for g in HUBS if g != "PIEZO2"]), "ddg_thermompnn", "x",
                         analysis="S2 without PIEZO2", stream=2, min_per_class=MIN_PER_CLASS))
    rows.append(contrast(mech_frame(units, None), "ddg_thermompnn", "x", analysis="S3a no pLDDT filter", stream=3,
                         min_per_class=MIN_PER_CLASS))
    rows.append(contrast(mech_frame(units, PLDDT_HIGH), "ddg_thermompnn", "x", analysis="S3b pLDDT >= 90", stream=4,
                         min_per_class=MIN_PER_CLASS))
    rows.append(contrast(base, "ddg_evoef2", "x", analysis="S4 EvoEF2 as predictor", stream=5,
                         min_per_class=MIN_PER_CLASS))
    rows.append(contrast(base, "ddg_thermompnn", "x", analysis="S6a adjusted for RSA, pLDDT, AlphaMissense",
                         stream=6, min_per_class=MIN_PER_CLASS, sided="two",
                         covariates=["rsa", "plddt", "am_pathogenicity"]))
    rows.append(contrast(base, "rsa", "x", analysis="S6b response = relative solvent accessibility", stream=7,
                         min_per_class=MIN_PER_CLASS, sided="two"))
    rows.append(contrast(base, "am_pathogenicity", "x", analysis="S6c response = AlphaMissense score", stream=8,
                         min_per_class=MIN_PER_CLASS, sided="two"))
    t = pd.DataFrame(rows)
    t.insert(1, "class1", LOSS)
    t.insert(2, "class0", GAIN)
    return t


def posthoc_contrasts(units: pd.DataFrame) -> pd.DataFrame:
    """POST HOC, exploratory (added after the primary result had been seen; CHANGELOG_m21.md 2.2)."""
    base = mech_frame(units, PLDDT_MIN)
    rows = [contrast(base, "ddg_thermompnn", "x", stream=60, min_per_class=MIN_PER_CLASS, stratum="model_file",
                     analysis="E1 post hoc: AlphaFold fragment model as stratum instead of protein"),
            contrast(base[base["gene"] == "RYR1"], "ddg_thermompnn", "x", stream=61, min_per_class=MIN_PER_CLASS,
                     analysis="E2 post hoc: RYR1 alone, adjusted for RSA, pLDDT, AlphaMissense", sided="two",
                     covariates=["rsa", "plddt", "am_pathogenicity"]),
            contrast(base[base["gene"] == "RYR1"], "rsa", "x", stream=62, min_per_class=MIN_PER_CLASS, sided="two",
                     analysis="E3 post hoc: RYR1 alone, response = relative solvent accessibility")]
    t = pd.DataFrame(rows)
    t.insert(1, "class1", LOSS)
    t.insert(2, "class0", GAIN)
    t.insert(3, "label", "post hoc exploratory, uncorrected")
    return t


def entity_class_contrasts(alleles: pd.DataFrame) -> pd.DataFrame:
    """S7: M12 entity classes used directly (two-sided permutation test of the difference in mean ddG)."""
    rows, k = [], 20
    for gene, (c1, c0) in CLASS_PAIRS.items():
        for scope, clinvar_only, col in (("ClinVar alleles", True, "entity_class_clinvar"),
                                         ("ClinVar and UniProt-only alleles", False, "entity_class")):
            u = unit_table(alleles[alleles["gene"] == gene], clinvar_only=clinvar_only, class_col=col)
            d = u[u["unit_class"].isin([c1, c0]) & (u["plddt"] >= PLDDT_MIN)].copy()
            d["x"] = (d["unit_class"] == c1).astype(int)
            for value in ("ddg_thermompnn", "ddg_evoef2"):
                r = contrast(d, value, "x", analysis=f"S7 {gene} M12 entity classes, {scope}", stream=k,
                             min_per_class=MIN_PER_CLASS_SMALL, sided="two")
                r["class1"], r["class0"] = c1, c0
                rows.append(r)
                k += 1
    t = pd.DataFrame(rows)
    return t[["analysis", "class1", "class0"] + [c for c in t.columns if c not in ("analysis", "class1", "class0")]]


def per_protein(units: pd.DataFrame) -> pd.DataFrame:
    """S5: per-protein difference (loss-type minus gain / dominant-negative) on the primary set."""
    d = mech_frame(units, PLDDT_MIN)
    rows = []
    for gene in HUBS:
        g = d[d["gene"] == gene]
        for value in ("ddg_thermompnn", "ddg_evoef2"):
            gg = g[g[value].notna()]
            a, b = gg[gg["x"] == 1][value].to_numpy(), gg[gg["x"] == 0][value].to_numpy()
            row = {"gene": gene, "predictor": value, "n_loss_type": len(a), "n_gain_or_dn": len(b),
                   "mean_loss_type": float(a.mean()) if len(a) else np.nan,
                   "mean_gain_or_dn": float(b.mean()) if len(b) else np.nan,
                   "median_loss_type": float(np.median(a)) if len(a) else np.nan,
                   "median_gain_or_dn": float(np.median(b)) if len(b) else np.nan,
                   "mean_difference": float(a.mean() - b.mean()) if len(a) and len(b) else np.nan,
                   "mann_whitney_p_one_sided": np.nan,
                   "status": "assessed" if len(a) >= MIN_PER_STRATUM and len(b) >= MIN_PER_STRATUM
                   else "not assessable (fewer than 2 units in a class)"}
            if row["status"] == "assessed":
                row["mann_whitney_p_one_sided"] = float(st.mannwhitneyu(a, b, alternative="greater").pvalue)
            rows.append(row)
    return pd.DataFrame(rows)


def label_counts(alleles: pd.DataFrame, units: pd.DataFrame) -> pd.DataFrame:
    rows = []
    a = alleles[alleles["in_clinvar_plp_m3"]]
    for gene in HUBS:
        for lab in (LOSS, GAIN, UNLAB, CONFLICT):
            u = units[(units["gene"] == gene) & (units["unit_mechanism_label"] == lab)]
            rows.append({"gene": gene, "mechanism_label": lab,
                         "n_alleles": int(((a["gene"] == gene) & (a["mechanism_label"] == lab)).sum()),
                         "n_units": int(len(u)), "n_units_plddt_ge_70": int((u["plddt"] >= PLDDT_MIN).sum()),
                         "n_units_plddt_ge_90": int((u["plddt"] >= PLDDT_HIGH).sum())})
    return pd.DataFrame(rows)


def descriptive(units: pd.DataFrame) -> pd.DataFrame:
    """S8: distribution of predicted ddG per gene and label / location (no test)."""
    rows = []

    def add(group_by, group, d):
        for value in ("ddg_thermompnn", "ddg_evoef2"):
            v = d[value].dropna().to_numpy()
            rows.append({"grouping": group_by, "group": group, "predictor": value, "n_units": int(len(v)),
                         "median": float(np.median(v)) if len(v) else np.nan,
                         "q1": float(np.percentile(v, 25)) if len(v) else np.nan,
                         "q3": float(np.percentile(v, 75)) if len(v) else np.nan,
                         "mean": float(v.mean()) if len(v) else np.nan,
                         "share_ddg_ge_1_kcal_per_mol": float((v >= DESTAB_CUT).mean())
                         if len(v) and value == "ddg_thermompnn" else np.nan})
    for gene in HUBS:
        g = units[units["gene"] == gene]
        add("gene", gene, g)
        add("gene, pLDDT >= 70", gene, g[g["plddt"] >= PLDDT_MIN])
        for lab in (LOSS, GAIN, UNLAB):
            add("gene and mechanism label, pLDDT >= 70", f"{gene} | {lab}",
                g[(g["unit_mechanism_label"] == lab) & (g["plddt"] >= PLDDT_MIN)])
        for loc in ("core", "surface", "interface"):
            add("gene and location class (M11)", f"{gene} | {loc}", g[g["location_class"] == loc])
    f = units[units["gene"] == "FBN2"]
    add("FBN2 cysteine removed or created", "yes", f[f["cysteine_change"]])
    add("FBN2 cysteine removed or created", "no", f[~f["cysteine_change"]])
    return pd.DataFrame(rows)


def predictor_agreement(units: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for name, d in [("all hubs", units)] + [(g, units[units["gene"] == g]) for g in HUBS]:
        d = d.dropna(subset=["ddg_thermompnn", "ddg_evoef2"])
        rho = float(st.spearmanr(d["ddg_thermompnn"], d["ddg_evoef2"]).statistic) if len(d) > 3 else np.nan
        lo, hi = SS.fisher_ci(rho, len(d))
        rows.append({"set": name, "n_units": int(len(d)), "spearman_rho_thermompnn_evoef2": rho,
                     "ci95_fisher_lo": lo, "ci95_fisher_hi": hi})
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------- benchmark
def benchmark() -> tuple[pd.DataFrame, pd.DataFrame]:
    s = MP.s669_table()
    key = ["pdb_id", "chain", "mutation"]
    rows = []
    for k, (name, path, kcal) in enumerate((("ThermoMPNN", MP.S669_TM, True), ("EvoEF2", MP.S669_EV, False))):
        p = pd.read_csv(path, dtype={"pdb_id": str, "chain": str})
        s = s.merge(p.rename(columns={"ddg": f"ddg_{name.lower()}", "status": f"status_{name.lower()}"}), on=key,
                    how="left", validate="one_to_one")
        ok = s[f"ddg_{name.lower()}"].notna()
        m = SS.benchmark_metrics(s.loc[ok, f"ddg_{name.lower()}"], s.loc[ok, "ddg_measured"], s.loc[ok, "pdb_id"],
                                 _rng(40 + k), kcal=kcal)
        rows.append({"predictor": name, "benchmark": "S669 (Pancotti et al. 2022), ThermoMPNN repository copy",
                     "n_substitutions_in_benchmark": int(len(s)), "n_mapped_and_predicted": int(ok.sum()), **m,
                     "valid_for_primary": bool(m["pearson_ci_fisher_lo"] > 0),
                     "unit": "kcal/mol" if kcal else "EvoEF2 energy units"})
    return pd.DataFrame(rows), s


# ----------------------------------------------------------------------------- interface structures
def interface_structures() -> pd.DataFrame:
    rows = []
    for gene in HUBS:
        acc = INTERFACE_ACC[gene]
        ids = interface_pdb_ids(acc)
        if not ids:
            rows.append({"gene": gene, "uniprot_acc": acc, "pdb_id": "", "title": "", "method": "", "release_date": "",
                         "pubmed_id": "", "doi": "",
                         "status": "not assessed (PDBe-KB lists no experimental complex for this accession)"})
        for i in ids:
            s = json.loads((EXTERNAL / f"pdbe/m21_entry_summary_{i}.json").read_text())[i][0]
            pubs = json.loads((EXTERNAL / f"pdbe/m21_entry_publications_{i}.json").read_text()).get(i) or [{}]
            rows.append({"gene": gene, "uniprot_acc": acc, "pdb_id": i, "title": s["title"],
                         "method": "; ".join(s["experimental_method"]), "release_date": str(s["release_date"]),
                         "pubmed_id": str(pubs[0].get("pubmed_id") or ""), "doi": str(pubs[0].get("doi") or ""),
                         "status": "assessed (PDBe-KB interface residues, M11)"})
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------- blebbistatin pocket (S10)
def pocket_analysis() -> dict:
    cif = PK.cif_tables((EXTERNAL / f"rcsb/{POCKET_PDB}.cif").read_text())
    atoms = PK.atom_table(cif)
    pk = PK.pocket_residues(atoms, POCKET_LIGAND, POCKET_CHAIN)
    sseq = PK.entity_sequence(cif, POCKET_ENTITY)
    pk["structure_residue"] = [sseq[i - 1] for i in pk["label_seq"]]
    assert all(SP.THREE2ONE[c] == r for c, r in zip(pk["comp"], pk["structure_residue"]))
    targets = {g: PK.read_fasta((EXTERNAL / f"uniprot/m21_{a}.fasta").read_text())[1] for g, a in MYOSIN_ACC.items()}
    dicty = PK.read_fasta((EXTERNAL / f"uniprot/m21_{DICTY_ACC}.fasta").read_text())[1]
    dmap = PK.local_map(sseq, dicty)[0]
    pk["p08799_position"] = [int(dmap[i - 1]) for i in pk["label_seq"]]
    pk["p08799_residue"] = [dicty[p - 1] if p else "" for p in pk["p08799_position"]]
    cons = PK.conservation(pk, sseq, targets, "MYH3")
    cons["target_class"] = np.where(cons["target"].isin(SARCOMERIC), "sarcomeric", "smooth or non-muscle")
    wide = cons.pivot(index=["pocket_label_seq", "pocket_auth_seq", "structure_residue"], columns="target",
                      values="target_residue")[list(MYOSIN_ACC)].reset_index()
    pos = cons[cons["target"] == "MYH3"].set_index("pocket_label_seq")["target_position"]
    wide.insert(3, "MYH3_position", wide["pocket_label_seq"].map(pos).astype("Int64"))
    others_s = [g for g in SARCOMERIC if g != "MYH3"]
    wide["n_sarcomeric_identical_to_MYH3"] = [(sum(r[g] == r["MYH3"] for g in others_s)) for _, r in wide.iterrows()]
    wide["n_nonsarcomeric_identical_to_MYH3"] = [(sum(r[g] == r["MYH3"] for g in NONSARCOMERIC))
                                                 for _, r in wide.iterrows()]
    wide["identical_in_all_14"] = [len({r[g] for g in MYOSIN_ACC}) == 1 for _, r in wide.iterrows()]
    rows = []
    for g in MYOSIN_ACC:
        c = cons[cons["target"] == g]
        diff = [f"{r.structure_residue}{r.pocket_auth_seq}:{my}>{r.target_residue or '-'}" for r, my in
                zip(c.itertuples(), cons[cons["target"] == "MYH3"]["target_residue"]) if r.target_residue != my]
        rows.append({"isoform": g, "uniprot_acc": MYOSIN_ACC[g], "class": "sarcomeric" if g in SARCOMERIC
                     else "smooth or non-muscle", "n_pocket_positions": int(len(c)),
                     "n_aligned": int(c["aligned"].sum()),
                     "n_identical_to_MYH3": int(c["identical_to_MYH3"].sum()),
                     "n_identical_to_structure_1YV3": int(c["identical_to_structure"].sum()),
                     "motor_domain_identity_to_MYH3": PK.motor_identity(sseq, targets[g], targets["MYH3"]),
                     "pocket_differences_from_MYH3": "; ".join(diff)})
    return {"pocket": pk.rename(columns={"comp": "residue_name"}), "long": cons, "wide": wide,
            "summary": pd.DataFrame(rows), "n_ligand_atoms": int(((atoms["comp"] == POCKET_LIGAND)
                                                                  & (atoms["asym"] == POCKET_CHAIN)).sum()),
            "structure_sequence_length": len(sseq)}


# ----------------------------------------------------------------------------- primary record
def primary_record(row: dict, bench: pd.DataFrame, units: pd.DataFrame, counts: pd.DataFrame) -> dict:
    tm = bench[bench["predictor"] == "ThermoMPNN"].iloc[0]
    assessable = row["status"] == "assessed" and bool(tm["valid_for_primary"])
    p = float(row["p_permutation"]) if assessable else None
    outcome = "not assessable" if not assessable else ("supported" if p < 0.05 and row["beta"] > 0 else "not supported")
    reason = "" if assessable else (row["status"] if row["status"] != "assessed"
                                    else "predictor validity condition not met on the S669 benchmark")
    by = dict(x.split(":") for x in row["n_class1_class0_by_stratum"].split(";") if x)
    return {
        "step": STEP,
        "question": "Does predicted destabilisation of the fold differ between loss-type alleles and "
                    "gain-of-function or dominant-negative alleles of the hub proteins?",
        "primary_test": "Within hub proteins that carry both classes, loss-type residue substitutions (alleles "
                        "submitted only under recessive disease entities of a gene with loss-of-function evidence) "
                        "have a higher ThermoMPNN-predicted ddG (more destabilising) than gain-of-function or "
                        "dominant-negative substitutions (alleles submitted only under dominant entities); fixed-"
                        "effects OLS with protein as stratum, stratified permutation test, one-sided "
                        "(loss-type more destabilising), residues with pLDDT >= 70.",
        "design_logged_utc": DESIGN_LOGGED_UTC,
        "direction_pre_stated": "loss-type more destabilising (beta > 0)",
        "n_total": int(row["n_total"]),
        "n_by_group": {"loss_type": int(row["n_class1"]), "gain_or_dn": int(row["n_class0"]),
                       "by_protein_loss_type/gain_or_dn": by},
        "unit": "unique residue substitution",
        "strata": row["strata"].split(";") if row["strata"] else [],
        "effect_name": "within-protein difference in mean predicted ddG, loss-type minus gain or dominant-negative "
                       "(kcal/mol, ThermoMPNN; positive = loss-type more destabilising)",
        "effect": float(row["beta"]) if assessable else None,
        "ci95": [float(row["ci95_lo"]), float(row["ci95_hi"])] if assessable else [None, None],
        "ci95_method": "HC3 heteroscedasticity-consistent standard error, t quantile",
        "p_value": p,
        "p_value_method": f"stratified permutation, {B_PERM} permutations, one-sided upper tail, raw (uncorrected)",
        "outcome": outcome,
        "reason_if_not_assessable": reason,
        "covariate_adjusted": False,
        "covariate_note": "M0 gene-level covariates do not apply: contrast between alleles within proteins",
        "predictor": {"name": "ThermoMPNN", "commit": SP.TM_COMMIT,
                      "s669_pearson_r": float(tm["pearson_r"]),
                      "s669_pearson_ci95": [float(tm["pearson_ci_fisher_lo"]), float(tm["pearson_ci_fisher_hi"])],
                      "s669_n": int(tm["n_mapped_and_predicted"]), "validity_condition_met": bool(tm["valid_for_primary"])},
        "mean_ddg_loss_type": float(row["mean_class1"]) if assessable else None,
        "mean_ddg_gain_or_dn": float(row["mean_class0"]) if assessable else None,
        "caveats": [
            "The mechanism label is a proxy: inheritance of the disease entities chosen by ClinVar submitters (M12) "
            "combined with gene-level mechanism evidence (M7); it is not a functional measurement of any allele.",
            "The gain-of-function label of dominant RYR1 alleles rests on one abstract-level statement retrieved in "
            "M21 (PMID 42948550), not on M7 or M12; secondary analysis S1 excludes RYR1.",
            "Gene2Phenotype calls dominant PIEZO2 distal arthrogryposis loss of function (inferred) while the curated "
            "quote of M5 says gain of function; S2 excludes PIEZO2.",
            "AlphaFold monomer and fragment models: assembly interfaces, ligand and calcium binding and disulfide "
            "chemistry are not represented by a folding ddG.",
            "ThermoMPNN was trained on small single domains; its accuracy on S669 (small soluble proteins) does not "
            "transfer automatically to large multidomain and membrane proteins.",
            "Only pathogenic or likely pathogenic single amino-acid substitutions are compared; truncating alleles "
            "are not in the comparison.",
            "Raw p-value; the Benjamini-Hochberg correction over the Tier 3 family is applied by the lead.",
        ],
    }


# ----------------------------------------------------------------------------- run
def run() -> dict:
    OUT.mkdir(parents=True, exist_ok=True)
    inp = load_inputs()
    alleles = allele_table(inp)
    units = unit_table(alleles)
    bench, bench_rows = benchmark()
    con = contrasts_table(units)
    ent = entity_class_contrasts(alleles)
    post = posthoc_contrasts(units)
    pp = per_protein(units)
    counts = label_counts(alleles, units)
    desc = descriptive(units)
    agree = predictor_agreement(units)
    iface = interface_structures()
    pk = pocket_analysis()
    primary = primary_record(con.iloc[0].to_dict(), bench, units, counts)

    alleles.to_parquet(PROCESSED / "m21_variant_stability.parquet", index=False)
    _csv(alleles, OUT / "variant_stability.csv")
    _csv(units, OUT / "unit_table.csv")
    _csv(con, OUT / "mechanism_contrasts.csv")
    _csv(ent, OUT / "entity_class_contrasts.csv")
    _csv(post, OUT / "posthoc_contrasts.csv")
    _csv(pp, OUT / "per_protein_contrasts.csv")
    _csv(counts, OUT / "label_counts.csv")
    _csv(desc, OUT / "ddg_descriptive.csv")
    _csv(agree, OUT / "predictor_agreement.csv")
    _csv(bench, OUT / "benchmark_s669.csv")
    _csv(bench_rows, OUT / "benchmark_s669_predictions.csv")
    _csv(iface, OUT / "interface_structures.csv")
    _csv(pk["pocket"], OUT / "pocket_residues_1YV3.csv")
    _csv(pk["long"], OUT / "pocket_conservation_long.csv")
    _csv(pk["wide"], OUT / "pocket_conservation_by_isoform.csv")
    _csv(pk["summary"], OUT / "pocket_conservation_summary.csv")
    _dump(primary, OUT / "m21_primary_test.json")
    sources = {
        "step": STEP, "design_logged_utc": DESIGN_LOGGED_UTC,
        "thermompnn": {"repository": "github.com/Kuhlman-Lab/ThermoMPNN", "commit": SP.TM_COMMIT, "licence": "MIT",
                       "reference": "Dieckhaus et al. 2024, PNAS 121:e2314853121, doi 10.1073/pnas.2314853121",
                       "environment": "conda m21-stab (PyTorch, CPU)"},
        "evoef2": {"repository": "github.com/tommyhuangthu/EvoEF2", "commit": SP.EVOEF2_COMMIT,
                   "licence": "MIT (LICENSE file); README: free to academic users",
                   "reference": "Huang, Pearce and Zhang 2020, Bioinformatics 36:1135"},
        "benchmark": {"name": "S669", "reference": "Pancotti et al. 2022, Brief Bioinform 23:bbab555",
                      "file": "thermompnn/data_all/testing/s669_clean_dir.csv", "structures": "files.rcsb.org, 94 entries"},
        "pocket_structure": POCKET_CITATION, "ryr1_gain_source": RYR1_SOURCE,
        "predictor_tables_sha256": {p.name: _sha(p) for p in (MP.HUB_INPUT, MP.HUB_TM, MP.HUB_EV, MP.S669_TM,
                                                             MP.S669_EV, MP.SSM_MYH3)},
        "n_alleles": int(alleles["in_clinvar_plp_m3"].sum()), "n_units": int(len(units)),
        "n_uniprot_only_alleles": int((~alleles["in_clinvar_plp_m3"]).sum()),
        "pocket": {"pdb_id": POCKET_PDB, "ligand": POCKET_LIGAND, "chain": POCKET_CHAIN,
                   "cutoff_angstrom": PK.POCKET_CUTOFF, "n_ligand_heavy_atoms": pk["n_ligand_atoms"],
                   "n_pocket_residues": int(len(pk["pocket"])), "structure_sequence_length": pk["structure_sequence_length"]},
        "myosin_accessions": MYOSIN_ACC, "dictyostelium_accession": DICTY_ACC,
    }
    _dump(sources, OUT / "m21_sources.json")
    return {"primary": primary, "contrasts": con, "posthoc": post, "entity": ent, "per_protein": pp, "counts": counts,
            "descriptive": desc, "agreement": agree, "benchmark": bench, "interface": iface, "pocket": pk,
            "alleles": alleles, "units": units}


if __name__ == "__main__":
    print(json.dumps(run()["primary"], indent=2, default=_json_default))
