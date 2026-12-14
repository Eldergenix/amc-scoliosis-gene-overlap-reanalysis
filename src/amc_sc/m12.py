"""M12 runner: the M3 spatial test with submission-level allele classes.

``python scripts/run_milestone.py m12`` regenerates every file under results/m12/ and
data/processed/m12_allele_labels.parquet offline from the cache.  ``build_raw()`` is the only function that
uses the network (ClinVar VCV records through E-utilities; Europe PMC records and open-access full texts).
The design (class identifiers, primary test, secondary analyses) is CHANGELOG_m12.md section 1.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import pandas as pd

from . import EXTERNAL, PROCESSED, RESULTS, SEED
from . import clinvar as CV
from . import clinvar_scv as SC
from . import m3 as M3
from . import structure3d as S3
from . import uniprot_variants as UV

OUT = RESULTS / "m12"
LABELS_PATH = PROCESSED / "m12_allele_labels.parquet"
DESIGN_UTC = "2026-11-30T01:25:30Z"
ALPHA = 0.05
F_NAME, D_NAME = "vertebral_fusion", "distal_arthrogryposis"
R_NAME, DOM_NAME = "recessive_daipt", "dominant_da"
QUESTION = "Do alleles with different skeletal outcomes occupy different regions of the same protein?"
PRIMARY_STATEMENT = ("In MYH3, residue positions of pathogenic / likely pathogenic single amino-acid substitutions submitted "
                     "to ClinVar under vertebral-fusion entities (CPSFS1A, CPSFS1B, spondylocarpotarsal synostosis) and "
                     "positions of those submitted under distal-arthrogryposis entities (DA2A, DA2B3, DA2B1 / Sheldon-Hall, "
                     "DA1A) are farther apart in the AlphaFold model than their separation along the sequence explains "
                     "(M3 residual statistic T_sep_3d_resid; label permutation, 10,000 draws, one-sided upper tail; "
                     "at least 5 unique positions per class).")
INHERIT = {"HP:0000006": "AD", "HP:0000007": "AR"}
MYH3_ANALYSES = (
    ("primary", "pre-specified primary contrast"),
    ("S1a_cpsfs_only", "F restricted to CPSFS1A/1B (OMIM:272460 removed)"),
    ("S1b_both_as_fusion", "alleles submitted under both classes counted as vertebral_fusion"),
    ("S1c_da_group_added", "group condition 'Distal arthrogryposis' added to D"),
    ("S1d_plddt_ge_70", "positions with pLDDT >= 70 only"),
    ("S1e_any_scv", "all current submissions count, whatever their own classification"),
    ("S1f_clinvar_or_uniprot", "ClinVar labels united with UniProt literature-derived labels"),
    ("S1g_all_missense_not_benign", "exploratory: all MYH3 single amino-acid substitutions, submissions not benign / likely benign"),
    ("S1h_dominant_entities_only", "CPSFS1A (dominant) against D; CPSFS1B and OMIM:272460 removed"),
    ("S1i_posthoc_single_class_submissions", "POST HOC (defined after the results above were seen): submissions "
                                             "that list conditions of both classes are ignored"),
)
STAT_COLUMNS = ["status", "n_pos_class1", "n_pos_class0", "n_positions_both_classes_excluded", "pairs_total",
                "pairs_assessed_3d", "T_sep_3d_resid", "ci95_lo", "ci95_hi", "jackknife_se", "z_sep_3d_resid",
                "p_sep_3d_resid", "null_mean_sep_3d_resid", "null_sd_sep_3d_resid", "T_sep_3d", "p_sep_3d",
                "T_sep_seq", "p_sep_seq", "T_nn_3d", "p_nn_3d", "T_nn_seq", "p_nn_seq", "mean_between_3d",
                "mean_within_3d", "n_domain_classes", "T_domain_chi2", "p_domain_chi2"]


def _dump(obj, path: Path) -> None:
    path.write_text(json.dumps(obj, indent=2, sort_keys=True, default=M3._json_default) + "\n")


def _csv(df: pd.DataFrame, path: Path) -> None:
    df.to_csv(path, index=False, float_format="%.10g", lineterminator="\n")


def _join(values) -> str:
    return "|".join(sorted({str(v) for v in values if str(v)}))


# ============================================================================= raw data (network)
def myh3_all_missense_ids(raw: pd.DataFrame, entrez: int) -> list[int]:
    d = raw[(raw["Assembly"] == "GRCh38") & (raw["GeneID"] == str(entrez))]
    return sorted(set(d.loc[d["Name"].map(CV.parse_protein_change).notna(), "VariationID"].astype(int)))


def build_raw(force: bool = False) -> dict:
    """Download what run() needs and is not cached: ClinVar VCV records, Europe PMC records / full texts."""
    harm = pd.read_parquet(PROCESSED / "harmonized_gene_sets.parquet")
    gene_ids = CV.hub_gene_ids(harm)
    raw, _ = CV.load_extract(set(gene_ids.values()), source="variant_summary")
    coords = pd.read_parquet(RESULTS / "m3" / "variant_coordinates.parquet")
    out = {}
    if force or not (EXTERNAL / SC.VCV_NAME).exists():
        ids = sorted(set(coords["clinvar_variation_id"]) | set(myh3_all_missense_ids(raw, gene_ids["MYH3"])))
        out["vcv"] = SC.build_vcv_cache(ids, description=(
            "448 pathogenic / likely pathogenic single amino-acid substitutions of M3 (five hubs) + all MYH3 single "
            "amino-acid substitutions on GRCh38 of the variant_summary extract"))
    if force or not (EXTERNAL / UV.EPMC_INDEX).exists():
        ctx = load_context()
        uni = uniprot_alleles(ctx)
        m = uni[(uni["gene"] == "MYH3") & uni["entity_class_uniprot"].isin([F_NAME, D_NAME, "both"])]
        al = allele_table(ctx, scv_table(ctx))
        c = al[(al["gene"] == "MYH3") & al["cls_primary"].isin([F_NAME, D_NAME, "both"])]
        pmids = sorted({p for s in list(m["pmids"]) + list(c["pmids"]) for p in s.split("|") if p}, key=int)
        out["europepmc"] = {k: v["fulltext_status"] for k, v in UV.build_fulltext_index(pmids).items()}
    return out


# ============================================================================= context
def load_context() -> dict:
    harm = pd.read_parquet(PROCESSED / "harmonized_gene_sets.parquet")
    hubs = M3.hub_table(harm, M3.load_hgnc_table())
    structs, smeta = M3.load_structures(hubs)
    gene_ids = CV.hub_gene_ids(harm)
    raw, raw_meta = CV.load_extract(set(gene_ids.values()), source="variant_summary")
    if not (EXTERNAL / SC.VCV_NAME).exists():
        raise FileNotFoundError(f"{SC.VCV_NAME} is not cached; run amc_sc.m12.build_raw() with network access")
    parsed = {i: SC.parse_vcv(x) for i, x in SC.load_vcv_cache().items()}
    parents = CV.parse_hp_obo(EXTERNAL / "hpo/hp.obo")
    hpoa = CV.load_hpoa(EXTERNAL / "hpo/phenotype.hpoa")
    inh = hpoa[hpoa["aspect"] == "I"].groupby("database_id")["hpo_id"].agg(lambda s: sorted(set(s))).to_dict()
    entries = {r.gene: S3.uniprot_entry(r.uniprot_acc) for r in hubs.itertuples()}
    return {"harm": harm, "hubs": hubs, "structs": structs, "struct_meta": smeta, "gene_ids": gene_ids, "raw": raw,
            "raw_meta": raw_meta, "parsed": parsed, "xmap": SC.medgen_xref_map(raw),
            "coords": pd.read_parquet(RESULTS / "m3" / "variant_coordinates.parquet"),
            "scol": CV.descendants(parents, SC.SCOLIOSIS_ROOTS), "contr": CV.descendants(parents, SC.CONTRACTURE_ROOTS),
            "fusion_terms": CV.descendants(parents, SC.FUSION_TERM_ROOTS),
            "hpo_names": SC.hpo_name_index(EXTERNAL / "hpo/hp.obo"), "inheritance": inh, "entries": entries,
            "hpoa_version": CV.hpoa_version(EXTERNAL / "hpo/phenotype.hpoa")}


def entity_inheritance(ids, inh: dict) -> str:
    """'AD', 'AR' or 'AD|AR' from the HPO aspect-I annotation of the OMIM identifiers in ``ids``."""
    out = set()
    for i in ids:
        for t in inh.get(i, []):
            out.add(INHERIT.get(t, t))
    return _join(out)


# ============================================================================= submission and allele tables
SCV_COLUMNS = ["clinvar_variation_id", "scv", "submitter", "record_status", "classification", "counts_pathogenic",
               "counts_not_benign", "condition_names", "condition_ids", "is_fusion", "is_fusion_cpsfs",
               "is_fusion_dominant", "is_da", "is_da_group", "is_piezo2_recessive", "is_piezo2_dominant",
               "name_only_match", "mode_of_inheritance", "n_homozygote", "n_single_heterozygote",
               "n_compound_heterozygote", "n_hemizygote", "variant_alleles", "origins", "hpo_terms",
               "has_scoliosis_term", "has_contracture_term", "has_vertebral_fusion_term", "pmids"]


def scv_table(ctx: dict) -> pd.DataFrame:
    """One row per ClinVar submission of every cached VCV record, with the class flags of CHANGELOG_m12 1.2."""
    rows = []
    for vid in sorted(ctx["parsed"]):
        for s in ctx["parsed"][vid]["scvs"]:
            conds = SC.scv_conditions(s, ctx["xmap"])

            def hit(ids, names=frozenset()):
                return any(SC.condition_in(c, ids, names) for c in conds)

            def name_only(ids, names):
                return any(not c["ids"] and SC.condition_in(c, ids, names) for c in conds)

            terms = SC.scv_hpo_terms(s, ctx["hpo_names"])
            zyg = {k: sum(o["zygosity"].get(k, 0) for o in s["observations"]) for k in SC.ZYGOSITY_ATTRS}
            rows.append({
                "clinvar_variation_id": vid, "scv": s["scv"], "submitter": s["submitter"],
                "record_status": s["record_status"], "classification": s["classification"],
                "counts_pathogenic": SC.scv_counts(s, "pathogenic"), "counts_not_benign": SC.scv_counts(s, "not_benign"),
                "condition_names": _join(n for c in conds for n in c["display"]),
                "condition_ids": _join(i for c in conds for i in c["ids"]),
                "is_fusion": hit(SC.FUSION_IDS, SC.FUSION_NAMES),
                "is_fusion_cpsfs": hit(SC.FUSION_IDS_CPSFS, SC.FUSION_NAMES - SC.FUSION_NAMES_SCT),
                "is_fusion_dominant": hit(SC.FUSION_IDS_DOMINANT, SC.FUSION_NAMES_DOMINANT),
                "is_da": hit(SC.DA_IDS, SC.DA_NAMES), "is_da_group": hit(SC.DA_GROUP_IDS, SC.DA_GROUP_NAMES),
                "is_piezo2_recessive": hit(SC.PIEZO2_RECESSIVE_IDS), "is_piezo2_dominant": hit(SC.PIEZO2_DOMINANT_IDS),
                "name_only_match": name_only(SC.FUSION_IDS, SC.FUSION_NAMES) or name_only(SC.DA_IDS, SC.DA_NAMES),
                "mode_of_inheritance": _join(s["mode_of_inheritance"]),
                "n_homozygote": zyg["Homozygote"], "n_single_heterozygote": zyg["SingleHeterozygote"],
                "n_compound_heterozygote": zyg["CompoundHeterozygote"], "n_hemizygote": zyg["Hemizygote"],
                "variant_alleles": zyg["VariantAlleles"], "origins": _join(o["origin"] for o in s["observations"]),
                "hpo_terms": _join(terms), "has_scoliosis_term": bool(terms & ctx["scol"]),
                "has_contracture_term": bool(terms & ctx["contr"]),
                "has_vertebral_fusion_term": bool(terms & ctx["fusion_terms"]), "pmids": _join(s["pmids"])})
    return pd.DataFrame(rows, columns=SCV_COLUMNS)


def class_from_scvs(scv: pd.DataFrame, ids, col_a: str, col_b: str, name_a: str, name_b: str,
                    rule: str = "counts_pathogenic") -> pd.Series:
    """Allele class per VariationID from the submissions that count under ``rule`` (None = all current)."""
    cur = scv[scv["record_status"].str.lower().isin(["current", ""])]
    use = cur if rule is None else cur[cur[rule]]
    g = use.groupby("clinvar_variation_id")[[col_a, col_b]].any().reindex(sorted(ids), fill_value=False)
    return pd.Series([SC.two_class_label([a], [b], name_a, name_b) for a, b in zip(g[col_a], g[col_b])],
                     index=g.index, name="class")


def allele_table(ctx: dict, scv: pd.DataFrame) -> pd.DataFrame:
    """The 448 M3 alleles with every submission-level class, phenotype-term class, inheritance and zygosity."""
    a = ctx["coords"].rename(columns={"label": "m3_label"}).copy()
    ids = a["clinvar_variation_id"].tolist()
    scv = scv.assign(is_da_or_group=scv["is_da"] | scv["is_da_group"])
    cls = {
        "cls_primary": class_from_scvs(scv, ids, "is_fusion", "is_da", F_NAME, D_NAME),
        "cls_cpsfs_only": class_from_scvs(scv, ids, "is_fusion_cpsfs", "is_da", F_NAME, D_NAME),
        "cls_da_group": class_from_scvs(scv, ids, "is_fusion", "is_da_or_group", F_NAME, D_NAME),
        "cls_any_scv": class_from_scvs(scv, ids, "is_fusion", "is_da", F_NAME, D_NAME, rule=None),
        "cls_dominant_only": class_from_scvs(scv, ids, "is_fusion_dominant", "is_da", F_NAME, D_NAME),
        "cls_piezo2": class_from_scvs(scv, ids, "is_piezo2_recessive", "is_piezo2_dominant", R_NAME, DOM_NAME),
        # post hoc (CHANGELOG_m12 section 2): submissions listing conditions of both classes carry no class information
        "cls_posthoc_single_class": class_from_scvs(scv[~(scv["is_fusion"] & scv["is_da"])], ids, "is_fusion", "is_da",
                                                    F_NAME, D_NAME),
    }
    for k, s in cls.items():
        a[k] = a["clinvar_variation_id"].map(s)
    myh3, piezo2 = a["gene"] == "MYH3", a["gene"] == "PIEZO2"
    for k in ("cls_primary", "cls_cpsfs_only", "cls_da_group", "cls_any_scv", "cls_dominant_only",
              "cls_posthoc_single_class"):
        a.loc[~myh3, k] = "not_defined"
    a.loc[~piezo2, "cls_piezo2"] = "not_defined"
    cnt = scv[scv["counts_pathogenic"] & (scv["record_status"].str.lower() == "current")]
    g = cnt.groupby("clinvar_variation_id")
    agg = pd.DataFrame({
        "n_scv_counting": g.size(),
        "source_condition_ids": g["condition_ids"].agg(lambda s: _join(i for x in s for i in x.split("|"))),
        "source_condition_names": g["condition_names"].agg(lambda s: _join(i for x in s for i in x.split("|"))),
        "submitter_mode_of_inheritance": g["mode_of_inheritance"].agg(lambda s: _join(i for x in s for i in x.split("|"))),
        "n_homozygote": g["n_homozygote"].sum(), "n_single_heterozygote": g["n_single_heterozygote"].sum(),
        "n_compound_heterozygote": g["n_compound_heterozygote"].sum(), "n_hemizygote": g["n_hemizygote"].sum(),
        "origins": g["origins"].agg(lambda s: _join(i for x in s for i in x.split("|"))),
        "hpo_terms": g["hpo_terms"].agg(lambda s: _join(i for x in s for i in x.split("|"))),
        "any_scoliosis_term": g["has_scoliosis_term"].any(), "any_contracture_term": g["has_contracture_term"].any(),
        "any_vertebral_fusion_term": g["has_vertebral_fusion_term"].any(),
        "name_only_match": g["name_only_match"].any(),
        "pmids": g["pmids"].agg(lambda s: _join(i for x in s for i in x.split("|")))})
    a = a.merge(agg, left_on="clinvar_variation_id", right_index=True, how="left")
    a["n_scv_counting"] = a["n_scv_counting"].fillna(0).astype(int)
    for c in ("n_homozygote", "n_single_heterozygote", "n_compound_heterozygote", "n_hemizygote"):
        a[c] = a[c].fillna(0).astype(int)
    for c in ("any_scoliosis_term", "any_contracture_term", "any_vertebral_fusion_term", "name_only_match"):
        a[c] = a[c].fillna(False).astype(bool)
    for c in ("source_condition_ids", "source_condition_names", "submitter_mode_of_inheritance", "origins",
              "hpo_terms", "pmids"):
        a[c] = a[c].fillna("")
    a["n_scv_total"] = a["clinvar_variation_id"].map(scv.groupby("clinvar_variation_id").size()).fillna(0).astype(int)
    a["phenotype_term_class"] = np.where(a["any_scoliosis_term"], "scoliosis_recorded",
                                         np.where(a["any_contracture_term"], "contracture_without_scoliosis", "no_terms"))
    a["entity_inheritance"] = [entity_inheritance([i for i in s.split("|") if i.startswith("OMIM:")], ctx["inheritance"])
                               for s in a["source_condition_ids"]]
    class_ids = SC.FUSION_IDS | SC.DA_IDS | SC.PIEZO2_RECESSIVE_IDS | SC.PIEZO2_DOMINANT_IDS
    a["class_condition_ids"] = [_join(i for i in s.split("|") if i in class_ids) for s in a["source_condition_ids"]]
    a["class_entity_inheritance"] = [entity_inheritance([i for i in s.split("|") if i.startswith("OMIM:")], ctx["inheritance"])
                                     for s in a["class_condition_ids"]]
    a["vcv_version"] = a["clinvar_variation_id"].map(lambda i: ctx["parsed"][i]["version"])
    a["vcv_aggregate_classification"] = a["clinvar_variation_id"].map(lambda i: ctx["parsed"][i]["aggregate_classification"])
    return a.sort_values(["gene", "position", "clinvar_variation_id"]).reset_index(drop=True)


# ============================================================================= UniProt literature-derived labels
def uniprot_alleles(ctx: dict) -> pd.DataFrame:
    """UniProt natural variants of the five hubs with the entity class their disease annotation implies."""
    parts = []
    for r in ctx["hubs"].itertuples():
        st = ctx["structs"][r.gene]
        u = UV.variants(ctx["entries"][r.gene], r.gene, st["sequence"])
        rep = S3.representative_rows(st["residues"]).loc[u["position"].to_numpy()]
        for c in ("model_id", "fragment", "x", "y", "z", "plddt"):
            u[c] = rep[c].to_numpy()
        u["domain"], u["domain_class"] = S3.annotate_domain(u["position"].to_numpy(), st["features"])
        u["hgnc_id"] = r.hgnc_id
        parts.append(u)
    u = pd.concat(parts, ignore_index=True)
    ids = [set(s.split("|")) - {""} for s in u["omim_ids"]]
    lab = []
    for g, s in zip(u["gene"], ids):
        if g == "MYH3":
            lab.append(SC.two_class_label([bool(s & SC.FUSION_IDS)], [bool(s & SC.DA_IDS)], F_NAME, D_NAME))
        elif g == "PIEZO2":
            lab.append(SC.two_class_label([bool(s & SC.PIEZO2_RECESSIVE_IDS)], [bool(s & SC.PIEZO2_DOMINANT_IDS)],
                                          R_NAME, DOM_NAME))
        else:
            lab.append("not_defined")
    u["entity_class_uniprot"] = lab
    u["entity_inheritance"] = [entity_inheritance(sorted(s), ctx["inheritance"]) for s in ids]
    u["protein_change"] = "p." + u["ref"] + u["position"].astype(str) + u["alt"]
    return u


def _fulltexts() -> tuple[dict, dict]:
    index = UV.load_fulltext_index()
    texts = {}
    for pmid, rec in index.items():
        if rec.get("fulltext_file"):
            texts[pmid] = UV.xml_text((EXTERNAL / rec["fulltext_file"]).read_text(encoding="utf-8", errors="replace"))
    return index, texts


def verify_rows(df: pd.DataFrame, pmid_col: str, target: pd.Series) -> pd.DataFrame:
    """Full-text check per row (ref, position, alt): is the substitution printed in a retrieved cited full text?

    ``verified_in_fulltext``: 'not checked' (row outside ``target``), 'no full text retrievable', 'yes' or 'no'.
    """
    index, texts = _fulltexts()
    n_cited, n_ft, ver, where = [], [], [], []
    for (_, r), tg in zip(df.iterrows(), target):
        pm = [p for p in str(r[pmid_col]).split("|") if p]
        have = [p for p in pm if p in texts] if tg else []
        hits = [p for p in have if UV.change_in_text(r["ref"], int(r["position"]), r["alt"], texts[p])]
        n_cited.append(len(pm))
        n_ft.append(len(have) if tg else -1)
        ver.append("not checked" if not tg else ("no full text retrievable" if not have else ("yes" if hits else "no")))
        where.append(_join(index[p]["pmcid"] for p in hits))
    return df.assign(n_pmids_cited=n_cited, n_fulltexts_retrieved=n_ft, verified_in_fulltext=ver,
                     verified_in_pmcids=where)


def verify_in_fulltext(u: pd.DataFrame) -> pd.DataFrame:
    """Verification columns for the UniProt MYH3 alleles of either class (index built by build_raw())."""
    return verify_rows(u, "pmids", (u["gene"] == "MYH3") & u["entity_class_uniprot"].isin([F_NAME, D_NAME, "both"]))


def union_label(a: str, b: str) -> str:
    """Combine two labels of the same two-class scheme; conflicting classes -> 'both'."""
    s = {x for x in (a, b) if x not in ("unlabelled", "not_defined", None, "") and x == x}
    if not s:
        return "unlabelled"
    if "both" in s or len(s) > 1:
        return "both"
    return next(iter(s))


def myh3_union_table(alleles: pd.DataFrame, uni: pd.DataFrame) -> pd.DataFrame:
    """MYH3 alleles of ClinVar (M3 set) and UniProt on one key (position, ref, alt) with the united class."""
    key = ["position", "ref", "alt"]
    c = alleles[alleles["gene"] == "MYH3"][key + ["protein_change", "clinvar_variation_id", "cls_primary", "plddt",
                                                  "domain_class", "x", "y", "z", "class_entity_inheritance", "pmids"]]
    u = uni[uni["gene"] == "MYH3"][key + ["protein_change", "feature_id", "entity_class_uniprot", "plddt",
                                          "domain_class", "x", "y", "z", "omim_ids", "pmids", "entity_inheritance"]]
    cg = c.groupby(key).agg(protein_change=("protein_change", "first"),
                            clinvar_variation_ids=("clinvar_variation_id", lambda s: _join(s)),
                            entity_class_clinvar=("cls_primary", lambda s: union_many(s)),
                            plddt=("plddt", "first"), domain_class=("domain_class", "first"), x=("x", "first"),
                            y=("y", "first"), z=("z", "first"),
                            clinvar_class_entity_inheritance=("class_entity_inheritance", lambda s: _join(
                                i for x in s for i in x.split("|"))),
                            clinvar_pmids=("pmids", lambda s: _join(i for x in s for i in x.split("|")))).reset_index()
    m = cg.merge(u.rename(columns={"pmids": "uniprot_pmids"}), on=key, how="outer", suffixes=("", "_u"))
    for col in ("protein_change", "plddt", "domain_class", "x", "y", "z"):
        m[col] = m[col].where(m[col].notna(), m[col + "_u"])
        m = m.drop(columns=col + "_u")
    m["in_clinvar_plp"] = m["clinvar_variation_ids"].notna()
    m["in_uniprot"] = m["feature_id"].notna()
    for col in ("clinvar_variation_ids", "feature_id", "omim_ids", "uniprot_pmids", "clinvar_pmids",
                "entity_inheritance", "clinvar_class_entity_inheritance"):
        m[col] = m[col].fillna("")
    m["entity_class_clinvar"] = m["entity_class_clinvar"].fillna("unlabelled")
    m["entity_class_uniprot"] = m["entity_class_uniprot"].fillna("unlabelled")
    m["entity_class_union"] = [union_label(a, b) for a, b in zip(m["entity_class_clinvar"], m["entity_class_uniprot"])]
    m["position"] = m["position"].astype(int)
    m["pmids_all"] = [_join(a.split("|") + b.split("|")) for a, b in zip(m["clinvar_pmids"], m["uniprot_pmids"])]
    m = m.sort_values(key).reset_index(drop=True)
    return verify_rows(m, "pmids_all", m["entity_class_union"].isin([F_NAME, D_NAME, "both"]))


def union_many(labels) -> str:
    out = "unlabelled"
    for x in labels:
        out = union_label(out, x)
    return out


# ============================================================================= S1g: all MYH3 missense
def myh3_all_missense(ctx: dict, scv: pd.DataFrame) -> pd.DataFrame:
    """Every MYH3 single amino-acid substitution of the extract (any classification), mapped as in M3."""
    hub = ctx["hubs"].set_index("gene").loc["MYH3"]
    st = ctx["structs"]["MYH3"]
    d = ctx["raw"][(ctx["raw"]["Assembly"] == "GRCh38") & (ctx["raw"]["GeneID"] == str(ctx["gene_ids"]["MYH3"]))].copy()
    pc = d["Name"].map(CV.parse_protein_change)
    d = d[pc.notna()].copy()
    d["ref"], d["clinvar_position"], d["alt"] = zip(*pc[pc.notna()])
    d["clinvar_variation_id"] = d["VariationID"].astype(int)
    d = d.sort_values(["clinvar_position", "clinvar_variation_id"]).drop_duplicates("clinvar_variation_id")
    keep, upos = map_positions(d["Name"], d["ref"], d["clinvar_position"], hub.mane_refseq,
                               S3.mane_protein(hub.mane_enst)["seq"], st["sequence"])
    d = d[keep].assign(position=upos[keep])
    rep = S3.representative_rows(st["residues"]).loc[d["position"].to_numpy()]
    d["plddt"] = rep["plddt"].to_numpy()
    _, d["domain_class"] = S3.annotate_domain(d["position"].to_numpy(), st["features"])
    d["protein_change"] = "p." + d["ref"] + d["clinvar_position"].astype(str) + d["alt"]
    d["cls_not_benign"] = d["clinvar_variation_id"].map(class_from_scvs(
        scv, d["clinvar_variation_id"].tolist(), "is_fusion", "is_da", F_NAME, D_NAME, rule="counts_not_benign"))
    d = d.rename(columns={"ClinicalSignificance": "clinical_significance", "Name": "clinvar_name"})
    cols = ["clinvar_variation_id", "clinvar_name", "protein_change", "position", "ref", "alt", "clinical_significance",
            "cls_not_benign", "plddt", "domain_class"]
    return d[cols].sort_values(["position", "clinvar_variation_id"]).reset_index(drop=True)


def map_positions(names, refs, cpos, mane_refseq: str, mane_seq: str, model_seq: str):
    """The M3 residue-mapping rule: on the MANE RefSeq transcript, reference residue present in the MANE protein,
    identically aligned residue in the model sequence.  Returns (keep mask, model positions)."""
    amap = S3.align_positions(mane_seq, model_seq)
    cpos = np.asarray(cpos, dtype=int)
    on_mane = pd.Series(names).str.split("(").str[0].str.split(".").str[0].to_numpy() == mane_refseq
    mane_aa = np.array([mane_seq[p - 1] if 1 <= p <= len(mane_seq) else "-" for p in cpos])
    upos = np.array([amap[p - 1] if 1 <= p <= len(mane_seq) else 0 for p in cpos])
    keep = on_mane & (mane_aa == np.asarray(refs)) & (upos > 0)
    return keep, upos


# ============================================================================= contrasts
def position_table(alleles: pd.DataFrame, col: str, class1: str, class0: str) -> tuple[pd.DataFrame, int]:
    """Unique positions of the two classes; positions carrying alleles of both classes are dropped (and counted)."""
    d = alleles[alleles[col].isin([class1, class0])]
    if not len(d):
        return pd.DataFrame(columns=["position", "class", "y", "plddt", "domain_class", "alleles"]), 0
    g = d.sort_values(["position", "protein_change"]).groupby("position").agg(
        n_classes=(col, "nunique"), cls=(col, "first"), plddt=("plddt", "first"),
        domain_class=("domain_class", "first"), alleles=("protein_change", lambda s: _join(s))).reset_index()
    both = g["n_classes"] > 1
    g = g[~both].rename(columns={"cls": "class"})
    g["y"] = (g["class"] == class1).astype(int)
    return g[["position", "class", "y", "plddt", "domain_class", "alleles"]].reset_index(drop=True), int(both.sum())


def resid_statistic(pos: np.ndarray, y: np.ndarray, D: np.ndarray) -> float:
    """T_sep_3d_resid of M3 for one labelling (no permutation)."""
    S = np.abs(pos[:, None] - pos[None, :]).astype(float)
    return float(S3.sep_statistic(S3.residualise(D, S), np.asarray(y)[None, :])[0])


def jackknife(pos: np.ndarray, y: np.ndarray, D: np.ndarray) -> tuple[float, int]:
    """Delete-one-position jackknife standard error of T_sep_3d_resid (regression refitted each time)."""
    n = len(pos)
    vals = []
    for i in range(n):
        k = np.arange(n) != i
        vals.append(resid_statistic(pos[k], y[k], D[np.ix_(k, k)]))
    v = np.array(vals)
    v = v[np.isfinite(v)]
    if len(v) < 2:
        return float("nan"), int(len(v))
    return float(math.sqrt((len(v) - 1) / len(v) * ((v - v.mean()) ** 2).sum())), int(len(v))


def run_contrast(pt: pd.DataFrame, n_both: int, residues: pd.DataFrame, seed: int, B: int = S3.B_PERM) -> dict:
    """The M3 statistics for one two-class position table, plus the jackknife interval of the residual statistic."""
    pt = pt.sort_values("position")
    pos, y = pt["position"].to_numpy(dtype=int), pt["y"].to_numpy(dtype=int)
    row = {"n_pos_class1": int(y.sum()), "n_pos_class0": int((1 - y).sum()), "n_positions_both_classes_excluded": n_both}
    if min(row["n_pos_class1"], row["n_pos_class0"]) < S3.MIN_POSITIONS:
        row["status"] = "not assessable"
        return row
    D, _ = S3.pairwise_distances(pos, residues)
    res = S3.spatial_test(pos, y, D, categories=pt["domain_class"].to_numpy(), B=B, seed=seed)
    res.pop("n_scoliosis_positive"), res.pop("n_contracture_only")
    row.update(res)
    se, _ = jackknife(pos, y, D)
    t = row["T_sep_3d_resid"]
    row["jackknife_se"] = se
    row["ci95_lo"], row["ci95_hi"] = t - 1.959964 * se, t + 1.959964 * se
    sd = row["null_sd_sep_3d_resid"]
    row["z_sep_3d_resid"] = (t - row["null_mean_sep_3d_resid"]) / sd if sd > 0 else float("nan")
    return row


def _frame(rows: list[dict], lead: list[str]) -> pd.DataFrame:
    df = pd.DataFrame(rows)
    for c in STAT_COLUMNS:
        if c not in df:
            df[c] = np.nan
    return df[lead + STAT_COLUMNS]


def myh3_contrasts(ctx: dict, alleles: pd.DataFrame, union: pd.DataFrame, allmis: pd.DataFrame):
    """Primary contrast and the sensitivity runs S1a-S1h; returns (table, primary position table)."""
    a = alleles[alleles["gene"] == "MYH3"]
    res = ctx["structs"]["MYH3"]["residues"]
    sets = {
        "primary": (a, "cls_primary"),
        "S1a_cpsfs_only": (a, "cls_cpsfs_only"),
        "S1b_both_as_fusion": (a.assign(cls_b=a["cls_primary"].replace({"both": F_NAME})), "cls_b"),
        "S1c_da_group_added": (a, "cls_da_group"),
        "S1d_plddt_ge_70": (a[a["plddt"] >= S3.PLDDT_MIN], "cls_primary"),
        "S1e_any_scv": (a, "cls_any_scv"),
        "S1f_clinvar_or_uniprot": (union, "entity_class_union"),
        "S1g_all_missense_not_benign": (allmis, "cls_not_benign"),
        "S1h_dominant_entities_only": (a, "cls_dominant_only"),
        "S1i_posthoc_single_class_submissions": (a, "cls_posthoc_single_class"),
    }
    rows, primary_pt = [], None
    for k, (name, desc) in enumerate(MYH3_ANALYSES):
        df, col = sets[name]
        pt, n_both = position_table(df, col, F_NAME, D_NAME)
        if name == "primary":
            primary_pt = pt
        vc = df[col].value_counts()
        row = {"analysis": name, "description": desc, "role": "primary" if name == "primary" else ("post hoc exploratory" if "posthoc" in name else "secondary"),
               "gene": "MYH3", "class1": F_NAME, "class0": D_NAME,
               "n_alleles_class1": int(vc.get(F_NAME, 0)), "n_alleles_class0": int(vc.get(D_NAME, 0)),
               "n_alleles_both": int(vc.get("both", 0)), "n_alleles_unlabelled": int(vc.get("unlabelled", 0))}
        row.update(run_contrast(pt, n_both, res, seed=SEED + k))
        rows.append(row)
    lead = ["analysis", "description", "role", "gene", "class1", "class0", "n_alleles_class1", "n_alleles_class0",
            "n_alleles_both", "n_alleles_unlabelled"]
    return _frame(rows, lead), primary_pt


def hub_contrasts(ctx: dict, alleles: pd.DataFrame) -> pd.DataFrame:
    """S4 (phenotype-term classes, strict and wide, five proteins) and S5 (PIEZO2 entity-level analogue)."""
    rows = []
    for gi, gene in enumerate(sorted(ctx["structs"])):
        a = alleles[alleles["gene"] == gene]
        res = ctx["structs"][gene]["residues"]
        wide = np.where(a["phenotype_term_class"] == "contracture_without_scoliosis", "contracture_without_scoliosis",
                        np.where(a["m3_label"] == "scoliosis_positive", "m3_scoliosis_positive", "other"))
        for j, (name, df, col, c1) in enumerate((
                ("S4_strict_scoliosis_term_vs_contracture_without_scoliosis", a, "phenotype_term_class", "scoliosis_recorded"),
                ("S4_wide_m3_scoliosis_positive_vs_contracture_without_scoliosis", a.assign(cls_w=wide), "cls_w",
                 "m3_scoliosis_positive"))):
            pt, n_both = position_table(df, col, c1, "contracture_without_scoliosis")
            vc = df[col].value_counts()
            row = {"analysis": name, "role": "secondary", "gene": gene, "class1": c1,
                   "class0": "contracture_without_scoliosis", "n_alleles_class1": int(vc.get(c1, 0)),
                   "n_alleles_class0": int(vc.get("contracture_without_scoliosis", 0))}
            row.update(run_contrast(pt, n_both, res, seed=SEED + 100 * (j + 1) + gi))
            rows.append(row)
    a = alleles[alleles["gene"] == "PIEZO2"]
    pt, n_both = position_table(a, "cls_piezo2", R_NAME, DOM_NAME)
    vc = a["cls_piezo2"].value_counts()
    row = {"analysis": "S5_piezo2_recessive_daipt_vs_dominant_da3_da5_mwks", "role": "secondary (exploratory)",
           "gene": "PIEZO2", "class1": R_NAME, "class0": DOM_NAME, "n_alleles_class1": int(vc.get(R_NAME, 0)),
           "n_alleles_class0": int(vc.get(DOM_NAME, 0))}
    row.update(run_contrast(pt, n_both, ctx["structs"]["PIEZO2"]["residues"], seed=SEED + 300))
    rows.append(row)
    return _frame(rows, ["analysis", "role", "gene", "class1", "class0", "n_alleles_class1", "n_alleles_class0"])


def class_counts(alleles: pd.DataFrame) -> pd.DataFrame:
    """Alleles and unique positions per class for every protein and every labelling scheme."""
    rows = []
    schemes = (("entity_class_myh3_primary", "cls_primary"), ("entity_class_piezo2", "cls_piezo2"),
               ("phenotype_term_class", "phenotype_term_class"), ("m3_label", "m3_label"))
    for gene in sorted(alleles["gene"].unique()):
        a = alleles[alleles["gene"] == gene]
        for scheme, col in schemes:
            for cls, g in sorted(a.groupby(col), key=lambda kv: kv[0]):
                if cls == "not_defined":
                    continue
                rows.append({"gene": gene, "scheme": scheme, "class": cls, "n_alleles": int(len(g)),
                             "n_unique_positions": int(g["position"].nunique())})
        g = a[a["any_vertebral_fusion_term"]]
        rows.append({"gene": gene, "scheme": "vertebral_fusion_term_recorded (HP:0002948 or descendant)",
                     "class": "yes", "n_alleles": int(len(g)), "n_unique_positions": int(g["position"].nunique())})
    return pd.DataFrame(rows)


def inheritance_tables(alleles: pd.DataFrame, union: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """S3: per-allele inheritance / zygosity table (all hubs) and the MYH3 class-by-inheritance table."""
    cols = ["gene", "protein_change", "position", "clinvar_variation_id", "cls_primary", "cls_piezo2",
            "class_condition_ids", "class_entity_inheritance", "entity_inheritance", "submitter_mode_of_inheritance",
            "n_homozygote", "n_single_heterozygote", "n_compound_heterozygote", "n_hemizygote", "origins",
            "n_scv_counting"]
    per = alleles[cols].copy()
    m = alleles[(alleles["gene"] == "MYH3") & alleles["cls_primary"].isin([F_NAME, D_NAME, "both"])]
    rows = []
    for (cls, inh), g in sorted(m.groupby(["cls_primary", "class_entity_inheritance"]), key=lambda kv: kv[0]):
        rows.append({"source": "ClinVar submissions (primary labelling)", "class": cls,
                     "entity_inheritance_hpo": inh or "none recorded", "n_alleles": int(len(g)),
                     "n_unique_positions": int(g["position"].nunique()),
                     "n_alleles_with_submitter_mode_of_inheritance": int((g["submitter_mode_of_inheritance"] != "").sum()),
                     "submitter_modes_of_inheritance": _join(i for x in g["submitter_mode_of_inheritance"] for i in x.split("|")),
                     "n_alleles_with_zygosity_counts": int(((g["n_homozygote"] + g["n_single_heterozygote"]
                                                              + g["n_compound_heterozygote"]) > 0).sum()),
                     "sum_homozygote": int(g["n_homozygote"].sum()),
                     "sum_single_heterozygote": int(g["n_single_heterozygote"].sum()),
                     "sum_compound_heterozygote": int(g["n_compound_heterozygote"].sum())})
    u = union[union["in_uniprot"] & union["entity_class_uniprot"].isin([F_NAME, D_NAME, "both"])]
    for (cls, inh), g in sorted(u.groupby(["entity_class_uniprot", "entity_inheritance"]), key=lambda kv: kv[0]):
        rows.append({"source": "UniProt natural variants (literature-derived)", "class": cls,
                     "entity_inheritance_hpo": inh or "none recorded", "n_alleles": int(len(g)),
                     "n_unique_positions": int(g["position"].nunique())})
    return per, pd.DataFrame(rows)


def class_by_domain(pt: pd.DataFrame) -> pd.DataFrame:
    if not len(pt):
        return pd.DataFrame(columns=["domain_class", F_NAME, D_NAME])
    t = pd.crosstab(pt["domain_class"], pt["class"]).reindex(columns=[F_NAME, D_NAME], fill_value=0)
    return t.reset_index().sort_values("domain_class").reset_index(drop=True)


# ============================================================================= outputs
LABEL_COLUMNS = ["gene", "hgnc_id", "uniprot_acc", "protein_change", "uniprot_position", "clinvar_position", "ref",
                 "alt", "clinvar_variation_id", "in_clinvar_plp_m3", "in_uniprot", "uniprot_feature_id",
                 "entity_class_scheme", "entity_class", "entity_class_clinvar", "entity_class_uniprot",
                 "phenotype_term_class", "m3_label", "source_condition_ids", "class_condition_ids",
                 "entity_inheritance", "class_entity_inheritance", "submitter_mode_of_inheritance", "n_homozygote",
                 "n_single_heterozygote", "n_compound_heterozygote", "n_scv_counting", "uniprot_omim_ids", "pmids",
                 "model_id", "plddt", "domain_class"]


def allele_labels(alleles: pd.DataFrame, uni: pd.DataFrame) -> pd.DataFrame:
    """Reusable label table (M21): one row per ClinVar allele of M3 plus UniProt-only alleles of MYH3 / PIEZO2."""
    key = ["gene", "position", "ref", "alt"]
    scheme = {"MYH3": "vertebral_fusion vs distal_arthrogryposis", "PIEZO2": "recessive_daipt vs dominant_da"}
    a = alleles.copy()
    a["entity_class_clinvar"] = np.where(a["gene"] == "MYH3", a["cls_primary"],
                                         np.where(a["gene"] == "PIEZO2", a["cls_piezo2"], "not_defined"))
    u = uni[key + ["feature_id", "entity_class_uniprot", "omim_ids", "pmids", "entity_inheritance", "hgnc_id",
                   "uniprot_acc", "protein_change", "model_id", "plddt", "domain_class"]].rename(
        columns={"feature_id": "uniprot_feature_id", "omim_ids": "uniprot_omim_ids", "pmids": "uniprot_pmids",
                 "entity_inheritance": "uniprot_entity_inheritance"})
    m = a.merge(u[key + ["uniprot_feature_id", "entity_class_uniprot", "uniprot_omim_ids", "uniprot_pmids"]],
                on=key, how="left")
    m["in_clinvar_plp_m3"], m["in_uniprot"] = True, m["uniprot_feature_id"].notna()
    only = u.merge(a[key].drop_duplicates(), on=key, how="left", indicator=True)
    only = only[(only["_merge"] == "left_only") & only["entity_class_uniprot"].isin(
        [F_NAME, D_NAME, R_NAME, DOM_NAME, "both"])].drop(columns="_merge")
    only = only.assign(in_clinvar_plp_m3=False, in_uniprot=True, entity_class_clinvar="unlabelled",
                       clinvar_position=only["position"], phenotype_term_class="no_terms", m3_label="not_in_m3",
                       entity_inheritance=only["uniprot_entity_inheritance"], pmids=only["uniprot_pmids"])
    m["pmids"] = [_join(x.split("|") + (y.split("|") if isinstance(y, str) else [])) for x, y in zip(m["pmids"], m["uniprot_pmids"])]
    out = pd.concat([m, only], ignore_index=True)
    out["entity_class_scheme"] = out["gene"].map(scheme).fillna("none")
    out["entity_class_uniprot"] = out["entity_class_uniprot"].fillna("unlabelled")
    out.loc[out["entity_class_scheme"] == "none", "entity_class_uniprot"] = "not_defined"
    out["entity_class"] = [union_label(x, y) if s != "none" else "not_defined" for x, y, s in
                           zip(out["entity_class_clinvar"], out["entity_class_uniprot"], out["entity_class_scheme"])]
    out = out.rename(columns={"position": "uniprot_position"})
    out["clinvar_variation_id"] = out["clinvar_variation_id"].astype("Int64")
    for c in ("n_homozygote", "n_single_heterozygote", "n_compound_heterozygote", "n_scv_counting"):
        out[c] = out[c].fillna(0).astype(int)
    for c in ("uniprot_feature_id", "uniprot_omim_ids", "source_condition_ids", "class_condition_ids",
              "entity_inheritance", "class_entity_inheritance", "submitter_mode_of_inheritance", "pmids"):
        out[c] = out[c].fillna("")
    out["uniprot_position"] = out["uniprot_position"].astype(int)
    out["clinvar_position"] = out["clinvar_position"].astype(int)
    return out[LABEL_COLUMNS].sort_values(["gene", "uniprot_position", "alt", "in_clinvar_plp_m3"]).reset_index(drop=True)


def primary_record(tab: pd.DataFrame, ctx: dict, separable: str) -> dict:
    p = tab[tab["analysis"] == "primary"].iloc[0]
    assessable = p["status"] == "assessed"
    n1, n0 = int(p["n_pos_class1"]), int(p["n_pos_class0"])
    if assessable:
        pv = float(p["p_sep_3d_resid"])
        outcome = "supported" if pv < ALPHA else "not supported"
        reason = ""
    else:
        pv, outcome = None, "not assessable"
        reason = (f"fewer than {S3.MIN_POSITIONS} unique residue positions in at least one class "
                  f"({F_NAME}: {n1}, {D_NAME}: {n0}); the pre-specified minimum is {S3.MIN_POSITIONS} per class")
    return {
        "step": "M12", "question": QUESTION, "primary_test": PRIMARY_STATEMENT, "design_logged_utc": DESIGN_UTC,
        "n_total": n1 + n0, "n_unit": "unique UniProt residue positions of MYH3 (P11055)",
        "n_by_group": {F_NAME: n1, D_NAME: n0},
        "n_alleles_by_class": {F_NAME: int(p["n_alleles_class1"]), D_NAME: int(p["n_alleles_class0"]),
                               "both": int(p["n_alleles_both"]), "unlabelled": int(p["n_alleles_unlabelled"])},
        "n_positions_carrying_both_classes_excluded": int(p["n_positions_both_classes_excluded"]),
        "effect_name": "T_sep_3d_resid: mean between-class minus mean within-class C-alpha distance (angstrom) after "
                       "regressing pair distance on log(1 + sequence separation)",
        "effect": float(p["T_sep_3d_resid"]) if assessable else None,
        "ci95": [float(p["ci95_lo"]), float(p["ci95_hi"])] if assessable else [None, None],
        "ci95_method": "delete-one-position jackknife, normal interval",
        "z_vs_permutation_null": float(p["z_sep_3d_resid"]) if assessable else None,
        "p_value": pv, "p_value_method": f"label permutation, {S3.B_PERM} draws, seed {SEED}, one-sided upper tail",
        "direction": "one-sided: between-class 3D separation greater than within-class (T above the permutation null)",
        "outcome": outcome, "reason_if_not_assessable": reason, "covariate_adjusted": False,
        "covariate_note": "within-protein allele contrast; the M0 gene-level covariates do not apply",
        "minimum_positions_per_class": S3.MIN_POSITIONS,
        "model": ctx["struct_meta"]["MYH3"]["model_id"] + f" v{ctx['struct_meta']['MYH3']['version']}",
        "separable_from_recessive_vs_dominant": separable,
        "caveats": [
            "AlphaFold model is a single-chain prediction (no dimer, light chains, actin or filament).",
            "Classes are ClinVar submission conditions (entity names chosen by submitters), not examined phenotypes.",
            "Classes are confounded with inheritance: CPSFS1B and spondylocarpotarsal synostosis are recessive "
            "entities, CPSFS1A and the distal-arthrogryposis entities are dominant. " + separable,
            "DA8 is the former name of OMIM 178110 (CPSFS1A) and is in the vertebral-fusion class.",
            "Only pathogenic / likely pathogenic single amino-acid substitutions enter; truncating and splice "
            "alleles, which are frequent among recessive fusion alleles, have no single residue position.",
        ]}


def sources_record(ctx: dict, scv: pd.DataFrame, alleles: pd.DataFrame) -> dict:
    meta = json.loads((EXTERNAL / SC.VCV_META).read_text())
    ids = set(alleles["clinvar_variation_id"])
    dates = sorted(ctx["parsed"][i]["date_last_updated"] for i in ids)
    still = sum(any(x.strip() in CV.PATHOGENIC for x in ctx["parsed"][i]["aggregate_classification"].split(";"))
                for i in ids)
    return {
        "clinvar_vcv": {k: meta[k] for k in ("source", "source_url", "requested", "returned", "not_returned",
                                             "retrieved_utc", "selection")},
        "clinvar_vcv_records_of_m3_alleles": len(ids),
        "clinvar_vcv_date_last_updated_range": [dates[0], dates[-1]],
        "m3_alleles_still_pathogenic_or_likely_pathogenic_in_vcv": int(still),
        "submissions_of_m3_alleles": int(scv["clinvar_variation_id"].isin(ids).sum()),
        "submissions_counting_pathogenic": int((scv["clinvar_variation_id"].isin(ids) & scv["counts_pathogenic"]).sum()),
        "variant_summary_extract": {k: ctx["raw_meta"].get(k) for k in ("source_url", "source_sha256", "source_bytes",
                                                                         "source_last_modified")},
        "medgen_concepts_with_cross_references": len(ctx["xmap"]),
        "hpo": ctx["hpoa_version"],
        "uniprot_entry_versions": {g: ctx["struct_meta"][g]["uniprot_entry_version"] for g in sorted(ctx["struct_meta"])},
        "alphafold_models": {g: f"{ctx['struct_meta'][g]['model_id']} v{ctx['struct_meta'][g]['version']}"
                             for g in sorted(ctx["struct_meta"])},
        "europe_pmc_index": UV.EPMC_INDEX}


def run() -> dict:
    """Regenerate results/m12/ and data/processed/m12_allele_labels.parquet from the cache (no network)."""
    OUT.mkdir(parents=True, exist_ok=True)
    ctx = load_context()
    scv = scv_table(ctx)
    alleles = allele_table(ctx, scv)
    uni = verify_in_fulltext(uniprot_alleles(ctx))
    union = myh3_union_table(alleles, uni)
    allmis = myh3_all_missense(ctx, scv)
    tab, primary_pt = myh3_contrasts(ctx, alleles, union, allmis)
    hubs = hub_contrasts(ctx, alleles)
    per, inh = inheritance_tables(alleles, union)
    dom_ok = tab.loc[tab["analysis"] == "S1h_dominant_entities_only", "status"].iloc[0] == "assessed"
    separable = ("The dominant-entities-only contrast (S1h) is assessable, so the spatial contrast can be examined "
                 "apart from a recessive-versus-dominant contrast." if dom_ok else
                 "The dominant-entities-only contrast (S1h) is not assessable, so the spatial contrast is not "
                 "separable from a recessive-versus-dominant (loss-versus-dominant) contrast with these data.")
    primary = primary_record(tab, ctx, separable)

    m3_ids = set(alleles["clinvar_variation_id"])
    _dump(primary, OUT / "m12_primary_test.json")
    _csv(tab, OUT / "myh3_contrasts.csv")
    xyz = ctx["structs"]["MYH3"]["residues"][["uniprot_pos", "x", "y", "z"]].rename(columns={"uniprot_pos": "position"})
    pos_out = primary_pt.drop(columns="y").merge(xyz, on="position", how="left")
    _csv(pos_out, OUT / "myh3_primary_positions.csv")
    _csv(class_by_domain(primary_pt), OUT / "myh3_class_by_domain.csv")
    _csv(union, OUT / "myh3_alleles_clinvar_uniprot.csv")
    _csv(allmis, OUT / "myh3_all_missense_labels.csv")
    _csv(hubs, OUT / "hub_secondary_contrasts.csv")
    _csv(class_counts(alleles), OUT / "class_counts_by_protein.csv")
    _csv(per, OUT / "allele_inheritance_zygosity.csv")
    _csv(inh, OUT / "myh3_class_by_inheritance.csv")
    _csv(uni.drop(columns=["x", "y", "z", "fragment"]), OUT / "uniprot_literature_alleles.csv")
    scv[scv["clinvar_variation_id"].isin(m3_ids)].to_parquet(OUT / "scv_conditions.parquet", index=False)
    _dump(sources_record(ctx, scv, alleles), OUT / "m12_sources.json")
    labels = allele_labels(alleles, uni)
    labels.to_parquet(LABELS_PATH, index=False)
    return {"primary": primary, "contrasts": tab, "hubs": hubs, "alleles": alleles, "union": union, "uniprot": uni,
            "labels": labels, "scv": scv, "allmis": allmis, "inheritance": inh}


if __name__ == "__main__":
    run()
