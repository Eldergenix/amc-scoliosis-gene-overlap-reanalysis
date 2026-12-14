"""M3 runner: ClinVar missense alleles on AlphaFold models + AIS GWAS gene-set convergence.

Run with ``python -m amc_sc.m3``.  Every file in results/m3/ is regenerated from the cache
(data/raw/external/ and the gene-level intermediates in data/processed/).  The design (filters, label rule,
statistics, targets) was fixed before any result was inspected; see CHANGELOG_m3.md section 1.
"""
from __future__ import annotations

import json
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

from . import EXTERNAL, PROCESSED, RESULTS, SEED
from . import clinvar as CV
from . import fetch as F
from . import gwas as G
from . import stats as S
from . import structure3d as S3

OUT = RESULTS / "m3"
ALPHA = 0.05
TOP_K = 200
LABELS = {"scoliosis_positive": 1, "contracture_only": 0}
ANALYSES = ("primary", "plddt_ge_70", "review_criteria_provided", "mixed_as_scoliosis_positive")
COORD_COLUMNS = ["gene", "hgnc_id", "entrez_id", "uniprot_acc", "clinvar_variation_id", "clinvar_allele_id",
                 "clinvar_name", "protein_change", "position", "clinvar_position", "numbering", "ref", "alt",
                 "label", "condition_classes",
                 "conditions", "condition_ids", "clinical_significance", "review_status",
                 "review_criteria_provided", "variant_type", "model_id", "model_version", "fragment",
                 "x", "y", "z", "plddt", "domain", "domain_class"]


def _dump(obj, path: Path) -> None:
    path.write_text(json.dumps(obj, indent=2, sort_keys=True, default=_json_default) + "\n")


def _json_default(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    raise TypeError(type(o))


def load_hgnc_table() -> pd.DataFrame:
    return pd.read_csv(EXTERNAL / "hgnc/hgnc_complete_set.txt", sep="\t", dtype=str,
                       usecols=["hgnc_id", "symbol", "locus_group", "entrez_id", "ensembl_gene_id", "uniprot_ids",
                                "mane_select"])


# ============================================================================= part A
def hub_table(harm: pd.DataFrame, hg: pd.DataFrame) -> pd.DataFrame:
    """The five hubs with identifiers taken from the harmonized table and HGNC (joined on HGNC ID)."""
    sub = harm[harm["approved_symbol"].isin(CV.HUBS)][["hgnc_id", "approved_symbol", "entrez_id"]]
    sub = sub.merge(hg[["hgnc_id", "uniprot_ids", "mane_select"]], on="hgnc_id", how="left")
    if sub["uniprot_ids"].isna().any() or sub["uniprot_ids"].str.contains(r"\|").any():
        raise ValueError("hub without a unique UniProt accession in HGNC")
    sub["mane_enst"] = sub["mane_select"].str.split("|").str[0].str.split(".").str[0]
    sub["mane_refseq"] = sub["mane_select"].str.split("|").str[1].str.split(".").str[0]
    return sub.rename(columns={"approved_symbol": "gene", "uniprot_ids": "uniprot_acc"}).sort_values("gene")


def load_structures(hubs: pd.DataFrame) -> tuple[dict, dict]:
    """Per gene: residue table over all models/fragments, UniProt sequence and features; plus metadata."""
    entries = {r.gene: S3.uniprot_entry(r.uniprot_acc) for r in hubs.itertuples()}
    seqs = {g: S3.uniprot_sequence(e) for g, e in entries.items()}
    long = {r.uniprot_acc: len(seqs[r.gene]) for r in hubs.itertuples() if len(seqs[r.gene]) > S3.SINGLE_MAX}
    if long:
        S3.fetch_fragment_models(long)
    structs, meta = {}, {}
    for r in hubs.itertuples():
        seq = seqs[r.gene]
        if r.uniprot_acc in long:
            res, m = S3.load_fragment_models(r.uniprot_acc, seq)
        else:
            res, m = S3.fetch_single_model(r.uniprot_acc)
            if "".join(res.sort_values("uniprot_pos")["aa"]) != seq:
                raise ValueError(f"{r.gene}: AlphaFold model sequence differs from the UniProt canonical sequence")
        audit = entries[r.gene].get("entryAudit", {})
        m.update({"uniprot_acc": r.uniprot_acc, "sequence_length": len(seq),
                  "uniprot_entry_version": audit.get("entryVersion"),
                  "uniprot_sequence_version": audit.get("sequenceVersion"),
                  "uniprot_last_annotation_update": audit.get("lastAnnotationUpdateDate")})
        structs[r.gene] = {"residues": res, "sequence": seq, "features": S3.uniprot_features(entries[r.gene])}
        meta[r.gene] = m
    return structs, meta


def map_variants(variants: pd.DataFrame, hubs: pd.DataFrame, structs: dict, meta: dict) -> tuple[pd.DataFrame, dict]:
    """Reference-residue check and coordinates; returns (retained variant table, mapping report).

    ClinVar names protein changes on the MANE Select transcript.  Its protein is fetched (Ensembl) and mapped to
    the UniProt canonical sequence of the model: identity if the sequences are equal, else through a global
    alignment in which only identically aligned residues are mapped.  A variant is retained only if (1) its
    ClinVar name is on the MANE RefSeq transcript, (2) the ClinVar reference residue is found at the stated
    position of the MANE protein and (3) that residue has an identical aligned residue in the model sequence.
    ``position`` is the model (UniProt) position; ``clinvar_position`` is the position as printed by ClinVar.
    """
    rows, report = [], {}
    for r in hubs.itertuples():
        v = variants[variants["gene"] == r.gene].copy()
        seq = structs[r.gene]["sequence"]
        mp = S3.mane_protein(r.mane_enst)
        mseq = mp["seq"]
        amap = S3.align_positions(mseq, seq)
        cpos = v["position"].to_numpy()
        on_mane = v["clinvar_name"].str.split("(").str[0].str.split(".").str[0].to_numpy() == r.mane_refseq
        mane_aa = np.array([mseq[p - 1] if p <= len(mseq) else "-" for p in cpos])
        ref_ok = on_mane & (mane_aa == v["ref"].to_numpy())
        upos = np.array([amap[p - 1] if p <= len(mseq) else 0 for p in cpos])
        keep = ref_ok & (upos > 0)
        direct = np.array([p <= len(seq) and seq[p - 1] == a for p, a in zip(cpos, v["ref"])])
        report[r.gene] = {
            "missense_variants": int(len(v)), "mane_transcript": r.mane_enst, "mane_refseq": r.mane_refseq,
            "mane_protein": mp.get("id"), "mane_protein_length": len(mseq), "model_sequence_length": len(seq),
            "mane_protein_equals_model_sequence": bool(mseq == seq),
            "mane_residues_with_identical_model_residue": int((amap > 0).sum()),
            "reference_matches_direct_model_numbering": int(direct.sum()),
            "not_named_on_mane_transcript": int((~on_mane).sum()),
            "reference_absent_from_mane_protein": int((on_mane & ~ref_ok).sum()),
            "no_identical_residue_in_model": int((ref_ok & ~keep).sum()),
            "reference_matches": int(keep.sum()), "reference_mismatches": int((~keep).sum()),
            "renumbered_by_alignment": int((keep & (upos != cpos)).sum()),
            "excluded_examples": v.loc[~keep, "protein_change"].head(10).tolist()}
        v = v[keep]
        v["clinvar_position"] = v["position"]
        v["position"] = upos[keep]
        v["numbering"] = np.where(v["position"] == v["clinvar_position"], "direct", "mane_alignment")
        rep = S3.representative_rows(structs[r.gene]["residues"])
        hit = rep.loc[v["position"].to_numpy()]
        if not (hit["aa"].to_numpy() == v["ref"].to_numpy()).all():
            raise ValueError(f"{r.gene}: model residue differs from ClinVar reference after mapping")
        for c in ("model_id", "fragment", "x", "y", "z", "plddt"):
            v[c] = hit[c].to_numpy()
        v["model_version"] = meta[r.gene]["version"]
        v["domain"], v["domain_class"] = S3.annotate_domain(v["position"].to_numpy(), structs[r.gene]["features"])
        v["hgnc_id"], v["uniprot_acc"] = r.hgnc_id, r.uniprot_acc
        rows.append(v)
    out = pd.concat(rows, ignore_index=True)[COORD_COLUMNS]
    out = out.sort_values(["gene", "position", "clinvar_variation_id"]).reset_index(drop=True)
    return out, report


def route_cross_check(variants: pd.DataFrame, gene_ids: dict, dclass: pd.DataFrame) -> dict:
    """Compare the selection from the bulk file with the same selection from the cached E-utilities extract."""
    if not ((EXTERNAL / CV.EUTILS_NAME).exists() and (EXTERNAL / CV.EXTRACT_NAME).exists()):
        return {"status": "not run (only one ClinVar route is cached)"}
    raw_eu, meta = CV.load_extract(set(gene_ids.values()), source="eutils")
    v_eu, _ = CV.select_and_label(raw_eu, gene_ids, dclass)
    m = variants.merge(v_eu, on="clinvar_variation_id", suffixes=("", "_eu"))
    a, b = set(variants["clinvar_variation_id"]), set(v_eu["clinvar_variation_id"])
    tab = pd.crosstab(m["label"], m["label_eu"])
    return {"status": "run", "other_route": meta["route"], "other_route_db_build": meta.get("clinvar_db_build"),
            "other_route_retrieved_utc": meta.get("retrieved_utc"),
            "variants_primary_route": len(a), "variants_other_route": len(b), "variants_in_both": len(a & b),
            "same_protein_change": int((m["protein_change"] == m["protein_change_eu"]).sum()),
            "same_label": int((m["label"] == m["label_eu"]).sum()),
            "label_crosstab_primary_by_other": {f"{i} / {j}": int(tab.loc[i, j]) for i in tab.index for j in tab.columns
                                                if tab.loc[i, j] > 0}}


def position_classes(v: pd.DataFrame, mixed_as_positive: bool = False) -> pd.DataFrame:
    """Unique residue positions with their class: 1 scoliosis-positive, 0 contracture-only, 'both' dropped."""
    lab = v["label"].replace({"mixed": "scoliosis_positive"}) if mixed_as_positive else v["label"]
    d = v.assign(_y=lab.map(LABELS)).dropna(subset=["_y"])
    g = d.groupby("position").agg(n_classes=("_y", "nunique"), y=("_y", "first"), plddt=("plddt", "first"),
                                  domain_class=("domain_class", "first"))
    g["both"] = g["n_classes"] > 1
    return g.reset_index()


def spatial_analysis(coords: pd.DataFrame, structs: dict) -> pd.DataFrame:
    rows = []
    for ai, analysis in enumerate(ANALYSES):
        for gi, gene in enumerate(sorted(structs)):
            v = coords[coords["gene"] == gene]
            if analysis == "review_criteria_provided":
                v = v[v["review_criteria_provided"]]
            pc = position_classes(v, mixed_as_positive=(analysis == "mixed_as_scoliosis_positive"))
            n_both = int(pc["both"].sum())
            pc = pc[~pc["both"]]
            if analysis == "plddt_ge_70":
                pc = pc[pc["plddt"] >= S3.PLDDT_MIN]
            pos, y = pc["position"].to_numpy(), pc["y"].to_numpy().astype(int)
            row = {"analysis": analysis, "gene": gene, "n_variants_scoliosis_positive": int((v["label"] == "scoliosis_positive").sum()),
                   "n_variants_contracture_only": int((v["label"] == "contracture_only").sum()),
                   "n_variants_mixed": int((v["label"] == "mixed").sum()),
                   "n_variants_unlabelled": int((v["label"] == "unlabelled").sum()),
                   "n_positions_both_classes_excluded": n_both}
            if min(int(y.sum()), int((1 - y).sum())) >= S3.MIN_POSITIONS:
                D, _ = S3.pairwise_distances(pos, structs[gene]["residues"])
                row.update(S3.spatial_test(pos, y, D, categories=pc["domain_class"].to_numpy(),
                                           seed=SEED + 1000 * ai + gi))
            else:
                row.update({"n_scoliosis_positive": int(y.sum()), "n_contracture_only": int((1 - y).sum()),
                            "status": "not assessable"})
            rows.append(row)
    df = pd.DataFrame(rows)
    for c in ("p_sep_3d",):
        if c not in df:
            df[c] = np.nan
    df["p_sep_3d_holm"], df["p_sep_3d_bh"] = np.nan, np.nan
    for analysis, idx in df.groupby("analysis").groups.items():
        p = df.loc[idx, "p_sep_3d"].to_numpy(dtype=float)
        df.loc[idx, "p_sep_3d_holm"] = S3.holm(p)
        ok = np.isfinite(p)
        if ok.any():
            bh = np.full(len(p), np.nan)
            bh[ok] = S.bh_fdr(p[ok])
            df.loc[idx, "p_sep_3d_bh"] = bh
    return df


def exploratory_entities(coords: pd.DataFrame, structs: dict, names: pd.Series) -> pd.DataFrame:
    """POST HOC / EXPLORATORY: spatial separation between alleles of different OMIM disease entities.

    Not the pre-specified scoliosis-positive vs contracture-only test; decides no target (CHANGELOG_m3.md 2.2).
    """
    rows, k = [], 0
    for gene in sorted(structs):
        v = coords[coords["gene"] == gene]
        ent = v["condition_ids"].map(lambda s: sorted({o for c in CV.parse_conditions(s) for o in c["omim"]}))
        one = ent.map(len) == 1
        v1 = v[one].assign(entity=ent[one].map(lambda e: e[0]))
        pos_ent = v1.groupby("position")["entity"].agg(lambda x: frozenset(x))
        dom = v1.drop_duplicates("position").set_index("position")["domain_class"]
        n_pos = {e: int(sum(e in fs for fs in pos_ent)) for e in sorted(set(v1["entity"]))}
        for a, b in combinations([e for e, n in n_pos.items() if n >= S3.MIN_POSITIONS], 2):
            pa = sorted(p for p, fs in pos_ent.items() if a in fs and b not in fs)
            pb = sorted(p for p, fs in pos_ent.items() if b in fs and a not in fs)
            both = int(sum(a in fs and b in fs for fs in pos_ent))
            pos = np.array(sorted(pa + pb))
            y = np.isin(pos, pa).astype(int)
            row = {"analysis": "post hoc exploratory (disease entities)", "gene": gene, "entity_a": a,
                   "entity_a_name": names.get(a, ""), "entity_b": b, "entity_b_name": names.get(b, ""),
                   "n_positions_a": len(pa), "n_positions_b": len(pb), "n_positions_both_entities_excluded": both}
            if min(len(pa), len(pb)) >= S3.MIN_POSITIONS:
                D, _ = S3.pairwise_distances(pos, structs[gene]["residues"])
                res = S3.spatial_test(pos, y, D, categories=dom.loc[pos].to_numpy(), seed=SEED + 5000 + k)
                res.pop("n_scoliosis_positive"), res.pop("n_contracture_only")
                row.update(res)
            else:
                row["status"] = "not assessable"
            rows.append(row)
            k += 1
    df = pd.DataFrame(rows)
    for c in EXPLORATORY_COLUMNS:
        if c not in df:
            df[c] = np.nan
    df["p_sep_3d_holm"] = S3.holm(df["p_sep_3d"].to_numpy(dtype=float)) if len(df) else np.nan
    return df[EXPLORATORY_COLUMNS]


SPATIAL_COLUMNS = ["analysis", "gene", "status", "n_variants_scoliosis_positive", "n_variants_contracture_only",
                   "n_variants_mixed", "n_variants_unlabelled", "n_positions_both_classes_excluded",
                   "n_scoliosis_positive", "n_contracture_only", "pairs_total", "pairs_assessed_3d",
                   "mean_between_3d", "mean_within_3d",
                   "T_sep_3d", "null_mean_sep_3d", "null_sd_sep_3d", "p_sep_3d", "p_sep_3d_holm", "p_sep_3d_bh",
                   "T_sep_seq", "null_mean_sep_seq", "null_sd_sep_seq", "p_sep_seq",
                   "T_sep_3d_resid", "null_mean_sep_3d_resid", "null_sd_sep_3d_resid", "p_sep_3d_resid",
                   "T_nn_3d", "null_mean_nn_3d", "null_sd_nn_3d", "p_nn_3d",
                   "T_nn_seq", "null_mean_nn_seq", "null_sd_nn_seq", "p_nn_seq",
                   "n_domain_classes", "T_domain_chi2", "p_domain_chi2"]


EXPLORATORY_COLUMNS = (["analysis", "gene", "entity_a", "entity_a_name", "entity_b", "entity_b_name", "status",
                        "n_positions_a", "n_positions_b", "n_positions_both_entities_excluded"]
                       + SPATIAL_COLUMNS[SPATIAL_COLUMNS.index("pairs_total"):])


def part_a(out: Path) -> dict:
    harm = pd.read_parquet(PROCESSED / "harmonized_gene_sets.parquet")
    hg = load_hgnc_table()
    hubs = hub_table(harm, hg)
    gene_ids = {r.gene: int(r.entrez_id) for r in hubs.itertuples()}
    raw, extract_meta = CV.load_extract(set(gene_ids.values()))
    hpoa_path, obo_path = CV.hpo_files()
    parents = CV.parse_hp_obo(obo_path)
    hpoa = CV.load_hpoa(hpoa_path)
    dclass = CV.disease_classes(hpoa, parents)
    variants, counts = CV.select_and_label(raw, gene_ids, dclass)
    structs, smeta = load_structures(hubs)
    coords, mismatch = map_variants(variants, hubs, structs, smeta)
    for g in counts:
        counts[g]["reference_residue_check"] = mismatch[g]
        sub = coords[coords["gene"] == g]
        counts[g]["retained_variants"] = int(len(sub))
        counts[g]["retained_labels"] = sub["label"].value_counts().to_dict()
        counts[g]["retained_unique_positions"] = int(sub["position"].nunique())
        counts[g]["retained_plddt_below_70"] = int((sub["plddt"] < S3.PLDDT_MIN).sum())
    filt = {"clinvar": extract_meta, "clinvar_route_cross_check": route_cross_check(variants, gene_ids, dclass),
            "hpo": {"release_tag": CV.HPO_RELEASE, "hpoa_header": CV.hpoa_version(hpoa_path),
                    "scoliosis_terms": len(CV.descendants(parents, CV.SCOLIOSIS_ROOTS)),
                    "contracture_terms": len(CV.descendants(parents, CV.CONTRACTURE_ROOTS))},
            "label_rule": "disease-level HPO annotation of the submitted condition; not a per-patient phenotype",
            "structures": smeta, "per_gene": counts}
    _dump(filt, out / "variant_filter_counts.json")
    coords.to_parquet(out / "variant_coordinates.parquet", index=False)
    # every condition seen, with its class (transparency of the labelling rule)
    crow = []
    for r in variants.itertuples():
        for cond, cls in zip(CV.parse_conditions(r.condition_ids, r.conditions), r.condition_classes.split("|")):
            crow.append({"gene": r.gene, "condition": cond["name"], "omim": ";".join(cond["omim"]),
                         "orphanet": ";".join(cond["orpha"]), "mondo": ";".join(cond["mondo"]), "class": cls,
                         "clinvar_variation_id": r.clinvar_variation_id})
    ctab = (pd.DataFrame(crow).groupby(["gene", "condition", "omim", "orphanet", "mondo", "class"], dropna=False)
            ["clinvar_variation_id"].nunique().rename("n_variants").reset_index()
            .sort_values(["gene", "class", "n_variants", "condition"], ascending=[True, True, False, True]))
    ctab.to_csv(out / "condition_classification.csv", index=False)
    # all fragment coordinates of retained positions (frames differ between fragments)
    frag = []
    for g, s in structs.items():
        pos = coords.loc[coords["gene"] == g, "position"].unique()
        r = s["residues"][s["residues"]["uniprot_pos"].isin(pos)]
        frag.append(r.assign(gene=g)[["gene", "model_id", "fragment", "uniprot_pos", "aa", "x", "y", "z", "plddt"]])
    pd.concat(frag, ignore_index=True).sort_values(["gene", "uniprot_pos", "fragment"]).to_parquet(
        out / "variant_fragment_coordinates.parquet", index=False)
    spatial = spatial_analysis(coords, structs)
    for c in SPATIAL_COLUMNS:
        if c not in spatial:
            spatial[c] = np.nan
    spatial[SPATIAL_COLUMNS].to_csv(out / "spatial_clustering.csv", index=False)
    expl = exploratory_entities(coords, structs, dclass["disease_name"])
    expl.to_csv(out / "exploratory_disease_entity_separation.csv", index=False)
    return {"coords": coords, "spatial": spatial[SPATIAL_COLUMNS], "counts": filt, "exploratory": expl}


# ============================================================================= part B
def build_gene_level(genes: pd.DataFrame) -> None:
    """Download the summary statistics and write the gene-level intermediates (needs the raw files).

    Genome build is verified, not assumed: (1) for files with rsIDs, 60 evenly spaced rsIDs are looked up in
    Ensembl on GRCh37 and GRCh38; (2) every pair of files is compared by shared (chromosome, position) pairs
    against a 1-kb-shift control; (3) the most significant SNP is located in the GRCh37 gene model.
    """
    tables = {}
    for acc, s in G.STUDIES.items():
        snps, qc = G.read_sumstats(G.sumstats_path(acc), s["sep"], s["cols"])
        man = F._load_manifest()[f"gwas/{acc}/{s['file']}"]
        qc["source"] = {k: man.get(k) for k in ("url", "sha256", "md5", "md5_verified_against_publisher", "bytes",
                                                "last_modified", "retrieved_utc")}
        G.aggregate(snps[["chr", "pos", "p"]], genes).to_parquet(PROCESSED / f"gwas_gene_level_{acc}.parquet", index=False)
        tables[acc] = (snps, qc)
    for acc, (snps, qc) in tables.items():
        bv = {"top_association": G.top_locus(snps, genes)}
        if "rsid" in snps:
            bv["rsid_check"] = G.build_check_rsids(acc, snps)
        bv["position_overlap_with"] = {o: G.position_overlap(snps, tables[o][0]) for o in tables if o != acc}
        qc["build_verification"] = bv
        _dump(qc, PROCESSED / f"gwas_qc_{acc}.json")


def gene_sets(genes: pd.DataFrame) -> pd.DataFrame:
    harm = pd.read_parquet(PROCESSED / "harmonized_gene_sets.parquet")[["hgnc_id", "partition"]]
    atlas = pd.read_parquet(RESULTS / "m1" / "genome_wide_amc_sc_diffusion_ranks.parquet")
    cand = atlas[(atlas["partition"] == "background") & ~atlas["is_seed"]].sort_values(
        ["rwr_z", "hgnc_id"], ascending=[False, True])
    top = set(cand["hgnc_id"].head(TOP_K))
    g = genes[["hgnc_id"]].merge(harm, on="hgnc_id", how="left")
    g["partition"] = g["partition"].fillna("background")
    g = g.merge(atlas[["hgnc_id", "degree", "rwr_z"]], on="hgnc_id", how="left")
    g["in_network"] = g["degree"].notna()
    g["network_background_candidate"] = g["hgnc_id"].isin(set(cand["hgnc_id"]))
    g["top200_candidate"] = g["hgnc_id"].isin(top)
    g["log10_degree"] = np.log10(g["degree"].where(g["degree"] > 0))
    info = {"top200_selected_from_atlas": len(top), "top200_with_gene_coordinates": int(g["top200_candidate"].sum()),
            "harmonized_genes_total": harm["partition"].value_counts().to_dict(),
            "harmonized_genes_in_gene_universe": g.loc[g["partition"] != "background", "partition"].value_counts().to_dict()}
    return g, info


def part_b(out: Path) -> dict:
    hg = load_hgnc_table()
    genes, ginfo = G.gene_model(hg)
    if not all((PROCESSED / f"gwas_gene_level_{a}.parquet").exists() and (PROCESSED / f"gwas_qc_{a}.json").exists()
               for a in G.STUDIES):
        build_gene_level(genes)
    sets, sinfo = gene_sets(genes)
    search = json.loads(F.fetch("https://www.ebi.ac.uk/gwas/rest/api/v2/studies?efo_trait=adolescent%20idiopathic%20scoliosis&size=200",
                                "gwas/catalog_studies_efo_adolescent_idiopathic_scoliosis.json").read_text())
    listed = [{"accession": s["accession_id"], "pubmed_id": s.get("pubmed_id"), "trait": s.get("disease_trait"),
               "initial_sample": s.get("initial_sample_size"), "snp_count": s.get("snp_count"),
               "full_summary_stats_available": s.get("full_summary_stats_available"),
               "full_summary_stats": s.get("full_summary_stats")}
              for s in sorted(search["_embedded"]["studies"], key=lambda s: s["accession_id"])]
    sources = {"gwas_catalog_query": "studies with EFO/MONDO trait 'adolescent idiopathic scoliosis' (REST API v2)",
               "studies_listed": listed, "not_analysed": G.NOT_ANALYSED, "gene_model": ginfo, "gene_sets": sinfo,
               "window_bp": G.WINDOW, "min_snps": G.MIN_SNPS, "analysed": {}}
    frames, enrich = [], {}
    for acc, s in G.STUDIES.items():
        meta = G.study_metadata(acc)
        qc = json.loads((PROCESSED / f"gwas_qc_{acc}.json").read_text())
        sources["analysed"][acc] = {
            "role": s["role"], "pubmed_id": meta.get("pubmed_id"), "trait": meta.get("disease_trait"),
            "initial_sample": meta.get("initial_sample_size"), "discovery_ancestry": meta.get("discovery_ancestry"),
            "file": s["file"], "columns_used": s["cols"], "p_value_used": s["p_note"],
            "downloadable": "genome-wide SNP-level summary statistics (one file)", "qc": qc}
        gl = pd.read_parquet(PROCESSED / f"gwas_gene_level_{acc}.parquet")
        if not gl["hgnc_id"].equals(genes["hgnc_id"]):
            raise ValueError(f"{acc}: gene-level intermediate does not match the current gene model")
        gl = G.add_scores(gl).merge(sets, on="hgnc_id", how="left")
        gl.insert(0, "study", acc)
        frames.append(gl)
        part = gl["partition"].to_numpy()
        inter, amc_only = part == "amc_sc_intersection", part == "amc_only"
        top, bg = gl["top200_candidate"].to_numpy(), gl["network_background_candidate"].to_numpy()
        res = {"n_genes_scored": int(gl["scored"].sum()), "comparisons": {}, "calibration": {}}
        comps = {"intersection_vs_amc_only": (inter, amc_only, ()),
                 "intersection_vs_all_other_genes": (inter, ~inter, ()),
                 "top200_candidates_vs_background": (top, bg & ~top, ()),
                 "top200_candidates_vs_background_degree_adjusted": (top, bg & ~top, ("log10_degree",)),
                 "exploratory_scoliosis_list_vs_all_other_genes":
                     (np.isin(part, ["amc_sc_intersection", "scoliosis_only"]),
                      ~np.isin(part, ["amc_sc_intersection", "scoliosis_only"]), ())}
        gws = (gl["min_p"] < G.GWS_P).fillna(False).to_numpy()
        res["n_genes_at_genome_wide_significant_loci"] = int(gws.sum())
        res["genes_at_genome_wide_significant_loci_in_lists"] = sorted(
            gl.loc[gws & (gl["partition"] != "background"), "symbol"])
        res["comparisons_excluding_genome_wide_significant_loci"] = {}
        for ci, (name, (a, b, extra)) in enumerate(comps.items()):
            res["comparisons"][name] = {
                stat: G.compare_sets(gl, a, b, stat, extra_covariates=extra, seed=SEED + ci)
                for stat in ("mean_chi2", "minp_adj")}
            res["comparisons_excluding_genome_wide_significant_loci"][name] = {
                "mean_chi2": G.compare_sets(gl, a & ~gws, b & ~gws, "mean_chi2", extra_covariates=extra,
                                            seed=SEED + 100 + ci)}
        res["calibration"] = {
            "random_sets_of_229_from_all_genes": G.calibration(gl, np.ones(len(gl), bool), 229, "mean_chi2"),
            "random_sets_of_200_from_network_background": G.calibration(gl, bg, TOP_K, "mean_chi2")}
        enrich[acc] = res
    ld = G.probe_ld_scores()
    sources["ld_scores"] = ld
    long = pd.concat(frames, ignore_index=True)
    long.to_parquet(out / "gwas_gene_level.parquet", index=False)
    _dump(sources, out / "gwas_sources.json")
    result = {
        "method": {"gene_statistic_primary": "mean chi-square(1) of SNPs within gene +/- 10 kb (not LD-aware)",
                   "gene_statistic_secondary": "-log10(min p) residualised on SNP count and gene length",
                   "tests": "one-sided Mann-Whitney; OLS of inverse-normal score on set indicator + log10(length) + "
                            "log10(n_snps), HC3, one-sided; label permutation within n_snps quintiles",
                   "target_decided_by": "regression_p_one_sided on mean_chi2 in the primary study GCST008789"},
        "heritability_enrichment": {
            "status": "not assessed",
            "reason": "stratified LD-score regression needs reference-panel LD scores; the LDSC project's published "
                      "location could not be fetched (see ld_score_probe) and its files now sit behind "
                      "storage.googleapis.com, which this sandbox cannot reach",
            "ld_score_probe": ld},
        "polygenic_convergence_ld_aware": {"status": "not assessed", "reason": "no LD reference; gene statistics are not LD-aware"},
        "studies": enrich}
    _dump(result, out / "ais_gwas_enrichment.json")
    return {"enrichment": result, "sources": sources, "gene_level": long}


# ============================================================================= targets
def targets(a: dict, b: dict) -> dict:
    sp = a["spatial"]
    prim = sp[sp["analysis"] == "primary"].set_index("gene")
    per_protein = {}
    for g, r in prim.iterrows():
        if r["status"] != "assessed":
            per_protein[g] = {"status": "not assessable", "n_scoliosis_positive_positions": int(r["n_scoliosis_positive"]),
                              "n_contracture_only_positions": int(r["n_contracture_only"])}
        else:
            per_protein[g] = {"status": "met" if r["p_sep_3d_holm"] < ALPHA else "unmet",
                              "p_sep_3d": float(r["p_sep_3d"]), "p_sep_3d_holm": float(r["p_sep_3d_holm"]),
                              "n_scoliosis_positive_positions": int(r["n_scoliosis_positive"]),
                              "n_contracture_only_positions": int(r["n_contracture_only"])}
    assessed = [v for v in per_protein.values() if v["status"] != "not assessable"]
    met_any = any(v["status"] == "met" for v in assessed)
    t = {"spatial_separation_in_at_least_one_hub_holm_p<0.05": {
        "observed": per_protein, "n_proteins_assessable": len(assessed),
        "met": bool(met_any) if assessed else False,
        "status": ("met" if met_any else "unmet") if assessed else "not assessable"}}
    prim_study = b["enrichment"]["studies"]["GCST008789"]["comparisons"]
    for name, key in (("ais_enriched_intersection_vs_amc_only_p<0.05", "intersection_vs_amc_only"),
                      ("ais_enriched_top200_candidates_vs_background_p<0.05", "top200_candidates_vs_background")):
        c = prim_study[key]["mean_chi2"]
        if c.get("status") != "assessed":
            t[name] = {"observed": c, "met": False, "status": "not assessed"}
        else:
            p = c["regression_p_one_sided"]
            t[name] = {"observed": {"regression_p_one_sided": p, "regression_beta": c["regression_beta"],
                                    "mannwhitney_p_one_sided": c["mannwhitney_p_one_sided"],
                                    "perm_p_one_sided": c["perm_p_one_sided"], "n_set": c["n_set"], "n_ref": c["n_ref"]},
                       "met": bool(p < ALPHA), "status": "met" if p < ALPHA else "unmet"}
    t["heritability_enrichment_s_ldsc"] = {"observed": None, "met": False, "status": "not assessed"}
    return t


def run(out: Path | str = OUT) -> dict:
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    a = part_a(out)
    b = part_b(out)
    t = targets(a, b)
    _dump(t, out / "m3_targets.json")
    return {"targets": t, "a": a, "b": b}


if __name__ == "__main__":
    r = run()
    print(json.dumps({k: v["status"] for k, v in r["targets"].items()}, indent=2))
