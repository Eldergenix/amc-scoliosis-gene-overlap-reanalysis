"""M10 runner: structural variants. Chromatin domains at the breakpoints of DECIPHER 260667 (chr5) and
262492 (chrX) under both build readings, annotation of the non-coding genes of the chr5 interval,
leave-locus-out network scoring (M1 method) and the ECM-BMP co-deletion test in independent chr5
deletions that include FBN2. Design: CHANGELOG_m10.md section 1 (logged before data were retrieved).

Run with ``python scripts/run_milestone.py m10``; with a warm cache no network access is made."""
from __future__ import annotations

import gzip
import json
import re

import numpy as np
import pandas as pd

from . import EXTERNAL, PROCESSED, RAW, RESULTS, SEED
from . import cnv as CNV
from . import covariates as COV
from . import hygiene as H
from . import m1 as M1
from . import mechanism as MECH
from . import sv_cases as C
from . import sv_domains as SD
from . import sv_sources as SV

OUT = RESULTS / "m10"
DESIGN_UTC = "2026-11-30T01:22:30Z"
TPM_EXPRESSED = 1.0
EVODEVO_FILTER = ("rows whose first field is the Ensembl gene ID of a gene in the M10 loci: the chr5 interval of patient 260667 (both readings, "
                  "results/m1/chr5_interval_gene_content.csv), the chrX interval of patient 262492 (both readings) and the genes in retained "
                  "segments of disrupted or flanking contact domains (7 cell types); the header line is not part of this extract")
CAVEATS = [
    "Phenotype terms in public copy-number records are incomplete: absence of a scoliosis term is not absence of scoliosis.",
    "Deletion size is confounded with gene content: exposed deletions must reach from FBN2 to at least P4HA2 (about 3.5 Mb apart).",
    "Intragenic FBN2 deletions may act as dominant-negative alleles (congenital contractural arachnodactyly), so the control group is heterogeneous.",
    "DECIPHER open-access records were not assessed (the site refuses automated clients and disallows the patient and search paths).",
    "Case reports that give cytobands only could not be assigned to a group under the pre-set rule and are not in the table.",
    "Scoliosis onset is age dependent; records of infants or fetuses can be negative because of age.",
]


def _js(path, obj):
    path.write_text(json.dumps(obj, indent=2, default=str) + "\n")


def _outer(maps):
    return min(m["mapped"]["start"] for m in maps), max(m["mapped"]["end"] for m in maps)


# ----------------------------------------------------------------------------- loci and domains
def load_loci() -> pd.DataFrame:
    """Both build readings of both DECIPHER deletions: breakpoints in GRCh37 (the build of the domain calls)
    and the deleted interval in GRCh38 (the build of the gene models)."""
    raw = json.loads((RAW / "latypova_2021_genes_raw.json").read_text())
    rows = []
    for pt in raw["decipher_cnv_analysis"]["patients"]:
        c, s, e = pt["chromosome"].replace("chr", ""), int(pt["start_position"]), int(pt["end_position_inferred"])
        d38 = _outer(SV.ensembl_map(c, s, e, "GRCh37", "GRCh38"))
        rows.append({"patient": pt["decipher_id"], "chrom": c, "reading": "GRCh37", "given_start": s, "given_end": e,
                     "bp37_left": s, "bp37_right": e, "del38_start": d38[0], "del38_end": d38[1]})
        left = _outer(SV.ensembl_map(c, s, s, "GRCh38", "GRCh37"))[0]
        right = _outer(SV.ensembl_map(c, e, e, "GRCh38", "GRCh37"))[0]
        rows.append({"patient": pt["decipher_id"], "chrom": c, "reading": "GRCh38", "given_start": s, "given_end": e,
                     "bp37_left": left, "bp37_right": right, "del38_start": s, "del38_end": e})
    return pd.DataFrame(rows)


def domain_analysis(loci: pd.DataFrame, domains: dict) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Breakpoint table, retained segments (with their GRCh38 limits) and the genes in them."""
    bps, segs, genes = [], [], []
    for L in loci.itertuples(index=False):
        key = {"patient": L.patient, "reading": L.reading}
        bps.append(SD.breakpoint_table(domains, L.chrom, L.bp37_left, L.bp37_right).assign(**key))
        sg = SD.retained_segments(domains, L.chrom, L.bp37_left, L.bp37_right).assign(**key, chrom=L.chrom)
        lim = []
        for r in sg.itertuples(index=False):
            mp = SV.ensembl_map(L.chrom, r.ret_start, r.ret_end, "GRCh37", "GRCh38")
            a, b = _outer(mp)
            lim.append((a, b, sum(m["original"]["end"] - m["original"]["start"] + 1 for m in mp) / (r.ret_end - r.ret_start + 1)))
        sg[["ret38_start", "ret38_end", "fraction_mapped"]] = pd.DataFrame(lim, index=sg.index)
        segs.append(sg)
        for r in sg.itertuples(index=False):
            g = SV.ensembl_overlap(L.chrom, int(r.ret38_start), int(r.ret38_end))
            if len(g):
                genes.append(g.assign(**key, side=r.side, cell=r.cell, context=r.context, kind=r.kind,
                                      overlaps_deletion=SD.flag_deleted(g, L.del38_start, L.del38_end)))
    first = ["patient", "reading"]
    bp = pd.concat(bps, ignore_index=True)
    sg = pd.concat(segs, ignore_index=True)
    gn = pd.concat(genes, ignore_index=True)
    return (bp[first + [c for c in bp.columns if c not in first]], sg[first + [c for c in sg.columns if c not in first]],
            gn[first + ["side", "cell", "context", "kind", "gene_id", "external_name", "biotype", "start", "end", "strand", "overlaps_deletion"]])


def summarize_genes(genes: pd.DataFrame) -> pd.DataFrame:
    """One row per patient, reading, side and gene: support across cell types and the primary cell type."""
    rows = []
    P = SV.PRIMARY_CELL
    for (pat, rd, side, gid), g in genes.groupby(["patient", "reading", "side", "gene_id"], sort=True):
        big = g[(g["context"] == "domain") & (g["kind"] == "largest")]
        small = g[(g["context"] == "domain") & (g["kind"] == "smallest")]
        gap = g[g["context"] == "gap"]
        pc = ("domain (largest and smallest)" if P in set(small["cell"]) else "domain (largest only)" if P in set(big["cell"])
              else "gap neighbour (exploratory)" if P in set(gap["cell"]) else "none")
        rows.append({"patient": pat, "reading": rd, "side": side, "gene_id": gid, "external_name": g["external_name"].iloc[0],
                     "biotype": g["biotype"].iloc[0], "start38": int(g["start"].iloc[0]), "end38": int(g["end"].iloc[0]),
                     "position": "spans the breakpoint (partly deleted)" if bool(g["overlaps_deletion"].iloc[0]) else "outside the deletion",
                     "n_cell_types_shared_domain": big["cell"].nunique(), "cell_types_shared_domain": ",".join(sorted(set(big["cell"]))),
                     "n_cell_types_smallest_domain": small["cell"].nunique(),
                     "n_cell_types_gap_neighbour": gap["cell"].nunique(), "primary_cell_type_context": pc})
    return pd.DataFrame(rows)


def chrx_content(loci: pd.DataFrame) -> pd.DataFrame:
    out = []
    for L in loci[loci["patient"] == "262492"].itertuples(index=False):
        out.append(SV.ensembl_overlap(L.chrom, L.del38_start, L.del38_end).assign(reading=L.reading))
    t = pd.concat(out, ignore_index=True)
    w = t.drop_duplicates("gene_id").drop(columns="reading").copy()
    for rd in ("GRCh37", "GRCh38"):
        w[f"in_{rd.lower()}_reading"] = w["gene_id"].isin(t.loc[t["reading"] == rd, "gene_id"])
    return w.sort_values(["start", "gene_id"]).reset_index(drop=True)


# ----------------------------------------------------------------------------- annotation
def evodevo_prenatal(ids: set[str]) -> tuple[pd.DataFrame, dict]:
    grp = MECH.evodevo_groups()
    ev = SV.evodevo_tpm(ids, "m10_loci", EVODEVO_FILTER)
    gcols = [c for c in ev.columns if c in set(grp["group"])]
    if len(gcols) != len(grp):
        raise RuntimeError("Evo-Devo assay groups in the TPM table do not match the configuration file")
    meta = grp.set_index("group").loc[gcols]
    pre = ev[gcols].apply(lambda col: col.map(MECH._median_value)).fillna(0.0).loc[:, meta["prenatal"].to_numpy()]
    am = pre.to_numpy().argmax(axis=1)
    pm = meta[meta["prenatal"]]
    t = pd.DataFrame({"gene_id": ev["GeneID"].to_numpy(), "prenatal_max_tpm": pre.max(axis=1).to_numpy(),
                      "prenatal_max_organ": pm["organ"].to_numpy()[am], "prenatal_max_stage": pm["stage"].to_numpy()[am]})
    info = {"assay_groups": len(gcols), "prenatal_assay_groups": int(meta["prenatal"].sum()), "organs": sorted(meta["organ"].unique()),
            "genes_requested": len(ids), "genes_with_row": int(t["gene_id"].nunique()), "expressed_threshold_tpm": TPM_EXPRESSED,
            "note": "no skeletal muscle, bone, cartilage or spinal tissue in this series"}
    return t.drop_duplicates("gene_id"), info


def add_expression(t: pd.DataFrame, ev: pd.DataFrame) -> pd.DataFrame:
    t = t.merge(ev, on="gene_id", how="left")
    t["fetal_expression"] = np.where(t["prenatal_max_tpm"].isna(), "not assessed (no row in Evo-Devo table)",
                                     np.where(t["prenatal_max_tpm"] >= TPM_EXPRESSED, "fetal expressed (>= 1 TPM)",
                                              "below 1 TPM in all prenatal groups"))
    return t


def clingen_table(genes: pd.DataFrame, hg: pd.DataFrame) -> pd.DataFrame:
    """ClinGen dosage scores for locus genes, joined by Entrez ID (from the HGNC ID)."""
    cg = SV.clingen_gene_dosage()
    cg["Gene ID"] = cg["Gene ID"].astype(str)
    ent = hg.dropna(subset=["entrez_id"]).drop_duplicates("hgnc_id").set_index("hgnc_id")["entrez_id"].astype(str).str.replace(r"\.0$", "", regex=True)
    t = genes.copy()
    t["entrez_id"] = t["hgnc_id"].map(ent)
    keep = ["Gene ID", "Haploinsufficiency Score", "Haploinsufficiency Description", "Triplosensitivity Score",
            "Triplosensitivity Description", "Date Last Evaluated"]
    t = t.merge(cg[keep], left_on="entrez_id", right_on="Gene ID", how="left").drop(columns="Gene ID")
    t["clingen_dosage"] = np.where(t["entrez_id"].isna(), "not assessed (no HGNC / Entrez ID)",
                                   np.where(t["Date Last Evaluated"].isna(), "not curated by ClinGen", "curated"))
    return t


# ----------------------------------------------------------------------------- network scoring
def llo_scores(nodes, ops, d, params, locus_nodes, rng) -> tuple[pd.DataFrame, dict]:
    """M1 leave-locus-out scores and composite for every network gene (as m1.chr5_dissection)."""
    pos_all = np.where(nodes["partition"] == "amc_sc_intersection")[0]
    neg_all = np.where(nodes["partition"] == "amc_only")[0]
    pos, neg = np.setdiff1d(pos_all, locus_nodes), np.setdiff1d(neg_all, locus_nodes)
    llo = M1.diffusion_scores(ops, d, pos, neg, params, rng)
    cons = COV.gnomad_constraint_v2().drop_duplicates("ensembl_gene_id")
    loeuf = nodes["ensembl_gene_id"].map(cons.set_index("ensembl_gene_id")["LOEUF"])
    comp = pd.DataFrame({"ns_rwr": CNV.normal_score(llo["rwr_z"], llo["rwr_z"]),
                         "ns_contrast": CNV.normal_score(llo["contrast_z"], llo["contrast_z"]),
                         "ns_dosage": CNV.normal_score(-loeuf, -loeuf),
                         "ns_expression": CNV.normal_score(nodes["e_nms"], nodes["e_nms"])})
    comp["composite"] = comp.mean(axis=1, skipna=False)
    seed = np.zeros(len(nodes), bool)
    seed[pos] = True
    ref = np.sort(comp.loc[~seed, "composite"].dropna().to_numpy())
    v = comp["composite"].to_numpy()
    pct = (np.searchsorted(ref, v, side="left") + np.searchsorted(ref, v, side="right")) / 2 / len(ref)
    comp["composite_percentile_among_nonseed"] = np.where(np.isnan(v), np.nan, pct)
    out = pd.concat([llo[["rwr_z", "rwr_p_emp", "contrast_z", "contrast_p_emp", "n_seed_neighbors"]], comp], axis=1)
    out["LOEUF"] = loeuf.to_numpy()
    info = {"positive_seeds_removed": nodes.loc[np.intersect1d(pos_all, locus_nodes), "symbol"].tolist(),
            "negative_seeds_removed": nodes.loc[np.intersect1d(neg_all, locus_nodes), "symbol"].tolist(),
            "n_positive_seeds": int(len(pos)), "n_negative_seeds": int(len(neg)), "n_locus_network_genes": int(len(locus_nodes))}
    return out, info


def score_table(genes: pd.DataFrame, scores: pd.DataFrame, nodes: pd.DataFrame) -> pd.DataFrame:
    """Attach scores to a gene table that has a ``node`` column (NaN = gene absent from the network)."""
    t = genes.copy()
    has = t["node"].notna()
    idx = t.loc[has, "node"].astype(int).to_numpy()
    t["network"] = np.where(has, "scored", "not assessed (gene absent from the network)")
    for c in ("symbol", "partition", "degree"):
        t[c] = None
        t.loc[has, c] = nodes.loc[idx, c].to_numpy()
    for c in scores.columns:
        t[c] = np.nan
        t.loc[has, c] = scores.loc[idx, c].to_numpy()
    return t


# ----------------------------------------------------------------------------- primary test
def gene_spans(hg: pd.DataFrame) -> tuple[dict, dict, dict]:
    ids = {s: hg.loc[hg["symbol"] == s, "ensembl_gene_id"].iloc[0] for s in (C.ANCHOR, *C.CLUSTER)}
    gn = pd.read_csv(EXTERNAL / "gnomad/gnomad.v2.1.1.lof_metrics.by_gene.txt.bgz", sep="\t", compression="gzip",
                     usecols=["gene_id", "start_position", "end_position"], low_memory=False).drop_duplicates("gene_id").set_index("gene_id")
    s37 = {s: (int(gn.loc[e, "start_position"]), int(gn.loc[e, "end_position"])) for s, e in ids.items()}
    s38 = {}
    for s, e in ids.items():
        js = SV.ensembl_lookup(e)
        s38[s] = (int(js["start"]), int(js["end"]))
    return ids, s37, s38


def clinvar_records(s37: dict, s38: dict, full: bool = False) -> tuple[pd.DataFrame, dict]:
    """ClinVar chr5 records with coordinates, gene content and the first exclusion rule that applies."""
    rec = C.one_row_per_variation(SV.clinvar_extract(), "5")
    rows = []
    for r in rec.itertuples(index=False):
        start, end, build = int(r.Start), int(r.Stop), r.Assembly
        if build == "NCBI36":
            if r.Type not in C.LOSS_TYPES:
                rows.append({"VariationID": r.VariationID, "evaluated": False})
                continue
            start, end = _outer(SV.ensembl_map("5", start, end, "NCBI36", "GRCh38"))      # deviation D4
            build = "GRCh38 (NCBI36 coordinates mapped by Ensembl)"
        sp = s37 if build == "GRCh37" else s38
        gc = C.gene_content(start, end, sp, full)
        rows.append({"VariationID": r.VariationID, "evaluated": True, "eval_build": build, "eval_start": start, "eval_end": end,
                     **{f"del_{g}": v for g, v in gc.items()},
                     "exclusion": C.exclusion_reason(r.Type, int(r.Stop) - int(r.Start) + 1, r.OriginSimple, gc[C.ANCHOR])})
    t = rec[["VariationID", "Type", "Name", "Assembly", "Start", "Stop", "length", "OriginSimple", "ClinicalSignificance",
             "NumberSubmitters", "nsv/esv (dbVar)"]].merge(pd.DataFrame(rows), on="VariationID")
    counts = {"chr5_records_ge_1kb": int(len(t)), "not_evaluated_ncbi36_only_non_deletions": int((~t["evaluated"]).sum())}
    return t[t["evaluated"]].drop(columns="evaluated").reset_index(drop=True), counts


def _to_grch37(build: str, start: int, end: int, given37: tuple[int, int] | None, ncbi36: tuple[int, int] | None):
    if given37 is not None:
        return given37
    if ncbi36 is not None:
        return _outer(SV.ensembl_map("5", ncbi36[0], ncbi36[1], "NCBI36", "GRCh37"))
    return _outer(SV.ensembl_map("5", start, end, "GRCh38", "GRCh37"))


def literature_cases(s37: dict, s38: dict, full: bool = False) -> pd.DataFrame:
    """Curated case reports (data/processed/m10_literature_cases_curated.csv), each verified against the cached full text."""
    cur = pd.read_csv(PROCESSED / "m10_literature_cases_curated.csv", dtype={"pmid": str, "chrom": str})
    rows = []
    for r in cur.itertuples(index=False):
        body = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", SV.epmc_fulltext(r.pmcid))).replace("\u2010", "-")
        for field in ("coordinate_text", "build_text", "scoliosis_evidence_text"):
            if str(getattr(r, field)) not in body:
                raise RuntimeError(f"{r.record_id}: curated {field} not found in the cached full text")
        sp = s37 if r.build == "GRCh37" else s38
        gc = C.gene_content(int(r.start), int(r.end), sp, full)
        s, e = (int(r.start), int(r.end)) if r.build == "GRCh37" else _outer(SV.ensembl_map(r.chrom, int(r.start), int(r.end), "GRCh38", "GRCh37"))
        length = int(r.end) - int(r.start) + 1
        rows.append({"record_id": r.record_id, "source": "literature (Europe PMC)", "type": "Deletion", "eval_build": r.build,
                     "eval_start": int(r.start), "eval_end": int(r.end), "start37": s, "end37": e, "length": length,
                     **{f"del_{g}": v for g, v in gc.items()}, "exclusion": C.exclusion_reason("Deletion", length, "germline", gc[C.ANCHOR]),
                     "status": "scoliosis" if bool(r.proband_scoliosis) else "no_scoliosis_term",
                     "informative_terms": r.phenotype_terms, "scoliosis_terms": "Scoliosis" if bool(r.proband_scoliosis) else "",
                     "other_conditions": "", "submitters": "", "pmids": r.pmid, "clinical_significance": ""})
    return pd.DataFrame(rows)


def assemble_cases(s37: dict, s38: dict, scol: set[str], full: bool = False) -> dict:
    """Eligible records from ClinVar and the literature, index patient removed, merged into independent units."""
    cv, counts = clinvar_records(s37, s38, full)
    anchor = cv[cv[f"del_{C.ANCHOR}"]]
    el = cv[cv["exclusion"] == ""].copy()
    xml = SV.clinvar_vcv_xml(el["VariationID"].tolist())
    rows = []
    for r in el.itertuples(index=False):
        terms = C.trait_terms(xml[r.VariationID])
        g37 = (int(r.Start), int(r.Stop)) if r.Assembly == "GRCh37" else None
        n36 = (int(r.Start), int(r.Stop)) if r.Assembly == "NCBI36" else None
        s, e = _to_grch37(r.eval_build, r.eval_start, r.eval_end, g37, n36)
        rows.append({"record_id": f"ClinVar:{r.VariationID}", "source": "ClinVar", "type": r.Type, "eval_build": r.eval_build,
                     "eval_start": int(r.eval_start), "eval_end": int(r.eval_end), "start37": int(s), "end37": int(e), "length": int(r.length),
                     **{f"del_{g}": bool(getattr(r, f"del_{g}")) for g in (C.ANCHOR, *C.CLUSTER)}, "exclusion": "",
                     **C.read_phenotype(terms, scol),
                     "other_conditions": "; ".join(dict.fromkeys(t["name"] for t in terms if t["trait_type"] != "Finding" and t["name"])),
                     **C.record_meta(xml[r.VariationID]), "clinical_significance": r.ClinicalSignificance})
    lit = literature_cases(s37, s38, full)
    rec = pd.concat([pd.DataFrame(rows), lit[lit["exclusion"] == ""]], ignore_index=True)
    rec["exposed"] = rec[[f"del_{g}" for g in C.CLUSTER]].any(axis=1)
    rec["index_patient"] = [C.is_index_patient(a, b) or C.is_index_patient(c, d) or C.INDEX_PMID in str(p).split("|") and src != "ClinVar"
                            for a, b, c, d, p, src in zip(rec["start37"], rec["end37"], rec["eval_start"], rec["eval_end"], rec["pmids"], rec["source"])]
    keep = rec[~rec["index_patient"]].reset_index(drop=True)
    cv_pm = {i: set(str(p).split("|")) for i, p in zip(keep.index, keep["pmids"]) if keep.loc[i, "source"] == "ClinVar"}
    links = [(i, j) for j in keep.index[keep["source"] != "ClinVar"] for i, pm in cv_pm.items() if str(keep.loc[j, "pmids"]) in pm]
    keep["unit"] = C.cluster_units(keep["start37"], keep["end37"], C.DEDUP_TOL, links)
    units = C.merge_units(keep)
    counts.update({"records_overlapping_anchor": int(len(anchor)),
                   "excluded_by_rule": {k: int(v) for k, v in anchor.loc[anchor["exclusion"] != "", "exclusion"].value_counts().sort_index().items()},
                   "eligible_clinvar_records": int(len(el)), "eligible_literature_cases": int((lit["exclusion"] == "").sum()),
                   "index_patient_records_removed": int(rec["index_patient"].sum()), "independent_units": int(len(units)),
                   "units_merged_from_several_records": units.loc[units["n_records"] > 1, "record_ids"].tolist()})
    return {"records": keep, "units": units, "counts": counts}


def literature_screening() -> tuple[pd.DataFrame, dict]:
    """Every Europe PMC hit of the two fixed queries with the curated screening decision."""
    dec = pd.read_csv(PROCESSED / "m10_epmc_screening_decisions.csv", dtype=str, keep_default_na=False).set_index("epmc_id")
    rows, n = {}, {}
    for tag, q in SV_QUERIES.items():
        hits = SV.epmc_search(q, tag)
        n[tag] = len(hits)
        for h in hits:
            k = f"{h['source']}:{h['id']}"
            if k not in dec.index:
                raise RuntimeError(f"Europe PMC record {k} has no screening decision")
            r = rows.setdefault(k, {"epmc_id": k, "pmid": h.get("pmid") or "", "pmcid": h.get("pmcid") or "", "year": h.get("pubYear") or "",
                                    "title": re.sub(r"<[^>]+>", "", h.get("title") or "").strip(), "queries": [],
                                    "decision": dec.loc[k, "decision"], "reason": dec.loc[k, "reason"], "full_text": dec.loc[k, "full_text"]})
            r["queries"].append(tag)
    t = pd.DataFrame(rows.values())
    t["queries"] = t["queries"].map("|".join)
    t = t.sort_values(["year", "epmc_id"]).reset_index(drop=True)
    info = {"queries": SV_QUERIES, "hits_per_query": n, "unique_records": int(len(t)),
            "decisions": {k: int(v) for k, v in t["decision"].value_counts().sort_index().items()},
            "full_text": {k: int(v) for k, v in t["full_text"].str.split(": ").str[-1].value_counts().sort_index().items()}}
    return t, info


SV_QUERIES = {
    "q1_fbn2": ('(FBN2 OR "fibrillin-2" OR "fibrillin 2") AND (microdeletion OR "whole gene deletion" OR "contiguous gene" OR '
                '"interstitial deletion") AND HAS_ABSTRACT:y'),
    "q2_5q23": ('("5q23" OR "5q23.2" OR "5q23.3" OR "5q22" OR "5q31.1") AND ("interstitial deletion" OR microdeletion) AND '
                '("chromosome 5" OR 5q) AND HAS_ABSTRACT:y'),
}


def secondary(base: dict, alt: dict) -> dict:
    """Secondary analyses of design 1.6 (items 1-5). All p-values uncorrected."""
    u = base["units"]
    out = {"label": "secondary / exploratory; p-values uncorrected"}
    tab = C.two_by_two(u, missing_as_negative=True)
    s1 = {"table": tab, "n_exposed": tab["a"] + tab["b"], "n_control": tab["c"] + tab["d"]}
    if min(s1["n_exposed"], s1["n_control"]) >= C.MIN_PER_GROUP:
        s1.update(C.fisher_one_sided(**tab), risk_difference=C.newcombe_rd(**tab))
    else:
        s1["test"] = "not assessable (fewer than 5 per group)"
    out["1_missing_phenotype_counted_as_negative"] = s1
    ua = alt["units"]
    out["2_full_containment_definition"] = {"counts": alt["counts"], "primary_rule": C.primary_test(C.two_by_two(ua)),
                                            "units_by_group": {"exposed": int(ua["exposed"].sum()), "control": int((~ua["exposed"]).sum())}}
    r = base["records"]
    first = r.drop_duplicates("unit")
    out["3_units_by_codeleted_gene"] = {
        g: {"units": int(first[f"del_{g}"].sum()),
            "units_with_informative_phenotype": int((first[f"del_{g}"] & first["unit"].map(u.set_index("unit")["status"]).ne("no_phenotype_data")).sum()),
            "units_with_scoliosis": int((first[f"del_{g}"] & first["unit"].map(u.set_index("unit")["status"]).eq("scoliosis")).sum())}
        for g in C.CLUSTER}
    size = {}
    for name, g in (("exposed", u[u["exposed"]]), ("control", u[~u["exposed"]])):
        size[name] = {"n": int(len(g)), "median_bp": float(g["length"].median()), "min_bp": int(g["length"].min()), "max_bp": int(g["length"].max())}
        inf = g[g["status"] != "no_phenotype_data"]
        size[name]["informative"] = {"n": int(len(inf)), "median_bp": float(inf["length"].median()) if len(inf) else None}
    n_inf = int((u["status"] != "no_phenotype_data").sum())
    out["4_deletion_size_by_group"] = {**size, "firth_regression": f"not run: {n_inf} informative units, fewer than the 20 fixed in the design"}
    out["5_excluded_records"] = base["counts"]
    return out


# ----------------------------------------------------------------------------- runner
def run() -> dict:
    OUT.mkdir(parents=True, exist_ok=True)
    hg = H.load_hgnc()
    ens2h = hg.dropna(subset=["ensembl_gene_id"]).drop_duplicates("ensembl_gene_id").set_index("ensembl_gene_id")
    loci = load_loci()
    domains = {c: SV.rao_domains(c) for c in SV.RAO_FILES}
    bp, segs, genes = domain_analysis(loci, domains)
    summ = summarize_genes(genes)
    xc = chrx_content(loci)
    content = pd.read_csv(RESULTS / "m1/chr5_interval_gene_content.csv")

    # ---- expression and dosage annotation
    ids = set(content["gene_id"]) | set(genes["gene_id"]) | set(xc["gene_id"])
    ev, ev_info = evodevo_prenatal(ids)
    for t in (summ, xc):
        t["hgnc_id"] = t["gene_id"].map(ens2h["hgnc_id"])
        t["approved_symbol"] = t["gene_id"].map(ens2h["symbol"])
    ann = add_expression(content.drop(columns="node"), ev)
    ann["locus_type"] = ann["hgnc_id"].map(hg.drop_duplicates("hgnc_id").set_index("hgnc_id")["locus_type"])
    ann["scored_in_m1"] = (content["biotype"] == "protein_coding") & content["node"].notna()
    ann["class"] = np.where(ann["biotype"] != "protein_coding", "non-coding",
                            np.where(ann["scored_in_m1"], "protein-coding, scored in M1", "protein-coding, not scored in M1"))
    summ = add_expression(summ, ev)
    xc = add_expression(xc, ev)
    allg = pd.concat([ann[["gene_id", "hgnc_id", "external_name", "biotype"]].assign(locus="chr5 interval (260667)"),
                      summ.loc[summ["patient"] == "260667", ["gene_id", "hgnc_id", "external_name", "biotype"]].assign(locus="chr5 flank (260667)"),
                      xc[["gene_id", "hgnc_id", "external_name", "biotype"]].assign(locus="chrX interval (262492)"),
                      summ.loc[summ["patient"] == "262492", ["gene_id", "hgnc_id", "external_name", "biotype"]].assign(locus="chrX flank (262492)")])
    cg = clingen_table(allg.drop_duplicates("gene_id").reset_index(drop=True), hg)
    nc = ann[ann["biotype"] != "protein_coding"]
    nc_sum = (nc[nc["in_grch37_reading"]].groupby(["biotype", "fetal_expression"]).size().rename("n_genes_grch37_reading").reset_index()
              .merge(nc[nc["in_grch38_reading"]].groupby(["biotype", "fetal_expression"]).size().rename("n_genes_grch38_reading").reset_index(),
                     on=["biotype", "fetal_expression"], how="outer").fillna(0).sort_values(["biotype", "fetal_expression"]))
    nc_sum[["n_genes_grch37_reading", "n_genes_grch38_reading"]] = nc_sum[["n_genes_grch37_reading", "n_genes_grch38_reading"]].astype(int)

    # ---- leave-locus-out scoring (M1 method)
    nodes, ops, d = M1.load_ops(M1.PRIMARY)
    params = json.loads((RESULTS / "m1/m1_params.json").read_text())
    h2n = pd.Series(np.arange(len(nodes)), index=nodes["hgnc_id"])
    prim = summ[summ["primary_cell_type_context"] != "none"]
    xl = pd.concat([xc[["gene_id", "external_name", "biotype", "hgnc_id", "in_grch37_reading", "in_grch38_reading"]].assign(in_deletion=True),
                    prim.loc[prim["patient"] == "262492", ["gene_id", "external_name", "biotype", "hgnc_id"]].assign(in_deletion=False)])
    xl = xl.drop_duplicates("gene_id").sort_values("gene_id").reset_index(drop=True)
    for c in ("in_grch37_reading", "in_grch38_reading"):
        xl[c] = xl[c].eq(True)
    xl["node"] = xl["hgnc_id"].map(h2n)
    sx, info_x = llo_scores(nodes, ops, d, params, xl["node"].dropna().astype(int).to_numpy(), np.random.default_rng(SEED + 10))
    tx = score_table(xl, sx, nodes).drop(columns="node")
    m1_locus = content.loc[(content["biotype"] == "protein_coding") & content["node"].notna(), "node"].astype(int).to_numpy()
    fl = prim.loc[(prim["patient"] == "260667") & (prim["position"] == "outside the deletion"), ["gene_id", "external_name", "biotype", "hgnc_id"]]
    fl = fl.drop_duplicates("gene_id").assign(role="outside gene sharing a disrupted domain or gap neighbour (primary cell type)")
    ref = pd.DataFrame({"gene_id": [ens2h.index[ens2h["symbol"] == s][0] for s in (C.ANCHOR, *C.CLUSTER)]})
    ref = ref.assign(external_name=ref["gene_id"].map(ens2h["symbol"]), biotype="protein_coding", hgnc_id=ref["gene_id"].map(ens2h["hgnc_id"]),
                     role="reference: ECM-BMP gene of the primary test")
    f5 = pd.concat([fl, ref[~ref["gene_id"].isin(fl["gene_id"])]]).sort_values(["role", "gene_id"]).reset_index(drop=True)
    f5["node"] = f5["hgnc_id"].map(h2n)
    out_nodes = f5.loc[f5["role"].str.startswith("outside") & f5["node"].notna(), "node"].astype(int).to_numpy()
    s5, info_5 = llo_scores(nodes, ops, d, params, np.union1d(m1_locus, out_nodes), np.random.default_rng(SEED + 11))
    t5 = score_table(f5, s5, nodes)
    t5["in_m1_locus"] = t5["node"].isin(m1_locus)
    t5 = t5.drop(columns="node")

    # ---- primary test
    ids4, s37, s38 = gene_spans(hg)
    scol = C.hpo_descendants(C.SCOLIOSIS_ROOT, EXTERNAL / "hpo/hp.obo")
    base = assemble_cases(s37, s38, scol)
    alt = assemble_cases(s37, s38, scol, full=True)
    tab = C.two_by_two(base["units"])
    pt = C.primary_test(tab)
    screen, screen_info = literature_screening()
    u = base["units"]
    group_counts = (u.assign(group=np.where(u["exposed"], "exposed (FBN2 + SMAD5, TGFBI or P4HA2)", "control (FBN2 alone)"))
                    .groupby(["group", "status"]).size().unstack(fill_value=0)
                    .reindex(columns=["scoliosis", "no_scoliosis_term", "no_phenotype_data"], fill_value=0))
    group_counts["informative_total"] = group_counts["scoliosis"] + group_counts["no_scoliosis_term"]
    primary = {
        "step": "M10", "question": "Does the chr5 deletion of DECIPHER patient 260667 act through position effects or non-coding genes, "
                                   "and what does the same analysis say about the chrX deletion of patient 262492?",
        "primary_test": ("ECM-BMP dosage cluster: in independent chr5 deletions that include FBN2 (patient 260667 excluded), scoliosis is more "
                         "frequent when SMAD5, TGFBI or P4HA2 is co-deleted than when none of them is. Fisher exact test, one-sided "
                         "(odds of scoliosis higher in the co-deleted group); effect = conditional maximum-likelihood odds ratio."),
        "direction": "one-sided: odds ratio > 1 (scoliosis more frequent with co-deletion)",
        "design_logged_utc": DESIGN_UTC,
        "n_total": pt["n_exposed_informative"] + pt["n_control_informative"],
        "n_by_group": {"exposed_informative": pt["n_exposed_informative"], "control_informative": pt["n_control_informative"],
                       "exposed_all_units": int(u["exposed"].sum()), "control_all_units": int((~u["exposed"]).sum())},
        "table": {"exposed_scoliosis": tab["a"], "exposed_no_scoliosis_term": tab["b"], "control_scoliosis": tab["c"], "control_no_scoliosis_term": tab["d"]},
        "effect_name": "conditional maximum-likelihood odds ratio (exposed vs control)", "effect": pt["effect"], "ci95": pt["ci95"],
        "p_value": pt["p_value"], "outcome": pt["outcome"], "reason_if_not_assessable": pt["reason_if_not_assessable"],
        "min_per_group": C.MIN_PER_GROUP, "covariate_adjusted": False,
        "sources": {"ClinVar": "assessed (variant_summary extract and record XML)",
                    "DECIPHER open access": "not assessed (site refuses automated clients; robots.txt disallows patient and search paths)",
                    "published case reports": f"assessed through Europe PMC: {screen_info['unique_records']} records screened, "
                                              f"{screen_info['decisions'].get('included', 0)} case admitted"},
        "caveats": CAVEATS,
    }

    # ---- summary
    def span_note(g, pos37, pos38):
        return {"breakpoint_grch38": pos38, "ensembl_span_grch38": list(s38[g]), "inside_current_ensembl_span": bool(s38[g][0] <= pos38 <= s38[g][1]),
                "breakpoint_grch37": pos37, "gnomad_v2_span_grch37": list(s37[g]), "inside_gnomad_v2_span": bool(s37[g][0] <= pos37 <= s37[g][1])}
    L5 = loci[(loci["patient"] == "260667") & (loci["reading"] == "GRCh38")].iloc[0]
    zc = "ENSG00000126970"
    summary = {
        "loci": json.loads(loci.to_json(orient="records")),
        "domain_source": {"dataset": "Rao et al. 2014, GEO GSE63525, Arrowhead contact domains (b37)", "cell_types": sorted(domains),
                          "primary_cell_type": SV.PRIMARY_CELL + " (fetal lung fibroblast; not fetal muscle, cartilage or bone)",
                          "n_domains": {c: int(len(v)) for c, v in sorted(domains.items())}, "gap_neighbour_cap_bp": SD.GAP_CAP},
        "build_of_patient_262492": {
            "listed_gene": "ZC4H2 (" + zc + ")",
            "zc4h2_in_deletion_grch37_reading": bool(xc.loc[xc["gene_id"] == zc, "in_grch37_reading"].any()),
            "zc4h2_in_deletion_grch38_reading": bool(xc.loc[xc["gene_id"] == zc, "in_grch38_reading"].any()),
            "protein_coding_genes_grch37_reading": sorted(xc.loc[xc["in_grch37_reading"] & (xc["biotype"] == "protein_coding"), "external_name"]),
            "protein_coding_genes_grch38_reading": sorted(xc.loc[xc["in_grch38_reading"] & (xc["biotype"] == "protein_coding"), "external_name"])},
        "chr5_grch38_reading_right_breakpoint_vs_TGFBI": span_note("TGFBI", int(L5.bp37_right), int(L5.del38_end)),
        "chr5_noncoding_genes": {"grch37_reading": int((nc["in_grch37_reading"]).sum()), "grch38_reading": int((nc["in_grch38_reading"]).sum()),
                                 "fetal_expression_grch37_reading": {k: int(v) for k, v in nc.loc[nc["in_grch37_reading"], "fetal_expression"].value_counts().sort_index().items()}},
        "chr5_protein_coding_not_scored_in_m1": {k: int(v) for k, v in ann.loc[(ann["class"] == "protein-coding, not scored in M1") & ann["in_grch37_reading"], "fetal_expression"].value_counts().sort_index().items()},
        "evodevo": ev_info,
        "clingen": {"file_header": SV.clingen_gene_dosage().attrs["file_header"][:3], "by_status": {k: int(v) for k, v in cg["clingen_dosage"].value_counts().sort_index().items()}},
        "scoring": {"method": "amc_sc.m1.diffusion_scores, network " + M1.PRIMARY, "params": params, "B_perm": M1.B_PERM,
                    "chrX": {**info_x, "rng": "default_rng(SEED + 10)"}, "chr5_flank": {**info_5, "rng": "default_rng(SEED + 11)"}},
        "literature": screen_info,
    }

    # ---- write
    bp.to_csv(OUT / "breakpoint_domains.csv", index=False)
    segs.to_csv(OUT / "retained_domain_segments.csv", index=False)
    genes.to_csv(OUT / "domain_genes_by_cell_type.csv", index=False)
    summ.merge(cg[["gene_id", "clingen_dosage", "Haploinsufficiency Score", "Triplosensitivity Score"]], on="gene_id", how="left") \
        .to_csv(OUT / "breakpoint_domain_genes.csv", index=False)
    xc.to_csv(OUT / "chrX_interval_gene_content.csv", index=False)
    ann.to_csv(OUT / "chr5_interval_gene_annotation.csv", index=False)
    nc_sum.to_csv(OUT / "chr5_noncoding_summary.csv", index=False)
    cg.to_csv(OUT / "clingen_dosage_locus_genes.csv", index=False)
    tx.to_csv(OUT / "chrX_leave_locus_out_scores.csv", index=False)
    t5.to_csv(OUT / "chr5_flank_leave_locus_out_scores.csv", index=False)
    base["records"].to_csv(OUT / "chr5_fbn2_deletion_records.csv", index=False)
    u.to_csv(OUT / "chr5_fbn2_deletion_units.csv", index=False)
    group_counts.reset_index().to_csv(OUT / "primary_2x2_counts.csv", index=False)
    screen.to_csv(OUT / "literature_screening.csv", index=False)
    _js(OUT / "m10_secondary.json", secondary(base, alt))
    _js(OUT / "m10_summary.json", summary)
    _js(OUT / "m10_primary_test.json", primary)
    return {"primary": primary, "summary": summary, "units": u, "genes": summ, "chrX_scores": tx, "chr5_scores": t5}


if __name__ == "__main__":
    print(json.dumps(run()["primary"], indent=2))
