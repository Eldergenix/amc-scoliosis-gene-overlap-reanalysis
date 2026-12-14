"""M0 runner: harmonization -> covariates -> overlap, contrast and capture-recapture statistics.

Run with ``python -m amc_sc.m0``. Requires the cached sources listed in data/raw/MANIFEST.json.
"""
from __future__ import annotations

import json

import numpy as np
import pandas as pd

from . import PROCESSED, RAW, RESULTS
from . import annotations as AN
from . import covariates as C
from . import hygiene as H
from . import stats as S

OUT = RESULTS / "m0"
COVARS = ["z_log_cds", "z_log_pubmed", "z_tau", "z_loeuf"]
MIN_GENES_PER_TERM = 10

# Table 1 categories mapped to GO terms. Fixed before any contrast result was inspected.
# 'Proto-oncogenes' has no GO counterpart and is not tested.
TABLE1_TO_GO = {
    "Homeostasis": ["GO:0042592"],                       # homeostatic process
    "Cytoskeleton": ["GO:0005856"],                      # cytoskeleton
    "Extra Cellular Matrix": ["GO:0031012"],             # extracellular matrix
    "Signal Transduction": ["GO:0007165"],               # signal transduction
    "Enzyme": ["GO:0003824"],                            # catalytic activity
    "Transcription Factor/regulation": ["GO:0006355"],   # regulation of DNA-templated transcription
    "Mitochondria": ["GO:0005739"],                      # mitochondrion
    "Membrane Receptor/Ion Channel": ["GO:0004888", "GO:0005216"],  # TM signaling receptor / ion channel activity
    "Kinase": ["GO:0016301"],                            # kinase activity
    "Intracellular transport": ["GO:0046907"],           # intracellular transport
    "Structural": ["GO:0043292"],                        # contractile muscle fiber
}


def build_covariates(harm: pd.DataFrame) -> pd.DataFrame:
    pm = C.pubmed_counts()
    pm["entrez_id"] = pm["entrez_id"].astype(str)
    g2 = C.gnomad_constraint_v2()
    g4 = C.gnomad_constraint().rename(columns={"cds_length": "cds_length_v4", "LOEUF": "LOEUF_v4"})
    gx = C.gtex_expression()
    cov = (harm.merge(pm, on="entrez_id", how="left")
               .merge(g2[["ensembl_gene_id", "cds_length", "pLI", "LOEUF"]], on="ensembl_gene_id", how="left")
               .merge(g4[["ensembl_gene_id", "cds_length_v4", "LOEUF_v4"]], on="ensembl_gene_id", how="left")
               .merge(gx[["ensembl_gene_id", "gtex_tau", "gtex_max_log2tpm", "nms_log2tpm"]],
                      on="ensembl_gene_id", how="left"))
    cov["chrX"] = cov["location"].str.startswith("X")
    assert len(cov) == len(harm) and cov["hgnc_id"].is_unique
    return cov


def design(df: pd.DataFrame, cds="cds_length", loeuf="LOEUF", pubmed="pubmed_count") -> pd.DataFrame:
    """Complete-case design matrix with z-scored covariates (z-scores computed within df)."""
    d = df.dropna(subset=[cds, loeuf, pubmed, "gtex_tau"]).copy()
    raw = {"z_log_cds": np.log10(d[cds].astype(float)),
           "z_log_pubmed": np.log10(1 + d[pubmed].astype(float)),
           "z_tau": d["gtex_tau"].astype(float), "z_loeuf": d[loeuf].astype(float)}
    for k, v in raw.items():
        d[k] = (v - v.mean()) / v.std(ddof=0)
    d["const"] = 1.0
    return d


def contrast_one(d: pd.DataFrame, y: np.ndarray, x: np.ndarray) -> dict:
    """Naive and covariate-adjusted Firth log-odds for one binary category indicator."""
    out = {"n_genes": int(len(d)), "n_in_category": int(x.sum()),
           "n_cat_intersection": int((x * y).sum()), "n_cat_amc_only": int((x * (1 - y)).sum())}
    X0 = pd.DataFrame({"const": 1.0, "cat": x}, index=d.index)
    r0 = S.firth_logistic(X0, y, test=["cat"]).set_index("term").loc["cat"]
    X1 = d[["const"] + COVARS].assign(cat=x)
    r1 = S.firth_logistic(X1, y, test=["cat"]).set_index("term").loc["cat"]
    for tag, r in (("naive", r0), ("adj", r1)):
        out.update({f"log_or_{tag}": r["beta"], f"se_{tag}": r["se"],
                    f"or_{tag}": float(np.exp(r["beta"])),
                    f"or_{tag}_ci_low": float(np.exp(r["ci_low"])),
                    f"or_{tag}_ci_high": float(np.exp(r["ci_high"])), f"p_{tag}": r["p_plrt"]})
    return out


def run_contrast(cov: pd.DataFrame, go_long: pd.DataFrame, names: dict, ns: dict,
                 a_col="in_A", s_col="in_S", **design_kw) -> dict:
    d = design(cov[cov[a_col]], **design_kw)
    y = d[s_col].to_numpy(float)
    covmod = S.firth_logistic(d[["const"] + COVARS], y)
    go_a = go_long[go_long["hgnc_id"].isin(d["hgnc_id"])]
    members = go_a.groupby("go_id")["hgnc_id"].agg(set)
    ids = d["hgnc_id"].to_numpy()
    pres = []
    for cat, terms in TABLE1_TO_GO.items():
        genes = set().union(*(members.get(t, set()) for t in terms))
        x = np.isin(ids, list(genes)).astype(float)
        pres.append({"table1_category": cat, "go_terms": "|".join(terms),
                     "go_names": " | ".join(names[t] for t in terms), **contrast_one(d, y, x)})
    pres = pd.DataFrame(pres)
    pres["q_naive"], pres["q_adj"] = S.bh_fdr(pres["p_naive"]), S.bh_fdr(pres["p_adj"])
    scan = []
    sizes = members.map(len)
    keep = sizes[(sizes >= MIN_GENES_PER_TERM) & (sizes <= len(d) - MIN_GENES_PER_TERM)].index
    seen = {}
    for t in keep:
        key = frozenset(members[t])
        if key in seen:                      # identical gene sets are one test
            seen[key].append(t)
            continue
        seen[key] = [t]
    for key, terms in seen.items():
        x = np.isin(ids, list(key)).astype(float)
        t = min(terms, key=lambda z: len(members[z]))
        scan.append({"go_id": t, "go_name": names[t], "namespace": ns[t],
                     "identical_terms": "|".join(terms), **contrast_one(d, y, x)})
    scan = pd.DataFrame(scan)
    scan["q_naive"], scan["q_adj"] = S.bh_fdr(scan["p_naive"]), S.bh_fdr(scan["p_adj"])
    return {"design": d, "covariate_model": covmod, "prespecified": pres,
            "scan": scan.sort_values("p_adj").reset_index(drop=True)}


def overlap_table(harm: pd.DataFrame, raw: dict, n_pc_universe: int, n_all_universe: int,
                  disease_universe: set | None = None) -> pd.DataFrame:
    rows = []
    cv = raw["counts_verification"]

    def add(label, N, K, n, k):
        rows.append({"analysis": label, **S.hypergeom_overlap(N, K, n, k)})
    A, Sx = harm["in_A"], harm["in_S"]
    pc = harm["locus_group"] == "protein-coding gene"
    add("primary, protein-coding genes, HGNC protein-coding universe", n_pc_universe,
        int((Sx & pc).sum()), int((A & pc).sum()), int((A & Sx & pc).sum()))
    add("primary, all loci, all HGNC approved gene loci", n_all_universe,
        int(Sx.sum()), int(A.sum()), int((A & Sx).sum()))
    Ac, Sc = harm["in_A_conservative"], harm["in_S_conservative"]
    add("conservative (probable typos dropped), protein-coding", n_pc_universe,
        int((Sc & pc).sum()), int((Ac & pc).sum()), int((Ac & Sc & pc).sum()))
    for N in (19500, 22000):
        add(f"primary, all loci, N={N} (blueprint sensitivity)", N, int(Sx.sum()), int(A.sum()),
            int((A & Sx).sum()))
    add("as printed in the paper (908/444/227), N=19500", 19500, cv["scoliosis_total"],
        cv["amc_total"], cv["amc_sc_intersection"])
    if disease_universe is not None:
        inu = harm["hgnc_id"].isin(disease_universe)
        add("primary, restricted to curated disease genes (protein-coding with a GenCC record)",
            len(disease_universe), int((Sx & inu).sum()), int((A & inu).sum()),
            int((A & Sx & inu).sum()))
    return pd.DataFrame(rows)


def run() -> dict:
    OUT.mkdir(parents=True, exist_ok=True)
    raw = json.loads(H.RAW_JSON.read_text())
    hres = H.run()
    harm = hres["harmonized"]
    hg = pd.read_csv(H.HGNC_FILE, sep="\t", dtype=str, low_memory=False)
    hg = hg[hg["status"] == "Approved"]
    n_pc = int((hg["locus_group"] == "protein-coding gene").sum())
    n_all = int(hg["locus_group"].isin(H.GENE_LOCUS_GROUPS).sum())
    cov = build_covariates(harm)
    go_long, meta = AN.gene_go_matrix(hg)
    cov["go_annotated"] = cov["hgnc_id"].isin(set(go_long["hgnc_id"]))
    cov.to_parquet(PROCESSED / "gene_covariates.parquet", index=False)

    disease = set(hg.loc[(hg["locus_group"] == "protein-coding gene") & hg["gencc"].notna(), "hgnc_id"])
    ov = overlap_table(harm, raw, n_pc, n_all, disease)
    ov.to_csv(OUT / "overlap_enrichment.csv", index=False)

    f = raw["curation_funnel_and_capture_recapture"]["amc"]
    cr = {"validated_hpo_list": S.chapman(f["literature_combined"],
                                          f["literature_hpo_overlap"] + f["hpo_only_validated"],
                                          f["literature_hpo_overlap"]),
          "raw_hpo_list": S.chapman(f["literature_combined"], f["hpo_raw"], f["literature_hpo_overlap"]),
          "three_source_model": "not run: the input records list sizes and overlap counts only, "
                                "not per-gene membership of the literature and HPO lists, so a "
                                "third list cannot be cross-classified against them."}
    (OUT / "capture_recapture.json").write_text(json.dumps(cr, indent=2))

    names, ns = meta["names"], meta["namespace"]
    main = run_contrast(cov, go_long, names, ns)
    main["covariate_model"].to_csv(OUT / "contrast_covariate_model.csv", index=False)
    main["prespecified"].to_csv(OUT / "contrast_prespecified_categories.csv", index=False)
    main["scan"].to_csv(OUT / "contrast_go_scan.csv", index=False)
    sens = {
        "conservative_sets": run_contrast(cov, go_long, names, ns, a_col="in_A_conservative",
                                          s_col="in_S_conservative"),
        "raw_pubmed_count": run_contrast(cov, go_long, names, ns, pubmed="pubmed_count_raw"),
        "gnomad_v4_autosomes": run_contrast(cov, go_long, names, ns, cds="cds_length_v4",
                                            loeuf="LOEUF_v4"),
    }
    srows = []
    for tag, res in {"primary": main, **sens}.items():
        p = res["prespecified"].assign(analysis=tag)
        srows.append(p[["analysis", "table1_category", "n_genes", "n_in_category", "or_naive",
                        "or_adj", "or_adj_ci_low", "or_adj_ci_high", "p_adj", "q_adj"]])
    pd.concat(srows).to_csv(OUT / "contrast_prespecified_sensitivity.csv", index=False)
    scan = main["scan"]
    summary = {
        "hgnc_release_latest_date_modified": str(hg["date_modified"].dropna().max()),
        "go_version": meta["go_version"],
        "n_hgnc_protein_coding": n_pc, "n_hgnc_gene_loci": n_all,
        "partition_primary": harm["partition"].value_counts().to_dict(),
        "n_A": int(harm["in_A"].sum()), "n_S": int(harm["in_S"].sum()),
        "n_contrast_complete_cases": int(len(main["design"])),
        "n_go_terms_tested": int(len(scan)),
        "n_go_scan_q_adj_lt_0.05": int((scan["q_adj"] < 0.05).sum()),
        "n_go_scan_q_naive_lt_0.05": int((scan["q_naive"] < 0.05).sum()),
        "n_prespecified_q_adj_lt_0.05": int((main["prespecified"]["q_adj"] < 0.05).sum()),
    }
    (OUT / "m0_summary.json").write_text(json.dumps(summary, indent=2))
    return {"overlap": ov, "capture_recapture": cr, "main": main, "sens": sens, "summary": summary,
            "harmonized": harm, "cov": cov}


if __name__ == "__main__":
    r = run()
    print(json.dumps(r["summary"], indent=2))
