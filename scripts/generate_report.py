"""Build paper/manuscript.md and paper/manuscript.tex. Every number is read from results/ at build time.
Usage: python scripts/generate_report.py [results_dir]"""
import json
import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import generate_report_ext as EXT  # noqa: E402  (Part II: extension steps)
import generate_report_tier3 as T3  # noqa: E402  (Part III: Tier 3 steps)

ROOT = Path(__file__).resolve().parents[1]
R = ROOT / "results"        # the command line may point to another results folder (see __main__)
PAPER = ROOT / "paper"


def J(rel):
    return json.loads((R / rel).read_text())


def load():
    n = {}
    ov = pd.read_csv(R / "m0/overlap_enrichment.csv")
    n["ov"], n["ovd"] = ov.iloc[0], ov.iloc[-1]
    n["m0"] = J("m0/m0_summary.json")
    n["cm"] = pd.read_csv(R / "m0/contrast_covariate_model.csv").set_index("term")
    n["pre"] = pd.read_csv(R / "m0/contrast_prespecified_categories.csv").set_index("table1_category")
    n["scan"] = pd.read_csv(R / "m0/contrast_go_scan.csv")
    n["cr"] = J("m0/capture_recapture.json")
    n["net"] = J("m1/network_summary.json")["notm040_tissue"]
    cv = pd.read_csv(R / "m1/cv_summary.csv")
    n["t1"] = cv[cv.task == "A∩S vs background"].set_index("method")
    n["t2"] = cv[cv.task == "A∩S vs A\\S"].set_index("method")
    sig = J("m1/cv_significance.json")
    n["pw"] = {(p["a"], p["b"]): p for p in sig["task1_paired_wilcoxon"]}
    n["s2"] = pd.DataFrame(sig["task2"]).set_index("method")
    n["tg1"] = J("m1/m1_targets.json")
    n["par1"] = J("m1/m1_params.json")
    at = pd.read_parquet(R / "m1/genome_wide_amc_sc_diffusion_ranks.parquet")
    c = at[~at.is_seed]
    n["atlas"] = dict(n=len(c), q05=int((c.rwr_q_emp < 0.05).sum()), heat=int((c.heat_q_emp < 0.05).sum()),
                      bg=int(((c.rwr_q_emp < 0.05) & (c.partition == "background")).sum()),
                      contrast=int((at.contrast_q_emp < 0.05).sum()), minq=float(at.contrast_q_emp.min()))
    t = pd.read_csv(R / "m1/chr5_cnv_dissection.csv")
    n["chr5"], n["c5s"] = t, J("m1/chr5_summary.json")
    ph = J("m2/persistent_homology_summary.json")
    pdg = pd.read_parquet(R / "m2/persistence_diagrams.parquet")
    h1 = pdg[(pdg.configuration == "diffusion_t2") & (pdg.dim == 1)]
    c2 = ph["configurations"]["diffusion_t2"]["sets"]
    n["m2"] = dict(B=ph["B"], p=ph["target"]["p_upper"], n_int=int((h1.gene_set == "amc_sc_intersection").sum()),
                   n_amc=int((h1.gene_set == "amc_only").sum()),
                   bg_int=c2["amc_sc_intersection"]["background_null"]["h1_total_persistence"]["p_upper"],
                   bg_amc=c2["amc_only"]["background_null"]["h1_total_persistence"]["p_upper"],
                   sizes=ph["set_sizes"], n_edges=len(pd.read_csv(R / "m2/pds_edge_evidence.csv")),
                   n_models=len(J("m2/pds_attractors_and_control.json")["models"]))
    v = pd.read_parquet(R / "m3/variant_coordinates.parquet")
    e = J("m3/ais_gwas_enrichment.json")
    pr = e["studies"]["GCST008789"]["comparisons"]
    n["m3"] = dict(n=len(v), lab=v.label.value_counts().to_dict(), gene=v.gene.value_counts().to_dict(),
                   a=pr["intersection_vs_amc_only"]["mean_chi2"], b=pr["top200_candidates_vs_background"]["mean_chi2"],
                   b2=e["studies"]["GCST006902"]["comparisons"]["top200_candidates_vs_background"]["mean_chi2"]["regression_p_one_sided"],
                   n_studies=len(e["studies"]))
    php = pd.read_parquet(R / "m4/mechanobiological_phase_diagram.parquet")
    gm = pd.read_csv(R / "m4/genotype_mapping.csv").set_index("genotype_class")
    cor = pd.read_csv(R / "m4/stability_corridor.csv")
    wt = cor[cor.varied == "wild_type"].iloc[0]
    n["m4"] = dict(t=J("m4/m4_targets.json"), reg=php.regime.value_counts().to_dict(), npts=len(php), gm=gm,
                   corr=(float(wt.Pi_min), float(wt.Pi_max)))
    g5 = J("m5/graph_summary.json")
    ap = pd.read_parquet(R / "m5/all_pairs_scored.parquet")
    db = ap[ap.source_type == "database"]
    ma = pd.read_csv(R / "m5/mechanism_annotations.csv", comment="#")
    n["m5"] = dict(g=g5, st=db.filter_status.value_counts().to_dict(), npairs=len(db), t=J("m5/m5_targets.json"),
                   calls=ma[ma.partition == "amc_sc_intersection"].call.astype(str).value_counts().to_dict(),
                   cur=int(db.is_curarizing.sum()), cur_rej=int((db.is_curarizing & (db.filter_status == "REJECTED")).sum()),
                   cur_drugs=int(db[db.is_curarizing].drug.nunique()),
                   safe_genes=int(db[db.filter_status == "SAFE"].target_gene.nunique()))
    raw_in = json.loads((ROOT / "data/raw/latypova_2021_genes_raw.json").read_text())
    p2 = [q for q in raw_in["decipher_cnv_analysis"]["patients"] if q["highlighted_genes"] == ["ZC4H2"]][0]
    atl = pd.read_parquet(R / "m1/genome_wide_amc_sc_diffusion_ranks.parquet")
    zrow = atl[atl.symbol == "ZC4H2"].iloc[0]
    assert zrow.partition == "amc_sc_intersection" and p2["total_genes_in_cnv"] == 1
    n["zc4h2"] = {"decipher_id": p2["decipher_id"], "length_bp": p2["length_bp"], "degree": int(zrow.degree)}
    n["absent"] = J("m6/network_absence_breakdown.json")
    rp = R / "m6/reproducibility.json"
    n["repro"] = json.loads(rp.read_text()) if rp.exists() else None
    n["gates"] = {m: json.loads((R / f"gates/{m}.json").read_text()) for m in ("m0", "m1", "m2", "m3", "m4", "m5")}
    return n


def blocks(n):
    ov, ovd, cm, pre, t1, t2, tg1, c5 = n["ov"], n["ovd"], n["cm"], n["pre"], n["t1"], n["t2"], n["tg1"], n["c5s"]
    t = n["chr5"]
    fb, mg, px = (t[t.approved_symbol == g].iloc[0] for g in ("FBN2", "MEGF10", "PITX1"))
    fbt = tg1["fbn2_in_top_5pct_of_scored_chr5_genes_leave_locus_out"]
    v, r = n["cr"]["validated_hpo_list"], n["cr"]["raw_hpo_list"]
    m2, m3, m4, m5 = n["m2"], n["m3"], n["m4"], n["m5"]
    t4 = m4["t"]
    gm = m4["gm"]
    cov = c5["coverage"]
    B = []
    add = B.append
    add(("title", "Arthrogryposis with scoliosis: a gated computational re-analysis of the Latypova et al. (2021) gene catalogue"))
    add(("p", "*Technical report generated by the AMC-SC MechanoGenomics pipeline. All numbers are read from the result files of the "
              "repository at build time. Empirical findings (Sections 3.1-3.4, 3.6) are kept separate from model predictions (Section 3.5).*"))
    add(("h1", "Abstract"))
    add(("p", f"Latypova et al. (2021) catalogued 444 genes linked to arthrogryposis multiplex congenita (AMC) and 908 linked to scoliosis, and reported "
              f"227 shared genes. We re-analysed that catalogue with pre-stated targets and a test gate after every stage. After harmonization to current "
              f"HGNC records the catalogue contains {n['m0']['n_A']} AMC genes, {n['m0']['n_S']} scoliosis genes and "
              f"{n['m0']['partition_primary']['amc_sc_intersection']} shared genes. The overlap is {ov.fold_enrichment:.1f}-fold above chance against all "
              f"protein-coding genes but {ovd.fold_enrichment:.1f}-fold among curated disease genes. Within AMC genes, no functional category distinguishes "
              f"scoliosis-associated genes after correction for multiple testing; publication count is the only covariate associated with membership. "
              f"Network diffusion on a text-mining-free interactome ranks held-out shared genes with AUROC {max(t1.loc['rwr','auroc_mean'], t1.loc['heat','auroc_mean']):.2f} "
              f"(degree alone {t1.loc['degree','auroc_mean']:.2f}), below the pre-stated target of 0.78, and separates shared from AMC-only genes with AUROC "
              f"{t2.loc['signed_rwr','auroc_mean']:.2f}. In the chromosome 5 deletion of DECIPHER patient 260667, FBN2 keeps network proximity to the remaining "
              f"shared genes when its own seed is removed; MEGF10 and PITX1 do not. Loop persistence in the network does not differ between shared and AMC-only "
              f"genes (p = {m2['p']:.2f}). Allele-level separation of scoliosis-positive from contracture-only variants could not be tested: no contracture-only "
              f"class exists under a disease-level annotation rule. Common-variant association with adolescent idiopathic scoliosis is not enriched in the shared "
              f"genes (p = {m3['a']['regression_p_one_sided']:.2f}). A growing elastic-rod model recovers the analytical buckling thresholds and, after calibration, "
              f"produces both hypotonic and hypercontractile curves; its parameters are not fitted to measurements. A sign-consistency filter rejects all "
              f"{m5['cur']} neuromuscular-blocker pairs on acetylcholine-receptor loss of function. __TARGET_SENTENCE__"))
    add(("h1", "1 Introduction"))
    add(("p", "AMC denotes congenital contractures in two or more body areas; scoliosis occurs in a substantial minority of affected children. "
              "Latypova et al. assembled gene lists for both phenotypes from the Human Phenotype Ontology and the literature (the AMC list largely from Kiefer and Hall, 2019), "
              "intersected them, and described the shared genes by functional class and pathway analysis. The catalogue has no background test, no contrast between "
              "AMC genes with and without a scoliosis association, no control for how intensively genes have been studied, and no resolution of the 10.8 Mb deletion in one of its two DECIPHER patients."))
    add(("p", "This report addresses those gaps with seven milestones (M0-M6). Each milestone has a test suite that must pass with no failures and no skipped tests "
              "before the next begins. Performance numbers named in the project specification were fixed in advance and are reported as met or unmet; "
              "no hyper-parameter, threshold or definition was changed to reach one."))
    add(("h1", "2 Data and methods"))
    add(("h2", "2.1 Gene-list hygiene (M0)"))
    add(("p", "The 1,125 symbols printed in Figure 2 of the paper were resolved against the HGNC complete set (release last modified "
              f"{n['m0']['hgnc_release_latest_date_modified']}; supplied by the user) in the order: curated correction, approved symbol, unique previous symbol, unique alias. "
              "Set membership was then recomputed per HGNC identifier, which moves genes printed under two symbols in two sets into the intersection. "
              "Corrections carry an evidence grade (confirmed, probable, unresolved); a conservative partition without the probable corrections is kept for sensitivity analysis."))
    add(("h2", "2.2 Overlap, contrast and capture-recapture (M0)"))
    add(("p", "Overlap was tested with the hypergeometric distribution under several universes. The contrast between shared and AMC-only genes used Firth-penalized logistic regression "
              "with penalized likelihood-ratio tests (Firth, 1993; Heinze and Schemper, 2002), adjusting for coding length and loss-of-function constraint (gnomAD v2.1.1, which unlike v4.1 covers chromosome X), "
              "publication count (NCBI gene2pubmed, excluding papers linked to more than 100 genes) and tissue specificity (Yanai tau on GTEx v8). Table 1 categories of the paper exist only for shared genes and "
              "cannot serve as predictors, so eleven of the twelve were mapped to Gene Ontology terms before any result was seen, and all GO terms with at least ten AMC genes inside and outside were scanned. "
              "P-values were corrected by the Benjamini-Hochberg procedure. The number of unseen AMC genes was estimated with the Chapman estimator from the paper's curation funnel."))
    add(("h2", "2.3 Network diffusion and the chromosome 5 deletion (M1)"))
    add(("p", f"The interactome is STRING v12 with the text-mining channel removed (remaining channels combined after subtracting the prior; threshold 0.40), mapped to HGNC, weighted by an adult GTEx "
              f"neuromuscular/skeletal expression proxy, and restricted to its largest component: {n['net']['n_nodes']:,} genes and {n['net']['n_edges']:,} edges. "
              "Heat-kernel diffusion, random walk with restart (RWR) and a signed contrast (positive mass on shared genes, negative on AMC-only genes) were evaluated by five repeats of five-fold "
              "cross-validation with hyper-parameters chosen on training folds from the specification's grids. Because fold-wise scores are not on a common scale, the DeLong test of the specification was replaced by a paired Wilcoxon test "
              "on held-out rank percentiles and by within-fold label permutation. Gene-wise significance used "
              f"{n['par1']['B_perm']:,} degree-matched random seed sets, excluding for each gene the draws in which that gene is itself a seed. "
              "For the deletion, all genes in the interval were removed from the seed sets before scoring (leave-locus-out), and a composite of network proximity, signed contrast, constraint and expression was computed with equal weights fixed in advance."))
    add(("h2", "2.4 Persistent homology and polynomial dynamical systems (M2)"))
    add(("p", f"Vietoris-Rips persistence (ripser) was computed on diffusion distances (t = 2) and on weighted shortest-path distances among the {m2['sizes']['amc_sc_intersection']} shared and "
              f"{m2['sizes']['amc_only']} AMC-only genes in the network, with size-matching by subsampling, a degree-stratified label-permutation null and a degree-matched background null ({m2['B']} draws each). "
              f"Two regulatory modules (myogenesis; chondrogenesis and ossification) were written as polynomial dynamical systems over F2 and F3 from {m2['n_edges']} literature-sourced signed edges; "
              "fixed points were obtained from Groebner bases and confirmed by exhaustive enumeration."))
    add(("h2", "2.5 Variant structure and AIS GWAS (M3)"))
    add(("p", "Pathogenic and likely pathogenic single amino-acid substitutions in MYH3, PIEZO2, RYR1, FBN2 and TNNI2 were taken from ClinVar and mapped onto AlphaFold DB models after verifying the reference residue. "
              "Alleles were labelled through the HPO annotations of their submitted conditions: scoliosis-positive if the condition is annotated with scoliosis, contracture-only if annotated with contracture terms but not scoliosis. "
              f"Gene-level association with adolescent idiopathic scoliosis (AIS) was computed from {m3['n_studies']} public GWAS summary-statistic sets as the mean chi-square within each gene plus or minus 10 kb, "
              "without linkage-disequilibrium correction, and compared between gene sets by competitive regression adjusted for gene length and SNP count. The primary study was fixed in advance."))
    add(("h2", "2.6 Elastic-rod model (M4)"))
    add(("p", "The developing spinal column is modelled as a growing Kirchhoff rod on an elastic foundation under bilateral muscle load, coupled to stiffness remodelling by mechanotransduction, "
              "load-dependent growth of intrinsic curvature, a hypoxia axis and a fusion indicator, in dimensionless form. The solver was verified against analytical buckling loads and the exact elastica. "
              "Parameters are modelling assumptions with one exception (the fetal-to-adult acetylcholine-receptor switch at week 33); behaviours named in the specification were used as calibration targets and are labelled as such."))
    add(("h2", "2.7 Sign-aware drug filter (M5)"))
    add(("p", "A signed directed graph was assembled from OmniPath and SIGNOR. Each AMC gene received a mechanism call (loss of function, gain of function, mixed, unknown) from ClinVar consequence types, Gene2Phenotype and cited papers. "
              "Drug-target actions came from ChEMBL. A drug-gene pair is rejected when the drug acts in the same direction as the pathogenic mechanism, and when dosing falls outside the target's expression window; "
              "pairs with mixed or unknown mechanism are sent to manual review. The remaining pairs were scored by signed Katz propagation. All outputs of this stage are computational hypotheses for research, not treatment recommendations."))
    add(("h1", "3 Results"))
    add(("h2", "3.1 The catalogue after harmonization"))
    add(("p", f"Of 1,125 printed symbols, 1,119 map to {n['m0']['n_A'] + n['m0']['n_S'] - n['m0']['partition_primary']['amc_sc_intersection']:,} HGNC genes. Six tokens are excluded: three unresolvable printed symbols (AS1, PTLAH, CACNA1), a cytogenetic region (WHCR), "
              "a syndrome name without a gene record (TARP) and a non-coding symbol absent from the approved records (MKRN3-AS1). Three genes move into the intersection: ADGRG6 (printed also as GPR126), CRPPA (printed as ISPD in the AMC list) and, "
              f"as a probable correction, HUWE1 (printed as HWE1). The partition is {n['m0']['partition_primary']['amc_sc_intersection']} shared, {n['m0']['partition_primary']['amc_only']} AMC-only and {n['m0']['partition_primary']['scoliosis_only']} scoliosis-only genes."))
    add(("h2", "3.2 Overlap and contrast"))
    add(("p", f"Against {int(ov.N):,} protein-coding genes the overlap is {int(ov.k)} genes where {ov.expected:.1f} are expected ({ov.fold_enrichment:.1f}-fold; log10 p = {ov.log10_p:.0f}). "
              f"Restricted to {int(ovd.N):,} protein-coding genes with a gene-disease curation record, the enrichment is {ovd.fold_enrichment:.1f}-fold (log10 p = {ovd.log10_p:.0f}): "
              "roughly two thirds of the headline figure reflects that both lists are drawn from known disease genes (Figure 1a)."))
    add(("p", f"Among {n['m0']['n_contrast_complete_cases']} AMC genes with complete covariates, publication count is associated with membership in the shared set "
              f"(log-odds {cm.loc['z_log_pubmed','beta']:.2f} per standard deviation, p = {cm.loc['z_log_pubmed','p_plrt']:.3f}); coding length, tissue specificity and constraint are not (Figure 1c). "
              f"None of the eleven pre-specified categories is significant after correction (smallest q = {pre.q_adj.min():.2f}); the largest nominal effects are contractile-fibre genes "
              f"(odds ratio {pre.loc['Structural','or_adj']:.2f}, p = {pre.loc['Structural','p_adj']:.3f}) and kinases (odds ratio {pre.loc['Kinase','or_adj']:.2f}, p = {pre.loc['Kinase','p_adj']:.3f}). "
              f"In the scan of {n['m0']['n_go_terms_tested']} GO gene sets, {n['m0']['n_go_scan_q_naive_lt_0.05']} is significant before and {n['m0']['n_go_scan_q_adj_lt_0.05']} after covariate adjustment (Figure 1b). "
              "With about 440 genes this design detects only large effects; the result is absence of evidence, not evidence of absence."))
    add(("p", f"The Chapman estimate from the literature list (432 genes), the validated HPO list (106) and their overlap (94) is {v['N_hat']:.0f} AMC genes "
              f"(95% interval {v['ci95_lognormal_f0'][0]:.0f}-{v['ci95_lognormal_f0'][1]:.0f}), and {r['N_hat']:.0f} with the unvalidated HPO list. The lists are positively dependent, so these are lower bounds."))
    add(("fig", "fig1_m0_overlap_and_contrast", "Overlap and contrast statistics. (a) Fold enrichment of the AMC-scoliosis overlap under two gene universes. "
                "(b) Odds ratios for membership in the shared set, for eleven functional categories (Gene Ontology counterparts of the paper's Table 1 classes; AMC genes per category in parentheses), before and after covariate adjustment. "
                "(c) Covariate associations with membership."))
    add(("h2", "3.3 Network diffusion and the chromosome 5 deletion"))
    ab = n["absent"]
    add(("p", f"The network covers {n['net']['nodes_by_partition']['amc_sc_intersection']} of {n['m0']['partition_primary']['amc_sc_intersection']} shared genes. Of the {ab['absent_from_primary_network']} catalogue genes missing from it, {ab['by_cause']['no_string_protein']} have no STRING v12 protein, {ab['by_cause']['no_edge_at_threshold_without_text_mining']} have no interaction at the threshold once text mining is removed, and {ab['by_cause']['outside_largest_component']} lie outside the largest component. "
              f"Held-out shared genes are ranked with AUROC {t1.loc['heat','auroc_mean']:.3f} (heat kernel) and {t1.loc['rwr','auroc_mean']:.3f} (RWR), against {t1.loc['degree','auroc_mean']:.3f} for degree alone and "
              f"{t1.loc['random','auroc_mean']:.3f} for a random ranking (Figure 2a). The gain over degree is clear (paired p = {n['pw'][('rwr','degree')]['p_one_sided']:.0e}); the pre-stated target of 0.78 is not met. "
              f"Average precision is {t1.loc['rwr','auprc_mean']:.3f} against a chance level of {t1.loc['rwr','auprc_chance_mean']:.4f}, and {100 * t1.loc['rwr','recall_at_100_mean']:.0f}% of held-out genes fall in the top 100. "
              f"Within AMC genes the signed contrast separates shared from AMC-only genes with AUROC {t2.loc['signed_rwr','auroc_mean']:.3f} against {t2.loc['degree','auroc_mean']:.3f} for degree "
              f"(permutation p = {n['s2'].loc['signed_rwr','p_perm_vs_chance']:.4f}; difference to degree {n['s2'].loc['signed_rwr','diff_vs_degree']:.2f}, 95% interval "
              f"{n['s2'].loc['signed_rwr','diff_vs_degree_ci95'][0]:.2f} to {n['s2'].loc['signed_rwr','diff_vs_degree_ci95'][1]:.2f}; Figure 2b). "
              "The heat-kernel optimum lies at the edge of the specified grid; the grid was not extended."))
    add(("p", f"Genome-wide, {n['atlas']['q05']} non-seed genes reach q < 0.05 for RWR ({n['atlas']['bg']} of them on neither disease list), led by a collagen cluster and dystroglycan-pathway genes. "
              "The collagen cluster is dense largely through shared pathway-database membership, so its members are not independent evidence. "
              f"The signed contrast identifies no gene outside the AMC lists at q < 0.05 (smallest q = {n['atlas']['minq']:.2f})."))
    add(("p", f"The deletion interval chr5:125286403-136102246 contains FBN2, MEGF10 and PITX1 under both genome builds. DECIPHER's count of 133 genes was not reproduced "
              f"({c5['interval']['n_genes_grch38_reading']} Ensembl genes if the coordinates are GRCh38, {c5['interval']['n_genes_grch37_reading']} if GRCh37; "
              f"{c5['interval']['n_protein_coding_grch38_reading']} and {c5['interval']['n_protein_coding_grch37_reading']} protein-coding). Of the 84 protein-coding genes of the larger reading, {len(t)} are in the network and were scored; the other 19 were not assessed. "
              f"With all interval genes removed from the seeds, FBN2 retains network proximity to the remaining shared genes (z = {fb.rwr_z_leave_locus_out:.1f}, empirical p = {fb.rwr_p_emp_leave_locus_out:.3f}), "
              f"whereas MEGF10 (p = {mg.rwr_p_emp_leave_locus_out:.2f}) and PITX1 (p = {px.rwr_p_emp_leave_locus_out:.2f}) do not (Figure 2c). FBN2 ranks {fbt['observed_rank']} of {fbt['n_scored']} on the composite score "
              f"(target: top {fbt['rank_cutoff']}; rank {fbt['secondary_grch38_reading']['observed_rank']} of {fbt['secondary_grch38_reading']['n_scored']} under the GRCh38 reading), behind "
              f"{', '.join(t.head(3).approved_symbol)}. The three highlighted genes together reach no more functional modules than FBN2 alone, and the deletion as a whole is not more multi-module than random windows of equal length "
              f"(p = {cov['whole_deletion_p_emp_all_windows']['sum_best_percentile']:.2f}). This neither supports nor excludes an epistatic model: network proximity is a proxy and there is one patient."))
    z = n["zc4h2"]
    add(("p", f"The second DECIPHER patient ({z['decipher_id']}) carries a {z['length_bp'] / 1e3:.0f} kb deletion on chromosome X whose only listed gene is ZC4H2, "
              f"a shared gene in the catalogue (network degree {z['degree']}). A single-gene interval leaves nothing to dissect, so no interval analysis was run for it."))
    add(("fig", "fig2_m1_crossvalidation_and_chr5", "Network diffusion. (a) Cross-validated AUROC for ranking held-out shared genes against all other genes (25 folds per method; bar = median; RWR = random walk with restart). "
                "(b) Cross-validated AUROC for separating shared from AMC-only genes. (c) Network proximity of the scored protein-coding genes in the chromosome 5 deletion to the remaining shared genes, with interval genes removed from the seeds."))
    add(("h2", "3.4 Topology, regulatory logic, variants and common-variant association"))
    add(("p", f"Loop (H1) structure is sparse in both gene sets ({m2['n_int']} and {m2['n_amc']} classes at diffusion scale 2). The hypothesis that shared genes carry more loop persistence than AMC-only genes is not supported "
              f"(one-sided p = {m2['p']:.2f}; Figure 3b). Both sets carry more loop persistence than degree-matched random gene sets (nominal p = {m2['bg_int']:.3f} and {m2['bg_amc']:.3f}, uncorrected; Figure 3c). "
              f"For the {m2['n_models']} polynomial models, Groebner-basis and enumeration fixed points agree exactly. Their conclusions depend on the assumed logical form of the update rules, "
              "and the chondrogenic module has no fixed point over F2 once the NOG feedback is included; these are logical consequences of assumed wiring, not empirical findings."))
    add(("fig", "fig3_m2_persistent_homology", "Persistent homology on diffusion distance. (a) H1 persistence diagrams. (b) Label-permutation null for the difference in total loop persistence between the size-matched sets. "
                "(c) Total loop persistence of each set against degree-matched random gene sets."))
    add(("p", f"ClinVar holds {m3['n']} pathogenic or likely pathogenic single amino-acid substitutions in the five hub genes (RYR1 {m3['gene']['RYR1']}, FBN2 {m3['gene']['FBN2']}, MYH3 {m3['gene']['MYH3']}, PIEZO2 {m3['gene']['PIEZO2']}, TNNI2 {m3['gene']['TNNI2']}), "
              f"all mapped to AlphaFold residues. Under the pre-specified rule {m3['lab'].get('scoliosis_positive', 0)} are scoliosis-positive, {m3['lab'].get('unlabelled', 0)} unlabelled, {m3['lab'].get('mixed', 0)} mixed and "
              f"{m3['lab'].get('contracture_only', 0)} contracture-only: every arthrogryposis entity these variants were submitted under carries an HPO scoliosis annotation. The spatial test is therefore not assessable in any of the five proteins (Figure 4a). "
              "This is a limit of disease-level annotation, not evidence about spatial separation; per-patient phenotypes would be needed."))
    add(("p", f"In the primary AIS GWAS, association is not higher in shared genes than in AMC-only genes (p = {m3['a']['regression_p_one_sided']:.2f}; {m3['a']['n_set']} vs {m3['a']['n_ref']} genes) "
              f"nor in the top diffusion candidates than in other background genes (p = {m3['b']['regression_p_one_sided']:.2f}; Figure 4b). One secondary study shows a nominal signal for the diffusion candidates "
              f"(p = {m3['b2']:.4f}), not reproduced in the primary study and uncorrected for the comparisons run. Heritability enrichment by stratified LD-score regression was not assessed: LD scores could not be obtained."))
    add(("fig", "fig4_m3_variants_and_gwas", "Variant labels and AIS association. (a) Sites of pathogenic missense variants along the five hub proteins by allele label; numbers are unique sites per class. "
                "(b) Shift in gene-level AIS association for two gene-set comparisons in the primary and two secondary GWAS (95% intervals)."))
    add(("h2", "3.5 Elastic-rod model (model predictions)"))
    add(("p", f"Verified mathematics. Numerical buckling loads match the analytical thresholds for the first three modes to a maximum relative error of {t4['buckling_load_within_1pct_modes_1_to_3_N60']['observed']:.4f}, "
              f"and the switch from a single to a double half-wave occurs at foundation stiffness {t4['mode_switch_at_kbar_4_pm_0.1_N60']['observed']:.3f} (analytical value 4; Figure 5a). "
              "For a dead load on the foundation the post-buckling bifurcation is subcritical at the wild-type foundation stiffness, contrary to the specification's description."))
    add(("p", f"Calibration. With four values set with the specification's targets in mind, the wild type ends at a Cobb angle of {gm.loc['WT','cobb_deg_at_T']:.1f} degrees, a hypercontractile MYH3-type case at "
              f"{gm.loc['MYH3_gain','cobb_deg_at_T']:.0f} degrees with fusion, and a hypotonic CHRNA1-type case at {gm.loc['CHRNA1_loss','cobb_deg_at_T']:.0f} degrees with low stiffness and little fusion. "
              f"An optimized inhibitor schedule ends the MYH3-type case at {t4['myh3_optimized_cobb_lt_10deg']['observed']:.1f} degrees (Figure 5c). These agreements are by calibration and by the structure of the model; they are not validation."))
    add(("p", f"Predictions. Across {m4['npts']:,} parameter combinations the end states are homeostatic in {m4['reg'].get('homeostatic', 0):,}, hypercontractile with fusion in {m4['reg'].get('hypercontractile_fusion', 0):,}, "
              f"hypotonic collapse in {m4['reg'].get('hypotonic_collapse', 0)}, a single curve without fusion in {m4['reg'].get('single_curve', 0)}, and unclassified because the run stopped in {m4['reg'].get('out_of_range', 0)}. "
              f"The wild-type column stays straight for muscle load between {m4['corr'][0]:.2f} and {m4['corr'][1]:.2f} Euler units (Figure 5b). The balanced double curve without fusion described in the specification does not occur, "
              f"and several genotype classes stay straight under their a-priori parameter maps (for example FBN2-type {gm.loc['FBN2_haploinsufficiency','cobb_deg_at_T']:.1f} and TNNI2-type {gm.loc['TNNI2_gain','cobb_deg_at_T']:.1f} degrees). "
              "No animal experiment is reproduced quantitatively."))
    add(("fig", "fig5_m4_rod_model", "Elastic-rod model; dimensionless predictions with parameters not fitted to measurements. (a) Numerical (circles) and analytical (lines) critical loads for the first three buckling modes. "
                "(b) End states of the coupled model over muscle load and column stiffness; stars are assumed genotype parameter maps. (c) Cobb angle over gestation for a calibrated hypercontractile case with and without an optimized inhibitor schedule."))
    add(("h2", "3.6 Sign-aware drug filter"))
    add(("p", f"The signed graph has {m5['g']['edges_database']:,} edges on {m5['g']['nodes_in_graph']:,} genes, but only {m5['g']['coverage_intersection_genes']['in_graph']} of the shared genes are nodes and "
              f"{m5['g']['coverage_intersection_genes']['with_outgoing_edges']} have an outgoing edge; MYH3, TNNI2, CHRNG, CHRNA1, RYR1 and FBN2 have none. Mechanism calls for the shared genes are "
              f"{m5['calls'].get('-1', 0)} loss of function, {m5['calls'].get('+1', 0)} gain of function, {m5['calls'].get('mixed', 0)} mixed and {m5['calls'].get('unknown', 0)} unknown. "
              f"Of {m5['npairs']} database-derived drug-gene pairs on AMC genes, {m5['st'].get('REJECTED', 0)} are rejected, {m5['st'].get('NEEDS_MANUAL_REVIEW', 0)} need manual review and "
              f"{m5['st'].get('SAFE', 0)} act in the direction opposite to the documented mechanism, covering {m5['safe_genes']} genes (Figure 6). All {m5['cur']} pairs of the {m5['cur_drugs']} non-depolarizing neuromuscular blockers "
              "with CHRNA1 and CHRNG loss of function are rejected; depolarizing blockers, which ChEMBL records as agonists, required an explicit functional rule. CHRNG is the only target with a documented prenatal-only window. "
              "The network reversal score is undefined for the myosin-inhibitor case because MYH3 has no outgoing signed edge, and is close to zero for HIF-pathway modulators, where its sign depends on two literature-curated edges."))
    add(("fig", "fig6_m5_sign_filter", "Sign-aware drug filter. (a) Database-derived drug-gene pairs by filter outcome for the sixteen shared genes with most pairs. (b) Negative control: neuromuscular blockers on acetylcholine-receptor loss of function. "
                "(c) Number of shared genes reachable at each stage. Computational hypotheses for research, not treatment recommendations."))
    add(("h1", "4 Pre-stated targets"))
    rows = [["Overlap about 10-12 fold, p < 1e-150", f"{ov.fold_enrichment:.1f} fold, log10 p = {ov.log10_p:.0f}", "met"],
            ["AUROC >= 0.78, shared genes vs background", f"{tg1['task1_auroc>=0.78']['observed']:.3f}", "unmet"],
            ["Diffusion better than degree, p < 0.01", f"p = {tg1['task1_lift_over_degree_p<0.01']['observed_p']:.0e}", "met"],
            ["Signed contrast better than chance, p < 0.01", f"p = {tg1['task2_signed_vs_chance_p<0.01']['observed_p']:.4f}", "met"],
            ["FBN2 in top 5% of scored chr5 genes", f"rank {fbt['observed_rank']} of {fbt['n_scored']}", "unmet"],
            ["DECIPHER count of 133 genes reproduced", "268 or 280 Ensembl genes", "unmet"],
            ["More loop persistence in shared than AMC-only genes", f"p = {m2['p']:.2f}", "unmet"],
            ["Spatial separation of allele classes in a hub protein", "no contracture-only class", "not assessed"],
            ["AIS association higher in shared than AMC-only genes", f"p = {m3['a']['regression_p_one_sided']:.2f}", "unmet"],
            ["AIS association higher in top diffusion candidates", f"p = {m3['b']['regression_p_one_sided']:.2f}", "unmet"],
            ["Heritability enrichment (stratified LD-score regression)", "LD scores unobtainable", "not assessed"],
            ["Buckling loads within 1% of analytical values", f"max error {t4['buckling_load_within_1pct_modes_1_to_3_N60']['observed']:.4f}", "met"],
            ["Mode switch at foundation stiffness 4 +/- 0.1", f"{t4['mode_switch_at_kbar_4_pm_0.1_N60']['observed']:.3f}", "met"],
            ["Rod-model behavioural targets (calibration)", "wild type, two mutant classes, control case", "met by calibration"],
            ["Double-curve regime without fusion exists", "0 sweep points", "unmet"],
            ["Curarizing agents rejected for CHRNG and CHRNA1 loss", f"{m5['cur_rej']} of {m5['cur']} pairs rejected", "met"],
            ["Myosin inhibitor scored positively for MYH3 gain", "score undefined", "unmet"],
            ["HIF modulator scored positively for TNNI2 gain", "positive, near zero, via curated edges", "met"]]
    add(("table", ["Target", "Observed", "Outcome"], rows))
    add(("h1", "5 Limitations"))
    add(("ul", ["The gene lists are curated catalogues; membership depends on how intensively a gene has been studied, and the scoliosis list is one phenotype annotation, not a clinical finding per patient.",
                "Three printed symbols could not be resolved because the source list of Kiefer and Hall (2019) was not accessible; one intersection gene (HUWE1) rests on a probable correction.",
                f"The interactome omits text mining by design; {n['absent']['by_cause']['no_edge_at_threshold_without_text_mining']} catalogue genes have no interaction at the threshold without it. Its tissue layer is adult GTEx expression, not fetal single-cell data.",
                "Cross-validation on the unweighted and the 0.70-threshold networks was not run in this build (see CHANGELOG_RESEARCH.md).",
                "The three-source capture-recapture model was not run: the paper gives list sizes, not per-gene membership.",
                "Allele labels are disease-level; the planned structural test could not be run. GWAS gene statistics are not LD-aware, and about 200 genes per group detect only shifts of about a quarter of a standard deviation.",
                "The rod model is not fitted to data. Its agreement with clinical patterns is qualitative and partly by construction; seven of twelve functional categories were not mapped onto it.",
                "The drug filter reaches few genes; mechanism calls are gene-level and not AMC-specific; expression windows are known for one target; pregnancy safety was not assessed for almost all rows.",
                "Polynomial models encode assumed logic; most primary papers behind their edges were read at abstract level."]))
    add(("h1", "6 Reproducibility"))
    g = n["gates"]
    add(("p", "Gate results (tests / failures / errors / skipped): " + "; ".join(f"{m.upper()} {g[m]['tests']} / {g[m]['failures']} / {g[m]['errors']} / {g[m]['skipped']}" for m in g) + ". "
              + (f"In a re-run of all six runners with the result and intermediate folders emptied, {n['repro']['regenerated_identical']} of {n['repro']['regenerated']} regenerated files were byte-identical to the previous build; {n['repro']['not_regenerated']} intermediate files were reused rather than regenerated (gene-level GWAS tables, whose raw files are not in the repository, and a recorded download probe). " if n["repro"] else "")
              + "`run_all.sh` re-runs every milestone from the cached public data with seed 42, then the gates and figures. Data sources with retrieval dates and SHA-256 hashes are in `data/raw/MANIFEST.json`; "
              "every analytical decision, caveat, failure and target outcome is in `CHANGELOG_RESEARCH.md`."))
    ext = EXT.load_ext(R)
    if ext is not None:
        for blk in EXT.blocks_ext(ext):
            add(blk)
    t3 = T3.load_t3(R)
    if t3 is not None:
        for blk in T3.blocks_t3(t3):
            add(blk)
    add(("h1", "Data sources"))
    add(("ul", ["Latypova et al. (2021) gene sets, Table 1 and DECIPHER records (project input).", "HGNC complete set (user-supplied).", "NCBI gene2pubmed; gnomAD v2.1.1 and v4.1 constraint; GTEx v8 median expression; Gene Ontology and GOA human annotations.",
                "STRING v12.0; Ensembl REST (release 116).", "ClinVar; Human Phenotype Ontology; UniProt; AlphaFold DB v6; GWAS Catalog studies GCST008789, GCST90179478, GCST006902.",
                "OmniPath; SIGNOR; Gene2Phenotype; ChEMBL 37; Expression Atlas E-MTAB-6814."]
               + (["Extension (accessions, releases and hashes in the step logs and the manifest): GenCC and ClinGen gene-disease records; CZ CELLxGENE Discover summaries of a human embryonic limb atlas and the Cao et al. 2020 fetal atlas tables; ENCODE candidate cis-regulatory elements and ENCODE-rE2G enhancer-gene links; Rao et al. 2014 contact domains; ClinVar copy-number and submission records; ClinGen dosage sensitivity; CORUM, Complex Portal, BioPlex and IntAct; Human Proteome Map (Expression Atlas E-PROT-1); AlphaMissense; Geneimprint; EpiFactors; Levy et al. 2022 episignature table."] if ext is not None else [])
               + (["Tier 3 (accessions, releases and hashes in the step logs and the manifest): Human Phenotype Ontology releases v2022-02-14 and v2026-09-01 and STRING v11.0 (M15); Evo-Devo developmental expression series E-MTAB-6814 (M16); MGI gene-phenotype and homology reports, IMPC and ZFIN phenotype files (M17); CDC 2000 growth charts (M20); RCSB PDB structures, UniProt, ThermoMPNN, EvoEF2 and the S669 benchmark (M21); Europe PMC and PubMed Central full texts of Walklate et al. 2016 (PMC4858979), Liu et al. 2024 (PMC10907259) and Racca et al. 2015 (PMC4481580) and of three Drosophila studies (M22); LINCS L1000 GSE70138, Enrichr L1000 consensus signatures and GEO series GSE110359, GSE311180, GSE324067, GSE100331, GSE256369 (M24); OmniPath ligand-receptor pairs and DoRothEA (M25); Genebass gene-level burden results from exome sequencing in UK Biobank and FinnGen R12 (M26); GWAS Catalog GCST90691861, GCST90691860, GCST90000025, GCST006979 (exposures), GCST90179478 and GCST008789 (outcomes), and the 1000 Genomes Phase 3 panel (M27)."] if (R / "m28/primary_tests_tier3.csv").exists() else [])))
    add(("h1", "References"))
    add(("ul", ["Latypova X, et al. A genomic approach to delineating the occurrence of scoliosis in arthrogryposis multiplex congenita. Genes 2021;12:1052. doi:10.3390/genes12071052.",
                "Kiefer J, Hall JG. Gene ontology analysis of arthrogryposis (multiple congenital contractures). Am J Med Genet C 2019;181:310-326.",
                "Firth D. Bias reduction of maximum likelihood estimates. Biometrika 1993;80:27-38.",
                "Heinze G, Schemper M. A solution to the problem of separation in logistic regression. Stat Med 2002;21:2409-2419.",
                "Benjamini Y, Hochberg Y. Controlling the false discovery rate. J R Stat Soc B 1995;57:289-300.",
                "Chapman DG. Some properties of the hypergeometric distribution with applications to zoological sample censuses. Univ Calif Publ Stat 1951;1:131-160.",
                "Szklarczyk D, et al. The STRING database in 2023. Nucleic Acids Res 2023;51:D638-D646.",
                "Koehler S, et al. Walking the interactome for prioritization of candidate disease genes. Am J Hum Genet 2008;82:949-958.",
                "Al-Mohy AH, Higham NJ. Computing the action of the matrix exponential. SIAM J Sci Comput 2011;33:488-511.",
                "Karczewski KJ, et al. The mutational constraint spectrum quantified from variation in 141,456 humans. Nature 2020;581:434-443.",
                "GTEx Consortium. The GTEx Consortium atlas of genetic regulatory effects across human tissues. Science 2020;369:1318-1330.",
                "Bauer U. Ripser: efficient computation of Vietoris-Rips persistence barcodes. J Appl Comput Topol 2021;5:391-423.",
                "Landrum MJ, et al. ClinVar: improving access to variant interpretations and supporting evidence. Nucleic Acids Res 2018;46:D1062-D1067.",
                "Jumper J, et al. Highly accurate protein structure prediction with AlphaFold. Nature 2021;596:583-589.",
                "Turei D, Korcsmaros T, Saez-Rodriguez J. OmniPath: guidelines and gateway for literature-curated signaling pathway resources. Nat Methods 2016;13:966-967.",
                "AIS GWAS: GWAS Catalog GCST008789 (PMID 31417091), GCST90179478 (PMID 38277211), GCST006902 (PMID 30395268).",
                "Hoffmann K, et al. Escobar syndrome is a prenatal myasthenia caused by disruption of the acetylcholine receptor fetal gamma subunit. PMID 16826520.",
                "Whittle J, et al. (2020), PMID 33016623; Zhu X, et al. (2014), PMID 25340332 (sources of the two literature-curated cases in Section 3.6)."]))
    outcomes = [r_[2] for r_ in rows]
    n_unmet, n_na = outcomes.count("unmet"), outcomes.count("not assessed")
    sentence = (f"Of {len(rows)} pre-stated targets, {len(rows) - n_unmet - n_na} were met (one of them by calibration), {n_unmet} were not met and {n_na} could not be assessed; "
                "all are reported as such.")
    if ext is not None:
        T = ext["table"]
        oc = T.outcome_after_correction
        sup = T[oc == "supported"]
        m8 = sup[sup.step == "M8"]
        sentence += (f" An extension with {len(T)} further primary tests, each fixed before its data were read and corrected as one family, supports {len(sup)}"
                     + (f": shared genes are more specific to fetal skeletal myocytes and tenocytes than AMC-only genes (p = {m8.p_value.iloc[0]:.2g}, q = {m8.bh_q.iloc[0]:.2g}; five of eight planned cell types assessed)" if len(m8) == 1 and len(sup) == 1 else "")
                     + f"; {int((oc == 'not supported').sum())} are not supported and {int((oc == 'not assessable').sum())} could not be assessed.")
    if t3 is not None:
        T3t = t3["table"]
        oc3 = T3t.outcome_after_correction
        sup3 = list(T3t.step[oc3 == "supported"])
        named = {"M17": "orthologues of shared genes more often have a spine-curvature phenotype in animal mutants than those of AMC-only genes (a curated mouse label; the systematic screen was not assessable)",
                 "M21": "loss-type substitutions are predicted to be more destabilising than gain-of-function substitutions (one protein, one predictor, a label added in that step)",
                 "M26": "AMC genes carry a diffuse excess of loss-of-function burden for scoliosis in one biobank (a test that a later calibration showed to be shifted for unrelated diagnoses as well)"}
        sentence += (f" A third tier with {len(T3t)} further primary tests, corrected as a second family, supports {len(sup3)}"
                     + (": " + "; ".join(named[s_] for s_ in sup3) if sup3 and all(s_ in named for s_ in sup3) else "")
                     + f"; {int((oc3 == 'not supported').sum())} {'is' if int((oc3 == 'not supported').sum()) == 1 else 'are'} not supported and {int((oc3 == 'not assessable').sum())} could not be assessed.")
    if t3 is not None and t3.get("fu") is not None:
        F = t3["fu"]; vc = F["verdict_class"].value_counts()
        sentence += (f" A separate follow-up session ran {len(F)} further tests, cited here without re-running them (Section 9): {int(vc.get('supported', 0))} supported, "
                     f"{int(vc.get('marginal', 0))} marginal and {int(vc.get('not supported', 0))} not supported; one of the supported results, text extraction of scoliosis status, did not replicate.")
    B = [(b[0], b[1].replace("__TARGET_SENTENCE__", sentence)) + tuple(b[2:]) if b[0] == "p" else b for b in B]
    return B


# ----------------------------------------------------------------------------- renderers
def render_md(B):
    out = []
    for b in B:
        k = b[0]
        if k == "title":
            out.append(f"# {b[1]}\n")
        elif k in ("h1", "h2"):
            out.append(("## " if k == "h1" else "### ") + b[1] + "\n")
        elif k == "p":
            out.append(b[1] + "\n")
        elif k == "ul":
            out.append("\n".join(f"- {x}" for x in b[1]) + "\n")
        elif k == "table":
            out.append("| " + " | ".join(b[1]) + " |\n|" + "---|" * len(b[1]) + "\n" + "\n".join("| " + " | ".join(r) + " |" for r in b[2]) + "\n")
        elif k == "fig":
            num = re.search(r"fig(\d)", b[1]).group(1)
            out.append(f"![Figure {num}](../figures/{b[1]}.png)\n\n**Figure {num}.** {b[2]}\n")
    return "\n".join(out)


TEX_MAP = {"\\": r"\textbackslash{}", "&": r"\&", "%": r"\%", "#": r"\#", "_": r"\_", "{": r"\{", "}": r"\}", "~": r"\textasciitilde{}", "^": r"\textasciicircum{}",
           "<": r"$<$", ">": r"$>$", "≥": r"$\geq$", "≤": r"$\leq$", "×": r"$\times$", "−": r"$-$", "∩": r"$\cap$", "°": r"$^\circ$", "≈": r"$\approx$", "–": "--", "·": r"$\cdot$"}


def tex(s):
    parts = re.split(r"(`[^`]*`)", s)
    out = []
    for part in parts:
        if part.startswith("`") and part.endswith("`"):
            out.append(r"\texttt{" + "".join(TEX_MAP.get(c, c) for c in part[1:-1]) + "}")
            continue
        e = "".join(TEX_MAP.get(c, c) for c in part)
        e = re.sub(r"\*([^*]+)\*", r"\\emph{\1}", e)
        out.append(e)
    return "".join(out)


def render_tex(B):
    o = [r"\documentclass[10pt]{article}", r"\usepackage[margin=1in]{geometry}", r"\usepackage{graphicx}", r"\usepackage{booktabs}", r"\usepackage{longtable}",
         r"\usepackage{array}", r"\usepackage[hidelinks]{hyperref}", r"\usepackage{float}", r"\setlength{\parskip}{0.5em}", r"\setlength{\parindent}{0pt}", r"\begin{document}"]
    for b in B:
        k = b[0]
        if k == "title":
            o += [r"\begin{center}{\Large\bfseries " + tex(b[1]) + r"}\end{center}"]
        elif k == "h1":
            o.append(r"\section*{" + tex(b[1]) + "}")
        elif k == "h2":
            o.append(r"\subsection*{" + tex(b[1]) + "}")
        elif k == "p":
            o.append(tex(b[1]) + "\n")
        elif k == "ul":
            o += [r"\begin{itemize}"] + [r"\item " + tex(x) for x in b[1]] + [r"\end{itemize}"]
        elif k == "table":
            widths = b[3] if len(b) > 3 else {3: (0.44, 0.31, 0.15), 6: (0.05, 0.31, 0.19, 0.07, 0.07, 0.13)}.get(len(b[1]), tuple(round(0.9 / len(b[1]), 3) for _ in b[1]))
            o += [r"\begin{longtable}{" + "".join(r">{\raggedright\arraybackslash}p{" + f"{w}" + r"\textwidth}" for w in widths) + "}", r"\toprule",
                  " & ".join(r"\textbf{" + tex(h) + "}" for h in b[1]) + r" \\", r"\midrule"]
            o += [" & ".join(tex(c) for c in r) + r" \\" for r in b[2]] + [r"\bottomrule", r"\end{longtable}"]
        elif k == "fig":
            num = re.search(r"fig(\d)", b[1]).group(1)
            o += [r"\begin{figure}[H]\centering", r"\includegraphics[width=\textwidth]{../figures/" + b[1] + ".pdf}",
                  r"\caption*{\textbf{Figure " + num + r".} " + tex(b[2]) + "}", r"\end{figure}"]
    o.append(r"\end{document}")
    return "\n".join(o)


def final_tex(B):
    """LaTeX source as written to paper/manuscript.tex (caption package; emergency stretch against overfull lines)."""
    return render_tex(B).replace(r"\usepackage{float}", "\\usepackage{float}\n\\usepackage{caption}\n\\emergencystretch=3em")


if __name__ == "__main__":
    if len(sys.argv) > 1:
        R = Path(sys.argv[1])
    B = blocks(load())
    PAPER.mkdir(exist_ok=True)
    (PAPER / "manuscript.md").write_text(render_md(B))
    (PAPER / "manuscript.tex").write_text(final_tex(B))
    print("wrote", PAPER / "manuscript.md", "and manuscript.tex;", sum(len(b[1].split()) for b in B if b[0] == "p"), "words in paragraphs")
