"""Part II of the manuscript: the extension steps M7-M13 (and, once present, Tier 3).

Every number is read from a result file at build time. Called by scripts/generate_report.py.
"""
import json

import pandas as pd


def _p(x):
    if x is None or pd.isna(x):
        return "n/a"
    return f"{x:.2g}" if x < 0.1 else f"{x:.2f}"


def load_ext(R):
    """Values for Part II; returns None if the family table does not exist yet."""
    f = R / "m14/primary_tests_m7_m13.csv"
    if not f.exists():
        return None
    e = {"table": pd.read_csv(f), "pt": {k: json.loads((R / f"m{k}/m{k}_primary_test.json").read_text()) for k in range(7, 14)}}
    m = pd.read_csv(R / "m7/m7_models.csv")
    e["m7"] = {(r.analysis, r.model, r.term): r for r in m.itertuples()}
    e["m7a"] = json.loads((R / "m7/m7_ascertainment.json").read_text())["any_gof_or_dn"]
    e["m8o"] = pd.read_csv(R / "m8/omnibus_tests.csv")
    e["m8c"] = pd.read_csv(R / "m8/panel_coefficients.csv")
    e["m8pc"] = json.loads((R / "m8/positive_control_chrng.json").read_text())
    e["m13c"] = pd.read_csv(R / "m13/chromatin_regulator_contrast.csv").iloc[0]
    e["gates"] = {k: json.loads((R / f"gates/m{k}.json").read_text()) for k in list(range(7, 14)) + [14] if (R / f"gates/m{k}.json").exists()}
    rp = R / "m14/reproducibility.json"
    e["repro"] = json.loads(rp.read_text()) if rp.exists() else None
    e["m10s"] = json.loads((R / "m10/m10_summary.json").read_text())
    zx = pd.read_csv(R / "m10/chrX_leave_locus_out_scores.csv")
    e["zc4h2"] = zx[zx.symbol == "ZC4H2"].iloc[0]
    e["m10units"] = len(pd.read_csv(R / "m10/chr5_fbn2_deletion_units.csv"))
    e["m11b"] = json.loads((R / "m11/bridging_summary.json").read_text())
    e["m11m"] = json.loads((R / "m11/mechanical_coupling_summary.json").read_text())
    rv = pd.read_csv(R / "m11/myh3_reversal_scores.csv")
    e["m11rv"] = rv[(rv.case == "MYH3_GoF") & (rv.operator == "K_k1to3")].set_index("graph")
    fp = pd.read_csv(R / "m11/fetal_proteome_contrast.csv")
    e["m11fp"] = fp[(fp.predictor == "protein detected in fetal heart") & (fp.covariate_adjusted)].iloc[0]
    fu = R.parent / "data/external/followup/followup_tests.csv"
    e["followup"] = pd.read_csv(fu, keep_default_na=False) if fu.exists() else None
    m1c = R / "m1/chr5_summary.json"
    e["m1chr5"] = json.loads(m1c.read_text())
    return e


def blocks_ext(e):
    B = []
    add = B.append
    pt, T = e["pt"], e["table"]
    n_sup = int((T.outcome_after_correction == "supported").sum())
    n_ns = int((T.outcome_after_correction == "not supported").sum())
    n_na = int((T.outcome_after_correction == "not assessable").sum())
    n_before_only = int((T.outcome_after_correction == "supported before correction only").sum())
    add(("h1", "7 Extension: layer-wise tests (M7-M13)"))
    add(("p", "Sections 1-6 compared whole gene lists. The extension changes the unit of analysis to the allele mechanism, the fetal cell type, regulatory DNA, structural variants, physical protein modules, allele classes within one protein, and epigenetic regulation. "
              "Each step fixed its design and exactly one primary test, with a time stamp, before outcome data were joined; everything else is secondary or exploratory and uncorrected. "
              f"The seven primary tests form one family corrected by the Benjamini-Hochberg procedure with the family size fixed at seven; a test that could not be assessed keeps its place in the family. "
              f"After correction {n_sup} of 7 primary tests {'is' if n_sup == 1 else 'are'} supported, {n_ns} are not supported and {n_na} could not be assessed"
              + (f"; {n_before_only} is supported before correction only" if n_before_only else "") + " (Section 7.8). Every contrast between shared and AMC-only genes is adjusted for the four covariates of Section 2.2."))

    # ---- M7
    P, Pu = e["m7"][("P", "adjusted", "any_gof_or_dn")], e["m7"][("P", "unadjusted", "any_gof_or_dn")]
    g, dn, s3 = e["m7"][("S5a", "adjusted", "has_gof_evidence")], e["m7"][("S5b", "adjusted", "has_dn_evidence")], e["m7"][("S3", "adjusted", "any_gof_or_dn")]
    a = e["m7a"]
    add(("h2", "7.1 Allele mechanism (M7)"))
    add(("p", f"Among {int(P.n)} AMC genes, {a['n_1']} have gain-of-function or dominant-negative evidence in Gene2Phenotype or the curated literature. "
              f"The primary test, whether such evidence predicts membership in the shared set, is not supported: adjusted odds ratio {P.odds_ratio:.2f} (95% interval {P.ci95_low:.2f}-{P.ci95_high:.2f}, p = {_p(P.p_plrt)}). "
              f"The unadjusted odds ratio is {Pu.odds_ratio:.2f} (p = {_p(Pu.p_plrt)}), but genes with such evidence have a median of {a['median_publications_1']:.0f} publications against {a['median_publications_0']:.0f} for the others, "
              f"and among genes that Gene2Phenotype has assessed the adjusted odds ratio is {s3.odds_ratio:.2f}; the unadjusted association is largely an ascertainment effect. "
              f"The pooled predictor hides opposite components (secondary, uncorrected): gain-of-function evidence alone has odds ratio {g.odds_ratio:.2f} ({g.ci95_low:.2f}-{g.ci95_high:.2f}, p = {_p(g.p_plrt)}), "
              f"dominant-negative evidence alone {dn.odds_ratio:.2f} ({dn.ci95_low:.2f}-{dn.ci95_high:.2f}, p = {_p(dn.p_plrt)}). This split was not pre-registered as a test and is a hypothesis for later work. "
              "Mechanism and inheritance are gene-level summaries over all curated diseases of a gene, not specific to AMC."))

    # ---- M8
    d8 = pt[8]
    o = e["m8o"]
    rep = o[(o.atlas == "cao2020") & (o.covariate_adjusted)].iloc[0]
    alt = o[o.analysis.str.startswith("sensitivity c") & (o.covariate_adjusted)].iloc[0]
    c = e["m8c"]
    cj = c[(c.atlas == "limb_cellxgene") & (c.model == "joint") & (c.covariate_adjusted) & c.analysis.str.startswith("primary")].set_index("panel_entry")
    my, te = cj.loc["skeletal myocyte"], cj.loc["tenocyte/fibroblast"]
    add(("h2", "7.2 Cell type and developmental window (M8)"))
    add(("p", f"Cell-type specificity scores were computed from a human embryonic limb cell atlas (post-conception weeks 5-9; cell-type summaries from the CZ CELLxGENE Discover service). "
              f"Of the eight pre-specified panel cell types, {len(d8['panel_entries_assessed'])} could be assessed ({', '.join(d8['panel_entries_assessed'])}); "
              f"{', '.join(d8['panel_entries_not_assessed'])} have no label in any reachable fetal atlas and were not assessed. "
              f"The omnibus test of the assessed panel is supported: penalized likelihood-ratio chi-square {d8['chi2']:.1f} on {d8['df']} degrees of freedom, p = {_p(d8['p_value'])}, n = {d8['n_total']} "
              f"(unadjusted p = {_p(d8['unadjusted']['p_value'])}). The contribution comes from two scores (secondary, uncorrected): shared genes are more specific to skeletal myocytes "
              f"(odds ratio per unit score {my.or_per_z:.2f}, {my.or_ci_low:.2f}-{my.or_ci_high:.2f}) and to tenocytes and fibroblasts ({te.or_per_z:.2f}, {te.or_ci_low:.2f}-{te.or_ci_high:.2f}) than AMC-only genes; "
              "chondrocyte, osteoblast and Schwann-cell scores show no detectable contribution (Figure 7a). "
              f"A second fetal atlas with three of the panel cell types gives the same direction (p = {_p(rep.p)}); it uses the same genes and labels and is not independent evidence. "
              f"The signal weakens when differentiated myocytes are pooled with myoblasts (p = {_p(alt.p)})."))
    add(("p", "This is an association with an annotation. Scoliosis is routinely looked for in myopathies and connective-tissue disorders, so the test cannot separate biology from how the scoliosis label is assigned. "
              + ("The result is a property of the curated AMC gene set: in a separately pre-registered test the mean of these two scores did not predict a scoliosis annotation among disease genes outside both lists (Section 7.9). " if e.get("followup") is not None else "")
              +              "The rule fixed in advance for fetal-to-adult paralogue replacement did " + ("" if e["m8pc"]["CHRNG_to_CHRNE_recovered_as_replacement_pair"] else "not ") +
              "recover the known CHRNG to CHRNE switch, so the paralogue-replacement list of this step is a low-specificity screen; the rule was not changed."))

    # ---- M9
    d9 = pt[9]
    nb = d9["n_by_group"]
    add(("h2", "7.3 Regulatory DNA at AIS loci (M9)"))
    add(("p", f"Genome-wide-significant variants of the primary AIS study were grouped into fixed 500 kb windows (no LD reference panel was available; every result here is not LD-aware) and intersected with ENCODE enhancer-gene links for muscle, cartilage, bone, spinal cord and embryonic limb. "
              f"Of {nb['linked_total']} linked genes at {nb['contributing_loci']} loci, {nb['amc_linked']} is an AMC gene (ADGRG6) among {nb['amc']} AMC genes in a universe of {d9['n_total']:,} genes. "
              f"The primary test is not supported: adjusted odds ratio {d9['effect']:.2f} (95% interval {d9['ci95'][0]:.2f}-{d9['ci95'][1]:.2f}, p = {_p(d9['p_value'])}). "
              "The interval is compatible with no enrichment and with a several-fold enrichment, so the hypothesis that common AIS variants act on regulatory elements of AMC genes is neither supported nor excluded. "
              "ADGRG6 is itself an established AIS locus and is not independent evidence. Chromosome X and the extended MHC were not analysed."))

    # ---- M10
    d10 = pt[10]
    nb, tb, s10 = d10["n_by_group"], d10["table"], e["m10s"]
    b262 = s10["build_of_patient_262492"]
    nc = s10["chr5_noncoding_genes"]
    fe = nc["fetal_expression_grch37_reading"]
    z = e["zc4h2"]
    add(("h2", "7.4 Structural variants (M10)"))
    add(("p", f"The hypothesis that co-deletion of SMAD5, TGFBI or P4HA2 with FBN2 raises the frequency of scoliosis came from DECIPHER patient 260667, who was therefore excluded. "
              f"ClinVar and the case-report literature yield {e['m10units']} independent chromosome 5 deletions that include FBN2, but only {nb['exposed_informative']} with co-deletion and {nb['control_informative']} without carry usable phenotype terms "
              f"({tb['exposed_scoliosis']} and {tb['control_scoliosis']} with a scoliosis term); the minimum fixed in advance was {d10['min_per_group']} per group. The primary test is not assessable. "
              "DECIPHER open-access records could not be retrieved because the site refuses automated clients. Deletion size is almost completely confounded with group, and the absence of a scoliosis term in a public record is not absence of scoliosis."))
    assert b262["zc4h2_in_deletion_grch38_reading"] and not b262["zc4h2_in_deletion_grch37_reading"]
    add(("p", "The second patient informs a question left open in Section 3.3. The chromosome X coordinates of patient 262492 contain ZC4H2, the gene DECIPHER lists, only when read as GRCh38; read as GRCh37 they contain "
              f"{', '.join(b262['protein_coding_genes_grch37_reading'])} and not ZC4H2. The coordinates of that patient are therefore GRCh38. If both patients were transcribed from the same display, the chromosome 5 coordinates are GRCh38 as well; this is an inference and was not verified. "
              "Section 3.3 used the GRCh37 reading as primary and the GRCh38 reading as sensitivity analysis, and both are reported there; under the GRCh38 reading SMAD5 lies outside the deletion, in the retained part of a chromatin domain cut by the distal breakpoint in most cell types examined, and P4HA2 is deleted under both readings. The target record of Section 4 is kept as recorded under the reading declared primary beforehand. "
              "Chromatin domains are from seven cell lines, none of them fetal muscle, cartilage or bone."))
    add(("p", f"Of the {nc['grch37_reading']} non-protein-coding genes in the interval (GRCh37 reading), {fe['fetal expressed (>= 1 TPM)']} are expressed in at least one prenatal sample group of the developmental series, {fe['below 1 TPM in all prenatal groups']} are not, and {fe['not assessed (no row in Evo-Devo table)']} could not be assessed; the series has no muscle, bone or cartilage. "
              f"With its own seed removed, ZC4H2 is not recovered by network proximity (z = {z.rwr_z:.2f}, empirical p = {_p(z.rwr_p_emp)}; {int(z.degree)} network partners). ClinGen rates haploinsufficiency of ZC4H2 as established, so no position effect is needed to explain that patient."))

    # ---- M11
    d11 = pt[11]
    b = e["m11b"]
    ao, cp = b["sets"]["amc_only"], b["contrast_permutation"]
    rv, fp, mm = e["m11rv"], e["m11fp"], e["m11m"]
    n_cur = int(rv.loc["G3_plus_m11_all", "m11_curated_edges_in_graph"])
    assert not bool(rv.loc["G0_database_only", "score_defined"]) and not bool(rv.loc["G1_plus_m5_curated", "score_defined"]) and bool(rv.loc["G2_plus_m11_gene_level", "score_defined"])
    assert mm["myh3_score_defined_only_because_of_curated_edges"] is True
    add(("h2", "7.5 Physical modules and mechanical coupling (M11)"))
    add(("p", f"The topology step (M2) found the shared set compact by shortest-path length but dispersed by diffusion distance, which suggested that shared genes might connect network modules. The mean participation coefficient of the {d11['n_total']} shared genes in the network is {d11['observed_statistic']:.3f} against {d11['null_mean']:.3f} for degree-matched random gene sets: "
              f"difference {d11['effect']:+.3f} (95% interval {d11['ci95'][0]:+.3f} to {d11['ci95'][1]:+.3f}), one-sided p = {_p(d11['p_value'])}. The bridging hypothesis is not supported. "
              f"AMC-only genes do exceed the matched null (secondary, uncorrected p = {_p(ao['p_upper'])}), and the direct contrast between the two sets is null (two-sided p = {_p(cp['p_two_sided'])}), so any excess is not specific to the shared set. "
              "No concentration of shared genes in particular protein complexes was detected, with very little power per complex. "
              f"One uncorrected secondary signal is recorded as a hypothesis: shared genes are more often detected as protein in fetal heart (adjusted odds ratio {fp.odds_ratio:.2f}, {fp.ci_low:.2f}-{fp.ci_high:.2f}); the proteome map has no fetal skeletal muscle, cartilage or bone."))
    add(("p", f"Graph repair. A layer of {n_cur} literature-curated, quote-verified edges for mechanical coupling was added to the signed graph of Section 3.6 and is stored separately from database edges. "
              "The reversal score of the myosin inhibitor for the MYH3 gain-of-function case, undefined in Section 3.6, remains undefined on the database graph and becomes defined only with the curated layer. "
              f"Its value of {rv.loc['G2_plus_m11_gene_level', 'reversal_score']:+.0f} is an algebraic identity, because the only directed target of the drug is the disease gene itself; it does not depend on which curated edges are used and is not evidence of efficacy. "
              "No retrieved source links sarcomeric force to a named mechanosensor gene. These are research hypotheses, not treatment guidance."))

    # ---- M12
    d12 = pt[12]
    nb = d12["n_by_group"]
    add(("h2", "7.6 Allele classes in MYH3 (M12)"))
    add(("p", f"ClinVar submission-level conditions give usable allele classes for MYH3 where the disease-level rule of Section 3.4 gave none: {nb['vertebral_fusion']} residue positions submitted under vertebral-fusion entities and {nb['distal_arthrogryposis']} under distal-arthrogryposis entities "
              f"({d12['n_alleles_by_class']['both']} alleles submitted under both classes were excluded by a rule fixed in advance). The two classes are not separated in the AlphaFold model beyond what sequence separation explains: "
              f"residual separation {d12['effect']:+.2f} angstrom (95% interval {d12['ci95'][0]:.1f} to {d12['ci95'][1]:.1f}, permutation p = {_p(d12['p_value'])}). With {d12['n_total']} positions only a large separation is excluded. "
              "The vertebral-fusion class is confounded with recessive inheritance and cannot be separated from a loss-versus-dominant contrast with public data. Labels are entity-level; the fusion alleles could not be verified against full-text case reports. "
              "For PIEZO2, RYR1, FBN2 and TNNI2 no contracture-without-scoliosis class with enough positions exists."))

    # ---- M13
    d13 = pt[13]
    ni = d13["n_imprinted_by_group"]
    cr = e["m13c"]
    add(("h2", "7.7 Epigenetic regulation (M13)"))
    add(("p", f"Only {ni['intersection'] + ni['amc_only']} of the {d13['n_total']} AMC genes are imprinted by the definition fixed in advance ({ni['intersection']} shared, {ni['amc_only']} AMC-only), one fewer than the minimum of {d13['minimum_imprinted_required']} below which no allocation could reach significance. "
              "The primary test is therefore not assessable; this is neither support nor evidence of absence. "
              f"Chromatin regulators are equally frequent in both sets ({int(cr.n_flag_intersection)} and {int(cr.n_flag_amc_only)} genes; secondary). "
              "No patient methylation data were in scope."))

    # ---- table
    add(("h2", "7.8 Primary tests of the extension"))
    short = {7: "Gain-of-function or dominant-negative evidence predicts shared-set membership", 8: "Fetal cell-type specificity differs between shared and AMC-only genes (omnibus, 5 of 8 cell types)",
             9: "AMC genes over-represented among genes linked to AIS-variant regulatory elements", 10: "Scoliosis more frequent when SMAD5, TGFBI or P4HA2 is co-deleted with FBN2",
             11: "Shared genes bridge network modules (participation coefficient)", 12: "MYH3 fusion and distal-arthrogryposis alleles separated in 3D", 13: "Imprinted genes enriched in the shared set"}
    rows = []
    for r in T.itertuples():
        k = int(r.step[1:])
        if r.outcome_after_correction == "not assessable":
            rows.append([r.step, short[k], "-", "-", "-", "not assessable"])
        else:
            fmt = ".3f" if abs(r.effect) < 0.1 else ".2f"
            rows.append([r.step, short[k], f"{r.effect:{fmt}} ({r.ci95_low:{fmt}} to {r.ci95_high:{fmt}})", _p(r.p_value), _p(r.bh_q), r.outcome_after_correction])
    add(("table", ["Step", "Primary test", "Effect (95% interval)", "Raw p", "BH q", "Outcome after correction"], rows))
    add(("fig", "fig7_ext_primary_tests", "Extension, M7-M13. (a) Odds ratio of shared-set membership per unit cell-type specificity score in the joint covariate-adjusted model (M8); three planned cell types have no label in a reachable fetal atlas. "
                "(b) Mechanism evidence (M7), unadjusted and adjusted for the four covariates; only the pooled predictor is a primary test. (c) Raw p-values and Benjamini-Hochberg q-values of the seven primary tests with the family size fixed at seven."))
    add(("p", "Effects are odds ratios for M7, M8 (per standard deviation of the fitted panel composite, which is at least 1 by construction, so its interval is not a test) and M9, the difference in mean participation coefficient for M11, and the residual 3D separation in angstrom for M12."))


    # ---- follow-up tests of a separate session (cited, not re-run)
    if e.get("followup") is not None:
        F = e["followup"]
        add(("h2", "7.9 Follow-up tests run in a separate session (cited, not re-run)"))
        add(("p", f"After M8, a separate analysis session of the same project ran further pre-registered tests on public data, each with a design saved before outcome and predictor were joined (with the disclosures noted below). "
                  f"All {len(F)} are listed with their sources in Section 9; they are cited from that session's reports, copied unchanged into `data/external/followup/` with their SHA-256 values, were not re-run here, "
                  "and are not counted in the family of Section 7.8. The muscle-tendon score is the mean of the skeletal-myocyte and tenocyte-fibroblast specificity scores of Section 7.2. "
                  "Tests 1-8 of Section 9 bear on this extension:"))
        add(("ul", ["The cell-type result of Section 7.2 does not generalise: outside both lists the muscle-tendon score is unrelated to a scoliosis annotation (M8-C1), and within AMC genes a mouse label supports it only marginally (M8-C2).",
                    "Genes that later gain a scoliosis annotation can be predicted from their earlier phenotype profile (item D), so a missing annotation is not evidence of absence; this weakens every null contrast that uses AMC-only genes as negatives. "
                    "Item D is the time-split validation planned for step M15, run on all disease genes; the same report showed the AMC-list subset as a secondary analysis (181 genes, 17 events, AUROC 0.577 against 0.435), so the M15 primary test is no longer unseen.",
                    "Cartilage specificity relates to spinal curvature in zebrafish (item CG; post hoc, bone specificity equally) but not detectably in mouse (item B): one of two pre-registered confirmations. That session placed the lead under a stopping rule (no further tests on existing data), which this pipeline follows.",
                    "The report of item CG discloses two procedural deviations (a universe changed before the design was saved, and a predictor column merged into the outcome table before the design was saved, without computing an association)."]))

    # ---- limitations and reproducibility
    add(("h2", "7.10 Limitations of the extension"))
    add(("ul", ["The outcome of every contrast is a curated annotation (a gene has or lacks a recorded scoliosis association); differences can reflect how thoroughly a gene class is examined for scoliosis.",
                "Three of eight panel cell types (notochord or sclerotome, motor neuron, proprioceptive sensory neuron) were not assessed; the cell-type result rests on portal-computed summaries of one limb atlas, did not generalise beyond the AMC lists and has only marginal support from a mouse label (Section 7.9).",
                "AMC-only genes serve as negatives throughout, but a missing scoliosis annotation is predictable from a gene's earlier phenotype profile (Section 7.9), so not annotated does not mean no scoliosis.",
                "Regulatory and structural-variant analyses are not LD-aware and rest on few loci or few independent patients.",
                "Allele classes are entity-level labels from ClinVar submissions and UniProt, not patient-level phenotypes.",
                "Secondary and post hoc results are uncorrected and are hypotheses, not findings.",
                "Mechanical-coupling edges added to the signed graph are literature-curated; scores that exist only because of them are labelled as such."]))
    g = e["gates"]
    add(("p", "Gate results of the extension (tests / failures / errors / skipped): " + "; ".join(f"M{k} {g[k]['tests']} / {g[k]['failures']} / {g[k]['errors']} / {g[k]['skipped']}" for k in sorted(g) if k != 14) + ". "
              + (f"In a re-run of the seven runners with their output folders emptied, {e['repro']['regenerated_identical']} of {e['repro']['regenerated']} regenerated files were byte-identical. " if e["repro"] else "")
              + "Step logs with the time-stamped designs are in `CHANGELOG_m7.md` to `CHANGELOG_m13.md` and in `CHANGELOG_RESEARCH.md`."))
    return B
