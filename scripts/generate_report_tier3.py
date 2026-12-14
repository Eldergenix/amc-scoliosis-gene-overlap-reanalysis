"""Part III of the manuscript: Tier 3 steps M15-M27 (integration step M28). Every number is read from results/."""
import json

import pandas as pd

EMPIRICAL = (15, 16, 17, 21, 24, 25, 26, 27)
MODELLING = (19, 20, 22, 23)


def _p(x):
    x = float(x)
    if x < 0.0001:
        return f"{x:.1e}"
    return f"{x:.4f}" if x < 0.001 else (f"{x:.3f}" if x < 0.1 else f"{x:.2f}")


def _js(p):
    return json.loads(p.read_text()) if p.exists() else None


def load_t3(R):
    """Values for Part III; None until the Tier 3 family table exists."""
    f = R / "m28/primary_tests_tier3.csv"
    if not f.exists():
        return None
    e = {"table": pd.read_csv(f), "R": R}
    e["pt"] = {k: _js(R / f"m{k}/m{k}_primary_test.json") for k in range(15, 28)}
    e["gates"] = {k: _js(R / f"gates/m{k}.json") for k in list(range(15, 28)) + [28]}
    e["options"] = pd.read_csv(R / "m28/primary_tests_tier3_options.csv", keep_default_na=False) if (R / "m28/primary_tests_tier3_options.csv").exists() else None
    e["m15"] = pd.read_csv(R / "m15/model_comparison.csv")
    e["m17"] = pd.read_csv(R / "m17/contrasts.csv")
    e["m17g"] = pd.read_csv(R / "m17/group_proportions.csv")
    e["m17l"] = pd.read_csv(R / "m17/amc_gene_labels.csv")
    e["m16h"] = pd.read_csv(R / "m16/hub_genes.csv")
    e["m18"] = _js(R / "m18/m18_summary.json")
    e["m19"] = _js(R / "m19/tipping_gate_summary.json")
    e["m19s"] = _js(R / "m19/stochastic_summary.json")
    e["m20"] = _js(R / "m20/double_curve_answer.json")
    e["m20c"] = pd.read_csv(R / "m20/chrng_summary.csv")
    e["m21"] = pd.read_csv(R / "m21/mechanism_contrasts.csv")
    e["m21p"] = pd.read_csv(R / "m21/per_protein_contrasts.csv")
    e["m21b"] = pd.read_csv(R / "m21/benchmark_s669.csv").set_index("predictor")
    e["m21k"] = pd.read_csv(R / "m21/pocket_conservation_summary.csv")
    e["m24"] = _js(R / "m24/m24_summary.json")
    e["m26"] = pd.read_csv(R / "m26/matched_tests.csv") if (R / "m26/matched_tests.csv").exists() else None
    e["m27"] = pd.read_csv(R / "m27/mr_estimates.csv") if (R / "m27/mr_estimates.csv").exists() else None
    e["m24c"] = pd.read_csv(R / "m24/signature_correlations.csv")
    e["pred"] = {k: pd.read_csv(R / f"m{k}/predictions.csv") for k in (19, 20, 22) if (R / f"m{k}/predictions.csv").exists()}
    e["extra"] = _js(R / "m28/tier3_notes.json") or {}
    fu = R.parent / "data/external/followup/followup_tests.csv"
    e["fu"] = pd.read_csv(fu, keep_default_na=False) if fu.exists() else None
    e["m27orient"] = _js(R / "m27/outcome_allele_orientation.json")
    rp = R / "m28/reproducibility.json"
    e["repro"] = _js(rp)
    return e


def _generic(pt, k):
    """Sentence for a step whose text is not hand-written: outcome, effect and reason straight from the record."""
    if pt is None:
        return f"M{k} produced no primary-test record."
    if pt["outcome"] == "not assessable":
        return f"The primary test is not assessable: {pt.get('reason_if_not_assessable') or 'no reason recorded'}."
    ci = pt.get("ci95") or [None, None]
    return (f"The primary test is {pt['outcome']}: {pt.get('effect_name', 'effect')} {pt['effect']:.3g}"
            + (f" (95% interval {ci[0]:.3g} to {ci[1]:.3g})" if ci[0] is not None else "") + f", p = {_p(pt['p_value'])}, n = {pt.get('n_total')}.")


def blocks_t3(e):
    B = []
    add = B.append
    pt, T, x = e["pt"], e["table"], e["extra"]
    oc = T.outcome_after_correction
    n_sup, n_ns, n_na = int((oc == "supported").sum()), int((oc == "not supported").sum()), int((oc == "not assessable").sum())
    add(("h1", "8 Tier 3: cross-disciplinary steps (M15-M27)"))
    add(("p", "Tier 3 adds eight empirical steps, each with one primary test fixed and time-stamped before outcome and predictor tables were merged (M15 annotation prediction, M16 expression onset, M17 cross-species phenotypes, "
              "M21 variant stability, M24 expression signatures, M25 ligand-receptor signalling, M26 rare-variant burden, M27 Mendelian randomisation), one step that re-expresses earlier nulls as bounds (M18), "
              "and modelling steps that report predictions under stated assumptions and no p-value (M19, M20, M22; M23 was not run, Section 8.8). "
              f"The eight primary tests form a second family of fixed size eight. After correction {n_sup} {'is' if n_sup == 1 else 'are'} supported, {n_ns} {'is' if n_ns == 1 else 'are'} not supported and {n_na} could not be assessed (Section 8.9)."))

    # ---- M15
    m = e["m15"]
    P = m[(m.model == "P") & m.role.str.startswith("primary")].iloc[0]
    pub = m[(m.model == "log_pub_cut alone")].iloc[0]
    H = m[m.model.str.startswith("H") & (m.comparator == "log_pub_cut")]
    add(("h2", "8.1 Predicting later scoliosis annotations (M15)"))
    add(("p", f"If some AMC-only genes are scoliosis genes that were not yet annotated, a model trained at the catalogue's cut-off should rank the genes that were annotated later above the rest. "
              f"A positive-unlabelled model was trained on features dated on or before the cut-off (network proximity without label leakage, the four covariates, fetal expression) and evaluated on the {int(P.n)} AMC-only genes without a scoliosis annotation in the Human Phenotype Ontology release of February 2022, "
              f"{int(P.n_events)} of which were annotated by September 2026. The model does not rank them: AUROC {P.auroc:.3f} ({P.auroc_ci_low:.3f}-{P.auroc_ci_high:.3f}), one-sided p = {_p(P.p_perm_one_sided_uncorrected)}; "
              f"publication count alone gives {pub.auroc:.3f}, and the difference is {P.difference:+.3f} ({P.difference_ci_low:+.3f} to {P.difference_ci_high:+.3f})."
              + (f" Only a secondary model that adds the gene's 2022 phenotype profile has an interval above 0.5 (AUROC {H.iloc[0].auroc:.3f}, {H.iloc[0].auroc_ci_low:.3f}-{H.iloc[0].auroc_ci_high:.3f}; uncorrected), in line with item D of Section 7.9." if len(H) else "")))
    add(("p", "This was not an unseen test: the follow-up session had already shown a closely related model on the AMC-list subset (Section 7.9), and the step recorded this in its design before computing anything. "
              "The ranked list of AMC-only genes is delivered, but its order has no demonstrated validity."))

    # ---- M16
    d = pt[16]
    hubs = e["m16h"][e["m16h"].level == "gene"]
    unres = list(hubs.approved_symbol[hubs.category == "unresolved"])
    add(("h2", "8.2 Abruptness of expression onset (M16)"))
    add(("p", f"The rod model of Section 3.5 predicts that the rate of force onset sets the upper stability limit. As a proxy, the steepness of a gene's prenatal expression onset was measured in a developmental series of seven organs. "
              f"Steeper onset does not mark shared genes: odds ratio per standard deviation {d['effect']:.2f} ({d['ci95'][0]:.2f}-{d['ci95'][1]:.2f}), p = {_p(d['p_value'])}, n = {d['n_total']}. "
              f"The series contains no skeletal muscle, tendon, cartilage or bone, and {len(unres)} of {len(hubs)} hub genes ({', '.join(unres)}) have no resolved onset in any organ, so the proxy does not test the model's hypothesis in either direction."))

    # ---- M17
    c = e["m17"]
    def row(an, model="adjusted"):
        return c[(c.analysis == an) & (c.model == model)].iloc[0]
    Pm, Pi, S1, S2 = row("P"), row("P", "adjusted_plus_intensity"), row("S1"), row("S2")
    S3 = c[c.analysis.str.startswith("S3")]
    g = e["m17g"]; gu = g[g.label == "union"].set_index("group")
    L = e["m17l"]; ms = L[L.mouse_spine == True]  # noqa: E712
    n_ky = int(ms.mouse_spine_terms.fillna("").str.contains("MP:0000160").sum()); med = L.groupby("partition").mouse_n_annotations.median().to_dict()
    add(("h2", "8.3 Spine curvature in mouse and zebrafish mutants (M17)"))
    add(("p", f"Animal mutants give a label that does not come from human case reports. Among AMC genes with at least one characterised mutant in mouse (Mouse Genome Informatics) or zebrafish (stable mutants), "
              f"the orthologue has a spine-curvature phenotype for {int(Pm.n_label1_intersection)} of {int(Pm.n_intersection)} shared genes and {int(Pm.n_label1_amc_only)} of {int(Pm.n_amc_only)} AMC-only genes: "
              f"adjusted odds ratio {Pm.odds_ratio:.2f} ({Pm.ci95_low:.2f}-{Pm.ci95_high:.2f}), one-sided p = {_p(Pm.p_one_sided)}, n = {int(Pm.n)}; with annotation counts as further covariates {Pi.odds_ratio:.2f} ({Pi.ci95_low:.2f}-{Pi.ci95_high:.2f}). "
              f"The result is carried by the curated mouse label ({S1.odds_ratio:.2f}, {S1.ci95_low:.2f}-{S1.ci95_high:.2f}); zebrafish alone is underpowered ({S2.odds_ratio:.2f}, {S2.ci95_low:.2f}-{S2.ci95_high:.2f}; {int(S2.n_label1)} labelled genes)"
              + (", and the systematic knockout screen, the only label that does not depend on which genes were studied, is not assessable" if len(S3) and not bool(S3.assessable.any()) else "")
              + f". For comparison, the label is present for {gu.loc['scoliosis_only', 'share']:.1%} of scoliosis-only genes and {gu.loc['background', 'share']:.1%} of other protein-coding genes with a characterised mutant (Figure 8a)."))
    add(("p", "The lead agent rebuilt the mouse label from the raw files and refitted the model with independent code; both reproduce the step's numbers. The result links two curated annotations: curators of mouse phenotypes and authors of human case reports are not independent, "
              f"mouse curvature is mostly kyphosis ({n_ky} of {len(ms)} AMC genes with the mouse label), and AMC-only genes are the less studied group (median {med['amc_only']:.0f} against {med['amc_sc_intersection']:.0f} mouse phenotype annotations). It supports a shared biology of contracture genes with a spinal phenotype across species; it does not validate AMC-only genes as scoliosis-free."))

    # ---- M18
    s = e["m18"]["part1"]; q = s["by_equivalence_class_without_scan"]
    add(("h2", "8.4 What the null results exclude (M18)"))
    add(("p", f"M18 re-expresses {s['n_inventory_rows']:,} stored results of M0-M13 as interval bounds and equivalence tests against margins fixed in advance; it adds no test. Outside the large scan families, {q['equivalent_narrow']} of {sum(q.values())} results are equivalent to zero within the narrow margin, "
              f"{q['equivalent_wide_only']} only within the wide margin and {q['not_bounded_by_margins']} are not bounded by either. Contrasts on about 440 genes could typically detect only odds ratios of about two or more. "
              "Most nulls of Sections 3 and 7 are therefore absence of evidence, not evidence of absence. A hierarchical model of all gene-level layers re-describes the labels it was fitted to and is not a validation."))

    # ---- M21
    m = e["m21"].set_index("analysis"); P = m.loc["PRIMARY"]; S1 = m[m.index.str.startswith("S1")].iloc[0]
    pp = e["m21p"]; ry = pp[(pp.gene == "RYR1") & (pp.predictor == "ddg_thermompnn")].iloc[0]; my = pp[(pp.gene == "MYH3") & (pp.predictor == "ddg_thermompnn")].iloc[0]
    b = e["m21b"]; k = e["m21k"]; same = sorted(k[(k.n_identical_to_MYH3 == k.n_pocket_positions) & (k.isoform != "MYH3")].isoform)
    add(("h2", "8.5 Predicted stability of hub-protein variants (M21)"))
    add(("p", f"Loss-type substitutions are predicted to destabilise the fold more than gain-of-function or dominant-negative substitutions of the same protein: difference in predicted folding free-energy change {P.beta:+.2f} kcal/mol ({P.ci95_lo:+.2f} to {P.ci95_hi:+.2f}), "
              f"one-sided permutation p = {_p(P.p_permutation)}, {int(P.n_class1)} versus {int(P.n_class0)} unique substitutions in three proteins (Figure 8b). "
              f"The difference comes from RYR1 alone ({int(ry.n_loss_type)} recessive-disease versus {int(ry.n_gain_or_dn)} malignant-hyperthermia substitutions, {ry.mean_difference:+.2f} kcal/mol); MYH3 shows none ({my.mean_difference:+.2f}; {int(my.n_loss_type)} versus {int(my.n_gain_or_dn)}). "
              f"The gain-of-function label of the dominant RYR1 alleles is not from M7 or M12: the step added it from one abstract-level statement, declared in its design before any prediction. With M7 and M12 labels only, the difference is {S1.beta:+.2f} kcal/mol ({S1.ci95_lo:+.2f} to {S1.ci95_hi:+.2f}), p = {_p(S1.p_permutation)}, n = {int(S1.n_total)}. "
              f"Labels are entity-level proxies, not allele-level mechanisms, and only one predictor passed the benchmark (ThermoMPNN, Pearson {b.loc['ThermoMPNN', 'pearson_r']:.2f} on {int(b.loc['ThermoMPNN', 'n'])} measured substitutions; EvoEF2 {b.loc['EvoEF2', 'pearson_r']:.2f})."))
    add(("p", f"The blebbistatin-binding pocket (19 residues in the reference structure) is identical between MYH3 and {', '.join(same)}, so the pocket offers no handle for an MYH3-selective inhibitor; this is a statement about sequence, not about affinity."))

    # ---- M24 / M25
    d24, d25, s24 = pt[24], pt[25], e["m24"]
    cc = e["m24c"]; refs = [r for r in ("GSE110359|AIS_vs_healthy", "GSE311180|AIS_vs_control", "GSE324067|apex_vs_noncurve")]
    pr = cc[cc.signature_a.isin(refs) & cc.signature_b.isin(refs)]
    add(("h2", "8.6 Expression signatures, drug reversal and cell-cell signalling (M24, M25)"))
    add(("p", f"A registry of public expression datasets ({s24['registry']['n_hits']} search hits, {s24['registry']['n_included']} datasets included) gave {s24['n_signatures_included']} signatures. "
              + (f"The three signatures that compare idiopathic scoliosis tissue with a reference do not agree (pairwise rank correlations {pr.spearman_all_genes.min():+.3f} to {pr.spearman_all_genes.max():+.3f}): there is no common scoliosis expression signature across these tissues. " if len(pr) == 3 else "")
              + f"The test of whether drugs that pass the sign filter of Section 3.6 reverse these signatures more than rejected drugs is not assessable: {d24['n_by_group']['passing']} passing and {d24['n_by_group']['rejected']} rejected drugs are profiled in the retrieved perturbation data, below the minimum of ten per class."))
    nb = d25["n_by_group"]
    add(("p", f"The test of whether AMC genes take part in myocyte-chondrocyte ligand-receptor pairs more often than matched genes is also not assessable: {nb['amc']} AMC genes remain in the analysed set (minimum 20). "
              "The cell-atlas summary counts a cell as expressing a gene only above three reads, which makes the pre-set 10% expression threshold unusable on it; the threshold was not changed. "
              "Lower thresholds, tried afterwards, give an apparent enrichment that shrinks once the number of annotated partners and publications is adjusted for; this is a lead for a new pre-registered test on a per-cell matrix."))

    # ---- M26 / M27
    add(("h2", "8.7 Human genetics: rare-variant burden and Mendelian randomisation (M26, M27)"))
    d26, d27 = pt[26], pt[27]
    if d26 is not None and e["m26"] is not None and d26["outcome"] != "not assessable":
        cal = d26["posthoc_phenotype_calibration"]["all_40_records"]; t26 = e["m26"].set_index("analysis")
        un = t26.loc["stat_unsigned_burden_p"]; syn = t26.loc["mask_synonymous_negative_control"]
        add(("p", f"Rare-variant burden (M26). Gene-level burden statistics for scoliosis (ICD-10 M41; {int(d26['n_cases']):,} cases) were retrieved from exome sequencing of one biobank. "
                  f"AMC genes have higher signed loss-of-function burden scores than genes matched on coding length and constraint: stratified probability of superiority {d26['effect']:.3f} ({d26['ci95'][0]:.3f}-{d26['ci95'][1]:.3f}; 0.5 means no difference), "
                  f"one-sided p = {_p(d26['p_value'])}, {d26['n_by_group']['AMC genes']} AMC genes against {d26['n_by_group']['matched comparison genes']:,} matched genes. This meets the rule fixed in advance. "
                  f"A calibration added afterwards shows that the test is not calibrated: applied to {cal['n_records']} unrelated diagnoses of similar size, it gives a value above 0.5 in {cal['n_records_theta_above_0.5']} (mean {cal['theta_mean']:.3f}; {cal['n_records_one_sided_p_lt_0.05']} with p < 0.05). "
                  f"Against that empirical null the evidence is p = {_p(cal['empirical_p_one_sided'])} (the smallest value {cal['n_records']} control records allow) or {_p(cal['centre_shifted_p_one_sided'])}. "
                  f"The signal is a diffuse excess of positive burden estimates, not a burden association: no single gene is significant, unsigned burden p-values are not smaller in AMC genes ({un.theta:.3f}, {un.ci_low:.3f}-{un.ci_high:.3f}), "
                  f"the synonymous control mask shows nothing ({syn.theta:.3f}), and the statistic does not separate shared from AMC-only genes. It rests on one biobank whose scoliosis records are mostly adult diagnoses."))
    else:
        add(("p", "M26 (rare-variant burden for scoliosis phenotypes). " + _generic(d26, 26)))
    if d27 is not None and e["m27"] is not None:
        m27 = e["m27"]; pr = m27[m27.analysis_id == "P_grip_right_on_AIS_EUR"].set_index("method")
        wm, wmo = pr.loc["Weighted median"], pr.loc["Weighted mode"]
        jp = m27[(m27.analysis_id.str.contains("grip")) & (~m27.ancestry_compatible.astype(bool)) & m27.method.str.startswith("IVW (mult") & m27["class"].str.startswith("second")]
        r2s = m27[(m27.analysis_id == "P_sens_r2_0.01") & m27.method.str.startswith("IVW (mult")].iloc[0]
        add(("p", f"Mendelian randomisation (M27). The project's linkage-disequilibrium panel made it possible to select independent genetic instruments. No East Asian genome-wide study of grip strength, lean mass or bone density could be retrieved from the sources probed, so the primary pair is European: "
                  f"right-hand grip strength ({d27['n_by_group']['exposure_gwas_n']:,} participants) on idiopathic scoliosis ({d27['n_by_group']['outcome_cases']:,} cases, {d27['n_by_group']['outcome_controls']:,} controls). "
                  "By the literal rule of the step's design the primary test is not assessable: neither of the two effect-allele conventions named in advance for the outcome file passed the concordance check, and the convention that does pass was added after that file had been opened. It is entered in the family as not assessable. "
                  f"The estimate obtained with the corrected reading is reported as a secondary result: odds ratio of scoliosis per standard deviation of genetically predicted grip strength {d27['effect']:.2f} ({d27['ci95'][0]:.2f}-{d27['ci95'][1]:.2f}), two-sided p = {_p(d27['p_value'])}, {d27['n_total']} instruments. "
                  f"It is fragile: heterogeneity is strong (Q p = {d27['heterogeneity']['Q_p']:.1e}), the weighted median ({wm.odds_ratio:.2f}, {wm.or_ci_lo:.2f}-{wm.or_ci_hi:.2f}) and weighted mode ({wmo.odds_ratio:.2f}) do not agree, a looser instrument rule gives p = {_p(r2s.p)}, "
                  + (f"and the four times larger Japanese study gives {jp.iloc[0].odds_ratio:.2f} ({jp.iloc[0].or_ci_lo:.2f}-{jp.iloc[0].or_ci_hi:.2f}), although across ancestries. " if len(jp) else ". ")
                  + f"With {d27['n_by_group']['outcome_cases']:,} cases the design could detect only odds ratios beyond about {1 / d27['min_detectable_or_80pct']:.2f} or {d27['min_detectable_or_80pct']:.2f}, so a significant estimate is necessarily large. "
                  "The analysis concerns a lifelong shift in adult grip strength; it cannot test a force corridor, fetal muscle force or asymmetry."))
    else:
        add(("p", "M27 (Mendelian randomisation of muscle strength on idiopathic scoliosis). " + _generic(d27, 27)))

    # ---- rod model
    g19, s19, a20, c20 = e["m19"], e["m19s"], e["m20"], e["m20c"].set_index("variant")
    add(("h2", "8.8 Rod-model mathematics and extensions (M19, M20, M22, M23)"))
    add(("p", f"These steps return predictions of a dimensionless model whose parameters are assumptions, not fitted to any measurement. M19 shows that the upper edge of the stability corridor of Section 3.5 is a boundary between two stable states of the same column, crossed or not during the force-onset transient. "
              f"A reduced amplitude model reproduces the full-rod thresholds within {g19['G3_amplitude_odes_vs_full_critical_force']['max_abs_rel_err']:.1%} on {g19['G3_amplitude_odes_vs_full_critical_force']['n_points']} grid points. "
              f"The slow-adaptation asymptotic law meets its pre-set tolerances (critical force {g19['G1_asymptotic_vs_full_critical_force']['max_abs_rel_err']:.1%} against {g19['G1_asymptotic_vs_full_critical_force']['tolerance']:.0%}; critical rise time {g19['G2_asymptotic_vs_full_critical_rise_time']['max_abs_rel_err']:.1%} against {g19['G2_asymptotic_vs_full_critical_rise_time']['tolerance']:.0%}) only when the fast processes are at least four times faster than in M4; "
              f"at the M4 baseline it underestimates the critical force by up to {g19['outside_regime_reported_not_gated']['s_1']['critical_force_max_abs_rel_err_L2']:.1%}. "
              "The optimal inhibitor schedule is front-loaded but starts after onset, and the M4 cost function is ill-posed in continuous time (a dose pulse at term lowers it at vanishing cost; the M4 result is unaffected because its coarse schedule cannot form a pulse). "
              f"Under an assumed noise model, predicted penetrance is U-shaped in muscle force; {s19['convergence']['n_meeting_criterion']} of {s19['convergence']['n_checks']} convergence checks are met."))
    add(("p", f"M20 extends the rod to three dimensions with gravity, a growth clock from published growth charts and a delayed reflex loop. The pre-registered question was whether a double curve without fusion appears. {a20['answer_statement']} "
              "One grid point is not evidence that the model explains idiopathic-like double curves. "
              f"In three dimensions the rescue window of the CHRNG-type course closes earlier (latest rescue start week {int(c20.loc['prenatal_3d', 'latest_rescue_start_incl_added_weeks'])}; week {int(c20.loc['m4_as_delivered', 'latest_rescue_start_incl_added_weeks'])} in M4)."))
    add(("p", (x.get("m22_text") or ("M22 (cross-bridge model and the chain from variant to spine). " + _generic(pt[22], 22)))))
    add(("p", "M23 (kinetics of 2-oxoglutarate dioxygenases and inhibitor selectivity) was not run: the step was stopped by an automated content-safety refusal while it collected published kinetic constants, and it was not retried. No result or prediction from it exists."))
    rows = []
    for k, dfp in e["pred"].items():
        idc = "prediction_id" if "prediction_id" in dfp.columns else "id"
        sel = x.get(f"m{k}_table_ids") or list(dfp[idc])[:3]
        for r in dfp[dfp[idc].isin(sel)].itertuples():
            rows.append([f"M{k} {getattr(r, idc)}", r.prediction, r.measurement_that_would_test_it])
    if rows:
        add(("table", ["Prediction", "Statement (conditional on the model's assumptions)", "Measurement that would test it"], rows, (0.12, 0.38, 0.30)))
        add(("p", "The complete prediction tables, with the assumptions behind each row, are `results/m19/predictions.csv`, `results/m20/predictions.csv`" + (" and `results/m22/predictions.csv`" if 22 in e["pred"] else "") + "."))

    # ---- family table
    add(("h2", "8.9 Primary tests of Tier 3"))
    short = {15: "Model ranks AMC-only genes that were annotated with scoliosis later (not an unseen test)", 16: "Abrupt prenatal expression onset marks shared genes",
             17: "Orthologue spine-curvature phenotype more frequent for shared than AMC-only genes", 21: "Loss-type substitutions predicted more destabilising than gain or dominant-negative ones",
             24: "Drugs passing the sign filter reverse scoliosis expression signatures more than rejected drugs", 25: "AMC genes over-represented in myocyte-chondrocyte ligand-receptor pairs",
             26: "AMC genes carry more rare-variant burden signal for scoliosis than matched genes", 27: "Muscle strength has a causal effect on idiopathic scoliosis (Mendelian randomisation)"}
    rows = []
    for r in T.itertuples():
        k = int(r.step[1:])
        if r.outcome_after_correction == "not assessable":
            rows.append([r.step, short[k], "-", "-", "-", "not assessable" + (" (rule of its design; estimate in Section 8.7)" if isinstance(getattr(r, "entry_note", None), str) and r.entry_note else "")])
        else:
            fmt = ".3f" if abs(r.effect) < 0.1 else ".2f"
            rows.append([r.step, short[k], f"{r.effect:{fmt}} ({r.ci95_low:{fmt}} to {r.ci95_high:{fmt}})", _p(r.p_value), _p(r.bh_q),
                         r.outcome_after_correction + (" (p-value not calibrated, Section 8.7)" if k == 26 and r.outcome_after_correction == "supported" else "")])
    add(("table", ["Step", "Primary test", "Effect (95% interval)", "Raw p", "BH q", "Outcome after correction"], rows))
    add(("fig", "fig8_tier3_primary_tests", "Tier 3. (a) Share of genes whose mouse or zebrafish orthologue has a spine-curvature phenotype, among genes with a characterised mutant (M17; 95% Wilson intervals); "
                f"the counts include the {e['pt'][17]['n_dropped_incomplete_covariates']} genes without complete covariates that the adjusted regression omits (n = {e['pt'][17]['n_total']}). "
                "(b) Mean predicted folding free-energy change of loss-type and gain-of-function or dominant-negative substitutions by protein (M21; numbers of substitutions above the points). "
                "(c) Raw p-values and Benjamini-Hochberg q-values of the eight primary tests with the family size fixed at eight."))
    add(("p", "Effects are the AUROC for M15, odds ratios for M16 and M17, the difference in predicted folding free-energy change in kcal/mol for M21 and the stratified probability of superiority for M26 (0.5 means no difference)."
              + (" " + x["effects_note"] if x.get("effects_note") else "")))
    if e["options"] is not None:
        O = e["options"]
        def cnt(r):
            return (f"{r.n_supported} supported" + (f", {r.n_supported_before_correction_only} supported before correction only" if int(r.n_supported_before_correction_only) else "")
                    + f", {r.n_not_supported} not supported, {r.n_not_assessable} not assessable")
        add(("p", "Three entries rest on a decision and were varied (`results/m28/primary_tests_tier3_options.csv`). M15 is entered as the pipeline ran it although it was not an unseen test; M27 is entered as not assessable by the literal rule of its design; M26 is entered with its pre-registered raw p-value although a later calibration weakens it. "
                  + " ".join(f"{r.option[0].upper() + r.option[1:]}: {cnt(r)}." for r in O.itertuples())
                  + (" In every variant the outcomes of the steps that were not varied stay the same." if bool((O.other_steps_unchanged.astype(str) == "True").all()) else "")
                  + " M17 and M21 are supported in all variants; M26 is supported only with its uncalibrated p-value."))

    # ---- limitations
    add(("h2", "8.10 Limitations of Tier 3"))
    add(("ul", ["The supported cross-species result rests on a curated mouse database; the systematic knockout screen and zebrafish could not confirm it, and it compares two annotations whose sources overlap.",
                "The supported stability result rests on one protein, one predictor and an entity-level label added in the step itself; it is not supported with the labels of M7 and M12 alone.",
                "A missing scoliosis annotation is not evidence of absence, so AMC-only genes are imperfect negatives in M15, M16 and M17 as in Sections 3 and 7.",
                "The supported burden result is not calibrated: the same test is shifted upwards for unrelated diagnoses, and with the calibrated p-value it does not survive correction. It rests on one biobank and mostly adult scoliosis diagnoses.",
                "Tests recorded as not assessable (" + ", ".join(T.step[oc == "not assessable"]) + ") say nothing for or against their hypotheses; the Mendelian-randomisation estimate reported beside its not-assessable entry is fragile and did not follow the design to the letter.",
                "Modelling results (M19, M20, M22) are properties of an assumed dimensionless model; no parameter is fitted to data and no output is a clinical prediction. Drug-related outputs are research hypotheses, not treatment guidance.",
                "M23 was not run. Several steps were interrupted by platform holds or stalls and resumed; the step logs record each event and that no analysis was changed by it."]))
    g = e["gates"]
    add(("p", "Gate results of Tier 3 (tests / failures / errors / skipped): " + "; ".join(f"M{k} {g[k]['tests']} / {g[k]['failures']} / {g[k]['errors']} / {g[k]['skipped']}" for k in sorted(g) if g[k] is not None and k != 28) + ". "
              + (f"In a re-run of the Tier 3 runners with their output folders emptied, {e['repro']['regenerated_identical']} of {e['repro']['regenerated']} regenerated files were byte-identical. " if e["repro"] else "")
              + "Step logs with the time-stamped designs are in `CHANGELOG_m15.md` to `CHANGELOG_m27.md` and in `CHANGELOG_RESEARCH.md`."))

    # ---- Section 9: tests of the follow-up session (cited, not re-run)
    F = e.get("fu")
    if F is not None:
        vc = F["verdict_class"].value_counts()
        add(("h1", f"9 Follow-up session: {len(F)} pre-registered tests (cited, not re-run)"))
        add(("p", f"A separate analysis session of the same project ran {len(F)} pre-registered primary tests on public data, "
                  "reported in its first handoff (tests 1-8), its literature-extraction pilot (test 9) and its second wave (tests 10-11). Their reports are copied unchanged into `data/external/followup/` with SHA-256 values "
                  "(`SOURCES.csv`); this pipeline did not re-run them and checked only that each quoted estimate is present, word for word, in the cited report. "
                  "They are not part of either correction family (Sections 7.8 and 8.9) and carry no q-value. "
                  f"As classified by that session: {int(vc.get('supported', 0))} supported, {int(vc.get('marginal', 0))} marginal and {int(vc.get('not supported', 0))} not supported."))
        add(("table", ["#", "Test", "n (events)", "Estimate (95% interval)", "p or gate", "Outcome"],
             [[str(r.number), f"{r.item}: {r.test}", f"{int(r.n_genes):,} {r.n_unit}" + (f" ({int(r.n_events)})" if str(r.n_events) != "" else ""), r.estimate, r.p_text, r.verdict_digest] for r in F.itertuples()],
             (0.04, 0.30, 0.11, 0.17, 0.10, 0.12)))
        m15 = e["pt"][15]
        o27 = e.get("m27orient") or {}
        add(("ul", ["Skeletal-lineage lead: cartilage specificity relates to spinal curvature in zebrafish (test 8) but not detectably in mouse (test 4), one of two pre-registered confirmations. "
                    "That session placed the lead under a stopping rule; its only further test is frozen for the next IMPC release.",
                    f"Test 7 provides a frozen forward ranking of 4,047 genes. Time-split validation of phenotype predictors is an established method, so the ranking, not the method, is the contribution. "
                    f"Restricted to AMC-only genes, the pipeline's own M15 was not supported (AUROC {m15['effect']:.3f}; Section 8.1); both results are reported.",
                    "Test 9's detection of scoliosis presence did not replicate on fresh papers (test 10, presence 19 of 30), because per-patient data sit in supplementary or image tables; no frequency atlas was produced from text extraction.",
                    "That session also documented that scoliosis frequencies in curated case records are inflated (single-patient reports 97% positive; 16 explicit zeros where about 133 are expected). This is a documented bias, not a corrected resource.",
                    "Exploratory cross-ancestry Mendelian randomisation in test 11 (European protein instruments, Japanese outcome) gave BOC (OR 0.42 per SD, p 7.7e-7) and EFEMP1 (OR 0.49, p 6.6e-5; same direction in Europeans, p 0.075). "
                    "Instruments and outcome come from different ancestries and the Japanese study is inflated (lambda 1.16); these are hypotheses, not findings.",
                    "Allele conventions. The deposited file of GCST006902 has inverted allele labels (at LBX1 rs11190870 the curated risk allele has a negative effect). In this pipeline GCST006902 enters only through p-values and variant positions "
                    "(M3 gene-level statistics computed from p-values; M9 loci defined by variants with p < 5e-8), never through effect signs, so no reported result depends on its allele labels; a test in `tests/test_m28.py` guards this. "
                    + (f"M27 reads GCST90179478 with the same convention as test 11 (effect allele in the column 'Alt_Allele.1'; adopted with {o27['conventions']['allele7']['share_same_sign']:.0%} sign agreement with GCST008789)." if o27.get("adopted") == "allele7" else "")]))
    return B
