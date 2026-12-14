"""M29: registered items (frozen predictions) and their scoring rules -- the design of step M29, written as code.

Every item states the claim with its direction, the data that will score it, how a new release or report is recognised,
the statistic, threshold, minimum counts and what counts as confirmed / refuted / not assessable.  Nothing here reads
data.  `scripts/score_registered.py` implements the rule types named in ``rule_type``.

Group A: gene-level predictions scored on future database releases (D-HPO-FWD, CG-IMPC frozen by the follow-up
session; M17-IMPC and M26-REPL newly written by M29 because the finished steps M17 and M26 imply them).
Group B: rows of results/m19, m20, m22 predictions.csv.  These are predictions of a DIMENSIONLESS rod model whose
parameters are assumptions, not fits (M22 adds a cross-bridge model fed with measured kinetics).  Only their
qualitative or ordinal content is scored; numerical model values are reported next to any measurement, never tested
as such unless the quantity is itself dimensionless and named in the row (M22 force ratios).
"""
from __future__ import annotations

FREEZE_DATE = "2026-12-01"            # internal registration freeze (UTC calendar date of this design)
FIRST_NEW_DATE = "2026-12-02"         # first calendar day on which a release or publication counts as new
LAST_SCORING_DATE = "2031-12-31"      # last day on which an item can be scored; afterwards 'not assessable'
ALPHA = 0.05

POST_FREEZE = ("Only data first released or published on or after {d} (UTC) count; data released or published "
               "earlier, and data used to build or calibrate the prediction, never count.").format(d=FIRST_NEW_DATE)
EXTERNAL_TIMESTAMP_RULE = (
    "If the package is uploaded to an external registry after a qualifying release or report has appeared, the "
    "reference state moves to the latest release (or the publication date) existing at the external timestamp, so "
    "that every scored outcome postdates the external timestamp; the score relative to the internal freeze is "
    "reported next to it, labelled 'internally registered only'.")

MEASUREMENT_SOURCE = ("First peer-reviewed article or public dataset with a publication date of record on or after "
                      f"{FIRST_NEW_DATE} that reports the named measurement with the per-unit values or counts the "
                      "statistic needs. If several qualify, the earliest by publication date is the scored report; "
                      "later reports are listed as additional and do not change the verdict.")
MEASUREMENT_NEW = ("Publication date of record (journal online date, or repository deposit date for datasets) on or "
                   f"after {FIRST_NEW_DATE}; reports citing data collected and published earlier are not new.")
DIMLESS = "dimensionless model prediction; rod parameters are assumptions, not fitted to data"
CHAIN = ("chain of a cross-bridge model fed with measured MYH3 kinetics and the dimensionless M4 rod model; rod "
         "parameters are assumptions, not fitted to data")
LIT_MAY_EXIST = ("measurements of this type may already exist in the published literature; they were not consulted "
                 "to make the prediction and do not count (post-freeze reports only)")
NONE_KNOWN = "no measurement of this design is known to the project (not searched systematically); post-freeze only"

BIN = "binomial_proportion"

# --------------------------------------------------------------------------------------------- Group A (releases)
GROUP_A = [
    dict(
        item_id="D-HPO-FWD", origin="frozen by the follow-up session (test D, design 2026-11-30T04:49:05Z)",
        source_step="follow-up test D (time-split prediction of HPO scoliosis annotation)",
        prediction_files=["gp_forward_predictions_2026.csv"], source_row="whole file (4,047 ranked genes)",
        claim=("Among the 4,047 protein-coding genes annotated in HPO v2026-09-01 without a retained scoliosis "
               "annotation, genes with a higher frozen `score` are more likely to gain a retained scoliosis-branch "
               "annotation (HP:0002650 or a descendant) in a later HPO release."),
        direction="AUROC of `score` > 0.5 (gainers ranked above non-gainers)",
        model_level="empirical gene-level prediction (L2 logistic model trained on HPO 2022->2026 gains)",
        registrable=True, reason_not_registrable="",
        scoring_source=("HPO release files genes_to_phenotype.txt and hp.obo of a GitHub release of "
                        "obophenotype/human-phenotype-ontology (tag vYYYY-MM-DD)."),
        new_data_rule=("A release is new if its GitHub published_at date is on or after " + FIRST_NEW_DATE +
                       " and its tag date is later than that of the reference release R0; hp.obo must carry "
                       "data-version hp/releases/<tag date>."),
        reference_state=("R0 = the latest HPO release published before the freeze (recorded in "
                         "results/m29/release_status_at_registration.json). If R0 is later than v2026-09-01, genes "
                         "with a retained scoliosis-branch annotation in R0 are removed from the scored set (their "
                         "outcome existed before the freeze)."),
        unit="gene (hgnc_id; joined to HPO by NCBI Gene ID = entrez_id of the frozen file, never by symbol)",
        statistic=("Outcome y = 1 if the gene has >= 1 retained scoliosis-branch row in the scoring release S "
                   "(branch = HP:0002650 and its is_a descendants in the hp.obo of S, alt_ids mapped; rows whose "
                   "frequency is 0/n or HP:0040285 are dropped, the kit rule); genes absent from S count as y = 0. "
                   "AUROC of the frozen `score` (mid-ranks for ties). One-sided p from the Mann-Whitney U test "
                   "(normal approximation with tie correction, H1: gainers higher). 95% interval: bootstrap "
                   "percentile, 2,000 resamples within outcome classes, seed 42."),
        rule_type="release_auroc_hpo",
        params=dict(min_events=20, min_nonevents=20, n_boot=2000, seed=42, scoliosis_root="HP:0002650",
                    absent_frequency_rule="frequency matches ^0/\\d+$ or equals HP:0040285"),
        sidedness="one-sided (AUROC > 0.5)", alpha=ALPHA,
        min_counts=">= 20 genes with y = 1 and >= 20 with y = 0 in the scored set",
        look_schedule=("Event-driven, counts only: at each HPO release with tag date on or after 2027-12-01, the "
                       "number of scored-set genes with y = 1 is counted from hgnc_id alone (scores not read). The "
                       "first release with >= 20 events is the scoring release S and is scored once. About 28 gains "
                       "per year were seen in the 2022->2026 window (129 over 4.5 years), which set the 12-month "
                       "start."),
        confirmed_if="assessable and one-sided p < 0.05 (AUROC > 0.5)",
        refuted_if="assessable and one-sided p >= 0.05 (the prediction failed at the registered threshold)",
        not_assessable_if=("no HPO release with tag date in 2027-12-01 .. " + LAST_SCORING_DATE + " reaches 20 "
                           "events; or the release files cannot be parsed into gene-level rows by NCBI Gene ID"),
        secondary=("Reported, not deciding: AUROC with the 9 genes whose only 2026 scoliosis rows state absence "
                   "removed; AUROC within genes of the 2022 training universe and outside it; AUPRC against "
                   "prevalence; events in the top 50 / 100 / 200; comparison with annotation depth alone "
                   "(log10(1 + distinct HP:0000118-descendant terms in v2026-09-01), paired bootstrap of the AUROC "
                   "difference, seed 42) because the frozen file carries no baseline score."),
        earliest_scoring_date="2027-12-01", last_scoring_date=LAST_SCORING_DATE,
        outcome_data_status=("not released at the freeze: scoring releases must postdate " + FREEZE_DATE +
                             "; releases between v2026-09-01 and R0 (if any) are reference only and were not "
                             "opened"),
        caveats=("HPO annotation is a curation outcome: a gain means a later curated link, not causation. 'Not "
                 "annotated' is not 'no scoliosis'. The model was trained on 2022->2026 gains; transport to later "
                 "intervals is assumed. The frozen file has no baseline score, so 'better than annotation depth' "
                 "is a secondary comparison only."),
    ),
    dict(
        item_id="CG-IMPC", origin="frozen by the follow-up session (CG Part 2, design 2026-11-30T06:23:41Z)",
        source_step="follow-up test CG Part 2 (prospective test of the skeletal-lineage lead on the next IMPC release)",
        prediction_files=["CG_preregistration_v1.md", "CG_preregistration.md", "cg_impc_r25_xray_genes.csv",
                          "r25_xray_done_case_insensitive.csv", "genomewide_specificity.parquet",
                          "genomewide_covariates.parquet", "harmonized_gene_sets.parquet"],
        source_row="Part 2",
        claim=("Among mouse genes first X-rayed by IMPC after release 25.0, the limb chondrocyte specificity score "
               "of the human orthologue predicts a significant IMPC call in the abnormal-spine-curvature branch "
               "(MP:0004174)."),
        direction="odds ratio per SD of limb_z_chondrocyte > 1",
        model_level="empirical gene-level prediction (frozen predictor values)",
        registrable=True, reason_not_registrable="",
        scoring_source=("IMPC data release > 25.0 at https://ftp.ebi.ac.uk/pub/databases/impc/all-data-releases/"
                        "release-<N>/results/: procedureCompletenessAndPhenotypeHits.csv.gz and "
                        "genotype-phenotype-assertions-ALL.csv.gz; orthology from MGI HMD_HumanPhenotype.rpt current "
                        "on the scoring day."),
        new_data_rule=("Directory release-<N> with N numerically greater than 25.0 whose results/README.md is dated "
                       "on or after " + FIRST_NEW_DATE + "; release 25.0 files are dated 2026-11-13."),
        reference_state=("Frozen: the 5,846 MGI gene IDs with a successful procedure named exactly 'X-ray' in "
                         "release 25.0 (cg_impc_r25_xray_genes.csv), and, added by M29 after the definition check, the "
                         "6,012 MGI IDs with a successful procedure whose name starts with 'X-ray' in any spelling "
                         "(r25_xray_done_case_insensitive.csv; adds 166 genes with only 'X-Ray' or 'X-Ray (GMC)'). "
                         "Genes in either list are never 'new'."),
        unit=("human gene with a one-to-one mouse orthologue (HMD_HumanPhenotype.rpt; Entrez and MGI IDs each with "
              "exactly one partner, the kit rule) whose MGI ID is in NEITHER release-25.0 list and has a "
              "successful procedure whose name starts with 'X-ray' (case-insensitive) in the new release; protein-coding "
              "(locus_group 'protein-coding gene'), on neither Latypova list (in_A and in_S false), with a "
              "non-missing limb_z_chondrocyte and complete M0 covariates"),
        statistic=("y = 1 if the MGI gene has a row in genotype-phenotype-assertions with an MP term in the frozen "
                   "MP:0004174 set (6 terms, MP releases/2026-11-18), any procedure (CG text). Firth logistic "
                   "regression y ~ z(limb_z_chondrocyte) + z(log10 cds_length) + z(log10(1 + pubmed_count)) + "
                   "z(gtex_tau) + z(LOEUF) (z within the analysis set; kit/M0 design). Odds ratio per SD with "
                   "profile-penalized 95% interval; penalized likelihood-ratio test; one-sided p = p_two/2 if "
                   "OR > 1 else 1 - p_two/2."),
        rule_type="release_firth_cg",
        params=dict(min_events=20, mp_terms=["MP:0000069", "MP:0000160", "MP:0000161", "MP:0000162", "MP:0004174",
                                             "MP:0031253"]),
        sidedness="one-sided (OR > 1)", alpha=ALPHA,
        min_counts=">= 20 events (CG text); no minimum on non-events beyond the model being estimable",
        look_schedule=("As frozen: scored once on the first IMPC release after 25.0. M29 ADDENDUM (not in the CG "
                       "text, declared as a deviation): if that release gives < 20 events, the cumulative set of "
                       "genes newly X-rayed after 25.0 is re-counted (events only, no predictor read) at each later "
                       "release, and the first release with >= 20 events is scored once."),
        confirmed_if="assessable and one-sided p < 0.05 with OR > 1",
        refuted_if="assessable and one-sided p >= 0.05",
        not_assessable_if=("fewer than 20 events in every IMPC release up to " + LAST_SCORING_DATE +
                           "; or the files lack the columns Gene Accession Id / Procedure Name: Successful / "
                           "marker_accession_id / mp_term_id"),
        secondary=("Reported, not deciding: CG-literal universe (new-release procedure named exactly 'X-ray', "
                   "same exclusions); calls restricted to X-ray procedures (M17 definition); MP:0004174 "
                   "closure in the MP release current at scoring if it differs from the frozen 6 terms; the result "
                   "on the first release alone when the cumulative rule is used."),
        earliest_scoring_date=FIRST_NEW_DATE, last_scoring_date=LAST_SCORING_DATE,
        outcome_data_status="not released at the freeze (release 25.0 is the latest; see release_status json)",
        caveats=("Stopping rule R2: this is the only remaining test of the skeletal-lineage lead and the only "
                 "place where the chondrocyte score meets an outcome. Its design breached the letter of the "
                 "design-before-merge rule (score merged to count missing values before saving; disclosed in the "
                 "v2 correction). The chondrocyte and osteoblast scores are correlated (0.62); a positive result "
                 "speaks for skeletal-lineage specificity, not chondrocytes alone."),
    ),
    dict(
        item_id="M17-IMPC", origin="new forward prediction written by M29 (implied by the M17 design, secondary S3)",
        source_step="M17 (cross-species spine-curvature label)",
        prediction_files=["harmonized_gene_sets.parquet", "gene_covariates.parquet", "cg_impc_r25_xray_genes.csv",
                          "r25_xray_done_case_insensitive.csv"],
        source_row="S3 (IMPC X-ray label; not assessable in release 25.0: 2/90 vs 3/80)",
        claim=("Among AMC genes whose mouse orthologues are X-rayed by IMPC for the first time after release 25.0, "
               "intersection (AMC and scoliosis) genes receive an X-ray spine-curvature call more often than "
               "AMC-only genes."),
        direction="odds ratio of intersection membership for the IMPC X-ray spine label > 1 (intersection higher)",
        model_level="empirical gene-level prediction (frozen partition and M0 covariates)",
        registrable=True, reason_not_registrable="",
        scoring_source=("IMPC data release > 25.0 (same files as CG-IMPC); mouse orthology from MGI "
                        "HGNC_AllianceHomology.rpt current on the scoring day (M17 rule: all orthologues, logical OR)."),
        new_data_rule="as CG-IMPC",
        reference_state=("Both release-25.0 X-ray lists (5,846 exact-name and 6,012 any-spelling MGI IDs). A human "
                         "gene counts as newly X-rayed if at least one orthologue has a successful X-ray procedure "
                         "(any spelling) in the scoring release and no orthologue is in either list."),
        unit=("AMC gene (in_A of the frozen harmonized_gene_sets.parquet, M0 primary partition: amc_sc_intersection "
              "vs amc_only) that is newly X-rayed, with complete M0 covariates (amc_sc.m0.design on the frozen "
              "gene_covariates.parquet, z-scored within the analysis set)"),
        statistic=("x = 1 if any orthologue has a genotype-phenotype-assertions row with a procedure name starting "
                   "with 'X-ray' and an MP term in the frozen 6-term MP:0004174 set (M17 section 1.5). Firth "
                   "logistic regression of intersection membership (1) vs AMC-only (0) on x + the four M0 "
                   "covariates (M17 primary model); odds ratio with profile-penalized 95% interval; one-sided p = "
                   "p_two/2 if OR > 1 else 1 - p_two/2. Reported with and without the covariates (rule 6)."),
        rule_type="release_firth_m17",
        params=dict(min_x1=5, min_x0=10, min_per_partition=15,
                    mp_terms=["MP:0000069", "MP:0000160", "MP:0000161", "MP:0000162", "MP:0004174", "MP:0031253"]),
        sidedness="one-sided (OR > 1)", alpha=ALPHA,
        min_counts=(">= 5 genes with x = 1, >= 10 with x = 0, >= 15 genes in each partition (lower than M17's "
                    "10/10/30 because the forward set is bounded by the at most 270 AMC genes (441 - 171) not X-rayed in 25.0)"),
        look_schedule=("Event-driven, cumulative over releases after 25.0. At each release the numbers of x = 1 "
                       "genes (without partition) and of genes per partition (without x) are counted; the first "
                       "release meeting all three minima is scored once."),
        confirmed_if="assessable and one-sided p < 0.05 with OR > 1 (covariate-adjusted model)",
        refuted_if="assessable and one-sided p >= 0.05",
        not_assessable_if="minima not met at any IMPC release up to " + LAST_SCORING_DATE,
        secondary="Reported, not deciding: unadjusted Firth model; one-sided Fisher exact test of the 2 x 2 table.",
        earliest_scoring_date=FIRST_NEW_DATE, last_scoring_date=LAST_SCORING_DATE,
        outcome_data_status="not released at the freeze",
        caveats=("Expected to remain not assessable for several releases: in release 25.0, 5 of 171 X-rayed AMC "
                 "genes had a call (2.9%), so >= 5 calls need roughly 170 newly X-rayed AMC genes. AMC-only means "
                 "'not on the 2021 scoliosis list'; a missing scoliosis annotation is predictable from a gene's "
                 "phenotype profile, so AMC-only genes are not known negatives."),
    ),
    dict(
        item_id="M26-REPL", origin="new forward prediction written by M29 (implied by the M26 design and its post hoc calibration)",
        source_step="M26 (rare-variant burden for scoliosis)",
        prediction_files=["harmonized_gene_sets.parquet", "genomewide_covariates.parquet"],
        source_row="primary test and post hoc phenotype calibration",
        claim=("In an exome or genome sequencing cohort without UK Biobank participants, AMC genes have higher "
               "signed pLoF burden z-scores for scoliosis than genes of no Latypova list matched on CDS length and "
               "LOEUF, beyond the shift seen for unrelated diagnoses in the same resource."),
        direction="theta > 0.5 and above the calibration distribution",
        model_level="empirical gene-set prediction",
        registrable=True, reason_not_registrable="",
        scoring_source=("Gene-level burden summary statistics (per gene: Ensembl ID, burden p-value, signed burden "
                        "effect) for a pLoF-only mask and a scoliosis phenotype (ICD-10 M41 or clinically ascertained "
                        "idiopathic scoliosis case-control) from a sequencing cohort without UK Biobank "
                        "participants; candidate controlled-access cohorts are listed by step M30 (not verified "
                        "here). Excluded: Genebass, AstraZeneca PheWAS and any other UK Biobank-derived resource; "
                        "FinnGen R12 and earlier (array-imputed, thresholded, and partly looked up in M26)."),
        new_data_rule=("Gene-level statistics first computed or released on or after " + FIRST_NEW_DATE +
                       " (date of the summary release, or of the analysis in an approved environment)."),
        reference_state="none (no scoliosis burden statistics of a non-UK-Biobank cohort were seen by the project)",
        unit=("gene with a statistic, joined by unversioned Ensembl ID to gnomAD v2.1.1 cds_length and LOEUF "
              "(frozen genomewide_covariates.parquet); AMC = in_A; comparison = genes on no Latypova list "
              "(scoliosis-only genes excluded)"),
        statistic=("Signed burden z = sign(beta) * Phi^-1(1 - p/2) (p clipped to [1e-300, 1 - 1e-16]). Nested cells "
                   "on the analysis set: 10 rank bins of log10 CDS length, 5 of LOEUF within each (ties by "
                   "Ensembl ID); cells without both groups dropped. Van Elteren stratified Wilcoxon test, "
                   "one-sided (AMC higher), normal approximation with tie correction; theta = stratified "
                   "probability of superiority; 95% stratified bootstrap interval (2,000, seed 42). Calibration "
                   "(C-a) if the resource holds >= 20 other phenotypes: the identical statistic for the 40 "
                   "phenotypes nearest in log case count (all if 20-39), excluding ICD-10 M40, M41, M43, Q67.5, "
                   "Q76 and self-reported spine curvature, ties by record ID; empirical p = (1 + #{theta_ctrl >= "
                   "theta}) / (n_ctrl + 1). (C-b) otherwise, with individual-level data under approved access: "
                   "1,000 case-control label permutations within the cohort's strata, gene-level burden "
                   "recomputed with the cohort's own test; empirical p = (1 + #{theta_perm >= theta}) / 1,001."),
        rule_type="van_elteren_calibrated",
        params=dict(n_len_bins=10, n_loeuf_bins=5, n_boot=2000, seed=42, min_universe=5000, min_amc=200,
                    min_cases=1000, min_ctrl=20, max_ctrl=40),
        sidedness="one-sided (theta > 0.5)", alpha=ALPHA,
        min_counts=(">= 1,000 scoliosis cases, >= 5,000 genes in the analysis set, >= 200 AMC genes, >= 20 "
                    "calibration records or 1,000 permutations"),
        look_schedule="first qualifying dataset is scored once; later qualifying datasets are reported as additional",
        confirmed_if="raw one-sided p < 0.05 and theta > 0.5 and calibrated empirical p < 0.05",
        refuted_if="assessable and not confirmed",
        not_assessable_if=("no qualifying dataset by " + LAST_SCORING_DATE + "; minima not met; or no calibration "
                           "(C-a or C-b) possible. Cohorts with 300-999 cases may be reported as labelled "
                           "low-powered context, never as the scored test."),
        secondary=("Reported, not deciding: intersection vs AMC-only (Firth, four M0 covariates, with and without), "
                   "missense mask, synonymous negative-control mask, scoliosis-only genes kept among comparison "
                   "genes."),
        earliest_scoring_date=FIRST_NEW_DATE, last_scoring_date=LAST_SCORING_DATE,
        outcome_data_status=("no qualifying gene-level statistics exist publicly at the freeze; candidate cohorts "
                             "exist under controlled access (rule R4: not requested, downloaded or processed here)"),
        caveats=("M26's raw p was anti-conservative (37 of 40 unrelated diagnoses had theta > 0.5), hence the "
                 "calibration requirement. Burden signs depend on carrier counts; a cohort with few cases has "
                 "mostly negative estimates for rare genes."),
    ),
]


# --------------------------------------------------------------------------------------- Group B (model rows)
def _b(step, row, rule_type, claim, direction, unit, statistic, params, min_counts, confirmed_if, refuted_if,
       outcome_data_status, level=DIMLESS, sidedness="one-sided", secondary="none", caveats=""):
    return dict(
        item_id=f"{step}-{row}", origin=f"frozen in results/{step.lower()}/predictions.csv (step {step})",
        source_step=step, prediction_files=[f"{step.lower()}_predictions.csv"], source_row=row,
        claim=claim, direction=direction, model_level=level, registrable=True, reason_not_registrable="",
        scoring_source=MEASUREMENT_SOURCE, new_data_rule=MEASUREMENT_NEW, reference_state="none (post-freeze reports only)",
        unit=unit, statistic=statistic, rule_type=rule_type, params=params, sidedness=sidedness, alpha=ALPHA,
        min_counts=min_counts, look_schedule="first qualifying report scored once",
        confirmed_if=confirmed_if, refuted_if=refuted_if,
        not_assessable_if=f"no qualifying report by {LAST_SCORING_DATE}, or the minimum counts are not met",
        secondary=secondary, earliest_scoring_date=FIRST_NEW_DATE, last_scoring_date=LAST_SCORING_DATE,
        outcome_data_status=outcome_data_status,
        caveats=("Model value reported next to the measurement for comparison only. " + caveats).strip())


def _nr(step, row, reason, level=DIMLESS):
    return dict(
        item_id=f"{step}-{row}", origin=f"frozen in results/{step.lower()}/predictions.csv (step {step})",
        source_step=step, prediction_files=[f"{step.lower()}_predictions.csv"], source_row=row,
        claim="see the frozen row", direction="none", model_level=level, registrable=False,
        reason_not_registrable=reason, scoring_source="none", new_data_rule="none", reference_state="none",
        unit="none", statistic="none", rule_type="not_registrable", params={}, sidedness="none", alpha=ALPHA,
        min_counts="none", look_schedule="none", confirmed_if="never (not an empirical prediction)",
        refuted_if="never (not an empirical prediction)",
        not_assessable_if="always: verdict 'not assessable (not an empirical prediction)'",
        secondary="none", earliest_scoring_date=FIRST_NEW_DATE, last_scoring_date=LAST_SCORING_DATE,
        outcome_data_status="not applicable", caveats="inventoried and hashed; no scoring rule by design")


DIR_P = "confirmed if one-sided p < 0.05 in the predicted direction"
REF_P = "assessable and one-sided p >= 0.05 (the prediction failed at the registered threshold)"
CI_CONF = "the reported 95% interval lies entirely on the predicted side of the threshold"
CI_REF = ("the reported 95% interval lies entirely on the other side of the threshold; an interval containing the "
          "threshold gives 'not assessable (inconclusive)'")
ANIMAL = "animal (zebrafish or mouse line of the named class)"

GROUP_B = [
    _b("M19", "P1", "trend_logistic",
       "At equal final muscle force inside the corridor, a faster force onset gives more spinal curves (critical rise time).",
       "curve incidence decreases with longer force rise time",
       ANIMAL + " with a hypercontractile allele, >= 2 onset-rate arms whose final force differs by <= 10%",
       "Firth logistic regression of the curve call at a fixed stage on log(rise time); one-sided penalized LRT of the slope (H1: slope < 0)",
       dict(direction="negative", min_groups=2, min_per_group=20, min_events=5, min_nonevents=5),
       ">= 2 arms, >= 20 animals per arm, >= 5 curved and >= 5 straight animals", DIR_P, REF_P, NONE_KNOWN),
    _b("M19", "P2", "u_shape",
       "Curve incidence at fixed final force is non-monotone in onset time: lowest at intermediate rise times, higher for fast and for very slow onsets.",
       "U-shape of curve incidence in log(rise time)",
       ANIMAL + " as M19-P1 with >= 4 onset rates spanning a factor >= 30",
       "Firth logistic regression on x = log(rise time) and x^2; two-slopes U test (Lind-Mehlum): slope at min(x) < 0 and slope at max(x) > 0, each one-sided Wald; p_U = larger of the two",
       dict(min_groups=4, min_span_factor=30.0, min_per_group=20, min_events=10, min_nonevents=10),
       ">= 4 arms spanning a factor >= 30, >= 20 per arm, >= 10 curved and >= 10 straight",
       "confirmed if p_U < 0.05", "assessable and p_U >= 0.05", NONE_KNOWN,
       caveats="The model's 2-week optimum is on its own gestational clock; only the shape is scored."),
    _b("M19", "P3", "mh_stratified",
       "Slowing matrix (stiffness) maturation independently of force lengthens the onset time that is tolerated, so at the same onset rate more curves form.",
       "odds of a curve higher with delayed matrix maturation than without, at the same onset rate",
       ANIMAL + " in a factorial of matrix-maturation delay (e.g. lysyl-oxidase inhibition or ossification delay) x onset-rate arms",
       "Cochran-Mantel-Haenszel test over onset-rate strata, one-sided (H1: common OR > 1), Mantel-Haenszel common odds ratio",
       dict(min_per_group_in_stratum=10, min_events=5),
       ">= 1 stratum with >= 10 animals per group, >= 5 curved animals in total", DIR_P, REF_P, NONE_KNOWN,
       secondary="ratio of fitted critical rise times against the ratio of maturation times (proportionality), reported only"),
    _b("M19", "P4", BIN,
       "A curve that has tipped is a second stable state: normalising contractility late does not straighten the column.",
       "most curves persist after late normalisation",
       ANIMAL + " with a hypercontractile allele and a curve, treated by late normalisation of contractility",
       "exact one-sided binomial test that the share of animals still curved at the study's last observation exceeds 0.5",
       dict(p0=0.5, alternative="greater", min_n=10),
       ">= 10 curved animals normalised", DIR_P, REF_P, NONE_KNOWN,
       secondary="Vegf / Hif3a in vertebral tissue, reported only"),
    _b("M19", "P5", "two_group_fisher",
       "For the same total inhibitor dose, an early-window (front-loaded, tapering) schedule prevents curves better than constant dosing.",
       "curve incidence lower with the early-window schedule than with constant dosing",
       ANIMAL + " (MYH3-type) given a myosin inhibitor; total dose equal within 10% between arms",
       "one-sided Fisher exact test (H1: incidence early < constant)",
       dict(higher_group="constant", lower_group="early", min_per_group=20, min_events=5),
       ">= 20 animals per arm, >= 5 curved in total", DIR_P, REF_P, NONE_KNOWN,
       secondary="early vs late schedule with the same test; no-dose-in-week-1 detail not scored",
       caveats="Research hypothesis about an animal model; not treatment guidance."),
    _b("M19", "P6", "logistic_slope_threshold",
       "Curve incidence around the minimal early dose is switch-like, not graded.",
       "dose ratio between 90% and 10% incidence (D90/D10) below 4",
       ANIMAL + " (MYH3-type), >= 4 dose levels of the early schedule",
       "Firth logistic regression of the curve call on ln(dose); D90/D10 = exp(2 ln 9 / |b|); one-sided Wald test of H1: b < -2 ln 9 / ln 4 = -3.170",
       dict(slope_threshold=-3.1699250014423126, min_groups=4, min_per_group=20, min_events=10, min_nonevents=10),
       ">= 4 dose levels, >= 20 per level, >= 10 curved and >= 10 straight", DIR_P, REF_P, NONE_KNOWN),
    _b("M19", "P7", "u_shape",
       "Within one gene's allelic series, scoliosis penetrance is U-shaped in contractile force: high for strong loss and strong gain, low near wild type.",
       "U-shape of penetrance in log(force ratio to wild type)",
       "individual carrier with a per-allele measured contractile force (or residual neuromuscular activity) ratio to wild type and scoliosis status",
       "Firth logistic regression on x = log(force ratio) and x^2; two-slopes U test as M19-P2",
       dict(min_groups=5, min_below=2, min_above=2, min_n=100, min_events=10, min_nonevents=10),
       ">= 5 alleles (>= 2 below and >= 2 above wild-type force), >= 100 carriers, >= 10 with and >= 10 without scoliosis",
       "confirmed if p_U < 0.05", "assessable and p_U >= 0.05", LIT_MAY_EXIST, level=DIMLESS + " (lumped amplitude model)"),
    _b("M19", "P8", "logistic_coef_difference",
       "Slow, individual-level variability of force broadens penetrance more than fast fluctuations of the same variance.",
       "curve status depends more on the slow component than on the fast component",
       ANIMAL + " near the edge of its tolerated force range, >= 3 repeated force or movement measures per animal",
       "Firth logistic regression of the curve call on z(|individual mean - group mean|) and z(within-individual SD); one-sided Wald test of H1: b_slow - b_fast > 0",
       dict(min_n=50, min_measures=3, min_events=10, min_nonevents=10),
       ">= 50 animals with >= 3 measures, >= 10 curved and >= 10 straight", DIR_P, REF_P, NONE_KNOWN),
    _b("M19", "P9", "threshold_response",
       "Fluctuating left-right asymmetry produces curves only above a threshold: small unilateral perturbations at normal force give no excess, larger ones a rising incidence.",
       "rising incidence with perturbation size, none at the smallest size",
       ANIMAL + " with graded unilateral perturbation of paraspinal muscle activity at normal force (>= 3 sizes plus control)",
       "(a) Firth logistic regression of the curve call on the size rank (control = 0), one-sided slope > 0; (b) smallest size vs control, one-sided Fisher exact test for excess",
       dict(min_levels=3, min_per_group=20, min_events=5),
       ">= 3 perturbation sizes plus control, >= 20 per group, >= 5 curved in total",
       "confirmed if (a) p < 0.05 and (b) p >= 0.05", "assessable and not confirmed", NONE_KNOWN),
    _b("M19", "P10", "existence_count",
       "Under force noise some columns straight at mid-development acquire a curve later (late onset).",
       "late-onset curves exist among curved animals",
       ANIMAL + " near the edge of its force range, spine imaged at a mid stage and a final stage",
       "count of animals curved at the final stage that were straight at the mid stage",
       dict(min_n=30), ">= 30 animals curved at the final stage with both images",
       "confirmed if >= 1 late-onset animal among >= 30 curved animals", "assessable and 0 late-onset animals", NONE_KNOWN),
    _b("M20", "P1", "two_group_fisher",
       "Double curves without vertebral fusion are confined to hypotonic, low-support columns in the 3D postnatal rod.",
       "double curves without fusion more frequent in hypotonic than in other patients with scoliosis",
       "patient with scoliosis at skeletal maturity in a genotyped AMC cohort, curve pattern, vertebral fusion and trunk tone recorded",
       "one-sided Fisher exact test of the share of double curves (two opposite-sign coronal curves each >= 10 deg) without fusion, hypotonic vs normal or high tone",
       dict(higher_group="hypotonic", lower_group="other", min_per_group=30, min_events=5),
       ">= 30 patients per tone group, >= 5 double curves without fusion", DIR_P, REF_P, LIT_MAY_EXIST,
       caveats="The model value is a fraction of parameter space, not a population frequency; only the tone contrast is scored. Research information only."),
    _nr("M20", "P2", "verified mathematics of the linearised reflex loop; its measurable consequence needs k_min, a model quantity without a measurement protocol"),
    _b("M20", "P3", "trend_logistic",
       "The reflex loop becomes unstable more often the longer the proprioceptive delay relative to tissue relaxation.",
       "postural instability more frequent with longer conduction delay",
       "individual with measured proprioceptive conduction latency (e.g. somatosensory evoked potential, z-scored for age and height) and assessed postural instability",
       "Firth logistic regression of instability on latency z; one-sided penalized LRT (H1: slope > 0)",
       dict(direction="positive", min_groups=1, min_per_group=50, min_events=10, min_nonevents=10),
       ">= 50 individuals, >= 10 with and >= 10 without instability", DIR_P, REF_P, LIT_MAY_EXIST),
    _nr("M20", "P4", "true by construction of assumption A-clock (remodelling rates proportional to growth rate); a measurement would test the assumption, and progression during growth is established clinical knowledge"),
    _b("M20", "P5", "ols_interaction",
       "Axial rotation of coronal curves comes from geometric twist-bend coupling with the sagittal profile, so rotation per Cobb degree rises with sagittal curvature.",
       "positive interaction of Cobb angle and sagittal curvature on apical vertebral rotation",
       "patient of a genotyped AMC cohort (Latypova AMC gene) with a 3D reconstruction, 10 <= Cobb < 90 deg",
       "OLS of apical rotation (deg) on Cobb (deg), sagittal curvature (deg) and their product, HC3 errors; one-sided t test of the product term (H1: > 0)",
       dict(min_n=40, x1_range=[10.0, 90.0]), ">= 40 patients", DIR_P, REF_P,
       "rotation-Cobb data exist for idiopathic scoliosis; for genotyped AMC cohorts none is known to the project; post-freeze AMC reports only",
       level=DIMLESS + " (3D rod, geometric coupling only)",
       secondary="slope of rotation on Cobb with 95% interval, against the model value 0.150 deg/deg, described only"),
    _b("M20", "P6", BIN,
       "In the CHRNG-type course the column collapses (hypotonic curve) by mid-gestation.",
       "most CHRNG-related fetuses show spinal curvature on ultrasound at 18-23 weeks",
       "fetus with biallelic pathogenic CHRNG variants and a spine assessment on ultrasound at 18+0 to 23+6 weeks",
       "exact one-sided binomial test that the share with spinal curvature exceeds 0.5",
       dict(p0=0.5, alternative="greater", min_n=10), ">= 10 fetuses", DIR_P, REF_P, LIT_MAY_EXIST,
       caveats="The CHRNG class map (a_gamma = 0.2 before week 33) is an assumption; lethal and non-lethal forms are not separated by the model. Research information only."),
    _nr("M20", "P7", "model limitation made explicit: primary and fusion-locks variants are assumptions; a measurement would choose between assumptions, and the postnatal course of congenital curves with fusion is documented in existing literature"),
    _b("M20", "P8", BIN,
       "A ZC4H2-type loss of drive is homeostatic at term and progresses after birth.",
       "scoliosis in ZC4H2-associated disease mostly of postnatal onset",
       "individual with ZC4H2-associated disease, scoliosis at last follow-up (age >= 10 y) and a documented spine status in the first year of life",
       "exact one-sided binomial test that the share without scoliosis in the first year exceeds 0.5",
       dict(p0=0.5, alternative="greater", min_n=10), ">= 10 individuals", DIR_P, REF_P, LIT_MAY_EXIST,
       caveats="The ZC4H2 map (a_nmj = 0.4) is an assumption. Research information only."),
    _b("M22", "P1", BIN,
       "At the central assumptions the measured kinetics of MYH3 p.R672C, p.R672H and p.T178I keep the column straight at term.",
       "most carriers have no spinal curvature in the first year of life",
       "carrier of MYH3 p.R672C, p.R672H or p.T178I with spinal imaging or a documented spine examination before age 1 year",
       "exact one-sided binomial test that the share with spinal curvature is below 0.5",
       dict(p0=0.5, alternative="less", min_n=10), ">= 10 carriers", DIR_P, REF_P,
       LIT_MAY_EXIST + " (e.g. the closed-access genotype-phenotype study PMID 25256237, never seen)", level=CHAIN),
    _b("M22", "P2", "interval_vs_threshold",
       "The M4 calibration value beta = 2 for the MYH3-type class is not reached: measured force of the substitutions stays below twice wild type.",
       "isometric force ratio mutant / wild type < 2.0, per substitution",
       "fetal-type (embryonic myosin) human myofibrils or myotubes carrying R672C, R672H or T178I; >= 3 independent preparations per genotype or a reported 95% interval",
       "per substitution: reported isometric force (or specific force) ratio and its 95% interval against 2.0; item verdict = confirmed if every measured substitution is confirmed, refuted if any is refuted, else not assessable (inconclusive)",
       dict(threshold=2.0, side="below", labels=["p.R672C", "p.R672H", "p.T178I"]),
       ">= 1 substitution measured with a 95% interval", CI_CONF, CI_REF,
       "adult-myofibril specific force exists for R672C (Racca 2015) and T178I (Bell 2021); excluded (pre-freeze, used by M22); fetal-type preparations post-freeze only",
       level=CHAIN, sidedness="interval rule"),
    _nr("M22", "P3", "sensitivity statement: a measurement of the attached fraction (F1w) or activation pattern provides a model input, not a test", level=CHAIN),
    _b("M22", "P4", "interval_vs_threshold",
       "Relaxation is slower for R672H and slightly faster for T178I than wild type (predicted half-relaxation time ratios x2.97 and x0.86).",
       "half-relaxation time ratio mutant / wild type > 1 for R672H and < 1 for T178I",
       "fetal-type myofibrils carrying R672H or T178I (R672C already measured; excluded)",
       "per substitution: reported ratio and 95% interval against 1 (R672H above, T178I below); item verdict as M22-P2",
       dict(threshold=1.0, side_by_label={"p.R672H": "above", "p.T178I": "below"}, labels=["p.R672H", "p.T178I"]),
       ">= 1 substitution measured with a 95% interval", CI_CONF, CI_REF, NONE_KNOWN, level=CHAIN, sidedness="interval rule"),
    _nr("M22", "P5", "consistency check on measurements that already exist (Racca 2015, Bell 2021), not a prediction", level=CHAIN),
    _b("M22", "P6", "interval_vs_threshold",
       "With the measured step-size reduction the force parameter of the Arg672 substitutions stays near or below wild type (beta 0.75-1.82), not a large gain.",
       "isometric ensemble (or unitary) force ratio mutant / wild type < 1.82 for R672C and R672H",
       "embryonic myosin carrying R672C or R672H: unitary force or isometric ensemble force with a 95% interval",
       "per substitution: ratio and 95% interval against 1.82; item verdict as M22-P2",
       dict(threshold=1.82, side="below", labels=["p.R672C", "p.R672H"]),
       ">= 1 substitution measured with a 95% interval", CI_CONF, CI_REF, NONE_KNOWN, level=CHAIN, sidedness="interval rule"),
    _nr("M22", "P7", "variance decomposition over assumed parameter ranges (a property of the assumptions)", level=CHAIN),
    _nr("M22", "P8", "probabilities over assumed parameter ranges (a property of the assumptions)", level=CHAIN),
    _b("M22", "P9", "interval_vs_threshold",
       "ThermoMPNN predicts no destabilisation for R672C, R672H and T178I, so their reduced ATPase is not a folding defect.",
       "thermal stability change (Tm mutant - wild type) above -2 deg C, per substitution",
       "purified motor domains (or full heads) of embryonic myosin carrying R672C, R672H or T178I, Tm with a 95% interval",
       "per substitution: delta Tm and 95% interval against -2 deg C (equivalence margin fixed here); item verdict as M22-P2",
       dict(threshold=-2.0, side="above", labels=["p.R672C", "p.R672H", "p.T178I"]),
       ">= 1 substitution measured with a 95% interval", CI_CONF, CI_REF, NONE_KNOWN, level=CHAIN, sidedness="interval rule"),
    _nr("M22", "P10", "beta <= 1 by construction of assumption M-A (loss by instability only)", level=CHAIN),
    _nr("M22", "P11", "scale comparison (seconds against weeks); its premise, a developmental onset over weeks, is established knowledge", level=CHAIN),
    _b("M22", "P12", BIN,
       "In the 3D postnatal reflex-controlled rod the central predictions for the modelled MYH3 substitutions stay straight to age 20 years.",
       "most adult carriers have no scoliosis",
       "carrier of MYH3 p.R672C, p.R672H, p.T178I, p.Y583S or p.F437I with spinal imaging or clinical spine examination at age >= 18 years",
       "exact one-sided binomial test that the share with scoliosis (Cobb >= 10 deg or clinical diagnosis) is below 0.5",
       dict(p0=0.5, alternative="less", min_n=10), ">= 10 carriers", DIR_P, REF_P, LIT_MAY_EXIST, level=CHAIN),
    _nr("M22", "P13", "validation attempt whose named source (PMID 25256237) already exists; not prospective", level=CHAIN),
    _nr("M22", "P14", "scope statement (TNNI2 and other hubs not modelled)", level=CHAIN),
]

ITEMS = GROUP_A + GROUP_B

REQUIRED_FIELDS = ["item_id", "origin", "source_step", "prediction_files", "source_row", "claim", "direction",
                   "model_level", "scoring_source", "new_data_rule", "reference_state", "unit", "statistic",
                   "rule_type", "sidedness", "min_counts", "look_schedule", "confirmed_if", "refuted_if",
                   "not_assessable_if", "earliest_scoring_date", "last_scoring_date", "outcome_data_status"]

RULE_TYPES = {"release_auroc_hpo", "release_firth_cg", "release_firth_m17", "van_elteren_calibrated",
              "trend_logistic", "u_shape", "mh_stratified", BIN, "two_group_fisher", "logistic_slope_threshold",
              "logistic_coef_difference", "threshold_response", "existence_count", "ols_interaction",
              "interval_vs_threshold"}

# Existing (pre-freeze) data that must never serve as scoring data (they may serve as reference only).
EXISTING_DATA = ["HPO v2026-09-01", "HPO v2022-02-14", "IMPC release 25.0", "Genebass", "UK Biobank",
                 "AstraZeneca PheWAS", "FinnGen R12", "PMID 25256237", "Racca 2015", "Bell 2021", "Walklate 2016",
                 "Liu 2024"]
