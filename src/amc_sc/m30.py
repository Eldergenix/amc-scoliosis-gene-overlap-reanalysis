"""M30 runner: data-access package for controlled human exome / genome cohorts (no data access, no test).

``python scripts/run_milestone.py m30`` regenerates every file under results/m30/ offline from the cache
(data/raw/external/m30/) and from data/processed/m30_* intermediates.  ``build()`` (not called by ``run``) builds the
gene reference table data/processed/m30_gene_reference.parquet from repository files.  Design: CHANGELOG_m30.md.
"""
from __future__ import annotations

import json

import numpy as np
import pandas as pd

from . import EXTERNAL, PROCESSED, RESULTS
from . import m30_cohorts as MC
from . import m30_pipeline as P
from . import m30_sources as MS
from . import m30_texts as T

OUT = RESULTS / "m30"
DESIGN_LOGGED_UTC = "2026-12-01T03:50:17+00:00"
ACCESS_LOG_FILE = PROCESSED / "m30_access_log.csv"
QUESTION = ("Which controlled-access human cohorts with exome or genome data could replicate the M26 burden statistic, "
            "and what must a collaborating principal investigator, an institutional signing official and an IT "
            "director do to apply?")
CAVEATS = [
    "No controlled-access data were requested, downloaded or processed (rule R4; NIH Security Best Practices: NIST SP "
    "800-171). Nothing was submitted and nobody was contacted (rule R3).",
    "The user has no institutional route; the package is written for a collaborating PI who would become the Approved "
    "User. Under the Data Use Certification (ver. January 25, 2025) data and data derivatives may not be distributed to "
    "anyone not named in the approved request; the code author would receive only results that the DUC and NIH allow.",
    "Cohort facts come from public dbGaP study files and E-utilities; per-participant phenotype composition (how many "
    "carry arthrogryposis or scoliosis diagnoses) is not public for the Mendelian-genomics collections and GREGoR.",
    "The AIS 1000 Exomes study (phs001677) has cases only; a replication of the M26 case-control statistic there needs "
    "an external control exome set with compatible consent and joint calling. The Kids First AIS study (phs001410) has "
    "281 affected participants, below the M26 minimum of 1,000 cases.",
    "Consent fit is a pre-check by fixed rules; the Data Access Committee decides.",
    "The pipeline was tested on SYNTHETIC data only; its per-gene statistic is a Fisher exact test on carrier counts "
    "(the M26 Genebass statistic was a SAIGE-GENE burden test), so effect sizes are comparable in direction and in the "
    "gene-set statistic theta, not in per-gene scale.",
]

# Facts used in the package.  'cached' facts carry an evidence phrase that must occur in the cached file's text
# (checked by tests/test_m30.py); 'search snippet only' facts were seen in a web-search result of the official URL
# and could not be fetched (reason given).
OFFICIAL_FACTS = [
    ("F01", "Research use statement limit", "2,200 characters", MS.POLICY_PAGES["nih_tips_dar_pdf"], "cached",
     "m30/policy/nih_tips_dar_pdf.pdf", "Research Use Statement (2,200 characters max)"),
    ("F02", "Non-technical summary limit", "1,100 characters including spaces", MS.POLICY_PAGES["nih_tips_dar_pdf"],
     "cached", "m30/policy/nih_tips_dar_pdf.pdf", "no more than 1,100 characters (including spaces)"),
    ("F03", "Research use statement and non-technical summary limits (current dbGaP FAQ)", "2000 and 1100 characters",
     MS.POLICY_PAGES["dbgap_faq_dar"], "search snippet only",
     "page fetched (m30/policy/dbgap_faq_dar.html) but answers are loaded dynamically; text seen in search result",
     ""),
    ("F04", "Average DAC review time", "two weeks (varies)", MS.POLICY_PAGES["dbgap_faq_dar"], "search snippet only",
     "as F03", ""),
    ("F05", "Request route", "PI submits in dbGaP -> institutional Signing Official reviews, approves and co-signs -> "
     "NIH Data Access Committee approves, rejects or returns for revision", MS.POLICY_PAGES["nih_sharing_how_to_request"],
     "cached", "m30/policy/nih_sharing_how_to_request.html", "Signing Official Reviews, Approves, and Co-signs Request"),
    ("F06", "PI eligibility", "permanent employee at a level equivalent to tenure-track professor or senior scientist; "
     "trainees may not submit", MS.POLICY_PAGES["nih_tips_dar_pdf"], "cached", "m30/policy/nih_tips_dar_pdf.pdf",
     "Laboratory staff and trainees such as graduate students, and postdoctoral fellows are not permitted to submit "
     "project requests"),
    ("F07", "IT Director", "name and contact of a senior IT official who can affirm the IT capacities",
     MS.POLICY_PAGES["nih_tips_dar_pdf"], "cached", "m30/policy/nih_tips_dar_pdf.pdf",
     "Information Technology (IT) Director Contact Information"),
    ("F08", "External collaborators", "must submit their own project request with the same project title",
     MS.POLICY_PAGES["nih_tips_dar_pdf"], "cached", "m30/policy/nih_tips_dar_pdf.pdf",
     "the collaborators must submit a project request with (1) the same project title"),
    ("F09", "Access period", "one year, then renewal or close-out; annual progress update",
     MS.POLICY_PAGES["nih_duc_agreement"], "cached", "m30/policy/nih_duc_agreement.html",
     "Access to the requested dataset(s) is granted for a period of one (1) year"),
    ("F10", "Non-transferability", "no distribution of data or data derivatives to anyone not identified in the "
     "approved request without written NIH approval", "https://dbgap.ncbi.nlm.nih.gov/aa/wga.cgi?page=DUC&view_pdf"
     "&stacc=phs001677.v1.p1", "cached", "m30/duc/DUC_phs001677.v1.p1.pdf",
     "agree not to distribute controlled-access data and any Data Derivates to any entity or individual not identified "
     "in the approved request"),
    ("F11", "External collaborators (DUC)", "must be independently approved",
     "https://dbgap.ncbi.nlm.nih.gov/aa/wga.cgi?page=DUC&view_pdf&stacc=phs001677.v1.p1", "cached",
     "m30/duc/DUC_phs001677.v1.p1.pdf", "consequently must be independently approved"),
    ("F12", "Inter-institutional sharing", "only if all members of the collaboration are Approved Users through their "
     "home institutions", "https://dbgap.ncbi.nlm.nih.gov/aa/wga.cgi?page=DUC&view_pdf&stacc=phs001677.v1.p1",
     "cached", "m30/duc/DUC_phs001677.v1.p1.pdf",
     "all members of the collaboration are also Approved Users through their home institution(s)"),
    ("F13", "DUC version of all seven studies", "Ver. January 25, 2025",
     "https://dbgap.ncbi.nlm.nih.gov/aa/wga.cgi?page=DUC&view_pdf&stacc=<accession>", "cached",
     "m30/duc/DUC_<accession>.pdf", "Ver. January 25, 2025"),
    ("F14", "Security standard", "all users in possession of NIH controlled-access data must protect it in accordance "
     "with NIST SP 800-171; institutions attest", MS.POLICY_PAGES.get("nih_security_bp_users_pdf",
     "https://grants.nih.gov/sites/default/files/flmngr/NIH-Security-BPs-for-Users-of-Controlled-Access-Data.pdf"),
     "cached", "m30/policy/nih_security_bp_users_pdf.pdf",
     "must protect this data in accordance with National Institute of Standards and Technology (NIST) SP 800-171"),
    ("F15", "Third-party systems / cloud", "attestation that the third-party system is compliant with NIST SP 800-171",
     "https://grants.nih.gov/sites/default/files/flmngr/NIH-Security-BPs-for-Users-of-Controlled-Access-Data.pdf",
     "cached", "m30/policy/nih_security_bp_users_pdf.pdf",
     "attestation that the third-party system is compliant with NIST SP 800-171"),
    ("F16", "Non-U.S. users", "may attest to ISO/IEC 27001/27002 instead",
     "https://grants.nih.gov/sites/default/files/flmngr/NIH-Security-BPs-for-Users-of-Controlled-Access-Data.pdf",
     "cached", "m30/policy/nih_security_bp_users_pdf.pdf", "Non-U.S. users that are unable to attest to the NIST SP "
     "800-171 may attest"),
    ("F17", "Effective date", "January 25, 2025, for new or renewed Data Use Certifications (NOT-OD-24-157)",
     MS.POLICY_PAGES["nih_not_od_24_157"], "search snippet only",
     "grants.nih.gov answered HTTP 404 to this client for the notice page", ""),
    ("F18", "AnVIL statement", "AnVIL states it meets NIST SP 800-171, holds a FISMA Moderate ATO and is FedRAMP "
     "Moderate authorized", MS.POLICY_PAGES["anvil_cadr_news"], "cached", "m30/policy/anvil_cadr_news.html",
     "It meets the NIST SP 800-171 security standards required for controlled-access data"),
    ("F19", "AnVIL environments", "all environments launched within the AnVIL/Terra boundary are compliant (AnVIL help)",
     MS.POLICY_PAGES["anvil_help_gds"], "cached", "m30/policy/anvil_help_gds.html",
     "All environments launched within the AnVIL/Terra boundary are already compliant"),
    ("F20", "Export of derived results from AnVIL", "AnVIL recommends confirming with NIH before moving any derived "
     "results out", MS.POLICY_PAGES["anvil_help_gds"], "cached", "m30/policy/anvil_help_gds.html",
     "we recommend confirming with NIH before moving any derived results out of AnVIL"),
    ("F21", "Kids First route", "controlled-access Kids First files require dbGaP approval; an eRA Commons ID is needed",
     MS.POLICY_PAGES["kidsfirst_dbgap_access"], "search snippet only",
     "kidsfirstdrc.org answered HTTP 403 to this client (granted host)", ""),
    ("F22", "phs001410 sequence data", "all whole-genome sequence and phenotype data through the Kids First Data "
     "Resource Center", "https://ftp.ncbi.nlm.nih.gov/dbgap/studies/phs001410/phs001410.v2.p2/release_notes/"
     "Release_Notes.phs001410.GMKF_AIS.v2.p2.MULTI.pdf", "cached",
     "m30/dbgap_ftp/Release_Notes.phs001410.GMKF_AIS.v2.p2.MULTI.pdf",
     "All whole genome sequence and phenotypic data are accessible through the Kids First"),
    ("F23", "CAVATICA", "the CAVATICA site describes the platform as FedRAMP and FISMA compliant; it does not name NIST "
     "SP 800-171 in the text seen; not asserted as compliant here", "https://cavatica.squarespace.com/",
     "search snippet only", "not fetched", ""),
    ("F24", "Genebass masks", "pLoF = LOFTEE high-confidence; missense|LC = missense, in-frame indels and LOFTEE "
     "low-confidence; synonymous; maxMAFforGroupTest = 0.01",
     "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC9903662/fullTextXML", "cached",
     "m30/literature/PMC9903662_genebass.xml", "maxMAFforGroupTest = 0.01"),
    ("F25", "Renewal reminders", "reminders 30 and 14 days before expiry; account suspended if renewal or close-out is "
     "not submitted 42 days after expiry (archived FAQ)", "https://www.ncbi.nlm.nih.gov/books/NBK570252/",
     "search snippet only", "NBK570252 not fetched: seen in a search result only; the related Bookshelf FAQ page NBK570242 had "
     "returned a reCAPTCHA page to this client, so no Bookshelf page was attempted again", ""),
]


def _csv(df: pd.DataFrame, path) -> None:
    df.to_csv(path, index=False, float_format="%.10g", lineterminator="\n")


def _dump(path, obj) -> None:
    path.write_text(json.dumps(P._clean(obj), indent=2, sort_keys=True) + "\n")


# ------------------------------------------------------------------------------------------------ build stage
def build() -> pd.DataFrame:
    """Gene reference for the pipeline: HGNC protein-coding genes of data/processed/m15_genomewide_features.parquet
    (gnomAD v2.1.1 CDS length and LOEUF via amc_sc.covariates.gnomad_constraint_v2, joined by Ensembl ID in M15) with
    the Latypova partition joined by HGNC ID.  Cell-type specificity columns of the M15 table are NOT carried (R2)."""
    gw = pd.read_parquet(PROCESSED / "m15_genomewide_features.parquet")
    harm = pd.read_parquet(PROCESSED / "harmonized_gene_sets.parquet")
    ref = gw[["hgnc_id", "symbol", "entrez_id", "ensembl_gene_id", "cds_length", "LOEUF"]].merge(
        harm[["hgnc_id", "in_A", "in_S", "partition"]], on="hgnc_id", how="left")
    ref["in_A"] = ref["in_A"].eq(True)
    ref["in_S"] = ref["in_S"].eq(True)
    ref["partition"] = ref["partition"].fillna("none")
    ref = ref.dropna(subset=["ensembl_gene_id"]).sort_values("ensembl_gene_id").reset_index(drop=True)
    assert ref["ensembl_gene_id"].is_unique
    ref.to_parquet(P.REFERENCE_FILE, index=False)
    return ref


# ------------------------------------------------------------------------------------------------ result tables
def limits_table() -> pd.DataFrame:
    rows = [
        {"field": "research_use_statement", "source": "NIH Tips for Preparing a Successful DAR (PDF, 2015)",
         "stated_limit": 2200, "url": MS.POLICY_PAGES["nih_tips_dar_pdf"], "retrieval": "cached"},
        {"field": "research_use_statement", "source": "dbGaP FAQ, data access requests",
         "stated_limit": 2000, "url": MS.POLICY_PAGES["dbgap_faq_dar"], "retrieval": "search snippet only"},
        {"field": "non_technical_summary", "source": "NIH Tips for Preparing a Successful DAR (PDF, 2015)",
         "stated_limit": 1100, "url": MS.POLICY_PAGES["nih_tips_dar_pdf"], "retrieval": "cached"},
        {"field": "non_technical_summary", "source": "dbGaP FAQ, data access requests",
         "stated_limit": 1100, "url": MS.POLICY_PAGES["dbgap_faq_dar"], "retrieval": "search snippet only"},
    ]
    t = pd.DataFrame(rows)
    t["limit_used"] = t["field"].map(T.LIMITS)
    return t


def texts_table() -> pd.DataFrame:
    rows = []
    for k, v in T.TEXTS.items():
        lim = T.LIMITS.get(k)
        rows.append({"field": k, "n_characters": len(v), "limit": lim if lim is not None else "",
                     "within_limit": (len(v) <= lim) if lim is not None else "", "text": v})
    return pd.DataFrame(rows)


def official_table() -> pd.DataFrame:
    cols = ["fact_id", "fact", "value", "url", "retrieval", "cache_or_reason", "evidence_phrase"]
    return pd.DataFrame(OFFICIAL_FACTS, columns=cols)


def access_table() -> pd.DataFrame:
    return pd.read_csv(ACCESS_LOG_FILE)


def reference_summary() -> pd.DataFrame:
    ref = P.load_reference()
    ok = ref["cds_length"].notna() & ref["LOEUF"].notna()
    rows = []
    for part, d in ref.groupby("partition", sort=True):
        rows.append({"partition": part, "n_genes": len(d), "n_with_cds_and_loeuf": int(ok[d.index].sum())})
    rows.append({"partition": "all", "n_genes": len(ref), "n_with_cds_and_loeuf": int(ok.sum())})
    return pd.DataFrame(rows)


def pipeline_spec() -> dict:
    return {
        "module": "amc_sc.m30_pipeline", "entry_point": "run_cohort(manifest, out_dir, counts=None, vcf=None, ...)",
        "runs_only_in": "the Approved User's NIST SP 800-171 compliant environment (or an NIH-supported platform named "
                        "in the data access request); tested here on SYNTHETIC data only",
        "input_modes": {
            "V": "biallelic VEP-annotated VCF (CSQ with Allele, Consequence, Gene, LoF; Protein_position and CANONICAL "
                 "used if present) + sample manifest",
            "C": "long table sample_id, ensembl_gene_id, mask, n_alleles + sample manifest",
            "G": "gene-level results ensembl_gene_id, mask, p_burden, beta_burden (frame_from_gene_results)"},
        "manifest": "sample_id, scoliosis (1/0); optional stratum column, covariates, further 0/1 phenotypes used as "
                    "negative controls",
        "masks": {"pLoF": "LOFTEE high-confidence LoF", "missense|LC": "missense, in-frame insertions/deletions, LOFTEE "
                  "low-confidence LoF", "synonymous": "synonymous (negative-control mask)"},
        "max_maf_group": P.MAX_MAF_GROUP,
        "genotype_filters": {"min_dp": P.GT_MIN_DP, "min_dp_haploid": P.GT_MIN_DP_HAPLOID, "min_gq": P.GT_MIN_GQ,
                             "min_allele_balance_het": P.GT_MIN_AB},
        "per_gene_statistic": "two-sided Fisher exact test of carriers (cases vs controls); signed z = sign(case - "
                              "control carrier fraction) x Phi^-1(1 - p/2); secondary: Firth logistic with covariates",
        "gene_set_test": "amc_sc.m26.matched_test (van Elteren, 10 x 5 nested cells of log10 CDS length x LOEUF, "
                         "bootstrap 2,000, gene-label permutation 10,000, seed 42)",
        "calibration": {"K1_sample_label_permutation": P.N_SAMPLE_PERM, "K2": "negative-control phenotypes, empirical "
                        "and centre-shifted p as in M26", "K3": "synonymous mask"},
        "minimums": {"universe_genes": P.MIN_UNIVERSE, "amc_genes": P.MIN_AMC, "cases": P.MIN_CASES},
        "aim2": "amc_sc.m26.run_partition_contrast (Firth, M0 covariates from data/processed/gene_covariates.parquet)",
        "aim3": {"genes": list(P.HUB_GENES), "tests": "class Fisher, position KS with carrier-label permutation "
                 f"({P.ALLELIC_N_PERM}), domain Fisher", "min_carriers_per_group": P.ALLELIC_MIN_PER_GROUP},
        "reference": "data/processed/m30_gene_reference.parquet (or reference_from_gnomad(gnomAD v2.1.1 file))",
        "guards": ["refuses input paths naming GCST006902", "refuses output directories inside the repository's "
                   "results/ or data/"],
        "sources": P.SOURCES, "seed": 42,
    }


def primary_json(coh: pd.DataFrame) -> dict:
    return {
        "step": "m30", "question": QUESTION,
        "primary_test": "None by design: M30 is a data-access step (verified cohort table, request texts, security "
                        "questions, pipeline tested on SYNTHETIC data). No hypothesis is tested.",
        "design_logged_utc": DESIGN_LOGGED_UTC, "n_total": None, "n_by_group": {},
        "effect_name": None, "effect": None, "ci95": [None, None], "p_value": None,
        "outcome": "not assessable", "reason_if_not_assessable": "no test by design (data-access step)",
        "covariate_adjusted": False, "direction_prestated": None, "multiplicity": "not a member of any correction family",
        "n_cohorts_in_table": int(len(coh)), "caveats": CAVEATS,
    }


def run() -> dict:
    OUT.mkdir(parents=True, exist_ok=True)
    coh, cg, scr = MC.build_tables()
    _csv(coh, OUT / "cohorts.csv")
    _csv(cg, OUT / "consent_groups.csv")
    _csv(scr, OUT / "cohort_search_screen.csv")
    _csv(limits_table(), OUT / "request_text_limits.csv")
    _csv(texts_table(), OUT / "request_texts.csv")
    _csv(official_table(), OUT / "official_sources.csv")
    _csv(access_table(), OUT / "access_log.csv")
    _csv(reference_summary(), OUT / "reference_summary.csv")
    _dump(OUT / "pipeline_spec.json", pipeline_spec())
    prim = primary_json(coh)
    _dump(OUT / "m30_primary_test.json", prim)
    return {"cohorts": coh, "consent_groups": cg, "screen": scr, "primary": prim}


# ------------------------------------------------------------------------------------------------ package document
def _md_table(df: pd.DataFrame) -> str:
    cols = list(df.columns)
    out = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for _, r in df.iterrows():
        out.append("| " + " | ".join(str(r[c]).replace("|", "\\|").replace("\n", " ") for c in cols) + " |")
    return "\n".join(out)


SECURITY_QUESTIONS = [
    "Which system will hold the data and every derived file: an institutional system for which the institution attests "
    "NIST SP 800-171 compliance (F14), an NIH-supported platform named in the request (F15), or, for a non-U.S. "
    "institution, a system attested to ISO/IEC 27001/27002 (F16)?",
    "For AnVIL-hosted studies (phs003047 GREGoR, phs000693 UW-CMG): does the institution accept AnVIL's own statement "
    "of NIST SP 800-171 compliance (F18, F19) for its attestation, and who pays for cloud compute?",
    "For phs001410 (Kids First): the sequence data are reached through the Kids First Data Resource Portal and analysed "
    "on CAVATICA (F22). The CAVATICA site names FedRAMP and FISMA, not NIST SP 800-171 (F23). Does the institution "
    "accept CAVATICA for its attestation, or must the analysis run elsewhere?",
    "Who is the IT Director named in the request (F07), and who is the institutional Signing Official (F05)?",
    "Is a Cloud Use Statement needed (name of the provider, security standard, how it is used; DUC page)?",
    "IRB: which local IRB documentation is needed for the IRB-flagged consent groups (phs001410 c2, phs001677 c2 and c3, "
    "phs000693 c28 and c30, phs000711 c3), and does the institution's IRB need to review the project?",
    "NPU: phs000711 limits use to not-for-profit organisations; is the institution not-for-profit?",
    "May aggregate results be shared with the code author, who is not an Approved User? The DUC forbids distributing "
    "data or data derivatives to anyone not named in the approved request without written NIH approval (F10-F12), and "
    "AnVIL recommends confirming with NIH before moving derived results out (F20). Which outputs (gene-set statistics "
    "only? per-gene statistics?) may leave the environment, and when (only after publication?)",
    "phs001677 has cases only: which control exomes (same capture kit IDT xGen v1.0 if possible, compatible consent, "
    "joint calling) would be requested in the same project, and is that consistent with their data use limitations?",
    "Can Python 3.11 with numpy, scipy, pandas and pyarrow be installed in the chosen environment (AnVIL help states "
    "Conda can be installed in interactive environments; F19 page)?",
]

CHECKLIST = [
    ("Code author (the user)", "Choose a candidate collaborating PI. The outreach shortlist was built for experimental "
     "collaborators; for this request the PI must be eligible to submit (F06), have an eRA Commons account and an "
     "institution with a Signing Official, an IT Director and a compliant environment. Nothing is sent by this package.",
     "-"),
    ("Code author", "Freeze the analysis plan before any data access: CHANGELOG_m30.md section 0.4, "
     "results/m30/pipeline_spec.json and the case minimum (to be fixed in the registration step, M29 or later).", "-"),
    ("Collaborating PI", "Confirm eligibility (F06) and the eRA Commons account; identify the Signing Official and the "
     "IT Director (F07).", "-"),
    ("Collaborator's institution", "Answer the security questions below; choose the environment; prepare the NIST SP "
     "800-171 (or ISO/IEC 27001/27002) attestation (F14-F16).", "-"),
    ("Collaborator's IRB", "Provide local IRB documentation for IRB-flagged consent groups.", "-"),
    ("Collaborating PI", "Create the dbGaP project; select the consent groups listed under 'consent fit'; paste the "
     "research use statement (<= 2,000 characters), the non-technical summary (<= 1,100 characters) and, if needed, the "
     "Cloud Use Statement; list collaborators (external collaborators need their own request, F08).", "-"),
    ("Signing Official", "Review, approve and co-sign the request (F05).", "time not stated on the pages read"),
    ("NIH Data Access Committee (one per study: NCI, NIAMS, NHGRI, NHLBI)", "Review against the data use limitations; "
     "approve, reject or return for revision (F05).", "average two weeks, varies (F04, search snippet)"),
    ("Collaborating PI", "After approval: dbGaP download (phs001677, phs000711, phs000655, phs000204), AnVIL "
     "(phs003047, phs000693), or Kids First portal linked to the eRA Commons ID and CAVATICA (phs001410).", "-"),
    ("Collaborating PI", "Run amc_sc.m30_pipeline.run_cohort inside the environment; keep per-gene files there; release "
     "only what the DUC and NIH allow (F10-F12, F20); acknowledge the submitting investigators in publications (DUC).",
     "-"),
    ("Collaborating PI and Signing Official", "Annual progress update and renewal or close-out before the one-year "
     "access period ends (F09); data destruction confirmed at close-out.", "one year (F09); reminders 30 and 14 days "
     "before expiry (F25, search snippet)"),
]


def package_markdown(links: dict) -> str:
    """DATA_ACCESS_PACKAGE.md composed from results/m30 tables (no number is retyped).  ``links`` maps names to
    markdown links (e.g. artifact markers) for COLLABORATOR_OUTREACH.md, the earlier draft and the design log."""
    coh = pd.read_csv(OUT / "cohorts.csv")
    cg = pd.read_csv(OUT / "consent_groups.csv")
    facts = pd.read_csv(OUT / "official_sources.csv")
    texts = pd.read_csv(OUT / "request_texts.csv")
    L = []
    L.append("# DATA_ACCESS_PACKAGE - controlled human exome / genome cohorts (step M30)\n")
    L.append("Status: DRAFT for a collaborating principal investigator. Nothing has been submitted, registered or sent, "
             "and nobody has been contacted. No controlled-access data were requested, downloaded or processed. "
             "Research information only; nothing here is clinical or treatment guidance.\n")
    L.append("## 1. Who applies, and what the code author can receive\n")
    L.append("- The project's user has no institutional route (no PI with an eRA Commons account, no Signing Official, "
             "no NIST SP 800-171 environment). The request must therefore be made by a collaborating PI at an eligible "
             "institution, who becomes the Approved User (F06, F07).\n"
             "- The user's role is code author: the pre-specified analysis (CHANGELOG_m30.md section 0.4) and the "
             "pipeline `amc_sc.m30_pipeline`, tested on SYNTHETIC data only. The user does not access the data.\n"
             "- Under the Data Use Certification (version of January 25, 2025, for all seven studies; F13), data and "
             "data derivatives may not be given to anyone not named in the approved request without written NIH "
             "approval (F10); external collaborators must be approved independently (F08, F11); data may move within a "
             "collaboration only if every member is an Approved User through their own institution (F12). Unless NIH "
             "or the DAC agree otherwise, the user would see only published results.\n"
             f"- Candidate collaborators: the shortlist and draft first message in {links.get('outreach', 'COLLABORATOR_OUTREACH.md')} "
             "(built for experimental collaborators, nobody contacted). One shortlisted name, Christina A. Gurnett, is "
             "listed in the dbGaP study files as PI of phs001677 and co-investigator of phs001410 (GapExchange XML). "
             "Whether a study's own investigators could run the code on their data under their own approvals is for "
             "them and their IRB to decide; this package does not assume it.\n"
             f"- Earlier draft superseded by this package: {links.get('draft', 'DATA_ACCESS_REQUESTS.md')}.\n")
    L.append("## 2. Verified cohorts (public dbGaP study files and NCBI E-utilities; `results/m30/cohorts.csv`)\n")
    t = coh[["phs", "accession_latest", "title", "data_types", "n_participants", "participants_by_consent", "dac",
             "access_route"]].copy()
    t["n_participants"] = t["n_participants"].astype("Int64").astype(str).replace("<NA>", "not stated")
    L.append(_md_table(t) + "\n")
    L.append("Principal investigators (GapExchange XML), notes and unverified items, per cohort:\n")
    for _, r in coh.iterrows():
        L.append(f"- **{r['phs']}** ({r['accession_latest']}; {r['candidate_status']}). PI(s): {r['pis']}. "
                 f"{r['notes']} Not verified: {r['not_verified']} Sources: {r['url_gapexchange']} ; "
                 f"{r['url_study_report']} ; {r['url_release_notes']}"
                 + (f" ; {r['url_eutils_record']}" if isinstance(r["url_eutils_record"], str) and r["url_eutils_record"]
                    else "") + f" ; study page {r['url_study_page']}")
    L.append("\nThe cohort search (E-utilities db=gap, ten terms, all pages) screened 103 studies; the screen with the "
             "reason for each decision is `results/m30/cohort_search_screen.csv`.\n")
    L.append("## 3. Aims and consent fit (pre-check by fixed rules; the DAC decides; `results/m30/consent_groups.csv`)\n")
    L.append("- Aim 1: replicate the M26 statistic (rare pLoF burden for scoliosis, AMC genes versus genes matched on "
             "CDS length and LOEUF; calibrated by case-label permutation).\n- Aim 2: intersection versus AMC-only genes "
             "(AMC-only = not annotated with scoliosis, which is not 'no scoliosis').\n- Aim 3: allelic series within "
             "MYH3, PIEZO2, RYR1, FBN2, TNNI2.\n")
    t2 = cg[["phs", "consent_group", "code", "participants", "fit_aim1", "fit_aim3"]].copy()
    t2["participants"] = t2["participants"].astype("Int64").astype(str).replace("<NA>", "-")
    L.append(_md_table(t2) + "\n")
    L.append("Aim 2 uses the same data as Aim 1, so its fit equals that of Aim 1. Feasibility that the consent codes do "
             "not show: phs001677 has cases only (Aim 1 needs external control exomes, jointly called); phs001410 has "
             "281 affected participants, below the M26 minimum of 1,000 cases; for phs000693, phs000711, phs003047 and "
             "phs000655 the number of participants with scoliosis or arthrogryposis is not in the public files.\n")
    L.append("## 4. Request texts (character counts from `results/m30/request_texts.csv`)\n")
    for _, r in texts.iterrows():
        lim = f" of at most {int(r['limit'])}" if str(r["limit"]) not in ("", "nan") else ""
        L.append(f"### {r['field']} ({int(r['n_characters'])} characters{lim})\n")
        L.append("```text\n" + r["text"] + "\n```\n")
    L.append("Limits: the NIH tips PDF (2015) states 2,200 characters for the research use statement and 1,100 for the "
             "non-technical summary; the current dbGaP FAQ states 2,000 and 1,100. The stricter values are used "
             "(`results/m30/request_text_limits.csv`). Text in square brackets is for the collaborator to complete; "
             "keep the completed research use statement within 2,000 characters.\n")
    L.append("## 5. Security environment (NIST SP 800-171)\n")
    L.append("All users in possession of NIH controlled-access data must protect it in accordance with NIST SP "
             "800-171, and the institution attests compliance (F14); a third-party or cloud system needs its own "
             "attestation (F15); non-U.S. users may attest to ISO/IEC 27001/27002 (F16). The requirement applies to new "
             "or renewed agreements from January 25, 2025 (F17, NOT-OD-24-157). This sandbox is not such a system. No "
             "platform is called compliant here on our own authority: AnVIL states that it meets NIST SP 800-171 "
             "(F18, F19); for CAVATICA only a FedRAMP / FISMA statement was seen (F23).\n")
    L.append("Questions for the collaborator's institution:\n")
    for i, q in enumerate(SECURITY_QUESTIONS, 1):
        L.append(f"{i}. {q}")
    L.append("")
    L.append("## 6. Checklist: who does what, in order\n")
    L.append(_md_table(pd.DataFrame(CHECKLIST, columns=["who", "what", "stated duration"])) + "\n")
    L.append("## 7. Pipeline (runs only inside the approved environment)\n")
    L.append("- Code: `src/amc_sc/m30_pipeline.py`; specification `results/m30/pipeline_spec.json`; gene reference "
             "`data/processed/m30_gene_reference.parquet` (or `reference_from_gnomad` on the public gnomAD v2.1.1 "
             "constraint file).\n- Inputs: a biallelic VEP + LOFTEE annotated VCF and a sample manifest (sample_id, "
             "scoliosis 1/0, optional stratum, covariates and negative-control phenotypes), or per-sample carrier "
             "counts, or gene-level burden results.\n- Masks as Genebass (F24): pLoF = LOFTEE high-confidence; "
             "missense|LC = missense, in-frame indels and LOFTEE low-confidence; synonymous (negative control); "
             "variants with minor allele frequency at most 0.01.\n- Call: `run_cohort(manifest, out_dir, vcf=..., "
             "negative_controls=(...), strata_col='stratum', covariates=pd.read_parquet('data/processed/"
             "gene_covariates.parquet'), hub_genes=[Ensembl IDs])`. `out_dir` must lie outside this repository (the "
             "pipeline refuses `results/` and `data/`). Files named `*_DATA_DERIVATIVE*` and every per-gene table stay "
             "in the environment.\n- No GWAS effect sign is used; inputs naming GCST006902 are refused.\n"
             "- Tests: `python scripts/gate.py m30` (SYNTHETIC fixtures only).\n")
    L.append("## 8. Official sources (`results/m30/official_sources.csv`)\n")
    L.append(_md_table(facts[["fact_id", "fact", "value", "url", "retrieval"]]) + "\n")
    L.append("'search snippet only' = text seen in a web-search result of the official URL because the page could not "
             "be fetched (reason in the CSV); these facts are not counted as verified.\n")
    L.append(f"Design log: {links.get('design', 'CHANGELOG_m30.md')}.\n")
    return "\n".join(L)
