"""M30 request texts (DRAFTS for a collaborating principal investigator; nothing has been submitted).

The user of this project has no institutional route (no PI with an eRA Commons account, no signing official, no NIST SP
800-171 environment).  The texts are therefore written for submission by a collaborating PI at an eligible institution,
who becomes the Approved User; the project's code author contributes the pre-specified analysis code only and does not
access the data.  Square brackets mark fields the collaborator must fill in.

Limits (results/m30/request_text_limits.csv): research use statement 2,000 characters (dbGaP FAQ; the NIH tips PDF of
2015 states 2,200 - the stricter value is used), non-technical summary 1,100 characters including spaces.
"""
from __future__ import annotations

LIMITS = {
    "research_use_statement": 2000,
    "non_technical_summary": 1100,
}

RESEARCH_USE_STATEMENT = (
    "Objectives. Genes that cause arthrogryposis multiplex congenita (AMC; 441 genes catalogued by Latypova et al., "
    "Genes 2021) are often also linked to scoliosis. In public UK Biobank exome statistics, AMC genes showed a small "
    "excess of rare loss-of-function burden for scoliosis, partly shared with unrelated diagnoses. We will test whether "
    "this excess replicates in sequence data of individuals with scoliosis, and whether it differs between AMC genes "
    "with and without a scoliosis annotation.\n"
    "Design and analysis. Within each requested dataset, individuals with scoliosis are cases and unaffected "
    "individuals are controls [or: approved control exomes named here, jointly called]. Per gene we count carriers of "
    "rare predicted loss-of-function variants (secondary: missense and synonymous variants) and compute a Fisher exact "
    "burden statistic. AMC genes are compared with genes matched on coding length and constraint by a stratified "
    "Wilcoxon test, calibrated by permutation of case labels. Secondary aims: genes shared by AMC and scoliosis versus "
    "AMC-only genes; within MYH3, PIEZO2, RYR1, FBN2 and TNNI2, whether variant class or protein position differs by "
    "scoliosis status. Phenotypes used: scoliosis status and severity where recorded; sex and genetic principal "
    "components as covariates. The analysis plan is pre-registered before data access.\n"
    "Data use limitations. The research concerns the genetics of scoliosis and arthrogryposis, inherited "
    "musculoskeletal disorders, consistent with the HMB, GRU, musculoskeletal and scoliosis consents requested. No "
    "study of ancestry or population origins. Local IRB approval will be provided where required. Each study is "
    "analysed separately; results are combined only as summary statistics.\n"
    "Collaboration. The analysis code was written by [name, affiliation], who will not access the data. No data or "
    "derived data leave the approved environment except as the Data Use Certification allows."
)

NON_TECHNICAL_SUMMARY = (
    "Arthrogryposis multiplex congenita (AMC) is a group of conditions in which babies are born with stiff joints. Many "
    "of the genes involved can also cause a curved spine (scoliosis). We will use existing genetic data to ask whether "
    "rare changes that switch off these genes are more common in people with scoliosis than in people without it, and "
    "whether genes known for both conditions behave differently from genes known only for joint stiffness. We will also "
    "ask whether the type or position of a genetic change in a few key muscle genes is related to scoliosis. The results "
    "may help explain why some children with these conditions develop scoliosis and which genes matter for it. No "
    "attempt will be made to identify or contact any participant."
)

CLOUD_USE_STATEMENT = (
    "[Only if a cloud or third-party system is used.] The data will be stored and analysed in [name of the cloud "
    "service provider or third-party system, e.g. the AnVIL platform for AnVIL-hosted studies, or the institution's "
    "approved environment], which [the institution attests / the provider states] meets NIST SP 800-171. The "
    "pre-specified analysis code (Python) runs inside that environment; individual-level data and per-gene results stay "
    "there; only aggregate results permitted by the Data Use Certification are exported."
)

TEXTS = {
    "research_use_statement": RESEARCH_USE_STATEMENT,
    "non_technical_summary": NON_TECHNICAL_SUMMARY,
    "cloud_use_statement": CLOUD_USE_STATEMENT,
}
