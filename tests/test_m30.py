"""Gate of M30 (data-access package; no hypothesis test).

Every cohort-pipeline test runs on SYNTHETIC fixtures defined in this file (gene IDs 'ENSGSYN...', samples 'S...');
nothing synthetic is written to results/.  No test asserts an empirical outcome.
"""
import gzip
import hashlib
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy import stats as st

from amc_sc import EXTERNAL, PROCESSED, RAW, REPO_ROOT, RESULTS
from amc_sc import burden as B
from amc_sc import fetch as F
from amc_sc import m26 as M26
from amc_sc import m30
from amc_sc import m30_cohorts as MC
from amc_sc import m30_pipeline as P
from amc_sc import m30_sources as MS
from amc_sc import m30_texts as T

OUT = RESULTS / "m30"
NAMED = ["phs001410", "phs001677", "phs000693", "phs000711", "phs003047"]


# ------------------------------------------------------------------------------------------------ SYNTHETIC fixtures
def synthetic_cohort(n_genes=1500, n_amc=300, n_scol=100, n_cases=150, n_controls=300, enrich=1.0, seed=7):
    """SYNTHETIC gene reference, manifest and carrier counts (planted pLoF enrichment in AMC genes among cases)."""
    rng = np.random.default_rng(seed)
    ids = np.array([f"ENSGSYN{i:07d}" for i in range(n_genes)])
    part = np.array(["none"] * n_genes, dtype=object)
    part[:n_amc // 2] = "amc_sc_intersection"
    part[n_amc // 2:n_amc] = "amc_only"
    part[n_amc:n_amc + n_scol] = "scoliosis_only"
    rng.shuffle(part)
    cds = np.exp(rng.normal(7.2, 0.6, n_genes)).round()
    ref = pd.DataFrame({"ensembl_gene_id": ids, "hgnc_id": [f"HGNC:SYN{i}" for i in range(n_genes)],
                        "cds_length": cds, "LOEUF": rng.uniform(0.1, 2.0, n_genes),
                        "in_A": np.isin(part, ["amc_sc_intersection", "amc_only"]),
                        "in_S": np.isin(part, ["amc_sc_intersection", "scoliosis_only"]), "partition": part})
    N = n_cases + n_controls
    samples = np.array([f"S{i:05d}" for i in range(N)])
    case = np.r_[np.ones(n_cases, int), np.zeros(n_controls, int)]
    man = pd.DataFrame({"sample_id": samples, "scoliosis": case, "stratum": rng.integers(0, 2, N),
                        "neg1": rng.integers(0, 2, N), "neg2": rng.integers(0, 2, N)})
    rows = []
    for mask, mult in (("pLoF", 1.0), ("missense|LC", 3.0), ("synonymous", 2.0)):
        q = np.clip(cds / 2e5 * mult, 0.001, 0.08)
        for gi in range(n_genes):
            pr = np.full(N, q[gi])
            if mask == "pLoF" and ref["in_A"].iloc[gi]:
                pr[case == 1] *= enrich
            for h in np.flatnonzero(rng.random(N) < pr):
                rows.append((samples[h], ids[gi], mask, 1))
    counts = pd.DataFrame(rows, columns=["sample_id", "ensembl_gene_id", "mask", "n_alleles"])
    return ref, man, counts


@pytest.fixture(scope="module")
def syn():
    return synthetic_cohort(enrich=3.0)


@pytest.fixture(scope="module")
def syn_null():
    return synthetic_cohort(enrich=1.0, seed=11)


CSQ_FORMAT = "Allele|Consequence|IMPACT|SYMBOL|Gene|Feature|CANONICAL|Protein_position|LoF"


def _vcf_text(records, samples):
    head = ["##fileformat=VCFv4.2",
            f'##INFO=<ID=CSQ,Number=.,Type=String,Description="SYNTHETIC VEP annotation. Format: {CSQ_FORMAT}">',
            "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"] + samples)]
    return "\n".join(head + records) + "\n"


def _rec(pos, vid, alt, csq, gts, fmt="GT:DP:GQ:AD"):
    return "\t".join(["1", str(pos), vid, "A", alt, ".", "PASS", f"CSQ={csq}", fmt] + gts)


HOMREF = "0/0:30:99:30,0"
HET = "0/1:30:99:15,15"


@pytest.fixture()
def synthetic_vcf(tmp_path):
    """SYNTHETIC VCF with one case for every rule of read_vcf (10 samples)."""
    S = [f"S{i}" for i in range(10)]

    def gts(**special):
        return [special.get(s, HOMREF) for s in S]
    recs = [
        _rec(1, "v_hc", "T", "T|stop_gained|HIGH|G1|ENSGSYN1|T1|YES|12|HC", gts(S1=HET)),
        _rec(2, "v_mis", "T", "T|missense_variant|MODERATE|G1|ENSGSYN1|T1|YES|40|", gts(S2="0/1:30:99:19,1", S3=HET)),
        _rec(3, "v_lc", "T", "T|frameshift_variant|HIGH|G2|ENSGSYN2|T2|YES|77|LC", gts(S4="0/1:5:99:3,2", S5=HET)),
        _rec(4, "v_syn", "T", "T|synonymous_variant|LOW|G2|ENSGSYN2|T2|YES|90|", gts(S6=HET)),
        _rec(5, "v_common", "T", "T|missense_variant|MODERATE|G2|ENSGSYN2|T2|YES|95|",
             gts(S0=HET, S1=HET, S2=HET, S3=HET, S4=HET, S5=HET)),
        _rec(6, "v_intron", "T", "T|intron_variant|MODIFIER|G2|ENSGSYN2|T2|YES||", gts(S7=HET)),
        _rec(7, "v_two", "T", "T|stop_gained|HIGH|G3|ENSGSYN3|T3a||5|HC,T|missense_variant|MODERATE|G3|ENSGSYN3|T3b|YES|5|",
             gts(S8=HET)),
        _rec(8, "v_hap", "T", "T|stop_gained|HIGH|G4|ENSGSYN4|T4|YES|3|HC", gts(S7="1:6:99:0,6")),
        _rec(9, "v_major", "T", "T|missense_variant|MODERATE|G5|ENSGSYN5|T5|YES|8|",
             [("0/1:30:99:15,15" if s == "S9" else "1/1:30:99:0,30") for s in S]),
        _rec(10, "v_gq", "T", "T|missense_variant|MODERATE|G6|ENSGSYN6|T6|YES|9|", gts(S0="0/1:30:10:15,15", S1=HET)),
    ]
    p = tmp_path / "SYNTHETIC.vcf.gz"
    with gzip.open(p, "wt") as fh:
        fh.write(_vcf_text(recs, S))
    return p, S


# ------------------------------------------------------------------------------------------------ per-gene statistic
def test_fisher_table_matches_scipy_bruteforce():
    rng = np.random.default_rng(1)
    for _ in range(60):
        N = int(rng.integers(5, 120))
        n1 = int(rng.integers(1, N))
        K = int(rng.integers(1, N + 1))
        lo, tab = P.fisher_two_sided_table(N, n1, K)
        for a in range(lo, lo + len(tab)):
            ref = st.fisher_exact([[a, n1 - a], [K - a, N - n1 - K + a]]).pvalue
            assert tab[a - lo] == pytest.approx(ref, rel=1e-9, abs=1e-15)


def test_gene_statistics_match_bruteforce():
    from scipy import sparse
    rng = np.random.default_rng(2)
    X = (rng.random((40, 60)) < 0.08).astype(int)
    X[0, :] = 0
    X[0, 0] = 1                                   # one carrier
    M = sparse.csr_matrix(X)
    case = np.r_[np.ones(20, int), np.zeros(40, int)]
    r = P.gene_statistics(M, case, P.FisherLookup(60, 20))
    for g in range(40):
        a, K = int(X[g, case == 1].sum()), int(X[g].sum())
        if K == 0:
            continue
        p = st.fisher_exact([[a, 20 - a], [K - a, 40 - (K - a)]]).pvalue
        sgn = np.sign(a / 20 - (K - a) / 40)
        z = sgn * st.norm.isf(np.clip(p, B.P_MIN, B.P_MAX) / 2)
        assert r["p"][g] == pytest.approx(p, rel=1e-9) and r["z"][g] == pytest.approx(z, rel=1e-9, abs=1e-12)


def test_signed_z_sign_convention():
    from scipy import sparse
    X = np.zeros((3, 20), int)
    X[0, :5] = 1            # carriers only among cases -> z > 0
    X[1, 10:15] = 1         # carriers only among controls -> z < 0
    X[2, [0, 10]] = 1       # equal carrier fractions -> z == 0
    case = np.r_[np.ones(10, int), np.zeros(10, int)]
    z = P.gene_statistics(sparse.csr_matrix(X), case, P.FisherLookup(20, 10))["z"]
    assert z[0] > 0 and z[1] < 0 and z[2] == 0


def test_permute_within_strata_preserves_counts():
    rng = np.random.default_rng(3)
    case = np.r_[np.ones(30, int), np.zeros(70, int)]
    strata = rng.integers(0, 3, 100)
    perm = P.permute_within(case, strata, np.random.default_rng(4))
    for s in range(3):
        assert perm[strata == s].sum() == case[strata == s].sum()


def test_firth_gene_statistics_equals_direct_fit():
    from scipy import sparse
    from amc_sc import stats as S
    rng = np.random.default_rng(5)
    n = 120
    man = pd.DataFrame({"sample_id": [f"S{i}" for i in range(n)], "scoliosis": rng.integers(0, 2, n),
                        "age": rng.normal(15, 3, n)})
    X = (rng.random((2, n)) < 0.2).astype(int)
    out = P.firth_gene_statistics(sparse.csr_matrix(X), ["ENSGSYN1", "ENSGSYN2"], man, "scoliosis", ["age"])
    age = (man["age"] - man["age"].mean()) / man["age"].std(ddof=0)
    d = pd.DataFrame({"const": 1.0, "age": age, "carrier": X[1].astype(float)})
    r = S.firth_logistic(d, man["scoliosis"].to_numpy(float), test=["carrier"]).set_index("term").loc["carrier"]
    assert out.loc[1, "p_firth"] == pytest.approx(r["p_plrt"], rel=1e-10)


# ------------------------------------------------------------------------------------------------ annotation and VCF
def test_classify_masks():
    assert P.classify("stop_gained", "HC") == "pLoF"
    assert P.classify("frameshift_variant&splice_region_variant", "LC") == "missense|LC"
    assert P.classify("missense_variant", "") == "missense|LC"
    assert P.classify("inframe_deletion", None) == "missense|LC"
    assert P.classify("synonymous_variant", "") == "synonymous"
    assert P.classify("intron_variant", "") is None


def test_read_vcf_rules(synthetic_vcf):
    path, S = synthetic_vcf
    cv, vt = P.read_vcf(path, sample_ids=S, max_maf=0.25)
    got = {(r.variant_id, r.sample_id, r.mask, r.n_alleles) for r in cv.itertuples()}
    expected = {("v_hc", "S1", "pLoF", 1),
                ("v_mis", "S3", "missense|LC", 1),          # S2 fails allele balance (1/20)
                ("v_lc", "S5", "missense|LC", 1),           # S4 fails depth (5 < 10)
                ("v_syn", "S6", "synonymous", 1),
                ("v_two", "S8", "missense|LC", 1),          # canonical entry only
                ("v_hap", "S7", "pLoF", 1),                 # haploid call, depth 6 >= 5
                ("v_major", "S9", "missense|LC", 1),        # minor allele is the reference allele
                ("v_gq", "S1", "missense|LC", 1)}           # S0 fails GQ (10 < 20)
    assert got == expected
    assert "v_common" not in set(vt["variant_id"]) and "v_intron" not in set(vt["variant_id"])
    cv2, _ = P.read_vcf(path, sample_ids=S, max_maf=0.25, canonical_only=False)
    assert set(cv2.loc[cv2.variant_id == "v_two", "mask"]) == {"pLoF"}
    assert cv.loc[cv.variant_id == "v_hc", "protein_position"].iloc[0] == 12


def test_read_vcf_refuses_multiallelic(tmp_path):
    p = tmp_path / "SYNTHETIC_multi.vcf"
    p.write_text(_vcf_text([_rec(1, "m", "T,C", "T|missense_variant|M|G|ENSGSYN1|T|YES|1|", ["0/1:30:99:15,15"])],
                           ["S0"]))
    with pytest.raises(ValueError, match="multi-allelic"):
        P.read_vcf(p)


def test_modes_agree(synthetic_vcf, syn):
    path, S = synthetic_vcf
    cv, _ = P.read_vcf(path, sample_ids=S, max_maf=0.25)
    counts = P.collapse(cv)
    assert counts.groupby(["sample_id", "ensembl_gene_id", "mask"]).size().max() == 1
    ref, man, cnt = syn
    A = P.analyse_phenotype(cnt, man, "scoliosis", ref)
    f = A["frame"]
    g = []
    for mask in P.MASKS:
        tag = P.MASK_TAG[mask]
        d = f.dropna(subset=[f"p_burden_{tag}"])
        g.append(pd.DataFrame({"ensembl_gene_id": d["ensembl_gene_id"], "mask": mask,
                               "p_burden": d[f"p_burden_{tag}"], "beta_burden": d[f"beta_{tag}"]}))
    fg = P.frame_from_gene_results(pd.concat(g), ref)
    m = f[["ensembl_gene_id", "z_pLoF", "z_missense_LC"]].merge(fg[["ensembl_gene_id", "z_pLoF", "z_missense_LC"]],
                                                                on="ensembl_gene_id")
    assert np.allclose(m["z_pLoF_x"], m["z_pLoF_y"], equal_nan=True)
    assert np.allclose(m["z_missense_LC_x"], m["z_missense_LC_y"], equal_nan=True)


# ------------------------------------------------------------------------------------------------ gene-set test
def test_matched_tests_reuse_m26_functions(syn):
    ref, man, cnt = syn
    f = P.analyse_phenotype(cnt, man, "scoliosis", ref)["frame"]
    t = P.matched_tests(f, "scoliosis", perm=False).set_index("analysis")
    d = M26.analysis_set(f, "z_pLoF", "AMC")
    cell = B.nested_cells(d, ["log10_cds", "LOEUF"], [10, 5], "ensembl_gene_id")
    direct = B.van_elteren(d["z_pLoF"].to_numpy(float), d["g"].to_numpy(int), cell)
    assert t.loc["primary", "theta"] == pytest.approx(direct["theta"], rel=1e-12)
    assert t.loc["primary", "p_one_sided"] == pytest.approx(direct["p_one_sided"], rel=1e-12)
    assert set(d.loc[d["g"] == 0, "partition"]) == {"none"}       # scoliosis-only genes excluded


def test_sample_permutation_calibration_rule(syn):
    ref, man, cnt = syn
    A = P.analyse_phenotype(cnt, man, "scoliosis", ref, "stratum")
    genes, M = A["matrices"]["pLoF"]
    tab1, info1 = P.sample_permutation_calibration(M, genes, A["case"], A["strata"], A["frame"], n_perm=30)
    tab2, info2 = P.sample_permutation_calibration(M, genes, A["case"], A["strata"], A["frame"], n_perm=30)
    assert tab1.equals(tab2) and info1 == info2                       # seed 42, deterministic
    ge = int((tab1["theta"] >= info1["theta_observed"] - 1e-12).sum())
    assert info1["p_calibrated_one_sided"] == (1 + ge) / 31
    prim = P.matched_tests(A["frame"], "scoliosis", perm=False).set_index("analysis").loc["primary", "theta"]
    assert info1["theta_observed"] == pytest.approx(prim, rel=1e-12)


def test_calibration_summary_formulas():
    r = P.calibration_summary(0.6, np.array([0.5, 0.55, 0.62, 0.48]), se_null=0.02)
    assert r["n_theta_ge_primary"] == 1 and r["empirical_p_one_sided"] == pytest.approx(2 / 5)
    sd = np.std([0.5, 0.55, 0.62, 0.48], ddof=1)
    z = (0.6 - 0.5375) / np.sqrt(0.02 ** 2 + sd ** 2 / 4)
    assert r["centre_shifted_p_one_sided"] == pytest.approx(st.norm.sf(z), rel=1e-12)


def test_run_cohort_end_to_end_synthetic(syn, tmp_path):
    ref, man, cnt = syn
    cov = pd.DataFrame({"ensembl_gene_id": ref["ensembl_gene_id"], "in_A": ref["in_A"], "in_S": ref["in_S"],
                        "cds_length": ref["cds_length"], "LOEUF": ref["LOEUF"],
                        "pubmed_count": np.arange(len(ref)) % 50, "gtex_tau": np.linspace(0.2, 0.9, len(ref))})
    res = P.run_cohort(man, tmp_path / "out", counts=cnt, ref=ref, negative_controls=("neg1", "neg2"),
                       strata_col="stratum", covariates=cov, n_sample_perm=40, cohort_label="SYNTHETIC")
    files = {p.name for p in (tmp_path / "out").iterdir()}
    assert {"m30_cohort_primary.json", "matched_tests.csv", "sample_permutation_thetas.csv",
            "negative_control_phenotypes.csv", "gene_statistics_DATA_DERIVATIVE.csv", "tail.csv", "regression.csv",
            "balance.csv", "partition_contrast.csv"} <= files
    pr = json.loads((tmp_path / "out" / "m30_cohort_primary.json").read_text())
    assert pr["outcome_by_m26_rule"] == "not assessable" and "minimums not met" in pr["reason_if_not_assessable"]
    assert pr["n_cases"] == 150 and pr["n_controls"] == 300
    # planted SYNTHETIC enrichment is recovered (method check, not an empirical result)
    assert pr["theta"] > 0.6 and pr["p_calibrated_sample_permutation"] <= 0.05
    assert len(res["negative_controls"]) == 2


def test_null_fixture_bounds(syn_null, tmp_path):
    ref, man, cnt = syn_null
    res = P.run_cohort(man, tmp_path / "null", counts=cnt, ref=ref, n_sample_perm=20)
    pr = res["primary"]
    assert 0 <= pr["theta"] <= 1 and 0 < pr["p_one_sided_nominal"] <= 1
    assert 1 / 21 <= pr["p_calibrated_sample_permutation"] <= 1


def test_guards(tmp_path):
    with pytest.raises(ValueError, match="GCST006902"):
        P.guard_paths(tmp_path / "GCST006902_buildGRCh37.tsv")
    with pytest.raises(ValueError, match="GCST006902"):
        P.read_vcf(tmp_path / "gcst006902.vcf")
    with pytest.raises(ValueError, match="outside the repository"):
        P.guard_out_dir(RESULTS / "m30" / "cohort_run")
    with pytest.raises(ValueError, match="outside the repository"):
        P.guard_out_dir(PROCESSED)
    assert not (RESULTS / "m30" / "cohort_run").exists()


def test_allelic_series_synthetic():
    rows = []
    for i in range(6):
        rows.append((f"C{i}", "ENSGSYN1", f"a{i}", "pLoF", 10 + 10 * i, 1))
        rows.append((f"K{i}", "ENSGSYN1", f"b{i}", "missense|LC", 500 + 10 * i, 1))
    rows += [("C0", "ENSGSYN2", "x", "pLoF", 5, 1), ("C1", "ENSGSYN2", "y", "pLoF", 6, 1), ("K0", "ENSGSYN2", "z", "pLoF", 7, 1)]
    cv = pd.DataFrame(rows, columns=["sample_id", "ensembl_gene_id", "variant_id", "mask", "protein_position", "n_alleles"])
    man = pd.DataFrame({"sample_id": [f"C{i}" for i in range(6)] + [f"K{i}" for i in range(6)],
                        "scoliosis": [1] * 6 + [0] * 6})
    dom = pd.DataFrame({"ensembl_gene_id": ["ENSGSYN1"], "start": [1], "end": [100]})
    r = P.allelic_series(cv, man, "scoliosis", ["ENSGSYN1", "ENSGSYN2"], domains=dom, n_perm=200).set_index("ensembl_gene_id")
    assert r.loc["ENSGSYN1", "class_p_two_sided"] == pytest.approx(st.fisher_exact([[6, 0], [0, 6]]).pvalue)
    assert r.loc["ENSGSYN1", "position_ks"] == pytest.approx(1.0)
    assert 1 / 201 <= r.loc["ENSGSYN1", "position_perm_p"] <= 1
    assert r.loc["ENSGSYN1", "domain_p_two_sided"] == pytest.approx(st.fisher_exact([[6, 0], [0, 6]]).pvalue)
    assert r.loc["ENSGSYN2", "outcome"] == "not assessable"


# ------------------------------------------------------------------------------------------------ reference table
def test_reference_table():
    ref = P.load_reference()
    gw = pd.read_parquet(PROCESSED / "m15_genomewide_features.parquet")
    harm = pd.read_parquet(PROCESSED / "harmonized_gene_sets.parquet")
    assert ref["ensembl_gene_id"].is_unique and ref["ensembl_gene_id"].notna().all()
    assert not [c for c in ref.columns if c.startswith("cao_")]                      # R2: no specificity scores
    m = ref.merge(gw[["hgnc_id", "cds_length", "LOEUF"]], on="hgnc_id", suffixes=("", "_m15"))
    assert np.allclose(m["cds_length"], m["cds_length_m15"], equal_nan=True)
    assert np.allclose(m["LOEUF"], m["LOEUF_m15"], equal_nan=True)
    j = ref[ref["partition"] != "none"].merge(harm[["hgnc_id", "partition"]], on="hgnc_id", suffixes=("", "_h"))
    assert (j["partition"] == j["partition_h"]).all()
    assert int(ref["in_A"].sum()) <= 441 and (ref[["cds_length", "LOEUF"]].notna().all(axis=1)).sum() > 15000


def test_reference_from_gnomad_synthetic(tmp_path):
    p = tmp_path / "SYNTHETIC_lof_metrics.txt.bgz"
    df = pd.DataFrame({"gene": ["A", "B", "C"], "gene_id": ["ENSGSYN1", "ENSGSYN2", "ENSGSYN3"],
                       "transcript": ["t1", "t2", "t3"], "chromosome": ["1", "1", "X"], "cds_length": [900, 1200, 3000],
                       "pLI": [0.1, 0.9, 0.5], "oe_lof_upper": [1.2, 0.2, 0.6]})
    with gzip.open(p, "wt") as fh:
        df.to_csv(fh, sep="\t", index=False)
    harm = pd.DataFrame({"ensembl_gene_id": ["ENSGSYN2"], "hgnc_id": ["HGNC:SYN2"], "in_A": [True], "in_S": [False],
                         "partition": ["amc_only"]})
    ref = P.reference_from_gnomad(p, harm)
    assert list(ref["partition"]) == ["none", "amc_only", "none"] and ref["LOEUF"].tolist() == [1.2, 0.2, 0.6]


# ------------------------------------------------------------------------------------------------ cohort tables
def test_cohort_table_schema_and_sources():
    coh = pd.read_csv(OUT / "cohorts.csv")
    need = {"phs", "accession_latest", "title", "data_types", "n_participants", "consent_groups", "dac", "pis",
            "access_route", "notes", "not_verified", "url_gapexchange", "url_study_report", "candidate_status"}
    assert need <= set(coh.columns)
    assert set(NAMED) <= set(coh["phs"]) and coh["phs"].is_unique
    assert coh["url_gapexchange"].str.startswith("https://ftp.ncbi.nlm.nih.gov/dbgap/studies/").all()
    for _, r in coh.iterrows():
        acc = MS.latest_version(r["phs"])
        assert r["accession_latest"] == acc
        gx = MS.parse_gapexchange(MS.CACHE / "dbgap_ftp" / f"GapExchange_{acc}.xml")
        assert r["title"] == gx["title"]
        assert r["consent_groups"] == "; ".join(f"c{g['group']} {g['code']}" for g in gx["consent_groups"])
        assert isinstance(r["notes"], str) and isinstance(r["not_verified"], str)
    tot = coh.set_index("phs")["n_participants"]
    sr = MS.parse_study_report(MS.CACHE / "dbgap_ftp" / "Study_Report.phs001677.Scoliosis_1000Exomes.v1.p1.MULTI.pdf")
    assert tot["phs001677"] == sr["total_individuals"]
    assert pd.isna(tot["phs000693"])                       # every distribution set lists 0: not stated


def test_consent_fit_rules():
    assert MC.parse_consent_name("Disease-Specific (Scoliosis, idiopathic, IRB)", "DS-SCOID-IRB") == \
        ("DS", "Scoliosis, idiopathic", ["IRB"])
    assert MC.consent_fit("Disease-Specific (Scoliosis, idiopathic, IRB)", "")["aim1"] == "fits [conditions: IRB]"
    assert MC.consent_fit("Disease-Specific (Epilepsy)", "DS-EP")["aim3"] == "does not fit"
    assert MC.consent_fit("General Research Use", "GRU")["aim1"] == "fits"
    assert MC.consent_fit("Health/Medical/Biomedical (IRB, NPU)", "HMB-IRB-NPU")["aim2"] == "fits [conditions: IRB, NPU]"
    assert MC.consent_fit("Disease-Specific (Neuromuscular Disease)", "DS-NMD")["aim1"].startswith("uncertain")
    assert MC.consent_fit("Subjects did not participate in the study", "NRUP")["aim1"] == "not available"
    cg = pd.read_csv(OUT / "consent_groups.csv")
    allowed = re.compile(r"^(fits|uncertain \(DAC decides\)|does not fit|not determinable|not available)( \[conditions: .+\])?$")
    for a in ("fit_aim1", "fit_aim2", "fit_aim3"):
        assert cg[a].map(lambda v: bool(allowed.match(v))).all()


def test_screen_rules_and_complete_search():
    assert MC.is_sequencing("Agilent SureSelect Human All Exon v.2 Kit", "")
    assert not MC.is_sequencing("Illumina Infinium HumanExome BeadChip", "")
    assert not MC.is_sequencing("Roche NimbleGen Nimblegen Custom SeqCap", "")
    assert MC.is_sequencing("", "{'d_molecular_data_type_name': 'WXS'}")
    assert MC.phenotype_match("Freeman Sheldon Syndrome Exome", "") == "freeman sheldon"
    for term in MS.SEARCH_TERMS:                           # every page fetched: no truncation
        e = MS.load_esearch(term)
        ids = e["esearchresult"]["idlist"]
        assert len(ids) == int(e["esearchresult"]["count"])
        assert set(ids) <= set(MS.load_esummary(f"term_{term}"))
    scr = pd.read_csv(OUT / "cohort_search_screen.csv")
    assert scr["phs"].is_unique and scr["reason"].notna().all()
    assert set(scr.loc[scr["included"], "phs"]) <= set(pd.read_csv(OUT / "cohorts.csv")["phs"])


def test_official_sources_evidence_in_cache():
    facts = pd.read_csv(OUT / "official_sources.csv")
    assert facts["fact_id"].is_unique and facts["url"].str.startswith("https://").all()
    for _, r in facts[facts["retrieval"] == "cached"].iterrows():
        names = [r["cache_or_reason"]]
        if "<accession>" in names[0]:
            names = [f"m30/duc/DUC_{MS.latest_version(p)}.pdf" for p in NAMED + ["phs000204", "phs000655"]]
        for n in names:
            p = EXTERNAL / n
            text = MS.pdf_text(p) if p.suffix == ".pdf" else p.read_text(errors="replace")
            norm = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", text))
            assert re.sub(r"\s+", " ", r["evidence_phrase"]) in norm, (r["fact_id"], n)
    assert set(facts["retrieval"]) <= {"cached", "search snippet only"}


def test_request_texts_limits_and_package():
    for k, lim in T.LIMITS.items():
        assert len(T.TEXTS[k]) <= lim
    t = pd.read_csv(OUT / "request_texts.csv").set_index("field")
    for k, v in T.TEXTS.items():
        assert t.loc[k, "text"] == v and int(t.loc[k, "n_characters"]) == len(v)
    pkg = (REPO_ROOT / "DATA_ACCESS_PACKAGE.md").read_text()
    for v in T.TEXTS.values():
        assert v in pkg
    lim = pd.read_csv(OUT / "request_text_limits.csv")
    assert (lim["limit_used"] <= lim["stated_limit"]).all()
    assert "58094780-a9b7-485a-a800-158e1c35337f" in pkg            # collaborator shortlist linked
    for q in m30.SECURITY_QUESTIONS[:3]:
        assert q in pkg


def test_primary_json_not_assessable():
    d = json.loads((OUT / "m30_primary_test.json").read_text())
    keys = {"step", "question", "primary_test", "design_logged_utc", "n_total", "n_by_group", "effect_name", "effect",
            "ci95", "p_value", "outcome", "reason_if_not_assessable", "covariate_adjusted", "caveats"}
    assert keys <= set(d)
    assert d["outcome"] == "not assessable" and d["p_value"] is None
    assert d["reason_if_not_assessable"] == "no test by design (data-access step)"
    log = (REPO_ROOT / "CHANGELOG_m30.md").read_text()
    assert "## 0. Design (logged 2026-12-01T03:50:17Z" in log and d["design_logged_utc"].startswith("2026-12-01T03:50:17")
    first = min(v["retrieved_utc"] for k, v in json.loads(F.MANIFEST.read_text()).items() if k.startswith("m30/"))
    assert d["design_logged_utc"] < first


def test_pipeline_spec_and_genebass_definitions():
    spec = json.loads((OUT / "pipeline_spec.json").read_text())
    assert spec["max_maf_group"] == P.MAX_MAF_GROUP == 0.01 and set(spec["masks"]) == set(P.MASKS)
    xml = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", (EXTERNAL / "m30/literature/PMC9903662_genebass.xml").read_text()))
    assert "maxMAFforGroupTest = 0.01" in xml
    assert "High-confidence LoF variants (as indicated by LOFTEE)" in xml
    assert "Missense variants are grouped with in-frame insertions and deletions, as well as low-confidence LoF" in xml
    assert "depth ≥ 10" in xml and "genotype quality ≥ 20" in xml


# ------------------------------------------------------------------------------------------------ cache, manifest, determinism
def test_manifest_entries_cover_cache():
    man = json.loads(F.MANIFEST.read_text())
    delta = json.loads((RAW / "MANIFEST_m30_entries.json").read_text())
    files = sorted(str(p.relative_to(EXTERNAL)) for p in (EXTERNAL / "m30").rglob("*") if p.is_file())
    assert sorted(delta) == files
    for k in files:
        assert man[k] == delta[k]
        assert delta[k]["sha256"] == F.sha256_file(EXTERNAL / k) and delta[k]["bytes"] == (EXTERNAL / k).stat().st_size


def _hashes():
    return {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(OUT.iterdir()) if p.is_file()}


def test_runner_byte_identical_rerun():
    before = _hashes()
    m30.run()
    after = _hashes()
    m30.run()
    assert before == after == _hashes()
    assert len(before) == 10


def test_no_synthetic_or_cohort_output_in_results():
    for p in OUT.iterdir():
        txt = p.read_text(errors="replace")
        assert "ENSGSYN" not in txt and "DATA_DERIVATIVE" not in p.name
