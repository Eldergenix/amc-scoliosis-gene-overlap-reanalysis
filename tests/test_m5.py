"""M5 gate: sign-aware, time-windowed causal drug repurposing.

Invariants, numerical checks, schemas, the mandatory negative controls and determinism.  No test asserts an
empirical outcome of the scoring.  Fixtures labelled SYNTHETIC are built in memory and never written to results/.
"""
import hashlib
import itertools
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp

from amc_sc import PROCESSED, RESULTS, SEED
from amc_sc import causal as ca
from amc_sc import drugs, m5
from amc_sc import mechanism as mech

OUT = RESULTS / "m5"
NAMED_NMB = ("ROCURONIUM", "VECURONIUM", "PANCURONIUM", "ATRACURIUM", "CISATRACURIUM", "TUBOCURARINE")
CHRNG, CHRNA1, MYH3 = "HGNC:1967", "HGNC:1955", "HGNC:7573"


# ---------------------------------------------------------------------------------------------------------------
# fixtures: real outputs of the runner (must exist: the gate allows no skips)
# ---------------------------------------------------------------------------------------------------------------
@pytest.fixture(scope="module")
def res():
    need = ["signed_graph_edges.parquet", "graph_summary.json", "mechanism_annotations.csv",
            "expression_windows.csv", "drug_target_actions.parquet", "rejected_pairs.csv",
            "safe_repurposed_drugs.csv", "m5_targets.json", "all_pairs_scored.parquet",
            "score_separation.json", "blueprint_case_scores.csv", "literature_quote_verification.csv",
            "m5_preregistration.json", "README.md"]
    missing = [f for f in need if not (OUT / f).exists()]
    assert not missing, f"run `python -m amc_sc.m5` first; missing {missing}"
    return {
        "edges": pd.read_parquet(OUT / "signed_graph_edges.parquet"),
        "summary": json.loads((OUT / "graph_summary.json").read_text()),
        "mech": pd.read_csv(OUT / "mechanism_annotations.csv", dtype={"call": str}),
        "win": pd.read_csv(OUT / "expression_windows.csv"),
        "drugs": pd.read_parquet(OUT / "drug_target_actions.parquet"),
        "rejected": pd.read_csv(OUT / "rejected_pairs.csv", dtype={"mechanism_call": str}),
        "safe": pd.read_csv(OUT / "safe_repurposed_drugs.csv", dtype={"mechanism_call": str}),
        "targets": json.loads((OUT / "m5_targets.json").read_text()),
        "scored": pd.read_parquet(OUT / "all_pairs_scored.parquet"),
        "sep": json.loads((OUT / "score_separation.json").read_text()),
        "cases": pd.read_csv(OUT / "blueprint_case_scores.csv"),
        "quotes": pd.read_csv(OUT / "literature_quote_verification.csv"),
    }


@pytest.fixture(scope="module")
def synthetic_graph():
    """SYNTHETIC signed directed graph (12 nodes, seed 42) for operator tests."""
    rng = np.random.default_rng(SEED)
    n = 12
    A = np.zeros((n, n))
    mask = rng.random((n, n)) < 0.3
    np.fill_diagonal(mask, False)
    A[mask] = rng.choice([-1.0, 1.0], size=int(mask.sum()))
    return A


# ---------------------------------------------------------------------------------------------------------------
# (iii) sign filter on a SYNTHETIC truth table
# ---------------------------------------------------------------------------------------------------------------
def test_sign_filter_truth_table_synthetic():
    nan = float("nan")
    for tau, m, call in itertools.product((1, -1, 0), (1.0, -1.0, nan), ("-1", "+1", "mixed", "unknown")):
        status, reason = ca.sign_filter(tau, m, call)
        assert reason
        directed, defined = tau != 0, m in (1.0, -1.0)
        if directed and defined and tau == m:
            assert status == ca.REJECTED                       # inhibitor on LoF, activator on GoF
        elif not directed or not defined:
            assert status == ca.REVIEW                         # never auto-passed
        elif call in ("-1", "+1"):
            assert status == ca.SAFE
        else:
            assert status == ca.REVIEW                         # mixed / unknown gene: never SAFE
    # explicit cases named in the blueprint
    assert ca.sign_filter(-1, -1.0, "-1")[0] == ca.REJECTED    # antagonist on loss of function
    assert ca.sign_filter(+1, +1.0, "+1")[0] == ca.REJECTED    # activator on gain of function
    assert ca.sign_filter(-1, +1.0, "+1")[0] == ca.SAFE
    assert ca.sign_filter(+1, -1.0, "-1")[0] == ca.SAFE
    assert ca.sign_filter(-1, +1.0, "mixed")[0] == ca.REVIEW
    assert ca.sign_filter(-1, -1.0, "mixed")[0] == ca.REJECTED
    assert ca.sign_filter(0, -1.0, "-1")[0] == ca.REVIEW       # undirected action is never SAFE
    assert ca.sign_filter(1, None, "unknown")[0] == ca.REVIEW


def test_allele_classes_and_combination_synthetic():
    assert ca.allele_classes("-1", True, False) == [("LoF", -1.0)]
    assert ca.allele_classes("+1", False, True) == [("GoF", 1.0)]
    assert ca.allele_classes("mixed", True, True) == [("LoF", -1.0), ("GoF", 1.0)]
    (lab, m), = ca.allele_classes("mixed", False, False)
    assert lab == "mixed_unresolved" and np.isnan(m)
    (lab, m), = ca.allele_classes("unknown", False, False)
    assert lab == "unknown" and np.isnan(m)
    for lof, gof, dn in itertools.product((False, True), repeat=3):
        call = mech.combine_call(lof, gof, dn)
        if dn or (lof and gof):
            assert call == "mixed"
        elif gof:
            assert call == "+1"
        elif lof:
            assert call == "-1"
        else:
            assert call == "unknown"


def test_action_direction_map():
    assert not set(ca.ACTION_POSITIVE) & set(ca.ACTION_NEGATIVE)
    assert all(ca.action_direction(a) == 1 for a in ca.ACTION_POSITIVE)
    assert all(ca.action_direction(a) == -1 for a in ca.ACTION_NEGATIVE)
    for a in ("MODULATOR", "BINDING AGENT", "STABILISER", "OTHER", "", None, float("nan"), "SUBSTRATE"):
        assert ca.action_direction(a) == 0
    assert ca.action_direction(" antagonist ") == -1


def test_window_filter():
    assert ca.window_filter("prenatal_only", 33, "postnatal") == (False, "Prenatal <W33")
    assert ca.window_filter("prenatal_only", 33, "prenatal") == (True, "Prenatal <W33")
    for cls in ("sustained", "unknown", "developmental_perinatal"):
        assert all(ca.window_filter(cls, None, w)[0] for w in ca.DOSING_WINDOWS)
    with pytest.raises(ValueError):
        ca.window_filter("sustained", None, "perinatal")


# ---------------------------------------------------------------------------------------------------------------
# graph construction rules (SYNTHETIC inputs)
# ---------------------------------------------------------------------------------------------------------------
def test_omnipath_sign_rule_synthetic():
    T, F = True, False
    #                      directed stim inh  c_stim c_inh
    rows = [(T, T, F, T, F), (T, F, T, F, T), (T, T, T, T, F), (T, T, T, F, T), (T, T, T, T, T),
            (T, T, T, F, F), (T, F, F, F, F), (F, T, F, T, F)]
    got = ca.resolve_omnipath_sign(*map(list, zip(*rows)))
    assert got.tolist() == [1, -1, 1, -1, 2, 2, 0, 3]


def test_signor_sign_and_pair_collapse_synthetic():
    eff = pd.Series(["up-regulates", "up-regulates activity", "down-regulates quantity by destabilization",
                     "form complex", "unknown", None])
    assert ca.signor_sign(eff).tolist() == [1, 1, -1, 0, 0, 0]
    e = pd.DataFrame({"source_hgnc": ["HGNC:1"] * 3 + ["HGNC:2"] * 2, "target_hgnc": ["HGNC:9"] * 5,
                      "sign": [1, 1, -1, 1, -1], "dataset": "x", "resources": ["a", "b", "c", "a", "b"],
                      "references": ["1", "2", "3", "4", "5"]})
    out, n_tie = ca._collapse_pairs(e)
    assert n_tie == 1 and len(out) == 1
    assert out.iloc[0]["sign"] == 1 and out.iloc[0]["n_rows"] == 3 and out.iloc[0]["resources"] == "a;b;c"


def test_merge_edges_synthetic():
    mk = lambda rows: pd.DataFrame(rows, columns=["source_hgnc", "target_hgnc", "sign", "dataset", "resources",
                                                  "references", "n_rows"])
    om = mk([("HGNC:1", "HGNC:2", 1, "omnipath", "r", "p", 1), ("HGNC:2", "HGNC:3", -1, "omnipath", "r", "p", 1),
             ("HGNC:4", "HGNC:4", 1, "omnipath", "r", "p", 1)])
    sg = mk([("HGNC:1", "HGNC:2", 1, "signor", "SIGNOR", "p", 1), ("HGNC:2", "HGNC:3", 1, "signor", "SIGNOR", "p", 1),
             ("HGNC:5", "HGNC:6", -1, "signor", "SIGNOR", "p", 1)])
    e, c = ca.merge_edges(om, sg)
    assert c["dropped_cross_database_conflict"] == 1 and c["dropped_self_loops"] == 1
    assert c["pairs_union"] == 4 and c["pairs_in_both"] == 2 and c["edges"] == 2
    assert set(zip(e.source_hgnc, e.target_hgnc, e.sign)) == {("HGNC:1", "HGNC:2", 1), ("HGNC:5", "HGNC:6", -1)}
    assert e.set_index("source_hgnc").loc["HGNC:1", "databases"] == "OmniPath;SIGNOR"


def test_uniprot_to_hgnc_drops_ambiguous_synthetic():
    h = pd.DataFrame({"hgnc_id": ["HGNC:1", "HGNC:2", "HGNC:3"], "status": "Approved",
                      "uniprot_ids": ["P1|P2", "P2", None]})
    mp, n_amb = ca.uniprot_to_hgnc(h)
    assert mp == {"P1": "HGNC:1"} and n_amb == 1


# ---------------------------------------------------------------------------------------------------------------
# (vi) Katz operator and reversal score (SYNTHETIC graph)
# ---------------------------------------------------------------------------------------------------------------
def test_katz_operator_equals_explicit_sum_synthetic(synthetic_graph):
    A = synthetic_graph
    rho, _ = ca.spectral_radius_abs(sp.csr_matrix(A))
    beta = ca.BETA_FRACTION / rho
    K = ca.katz_matrix_explicit(A, beta)
    At = A.T
    assert np.allclose(K, beta * At + beta ** 2 * At @ At + beta ** 3 * At @ At @ At, atol=1e-14)
    rng = np.random.default_rng(SEED)
    V = rng.choice([-1.0, 0.0, 1.0], size=(A.shape[0], 5))
    assert np.allclose(ca.katz_apply(sp.csr_matrix(A), V, beta), K @ V, atol=1e-12)
    assert np.allclose(ca.katz_apply(sp.csr_matrix(A), V, beta, include_identity=True), (np.eye(len(A)) + K) @ V,
                       atol=1e-12)
    # downstream propagation: a perturbed source reaches its direct target with the edge sign times beta
    B = np.zeros((3, 3)); B[0, 1] = -1.0; B[1, 2] = 1.0                    # 0 -| 1 -> 2
    out = ca.katz_apply(sp.csr_matrix(B), np.array([[1.0], [0.0], [0.0]]), 0.5)[:, 0]
    assert np.allclose(out, [0.0, -0.5, -0.25])


def test_reversal_score_properties_synthetic(synthetic_graph):
    A = sp.csr_matrix(synthetic_graph)
    rho, _ = ca.spectral_radius_abs(A)
    beta = ca.BETA_FRACTION / rho
    rng = np.random.default_rng(SEED + 1)
    Vd = rng.choice([-1.0, 0.0, 1.0], size=(A.shape[0], 40))
    vdis = rng.choice([-1.0, 0.0, 1.0], size=(A.shape[0], 1))
    KVd, Kdis = ca.katz_apply(A, Vd, beta), ca.katz_apply(A, vdis, beta)[:, 0]
    s = ca.reversal_score(KVd, Kdis)
    ok = np.isfinite(s)
    assert ok.any() and np.all(s[ok] >= -1) and np.all(s[ok] <= 1)
    assert np.allclose(ca.reversal_score(-KVd, Kdis)[ok], -s[ok], atol=1e-12)        # negated drug vector
    assert np.allclose(ca.reversal_score(3.7 * KVd, 0.2 * Kdis)[ok], s[ok], atol=1e-12)   # scale invariance
    assert np.isclose(ca.reversal_score(-Kdis[:, None], Kdis)[0], 1.0)               # exact reversal
    assert np.isclose(ca.reversal_score(Kdis[:, None], Kdis)[0], -1.0)               # exact mimicry
    assert np.isnan(ca.reversal_score(np.zeros((A.shape[0], 1)), Kdis)[0])           # zero vector: undefined
    assert np.isnan(ca.reversal_score(KVd[:, :1], np.zeros(A.shape[0]))[0])


def test_functional_override_synthetic():
    """SYNTHETIC rows: only a +1 action on a muscle nicotinic subunit with ATC M03A / 'depolarizing' is flipped."""
    d = pd.DataFrame({"hgnc_id": ["HGNC:1", "HGNC:1", "HGNC:1", "HGNC:2", "HGNC:1", "HGNC:1"],
                      "tau": [1, 1, 1, 1, -1, 1],
                      "atc_codes": ["M03AB01", "", "N01AX", "M03AB01", "M03AC01", "M03AB01"],
                      "mechanism_comment": ["", "Depolarizing", "", "", "", ""],
                      "direction": "activating",
                      "source_type": ["database"] * 5 + ["literature_curated"]})
    out = drugs.apply_functional_overrides(d, {"HGNC:1"})
    assert out["functional_override"].tolist() == [True, True, False, False, False, False]
    assert out["tau"].tolist() == [-1, -1, 1, 1, -1, 1]
    assert (out.loc[out["functional_override"], "direction"] == drugs.OVERRIDE_LABEL).all()
    assert d["tau"].tolist() == [1, 1, 1, 1, -1, 1]                              # input not modified


def test_score_pairs_matches_direct_computation_synthetic(synthetic_graph):
    """SYNTHETIC end-to-end check of the vectorized scoring against a direct per-row computation."""
    A = sp.csr_matrix(synthetic_graph)
    nodes = [f"HGNC:{i + 1}" for i in range(A.shape[0])]
    beta = 0.3
    table = pd.DataFrame({"chembl_id": ["D1", "D1", "D2", "D3"], "hgnc_id": ["HGNC:1", "HGNC:2", "HGNC:1", "HGNC:3"],
                          "tau": [-1, 1, 1, -1]})
    mt = pd.DataFrame({"hgnc_id": ["HGNC:1", "HGNC:3", "HGNC:4"], "call": ["+1", "-1", "+1"],
                       "table1_category": ["X", "X", "X"]})
    pairs = pd.DataFrame({"chembl_id": ["D1", "D2", "D3"], "hgnc_id": ["HGNC:1", "HGNC:1", "HGNC:3"],
                          "tau": [-1, 1, -1], "m": [1.0, 1.0, -1.0], "subtype": ["X|GoF", "X|GoF", "X|LoF"]})
    sc = drugs.score_pairs(pairs, table, mt, A, nodes, beta)
    K = ca.katz_matrix_explicit(synthetic_graph, beta)
    cos = lambda a, b: float(a @ b / (np.linalg.norm(a) * np.linalg.norm(b)))
    e = lambda i: np.eye(len(nodes))[i]
    vd1 = -e(0) + e(1)
    v_gof = e(0) + e(3)                                              # definite GoF genes of category X
    assert np.isclose(sc.loc[0, "reversal_score"], -cos(K @ vd1, K @ v_gof))
    assert np.isclose(sc.loc[0, "reversal_score_gene"], -cos(K @ vd1, K @ e(0)))
    assert np.isclose(sc.loc[0, "reversal_score_leave_target_out"], -cos(K @ e(1), K @ v_gof))
    # D1 without any disease-gene target (HGNC:1, 3, 4 are in the mechanism table): only HGNC:2 remains
    assert np.isclose(sc.loc[0, "reversal_score_off_disease_targets"], -cos(K @ e(1), K @ v_gof))
    assert np.isnan(sc.loc[1, "reversal_score_off_disease_targets"])
    assert np.isclose(sc.loc[1, "reversal_score_gene"], -1.0)        # one-target activator on a GoF gene
    assert np.isnan(sc.loc[1, "reversal_score_leave_target_out"])    # nothing left after removing the target
    K0 = np.eye(len(nodes)) + K
    assert np.isclose(sc.loc[2, "reversal_score_k0"], -cos(K0 @ (-e(2)), K0 @ (-e(2))))
    assert drugs.auroc(np.array([1.0, 2.0]), np.array([0.0, 0.5])) == 1.0
    assert drugs.auroc(np.array([1.0]), np.array([1.0])) == 0.5
    assert np.isnan(drugs.auroc(np.array([]), np.array([1.0])))


def test_spectral_radius_convergence(synthetic_graph, res):
    dense = np.max(np.abs(np.linalg.eigvals(np.abs(synthetic_graph))))
    rho, _ = ca.spectral_radius_abs(sp.csr_matrix(synthetic_graph))
    assert np.isclose(rho, dense, rtol=1e-7)
    # real graph: the stored beta obeys the pre-registered rule and the power iteration has converged
    s = res["summary"]
    db = res["edges"][res["edges"].source_type == "database"]
    nodes = sorted(set(db.source_hgnc) | set(db.target_hgnc))
    A = ca.signed_adjacency(db, nodes)
    loose, _ = ca.spectral_radius_abs(A, tol=1e-7)
    tight, n_it = ca.spectral_radius_abs(A, tol=1e-12)
    assert abs(loose - tight) / tight < 1e-5
    assert np.isclose(tight, s["spectral_radius_abs"], rtol=1e-8)
    from scipy.sparse.linalg import eigs
    lam = eigs(abs(A).astype(float), k=1, which="LR", v0=np.ones(A.shape[0]), tol=1e-10)[0][0]
    assert abs(lam.real - tight) / tight < 1e-6                    # independent solver (ARPACK)
    assert np.isclose(s["beta"] * s["spectral_radius_abs"], ca.BETA_FRACTION)
    assert 0 < s["beta"] * s["spectral_radius_abs"] < 1            # the infinite Katz series would converge
    assert s["katz_order"] == 3


# ---------------------------------------------------------------------------------------------------------------
# ClinVar rule and Evo-Devo summary (SYNTHETIC)
# ---------------------------------------------------------------------------------------------------------------
def test_clinvar_rule_synthetic():
    assert mech.clinvar_lof_rule([10, 10, 9, 0, 200], [5, 4, 9, 0, 100]).tolist() == [True, False, False, False, True]
    info = lambda gene, sig, rev, mc: (f"1\t100\t1\tA\tT\t.\t.\tGENEINFO={gene};CLNSIG={sig};CLNREVSTAT={rev};"
                                       f"MC=SO:0000000|{mc}\n")
    one = "criteria_provided,_single_submitter"
    lines = ["##fileformat=VCFv4.1\n",
             info("AAA:11", "Pathogenic", one, "nonsense"),
             info("AAA:11", "Likely_pathogenic", one, "missense_variant"),
             info("AAA:11", "Pathogenic/Likely_pathogenic", "reviewed_by_expert_panel", "splice_donor_variant"),
             info("AAA:11", "Pathogenic", "no_assertion_criteria_provided", "frameshift_variant"),      # 0 stars
             info("AAA:11", "Uncertain_significance", one, "nonsense"),                                 # not P/LP
             info("AAA:11|BBB:22", "Pathogenic", one, "frameshift_variant"),                            # two genes
             info("CCC:33", "Pathogenic", one, "nonsense")]                                             # other gene
    cv = mech.clinvar_vcf_counts(lines, {"11", "22"}).set_index("entrez_id")
    assert cv.loc["11", ["clinvar_n_plp", "clinvar_n_truncating"]].tolist() == [3, 2]
    assert cv.loc["22", ["clinvar_n_plp", "clinvar_n_truncating"]].tolist() == [0, 0]
    assert not cv["clinvar_lof_supported"].any()


def test_evodevo_summary_synthetic():
    groups = pd.DataFrame({"group": ["g1", "g2", "g3"], "stage": ["10 week post conception", "neonate", "adult"],
                           "organ": ["heart", "heart", "liver"], "prenatal": [True, False, False]})
    tpm = pd.DataFrame({"Gene ID": ["E1", "E2"], "Gene Name": ["a", "b"], "g1": ["5", "0,1,2,3,4"],
                        "g2": ["0.2", "0.5,0.6,0.7,0.8,0.9"], "g3": [None, "3"]})
    t = mech.evodevo_table(tpm, groups).set_index("ensembl_gene_id")
    assert t.loc["E1", ["prenatal_max_tpm", "postnatal_max_tpm", "postnatal_organs"]].tolist() == [5.0, 0.2, ""]
    assert t.loc["E2", ["prenatal_max_tpm", "postnatal_max_tpm", "postnatal_organs"]].tolist() == [2.0, 3.0, "liver"]


# ---------------------------------------------------------------------------------------------------------------
# real outputs: schemas, identifiers, sources
# ---------------------------------------------------------------------------------------------------------------
def test_graph_schema_and_summary(res):
    e, s = res["edges"], res["summary"]
    assert set(e["sign"].unique()) <= {1, -1}
    assert not e.duplicated(["source_hgnc", "target_hgnc", "source_type"]).any()
    assert (e["source_hgnc"] != e["target_hgnc"]).all()
    assert e["source_hgnc"].str.match(r"^HGNC:\d+$").all() and e["target_hgnc"].str.match(r"^HGNC:\d+$").all()
    db, lit = e[e.source_type == "database"], e[e.source_type == "literature_curated"]
    assert set(e.source_type) == {"database", "literature_curated"}
    assert len(db) == s["edges_database"] == s["merge"]["edges"]
    assert (db["databases"] != "").all() and (db["in_omnipath"] | db["in_signor"]).all()
    assert len(lit) == len(mech.LIT_EDGES) == s["literature_curated_edges"]
    assert s["merge"]["positive"] + s["merge"]["negative"] == s["merge"]["edges"]
    m = s["merge"]
    assert m["pairs_union"] - m["dropped_cross_database_conflict"] - m["dropped_self_loops"] == m["edges"]
    for k in ("omnipath_retrieved_utc", "signor_retrieved_utc", "omnipath_server", "clinvar_vcf_file_date"):
        assert s[k]
    for src in ("omnipath", "signor"):
        assert all(v >= 0 for v in s[src].values())
    hg = pd.read_parquet(PROCESSED / "harmonized_gene_sets.parquet")
    assert s["coverage_amc_genes"]["n"] == int(hg["in_A"].sum())


def test_literature_quotes_verified(res):
    q = res["quotes"]
    assert len(q) == len(mech.LIT_MECHANISM) + len(mech.LIT_WINDOWS) + len(mech.LIT_EDGES) + len(mech.LIT_DRUGS)
    assert q["found_verbatim"].all() and q["pmid"].notna().all()
    fresh = mech.verify_quotes()                                   # re-checked against the cached sources
    assert fresh["found_verbatim"].all()


def test_mechanism_annotations_schema_and_sources(res):
    m = res["mech"]
    hg = pd.read_parquet(PROCESSED / "harmonized_gene_sets.parquet")
    amc = hg[hg["in_A"]]
    assert m["hgnc_id"].is_unique and m["gene"].is_unique                       # bijection gene <-> HGNC ID
    assert set(m["hgnc_id"]) == set(amc["hgnc_id"])
    assert dict(zip(m.hgnc_id, m.gene)) == dict(zip(amc.hgnc_id, amc.approved_symbol))
    assert set(m["call"]) <= {"-1", "+1", "mixed", "unknown"}
    known = m[m["call"] != "unknown"]
    # (vii) every call other than 'unknown' has a non-empty source and evidence type
    assert known["source"].fillna("").str.len().gt(0).all()
    assert known["evidence_type"].fillna("").str.len().gt(0).all()
    unknown = m[m["call"] == "unknown"]
    assert not (unknown["has_lof_evidence"] | unknown["has_gof_evidence"] | unknown["has_dn_evidence"]).any()
    recomputed = [mech.combine_call(a, b, c) for a, b, c in
                  zip(m.has_lof_evidence, m.has_gof_evidence, m.has_dn_evidence)]
    assert recomputed == m["call"].tolist()
    # ClinVar-based calls carry the counts behind them and obey the pre-registered rule
    assert m["clinvar_n_plp"].notna().all() and (m["clinvar_n_truncating"] <= m["clinvar_n_plp"]).all()
    assert (mech.clinvar_lof_rule(m.clinvar_n_plp, m.clinvar_n_truncating) == m.clinvar_lof_supported).all()
    assert m.loc[m.clinvar_lof_supported, "has_lof_evidence"].all()
    assert m.loc[m.clinvar_lof_supported, "source"].str.contains("ClinVar VCF").all()
    lit = m[m["evidence_type"].fillna("").str.contains("literature_curated")]
    assert set(lit["hgnc_id"]) == {r[1] for r in mech.LIT_MECHANISM} & set(m["hgnc_id"])
    assert lit["source"].str.contains("PMID").all()


def test_expression_windows_schema(res):
    w = res["win"]
    assert w["hgnc_id"].is_unique and set(w["hgnc_id"]) == set(res["mech"]["hgnc_id"])
    assert set(w["window_class"]) <= {"prenatal_only", "sustained", "unknown", "developmental_perinatal"}
    po = w[w["window_class"] == "prenatal_only"]
    assert po["prenatal_until_week"].notna().all() and po["source_type"].eq("literature_curated").all()
    assert w.loc[w["window_class"] != "prenatal_only", "prenatal_until_week"].isna().all()
    assert w["source"].fillna("").str.len().gt(0).all()
    sus = w[(w["window_class"] == "sustained")]
    assert (sus["evodevo_postnatal_max_tpm"] >= ca.TPM_EXPRESSED).all()        # 'sustained' only from Evo-Devo
    # (ii) CHRNG is a prenatal-only target, before week 33
    chrng = w.set_index("hgnc_id").loc[CHRNG]
    assert chrng["gene"] == "CHRNG" and chrng["window_class"] == "prenatal_only"
    assert int(chrng["prenatal_until_week"]) == 33 and "33rd week" in chrng["source"]


def test_drug_table_schema(res):
    d = res["drugs"]
    assert not d.duplicated(["chembl_id", "hgnc_id"]).any()
    assert set(d["tau"].unique()) <= {-1, 0, 1}
    assert set(d["source_type"]) == {"database", "literature_curated"}
    db = d[d["source_type"] == "database"]
    assert db["chembl_id"].str.match(r"^CHEMBL\d+$").all() and db["hgnc_id"].str.match(r"^HGNC:\d+$").all()
    assert db["action_type"].fillna("").str.len().gt(0).all() and db["source"].str.contains("ChEMBL_").all()
    # tau is exactly the pre-registered map of the action types as given
    def expect(actions):
        t = {ca.action_direction(a) for a in actions.split(";")}
        return 1 if 1 in t and -1 not in t else -1 if -1 in t and 1 not in t else 0
    plain = db[~db["functional_override"]]
    assert (plain["action_type"].map(expect) == plain["tau"]).all()
    # functional override: only depolarizing blockers on muscle nicotinic receptor subunits, +1 -> -1
    ov = db[db["functional_override"]]
    assert (ov["action_type"].map(expect) == 1).all() and (ov["tau"] == -1).all()
    assert ov["gene"].isin(drugs.NMJ_RECEPTOR_SYMBOLS).all()
    assert (ov["atc_codes"].str.contains("M03A") | ov["mechanism_comment"].str.contains("depolari", case=False)).all()
    assert not d.loc[d["source_type"] == "literature_curated", "functional_override"].any()
    assert (d.loc[d["direction"].isin(["undirected", "conflicting"]), "tau"] == 0).all()
    lit = d[d["source_type"] == "literature_curated"]
    assert len(lit) == len(mech.LIT_DRUGS) == res["summary"]["drug_table"]["literature_curated_pairs"]
    assert res["summary"]["drug_table"]["drug_gene_pairs"] == len(db)           # database counts exclude curated
    assert lit["source"].str.contains("PMID").all()
    amc = set(res["mech"]["hgnc_id"])
    assert (d["target_in_amc"] == d["hgnc_id"].isin(amc)).all()


# ---------------------------------------------------------------------------------------------------------------
# (i) negative control: curarizing agents
# ---------------------------------------------------------------------------------------------------------------
def test_negative_control_curarizing_agents_rejected(res):
    d, rej, safe, m = res["drugs"], res["rejected"], res["safe"], res["mech"].set_index("hgnc_id")
    cur = d[d["is_curarizing"]]
    assert len(cur) > 0, "no neuromuscular-blocking nicotinic antagonist retrieved: the control would be vacuous"
    names = set(cur["drug"].dropna().str.upper())
    assert names & set(NAMED_NMB), "none of the named neuromuscular blockers was retrieved"
    for gene in (CHRNG, CHRNA1):
        assert m.loc[gene, "has_lof_evidence"], f"{gene}: no loss-of-function evidence, control not applicable"
        ids = set(cur.loc[cur["hgnc_id"] == gene, "chembl_id"])
        assert ids, f"no curarizing agent retrieved for {gene}"
        assert (cur.loc[cur["hgnc_id"] == gene, "tau"] == -1).all()
        r = rej[(rej["hgnc_id"] == gene) & (rej["allele_class"] == "LoF") & (rej["rejected_by"] == "sign_consistency")]
        assert ids <= set(r["chembl_id"]), f"curarizing agent not rejected for {gene} loss of function"
        assert not (safe["chembl_id"].isin(ids) & (safe["hgnc_id"] == gene)).any()
    # every antagonist / blocker of these subunits, curare-like or not, is rejected for the LoF class
    anta = d[d["hgnc_id"].isin([CHRNG, CHRNA1]) & (d["tau"] == -1)]
    r = rej[(rej["allele_class"] == "LoF") & (rej["rejected_by"] == "sign_consistency")]
    assert set(zip(anta.chembl_id, anta.hgnc_id)) <= set(zip(r.chembl_id, r.hgnc_id))
    # depolarizing blockers (annotated as agonists by ChEMBL) must not pass as SAFE either
    dep = d[d["functional_override"] & d["hgnc_id"].isin([CHRNG, CHRNA1])]
    assert set(zip(dep.chembl_id, dep.hgnc_id)) <= set(zip(r.chembl_id, r.hgnc_id))
    assert not (safe["hgnc_id"].isin([CHRNG, CHRNA1]) & (safe["filter_status"] == "SAFE")
                & safe["chembl_id"].isin(set(dep.chembl_id) | set(cur.chembl_id))).any()
    t = res["targets"]["curarizing_agents_rejected_CHRNG_CHRNA1_LoF"]
    assert t["met"] is True and t["observed"]["n_curarizing_drugs"] == cur["chembl_id"].nunique()


# ---------------------------------------------------------------------------------------------------------------
# (ii) time window
# ---------------------------------------------------------------------------------------------------------------
def test_chrng_postnatal_dosing_rejected(res):
    d, rej, safe, scored = res["drugs"], res["rejected"], res["safe"], res["scored"]
    pairs = scored[scored["hgnc_id"] == CHRNG]
    assert len(pairs) > 0
    assert (~pairs["postnatal_dosing_allowed"]).all() and pairs["prenatal_dosing_allowed"].all()
    assert (pairs["intervention_window"] == "Prenatal <W33").all()
    tw = rej[(rej["hgnc_id"] == CHRNG) & (rej["rejected_by"] == "time_window")]
    assert (tw["dosing_window"] == "postnatal").all() and tw["reason"].str.contains("week 33").all()
    assert set(zip(tw.chembl_id, tw.allele_class)) == set(zip(pairs.chembl_id, pairs.allele_class))
    s = safe[safe["hgnc_id"] == CHRNG]
    assert s["postnatal_dosing"].str.startswith("REJECTED").all()
    assert (s["intervention_window"] == "Prenatal <W33").all()
    # every prenatal-only target behaves the same way; no other target loses its postnatal window
    po = set(res["win"].loc[res["win"]["window_class"] == "prenatal_only", "hgnc_id"])
    assert (scored["hgnc_id"].isin(po) == ~scored["postnatal_dosing_allowed"]).all()
    assert set(rej.loc[rej["rejected_by"] == "time_window", "hgnc_id"]) <= po


# ---------------------------------------------------------------------------------------------------------------
# (iv) no SAFE row with sign(tau) = sign(m); filters partition the pairs
# ---------------------------------------------------------------------------------------------------------------
def test_no_safe_row_has_same_sign(res):
    safe, scored, rej = res["safe"], res["scored"], res["rejected"]
    m_of = {"LoF": -1, "GoF": 1}
    s = safe[safe["filter_status"] == "SAFE"]
    assert set(safe["filter_status"]) <= {"SAFE", "needs manual review"}
    assert s["allele_class"].isin(m_of).all() and s["tau"].isin([-1, 1]).all()
    assert (s["tau"] * s["allele_class"].map(m_of) == -1).all()
    assert s["mechanism_call"].isin(["-1", "+1"]).all()                         # mixed / unknown never SAFE
    assert s["mechanism_source"].fillna("").str.len().gt(0).all()
    # in the full pair table: same sign <=> REJECTED, and the status equals the filter function row by row
    same = scored["m"].isin([-1.0, 1.0]) & (scored["tau"] == scored["m"])
    assert (same == (scored["filter_status"] == ca.REJECTED)).all()
    again = [ca.sign_filter(int(t), None if pd.isna(m) else float(m), c)[0]
             for t, m, c in zip(scored.tau, scored.m, scored.mechanism_call)]
    assert again == scored["filter_status"].tolist()
    assert not ((scored["tau"] == 0) & (scored["filter_status"] == ca.SAFE)).any()
    # partition: every pair row is either listed as a candidate or sign-rejected, never both
    key = ["chembl_id", "hgnc_id", "allele_class"]
    assert not scored.duplicated(key).any() and not safe.duplicated(key).any()
    sr = rej[rej["rejected_by"] == "sign_consistency"]
    k_safe, k_rej = set(map(tuple, safe[key].values)), set(map(tuple, sr[key].values))
    assert not (k_safe & k_rej) and (k_safe | k_rej) == set(map(tuple, scored[key].values))
    assert rej["reason"].fillna("").str.len().gt(0).all()
    assert (res["safe"]["disclaimer"] == ca.DISCLAIMER).all()
    assert ca.DISCLAIMER in (OUT / "README.md").read_text()


# ---------------------------------------------------------------------------------------------------------------
# (v) curated myosin-inhibitor row
# ---------------------------------------------------------------------------------------------------------------
def test_curated_myosin_inhibitor_row(res):
    d, safe, rej = res["drugs"], res["safe"], res["rejected"]
    row = d[(d["hgnc_id"] == MYH3) & (d["source_type"] == "literature_curated")]
    assert len(row) == 1 and row.iloc[0]["tau"] == -1 and row.iloc[0]["gene"] == "MYH3"
    assert "33016623" in row.iloc[0]["source"]                                  # Whittle et al. 2020
    assert ca.sign_filter(-1, +1.0, "+1")[0] == ca.SAFE                         # inhibitor vs gain of function
    cid = row.iloc[0]["chembl_id"]
    s = safe[(safe["chembl_id"] == cid) & (safe["hgnc_id"] == MYH3) & (safe["allele_class"] == "GoF")]
    assert len(s) == 1 and s.iloc[0]["source_type"] == "literature_curated"
    assert s.iloc[0]["filter_status"] in ("SAFE", "needs manual review")
    r = rej[(rej["chembl_id"] == cid) & (rej["hgnc_id"] == MYH3) & (rej["allele_class"] == "GoF")
            & (rej["rejected_by"] == "sign_consistency")]
    assert len(r) == 0                                                          # passes the sign filter for GoF
    assert (safe.loc[safe["source_type"] == "literature_curated", "drug_source"].str.contains("PMID")).all()


# ---------------------------------------------------------------------------------------------------------------
# scores, targets, determinism
# ---------------------------------------------------------------------------------------------------------------
def test_scores_in_range_and_schema(res):
    sc, safe, cases = res["scored"], res["safe"], res["cases"]
    cols = [c for c in sc.columns if c.startswith("reversal_score")]
    assert len(cols) == 8
    for c in cols:
        v = sc[c].dropna()
        assert ((v >= -1) & (v <= 1)).all()
    v = cases["reversal_score"].dropna()
    assert ((v >= -1) & (v <= 1)).all()
    assert (cases["score_defined"] == cases["reversal_score"].notna()).all()
    # a one-target directed drug scores exactly -tau*m against the gene subtype (by construction)
    one = sc[(sc["n_directed_targets_of_drug"] == 1) & sc["tau"].isin([-1, 1]) & sc["m"].isin([-1.0, 1.0])
             & sc["reversal_score_gene_k0"].notna()]
    assert np.allclose(one["reversal_score_gene_k0"], -one["tau"] * one["m"], atol=1e-9)
    ranked = safe[safe["rank"].notna()]
    assert ranked["reversal_score"].notna().all() and (ranked["rank"] >= 1).all()
    for _, g in ranked.groupby("subtype"):
        g = g.sort_values("rank")
        assert g["reversal_score"].is_monotonic_decreasing
    assert safe["pregnancy_teratogenicity"].map(
        lambda s: s == "not assessed" or s.startswith("teratogenicity warning (ChEMBL_")).all()
    need = {"drug", "chembl_id", "target_gene", "action", "mechanism_call", "mechanism_source", "filter_status",
            "intervention_window", "clinical_phase", "reversal_score", "rank", "pregnancy_teratogenicity",
            "source_type"}
    assert need <= set(safe.columns)
    assert safe["chembl_id"].notna().all() and safe["target_gene"].notna().all()
    sep = res["sep"]
    assert sep["n_safe"] == int((sc["filter_status"] == ca.SAFE).sum())
    assert sep["n_sign_rejected"] == int((sc["filter_status"] == ca.REJECTED).sum())
    for c in cols:
        for k in ("auroc_safe_vs_rejected", "gene_level_auroc"):
            a = sep[c][k]
            assert a is None or 0.0 <= a <= 1.0
        assert sep[c]["gene_level_n_safe"] <= sep["n_safe_genes"]


def test_targets_file_schema(res):
    t = res["targets"]
    assert set(t) == set(ca.PREREGISTRATION["targets"])
    for v in t.values():
        assert set(v) == {"observed", "met"} and isinstance(v["met"], bool)
    pre = json.loads((OUT / "m5_preregistration.json").read_text())
    assert pre["beta_fraction"] == ca.BETA_FRACTION and pre["katz_order"] == ca.KATZ_ORDER
    assert pre["clinvar_min_plp"] == ca.CLINVAR_MIN_PLP and pre["clinvar_truncating_share"] == ca.CLINVAR_TRUNC_SHARE


def test_runner_is_deterministic(res, tmp_path, monkeypatch):
    """Re-running the whole track from the cache reproduces every result file byte for byte."""
    monkeypatch.setattr(m5, "OUT", tmp_path)
    m5.run()
    sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
    names = sorted(p.name for p in OUT.iterdir() if p.is_file())
    assert names == sorted(p.name for p in tmp_path.iterdir() if p.is_file())
    for n in names:
        if n.endswith(".parquet"):
            pd.testing.assert_frame_equal(pd.read_parquet(OUT / n), pd.read_parquet(tmp_path / n))
        else:
            assert sha(OUT / n) == sha(tmp_path / n), n
