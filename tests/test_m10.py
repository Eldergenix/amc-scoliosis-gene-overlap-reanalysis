"""M10 gate: structural variants (chromatin domains at the breakpoints, non-coding genes, leave-locus-out
scoring, ECM-BMP co-deletion test). Tests assert invariants, schemas, numerical correctness against brute
force or analytic values, and reproducibility. No test asserts an empirical outcome.
Fixtures and inputs marked SYNTHETIC are invented for testing and are never written to results/."""
import gzip
import hashlib
import itertools
import json
import math
import re
import xml.etree.ElementTree as ET
from pathlib import Path

import networkx as nx
import numpy as np
import pandas as pd
import pytest
from scipy import stats as st

from amc_sc import EXTERNAL, PROCESSED, RAW, RESULTS
from amc_sc import m10
from amc_sc import sv_cases as C
from amc_sc import sv_domains as SD
from amc_sc import sv_sources as SV

OUT = RESULTS / "m10"
REPO = Path(__file__).resolve().parents[1]
FILES = ["breakpoint_domains.csv", "retained_domain_segments.csv", "domain_genes_by_cell_type.csv", "breakpoint_domain_genes.csv",
         "chrX_interval_gene_content.csv", "chr5_interval_gene_annotation.csv", "chr5_noncoding_summary.csv",
         "clingen_dosage_locus_genes.csv", "chrX_leave_locus_out_scores.csv", "chr5_flank_leave_locus_out_scores.csv",
         "chr5_fbn2_deletion_records.csv", "chr5_fbn2_deletion_units.csv", "primary_2x2_counts.csv", "literature_screening.csv",
         "m10_secondary.json", "m10_summary.json", "m10_primary_test.json"]


@pytest.fixture(scope="module")
def res():
    """Real M10 outputs written by amc_sc.m10.run() (python scripts/run_milestone.py m10)."""
    missing = [f for f in FILES if not (OUT / f).exists()]
    assert not missing, f"run the M10 runner first; missing: {missing}"
    r = {f: (pd.read_csv(OUT / f, keep_default_na=True) if f.endswith(".csv") else json.loads((OUT / f).read_text())) for f in FILES}
    return r


@pytest.fixture()
def synthetic_domains():
    """SYNTHETIC domain list: nested domains, a gap, and a second chromosome."""
    return pd.DataFrame({"chrom": ["1", "1", "1", "1", "2"], "start": [100, 150, 400, 1000, 100], "end": [300, 250, 600, 5_000_000, 300]})


# ============================================================================ domain logic (SYNTHETIC inputs)
def test_containing_matches_brute_force_synthetic():
    rng = np.random.default_rng(42)
    s = rng.integers(0, 10_000, 300)
    d = pd.DataFrame({"chrom": rng.choice(["1", "2"], 300), "start": s, "end": s + rng.integers(1, 2_000, 300)})
    for pos in rng.integers(0, 12_000, 200):
        got = SD.containing(d, "1", int(pos))
        brute = [(a, b) for c, a, b in zip(d["chrom"], d["start"], d["end"]) if c == "1" and a < pos < b]
        assert sorted(zip(got["start"], got["end"])) == sorted(brute)
        assert got["size"].is_monotonic_increasing


def test_boundary_position_is_not_inside_synthetic(synthetic_domains):
    assert len(SD.containing(synthetic_domains, "1", 100)) == 0 and len(SD.containing(synthetic_domains, "1", 300)) == 0
    assert len(SD.containing(synthetic_domains, "1", 101)) == 1 and len(SD.containing(synthetic_domains, "1", 200)) == 2


def test_gap_flanks_synthetic(synthetic_domains):
    assert SD.gap_flanks(synthetic_domains, "1", 350) == (300, 400)
    assert SD.gap_flanks(synthetic_domains, "1", 50) == (None, 100)
    assert SD.gap_flanks(synthetic_domains, "2", 900) == (300, None)


def test_retained_segments_synthetic(synthetic_domains):
    sg = SD.retained_segments({"A": synthetic_domains}, "1", 200, 500, gap_cap=10)
    left = sg[sg["side"] == "left"].set_index("kind")
    assert (left.loc["largest", "ret_start"], left.loc["largest", "ret_end"]) == (100, 199)       # outer domain 100-300
    assert (left.loc["smallest", "ret_start"], left.loc["smallest", "ret_end"]) == (150, 199)     # nested domain 150-250
    right = sg[sg["side"] == "right"].set_index("kind")
    assert (right.loc["largest", "ret_start"], right.loc["largest", "ret_end"]) == (501, 600)
    # breakpoints in a gap: segment runs to the nearest boundary on the undeleted side, capped
    gp = SD.retained_segments({"A": synthetic_domains}, "1", 350, 700, gap_cap=10)
    assert set(gp["context"]) == {"gap"}
    l, r = gp[gp["side"] == "left"].iloc[0], gp[gp["side"] == "right"].iloc[0]
    assert (l["ret_start"], l["ret_end"]) == (340, 349) and (r["ret_start"], r["ret_end"]) == (701, 710)
    wide = SD.retained_segments({"A": synthetic_domains}, "1", 350, 700, gap_cap=10_000)
    assert wide[wide["side"] == "left"].iloc[0]["ret_start"] == 300 and wide[wide["side"] == "right"].iloc[0]["ret_end"] == 1000


def test_retained_segments_never_touch_the_deletion_synthetic():
    rng = np.random.default_rng(42)
    for _ in range(100):
        s = rng.integers(0, 5_000, 40)
        d = pd.DataFrame({"chrom": "1", "start": s, "end": s + rng.integers(1, 1_500, 40)})
        a, b = sorted(int(v) for v in rng.integers(1, 7_000, 2))
        if a == b:
            continue
        sg = SD.retained_segments({"c1": d, "c2": d.iloc[:20]}, "1", a, b, gap_cap=500)
        for r in sg.itertuples():
            assert r.ret_start <= r.ret_end
            assert (r.ret_end < a) if r.side == "left" else (r.ret_start > b)
            if r.context == "domain":
                assert r.bound_left < (a if r.side == "left" else b) < r.bound_right
            else:
                assert r.ret_end - r.ret_start + 1 <= 500


def test_breakpoint_table_same_domain_flag_synthetic(synthetic_domains):
    t = SD.breakpoint_table({"A": synthetic_domains}, "1", 2_000, 3_000)
    assert t["both_breakpoints_in_same_largest_domain"].all() and (t["context"] == "domain").all()
    t = SD.breakpoint_table({"A": synthetic_domains}, "1", 200, 500)
    assert not t["both_breakpoints_in_same_largest_domain"].any()
    assert t.loc[t["side"] == "left", "n_domains_containing"].iloc[0] == 2
    t = SD.breakpoint_table({"A": synthetic_domains}, "1", 350, 700)
    assert (t["context"] == "gap").all() and not t["both_breakpoints_in_same_largest_domain"].any()


def test_flag_deleted_synthetic():
    g = pd.DataFrame({"start": [1, 90, 100, 150, 201, 50], "end": [99, 100, 120, 300, 250, 400]})
    assert SD.flag_deleted(g, 100, 200).tolist() == [False, True, True, True, False, True]


# ============================================================================ phenotype reading (SYNTHETIC inputs)
SYN_OBO = """format-version: 1.2

[Term]
id: HP:0000001
name: All

[Term]
id: HP:0002650
name: Scoliosis
is_a: HP:0000001 ! All

[Term]
id: HP:0002751
name: Kyphoscoliosis
is_a: HP:0002650 ! Scoliosis
is_a: HP:0000002 ! other parent

[Term]
id: HP:0100884
name: Compensatory scoliosis
is_a: HP:0002751 ! Kyphoscoliosis

[Term]
id: HP:0000002
name: Unrelated
is_a: HP:0000001 ! All

[Typedef]
id: part_of
is_a: HP:0002650
"""


def test_hpo_descendants_synthetic(tmp_path):
    p = tmp_path / "SYNTHETIC.obo"
    p.write_text(SYN_OBO)
    assert C.hpo_descendants("HP:0002650", p) == {"HP:0002650", "HP:0002751", "HP:0100884"}
    assert C.hpo_descendants("HP:0000002", p) == {"HP:0000002", "HP:0002751", "HP:0100884"}


def _syn_record(observed=(), conditions=(("Disease", "not provided", None),)):
    """SYNTHETIC ClinVar-like record."""
    def trait(ttype, name, hpo):
        x = f'<XRef DB="HP" ID="{hpo}"/>' if hpo else ""
        return f'<Trait Type="{ttype}"><Name><ElementValue Type="Preferred">{name}</ElementValue></Name>{x}</Trait>'
    cond = "".join(trait(*c) for c in conditions)
    obs = "".join(trait(*o) for o in observed)
    return ET.fromstring(
        "<VariationArchive><ClassifiedRecord><Classifications><GermlineClassification><ConditionList>"
        f"<TraitSet Type='Disease'>{cond}</TraitSet></ConditionList></GermlineClassification></Classifications>"
        "<ClinicalAssertionList><ClinicalAssertion><ClinVarAccession SubmitterName='SYNTHETIC lab'/>"
        "<Citation><ID Source='PubMed'>111</ID></Citation><Citation><ID Source='PubMed'>22</ID></Citation>"
        f"<ObservedInList><ObservedIn><TraitSet Type='Finding'>{obs}</TraitSet></ObservedIn></ObservedInList>"
        f"<TraitSet Type='Disease'>{cond}</TraitSet></ClinicalAssertion></ClinicalAssertionList></ClassifiedRecord></VariationArchive>")


@pytest.mark.parametrize("observed,conditions,expected", [
    ((), (("Disease", "not provided", None),), "no_phenotype_data"),
    ((("Finding", "See cases", None),), (("PhenotypeInstruction", "See cases", None),), "no_phenotype_data"),
    ((("Finding", "Developmental delay AND/OR other significant developmental or morphological phenotypes", None),), (), "no_phenotype_data"),
    ((), (("Disease", "Congenital contractural arachnodactyly", None),), "no_phenotype_data"),      # a disease name is not phenotype data
    ((), (("Disease", "Idiopathic SCOLIOSIS, susceptibility to", None),), "scoliosis"),             # ... unless it names scoliosis
    ((("Finding", "Micrognathia", "HP:0000347"),), (), "no_scoliosis_term"),
    ((("Finding", "Micrognathia", "HP:0000347"), ("Finding", "Thoracolumbar scoliosis", None)), (), "scoliosis"),
    ((("Finding", "Spinal curvature", "HP:0100884"),), (), "scoliosis"),                             # descendant HPO ID, name without 'scolio'
    ((("Finding", "Kyphosis", "HP:0002808"),), (), "no_scoliosis_term"),
])
def test_read_phenotype_rules_synthetic(observed, conditions, expected):
    scol = {"HP:0002650", "HP:0002751", "HP:0100884"}
    terms = C.trait_terms(_syn_record(observed, conditions))
    assert C.read_phenotype(terms, scol)["status"] == expected


def test_trait_terms_and_meta_synthetic():
    root = _syn_record((("Finding", "Micrognathia", "HP:0000347"),), (("Disease", "Some syndrome", None),))
    t = pd.DataFrame(C.trait_terms(root))
    assert set(t["location"]) == {"aggregate_condition", "submitted_condition", "observed_feature"}
    assert t.loc[t["location"] == "observed_feature", "hpo"].tolist() == ["HP:0000347"]
    assert C.record_meta(root) == {"submitters": "SYNTHETIC lab", "pmids": "22|111"}


# ============================================================================ selection, gene content, de-duplication
def test_gene_content_overlap_and_containment_synthetic():
    spans = {"G1": (100, 200), "G2": (300, 400)}
    assert C.gene_content(200, 300, spans) == {"G1": True, "G2": True}             # one shared base each
    assert C.gene_content(201, 299, spans) == {"G1": False, "G2": False}
    assert C.gene_content(100, 200, spans, full=True) == {"G1": True, "G2": False}
    assert C.gene_content(101, 500, spans, full=True) == {"G1": False, "G2": True}
    rng = np.random.default_rng(42)
    for _ in range(300):
        a, b = sorted(int(v) for v in rng.integers(0, 600, 2))
        got = C.gene_content(a, b, spans)
        for g, (s, e) in spans.items():
            assert got[g] == bool(set(range(a, b + 1)) & set(range(s, e + 1)))


def test_exclusion_rule_order_synthetic():
    assert C.exclusion_reason("copy number loss", 5_000, "germline", True) == ""
    assert C.exclusion_reason("Deletion", C.MIN_LEN, "unknown", True) == "" and C.exclusion_reason("Deletion", C.MAX_LEN, "unknown", True) == ""
    assert C.exclusion_reason("Deletion", C.MIN_LEN - 1, "germline", True) == "shorter than 1 kb"
    assert C.exclusion_reason("copy number loss", C.MAX_LEN + 1, "germline", True) == "longer than 30 Mb"
    assert C.exclusion_reason("copy number gain", 5_000, "germline", True).startswith("not a deletion")
    assert C.exclusion_reason("Deletion", 5_000, "somatic", True) == "somatic only"
    assert C.exclusion_reason("copy number gain", 10, "somatic", False) == f"does not overlap {C.ANCHOR}"


def test_one_row_per_variation_prefers_grch37_synthetic():
    cv = pd.DataFrame({"VariationID": ["7", "7", "7", "3", "3", "9", "5"], "Assembly": ["NCBI36", "GRCh38", "GRCh37", "GRCh38", "NCBI36", "NCBI36", "GRCh37"],
                       "Chromosome": ["5", "5", "5", "5", "5", "5", "X"], "Start": [1, 2, 3, 4, 5, 6, 7], "Stop": [10, 20, 30, 40, 50, 60, 70]})
    t = C.one_row_per_variation(cv, "5")
    assert t["VariationID"].tolist() == ["3", "7", "9"] and t["Assembly"].tolist() == ["GRCh38", "GRCh37", "NCBI36"]
    assert t["length"].tolist() == [37, 28, 55]


def test_index_patient_rule():
    a, b = C.INDEX_INTERVAL
    assert C.is_index_patient(a, b) and C.is_index_patient(a + C.INDEX_TOL, b - C.INDEX_TOL)
    assert not C.is_index_patient(a + C.INDEX_TOL + 1, b) and not C.is_index_patient(a, b - C.INDEX_TOL - 1)


def test_cluster_units_matches_connected_components_synthetic():
    rng = np.random.default_rng(42)
    for _ in range(50):
        n = int(rng.integers(1, 40))
        s = rng.integers(0, 20_000, n)
        e = s + rng.integers(1, 20_000, n)
        links = [(int(i), int(j)) for i, j in rng.integers(0, n, (2, 2))] if n > 3 else []
        lab = C.cluster_units(s, e, 1_000, links)
        g = nx.Graph()
        g.add_nodes_from(range(n))
        g.add_edges_from((i, j) for i, j in itertools.combinations(range(n), 2) if abs(s[i] - s[j]) <= 1_000 and abs(e[i] - e[j]) <= 1_000)
        g.add_edges_from(links)
        comp = {frozenset(c) for c in nx.connected_components(g)}
        assert {frozenset(np.where(lab == k)[0].tolist()) for k in np.unique(lab)} == comp
        assert lab[0] == 0 and sorted(np.unique(lab)) == list(range(len(comp)))
    assert C.cluster_units([0, 1_000, 2_000], [10, 1_010, 2_010], 1_000).tolist() == [0, 0, 0]          # chained
    assert C.cluster_units([0, 1_001], [10, 1_011], 1_000).tolist() == [0, 1]
    assert C.cluster_units([0, 500], [10_000, 12_000], 1_000).tolist() == [0, 1]                          # both ends must agree


def test_merge_units_pools_phenotype_synthetic():
    rec = pd.DataFrame({"record_id": ["a", "b", "c", "d"], "source": ["ClinVar", "literature", "ClinVar", "ClinVar"], "start37": [1, 5, 900, 5_000],
                        "end37": [100, 104, 990, 6_000], "length": [100, 100, 91, 1_001], "exposed": [False, False, True, True],
                        "status": ["no_phenotype_data", "scoliosis", "no_scoliosis_term", "no_phenotype_data"], "unit": [0, 0, 1, 2]})
    u = C.merge_units(rec)
    assert u["record_ids"].tolist() == ["a|b", "c", "d"] and u["status"].tolist() == ["scoliosis", "no_scoliosis_term", "no_phenotype_data"]
    assert u["sources"].iloc[0] == "ClinVar|literature" and u["group_consistent"].all()
    assert C.two_by_two(u) == {"a": 0, "b": 1, "c": 1, "d": 0}
    assert C.two_by_two(u, missing_as_negative=True) == {"a": 0, "b": 2, "c": 1, "d": 0}


# ============================================================================ statistics
@pytest.mark.parametrize("tab", [(3, 2, 1, 6), (5, 0, 0, 5), (0, 5, 5, 0), (2, 3, 2, 3), (7, 1, 3, 9), (1, 9, 1, 12), (4, 4, 0, 6)])
def test_fisher_one_sided_matches_hypergeometric_sum(tab):
    a, b, c, d = tab
    n1, k, n = a + b, a + c, a + b + c + d
    w = lambda x: math.comb(n1, x) * math.comb(n - n1, k - x)
    lo, hi = max(0, k - (n - n1)), min(n1, k)
    brute = sum(w(x) for x in range(a, hi + 1)) / sum(w(x) for x in range(lo, hi + 1))
    f = C.fisher_one_sided(a, b, c, d)
    assert f["p_one_sided"] == pytest.approx(brute, rel=1e-12)
    assert f["p_one_sided"] == pytest.approx(st.hypergeom.sf(a - 1, n, k, n1), rel=1e-10)
    # conditional MLE: the mean of the non-central hypergeometric distribution at the estimate equals a
    orv = f["odds_ratio_conditional_mle"]
    if orv not in (None, "inf") and orv > 0:
        xs = range(lo, hi + 1)
        z = sum(w(x) * orv ** x for x in xs)
        assert sum(x * w(x) * orv ** x for x in xs) / z == pytest.approx(a, abs=1e-6)
        lo_ci, hi_ci = f["ci95"]
        assert lo_ci <= orv and (hi_ci == "inf" or orv <= hi_ci)
    if a == hi and lo < hi:
        assert orv == "inf"
    if a == lo and lo < hi:
        assert orv == 0.0


def test_newcombe_interval_analytic_and_published_value():
    # published worked example: 56/70 vs 48/80, hybrid-score interval 0.0524 to 0.3339 (Newcombe 1998, Stat Med 17:873)
    r = C.newcombe_rd(56, 14, 48, 32)
    assert r["risk_difference"] == pytest.approx(0.2) and r["ci95"] == pytest.approx([0.0524, 0.3339], abs=5e-4)
    z = st.norm.ppf(0.975)
    for a, b, c, d in [(0, 6, 1, 27), (3, 2, 1, 6), (5, 5, 5, 5), (10, 0, 0, 10)]:
        r = C.newcombe_rd(a, b, c, d)
        w = lambda k, n: st.binomtest(k, n).proportion_ci(0.95, method="wilson")
        (l1, u1), (l2, u2) = w(a, a + b), w(c, c + d)
        p1, p2 = a / (a + b), c / (c + d)
        assert C.wilson(a, a + b) == pytest.approx((l1, u1), abs=1e-9)
        assert r["ci95"][0] == pytest.approx(p1 - p2 - math.sqrt((p1 - l1) ** 2 + (u2 - p2) ** 2), abs=1e-9)
        assert r["ci95"][1] == pytest.approx(p1 - p2 + math.sqrt((u1 - p1) ** 2 + (p2 - l2) ** 2), abs=1e-9)
        assert -1 <= r["ci95"][0] <= r["risk_difference"] <= r["ci95"][1] <= 1
        s = C.newcombe_rd(c, d, a, b)                                   # swapping the groups mirrors the interval
        assert s["ci95"] == pytest.approx([-r["ci95"][1], -r["ci95"][0]], abs=1e-12)
    assert abs(z - 1.959963984540054) < 1e-12


def test_primary_rule_synthetic():
    m = C.MIN_PER_GROUP
    low = C.primary_test({"a": m - 1, "b": 0, "c": 0, "d": 50})
    assert low["outcome"] == "not assessable" and low["p_value"] is None and low["effect"] is None and "exposed" in low["reason_if_not_assessable"]
    low = C.primary_test({"a": 20, "b": 20, "c": 1, "d": m - 2})
    assert low["outcome"] == "not assessable" and "control" in low["reason_if_not_assessable"]
    sup = C.primary_test({"a": m, "b": 0, "c": 0, "d": m})
    assert sup["outcome"] == "supported" and sup["p_value"] == pytest.approx(1 / math.comb(2 * m, m)) and sup["effect"] == "inf"
    rev = C.primary_test({"a": 0, "b": m, "c": m, "d": 0})                # strong effect in the wrong direction
    assert rev["outcome"] == "not supported" and rev["p_value"] == pytest.approx(1.0) and rev["reason_if_not_assessable"] == ""
    null = C.primary_test({"a": 3, "b": 3, "c": 3, "d": 3})
    assert null["outcome"] == "not supported" and 0.05 < null["p_value"] < 1


# ============================================================================ fetch layer (SYNTHETIC inputs)
def test_clinvar_stream_filter_synthetic():
    keep = SV._clinvar_keep()
    assert keep("#AlleleID\tType\tChromosome\tStart\tStop")
    assert keep("1\tcopy number loss\t5\t1000\t1999") and not keep("1\tcopy number loss\t5\t1000\t1998")
    assert keep("2\tDeletion\tX\t1\t5000") and not keep("3\tDeletion\t7\t1\t5000") and not keep("4\tDeletion\t5\t-\t-")


def test_clingen_table_parser_synthetic(tmp_path):
    p = tmp_path / "SYNTHETIC_clingen.tsv.gz"
    with gzip.open(p, "wt") as fh:
        fh.write("#ClinGen Gene Curation Results\n#01 Jan,2000\n#Gene Symbol\tGene ID\tHaploinsufficiency Score\nAAA1\t11\t3\nBBB1\t22\t0\n")
    t = SV._clingen_table(p)
    assert list(t.columns) == ["Gene Symbol", "Gene ID", "Haploinsufficiency Score"] and t["Gene ID"].tolist() == ["11", "22"]
    assert t.attrs["file_header"] == ["#ClinGen Gene Curation Results", "#01 Jan,2000"]


def test_certifi_trust_restores_environment(monkeypatch):
    monkeypatch.setenv("REQUESTS_CA_BUNDLE", "/some/bundle.pem")
    with SV.certifi_trust():
        import certifi, os
        assert os.environ["REQUESTS_CA_BUNDLE"] == certifi.where()
    import os
    assert os.environ["REQUESTS_CA_BUNDLE"] == "/some/bundle.pem"
    monkeypatch.delenv("REQUESTS_CA_BUNDLE")
    with SV.certifi_trust():
        pass
    assert "REQUESTS_CA_BUNDLE" not in os.environ


# ============================================================================ real inputs and outputs
def test_design_was_logged_and_matches_runner():
    log = (REPO / "CHANGELOG_m10.md").read_text()
    assert f"**Logged (UTC): {m10.DESIGN_UTC}**" in log and "## 3. Deviations" in log
    assert f"At least {C.MIN_PER_GROUP} independent deletions" in log
    for q in m10.SV_QUERIES.values():                                    # the queries run are the queries fixed in the design
        assert q.replace(" AND HAS_ABSTRACT:y", "").replace('"chromosome 5"', "chromosome 5") in log.replace("\n", " ").replace("  ", " ")


def test_cached_raw_files_match_manifest():
    man = json.loads((RAW / "MANIFEST.json").read_text())
    mine = json.loads((RAW / "MANIFEST_m10_entries.json").read_text())
    assert len(mine) > 50
    for name, e in mine.items():
        assert man[name]["sha256"] == e["sha256"]
        p = EXTERNAL / name
        assert p.exists(), name
        assert hashlib.sha256(p.read_bytes()).hexdigest() == e["sha256"], name
    ex = mine[SV.CLINVAR_EXTRACT]
    assert ex["upstream_bytes"] > 300e6 and len(ex["upstream_sha256"]) == 64 and ex["kept_lines"] < ex["upstream_lines"]


def test_domain_lists_are_valid():
    for cell in SV.RAO_FILES:
        d = SV.rao_domains(cell)
        assert len(d) > 1000 and (d["start"] < d["end"]).all() and not d.duplicated().any()
        assert set(d["chrom"]) <= {str(i) for i in range(1, 23)} | {"X", "Y"}
    assert SV.PRIMARY_CELL in SV.RAO_FILES and len(SV.RAO_FILES) == 7


def test_primary_json_schema_and_consistency(res):
    p = res["m10_primary_test.json"]
    need = {"step", "question", "primary_test", "design_logged_utc", "n_total", "n_by_group", "effect_name", "effect", "ci95", "p_value",
            "outcome", "reason_if_not_assessable", "covariate_adjusted", "caveats"}
    assert need <= set(p) and p["step"] == "M10" and p["design_logged_utc"] == m10.DESIGN_UTC
    assert p["outcome"] in {"supported", "not supported", "not assessable"} and p["covariate_adjusted"] is False
    assert isinstance(p["caveats"], list) and len(p["caveats"]) >= 2 and len(p["ci95"]) == 2
    t = p["table"]
    assert p["n_total"] == sum(t.values()) == p["n_by_group"]["exposed_informative"] + p["n_by_group"]["control_informative"]
    small = min(p["n_by_group"]["exposed_informative"], p["n_by_group"]["control_informative"]) < p["min_per_group"]
    if small:
        assert p["outcome"] == "not assessable" and p["p_value"] is None and p["effect"] is None and p["reason_if_not_assessable"]
    else:
        assert p["outcome"] != "not assessable" and 0 <= p["p_value"] <= 1 and p["reason_if_not_assessable"] == ""
    # the stored outcome is what the rule gives on the stored table
    again = C.primary_test({"a": t["exposed_scoliosis"], "b": t["exposed_no_scoliosis_term"], "c": t["control_scoliosis"], "d": t["control_no_scoliosis_term"]})
    assert (again["outcome"], again["p_value"], again["effect"]) == (p["outcome"], p["p_value"], p["effect"])


def test_units_are_independent_and_follow_the_rules(res):
    rec, u, p = res["chr5_fbn2_deletion_records.csv"], res["chr5_fbn2_deletion_units.csv"], res["m10_primary_test.json"]
    assert rec["record_id"].is_unique and set(rec["unit"]) == set(u["unit"]) and u["n_records"].sum() == len(rec)
    assert rec["type"].isin(C.LOSS_TYPES).all() and rec["length"].between(C.MIN_LEN, C.MAX_LEN).all() and rec[f"del_{C.ANCHOR}"].all()
    assert not rec["index_patient"].any() and u["group_consistent"].all()
    assert not any(C.is_index_patient(a, b) for a, b in zip(rec["start37"], rec["end37"]))
    assert not rec["record_id"].str.contains("260667").any() and not (rec["pmids"].astype(str) == C.INDEX_PMID).any()
    assert set(rec["status"]) <= set(C.STATUS_RANK) and (rec["exposed"] == rec[[f"del_{g}" for g in C.CLUSTER]].any(axis=1)).all()
    # units are exactly the connected components of the 1 kb rule (plus explicit citation links)
    lab = C.cluster_units(rec["start37"], rec["end37"], C.DEDUP_TOL)
    for k in np.unique(lab):
        assert rec.loc[lab == k, "unit"].nunique() == 1
    # no two different units lie within the tolerance of each other
    for i, j in itertools.combinations(range(len(u)), 2):
        assert not (abs(u["start37"][i] - u["start37"][j]) <= C.DEDUP_TOL and abs(u["end37"][i] - u["end37"][j]) <= C.DEDUP_TOL)
    tab = C.two_by_two(u)
    assert [tab[k] for k in "abcd"] == [p["table"][k] for k in ("exposed_scoliosis", "exposed_no_scoliosis_term", "control_scoliosis", "control_no_scoliosis_term")]
    c = res["primary_2x2_counts.csv"]
    assert c[["scoliosis", "no_scoliosis_term", "no_phenotype_data"]].to_numpy().sum() == len(u)
    assert (c["informative_total"] == c["scoliosis"] + c["no_scoliosis_term"]).all() and c["informative_total"].sum() == p["n_total"]


def test_gene_content_of_records_is_recomputable(res):
    ids, s37, s38 = m10.gene_spans(m10.H.load_hgnc())
    assert set(ids) == {C.ANCHOR, *C.CLUSTER} and all(v.startswith("ENSG") for v in ids.values())
    for sp in (s37, s38):
        assert all(a < b for a, b in sp.values()) and sp["FBN2"][1] < sp["P4HA2"][0] < sp["TGFBI"][0] < sp["SMAD5"][0]
    for r in res["chr5_fbn2_deletion_records.csv"].itertuples():
        gc = C.gene_content(r.eval_start, r.eval_end, s37 if r.eval_build == "GRCh37" else s38)
        assert all(gc[g] == getattr(r, f"del_{g}") for g in gc), r.record_id


def test_literature_cases_are_verified_against_cached_text(res):
    cur = pd.read_csv(PROCESSED / "m10_literature_cases_curated.csv", dtype={"pmid": str})
    scr = pd.read_csv(OUT / "literature_screening.csv", dtype=str, keep_default_na=False)
    assert scr["epmc_id"].is_unique and set(scr["decision"]) <= {"included", "excluded"} and (scr["reason"] != "").all()
    assert sorted(scr.loc[scr["decision"] == "included", "pmid"]) == sorted(cur["pmid"])
    assert not (scr.loc[scr["decision"] == "included", "pmid"] == C.INDEX_PMID).any()
    info = res["m10_summary.json"]["literature"]
    assert info["unique_records"] == len(scr) <= sum(info["hits_per_query"].values())
    for r in cur.itertuples():
        body = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", SV.epmc_fulltext(r.pmcid))).replace("\u2010", "-")
        for field in ("coordinate_text", "build_text", "scoliosis_evidence_text"):
            assert getattr(r, field) in body
        assert f"{r.start}_{r.end}" in r.coordinate_text and C.MIN_LEN <= r.end - r.start + 1 <= C.MAX_LEN
        assert f"PMID:{r.pmid}" in set(res["chr5_fbn2_deletion_records.csv"]["record_id"])


def test_domain_tables_invariants(res):
    loci = pd.DataFrame(res["m10_summary.json"]["loci"]).astype({"patient": str})
    bp, sg, gn = res["breakpoint_domains.csv"].astype({"patient": str}), res["retained_domain_segments.csv"].astype({"patient": str}), \
        res["breakpoint_domain_genes.csv"].astype({"patient": str})
    assert len(loci) == 4 and len(bp) == 4 * 7 * 2 and set(bp["cell"]) == set(SV.RAO_FILES)
    assert ((bp["context"] == "domain") == (bp["n_domains_containing"] > 0)).all()
    key = loci.set_index(["patient", "reading"])
    for r in sg.itertuples():
        L = key.loc[(r.patient, r.reading)]
        b = L["bp37_left"] if r.side == "left" else L["bp37_right"]
        assert (r.ret_end == b - 1) if r.side == "left" else (r.ret_start == b + 1)
        assert r.ret_start <= r.ret_end and r.ret38_start <= r.ret38_end and 0 < r.fraction_mapped <= 1
        if r.context == "domain":
            assert r.bound_left < b < r.bound_right and (r.ret_start == r.bound_left if r.side == "left" else r.ret_end == r.bound_right)
        else:
            assert r.ret_end - r.ret_start + 1 <= SD.GAP_CAP
    for r in gn.itertuples():
        L = key.loc[(r.patient, r.reading)]
        over = r.start38 <= L["del38_end"] and r.end38 >= L["del38_start"]
        assert over == (r.position != "outside the deletion")
        assert 0 <= r.n_cell_types_smallest_domain <= r.n_cell_types_shared_domain <= 7 and r.n_cell_types_gap_neighbour <= 7
        assert r.n_cell_types_shared_domain + r.n_cell_types_gap_neighbour >= 1
    long = res["domain_genes_by_cell_type.csv"]
    assert set(long["gene_id"]) == set(gn["gene_id"]) and long["gene_id"].str.startswith("ENSG").all()
    b = res["m10_summary.json"]["build_of_patient_262492"]
    assert isinstance(b["zc4h2_in_deletion_grch37_reading"], bool) and isinstance(b["zc4h2_in_deletion_grch38_reading"], bool)


def test_chr5_annotation_schema(res):
    ann, m1c = res["chr5_interval_gene_annotation.csv"], pd.read_csv(RESULTS / "m1/chr5_interval_gene_content.csv")
    assert ann["gene_id"].tolist() == m1c["gene_id"].tolist() and ann["gene_id"].is_unique
    labels = {"fetal expressed (>= 1 TPM)", "below 1 TPM in all prenatal groups", "not assessed (no row in Evo-Devo table)"}
    assert set(ann["fetal_expression"]) <= labels
    na = ann["prenatal_max_tpm"].isna()
    assert (ann.loc[na, "fetal_expression"] == "not assessed (no row in Evo-Devo table)").all()
    assert ((ann.loc[~na, "prenatal_max_tpm"] >= m10.TPM_EXPRESSED) == (ann.loc[~na, "fetal_expression"] == "fetal expressed (>= 1 TPM)")).all()
    assert (ann.loc[~na, "prenatal_max_tpm"] >= 0).all() and ann.loc[~na, "prenatal_max_stage"].str.contains("post conception").all()
    assert ((ann["class"] == "non-coding") == (m1c["biotype"] != "protein_coding")).all()
    assert (ann["class"] == "protein-coding, scored in M1").sum() == len(pd.read_csv(RESULTS / "m1/chr5_cnv_dissection.csv"))
    s = res["chr5_noncoding_summary.csv"]
    nc = ann[ann["class"] == "non-coding"]
    assert s["n_genes_grch37_reading"].sum() == nc["in_grch37_reading"].sum() and s["n_genes_grch38_reading"].sum() == nc["in_grch38_reading"].sum()
    j = res["m10_summary.json"]
    assert j["chr5_noncoding_genes"]["grch37_reading"] == int(nc["in_grch37_reading"].sum())
    assert sum(j["chr5_noncoding_genes"]["fetal_expression_grch37_reading"].values()) == j["chr5_noncoding_genes"]["grch37_reading"]
    assert j["evodevo"]["genes_with_row"] <= j["evodevo"]["genes_requested"]


def test_clingen_table_schema(res):
    cg = res["clingen_dosage_locus_genes.csv"]
    assert cg["gene_id"].is_unique and set(cg["clingen_dosage"]) <= {"curated", "not curated by ClinGen", "not assessed (no HGNC / Entrez ID)"}
    cur = cg[cg["clingen_dosage"] == "curated"]
    assert cur["Haploinsufficiency Score"].notna().all() and cur["Haploinsufficiency Score"].isin([0, 1, 2, 3, 30, 40]).all()
    assert cg.loc[cg["clingen_dosage"] != "curated", "Haploinsufficiency Score"].isna().all()
    assert cg.loc[cg["clingen_dosage"].str.startswith("not assessed"), "entrez_id"].isna().all()


@pytest.mark.parametrize("name,key", [("chrX_leave_locus_out_scores.csv", "chrX"), ("chr5_flank_leave_locus_out_scores.csv", "chr5_flank")])
def test_score_tables(res, name, key):
    t, info = res[name], res["m10_summary.json"]["scoring"]
    assert t["gene_id"].is_unique and set(t["network"]) <= {"scored", "not assessed (gene absent from the network)"}
    sc = t[t["network"] == "scored"]
    assert len(sc) >= 1 and np.isfinite(sc["rwr_z"]).all() and sc["rwr_p_emp"].between(0, 1, inclusive="right").all()
    assert sc["composite_percentile_among_nonseed"].dropna().between(0, 1).all()
    comp = sc[["ns_rwr", "ns_contrast", "ns_dosage", "ns_expression"]]
    full = comp.notna().all(axis=1)
    assert np.allclose(sc.loc[full, "composite"], comp[full].mean(axis=1)) and sc.loc[~full, "composite"].isna().all()
    ns = t[t["network"] != "scored"]
    assert ns[["rwr_z", "composite", "degree"]].isna().all().all()
    removed = set(info[key]["positive_seeds_removed"]) | set(info[key]["negative_seeds_removed"])
    # leave-locus-out: no scored locus gene of the table is still a seed, so each has a permutation null for the contrast
    amc = sc[sc["partition"].isin(["amc_sc_intersection", "amc_only"])]
    assert set(amc["symbol"]) <= removed and sc["contrast_z"].notna().all()
    assert info["B_perm"] == m10.M1.B_PERM and info["params"] == json.loads((RESULTS / "m1/m1_params.json").read_text())
    if key == "chrX":
        assert "ENSG00000126970" in set(t["gene_id"]) and t["in_deletion"].any()


def test_secondary_json_is_labelled_and_consistent(res):
    s, p = res["m10_secondary.json"], res["m10_primary_test.json"]
    assert "uncorrected" in s["label"]
    t1 = s["1_missing_phenotype_counted_as_negative"]["table"]
    assert sum(t1.values()) == len(res["chr5_fbn2_deletion_units.csv"])
    assert t1["a"] == p["table"]["exposed_scoliosis"] and t1["c"] == p["table"]["control_scoliosis"]
    alt = s["2_full_containment_definition"]
    assert alt["counts"]["eligible_clinvar_records"] <= s["5_excluded_records"]["eligible_clinvar_records"]
    assert alt["primary_rule"]["outcome"] in {"supported", "not supported", "not assessable"}
    assert set(s["3_units_by_codeleted_gene"]) == set(C.CLUSTER)
    size = s["4_deletion_size_by_group"]
    assert size["exposed"]["n"] + size["control"]["n"] == len(res["chr5_fbn2_deletion_units.csv"])
    c = s["5_excluded_records"]
    assert c["records_overlapping_anchor"] == c["eligible_clinvar_records"] + sum(c["excluded_by_rule"].values())


def test_runner_is_deterministic_and_offline(res, tmp_path, monkeypatch):
    """Re-running the whole step from the cache, with every HTTP request made to fail, reproduces each result file byte for byte."""
    import requests

    def no_network(*a, **k):
        raise AssertionError("network access attempted during an offline run")
    monkeypatch.setattr(requests, "request", no_network)
    monkeypatch.setattr(requests, "get", no_network)
    monkeypatch.setattr(requests.sessions.Session, "request", no_network)
    monkeypatch.setattr(m10, "OUT", tmp_path)
    m10.run()
    sha = lambda q: hashlib.sha256(Path(q).read_bytes()).hexdigest()
    assert sorted(q.name for q in tmp_path.iterdir()) == sorted(FILES) == sorted(q.name for q in OUT.iterdir() if q.is_file())
    for f in FILES:
        assert sha(OUT / f) == sha(tmp_path / f), f
