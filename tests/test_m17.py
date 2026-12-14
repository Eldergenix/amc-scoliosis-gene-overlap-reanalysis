"""M17 gate: model-organism phenotype parsing, label rules, orthology aggregation, Firth contrast, schemas and
reproducibility.

Fixtures labelled SYNTHETIC are invented inputs for testing logic only; they are never written to results/.
No test asserts an empirical outcome (no test depends on the size, sign or significance of any contrast).
"""
import csv
import hashlib
import json
import math

import networkx as nx
import numpy as np
import pandas as pd
import pytest
from scipy import optimize
from scipy import stats as st
from scipy.special import expit

from amc_sc import PROCESSED, RAW, REPO_ROOT, RESULTS, SEED
from amc_sc import fetch as F
from amc_sc import firthx as FX
from amc_sc import m0 as M0
from amc_sc import m17 as M17
from amc_sc import modelorg as MO

OUT = RESULTS / "m17"
RESULT_FILES = ["amc_gene_labels.csv", "background_contrasts_exploratory.csv", "contrasts.csv",
                "followup_label_agreement.csv", "group_proportions.csv", "m17_primary_test.json", "m17_summary.json",
                "mouse_term_breakdown.csv", "power.json", "random_background.csv", "species_agreement.csv",
                "term_sets_and_sources.json"]
PRIMARY_KEYS = ["step", "question", "primary_test", "design_logged_utc", "n_total", "n_by_group", "effect_name",
                "effect", "ci95", "p_value", "outcome", "reason_if_not_assessable", "covariate_adjusted", "caveats"]


def _hashes():
    files = [OUT / f for f in sorted(p.name for p in OUT.iterdir() if not p.name.startswith("."))] \
        + [M17.LABELS_FILE]
    return {str(p.relative_to(REPO_ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in files}


@pytest.fixture(scope="module")
def run_offline():
    """Run the runner twice with the network disabled; return (result of run 2, hashes 1, hashes 2)."""
    import requests

    def no_network(*a, **k):
        raise AssertionError("M17 runner attempted a network request; it must run offline from the cache")
    mp = pytest.MonkeyPatch()
    mp.setattr(requests, "request", no_network)
    mp.setattr(requests.Session, "request", no_network)
    try:
        M17.run()
        h1 = _hashes()
        res = M17.run()
        h2 = _hashes()
    finally:
        mp.undo()
    return res, h1, h2


@pytest.fixture(scope="module")
def res(run_offline):
    return run_offline[0]


# ============================================================================================ ontologies, closures
SYNTHETIC_OBO = """format-version: 1.2
data-version: SYNTHETIC/1

[Term]
id: T:1
name: root

[Term]
id: T:2
name: child a
is_a: T:1 ! root

[Term]
id: T:3
name: grandchild
is_a: T:2 ! child a

[Term]
id: T:4
name: obsolete child
is_a: T:1 ! root
is_obsolete: true

[Term]
id: T:5
name: unrelated

[Typedef]
id: part_of
name: part of
"""


def test_parse_obo_and_closure_synthetic(tmp_path):
    p = tmp_path / "synthetic.obo"
    p.write_text(SYNTHETIC_OBO)
    hdr, terms = MO.parse_obo(p)
    assert hdr["data-version"] == "SYNTHETIC/1"
    assert set(terms) == {"T:1", "T:2", "T:3", "T:4", "T:5"} and "part_of" not in terms
    assert terms["T:4"]["obsolete"] and terms["T:3"]["is_a"] == ["T:2"]
    assert MO.closure(MO.obo_children(terms), ["T:1"]) == {"T:1", "T:2", "T:3"}      # obsolete term not reached
    assert MO.closure(MO.obo_children(terms), ["T:5"]) == {"T:5"}


def test_closure_matches_networkx_on_random_dag():
    rng = np.random.default_rng(SEED)                                               # SYNTHETIC random DAG
    n = 300
    edges = [(int(a), int(b)) for a, b in rng.integers(0, n, size=(900, 2)) if a < b]
    ch = {}
    for a, b in edges:
        ch.setdefault(a, []).append(b)
    g = nx.DiGraph(edges)
    g.add_nodes_from(range(n))
    for root in (0, 5, 17, 123, 299):
        assert MO.closure(ch, [root]) == nx.descendants(g, root) | {root}
    cyc = {1: [2], 2: [3], 3: [1]}                                                  # SYNTHETIC cycle: must terminate
    assert MO.closure(cyc, [1]) == {1, 2, 3}


def test_mouse_spine_terms_are_the_design_set_and_true_descendants():
    hdr, mp = MO.parse_obo(MO.path("mgi/MPheno_OBO.ontology"))
    terms = MO.mp_spine_terms(mp)
    assert terms == {k: MO.MP_SPINE_EXPECTED[k] for k in sorted(MO.MP_SPINE_EXPECTED)}
    g = nx.DiGraph([(p, t["id"]) for t in mp.values() if not t["obsolete"] for p in t["is_a"]])
    assert set(terms) == nx.descendants(g, MO.MP_SPINE_ROOT) | {MO.MP_SPINE_ROOT}
    assert mp[MO.MP_NO_ABNORMAL]["name"] == "no abnormal phenotype detected"
    assert MO.MP_NO_ABNORMAL not in terms


def test_design_ontology_ids_match_cached_files_and_mismatch_is_detected():
    _, mp = MO.parse_obo(MO.path("mgi/MPheno_OBO.ontology"))
    _, pato = MO.parse_obo(MO.path("pato/pato.obo"))
    items, _ = MO.load_zfa()
    stages = MO.load_stages()
    assert MO.verify_term_names(mp, pato, items, stages) == {"ok": True, "problems": []}
    bad = {k: dict(v) for k, v in pato.items()}
    bad["PATO:0000406"]["name"] = "SYNTHETIC wrong name"
    out = MO.verify_term_names(mp, bad, items, stages)
    assert not out["ok"] and any("PATO:0000406" in p for p in out["problems"])
    bad_st = stages.copy()
    bad_st.loc[bad_st["stage_name"] == "Larval:Days 7-13", "begin_h"] = 100.0     # SYNTHETIC change
    assert not MO.verify_term_names(mp, pato, items, bad_st)["ok"]


def test_pato_sets_disjoint_and_design_closure_relations():
    assert not set(MO.PATO_CURVATURE) & set(MO.PATO_EXCLUDED)
    _, pato = MO.parse_obo(MO.path("pato/pato.obo"))
    ch = MO.obo_children(pato)
    assert MO.closure(ch, ["PATO:0000617"]) <= set(MO.PATO_CURVATURE)             # whole 'bent' branch is included
    curved = MO.closure(ch, ["PATO:0000406"])
    for i in ("PATO:0001466", "PATO:0001467", "PATO:0001468", "PATO:0001469", "PATO:0001649", "PATO:0002164",
              "PATO:0001592", "PATO:0001848", "PATO:0002211"):
        assert i in curved and i in MO.PATO_CURVATURE
    assert {"PATO:0001593", "PATO:0045013"} <= curved                              # in the branch, excluded by design
    assert not {"PATO:0001593", "PATO:0045013"} & set(MO.PATO_CURVATURE)


def test_zfa_spine_entities_synthetic_and_real():
    rel = pd.DataFrame([  # SYNTHETIC relationship table (parent, child, rel)
        (MO.ZFA_VERTEBRAL_COLUMN, MO.ZFA_VERTEBRA, "part of"), (MO.ZFA_VERTEBRAL_COLUMN, "ZFA:RIB", "part of"),
        (MO.ZFA_VERTEBRA, "ZFA:V1", "is_a"), ("ZFA:V1", "ZFA:V1a", "is_a"), (MO.ZFA_VERTEBRA, "ZFA:ARCH", "part of"),
        (MO.ZFA_CENTRUM, "ZFA:C1", "is_a"), (MO.ZFA_NOTOCHORD, "ZFA:N1", "part of"), ("ZFA:N1", "ZFA:N2", "is_a"),
        (MO.ZFA_NOTOCHORD, "ZFA:SOMITE", "develops from")], columns=["parent", "child", "rel"])
    s = MO.zfa_spine_entities(rel)
    assert s["vertebral"] == {MO.ZFA_VERTEBRAL_COLUMN, MO.ZFA_VERTEBRA, MO.ZFA_CENTRUM, "ZFA:V1", "ZFA:V1a", "ZFA:C1"}
    assert s["notochord"] == {MO.ZFA_NOTOCHORD, "ZFA:N1", "ZFA:N2"}
    items, real = MO.load_zfa()
    r = MO.zfa_spine_entities(real)
    names = dict(zip(items["zfa_id"], items["name"]))
    assert all("vertebra" in names[i] or "centrum" in names[i] for i in r["vertebral"])
    assert not any("rib" == names[i] or "arch" in names[i] for i in r["vertebral"])
    assert not r["vertebral"] & r["notochord"] and not (r["vertebral"] | r["notochord"]) & set(MO.ZFA_BODY)


# ============================================================================================================ mouse
def _synthetic_genepheno():
    rows = [  # SYNTHETIC: (genotype, mp, pmid, marker)
        ("G1", "MP:0000160", "111", "MGI:1"), ("G1", "MP:0000160", "222", "MGI:1"),   # duplicate pair, two papers
        ("G1", "MP:0001000", "111", "MGI:1"), ("G2", "MP:0000160", None, "MGI:1"),
        ("G3", MO.MP_NO_ABNORMAL, "333", "MGI:2"),
        ("G4", "MP:0000161", None, "MGI:3"), ("G4", "MP:0002000", "444", "MGI:3"),
        ("G5", "MP:0031253", "", "MGI:4")]
    return pd.DataFrame(rows, columns=["genotype_id", "mp_id", "pmid", "mgi_id"])


def test_mouse_gene_labels_synthetic():
    gp = _synthetic_genepheno()
    out = MO.mouse_gene_labels(gp, MO.MP_SPINE_EXPECTED).set_index("mgi_id")
    assert out["characterised"].all() and list(out.index) == ["MGI:1", "MGI:2", "MGI:3", "MGI:4"]
    assert out["n_annotations"].to_dict() == {"MGI:1": 3, "MGI:2": 1, "MGI:3": 2, "MGI:4": 1}
    assert out["spine"].to_dict() == {"MGI:1": True, "MGI:2": False, "MGI:3": True, "MGI:4": True}
    assert out.loc["MGI:1", "spine_terms"] == "MP:0000160" and out.loc["MGI:2", "spine_terms"] == ""
    pm = MO.mouse_gene_labels(gp, MO.MP_SPINE_EXPECTED, pmid_only=True).set_index("mgi_id")
    assert list(pm.index) == ["MGI:1", "MGI:2", "MGI:3"]                 # MGI:4 has no row with a PubMed ID
    assert pm["spine"].to_dict() == {"MGI:1": True, "MGI:2": False, "MGI:3": False}
    assert pm.loc["MGI:1", "n_annotations"] == 2


def test_impc_gene_labels_synthetic():
    comp = pd.DataFrame({"Gene Accession Id": ["MGI:1", "MGI:1", "MGI:2", "MGI:3", "MGI:4"],
                         "Procedure Name: Successful": ["Grip Strength|X-ray", "Body Composition (DEXA lean/fat)",
                                                        "x-Ray (GMC)", "MicroCT E18.5|Body Weight", None]})
    ass = pd.DataFrame({"marker_accession_id": ["MGI:1", "MGI:2", "MGI:3", "MGI:1"],
                        "procedure_name": ["X-ray", "X-Ray", "MicroCT E18.5", "X-ray"],
                        "mp_term_id": ["MP:0000160", "MP:0005000", "MP:0004174", "MP:0000161"]})   # SYNTHETIC
    out = MO.impc_gene_labels(comp, ass, MO.MP_SPINE_EXPECTED).set_index("mgi_id")
    assert out["xray_done"].to_dict() == {"MGI:1": True, "MGI:2": True}       # micro-CT only / none: not listed
    assert out["spine"].to_dict() == {"MGI:1": True, "MGI:2": False}
    assert out.loc["MGI:1", "spine_terms"] == "MP:0000160|MP:0000161"


def test_real_mgi_tables_are_well_formed():
    gp = MO.load_mgi_genepheno()
    assert gp["mgi_id"].str.fullmatch(r"MGI:\d+").all() and gp["mp_id"].str.fullmatch(r"MP:\d{7}").all()
    assert gp["genotype_id"].str.fullmatch(r"MGI:\d+").all()
    with open(MO.path("mgi/MGI_GenePheno.rpt"), encoding="utf-8", errors="replace") as fh:
        n_raw = sum(1 for _ in fh)
    assert len(gp) >= n_raw                                                  # marker split can only add rows
    pairs = MO.load_mouse_orthology()
    assert not pairs.duplicated().any() and pairs["hgnc_id"].str.fullmatch(r"HGNC:\d+").all()
    zp = MO.load_zfin_orthology()
    assert not zp.duplicated().any() and zp["hgnc_id"].str.fullmatch(r"HGNC:\d+").all()
    assert zp["zfin_id"].str.startswith("ZDB-").all()


# ======================================================================================================== zebrafish
def _stages():
    return MO.load_stages()


def _stage_id(name):
    s = _stages()
    return s.loc[s["stage_name"] == name, "stage_id"].iloc[0]


def _synthetic_statements():
    """SYNTHETIC ZFIN statements: (label, gene, fish, e1_super, e1_sub, quality, tag, start stage, end stage)."""
    prim5, d5, d7, juv, adult = (_stage_id(n) for n in ("Pharyngula:Prim-5", "Larval:Day 5", "Larval:Days 7-13",
                                                         "Juvenile:Days 30-44", "Adult"))
    pm = _stage_id("Larval:Protruding-mouth")
    unk = MO.STAGE_UNKNOWN
    rows = [
        ("vert_embryo", "g1", "F1", MO.ZFA_VERTEBRAL_COLUMN, None, "PATO:0000406", "abnormal", prim5, prim5),
        ("body_embryo", "g2", "F2", "ZFA:0001094", None, "PATO:0001469", "abnormal", prim5, prim5),
        ("body_adult", "g3", "F3", "ZFA:0001094", "BSPO:0000013", "PATO:0001649", "abnormal", adult, adult),
        ("body_d5_to_adult", "g4", "F4", "ZFA:0001115", None, "PATO:0000617", "abnormal", d5, adult),
        ("body_unknown", "g5", "F5", "ZFA:0001117", None, "PATO:0000406", "abnormal", unk, unk),
        ("body_start_unknown", "g5", "F5", "ZFA:0001117", None, "PATO:0000406", "abnormal", unk, adult),
        ("postcomposed_vert", "g6", "F6", "ZFA:0000242", MO.ZFA_VERTEBRAL_COLUMN, "PATO:0001592", "abnormal", unk,
         unk),
        ("trunk_other_sub", "g7", "F7", "ZFA:0001115", "ZFA:0000155", "PATO:0000406", "abnormal", adult, adult),
        ("spinal_cord", "g8", "F8", "ZFA:0000075", None, "PATO:0000406", "abnormal", adult, adult),
        ("excluded_quality", "g9", "F9", MO.ZFA_VERTEBRAL_COLUMN, None, "PATO:0001593", "abnormal", adult, adult),
        ("tag_normal", "g10", "F10", MO.ZFA_VERTEBRAL_COLUMN, None, "PATO:0000406", "normal", adult, adult),
        ("notochord_embryo", "g11", "F11", MO.ZFA_NOTOCHORD, None, "PATO:0001798", "abnormal", prim5, prim5),
        ("body_protruding_mouth", "g12", "F12", "ZFA:0000092", None, "PATO:0000406", "abnormal", pm, pm),
        ("body_day7", "g13", "F13", "ZFA:0001094", "ZFA:0000092", "PATO:0000405", "abnormal", d7, d7),
        ("body_juvenile", "g14", "F14", "ZFA:0001117", None, "PATO:0000967", "abnormal", juv, juv),
        ("unrelated", "g15", "F15", "ZFA:0000114", None, "PATO:0000001", "abnormal", adult, adult),
    ]
    df = pd.DataFrame(rows, columns=["case", "gene_id", "fish_id", "e1_super_id", "e1_sub_id", "q_id", "tag",
                                     "start_stage_id", "end_stage_id"])
    for c in MO.PG_COLS:
        if c not in df.columns:
            df[c] = None
    return df


EXPECTED_FLAGS = {  # case: (entity class, strict, broad, strict_72h, strict_720h, vertebral_only)
    "vert_embryo": ("vertebral", True, True, True, True, True),
    "body_embryo": ("body", False, True, False, False, False),
    "body_adult": ("body", True, True, True, True, True),
    "body_d5_to_adult": ("body", True, True, True, True, True),
    "body_unknown": ("body", False, True, False, False, False),
    "body_start_unknown": ("body", False, True, False, False, False),
    "postcomposed_vert": ("vertebral", True, True, True, True, True),
    "trunk_other_sub": ("other", False, False, False, False, False),
    "spinal_cord": ("other", False, False, False, False, False),
    "excluded_quality": ("vertebral", False, False, False, False, False),
    "tag_normal": ("vertebral", False, False, False, False, False),
    "notochord_embryo": ("notochord", True, True, True, True, False),
    "body_protruding_mouth": ("body", False, True, True, False, False),
    "body_day7": ("body", True, True, True, False, True),
    "body_juvenile": ("body", True, True, True, True, True),
    "unrelated": ("other", False, False, False, False, False),
}


def test_statement_classification_synthetic_cases():
    _, rel = MO.load_zfa()
    cs = MO.classify_statements(_synthetic_statements(), MO.zfa_spine_entities(rel), _stages())
    fl = MO.statement_flags(cs)
    for i, case in enumerate(cs["case"]):
        exp = EXPECTED_FLAGS[case]
        got = (cs["entity_class"].iloc[i], *(bool(fl[c].iloc[i]) for c in MO.ZF_LABELS))
        assert got == exp, case


def test_fish_evidence_class_synthetic():
    fc = pd.DataFrame({"fish_id": ["F1", "F1", "F2", "F2", "F3", "F4", "F5", "F6"],
                       "affector_id": ["ZDB-ALT-1", "ZDB-ALT-2", "ZDB-ALT-3", "ZDB-MRPHLNO-1", "ZDB-CRISPR-9",
                                       "ZDB-TALEN-2", None, "ZDB-MRPHLNO-7"]})          # SYNTHETIC
    out = MO.fish_evidence_class(fc).to_dict()
    assert out == {"F1": "stable_mutant", "F2": "knockdown_or_f0", "F3": "knockdown_or_f0",
                   "F4": "knockdown_or_f0", "F5": "other", "F6": "knockdown_or_f0"}


def test_zfish_gene_labels_synthetic_bruteforce():
    _, rel = MO.load_zfa()
    st_ = _synthetic_statements()
    st_ = pd.concat([st_, st_.iloc[[0, 1]]], ignore_index=True)           # duplicated statements count once
    cs = MO.classify_statements(st_, MO.zfa_spine_entities(rel), _stages())
    fish = pd.Series({f"F{i}": "stable_mutant" for i in range(1, 16)})
    fish["F3"] = "knockdown_or_f0"                                        # SYNTHETIC: g3 is a morphant only
    stable = MO.zfish_gene_labels(cs, fish, stable_only=True).set_index("zfin_id")
    allf = MO.zfish_gene_labels(cs, fish, stable_only=False).set_index("zfin_id")
    assert "g3" not in stable.index and allf.loc["g3", "strict"]
    assert "F16" not in fish.index
    for tab, keep in ((stable, lambda f: fish.get(f) == "stable_mutant"), (allf, lambda f: True)):
        brute = {}
        for r in cs.to_dict("records"):
            if not keep(r["fish_id"]):
                continue
            b = brute.setdefault(r["gene_id"], {"keys": set(), "strict": False, "broad": False})
            b["keys"].add(tuple("" if (isinstance(r[k], float) and math.isnan(r[k])) or r[k] is None else r[k]
                                for k in MO.STATEMENT_KEY))
            exp = EXPECTED_FLAGS[r["case"]]
            b["strict"] |= exp[1]
            b["broad"] |= exp[2]
        assert set(tab.index) == set(brute)
        for g, b in brute.items():
            assert tab.loc[g, "n_annotations"] == len(b["keys"]), g
            assert bool(tab.loc[g, "strict"]) == b["strict"] and bool(tab.loc[g, "broad"]) == b["broad"], g
    assert stable.loc["g1", "strict_terms"] == f"{MO.ZFA_VERTEBRAL_COLUMN}|PATO:0000406"
    assert stable.loc["g2", "strict_terms"] == ""
    empty = MO.zfish_gene_labels(cs, pd.Series({"F1": "other"}), stable_only=True)
    assert empty.empty and "strict" in empty.columns


# ======================================================================================== orthology aggregation
def test_to_human_synthetic_rules():
    pairs = pd.DataFrame({"mid": ["a", "b", "c", "c", "d", "e"],
                          "hgnc_id": ["HGNC:1", "HGNC:1", "HGNC:2", "HGNC:3", "HGNC:4", "HGNC:5"]})   # SYNTHETIC
    lab = pd.DataFrame({"mid": ["a", "b", "c", "d"], "characterised": [True, True, True, True],
                        "spine": [False, True, True, False], "n": [2, 5, 7, 1],
                        "terms": ["", "T1|T2", "T2", ""]})
    out = MO.to_human(lab, pairs, "mid", ["characterised", "spine"], ["n"], ["terms"]).set_index("hgnc_id")
    assert out["spine"].to_dict() == {"HGNC:1": True, "HGNC:2": True, "HGNC:3": True, "HGNC:4": False,
                                      "HGNC:5": False}
    assert not out.loc["HGNC:5", "characterised"] and out.loc["HGNC:4", "characterised"]
    assert out["n"].to_dict() == {"HGNC:1": 7, "HGNC:2": 7, "HGNC:3": 7, "HGNC:4": 1, "HGNC:5": 0}
    assert out["n_orthologues"].to_dict() == {"HGNC:1": 2, "HGNC:2": 1, "HGNC:3": 1, "HGNC:4": 1, "HGNC:5": 1}
    assert out["one_to_one"].to_dict() == {"HGNC:1": False, "HGNC:2": False, "HGNC:3": False, "HGNC:4": True,
                                           "HGNC:5": True}
    assert out.loc["HGNC:1", "terms"] == "T1|T2" and out.loc["HGNC:1", "orthologue_ids"] == "a|b"


def test_to_human_matches_bruteforce_on_random_input():
    rng = np.random.default_rng(SEED)                                        # SYNTHETIC random orthology
    pairs = pd.DataFrame({"mid": [f"m{i}" for i in rng.integers(0, 120, 400)],
                          "hgnc_id": [f"HGNC:{i}" for i in rng.integers(1, 150, 400)]}).drop_duplicates()
    mids = sorted(set(pairs["mid"]))[:90]
    lab = pd.DataFrame({"mid": mids, "characterised": True, "spine": rng.random(len(mids)) < 0.2,
                        "n": rng.integers(1, 50, len(mids))})
    out = MO.to_human(lab, pairs, "mid", ["characterised", "spine"], ["n"], []).set_index("hgnc_id")
    L = lab.set_index("mid")
    n_h = pairs.groupby("mid")["hgnc_id"].nunique()
    for h, grp in pairs.groupby("hgnc_id"):
        ms = list(grp["mid"])
        assert out.loc[h, "characterised"] == any(m in L.index for m in ms)
        assert out.loc[h, "spine"] == any(m in L.index and L.loc[m, "spine"] for m in ms)
        assert out.loc[h, "n"] == sum(int(L.loc[m, "n"]) for m in ms if m in L.index)
        assert out.loc[h, "one_to_one"] == (len(ms) == 1 and n_h[ms[0]] == 1)
    assert len(out) == pairs["hgnc_id"].nunique()


# ======================================================================================================= statistics
def test_wilson_matches_statsmodels_and_edge_cases():
    from statsmodels.stats.proportion import proportion_confint
    for k, n in ((0, 10), (3, 10), (10, 10), (22, 195), (56, 225), (1, 1)):
        lo, hi = M17.wilson(k, n)
        elo, ehi = proportion_confint(k, n, alpha=0.05, method="wilson")
        assert lo == pytest.approx(elo, abs=1e-9) and hi == pytest.approx(ehi, abs=1e-9)
        assert 0 <= lo <= k / n + 1e-12 and k / n - 1e-12 <= hi <= 1
    assert all(math.isnan(v) for v in M17.wilson(0, 0))


def test_one_sided_p_and_kappa():
    assert M17.one_sided_p(0.04, 0.3) == pytest.approx(0.02)
    assert M17.one_sided_p(0.04, -0.3) == pytest.approx(0.98)
    for p in (0.001, 0.2, 1.0):
        assert M17.one_sided_p(p, 1.0) + M17.one_sided_p(p, -1.0) == pytest.approx(1.0)
    from sklearn.metrics import cohen_kappa_score
    rng = np.random.default_rng(SEED)                                        # SYNTHETIC labels
    a, b = rng.random(300) < 0.3, rng.random(300) < 0.4
    assert M17.cohen_kappa(a, b) == pytest.approx(cohen_kappa_score(a, b), abs=1e-12)
    assert M17.cohen_kappa(a, a) == pytest.approx(1.0)
    assert math.isnan(M17.cohen_kappa(np.array([], bool), np.array([], bool)))


def _synthetic_frame(n=260, seed=SEED, k_pos=None):
    """SYNTHETIC analysis frame with the columns M0.design needs."""
    rng = np.random.default_rng(seed)
    y = (rng.random(n) < 0.55).astype(float)
    x = rng.random(n) < (0.15 + 0.15 * y)
    if k_pos is not None:
        x = np.zeros(n, bool)
        x[:k_pos] = True
    return pd.DataFrame({"hgnc_id": [f"HGNC:{i}" for i in range(1, n + 1)], "y": y, "lab": x,
                         "cds_length": rng.integers(300, 9000, n), "LOEUF": rng.uniform(0.05, 1.9, n),
                         "pubmed_count": rng.integers(0, 2000, n), "gtex_tau": rng.uniform(0.1, 1.0, n),
                         "cnt": rng.integers(0, 300, n)})


def _bfgs_firth(X, y):
    def npll(b):
        pi = expit(X @ b)
        return -(np.sum(y * np.log(pi) + (1 - y) * np.log(1 - pi))
                 + 0.5 * np.linalg.slogdet((X.T * (pi * (1 - pi))) @ X)[1])
    full = optimize.minimize(npll, np.zeros(X.shape[1]), method="BFGS", options={"gtol": 1e-10})
    null = optimize.minimize(lambda b0: npll(np.append(b0, 0.0)), np.zeros(X.shape[1] - 1), method="BFGS",
                             options={"gtol": 1e-10})
    return float(np.exp(full.x[-1])), float(st.chi2.sf(max(0.0, 2 * (null.fun - full.fun)), 1))


def test_contrast_unadjusted_equals_closed_form_and_adjusted_equals_bruteforce():
    f = _synthetic_frame()
    rows = {r["model"]: r for r in M17.contrast(f, "lab", "T", "test", "SYNTHETIC", "none", ["cnt"])}
    assert set(rows) == {"unadjusted", "adjusted", "adjusted_plus_intensity"}
    u = rows["unadjusted"]
    k1, n1, k0, n0 = u["n_label1_intersection"], u["n_intersection"], u["n_label1_amc_only"], u["n_amc_only"]
    assert n1 + n0 == len(f) == u["n"] and k1 == int((f["lab"] & (f["y"] == 1)).sum())
    closed = ((k1 + 0.5) / (n1 - k1 + 0.5)) / ((k0 + 0.5) / (n0 - k0 + 0.5))
    assert u["odds_ratio"] == pytest.approx(closed, rel=1e-6)
    assert u["p_two_sided"] == pytest.approx(float(FX.firth_2x2_plrt(k1, n1, k0, n0)), rel=1e-6)
    d = M0.design(f)
    X = d[["const"] + M0.COVARS].assign(x=d["lab"].astype(float)).to_numpy(float)
    orr, p = _bfgs_firth(X, d["y"].to_numpy(float))
    a = rows["adjusted"]
    assert a["odds_ratio"] == pytest.approx(orr, rel=1e-5) and a["p_two_sided"] == pytest.approx(p, rel=1e-4)
    assert a["ci95_low"] < a["odds_ratio"] < a["ci95_high"]
    assert a["p_one_sided"] == pytest.approx(M17.one_sided_p(a["p_two_sided"], a["beta"]))
    assert rows["adjusted_plus_intensity"]["covariates"].endswith("z_log_cnt")


def test_contrast_invariant_to_covariate_units_and_drops_incomplete_cases():
    f = _synthetic_frame()
    g = f.copy()
    g["cds_length"] = g["cds_length"] * 3                      # log scale shift
    g["gtex_tau"] = g["gtex_tau"] * 10 + 2                     # affine change
    a = [r for r in M17.contrast(f, "lab", "T", "test", "SYNTHETIC", "none") if r["model"] == "adjusted"][0]
    b = [r for r in M17.contrast(g, "lab", "T", "test", "SYNTHETIC", "none") if r["model"] == "adjusted"][0]
    assert b["odds_ratio"] == pytest.approx(a["odds_ratio"], rel=1e-7)
    assert b["p_two_sided"] == pytest.approx(a["p_two_sided"], rel=1e-6)
    h = f.copy()
    h["LOEUF"] = h["LOEUF"].astype(float)
    h.loc[h.index[:7], "LOEUF"] = np.nan
    c = M17.contrast(h, "lab", "T", "test", "SYNTHETIC", "none")[0]
    assert c["n"] == len(f) - 7 and c["n_dropped_incomplete_covariates"] == 7


def test_contrast_minimum_size_rule_gives_counts_only():
    few = M17.contrast(_synthetic_frame(k_pos=M17.MIN_LABEL - 1), "lab", "T", "test", "SYNTHETIC", "none")
    for r in few:
        assert r["assessable"] is False and "genes with the label" in r["reason_not_assessable"]
        assert all(math.isnan(r[k]) for k in ("odds_ratio", "ci95_low", "ci95_high", "p_two_sided", "p_one_sided"))
        assert r["n_label1"] == M17.MIN_LABEL - 1
    ok = M17.contrast(_synthetic_frame(k_pos=M17.MIN_LABEL), "lab", "T", "test", "SYNTHETIC", "none")
    assert all(r["assessable"] for r in ok)
    small = _synthetic_frame(n=70)
    small["y"] = 0.0
    small.loc[small.index[:M17.MIN_GROUP - 1], "y"] = 1.0
    small["lab"] = np.arange(70) % 2 == 0
    r = M17.contrast(small, "lab", "T", "test", "SYNTHETIC", "none")[0]
    assert r["assessable"] is False and "partition group" in r["reason_not_assessable"]
    allpos = _synthetic_frame(k_pos=255)
    r = M17.contrast(allpos, "lab", "T", "test", "SYNTHETIC", "none")[0]
    assert r["assessable"] is False and "without the label" in r["reason_not_assessable"]


def test_pub_bins_and_group_table_synthetic():
    s = pd.Series(np.arange(1000))
    b = M17.pub_bins(s)
    assert b.min() == 0 and b.max() == 9 and (np.diff(b.to_numpy()) >= 0).all()
    assert b.value_counts().between(99, 101).all() and b.nunique() == 10
    lab = pd.DataFrame({"group": ["intersection"] * 4 + ["amc_only"] * 3 + ["scoliosis_only"] * 2 + ["background"] * 5,
                        "ch": [True, True, True, False, True, False, False, True, True, True, True, True, True, False],
                        "x": [True, False, True, True, False, True, False, False, True, False, False, True, False,
                              True]})                                           # SYNTHETIC
    gt = M17.group_table(lab, [("L", "ch", "x")]).set_index("group")
    assert gt["n_genes"].to_dict() == {"intersection": 4, "amc_only": 3, "scoliosis_only": 2, "background": 5}
    assert gt["n_characterised"].to_dict() == {"intersection": 3, "amc_only": 1, "scoliosis_only": 2,
                                               "background": 4}
    assert gt["n_label1"].to_dict() == {"intersection": 2, "amc_only": 0, "scoliosis_only": 1, "background": 1}


def test_random_background_matches_exact_hypergeometric_and_gene_level_draws():
    rng = np.random.default_rng(SEED)                                           # SYNTHETIC universe
    n_bg, n_grp = 3000, 120
    lab = pd.DataFrame({"group": ["background"] * n_bg + ["intersection"] * n_grp + ["amc_only"] * 40
                                 + ["scoliosis_only"] * 60,
                        "ch": True, "pubmed_count": rng.integers(0, 500, n_bg + n_grp + 100)})
    lab["x"] = rng.random(len(lab)) < np.where(lab["group"] == "background", 0.05, 0.12)
    out = M17.random_background(lab, [("L", "ch", "x")], np.random.default_rng(SEED), n_draws=20000)
    again = M17.random_background(lab, [("L", "ch", "x")], np.random.default_rng(SEED), n_draws=20000)
    pd.testing.assert_frame_equal(out, again)                                   # deterministic given the seed
    r = out[(out["group"] == "intersection") & (out["matching"] == "none")].iloc[0]
    G = int(lab.loc[lab["group"] == "background", "x"].sum())
    assert r["n_background_label1"] == G and r["n_group_characterised"] == n_grp
    assert r["null_mean"] == pytest.approx(n_grp * G / n_bg, abs=0.1)
    exact = st.hypergeom.sf(r["observed_label1"] - 1, n_bg, G, n_grp)
    assert r["p_upper_empirical"] == pytest.approx(exact, abs=4 * math.sqrt(exact * (1 - exact) / 20000) + 1e-4)
    flags = lab.loc[lab["group"] == "background", "x"].to_numpy()
    brute = np.array([flags[rng.choice(n_bg, n_grp, replace=False)].sum() for _ in range(4000)])   # gene-level draws
    assert brute.mean() == pytest.approx(r["null_mean"], abs=0.15)
    assert brute.std() == pytest.approx(math.sqrt(st.hypergeom.var(n_bg, G, n_grp)), rel=0.08)
    m = out[(out["group"] == "intersection") & (out["matching"] == "publication_decile")].iloc[0]
    assert 0 < m["p_upper_empirical"] <= 1 and m["null_p2_5"] <= m["null_mean"] <= m["null_p97_5"]


# ========================================================================================= runner on the real cache
def test_runner_is_offline_and_byte_reproducible(run_offline):
    _, h1, h2 = run_offline
    assert h1 == h2
    assert sorted(p.name for p in OUT.iterdir() if not p.name.startswith(".")) == sorted(RESULT_FILES)
    assert str(M17.LABELS_FILE.relative_to(REPO_ROOT)) in h1


def test_primary_record_schema_and_internal_consistency(res):
    p = json.loads((OUT / "m17_primary_test.json").read_text())
    assert all(k in p for k in PRIMARY_KEYS)
    assert p["step"] == "M17" and p["covariate_adjusted"] is True and isinstance(p["caveats"], list) and p["caveats"]
    assert p["outcome"] in ("supported", "not supported", "not assessable")
    assert p["design_logged_utc"] == M17.DESIGN_LOGGED_UTC
    g = p["n_by_group"]
    assert p["n_total"] == g["intersection"]["n"] + g["amc_only"]["n"]
    assert g["intersection"]["with_spine_curvature_label"] <= g["intersection"]["n"]
    if p["outcome"] == "not assessable":
        assert p["p_value"] is None and p["effect"] is None and p["reason_if_not_assessable"]
    else:
        assert 0 <= p["p_value"] <= 1 and p["ci95"][0] <= p["effect"] <= p["ci95"][1]
        rule = "supported" if (p["p_value"] < 0.05 and p["effect"] > 1) else "not supported"
        assert p["outcome"] == rule and p["reason_if_not_assessable"] == ""
        beta_sign = 1.0 if p["effect"] > 1 else -1.0
        assert p["p_value"] == pytest.approx(M17.one_sided_p(p["p_value_two_sided"], beta_sign))
    assert any("not independent" in c for c in p["caveats"])


def test_primary_matches_contrast_table_and_independent_refit(res):
    con = pd.read_csv(OUT / "contrasts.csv")
    row = con[(con["analysis"] == "P") & (con["model"] == "adjusted")]
    assert len(row) == 1 and row["role"].iloc[0] == "primary"
    assert (con["role"] == "primary").sum() == 1                                # exactly one primary test
    row = row.iloc[0]
    p = json.loads((OUT / "m17_primary_test.json").read_text())
    assert p["n_total"] == row["n"]
    amc = pd.read_csv(OUT / "amc_gene_labels.csv")
    cov = pd.read_parquet(PROCESSED / "gene_covariates.parquet")
    d = cov.merge(amc[["hgnc_id", "any_characterised", "any_spine", "in_primary_analysis_set"]], on="hgnc_id",
                  validate="one_to_one")
    d = M0.design(d[d["any_characterised"]])
    assert set(d["hgnc_id"]) == set(amc.loc[amc["in_primary_analysis_set"], "hgnc_id"]) and len(d) == row["n"]
    y = d["in_S"].to_numpy(float)
    x = d["any_spine"].to_numpy(float)
    assert int(x.sum()) == row["n_label1"] and int((x * y).sum()) == row["n_label1_intersection"]
    if bool(row["assessable"]):
        X = d[["const"] + M0.COVARS].assign(x=x).to_numpy(float)
        orr, pv = _bfgs_firth(X, y)
        assert row["odds_ratio"] == pytest.approx(orr, rel=1e-5) and row["p_two_sided"] == pytest.approx(pv, rel=1e-4)
        assert p["effect"] == pytest.approx(row["odds_ratio"]) and p["p_value"] == pytest.approx(row["p_one_sided"])


def test_contrast_table_invariants(res):
    con = pd.read_csv(OUT / "contrasts.csv")
    assert set(con["model"]) <= {"unadjusted", "adjusted", "adjusted_plus_intensity"}
    assert (con["n"] == con["n_intersection"] + con["n_amc_only"]).all()
    assert (con["n_label1"] == con["n_label1_intersection"] + con["n_label1_amc_only"]).all()
    assert (con["n_label1_intersection"] <= con["n_intersection"]).all()
    est = ["odds_ratio", "ci95_low", "ci95_high", "p_two_sided", "p_one_sided"]
    na = con[~con["assessable"]]
    assert na[est].isna().all().all() and na["reason_not_assessable"].notna().all()
    ok = con[con["assessable"]]
    assert (ok["n_label1"] >= M17.MIN_LABEL).all() and ((ok["n"] - ok["n_label1"]) >= M17.MIN_LABEL).all()
    assert (ok[["n_intersection", "n_amc_only"]].min(axis=1) >= M17.MIN_GROUP).all()
    assert ((ok["ci95_low"] <= ok["odds_ratio"]) & (ok["odds_ratio"] <= ok["ci95_high"])).all()
    assert ok["p_two_sided"].between(0, 1).all() and ok["p_one_sided"].between(0, 1).all()
    one = np.where(ok["beta"] > 0, ok["p_two_sided"] / 2, 1 - ok["p_two_sided"] / 2)
    assert np.allclose(ok["p_one_sided"], one)
    u = ok[ok["model"] == "unadjusted"]
    k1, n1, k0, n0 = (u[c].to_numpy(float) for c in ("n_label1_intersection", "n_intersection",
                                                      "n_label1_amc_only", "n_amc_only"))
    closed = ((k1 + 0.5) / (n1 - k1 + 0.5)) / ((k0 + 0.5) / (n0 - k0 + 0.5))
    assert np.allclose(u["odds_ratio"], closed, rtol=1e-6)
    # every analysis of the design is present; all three models of an analysis share the same analysis set
    assert {"P", "S1", "S2", "S2b", "S2c-72h", "S2c-720h", "S2c-vertebral", "S3", "S4-zfish", "S4-union",
            "S7-union", "S7-mouse", "S7-zfish", "S10-mouse", "S10-union"} <= set(con["analysis"])
    assert (con.groupby("analysis")["n"].nunique() == 1).all()


def test_label_table_schema_and_invariants(res):
    lab = pd.read_parquet(M17.LABELS_FILE)
    assert lab["hgnc_id"].is_unique and lab["hgnc_id"].str.fullmatch(r"HGNC:\d+").all()
    assert not {"partition", "in_A", "in_S", "group"} & set(lab.columns)       # no list membership in the reusable table
    lists = pd.read_parquet(PROCESSED / "harmonized_gene_sets.parquet")
    assert set(lists["hgnc_id"]) <= set(lab["hgnc_id"]) and len(lists) == 1116
    for sp in ("mouse", "zfish"):
        for c in (f"{sp}_characterised", f"{sp}_n_annotations", f"{sp}_n_orthologues", f"{sp}_one_to_one"):
            assert c in lab.columns
        assert ((lab[f"{sp}_n_annotations"] > 0) == lab[f"{sp}_characterised"]).all()
        assert (lab.loc[lab[f"{sp}_characterised"], f"{sp}_n_orthologues"] > 0).all()
    assert (lab["mouse_spine"] <= lab["mouse_characterised"]).all()
    assert (lab["mouse_spine_pmid"] <= lab["mouse_spine"]).all()
    assert (lab["mouse_characterised_pmid"] <= lab["mouse_characterised"]).all()
    assert (lab["impc_spine"] <= lab["impc_xray_done"]).all()
    assert ((lab["mouse_spine_terms"] != "") == lab["mouse_spine"]).all()
    assert ((lab["zfish_spine_terms"] != "") == lab["zfish_spine_strict"]).all()
    terms = set(t for v in lab["mouse_spine_terms"] for t in v.split("|") if t)
    assert terms <= set(MO.MP_SPINE_EXPECTED)
    # nested zebrafish definitions (gene level)
    assert (lab["zfish_spine_strict_720h"] <= lab["zfish_spine_strict"]).all()
    assert (lab["zfish_spine_strict"] <= lab["zfish_spine_strict_72h"]).all()
    assert (lab["zfish_spine_strict_72h"] <= lab["zfish_spine_broad"]).all()
    assert (lab["zfish_spine_vertebral_only"] <= lab["zfish_spine_strict"]).all()
    assert (lab["zfish_spine_broad"] <= lab["zfish_characterised"]).all()
    # morphant-inclusive evidence can only add
    assert (lab["zfish_characterised"] <= lab["zfish_all_characterised"]).all()
    assert (lab["zfish_spine_strict"] <= lab["zfish_all_spine_strict"]).all()
    assert (lab["zfish_n_annotations"] <= lab["zfish_all_n_annotations"]).all()
    # union label identity
    assert (lab["any_characterised"] == (lab["mouse_characterised"] | lab["zfish_characterised"])).all()
    assert (lab["any_spine"] == (lab["mouse_spine"] | lab["zfish_spine_strict"])).all()
    assert (lab["any_spine"] <= lab["any_characterised"]).all()


def test_mouse_labels_match_naive_reparse_of_raw_file(res):
    """Brute force: recompute mouse labels for 300 randomly chosen genes with the csv module and plain loops."""
    lab = pd.read_parquet(M17.LABELS_FILE).set_index("hgnc_id")
    spine = set(MO.MP_SPINE_EXPECTED)
    by_marker = {}
    with open(MO.path("mgi/MGI_GenePheno.rpt"), encoding="utf-8", errors="replace", newline="") as fh:
        for row in csv.reader(fh, delimiter="\t", quoting=csv.QUOTE_NONE):
            for marker in row[6].split("|"):
                by_marker.setdefault(marker.strip(), set()).add((row[7], row[4]))
    h2m = {}
    with open(MO.path("mgi/HGNC_AllianceHomology.rpt"), encoding="utf-8", errors="replace", newline="") as fh:
        rd = csv.reader(fh, delimiter="\t", quoting=csv.QUOTE_NONE)
        head = next(rd)
        i_m, i_h = head.index("MGI Accession ID"), head.index("HGNC ID")
        for row in rd:
            if len(row) > i_h and row[i_h].strip():
                for h in row[i_h].split("|"):
                    h2m.setdefault(h.strip(), set()).add(row[i_m])
    rng = np.random.default_rng(SEED)
    pick = rng.choice(lab.index.to_numpy(), 300, replace=False)
    for h in pick:
        ann = set().union(*(by_marker.get(m, set()) for m in h2m.get(h, set()))) if h in h2m else set()
        pairs = [a for m in h2m.get(h, set()) for a in by_marker.get(m, set())]
        assert bool(lab.loc[h, "mouse_characterised"]) == (len(ann) > 0), h
        assert int(lab.loc[h, "mouse_n_annotations"]) == len(pairs), h
        assert bool(lab.loc[h, "mouse_spine"]) == any(mp in spine for _, mp in ann), h
        assert int(lab.loc[h, "mouse_n_orthologues"]) == len(h2m.get(h, set())), h


def test_zebrafish_labels_match_naive_reparse_of_raw_files(res):
    """Brute force: recompute the zebrafish strict / broad labels for every characterised gene of a random sample of
    400 human genes with plain loops over the raw ZFIN files."""
    lab = pd.read_parquet(M17.LABELS_FILE).set_index("hgnc_id")
    stage_begin = {}
    with open(MO.path("zfin/stage_ontology.txt"), encoding="utf-8") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            stage_begin[f[0]] = float(f[3])
    isa, isa_part = {}, {}
    with open(MO.path("zfin/anatomy_relationship.txt"), encoding="utf-8") as fh:
        for line in fh:
            par, chi, rel = line.rstrip("\n").split("\t")
            if rel == "is_a":
                isa.setdefault(par, []).append(chi)
            if rel in ("is_a", "part of"):
                isa_part.setdefault(par, []).append(chi)
    g1 = nx.DiGraph([(p, c) for p, cs in isa.items() for c in cs])
    g2 = nx.DiGraph([(p, c) for p, cs in isa_part.items() for c in cs])
    vert = {"ZFA:0001559", "ZFA:0001189", "ZFA:0000126"} | nx.descendants(g1, "ZFA:0001189") \
        | nx.descendants(g1, "ZFA:0000126")
    noto = {"ZFA:0000135"} | nx.descendants(g2, "ZFA:0000135")
    body = {"ZFA:0001094", "ZFA:0000092", "ZFA:0001115", "ZFA:0001117"}
    fish_aff = {}
    with open(MO.path("zfin/fish_components_fish.txt"), encoding="utf-8") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            fish_aff.setdefault(f[0], set()).add(f[4][:8])
    stable = {k for k, v in fish_aff.items() if v == {"ZDB-ALT-"}}
    h2z = {}
    with open(MO.path("zfin/human_orthos.txt"), encoding="utf-8") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[7].strip().isdigit():
                h2z.setdefault("HGNC:" + f[7].strip(), set()).add(f[0])
    gene = {}
    with open(MO.path("zfin/phenoGeneCleanData_fish.txt"), encoding="utf-8") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[18] not in stable:
                continue
            g = gene.setdefault(f[2], {"strict": False, "broad": False})
            if f[9] not in MO.PATO_CURVATURE or f[11] != "abnormal":
                continue
            sup, sub = f[7], f[3]
            spine_type = sup in vert or sub in vert or sup in noto or sub in noto
            body_type = (not spine_type) and sup in body and (sub == "" or sub.startswith("BSPO:")
                                                              or sub == "ZFA:0000092")
            known = f[20] != MO.STAGE_UNKNOWN and f[21] != MO.STAGE_UNKNOWN
            late = known and stage_begin[f[21]] >= 168.0
            g["strict"] |= spine_type or (body_type and late)
            g["broad"] |= spine_type or body_type
    rng = np.random.default_rng(SEED)
    pick = rng.choice(lab.index.to_numpy(), 400, replace=False)
    n_char = 0
    for h in list(pick) + [x for x in lab.index[lab["zfish_spine_strict"]][:150]]:
        zs = [z for z in h2z.get(h, set()) if z in gene]
        assert bool(lab.loc[h, "zfish_characterised"]) == (len(zs) > 0), h
        assert bool(lab.loc[h, "zfish_spine_strict"]) == any(gene[z]["strict"] for z in zs), h
        assert bool(lab.loc[h, "zfish_spine_broad"]) == any(gene[z]["broad"] for z in zs), h
        n_char += len(zs) > 0
    assert n_char > 0


def test_amc_gene_table_and_group_tables(res):
    amc = pd.read_csv(OUT / "amc_gene_labels.csv")
    assert len(amc) == 441 and amc["hgnc_id"].is_unique
    assert amc["partition"].value_counts().to_dict() == {"amc_sc_intersection": 229, "amc_only": 212}
    lab = pd.read_parquet(M17.LABELS_FILE).set_index("hgnc_id")
    for c in ("mouse_spine", "zfish_spine_strict", "any_spine", "any_characterised", "impc_spine"):
        assert (amc[c].to_numpy() == lab.loc[amc["hgnc_id"], c].to_numpy()).all()
    assert (amc["in_primary_analysis_set"] <= amc["any_characterised"]).all()
    gt = pd.read_csv(OUT / "group_proportions.csv")
    sizes = gt.groupby("group")["n_genes"].first().to_dict()
    assert (sizes["intersection"], sizes["amc_only"], sizes["scoliosis_only"]) == (229, 212, 675)
    assert (gt["n_label1"] <= gt["n_characterised"]).all() and (gt["n_characterised"] <= gt["n_genes"]).all()
    ok = gt[gt["n_characterised"] > 0]
    assert ((ok["wilson95_low"] <= ok["share"] + 1e-12) & (ok["share"] <= ok["wilson95_high"] + 1e-12)).all()
    u = gt[(gt["label"] == "union")].set_index("group")
    assert u.loc["intersection", "n_label1"] == int(amc.loc[amc["partition"] == "amc_sc_intersection",
                                                            "any_spine"].sum())
    rb = pd.read_csv(OUT / "random_background.csv")
    v = rb.dropna(subset=["p_upper_empirical"])
    assert ((v["p_upper_empirical"] > 0) & (v["p_upper_empirical"] <= 1)).all() and (v["n_draws"] == M17.N_DRAWS).all()
    k = v["p_upper_empirical"] * (M17.N_DRAWS + 1)
    assert np.allclose(k, np.round(k))                                          # (1 + count) / (1 + draws)
    tb = pd.read_csv(OUT / "mouse_term_breakdown.csv")
    assert set(tb["mp_id"]) == set(MO.MP_SPINE_EXPECTED) and (tb["n_genes_with_term"] <= tb["n_characterised"]).all()
    ag = pd.read_csv(OUT / "species_agreement.csv")
    assert (ag[["both", "mouse_only", "zebrafish_only", "neither"]].sum(axis=1) == ag["n_characterised_both"]).all()


def test_power_record_recomputed(res):
    pw = json.loads((OUT / "power.json").read_text())
    assert set(pw) == {"P", "S1", "S2"}
    r = pw["P"]
    if r["min_detectable_or_80pct_power"] is not None:
        mdo = FX.minimal_detectable_or(r["n_intersection"], r["n_amc_only"],
                                       r["pooled_label_share_used_as_amc_only_rate"], M17.POWER_GRID)
        assert r["min_detectable_or_80pct_power"] == pytest.approx(mdo)
        below = FX.exact_power_2x2(r["n_intersection"], r["n_amc_only"],
                                   r["pooled_label_share_used_as_amc_only_rate"], mdo - 0.1)[0]
        assert below < 0.80 or mdo == pytest.approx(float(M17.POWER_GRID[0]))
    assert 0 <= r["power_at_or_2"] <= 1


def test_sources_manifest_hashes_and_no_forbidden_hosts(res):
    man = MO.manifest_entries()
    assert set(man) == set(MO.SOURCES) and all(v is not None for v in man.values())
    for name, e in man.items():
        p = MO.path(name)
        assert p.exists(), name
        assert F.sha256_file(p) == e["sha256"] and p.stat().st_size == e["bytes"], name
    for url in MO.SOURCES.values():
        assert "storage.googleapis.com" not in url and url.startswith("https://")
    rec = json.loads((OUT / "term_sets_and_sources.json").read_text())
    assert set(rec["sources"]) == set(MO.SOURCES)
    assert rec["term_sets"]["mouse_spine_mp_terms"] == MO.MP_SPINE_EXPECTED or \
        set(rec["term_sets"]["mouse_spine_mp_terms"]) == set(MO.MP_SPINE_EXPECTED)
    assert rec["term_sets"]["vertebral_period_begin_h"] == 168.0
    side = RAW / "MANIFEST_m17_entries.json"
    assert side.exists() and set(json.loads(side.read_text())) == set(MO.SOURCES)


def test_followup_agreement_table_reads_no_membership_column(res):
    fa = pd.read_csv(OUT / "followup_label_agreement.csv")
    assert set(fa["table"]) == {"m8c2_mouse_labels_amc.csv", "xs_zebrafish_labels.csv"}
    assert set(fa["status"]) <= {"compared", "file not present"}
    c = fa[fa["status"] == "compared"]
    if len(c):
        tot = c[["label_both", "label_only_theirs", "label_only_mine", "label_neither"]].sum(axis=1)
        assert (tot == c["n_compared_labels"]).all()
    src = (REPO_ROOT / "src" / "amc_sc" / "m17.py").read_text()
    body = src[src.index("def followup_agreement"):src.index("# ----", src.index("def followup_agreement"))]
    assert "usecols=need" in body and '"in_A"' not in body.replace("'in_A'", "")


def test_design_is_logged_and_stopping_rule_respected():
    log = (REPO_ROOT / "CHANGELOG_m17.md").read_text()
    assert "2026-11-30T08:07:58Z" in log and "## 1. Binding design" in log and "## 0. Design draft" in log
    assert M17.DESIGN_LOGGED_UTC.startswith("2026-11-30T08:07:58")
    man = MO.manifest_entries()
    first_fetch = min(v["retrieved_utc"] for v in man.values())
    assert M17.DESIGN_DRAFT_UTC < first_fetch                    # the draft design precedes every download
    for mod in ("m17.py", "modelorg.py"):                        # rule R2: no cell-type specificity input is read
        s = (REPO_ROOT / "src" / "amc_sc" / mod).read_text().lower()
        assert "chondrocyte" not in s and "osteoblast" not in s and "m8_" not in s
