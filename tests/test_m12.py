"""M12 gate: submission-level allele classes and the MYH3 3D-separation test.

Tests assert invariants, schemas, numerical correctness against brute force, pre-registration order and
reproducibility.  No test asserts an empirical outcome.  Fixtures marked SYNTHETIC are invented inputs used only
to exercise code; they are never written to results/.
"""
import hashlib
import json
import math
import re

import numpy as np
import pandas as pd
import pytest

from amc_sc import EXTERNAL, PROCESSED, RESULTS, SEED
from amc_sc import clinvar as CV
from amc_sc import clinvar_scv as SC
from amc_sc import fetch as F
from amc_sc import m12 as M12
from amc_sc import structure3d as S3
from amc_sc import uniprot_variants as UV

OUT = RESULTS / "m12"

# ----------------------------------------------------------------------------- SYNTHETIC fixtures
SYNTHETIC_VCV = """<VariationArchive VariationID="999001" VariationName="NM_SYN.1(SYN1):c.1A&gt;T (p.Met1Leu)" Accession="VCV000999001" Version="3" RecordType="classified" DateLastUpdated="2026-01-01">
 <ClassifiedRecord>
  <Classifications><GermlineClassification><ReviewStatus>criteria provided, single submitter</ReviewStatus><Description>Pathogenic</Description></GermlineClassification></Classifications>
  <ClinicalAssertionList>
   <ClinicalAssertion ID="11">
    <ClinVarAccession Accession="SCV0000001" Version="2" SubmitterName="SYNTHETIC lab A"/>
    <RecordStatus>current</RecordStatus>
    <Classification><ReviewStatus>criteria provided, single submitter</ReviewStatus><GermlineClassification>Likely Pathogenic</GermlineClassification><Citation><ID Source="PubMed">111</ID></Citation></Classification>
    <AttributeSet><Attribute Type="ModeOfInheritance">Autosomal recessive inheritance</Attribute></AttributeSet>
    <ObservedInList><ObservedIn>
      <Sample><Origin>germline</Origin><AffectedStatus>yes</AffectedStatus></Sample>
      <ObservedData><Attribute Type="CompoundHeterozygote" integerValue="2"/></ObservedData>
      <ObservedData><Attribute Type="Description">text</Attribute></ObservedData>
      <TraitSet Type="Finding"><Trait Type="Finding"><XRef DB="HP" ID="HP:0002804"/></Trait><Trait Type="Finding"><Name><ElementValue Type="Preferred">Scoliosis</ElementValue></Name></Trait></TraitSet>
    </ObservedIn></ObservedInList>
    <TraitSet Type="Disease"><Trait Type="Disease"><Name><ElementValue Type="Preferred">Some fusion syndrome</ElementValue></Name><XRef DB="OMIM" ID="618469" Type="MIM"/></Trait></TraitSet>
   </ClinicalAssertion>
   <ClinicalAssertion ID="12">
    <ClinVarAccession Accession="SCV0000002" Version="1" SubmitterName="SYNTHETIC lab B"/>
    <RecordStatus>current</RecordStatus>
    <Classification><GermlineClassification>Uncertain significance</GermlineClassification></Classification>
    <ObservedInList><ObservedIn><Sample><Origin>de novo</Origin><AffectedStatus>yes</AffectedStatus></Sample>
      <ObservedData><Attribute Type="SingleHeterozygote" integerValue="1"/></ObservedData></ObservedIn></ObservedInList>
    <TraitSet Type="Disease"><Trait Type="Disease"><Name><ElementValue Type="Preferred">Freeman-Sheldon syndrome</ElementValue></Name></Trait>
      <Trait Type="Disease"><Name><ElementValue Type="Preferred">Sheldon-Hall syndrome</ElementValue></Name></Trait></TraitSet>
   </ClinicalAssertion>
  </ClinicalAssertionList>
  <TraitMappingList>
   <TraitMapping ClinicalAssertionID="12" TraitType="Disease" MappingType="Name" MappingValue="Freeman-Sheldon syndrome" MappingRef="Preferred"><MedGen CUI="C0265224" Name="Freeman-Sheldon syndrome"/></TraitMapping>
   <TraitMapping ClinicalAssertionID="11" TraitType="Finding" MappingType="XRef" MappingValue="HP:0002804" MappingRef="HP"><MedGen CUI="C0003886" Name="Arthrogryposis multiplex congenita"/></TraitMapping>
  </TraitMappingList>
 </ClassifiedRecord>
</VariationArchive>"""


@pytest.fixture(scope="module")
def synthetic_rec():
    """SYNTHETIC ClinVar VCV record (invented identifiers) in the real XML layout."""
    return SC.parse_vcv(SYNTHETIC_VCV)


@pytest.fixture(scope="module")
def synthetic_points():
    """SYNTHETIC residue positions on a line with two labels and a random 3D embedding."""
    rng = np.random.default_rng(5)
    pos = np.sort(rng.choice(np.arange(1, 900), size=16, replace=False))
    xyz = rng.normal(size=(16, 3)) * 20
    D = np.sqrt(((xyz[:, None] - xyz[None]) ** 2).sum(-1))
    np.fill_diagonal(D, np.nan)
    y = np.array([1] * 7 + [0] * 9)
    return pos, y, D


@pytest.fixture(scope="module")
def ctx():
    return M12.load_context()


@pytest.fixture(scope="module")
def result():
    """One full run of the runner on the cached real data."""
    return M12.run()


# ----------------------------------------------------------------------------- identifiers and class lists
def test_norm_xref():
    assert SC.norm_xref("OMIM", "178110", "MIM") == "OMIM:178110"
    assert SC.norm_xref("OMIM", "178110") == "OMIM:178110"
    assert SC.norm_xref("OMIM", "160720.0001", "Allelic variant") is None
    assert SC.norm_xref("OMIM", "PS108120") is None
    assert SC.norm_xref("Orphanet", "ORPHA2053") == "ORPHA:2053" == SC.norm_xref("Orphanet", "2053")
    assert SC.norm_xref("MedGen", "C1867440", "CUI") == "MedGen:C1867440"
    assert SC.norm_xref("MONDO", "MONDO:0008338") == "MONDO:0008338"
    assert SC.norm_xref("HP", "HP:0002650") == "HP:0002650" == SC.norm_xref("Human Phenotype Ontology", "HP:0002650")
    assert SC.norm_xref("dbSNP", "1") is None and SC.norm_xref(None, "1") is None and SC.norm_xref("OMIM", "") is None


def test_class_lists_are_disjoint_and_da8_is_fusion():
    assert not (SC.FUSION_IDS & SC.DA_IDS) and not (SC.FUSION_NAMES & SC.DA_NAMES)
    assert not (SC.FUSION_IDS & SC.DA_GROUP_IDS) and not (SC.DA_IDS & SC.DA_GROUP_IDS)
    assert not (SC.PIEZO2_RECESSIVE_IDS & SC.PIEZO2_DOMINANT_IDS)
    assert SC.FUSION_IDS_DOMINANT < SC.FUSION_IDS_CPSFS < SC.FUSION_IDS
    assert {"arthrogryposis, distal, type 8", "distal arthrogryposis type 8"} <= SC.FUSION_NAMES
    assert not any("type 8" in n for n in SC.DA_NAMES)
    assert all(n == n.lower().strip() for n in SC.FUSION_NAMES | SC.DA_NAMES | SC.DA_GROUP_NAMES)


def test_class_identifiers_occur_together_in_clinvar(ctx):
    """Every identifier of a class list is one ClinVar itself lists for a condition (cached variant_summary extract),
    and identifiers of one ClinVar condition group never fall into both MYH3 classes."""
    groups = set()
    for s in pd.unique(ctx["raw"]["PhenotypeIDS"]):
        for g in re.split(r"[|;]", s):
            ids = {SC.norm_xref(*x.strip().split(":", 1)) for x in g.split(",") if ":" in x} - {None}
            groups.add(frozenset(ids))
    seen = set().union(*groups)
    for ident in SC.FUSION_IDS | SC.DA_IDS | SC.DA_GROUP_IDS | SC.PIEZO2_RECESSIVE_IDS | SC.PIEZO2_DOMINANT_IDS:
        assert ident in seen, ident
    for g in groups:
        assert not (g & SC.FUSION_IDS and g & SC.DA_IDS)
        assert not (g & SC.PIEZO2_RECESSIVE_IDS and g & SC.PIEZO2_DOMINANT_IDS)
    # the MedGen concept of each OMIM entity of the lists is in the same list as the OMIM number
    for cui, ids in ctx["xmap"].items():
        for lst in (SC.FUSION_IDS, SC.DA_IDS, SC.PIEZO2_RECESSIVE_IDS, SC.PIEZO2_DOMINANT_IDS):
            if cui in lst:
                assert {i for i in ids if i.startswith("OMIM:")} <= lst


def test_medgen_xref_map_synthetic():
    raw = pd.DataFrame({"PhenotypeIDS": [   # SYNTHETIC rows in the variant_summary layout
        "MONDO:MONDO:0000001,MedGen:C0000001,OMIM:100001,Orphanet:11|MedGen:C0000002;MedGen:C0000003,OMIM:PS100",
        "na", "MedGen:C0000001,Human Phenotype Ontology:HP:0000001"]})
    m = SC.medgen_xref_map(raw)
    assert m["MedGen:C0000001"] == {"MONDO:0000001", "MedGen:C0000001", "OMIM:100001", "ORPHA:11", "HP:0000001"}
    assert m["MedGen:C0000002"] == {"MedGen:C0000002"} and m["MedGen:C0000003"] == {"MedGen:C0000003"}


# ----------------------------------------------------------------------------- VCV parsing (SYNTHETIC record)
def test_parse_vcv_synthetic(synthetic_rec):
    r = synthetic_rec
    assert (r["variation_id"], r["version"], r["aggregate_classification"]) == (999001, 3, "Pathogenic")
    a, b = r["scvs"]
    assert a["scv"] == "SCV0000001" and a["classification"] == "Likely Pathogenic" and a["record_status"] == "current"
    assert a["mode_of_inheritance"] == ["Autosomal recessive inheritance"] and a["pmids"] == ["111"]
    assert a["traits"][0]["ids"] == ["OMIM:618469"]
    assert a["observations"][0]["zygosity"] == {"CompoundHeterozygote": 2} and a["observations"][0]["origin"] == "germline"
    assert b["observations"][0]["zygosity"] == {"SingleHeterozygote": 1} and b["traits"][0]["ids"] == []
    assert [m["cui"] for m in b["trait_mappings"]] == ["MedGen:C0265224"]
    assert a["trait_mappings"][0]["trait_type"] == "Finding"


def test_scv_conditions_and_class_flags(synthetic_rec):
    a, b = synthetic_rec["scvs"]
    xmap = {"MedGen:C0265224": frozenset({"MedGen:C0265224", "OMIM:193700"})}
    ca, cb = SC.scv_conditions(a, xmap), SC.scv_conditions(b, xmap)
    assert [c["ids"] for c in ca] == [["OMIM:618469"]]                 # the Finding-type mapping is not a condition
    assert cb[0]["ids"] == ["MedGen:C0265224", "OMIM:193700"] and cb[1]["ids"] == []
    assert any(SC.condition_in(c, SC.FUSION_IDS, SC.FUSION_NAMES) for c in ca)
    assert not any(SC.condition_in(c, SC.DA_IDS, SC.DA_NAMES) for c in ca)
    assert SC.condition_in(cb[0], SC.DA_IDS, SC.DA_NAMES)              # by identifier
    assert SC.condition_in(cb[1], SC.DA_IDS, SC.DA_NAMES)              # no identifier at all -> exact name
    # an unmatched Disease mapping still counts as a condition
    b2 = {**b, "trait_mappings": b["trait_mappings"] + [{"trait_type": "Disease", "mapping_type": "Name",
                                                         "mapping_value": "zzz", "cui": "MedGen:C1867440", "name": "x"}]}
    assert any(SC.condition_in(c, SC.FUSION_IDS) for c in SC.scv_conditions(b2, xmap))


def test_name_is_used_only_without_identifier():
    named = {"names": ["Freeman-Sheldon syndrome"], "ids": ["OMIM:999999"]}
    assert not SC.condition_in(named, SC.DA_IDS, SC.DA_NAMES)
    assert SC.condition_in({"names": [" FREEMAN-SHELDON SYNDROME "], "ids": []}, SC.DA_IDS, SC.DA_NAMES)
    assert not SC.condition_in({"names": ["Distal arthrogryposis"], "ids": []}, SC.DA_IDS, SC.DA_NAMES)
    assert SC.condition_in({"names": ["Distal arthrogryposis"], "ids": []}, SC.DA_GROUP_IDS, SC.DA_GROUP_NAMES)
    assert SC.condition_in({"names": ["Distal arthrogryposis type 8"], "ids": []}, SC.FUSION_IDS, SC.FUSION_NAMES)


def test_scv_counting_rules(synthetic_rec):
    a, b = synthetic_rec["scvs"]
    assert SC.scv_counts(a, "pathogenic") and not SC.scv_counts(b, "pathogenic")
    assert SC.scv_counts(b, "not_benign") and SC.scv_counts(b, "any")
    assert not SC.scv_counts({**a, "classification": "Likely benign"}, "not_benign")
    assert not SC.scv_counts({**a, "record_status": "removed"}, "any")
    with pytest.raises(ValueError):
        SC.scv_counts(a, "other")


def test_label_truth_tables():
    f = SC.two_class_label
    assert f([True], [False], "A", "B") == "A" and f([False], [True, False], "A", "B") == "B"
    assert f([True], [True], "A", "B") == "both" and f([False], [False], "A", "B") == "unlabelled"
    u = M12.union_label
    assert u("A", "unlabelled") == "A" == u("unlabelled", "A") == u("A", "A")
    assert u("A", "B") == "both" == u("both", "unlabelled") == u("A", "both")
    assert u("unlabelled", "unlabelled") == "unlabelled" == u("not_defined", float("nan"))
    assert M12.union_many(["unlabelled", "A", "A"]) == "A" and M12.union_many(["A", "B"]) == "both"


def test_hpo_terms_and_phenotype_class(synthetic_rec):
    names = {"scoliosis": "HP:0002650"}
    terms = SC.scv_hpo_terms(synthetic_rec["scvs"][0], names)
    assert terms == {"HP:0002804", "HP:0002650"}                       # identifier + exact-name match
    assert SC.scv_hpo_terms(synthetic_rec["scvs"][1], names) == set()
    scol, contr = {"HP:0002650"}, {"HP:0002804"}
    assert SC.phenotype_term_class([terms], scol, contr) == "scoliosis_recorded"
    assert SC.phenotype_term_class([{"HP:0002804"}, set()], scol, contr) == "contracture_without_scoliosis"
    assert SC.phenotype_term_class([{"HP:0002804"}, {"HP:0002650"}], scol, contr) == "scoliosis_recorded"
    assert SC.phenotype_term_class([set()], scol, contr) == "no_terms" == SC.phenotype_term_class([], scol, contr)


def test_hpo_name_index_and_roots(ctx):
    assert ctx["hpo_names"]["scoliosis"] == "HP:0002650"
    assert ctx["hpo_names"]["vertebral fusion"] == "HP:0002948"
    assert "HP:0002650" in ctx["scol"] and "HP:0002804" in ctx["contr"] and "HP:0002948" in ctx["fusion_terms"]
    assert not (ctx["scol"] & ctx["contr"])


# ----------------------------------------------------------------------------- UniProt literature labels
def test_uniprot_parsing_synthetic():
    entry = {"primaryAccession": "SYN001",    # SYNTHETIC entry in the UniProtKB JSON layout
             "comments": [{"commentType": "DISEASE", "disease": {"acronym": "AAA", "diseaseCrossReference": {"database": "MIM", "id": "1"}}},
                          {"commentType": "DISEASE", "disease": {"acronym": "BBB", "diseaseCrossReference": {"database": "MIM", "id": "2"}}},
                          {"commentType": "FUNCTION"}],
             "features": [
                 {"type": "Natural variant", "featureId": "V1", "location": {"start": {"value": 2}, "end": {"value": 2}},
                  "description": "in AAA and BBB; dbSNP:rs1", "alternativeSequence": {"originalSequence": "K", "alternativeSequences": ["E"]},
                  "evidences": [{"source": "PubMed", "id": "20"}, {"source": "PubMed", "id": "3"}]},
                 {"type": "Natural variant", "featureId": "V2", "location": {"start": {"value": 3}, "end": {"value": 3}},
                  "description": "in dbSNP:rs2", "alternativeSequence": {"originalSequence": "L", "alternativeSequences": ["P"]}},
                 {"type": "Natural variant", "featureId": "V3", "location": {"start": {"value": 3}, "end": {"value": 3}},
                  "description": "in AAA", "alternativeSequence": {"originalSequence": "Q", "alternativeSequences": ["P"]}},   # wrong reference
                 {"type": "Natural variant", "featureId": "V4", "location": {"start": {"value": 1}, "end": {"value": 2}},
                  "description": "in AAA", "alternativeSequence": {"originalSequence": "MK", "alternativeSequences": [""]}},
                 {"type": "Domain", "location": {"start": {"value": 1}, "end": {"value": 3}}, "description": "x"}]}
    assert UV.disease_map(entry) == {"AAA": "OMIM:1", "BBB": "OMIM:2"}
    v = UV.variants(entry, "SYN", "MKL")
    assert v["feature_id"].tolist() == ["V1", "V2"]
    assert v.loc[0, ["acronyms", "omim_ids", "pmids"]].tolist() == ["AAA|BBB", "OMIM:1|OMIM:2", "3|20"]
    assert v.loc[1, "acronyms"] == "" and v.loc[1, "unresolved_tokens"] == "dbSNP:rs2"
    assert UV.parse_description("in AAA, BBB and CCC; x", {"AAA", "BBB"}) == (["AAA", "BBB"], ["CCC"])
    assert UV.parse_description("found in a tumour", {"AAA"}) == ([], ["found in a tumour"])


def test_change_in_text():
    t = UV.xml_text("<p>the variant p.Thr178Ile and <i>R</i>672H; also (E498G), T178 I, Arg 672 Cys.</p><td>Y583S</td><td>x</td>")
    assert UV.change_in_text("T", 178, "I", t) and UV.change_in_text("R", 672, "H", t)
    assert UV.change_in_text("E", 498, "G", t) and UV.change_in_text("Y", 583, "S", t) and UV.change_in_text("R", 672, "C", t)
    assert not UV.change_in_text("T", 17, "I", t) and not UV.change_in_text("T", 178, "L", t)
    assert not UV.change_in_text("R", 67, "H", t) and not UV.change_in_text("A", 583, "S", t)
    assert not UV.change_in_text("K", 1, "E", UV.xml_text("<p>AK1E2 and Lys1Glux</p>"))


def test_uniprot_real_tables(result, ctx):
    u = result["uniprot"]
    for gene, g in u.groupby("gene"):
        seq = ctx["structs"][gene]["sequence"]
        assert all(seq[p - 1] == r for p, r in zip(g["position"], g["ref"]))
        dmap = UV.disease_map(ctx["entries"][gene])
        assert all(set(a.split("|")) - {""} <= set(dmap) for a in g["acronyms"])
        assert g["feature_id"].is_unique
    assert set(u["verified_in_fulltext"]) <= {"not checked", "no full text retrievable", "yes", "no"}
    assert set(u.loc[~u["gene"].isin(["MYH3", "PIEZO2"]), "entity_class_uniprot"]) <= {"not_defined"}


# ----------------------------------------------------------------------------- positions and statistics
def test_position_table_rules():
    a = pd.DataFrame({"position": [10, 10, 20, 30, 30, 40, 50], "cls": ["F", "D", "F", "D", "both", "unlabelled", "D"],
                      "protein_change": list("abcdefg"), "plddt": [90.0] * 7, "domain_class": ["x"] * 7})   # SYNTHETIC
    pt, n_both = M12.position_table(a, "cls", "F", "D")
    assert n_both == 1 and pt["position"].tolist() == [20, 30, 50] and pt["y"].tolist() == [1, 0, 0]
    assert pt["alleles"].tolist() == ["c", "d", "g"]                   # the 'both' allele at 30 does not enter
    empty, nb = M12.position_table(a, "cls", "X", "Y")
    assert len(empty) == 0 and nb == 0


def _brute_resid_T(pos, y, D):
    """Independent implementation with explicit loops: OLS of distance on log(1 + |i-j|), between minus within."""
    n = len(pos)
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n) if np.isfinite(D[i, j])]
    x = np.array([math.log1p(abs(int(pos[i]) - int(pos[j]))) for i, j in pairs])
    d = np.array([D[i, j] for i, j in pairs])
    b1 = ((x - x.mean()) * (d - d.mean())).sum() / ((x - x.mean()) ** 2).sum()
    res = d - (d.mean() + b1 * (x - x.mean()))
    btw = [r for (i, j), r in zip(pairs, res) if y[i] != y[j]]
    wth = [r for (i, j), r in zip(pairs, res) if y[i] == y[j]]
    return float(np.mean(btw) - np.mean(wth))


def test_resid_statistic_matches_brute_force_and_m3(synthetic_points):
    pos, y, D = synthetic_points
    t = M12.resid_statistic(pos, y, D)
    assert t == pytest.approx(_brute_resid_T(pos, y, D), abs=1e-9)
    assert t == pytest.approx(S3.spatial_test(pos, y, D, B=50, seed=1)["T_sep_3d_resid"], abs=1e-12)
    D2 = D.copy()
    D2[0, 5] = D2[5, 0] = np.nan                                       # a pair without a common fragment
    assert M12.resid_statistic(pos, y, D2) == pytest.approx(_brute_resid_T(pos, y, D2), abs=1e-9)
    assert M12.resid_statistic(pos, 1 - y, D) == pytest.approx(t, abs=1e-12)     # symmetric in the class names


def test_jackknife_matches_brute_force(synthetic_points):
    pos, y, D = synthetic_points
    n = len(pos)
    vals = []
    for i in range(n):
        k = [j for j in range(n) if j != i]
        vals.append(_brute_resid_T(pos[k], y[k], D[np.ix_(k, k)]))
    v = np.array(vals)
    se = math.sqrt((n - 1) / n * ((v - v.mean()) ** 2).sum())
    got, used = M12.jackknife(pos, y, D)
    assert used == n and got == pytest.approx(se, rel=1e-9) and got > 0


def test_run_contrast_assessability_and_interval(synthetic_points):
    pos, y, D = synthetic_points
    xyz = pd.DataFrame({"uniprot_pos": pos, "fragment": 1, "x": 0.0, "y": 0.0, "z": 0.0})
    rng = np.random.default_rng(3)
    xyz[["x", "y", "z"]] = rng.normal(size=(len(pos), 3)) * 15          # SYNTHETIC coordinates
    pt = pd.DataFrame({"position": pos, "y": y, "domain_class": ["d"] * len(pos)})
    r = M12.run_contrast(pt, 0, xyz, seed=SEED, B=499)
    assert r["status"] == "assessed" and (r["n_pos_class1"], r["n_pos_class0"]) == (7, 9)
    assert 1 / 500 <= r["p_sep_3d_resid"] <= 1 and r["ci95_lo"] < r["T_sep_3d_resid"] < r["ci95_hi"]
    assert r["ci95_hi"] - r["ci95_lo"] == pytest.approx(2 * 1.959964 * r["jackknife_se"])
    assert r["pairs_total"] == 120 == r["pairs_assessed_3d"]
    assert r == M12.run_contrast(pt, 0, xyz, seed=SEED, B=499)        # deterministic for a fixed seed
    small = M12.run_contrast(pt.iloc[3:], 2, xyz, seed=SEED, B=99)    # 4 positions in class 1
    assert small["status"] == "not assessable" and "p_sep_3d_resid" not in small
    assert small["n_pos_class1"] == 4 and small["n_positions_both_classes_excluded"] == 2


def test_planted_separation_is_detected_and_null_is_calibrated():
    """SYNTHETIC: classes interleaved along the sequence but placed in two distant 3D clusters -> small p;
    random labels -> p-values not concentrated near zero."""
    rng = np.random.default_rng(11)
    pos = np.arange(10, 10 + 20 * 24, 20)
    y = np.tile([1, 0], 12)
    xyz = rng.normal(size=(24, 3)) * 3 + np.where(y[:, None] == 1, 40.0, 0.0)
    res = pd.DataFrame({"uniprot_pos": pos, "fragment": 1, "x": xyz[:, 0], "y": xyz[:, 1], "z": xyz[:, 2]})
    pt = pd.DataFrame({"position": pos, "y": y, "domain_class": ["d"] * 24})
    planted = M12.run_contrast(pt, 0, res, seed=SEED, B=999)
    assert planted["p_sep_3d_resid"] <= 0.002 and planted["T_sep_3d_resid"] > 0 and planted["ci95_lo"] > 0
    ps = []
    for k in range(120):
        yk = rng.permutation(y)
        ps.append(M12.run_contrast(pt.assign(y=yk), 0, res, seed=SEED + k, B=199)["p_sep_3d_resid"])
    frac = np.mean(np.array(ps) < 0.05)
    assert frac <= 0.13                                               # binomial(120, 0.05): P(> 15 hits) < 1e-4


# ----------------------------------------------------------------------------- real data: mapping, labels, schemas
def test_cache_covers_every_allele(ctx):
    ids = set(ctx["coords"]["clinvar_variation_id"])
    assert len(ids) == 448 and ids <= set(ctx["parsed"])
    assert set(M12.myh3_all_missense_ids(ctx["raw"], ctx["gene_ids"]["MYH3"])) <= set(ctx["parsed"])
    meta = json.loads((EXTERNAL / SC.VCV_META).read_text())
    assert meta["not_returned"] == [] and meta["returned"] == len(ctx["parsed"])
    for i in ids:                                                     # the record is the requested variant
        assert ctx["parsed"][i]["variation_id"] == i


def test_position_mapping_reproduces_m3(ctx):
    for r in ctx["hubs"].itertuples():
        v = ctx["coords"][ctx["coords"]["gene"] == r.gene]
        keep, upos = M12.map_positions(v["clinvar_name"], v["ref"], v["clinvar_position"], r.mane_refseq,
                                       S3.mane_protein(r.mane_enst)["seq"], ctx["structs"][r.gene]["sequence"])
        assert keep.all() and (upos == v["position"].to_numpy()).all()
    keep, _ = M12.map_positions(pd.Series(["NM_000000.1(X):c.1A>T (p.Met1Leu)"]), ["M"], [1], "NM_002470", "MK", "MK")
    assert not keep.any()                                             # not on the MANE transcript -> excluded


def test_allele_table_invariants(result, ctx):
    a, scv = result["alleles"], result["scv"]
    assert len(a) == 448 and a["clinvar_variation_id"].is_unique
    assert a.groupby("gene").size().to_dict() == ctx["coords"].groupby("gene").size().to_dict()
    allowed = {M12.F_NAME, M12.D_NAME, "both", "unlabelled"}
    myh3 = a[a["gene"] == "MYH3"]
    for c in ("cls_primary", "cls_cpsfs_only", "cls_da_group", "cls_any_scv", "cls_dominant_only", "cls_posthoc_single_class"):
        assert set(myh3[c]) <= allowed and set(a.loc[a["gene"] != "MYH3", c]) == {"not_defined"}
    assert set(a.loc[a["gene"] == "PIEZO2", "cls_piezo2"]) <= {M12.R_NAME, M12.DOM_NAME, "both", "unlabelled"}
    assert set(a["phenotype_term_class"]) <= {"scoliosis_recorded", "contracture_without_scoliosis", "no_terms"}
    # brute-force recomputation of the primary class from the submission table
    cur = scv[(scv["record_status"].str.lower() == "current") & scv["counts_pathogenic"]]
    for r in myh3.itertuples():
        s = cur[cur["clinvar_variation_id"] == r.clinvar_variation_id]
        f, d = bool(s["is_fusion"].any()), bool(s["is_da"].any())
        want = "both" if f and d else M12.F_NAME if f else M12.D_NAME if d else "unlabelled"
        assert r.cls_primary == want
        assert r.n_scv_counting == len(s)
    # nested definitions: a narrower fusion list can only remove fusion evidence, a wider SCV rule only add evidence
    assert not ((myh3["cls_cpsfs_only"] == M12.F_NAME) & (myh3["cls_primary"].isin([M12.D_NAME, "unlabelled"]))).any()
    assert not ((myh3["cls_primary"] != "unlabelled") & (myh3["cls_any_scv"] == "unlabelled")).any()
    # every class-defining identifier recorded for a labelled allele belongs to the class lists
    lab = myh3[myh3["cls_primary"] != "unlabelled"]
    assert all(set(x.split("|")) & (SC.FUSION_IDS | SC.DA_IDS) for x in lab["class_condition_ids"] if x) 
    assert (a["n_scv_counting"] <= a["n_scv_total"]).all() and (a["n_scv_total"] >= 1).all()


def test_scv_table_flags_are_consistent(result):
    s = result["scv"]
    assert not (s["is_fusion_cpsfs"] & ~s["is_fusion"]).any() and not (s["is_fusion_dominant"] & ~s["is_fusion_cpsfs"]).any()
    assert not (s["counts_pathogenic"] & ~s["counts_not_benign"]).any()
    assert s["scv"].str.startswith("SCV").all() and not s.duplicated(["clinvar_variation_id", "scv"]).any()
    assert set(s.loc[s["counts_pathogenic"], "classification"].str.lower()) <= SC.SCV_PATHOGENIC
    saved = pd.read_parquet(OUT / "scv_conditions.parquet")
    assert list(saved.columns) == M12.SCV_COLUMNS and saved["clinvar_variation_id"].nunique() == 448


def test_contrast_tables_schema_and_logic(result):
    t = pd.read_csv(OUT / "myh3_contrasts.csv")
    assert t["analysis"].tolist() == [a for a, _ in M12.MYH3_ANALYSES] and (t["role"] == "primary").sum() == 1
    h = pd.read_csv(OUT / "hub_secondary_contrasts.csv")
    assert len(h) == 11 and set(h["gene"]) == set(CV.HUBS)
    for df in (t, h):
        assert set(M12.STAT_COLUMNS) <= set(df.columns) and set(df["status"]) <= {"assessed", "not assessable"}
        ok = df["status"] == "assessed"
        assert (df.loc[ok, ["n_pos_class1", "n_pos_class0"]].min(axis=1) >= S3.MIN_POSITIONS).all()
        assert (df.loc[~ok, ["n_pos_class1", "n_pos_class0"]].min(axis=1) < S3.MIN_POSITIONS).all()
        assert df.loc[~ok, ["T_sep_3d_resid", "p_sep_3d_resid", "ci95_lo"]].isna().all().all()
        p = df.loc[ok, [c for c in df.columns if c.startswith("p_")]]
        assert ((p > 0) & (p <= 1)).all().all()
        assert (df.loc[ok, "ci95_lo"] <= df.loc[ok, "T_sep_3d_resid"]).all()
        assert (df.loc[ok, "T_sep_3d_resid"] <= df.loc[ok, "ci95_hi"]).all()
        assert (df.loc[ok, "pairs_assessed_3d"] <= df.loc[ok, "pairs_total"]).all()
    pos = pd.read_csv(OUT / "myh3_primary_positions.csv")
    prim = t.iloc[0]
    assert (pos["class"] == M12.F_NAME).sum() == prim["n_pos_class1"]
    assert (pos["class"] == M12.D_NAME).sum() == prim["n_pos_class0"] and pos["position"].is_unique
    dom = pd.read_csv(OUT / "myh3_class_by_domain.csv")
    assert dom[M12.F_NAME].sum() == prim["n_pos_class1"] and dom[M12.D_NAME].sum() == prim["n_pos_class0"]


def test_primary_statistic_recomputed_from_the_pdb_file(result):
    """Brute force from the model file itself: coordinates, regression, statistic."""
    pos = pd.read_csv(OUT / "myh3_primary_positions.csv")
    ca = {}
    for line in open(EXTERNAL / "alphafold" / "AF-P11055-F1-model_v6.pdb"):
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            ca[int(line[22:26])] = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
    X = np.array([ca[p] for p in pos["position"]])
    assert np.allclose(X, pos[["x", "y", "z"]].to_numpy())
    D = np.sqrt(((X[:, None] - X[None]) ** 2).sum(-1))
    np.fill_diagonal(D, np.nan)
    y = (pos["class"] == M12.F_NAME).to_numpy().astype(int)
    prim = result["contrasts"].iloc[0]
    if prim["status"] == "assessed":
        assert prim["T_sep_3d_resid"] == pytest.approx(_brute_resid_T(pos["position"].to_numpy(), y, D), abs=1e-8)
    else:
        assert min(y.sum(), (1 - y).sum()) < S3.MIN_POSITIONS


def test_primary_test_record(result):
    rec = json.loads((OUT / "m12_primary_test.json").read_text())
    need = {"step", "question", "primary_test", "design_logged_utc", "n_total", "n_by_group", "effect_name", "effect",
            "ci95", "p_value", "outcome", "reason_if_not_assessable", "covariate_adjusted", "caveats"}
    assert need <= set(rec) and rec["step"] == "M12" and rec["covariate_adjusted"] is False
    assert rec["outcome"] in {"supported", "not supported", "not assessable"} and isinstance(rec["caveats"], list)
    assert rec["n_total"] == sum(rec["n_by_group"].values()) and set(rec["n_by_group"]) == {M12.F_NAME, M12.D_NAME}
    assessable = min(rec["n_by_group"].values()) >= S3.MIN_POSITIONS
    if assessable:                                                    # the outcome follows the pre-stated rule
        assert rec["p_value"] is not None and 0 < rec["p_value"] <= 1 and rec["reason_if_not_assessable"] == ""
        assert rec["outcome"] == ("supported" if rec["p_value"] < M12.ALPHA else "not supported")
        assert rec["ci95"][0] <= rec["effect"] <= rec["ci95"][1]
    else:
        assert rec["p_value"] is None and rec["outcome"] == "not assessable" and rec["reason_if_not_assessable"]
    prim = pd.read_csv(OUT / "myh3_contrasts.csv").iloc[0]
    assert rec["n_by_group"][M12.F_NAME] == prim["n_pos_class1"] and rec["n_by_group"][M12.D_NAME] == prim["n_pos_class0"]
    s1h = pd.read_csv(OUT / "myh3_contrasts.csv").set_index("analysis").loc["S1h_dominant_entities_only", "status"]
    assert ("not separable" in rec["separable_from_recessive_vs_dominant"]) == (s1h != "assessed")


def test_design_was_logged_before_the_labels_were_retrieved():
    log = (PROCESSED.parents[1] / "CHANGELOG_m12.md").read_text()
    assert M12.DESIGN_UTC in log and log.index("## 1. Design") < log.index("## 2.")
    retrieved = json.loads((EXTERNAL / SC.VCV_META).read_text())["retrieved_utc"]
    assert pd.Timestamp(M12.DESIGN_UTC) < pd.Timestamp(retrieved)
    for ident in ("OMIM:178110", "OMIM:618469", "OMIM:272460", "OMIM:193700", "OMIM:618436", "OMIM:601680", "OMIM:108120"):
        assert ident in log.split("## 2.")[0]


def test_allele_labels_parquet(result, ctx):
    L = pd.read_parquet(PROCESSED / "m12_allele_labels.parquet")
    assert list(L.columns) == M12.LABEL_COLUMNS
    assert L["in_clinvar_plp_m3"].sum() == 448 and L.loc[L["in_clinvar_plp_m3"], "clinvar_variation_id"].is_unique
    assert L.loc[~L["in_clinvar_plp_m3"], "clinvar_variation_id"].isna().all() and L.loc[~L["in_clinvar_plp_m3"], "in_uniprot"].all()
    assert not L.duplicated(["gene", "uniprot_position", "ref", "alt", "clinvar_variation_id"]).any()
    for gene, g in L.groupby("gene"):
        seq = ctx["structs"][gene]["sequence"]
        assert all(seq[p - 1] == r for p, r in zip(g["uniprot_position"], g["ref"]))
    hg = ctx["hubs"].set_index("gene")
    assert (L["hgnc_id"] == L["gene"].map(hg["hgnc_id"])).all() and (L["uniprot_acc"] == L["gene"].map(hg["uniprot_acc"])).all()
    vocab = {"MYH3": {M12.F_NAME, M12.D_NAME, "both", "unlabelled"}, "PIEZO2": {M12.R_NAME, M12.DOM_NAME, "both", "unlabelled"}}
    for gene, g in L.groupby("gene"):
        assert set(g["entity_class"]) <= vocab.get(gene, {"not_defined"})
    d = L[L["entity_class_scheme"] != "none"]
    assert all(M12.union_label(a, b) == c for a, b, c in zip(d["entity_class_clinvar"], d["entity_class_uniprot"], d["entity_class"]))
    assert L[["gene", "protein_change", "entity_class", "source_condition_ids"]].notna().all().all()


def test_fulltext_verification_is_recomputable(result):
    index = UV.load_fulltext_index()
    for rec in index.values():
        assert (rec["fulltext_file"] is None) == (rec["fulltext_status"] != "retrieved")
        if rec["fulltext_file"]:
            assert (EXTERNAL / rec["fulltext_file"]).stat().st_size > 1000
    by_pmcid = {r["pmcid"]: r for r in index.values() if r.get("fulltext_file")}
    u = pd.read_csv(OUT / "myh3_alleles_clinvar_uniprot.csv", keep_default_na=False)
    assert set(u["verified_in_fulltext"]) <= {"not checked", "no full text retrievable", "yes", "no"}
    for r in u[u["verified_in_fulltext"] == "yes"].itertuples():
        for pmcid in r.verified_in_pmcids.split("|"):
            text = UV.xml_text((EXTERNAL / by_pmcid[pmcid]["fulltext_file"]).read_text(encoding="utf-8", errors="replace"))
            assert UV.change_in_text(r.ref, int(r.position), r.alt, text)
    assert (u.loc[u["verified_in_fulltext"] == "no full text retrievable", "n_fulltexts_retrieved"] == 0).all()


def test_new_raw_files_are_in_the_manifest():
    man = json.loads(F.MANIFEST.read_text())
    extra = F.MANIFEST.parent / "MANIFEST_m12_entries.json"          # the entries of this step, delivered separately
    if extra.exists():
        man = {**json.loads(extra.read_text()), **man}
    names = [SC.VCV_NAME, SC.VCV_META, UV.EPMC_INDEX]
    names += [r["fulltext_file"] for r in UV.load_fulltext_index().values() if r["fulltext_file"]]
    names += [r["record_file"] for r in UV.load_fulltext_index().values() if r["record_file"]]
    for n in names:
        assert n in man, n
        assert man[n]["sha256"] == F.sha256_file(EXTERNAL / n), n


def _hashes():
    files = sorted(p for p in OUT.rglob("*") if p.is_file()) + [PROCESSED / "m12_allele_labels.parquet"]
    return {str(p.relative_to(RESULTS.parent)): hashlib.sha256(p.read_bytes()).hexdigest() for p in files}


def test_runner_is_offline_and_byte_reproducible(result, monkeypatch):
    """A second run with every network call disabled regenerates all outputs byte for byte."""
    import requests

    def no_network(*a, **k):
        raise AssertionError("run() must not use the network")

    first = _hashes()
    assert len(first) == 14
    for name in ("request", "get", "post"):
        monkeypatch.setattr(requests, name, no_network)
    monkeypatch.setattr(requests.Session, "request", no_network)
    M12.run()
    assert _hashes() == first
