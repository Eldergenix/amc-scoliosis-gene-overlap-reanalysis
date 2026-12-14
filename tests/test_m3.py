"""M3 gate: invariants, numerical checks and output schemas for the ClinVar-3D and AIS-GWAS track.

Fixtures built inside this file are SYNTHETIC (labelled so) and are never written to results/.
No test asserts an empirical outcome (whether a target is met).
"""
import gzip
import io
import json
import tarfile

import numpy as np
import pandas as pd
import pytest
import statsmodels.api as sm
from scipy import stats as st

from amc_sc import EXTERNAL, PROCESSED, RESULTS, SEED
from amc_sc import clinvar as CV
from amc_sc import fetch as F
from amc_sc import gwas as G
from amc_sc import m3 as M3
from amc_sc import remote as R
from amc_sc import structure3d as S3

OUT = RESULTS / "m3"
RESULT_FILES = ["variant_filter_counts.json", "variant_coordinates.parquet", "variant_fragment_coordinates.parquet",
                "condition_classification.csv", "spatial_clustering.csv",
                "exploratory_disease_entity_separation.csv", "gwas_sources.json",
                "gwas_gene_level.parquet", "ais_gwas_enrichment.json", "m3_targets.json"]


# ============================================================================= ClinVar parsing and labels
@pytest.mark.parametrize("name,expected", [
    ("NM_002470.4(MYH3):c.2015G>A (p.Arg672His)", ("R", 672, "H")),
    ("NM_000540.3(RYR1):c.14693T>C (p.Ile4898Thr)", ("I", 4898, "T")),
    ("NM_003282.4(TNNI2):c.466C>T (p.Arg156Ter)", None),          # nonsense
    ("NM_003282.4(TNNI2):c.400_401del (p.Cys134fs)", None),       # frameshift
    ("NM_001999.4(FBN2):c.3G>A (p.Met1Ile)", ("M", 1, "I")),
    ("NM_001999.4(FBN2):c.100C>T (p.Leu34=)", None),              # synonymous
    ("NM_001999.4(FBN2):c.3_5del (p.Lys2del)", None),             # in-frame deletion
    ("NM_001999.4(FBN2):c.5A>G (p.Lys2Sec)", None),               # non-standard residue
    ("NM_001999.4(FBN2):c.4472-2A>G", None),                      # no protein change
    ("NM_001999.4(FBN2):c.1A>G (p.Lys2Arg) and more", None),      # protein change not terminal
    (None, None),
])
def test_parse_protein_change(name, expected):
    assert CV.parse_protein_change(name) == expected


def test_pathogenic_filter_rule():
    assert CV.is_pathogenic("Pathogenic")
    assert CV.is_pathogenic("Likely pathogenic")
    assert CV.is_pathogenic("Pathogenic/Likely pathogenic")
    assert CV.is_pathogenic("Pathogenic; other")
    assert not CV.is_pathogenic("Conflicting classifications of pathogenicity")
    assert not CV.is_pathogenic("Uncertain significance")
    assert not CV.is_pathogenic("Likely benign")
    assert not CV.is_pathogenic("")
    assert CV.review_criteria_provided("criteria provided, single submitter")
    assert CV.review_criteria_provided("reviewed by expert panel")
    assert not CV.review_criteria_provided("no assertion criteria provided")


def test_condition_parsing_and_allele_label_rule():
    conds = CV.parse_conditions("MONDO:MONDO:0008647,MedGen:C0265213,OMIM:193700,Orphanet:2053|MedGen:CN517202;OMIM:PS108120",
                                "Freeman-Sheldon syndrome|not provided;Distal arthrogryposis")
    assert [c["omim"] for c in conds] == [["OMIM:193700"], [], []]
    assert conds[0]["orpha"] == ["ORPHA:2053"] and conds[0]["mondo"] == ["MONDO:0008647"]
    assert conds[0]["name"] == "Freeman-Sheldon syndrome"
    # SYNTHETIC disease table
    d = pd.DataFrame({"has_scoliosis": [True, False, False], "has_contracture": [True, True, False]},
                     index=["OMIM:1", "OMIM:2", "ORPHA:3"])
    mk = lambda *ids: {"omim": [i for i in ids if i.startswith("OMIM")], "orpha": [i for i in ids if i.startswith("ORPHA")], "mondo": [], "name": ""}
    assert CV.classify_condition(mk("OMIM:1"), d) == "scoliosis_positive"
    assert CV.classify_condition(mk("OMIM:2"), d) == "contracture_only"
    assert CV.classify_condition(mk("ORPHA:3"), d) == "other"
    assert CV.classify_condition(mk("OMIM:999"), d) == "uninformative"
    assert CV.classify_condition(mk("OMIM:2", "OMIM:1"), d) == "scoliosis_positive"
    assert CV.allele_label(["scoliosis_positive", "other"]) == "scoliosis_positive"
    assert CV.allele_label(["contracture_only", "uninformative"]) == "contracture_only"
    assert CV.allele_label(["contracture_only", "scoliosis_positive"]) == "mixed"
    assert CV.allele_label(["other", "uninformative"]) == "unlabelled"      # never assigned to a class
    assert CV.allele_label([]) == "unlabelled"


def test_hpo_closure_and_disease_classes_on_synthetic_ontology(tmp_path):
    obo = tmp_path / "hp.obo"           # SYNTHETIC ontology
    obo.write_text("format-version: 1.2\n\n[Term]\nid: HP:0002650\nname: Scoliosis\nis_a: HP:0000001 ! All\n\n"
                   "[Term]\nid: HP:0002751\nname: Kyphoscoliosis\nis_a: HP:0002650 ! Scoliosis\n\n"
                   "[Term]\nid: HP:0001371\nname: Flexion contracture\nis_a: HP:0000001\n\n"
                   "[Term]\nid: HP:0002804\nname: AMC\nis_a: HP:0001371\n\n"
                   "[Term]\nid: HP:0009999\nname: Old\nis_a: HP:0002650\nis_obsolete: true\n\n"
                   "[Term]\nid: HP:0000001\nname: All\n\n[Typedef]\nid: part_of\n")
    par = CV.parse_hp_obo(obo)
    assert "HP:0009999" not in par
    assert CV.descendants(par, CV.SCOLIOSIS_ROOTS) == {"HP:0002650", "HP:0002751"}
    assert CV.descendants(par, CV.CONTRACTURE_ROOTS) == {"HP:0001371", "HP:0002804"}
    hpoa = pd.DataFrame({"database_id": ["OMIM:1", "OMIM:1", "OMIM:2", "OMIM:2", "OMIM:3", "OMIM:3"],
                         "disease_name": list("aabbcc"), "qualifier": ["", "", "NOT", "", "", ""],
                         "hpo_id": ["HP:0002751", "HP:0002804", "HP:0002650", "HP:0002804", "HP:0002650", "HP:0001371"],
                         "frequency": ["", "", "", "", "0/12", "3/12"]})
    d = CV.disease_classes(hpoa, par)
    assert d.loc["OMIM:1", ["has_scoliosis", "has_contracture"]].tolist() == [True, True]
    assert d.loc["OMIM:2", ["has_scoliosis", "has_contracture"]].tolist() == [False, True]   # NOT annotation dropped
    assert d.loc["OMIM:3", ["has_scoliosis", "has_contracture"]].tolist() == [False, True]   # 0/n frequency dropped


def test_filters_applied_in_order_on_synthetic_rows():
    raw = pd.DataFrame({          # SYNTHETIC rows in variant_summary layout
        "GeneID": ["1", "1", "1", "1", "1", "2"], "Assembly": ["GRCh38", "GRCh37", "GRCh38", "GRCh38", "GRCh38", "GRCh38"],
        "VariationID": ["10", "10", "11", "12", "13", "14"], "AlleleID": ["20", "20", "21", "22", "23", "24"],
        "ClinicalSignificance": ["Pathogenic", "Pathogenic", "Uncertain significance", "Likely pathogenic", "Pathogenic", "Pathogenic"],
        "Name": ["g:c.1A>G (p.Lys2Arg)", "g:c.1A>G (p.Lys2Arg)", "g:c.2A>G (p.Lys3Arg)", "g:c.3del (p.Lys4fs)",
                 "g:c.9A>G (p.Gly7Asp)", "h:c.1A>G (p.Lys2Arg)"],
        "Type": ["single nucleotide variant"] * 6, "PhenotypeIDS": ["OMIM:1", "OMIM:1", "OMIM:1", "OMIM:1", "OMIM:2|MedGen:C1", "OMIM:1"],
        "PhenotypeList": ["a", "a", "a", "a", "b|c", "a"], "ReviewStatus": ["criteria provided, single submitter"] * 6,
        "Chromosome": ["1"] * 6, "Start": ["1"] * 6, "ReferenceAlleleVCF": ["A"] * 6, "AlternateAlleleVCF": ["G"] * 6})
    d = pd.DataFrame({"has_scoliosis": [True, False], "has_contracture": [False, True]}, index=["OMIM:1", "OMIM:2"])
    v, counts = CV.select_and_label(raw, {"GENEA": 1}, d)
    c = counts["GENEA"]
    assert (c["rows_geneid_all_assemblies"], c["rows_grch38"], c["pathogenic_or_likely_pathogenic"],
            c["single_amino_acid_substitution"], c["unique_variation_ids_missense"]) == (5, 4, 3, 2, 2)
    assert v["protein_change"].tolist() == ["p.K2R", "p.G7D"]
    assert v["label"].tolist() == ["scoliosis_positive", "contracture_only"]


# ============================================================================= structures on real cache
@pytest.fixture(scope="module")
def coords():
    return pd.read_parquet(OUT / "variant_coordinates.parquet")


@pytest.fixture(scope="module")
def structures():
    harm = pd.read_parquet(PROCESSED / "harmonized_gene_sets.parquet")
    hubs = M3.hub_table(harm, M3.load_hgnc_table())
    structs, meta = M3.load_structures(hubs)
    return hubs, structs, meta


def test_every_retained_variant_matches_model_reference_residue(coords, structures):
    hubs, structs, _ = structures
    assert set(coords["gene"]) <= set(CV.HUBS)
    for gene, v in coords.groupby("gene"):
        seq = structs[gene]["sequence"]
        assert (v["position"] >= 1).all() and (v["position"] <= len(seq)).all()
        model_aa = np.array([seq[p - 1] for p in v["position"]])
        assert (model_aa == v["ref"].to_numpy()).all(), gene
        assert (v["ref"] != v["alt"]).all()
        assert (v["protein_change"] == "p." + v["ref"] + v["clinvar_position"].astype(str) + v["alt"]).all()
    assert coords["clinvar_variation_id"].is_unique
    assert coords["numbering"].isin(["direct", "mane_alignment"]).all()
    assert ((coords["numbering"] == "direct") == (coords["position"] == coords["clinvar_position"])).all()
    assert coords["label"].isin(["scoliosis_positive", "contracture_only", "mixed", "unlabelled"]).all()


def test_coordinates_finite_and_model_numbering_consistent(coords, structures):
    hubs, structs, meta = structures
    assert np.isfinite(coords[["x", "y", "z", "plddt"]].to_numpy()).all()
    assert coords["plddt"].between(0, 100).all()
    for r in hubs.itertuples():
        res, seq = structs[r.gene]["residues"], structs[r.gene]["sequence"]
        # model residue numbering: every model residue carries the UniProt amino acid at its mapped position
        assert (res["aa"].to_numpy() == np.array(list(seq))[res["uniprot_pos"].to_numpy() - 1]).all(), r.gene
        assert res["uniprot_pos"].nunique() == len(seq)                       # models cover the whole sequence
        assert not res.duplicated(["fragment", "uniprot_pos"]).any()
        n_frag = res["fragment"].nunique()
        assert n_frag == S3.expected_fragments(len(seq))
        if n_frag > 1:
            for k, g in res.groupby("fragment"):
                assert g["uniprot_pos"].min() == S3.FRAG_STEP * (k - 1) + 1
                assert len(g) <= S3.FRAG_LEN
        # the per-variant table carries exactly the coordinates of the stated fragment model
        v = coords[coords["gene"] == r.gene]
        m = v.merge(res, left_on=["position", "fragment"], right_on=["uniprot_pos", "fragment"], suffixes=("", "_m"))
        assert len(m) == len(v)
        assert np.allclose(m[["x", "y", "z", "plddt"]].to_numpy(), m[["x_m", "y_m", "z_m", "plddt_m"]].to_numpy())
        assert (m["model_id"] == m["model_id_m"]).all()
        # consecutive C-alpha atoms are about 3.8 A apart (sanity check of coordinate parsing)
        g1 = res[res["fragment"] == res["fragment"].min()].sort_values("uniprot_pos")
        step = np.linalg.norm(np.diff(g1[["x", "y", "z"]].to_numpy(), axis=0), axis=1)
        assert 3.6 < np.median(step) < 4.0


def test_pdb_parser_on_synthetic_record():
    txt = ("ATOM      1  N   MET A   1      -1.000   2.000   3.000  1.00 55.50           N  \n"
           "ATOM      2  CA  MET A   1      10.125 -20.250  30.375  1.00 55.50           C  \n"
           "ATOM      9  CA  ALA A   2      11.000 -21.000  31.000  1.00 91.25           C  \n")
    ca = S3.parse_pdb_ca(txt)
    assert ca["resseq"].tolist() == [1, 2] and ca["aa"].tolist() == ["M", "A"]
    assert ca.loc[0, ["x", "y", "z", "plddt"]].tolist() == [10.125, -20.25, 30.375, 55.5]


def _synthetic_fragments():
    """SYNTHETIC residue table: 3 fragments of 10 residues, step 5, straight line with a per-fragment frame shift."""
    rows = []
    for k in (1, 2, 3):
        for i in range(10):
            pos = 5 * (k - 1) + 1 + i
            rows.append({"fragment": k, "uniprot_pos": pos, "x": 2.0 * pos + 100 * k, "y": 0.0, "z": 0.0,
                         "plddt": 90.0, "aa": "A", "model_id": f"F{k}"})
    return pd.DataFrame(rows)


def test_pairwise_distances_only_within_a_common_fragment():
    res = _synthetic_fragments()            # fragment 1: 1-10, 2: 6-15, 3: 11-20
    pos = np.array([2, 8, 12, 19])
    D, used = S3.pairwise_distances(pos, res)
    assert np.isnan(np.diag(D)).all() and np.allclose(D, D.T, equal_nan=True)
    assert D[0, 1] == pytest.approx(12.0) and used[0, 1] == 1          # 2 and 8 share fragment 1 only
    assert D[1, 2] == pytest.approx(8.0) and used[1, 2] == 2           # 8 and 12 share fragment 2
    assert D[2, 3] == pytest.approx(14.0) and used[2, 3] == 3
    assert np.isnan(D[0, 2]) and np.isnan(D[0, 3]) and np.isnan(D[1, 3])   # no common fragment: not assessed
    rep = S3.representative_rows(res)
    assert rep.loc[8, "fragment"] in (1, 2) and rep.loc[13, "fragment"] == 2   # most central fragment
    assert rep.index.is_unique and len(rep) == 20


# ============================================================================= spatial statistics
def _brute_sep(D, y):
    b, w = [], []
    for i in range(len(y)):
        for j in range(i + 1, len(y)):
            if np.isfinite(D[i, j]):
                (b if y[i] != y[j] else w).append(D[i, j])
    return np.mean(b) - np.mean(w)


def test_separation_and_nn_statistics_match_brute_force():
    rng = np.random.default_rng(SEED)                 # SYNTHETIC coordinates
    X = rng.normal(size=(30, 3))
    D = np.linalg.norm(X[:, None] - X[None], axis=-1)
    np.fill_diagonal(D, np.nan)
    D[3, 7] = D[7, 3] = np.nan                        # a pair without common fragment
    y = (rng.random(30) < 0.4).astype(int)
    assert S3.sep_statistic(D, y[None, :])[0] == pytest.approx(_brute_sep(D, y), rel=1e-12)
    N = S3.nn_matrix(D)
    assert np.allclose(N.sum(1), 1.0)
    nn = np.nanargmin(D, axis=1)
    assert S3.nn_statistic(N, y[None, :])[0] == pytest.approx(np.mean(y == y[nn]), rel=1e-12)
    # vectorised over permutations
    P = S3._perm_labels(y, 5, np.random.default_rng(1))
    assert np.allclose(S3.sep_statistic(D, P), [_brute_sep(D, p) for p in P])
    assert (P.sum(1) == y.sum()).all()                # class sizes are preserved by the permutation
    # residualisation: residuals are orthogonal to the regressors over the fitted pairs
    S = np.abs(np.arange(30)[:, None] - np.arange(30)[None, :]).astype(float)
    Rm = S3.residualise(D, S)
    iu = np.triu_indices(30, 1)
    ok = np.isfinite(D[iu])
    assert abs(Rm[iu][ok].sum()) < 1e-8 and abs((Rm[iu][ok] * np.log1p(S[iu][ok])).sum()) < 1e-7
    assert np.isnan(Rm[3, 7])


def test_nn_ties_share_weight():
    D = np.array([[np.nan, 1.0, 1.0], [1.0, np.nan, 2.0], [1.0, 2.0, np.nan]])
    N = S3.nn_matrix(D)
    assert N[0].tolist() == [0.0, 0.5, 0.5]
    assert S3.nn_statistic(N, np.array([[1, 1, 0]]))[0] == pytest.approx((0.5 + 1.0 + 0.0) / 3)


def test_chi2_statistic_matches_scipy():
    rng = np.random.default_rng(3)                    # SYNTHETIC categories
    cat = rng.integers(0, 4, size=60)
    y = rng.integers(0, 2, size=60)
    onehot = np.eye(4)[cat]
    table = np.array([[np.sum((y == a) & (cat == c)) for c in range(4)] for a in (1, 0)])
    assert S3.chi2_statistic(onehot, y[None, :])[0] == pytest.approx(
        st.chi2_contingency(table, correction=False).statistic, rel=1e-10)


def test_permutation_p_is_uniform_under_the_null():
    """SYNTHETIC null: random coordinates, random labels; p-values of every statistic must be valid."""
    rng = np.random.default_rng(SEED)
    n_rep, B = 400, 199
    ps = {k: [] for k in ("p_sep_3d", "p_sep_seq", "p_sep_3d_resid", "p_nn_3d", "p_nn_seq", "p_domain_chi2")}
    for rep in range(n_rep):
        n = 24
        pos = np.sort(rng.choice(np.arange(1, 400), size=n, replace=False))
        X = np.cumsum(rng.normal(size=(400, 3)), axis=0)[pos - 1]          # random-walk chain
        D = np.linalg.norm(X[:, None] - X[None], axis=-1)
        np.fill_diagonal(D, np.nan)
        y = rng.permutation(np.r_[np.ones(10), np.zeros(14)]).astype(int)
        out = S3.spatial_test(pos, y, D, categories=pos // 100, B=B, seed=rep)
        for k in ps:
            ps[k].append(out[k])
    for k, v in ps.items():
        v = np.array(v)
        assert (v > 0).all() and (v <= 1).all()
        # validity: P(p <= 0.05) must not exceed 0.05 beyond binomial noise (4 sd), and not be degenerate
        assert (v <= 0.05).mean() <= 0.05 + 4 * np.sqrt(0.05 * 0.95 / n_rep), k
        if k != "p_nn_seq":                                # heavily tied statistic: only validity is required
            assert (v <= 0.05).mean() >= 0.005, k
            assert st.kstest(v, "uniform").pvalue > 1e-4, k


def test_planted_separation_is_detected_and_scrambled_labels_are_not():
    rng = np.random.default_rng(SEED)                 # SYNTHETIC: two clusters 30 A apart
    n1, n0 = 12, 15
    X = np.vstack([rng.normal(0, 4, size=(n1, 3)), rng.normal(0, 4, size=(n0, 3)) + [30, 0, 0]])
    pos = np.sort(rng.choice(np.arange(1, 900), size=n1 + n0, replace=False))
    rng.shuffle(pos)                                  # sequence positions unrelated to the clusters
    y = np.r_[np.ones(n1), np.zeros(n0)].astype(int)
    D = np.linalg.norm(X[:, None] - X[None], axis=-1)
    np.fill_diagonal(D, np.nan)
    out = S3.spatial_test(pos, y, D, B=1999)
    assert out["status"] == "assessed" and out["T_sep_3d"] > 20
    assert out["p_sep_3d"] == pytest.approx(1 / 2000) and out["p_nn_3d"] < 0.01
    assert out["p_sep_3d_resid"] < 0.01               # 3D separation beyond linear proximity
    assert out["p_sep_seq"] > 0.01                    # no separation along the sequence was planted
    # linear-only separation: classes in different sequence segments of a straight chain
    pos2 = np.arange(1, 28)
    X2 = np.column_stack([3.8 * pos2, np.zeros(27), np.zeros(27)])
    D2 = np.linalg.norm(X2[:, None] - X2[None], axis=-1)
    np.fill_diagonal(D2, np.nan)
    out2 = S3.spatial_test(pos2, y, D2, B=1999)
    assert out2["p_sep_3d"] < 0.01 and out2["p_sep_seq"] < 0.01


def test_too_few_positions_is_not_assessable_and_has_no_p_value():
    pos = np.arange(1, 13)
    D = np.abs(pos[:, None] - pos[None, :]).astype(float)
    np.fill_diagonal(D, np.nan)
    y = np.r_[np.ones(4), np.zeros(8)].astype(int)
    out = S3.spatial_test(pos, y, D)
    assert out["status"] == "not assessable" and not any(k.startswith("p_") for k in out)
    assert out["n_scoliosis_positive"] == 4 and out["n_contracture_only"] == 8


def test_perm_p_bounds_and_holm():
    null = np.arange(100.0)
    assert S3.perm_p(1000.0, null) == pytest.approx(1 / 101)       # never zero
    assert S3.perm_p(-1.0, null) == 1.0
    assert S3.perm_p(50.0, null) == pytest.approx(51 / 101)
    p = np.array([0.01, 0.04, 0.03, np.nan])
    h = S3.holm(p)
    assert np.allclose(h[:3], [0.03, 0.06, 0.06]) and np.isnan(h[3])
    assert (h[:3] >= p[:3]).all()


# ============================================================================= remote adapters (offline)
def _synthetic_tar():
    """SYNTHETIC name-sorted tar: 40 accessions x 2 files of irregular size."""
    rng = np.random.default_rng(5)
    buf = io.BytesIO()
    payload = {}
    with tarfile.open(fileobj=buf, mode="w", format=tarfile.USTAR_FORMAT) as tf:
        for a in range(40):
            for frag in ("F1", "F2"):
                for ext in ("cif.gz", "pdb.gz"):
                    name = f"AF-P{a:05d}-{frag}-model_v6.{ext}"
                    data = rng.integers(0, 256, size=int(rng.integers(100, 400_000)), dtype=np.uint8).tobytes()
                    ti = tarfile.TarInfo(name)
                    ti.size = len(data)
                    tf.addfile(ti, io.BytesIO(data))
                    payload[name] = data
    return buf.getvalue(), payload


def test_tar_header_parser_and_sorted_extraction_offline(monkeypatch, tmp_path):
    blob, payload = _synthetic_tar()
    h = R.parse_tar_header(blob[:512])
    assert h == ("AF-P00000-F1-model_v6.cif.gz", len(payload["AF-P00000-F1-model_v6.cif.gz"]))
    corrupted = bytearray(blob[:512])
    corrupted[0] ^= 0xFF
    assert R.parse_tar_header(bytes(corrupted)) is None            # checksum protects against false headers
    calls = {"n": 0, "bytes": 0}

    def fake_range(url, start, end, **kw):
        calls["n"] += 1
        data = blob[start:end + 1]
        calls["bytes"] += len(data)
        return data, {"total": len(blob), "last_modified": "synthetic"}

    monkeypatch.setattr(R, "_range", fake_range)
    monkeypatch.setattr(R, "EXTERNAL", tmp_path)
    monkeypatch.setattr(F, "MANIFEST", tmp_path / "MANIFEST.json")
    monkeypatch.setattr(F, "FAILURES", tmp_path / "failures.jsonl")
    targets = ["P00000", "P00017", "P00039"]
    res = R.tar_extract_sorted("synthetic://tar", "syn/tar", key=lambda n: n.split("-")[1], targets=targets,
                               keep=lambda n: n.endswith(".pdb.gz"), dest_dir="syn")
    want = sorted(f"AF-{t}-{f}-model_v6.pdb.gz" for t in targets for f in ("F1", "F2"))
    assert res["members_kept"] == want
    for n in want:
        assert (tmp_path / "syn" / n).read_bytes() == payload[n]
    assert calls["bytes"] < len(blob) / 2                          # the archive was not downloaded as a whole
    man = json.loads((tmp_path / "MANIFEST.json").read_text())
    assert all(f"syn/{n}" in man for n in want)
    n_before = calls["n"]                                          # second call: everything cached and indexed
    R.tar_extract_sorted("synthetic://tar", "syn/tar", key=lambda n: n.split("-")[1], targets=targets,
                         keep=lambda n: n.endswith(".pdb.gz"), dest_dir="syn")
    assert calls["n"] == n_before + 1


def test_ranged_download_resumes_and_verifies_md5(monkeypatch, tmp_path):
    import hashlib
    blob = np.random.default_rng(1).integers(0, 256, size=300_000, dtype=np.uint8).tobytes()   # SYNTHETIC file
    state = {"fail_chunk_at": 100_000, "fills": []}

    def fake_range(url, start, end, **kw):
        return blob[start:end + 1], {"total": len(blob), "last_modified": "synthetic"}

    def fake_fill(url, start, end, **kw):
        if start == state["fail_chunk_at"]:
            raise F.FetchError("synthetic dropped connection")
        state["fills"].append(start)
        return blob[start:end + 1]

    monkeypatch.setattr(R, "_range", fake_range)
    monkeypatch.setattr(R, "_fill", fake_fill)
    monkeypatch.setattr(R, "EXTERNAL", tmp_path)
    monkeypatch.setattr(F, "MANIFEST", tmp_path / "MANIFEST.json")
    monkeypatch.setattr(F, "FAILURES", tmp_path / "failures.jsonl")
    md5 = hashlib.md5(blob).hexdigest()
    with pytest.raises(F.FetchError):
        R.fetch_ranged("synthetic://f", "f.bin", md5=md5, chunk=100_000, workers=2, max_rounds=2)
    assert not (tmp_path / "f.bin").exists() and not (tmp_path / "MANIFEST.json").exists()   # nothing recorded
    assert json.loads((tmp_path / "f.bin.part.json").read_text())["done"] == [0, 2]         # progress kept
    assert (tmp_path / "failures.jsonl").exists()
    state["fail_chunk_at"], state["fills"] = None, []
    p = R.fetch_ranged("synthetic://f", "f.bin", md5=md5, chunk=100_000, workers=2)
    assert state["fills"] == [100_000]                             # only the missing chunk was requested again
    assert p.read_bytes() == blob and not (tmp_path / "f.bin.part.json").exists()
    man = json.loads((tmp_path / "MANIFEST.json").read_text())
    assert man["f.bin"]["sha256"] == hashlib.sha256(blob).hexdigest() and man["f.bin"]["md5_verified_against_publisher"]
    with pytest.raises(F.FetchError):                              # wrong publisher md5: file is rejected
        R.fetch_ranged("synthetic://f", "g.bin", md5="0" * 32, chunk=100_000, workers=2)
    assert not (tmp_path / "g.bin").exists() and "g.bin" not in json.loads((tmp_path / "MANIFEST.json").read_text())


def test_fill_keeps_partial_bytes_after_a_stall(monkeypatch):
    blob = bytes(range(256)) * 40                                  # SYNTHETIC content, 10,240 bytes
    requested = []

    class FakeResp:
        status_code = 206
        text = ""

        def __init__(self, a, b, cut):
            self.data, self.cut = blob[a:b + 1], cut

        def iter_content(self, n):
            yield self.data[: self.cut]
            if self.cut < len(self.data):
                raise OSError("synthetic stall")

        def close(self):
            pass

    class FakeSession:
        def get(self, url, headers, timeout, stream):
            a, b = (int(x) for x in headers["Range"].split("=")[1].split("-"))
            requested.append(a)
            return FakeResp(a, b, 3000 if len(requested) < 3 else 10**9)

    monkeypatch.setattr(R, "_session", lambda: FakeSession())
    monkeypatch.setattr(R.time, "sleep", lambda s: None)
    assert R._fill("synthetic://f", 100, 9099) == blob[100:9100]
    assert requested == [100, 3100, 6100]                          # each retry continues where the last one stopped


# ============================================================================= isoform numbering
def test_alignment_maps_only_identical_residues():
    target = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVV"     # SYNTHETIC sequences
    assert S3.align_positions(target, target).tolist() == list(range(1, len(target) + 1))
    insert = "GGSGGSGGSGGS"
    query = target[:30] + insert + target[30:]
    m = S3.align_positions(query, target)
    assert m[:30].tolist() == list(range(1, 31))
    assert (m[30:30 + len(insert)] == 0).all()                     # inserted residues have no model residue
    assert m[30 + len(insert):].tolist() == list(range(31, len(target) + 1))
    sub = target[:10] + "W" + target[11:]
    m2 = S3.align_positions(sub, target)
    assert m2[10] == 0 and (np.delete(m2, 10) == np.delete(np.arange(1, len(target) + 1), 10)).all()


def test_eutils_records_are_laid_out_like_variant_summary():
    rec = {"uid": "77", "_query_gene_id": "5", "title": "NM_1.1(G):c.5A>G (p.Lys2Arg)", "obj_type": "single nucleotide variant",
           "genes": [{"symbol": "G", "geneid": "5"}],
           "variation_set": [{"measure_id": "88", "canonical_spdi": "NC_1:4:A:G",
                              "variation_loc": [{"assembly_name": "GRCh37", "chr": "1", "start": "9"},
                                                {"assembly_name": "GRCh38", "chr": "1", "start": "5"}]}],
           "germline_classification": {"description": "Pathogenic", "review_status": "criteria provided, single submitter",
                                       "trait_set": [{"trait_name": "Disease A", "trait_xrefs": [
                                           {"db_source": "OMIM", "db_id": "193700"}, {"db_source": "Orphanet", "db_id": "2053"},
                                           {"db_source": "MONDO", "db_id": "MONDO:0008647"}, {"db_source": "Other", "db_id": "x"}]},
                                           {"trait_name": "not provided", "trait_xrefs": []}]}}          # SYNTHETIC record
    multi = dict(rec, uid="78", genes=[{"geneid": "5"}, {"geneid": "6"}])
    df = CV.eutils_to_frame([rec, multi])
    assert df.loc[0, ["GeneID", "Assembly", "VariationID", "AlleleID", "Chromosome", "Start"]].tolist() == ["5", "GRCh38", "77", "88", "1", "5"]
    assert df.loc[0, "PhenotypeIDS"] == "OMIM:193700,Orphanet:2053,MONDO:MONDO:0008647|na"
    assert df.loc[0, "PhenotypeList"] == "Disease A|not provided"
    assert df.loc[1, "GeneID"] == "-1"                             # multi-gene record is never selected by GeneID
    conds = CV.parse_conditions(df.loc[0, "PhenotypeIDS"], df.loc[0, "PhenotypeList"])
    assert conds[0]["omim"] == ["OMIM:193700"] and conds[0]["orpha"] == ["ORPHA:2053"] and conds[0]["mondo"] == ["MONDO:0008647"]
    assert conds[1] == {"omim": [], "orpha": [], "mondo": [], "name": "not provided"}


# ============================================================================= GWAS arithmetic
def _synthetic_gwas():
    snps = pd.DataFrame({"chr": [1, 1, 1, 1, 1, 1, 2, 2, 2],
                         "pos": [90, 100, 150, 200, 210, 5000, 100, 100, 300],
                         "p": [0.5, 0.01, 0.2, 1e-6, 0.9, 0.03, 0.4, 0.05, 1.0]})
    genes = pd.DataFrame({"hgnc_id": ["HGNC:1", "HGNC:2", "HGNC:3", "HGNC:4"], "symbol": list("ABCD"),
                          "ensembl_gene_id": ["E1", "E2", "E3", "E4"], "chr": [1, 1, 2, 3],
                          "start": [110, 4000, 150, 10], "end": [190, 4500, 250, 20], "length": [81, 501, 101, 11]})
    return snps, genes


def test_gene_aggregation_arithmetic_on_synthetic_fixture():
    snps, genes = _synthetic_gwas()
    g = G.aggregate(snps, genes, window=10, min_snps=2).set_index("symbol")
    chi = lambda p: st.chi2.isf(np.array(p), 1)
    # gene A: window [100, 200] inclusive -> SNPs at 100, 150, 200
    assert g.loc["A", "n_snps"] == 3
    assert g.loc["A", "mean_chi2"] == pytest.approx(chi([0.01, 0.2, 1e-6]).mean(), rel=1e-12)
    assert g.loc["A", "min_p"] == 1e-6 and g.loc["A", "scored"]
    assert g.loc["B", "n_snps"] == 0 and not g.loc["B", "scored"] and np.isnan(g.loc["B", "mean_chi2"])
    # gene C on chr2: window [140, 260] -> no SNP (100 and 300 are outside); chromosomes are not mixed
    assert g.loc["C", "n_snps"] == 0
    g2 = G.aggregate(snps, genes, window=50, min_snps=2).set_index("symbol")
    assert g2.loc["C", "n_snps"] == 3                              # duplicated position counted twice + 300
    assert g2.loc["C", "mean_chi2"] == pytest.approx(chi([0.4, 0.05, 1.0]).mean(), rel=1e-12)
    assert g2.loc["C", "min_p"] == 0.05
    assert g2.loc["A", "n_snps"] == 5 and g2.loc["D", "n_snps"] == 0
    g3 = G.aggregate(snps, genes, window=50, min_snps=4).set_index("symbol")
    assert g3.loc["A", "scored"] and not g3.loc["C", "scored"] and np.isnan(g3.loc["C", "min_p"])


def test_read_sumstats_qc_on_synthetic_file(tmp_path):
    p = tmp_path / "s.tsv.gz"                         # SYNTHETIC summary statistics
    with gzip.open(p, "wt") as fh:
        fh.write("variant_id\tp_value\tchromosome\tbase_pair_location\n"
                 "rs1\t0.5\t1\t100\nrs2\t0\t2\t200\nrs3\tNA\t3\t300\nrs4\t0.1\tX\t400\nrs5\t1.2\t4\t500\nrs6\t1e-400\t22\t600\n")
    snps, qc = G.read_sumstats(p, "\t", {"chr": "chromosome", "pos": "base_pair_location", "p": "p_value", "rsid": "variant_id"})
    assert qc["rows"] == 6 and qc["non_autosomal_or_unparsed_chr"] == 1 and qc["invalid_p_or_position"] == 2
    assert qc["snps_used"] == 3 and qc["p_below_floor"] == 2
    assert snps["rsid"].tolist() == ["rs1", "rs2", "rs6"] and snps["p"].min() == G.P_FLOOR
    assert (snps["p"] > 0).all() and (snps["p"] <= 1).all()


def test_build_verification_helpers_on_synthetic_tables():
    a = pd.DataFrame({"chr": [1, 1, 2, 2], "pos": [100, 200, 300, 1400], "p": [0.5, 1e-9, 0.2, 0.3],
                      "rsid": ["rs1", "rs2", "1:300", "rs4"]})                  # SYNTHETIC
    b = pd.DataFrame({"chr": [1, 2, 2, 3], "pos": [100, 300, 2400, 100], "p": [0.1] * 4})
    ov = G.position_overlap(a, b)
    assert ov["fraction_positions_shared"] == 0.5 and ov["fraction_shared_after_1kb_shift"] == 0.25
    sent = G.sentinel_rsids(a, n=10)
    assert sent["rsid"].tolist() == ["rs1", "rs2", "rs4"]                      # only rsIDs, deterministic order
    genes = pd.DataFrame({"symbol": ["NEAR", "FAR", "OTHERCHR"], "chr": [1, 1, 2], "start": [150_000, 900_000, 100],
                          "end": [160_000, 950_000, 500]})
    top = G.top_locus(a, genes)
    assert (top["chr"], top["pos"], top["p"]) == (1, 200, 1e-9) and top["genes_within_250kb_in_grch37_model"] == ["NEAR"]


def test_inverse_normal_transform_and_score_columns():
    x = pd.Series([3.0, 1.0, np.nan, 2.0, 2.0])
    z = G.inverse_normal(x)
    assert np.isnan(z[2]) and z[1] < z[3] == z[4] < z[0]
    assert z.dropna().sum() == pytest.approx(0.0, abs=1e-12)
    rng = np.random.default_rng(SEED)                 # SYNTHETIC gene table
    n = 500
    g = pd.DataFrame({"length": rng.integers(1000, 1_000_000, n), "n_snps": rng.integers(0, 3000, n)})
    g["scored"] = g["n_snps"] >= 5
    g["mean_chi2"] = np.where(g["scored"], rng.chisquare(5, n) / 5, np.nan)
    g["min_p"] = np.where(g["scored"], rng.random(n) ** (g["n_snps"].clip(lower=1) / 50), np.nan)
    s = G.add_scores(g)
    sc = s[s["scored"]]
    X = np.column_stack([np.ones(len(sc)), sc["log10_n_snps"], sc["log10_n_snps"] ** 2, sc["log10_length"]])
    assert np.abs(X.T @ sc["minp_adj"].to_numpy()).max() < 1e-6    # residual orthogonal to SNP count and length
    assert s.loc[~s["scored"], ["minp_adj", "int_mean_chi2", "int_minp_adj"]].isna().all().all()


def _synthetic_gene_scores(n=3000, shift=0.0, seed=SEED):
    rng = np.random.default_rng(seed)
    g = pd.DataFrame({"length": rng.integers(2000, 500_000, n), "n_snps": rng.integers(5, 2000, n)})
    g["scored"] = True
    in_set = np.zeros(n, bool)
    in_set[rng.choice(n, 150, replace=False)] = True
    g["mean_chi2"] = rng.chisquare(4, n) / 4 + 0.0002 * np.sqrt(g["n_snps"]) + shift * in_set
    g["min_p"] = rng.random(n)
    return G.add_scores(g), in_set


def test_competitive_regression_matches_statsmodels_and_detects_planted_shift():
    g, in_set = _synthetic_gene_scores(shift=0.6)     # SYNTHETIC planted enrichment
    res = G.compare_sets(g, in_set, ~in_set, "mean_chi2", B=999)
    X = sm.add_constant(np.column_stack([in_set.astype(float), g["log10_length"], g["log10_n_snps"]]))
    fit = sm.OLS(g["int_mean_chi2"].to_numpy(), X).fit(cov_type="HC3")
    assert res["regression_beta"] == pytest.approx(fit.params[1], rel=1e-10)
    assert res["regression_p_one_sided"] == pytest.approx(st.norm.sf(fit.tvalues[1]), rel=1e-8)
    assert res["regression_p_one_sided"] < 1e-6 and res["mannwhitney_p_one_sided"] < 1e-6
    assert res["perm_p_one_sided"] == pytest.approx(1 / 1000)
    assert res["n_set"] == 150 and res["n_ref"] == 2850
    # vectorised HC3 equals statsmodels
    z = G.indicator_z_hc3(g["int_mean_chi2"].to_numpy(), X[:, [0, 2, 3]], in_set[None, :].astype(float))
    assert z[0] == pytest.approx(fit.tvalues[1], rel=1e-8)
    # too few genes: reported, no p-value
    few = np.zeros(len(g), bool)
    few[:3] = True
    out = G.compare_sets(g, few, ~few, "mean_chi2", B=99)
    assert out["status"].startswith("not assessed") and "regression_p_one_sided" not in out


def test_competitive_tests_are_calibrated_under_the_null():
    ps_reg, ps_perm, ps_mw = [], [], []
    for seed in range(120):                           # SYNTHETIC null gene sets
        g, in_set = _synthetic_gene_scores(n=800, shift=0.0, seed=seed)
        r = G.compare_sets(g, in_set, ~in_set, "mean_chi2", B=199, seed=seed)
        ps_reg.append(r["regression_p_one_sided"]); ps_perm.append(r["perm_p_one_sided"]); ps_mw.append(r["mannwhitney_p_one_sided"])
    for v in (ps_reg, ps_perm, ps_mw):
        v = np.array(v)
        assert (v > 0).all() and (v <= 1).all()
        assert (v < 0.05).mean() <= 0.05 + 4 * np.sqrt(0.05 * 0.95 / len(v))
        assert st.kstest(v, "uniform").pvalue > 1e-4
    g, _ = _synthetic_gene_scores(n=800)
    cal = G.calibration(g, np.ones(len(g), bool), 100, "mean_chi2", n_draws=400)
    assert 0.0 < cal["fraction_p_below_0.05"] < 0.12


# ============================================================================= real outputs: schemas and invariants
def test_result_files_exist_and_schemas(coords):
    for f in RESULT_FILES:
        assert (OUT / f).exists(), f
    assert list(coords.columns) == M3.COORD_COLUMNS
    assert coords["position"].dtype.kind == "i" and coords["clinvar_variation_id"].dtype.kind == "i"
    assert coords[["x", "y", "z", "plddt"]].dtypes.map(lambda d: d.kind == "f").all()
    assert coords["model_id"].str.match(r"^AF-[A-Z0-9]+-F\d+$").all()
    ex = pd.read_csv(OUT / "exploratory_disease_entity_separation.csv")
    assert list(ex.columns) == M3.EXPLORATORY_COLUMNS
    assert ex["analysis"].str.contains("post hoc exploratory").all() if len(ex) else True
    sp = pd.read_csv(OUT / "spatial_clustering.csv")
    assert list(sp.columns) == M3.SPATIAL_COLUMNS
    assert set(sp["analysis"]) == set(M3.ANALYSES) and set(sp["gene"]) == set(CV.HUBS)
    assert len(sp) == len(M3.ANALYSES) * len(CV.HUBS)
    assert sp["status"].isin(["assessed", "not assessable"]).all()
    gl = pd.read_parquet(OUT / "gwas_gene_level.parquet")
    for c in ("study", "hgnc_id", "symbol", "ensembl_gene_id", "chr", "start", "end", "length", "n_snps", "mean_chi2",
              "min_p", "scored", "minp_adj", "int_mean_chi2", "int_minp_adj", "partition", "top200_candidate"):
        assert c in gl.columns, c
    assert set(gl["study"]) == set(G.STUDIES)
    t = json.loads((OUT / "m3_targets.json").read_text())
    assert len(t) >= 3
    for name, v in t.items():
        assert set(v) >= {"observed", "met", "status"} and isinstance(v["met"], bool)
        assert v["status"] in ("met", "unmet", "not assessed", "not assessable")
        assert v["met"] == (v["status"] == "met")
    e = json.loads((OUT / "ais_gwas_enrichment.json").read_text())
    assert e["heritability_enrichment"]["status"] == "not assessed"     # never relabelled as a gene-set test
    assert set(e["studies"]) == set(G.STUDIES)
    src = json.loads((OUT / "gwas_sources.json").read_text())
    for acc in G.STUDIES:
        s = src["analysed"][acc]["qc"]["source"]
        assert s["md5_verified_against_publisher"] is True and len(s["sha256"]) == 64


def test_spatial_table_invariants(coords):
    sp = pd.read_csv(OUT / "spatial_clustering.csv")
    pcols = [c for c in sp.columns if c.startswith("p_")]
    a = sp[sp["status"] == "assessed"]
    na = sp[sp["status"] == "not assessable"]
    assert na[pcols].isna().all().all()                            # counts only, never a p-value
    assert (na[["n_scoliosis_positive", "n_contracture_only"]].min(axis=1) < S3.MIN_POSITIONS).all()
    if len(a):
        v = a[pcols].to_numpy(dtype=float)
        assert np.isfinite(v).all() and (v > 0).all() and (v <= 1).all()
        assert (v[:, [pcols.index(c) for c in pcols if not c.endswith(("holm", "bh"))]] >= 1 / (S3.B_PERM + 1) - 1e-12).all()
        assert (a["p_sep_3d_holm"] >= a["p_sep_3d"] - 1e-12).all()
        assert (a[["n_scoliosis_positive", "n_contracture_only"]].min(axis=1) >= S3.MIN_POSITIONS).all()
        assert (a["pairs_assessed_3d"] <= a["pairs_total"]).all() and (a["pairs_assessed_3d"] > 0).all()
        assert np.allclose(a["T_sep_3d"], a["mean_between_3d"] - a["mean_within_3d"])
    # unlabelled and mixed alleles never enter the primary two-class test
    prim = sp[sp["analysis"] == "primary"].set_index("gene")
    for gene, v in coords.groupby("gene"):
        lab = v[v["label"].isin(M3.LABELS)]
        per_pos = lab.groupby("position")["label"].nunique()
        assert prim.loc[gene, "n_positions_both_classes_excluded"] == int((per_pos > 1).sum())
        single = per_pos[per_pos == 1].index
        cls = lab[lab["position"].isin(single)].drop_duplicates("position")["label"].value_counts()
        assert prim.loc[gene, "n_scoliosis_positive"] == cls.get("scoliosis_positive", 0)
        assert prim.loc[gene, "n_contracture_only"] == cls.get("contracture_only", 0)


def test_filter_counts_are_monotone_and_consistent(coords):
    fc = json.loads((OUT / "variant_filter_counts.json").read_text())
    assert set(fc["per_gene"]) == set(CV.HUBS)
    for gene, c in fc["per_gene"].items():
        chain = [c["rows_geneid_all_assemblies"], c["rows_grch38"], c["pathogenic_or_likely_pathogenic"],
                 c["single_amino_acid_substitution"], c["unique_variation_ids_missense"], c["retained_variants"]]
        assert all(a >= b for a, b in zip(chain, chain[1:])), (gene, chain)
        rc = c["reference_residue_check"]
        assert rc["reference_matches"] + rc["reference_mismatches"] == rc["missense_variants"] == c["unique_variation_ids_missense"]
        assert c["retained_variants"] == rc["reference_matches"] == int((coords["gene"] == gene).sum())
        assert sum(c["retained_labels"].values()) == c["retained_variants"]
    assert fc["structures"].keys() == fc["per_gene"].keys()


def test_gwas_gene_level_invariants():
    gl = pd.read_parquet(OUT / "gwas_gene_level.parquet")
    sc = gl[gl["scored"]]
    assert (sc["n_snps"] >= G.MIN_SNPS).all() and (gl.loc[~gl["scored"], "n_snps"] < G.MIN_SNPS).all()
    assert (sc["mean_chi2"] >= 0).all() and np.isfinite(sc["mean_chi2"]).all()
    assert (sc["min_p"] > 0).all() and (sc["min_p"] <= 1).all()
    assert gl.loc[~gl["scored"], ["mean_chi2", "min_p", "minp_adj"]].isna().all().all()
    assert sc["chr"].between(1, 22).all() and (sc["end"] >= sc["start"]).all()
    assert not gl.duplicated(["study", "hgnc_id"]).any()
    in_mhc = (gl["chr"] == G.MHC[0]) & (gl["end"] >= G.MHC[1]) & (gl["start"] <= G.MHC[2])
    assert not in_mhc.any()
    for acc, d in gl.groupby("study"):
        z = d.loc[d["scored"], "int_mean_chi2"]
        assert abs(z.mean()) < 1e-3 and abs(z.std() - 1) < 0.01
        # a gene's minimum p cannot exceed what its mean chi-square implies: chi2(min p) >= mean chi2
        assert (st.chi2.isf(d.loc[d["scored"], "min_p"], 1) >= d.loc[d["scored"], "mean_chi2"] - 1e-6).all()
        assert d["top200_candidate"].sum() <= M3.TOP_K
        assert not (d["top200_candidate"] & (d["partition"] != "background")).any()   # candidates are novel genes
    harm = pd.read_parquet(PROCESSED / "harmonized_gene_sets.parquet").set_index("hgnc_id")["partition"]
    m = gl[gl["partition"] != "background"].drop_duplicates("hgnc_id")
    assert (harm.loc[m["hgnc_id"]].to_numpy() == m["partition"].to_numpy()).all()      # sets joined on HGNC IDs


def test_enrichment_p_values_and_counts():
    e = json.loads((OUT / "ais_gwas_enrichment.json").read_text())
    for acc, s in e["studies"].items():
        for name, comp in s["comparisons"].items():
            for stat, r in comp.items():
                assert r["n_set"] <= r["n_set_requested"] and r["n_ref"] <= r["n_ref_requested"]
                if r["status"] != "assessed":
                    continue
                for k in ("mannwhitney_p_one_sided", "regression_p_one_sided", "perm_p_one_sided"):
                    assert 0 < r[k] <= 1, (acc, name, stat, k)
                assert r["perm_p_one_sided"] >= 1 / (G.B_PERM + 1) - 1e-12
                assert 0 <= r["auc"] <= 1
                # internal consistency: the sign of the regression effect agrees with its one-sided p
                assert (r["regression_beta"] > 0) == (r["regression_p_one_sided"] < 0.5)
        for c in s["calibration"].values():
            assert 0 <= c["fraction_p_below_0.05"] <= 1


def test_cached_files_match_manifest_hashes():
    man = json.loads((EXTERNAL.parent / "MANIFEST.json").read_text())
    checked = 0
    for name, entry in man.items():
        if not name.startswith(("clinvar/", "hpo/", "alphafold/", "uniprot/", "gwas/")):
            continue
        p = EXTERNAL / name
        if entry.get("stored") is False or not p.exists() or p.stat().st_size > 20_000_000:
            continue                                   # archives read by range requests / large files hashed at download
        assert F.sha256_file(p) == entry["sha256"], name
        checked += 1
    assert checked >= 40                               # models, UniProt entries, HPO, ClinVar extract, GWAS metadata


def test_runner_reproduces_every_result_file_from_cache(tmp_path):
    M3.run(tmp_path)
    for f in RESULT_FILES:
        assert (tmp_path / f).read_bytes() == (OUT / f).read_bytes(), f
    assert sorted(p.name for p in tmp_path.iterdir()) == sorted(RESULT_FILES)
