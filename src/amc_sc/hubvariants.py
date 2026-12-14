"""M11 S8: AlphaMissense score and structural location (core / surface / interface) of the ClinVar hub variants
of M3 (MYH3, PIEZO2, RYR1, FBN2, TNNI2).

Core: relative solvent accessibility < 0.20 in the AlphaFold model that M3 used for the residue (Shrake-Rupley,
Biopython; maximum accessibilities of Tien et al. 2013 as shipped in Bio.PDB.DSSP.residue_max_acc['Wilke']).
Interface: residue listed by PDBe-KB as an interface residue of that UniProt accession in an experimental
structure. Monomer models overstate exposure for residues buried in complexes and near fragment ends.
"""
from __future__ import annotations

import gzip
import io
import json
import re

import numpy as np
import pandas as pd
from scipy import stats as st

from . import EXTERNAL
from . import m11_sources as SRC

RSA_CORE = 0.20
SR_PROBE, SR_POINTS = 1.40, 100
AA = set("ACDEFGHIKLMNPQRSTVWY")
TAG_PARTNERS = {"P42212": "green fluorescent protein (fusion tag, Aequorea victoria)"}
MIN_GROUP = 5
# class labels as given by the two sources, mapped to one vocabulary (no numeric cut-off is applied here)
AM_CLASS = {"LPath": "likely_pathogenic", "Amb": "ambiguous", "LBen": "likely_benign",
            "PATHOGENIC": "likely_pathogenic", "AMBIGUOUS": "ambiguous", "BENIGN": "likely_benign"}
FRAG_STEP = 200


def model_path(acc: str, fragment: int):
    d = EXTERNAL / "alphafold"
    pat = re.compile(rf"^AF-{acc}-F{int(fragment)}-model_v\d+\.pdb(\.gz)?$")
    hits = sorted(p for p in d.iterdir() if pat.match(p.name))
    if not hits:
        raise FileNotFoundError(f"AlphaFold model AF-{acc}-F{fragment} is not in the cache")
    return hits[0]


def model_text(path) -> str:
    raw = path.read_bytes()
    return gzip.decompress(raw).decode() if path.name.endswith(".gz") else raw.decode()


def residue_rsa(pdb_text: str) -> pd.DataFrame:
    """Per-residue solvent accessible area (A^2) and relative accessibility of one model."""
    from Bio.PDB import PDBParser
    from Bio.PDB.DSSP import residue_max_acc
    from Bio.PDB.SASA import ShrakeRupley
    s = PDBParser(QUIET=True).get_structure("m", io.StringIO(pdb_text))
    sr = ShrakeRupley(probe_radius=SR_PROBE, n_points=SR_POINTS)
    sr.compute(s[0], level="R")
    mx = residue_max_acc["Wilke"]
    rows = [(r.id[1], r.get_resname(), float(r.sasa), float(r.sasa) / mx[r.get_resname()] if r.get_resname() in mx
             else np.nan) for r in s[0].get_residues()]
    return pd.DataFrame(rows, columns=["resseq", "resname", "sasa", "rsa"])


def _rsa_task(acc: str, fragment: int, single: bool) -> pd.DataFrame:
    p = model_path(acc, fragment)
    t = residue_rsa(model_text(p))
    t["uniprot_pos"] = t["resseq"] + (0 if single else FRAG_STEP * (int(fragment) - 1))
    t["uniprot_acc"], t["fragment"], t["model_file"] = acc, int(fragment), p.name
    return t


def rsa_table(variants: pd.DataFrame, n_jobs: int = 1) -> pd.DataFrame:
    """RSA of every residue of every (accession, fragment) model used by the variants."""
    from joblib import Parallel, delayed
    keys = variants[["uniprot_acc", "fragment"]].drop_duplicates().sort_values(["uniprot_acc", "fragment"])
    n_frag = variants.groupby("uniprot_acc")["fragment"].max()
    single = {a: not any(p.name.endswith(".gz") and p.name.startswith(f"AF-{a}-F2-")
                         for p in (EXTERNAL / "alphafold").iterdir()) for a in n_frag.index}
    parts = Parallel(n_jobs=n_jobs)(delayed(_rsa_task)(a, int(f), single[a]) for a, f in
                                    zip(keys["uniprot_acc"], keys["fragment"]))
    return pd.concat(parts, ignore_index=True)


def uniprot_sequence(acc: str) -> str:
    return json.loads((EXTERNAL / "uniprot" / f"{acc}.json").read_text())["sequence"]["value"]


def alphamissense(variants: pd.DataFrame) -> pd.DataFrame:
    """AlphaMissense score per variant row: AlphaFold DB per-protein table where one exists (single-model
    proteins), EBI ProtVar otherwise; where both exist both are kept for a consistency check."""
    afdb = {}
    for acc in sorted(variants["uniprot_acc"].unique()):
        name = f"alphamissense/AF-{acc}-F1-aa-substitutions.csv.gz"
        if (EXTERNAL / name).exists():
            t = SRC.parse_alphamissense_afdb(SRC.read_gz_text(EXTERNAL / name))
            afdb[acc] = {(r.position, r.ref, r.alt): (r.am_pathogenicity, r.am_class) for r in t.itertuples()}
    seqs = {acc: uniprot_sequence(acc) for acc in variants["uniprot_acc"].unique()}
    rows = []
    for r in variants.itertuples(index=False):
        acc, pos = r.uniprot_acc, int(r.position)
        out = {"am_afdb": np.nan, "am_class_afdb": None, "am_protvar": np.nan, "am_class_protvar": None,
               "am_status": "ok"}
        if r.ref not in AA or r.alt not in AA:
            out["am_status"] = "not a single amino-acid substitution"
        elif pos < 1 or pos > len(seqs[acc]) or seqs[acc][pos - 1] != r.ref:
            out["am_status"] = "reference residue does not match the UniProt canonical sequence"
        else:
            if acc in afdb and (pos, r.ref, r.alt) in afdb[acc]:
                out["am_afdb"], out["am_class_afdb"] = afdb[acc][(pos, r.ref, r.alt)]
            p = EXTERNAL / f"protvar/score_{acc}_{pos}_{r.alt}.json.gz"
            if not p.exists():
                p = SRC.protvar_path(acc, pos, r.alt)
            pv = SRC.parse_protvar(SRC.read_gz_text(p))
            if pv:
                out["am_protvar"], out["am_class_protvar"] = pv["am_pathogenicity"], pv["am_class"]
            if np.isnan(out["am_afdb"]) and np.isnan(out["am_protvar"]):
                out["am_status"] = "no AlphaMissense score returned"
        use_afdb = not np.isnan(out["am_afdb"])
        out["am_pathogenicity"] = out["am_afdb"] if use_afdb else out["am_protvar"]
        out["am_source"] = ("AlphaFold DB per-protein table" if use_afdb else
                            "EBI ProtVar API" if not np.isnan(out["am_protvar"]) else "")
        cls = out["am_class_afdb"] if use_afdb else out["am_class_protvar"]
        if cls is not None and cls not in AM_CLASS:
            raise ValueError(f"unknown AlphaMissense class label {cls!r}")
        out["am_class"] = AM_CLASS.get(cls)
        rows.append(out)
    return pd.DataFrame(rows)


def interfaces(accs) -> tuple[dict, dict]:
    """PDBe-KB interface residues per accession: ({acc: DataFrame or None}, {acc: status})."""
    tabs, status = {}, {}
    for acc in accs:
        p = SRC.pdbe_interface_path(acc)
        if p.name.endswith(".nodata.json"):
            tabs[acc], status[acc] = None, "not assessed (PDBe-KB has no interface data for this accession)"
            continue
        t = SRC.parse_pdbe_interfaces(SRC.read_gz_text(p), acc)
        t["partners_non_tag"] = t["partners"].map(lambda s: ";".join(x for x in s.split(";") if x not in TAG_PARTNERS))
        tabs[acc] = t
        status[acc] = f"assessed ({int((t['partners_non_tag'] != '').sum())} interface residues, tag partners excluded)"
    return tabs, status


def annotate(variants: pd.DataFrame, n_jobs: int = 1) -> tuple[pd.DataFrame, dict]:
    v = variants.reset_index(drop=True).copy()
    am = alphamissense(v)
    rsa = rsa_table(v, n_jobs).set_index(["uniprot_acc", "fragment", "uniprot_pos"])
    key = list(zip(v["uniprot_acc"], v["fragment"].astype(int), v["position"].astype(int)))
    hit = rsa.reindex(key)
    v["rsa"] = hit["rsa"].to_numpy()
    v["sasa"] = hit["sasa"].to_numpy()
    v["model_residue"] = hit["resname"].to_numpy()
    tabs, istatus = interfaces(sorted(v["uniprot_acc"].unique()))
    part = []
    for acc, pos in zip(v["uniprot_acc"], v["position"].astype(int)):
        t = tabs[acc]
        if t is None:
            part.append(None)
        else:
            m = t.loc[t["position"] == pos, "partners_non_tag"]
            part.append(m.iloc[0] if len(m) else "")
    v["interface_partners"] = part
    v["interface_status"] = v["uniprot_acc"].map(istatus)
    v = pd.concat([v, am], axis=1)
    core = v["rsa"] < RSA_CORE
    is_if = v["interface_partners"].fillna("") != ""
    v["location_class"] = np.where(v["rsa"].isna(), "not assessed", np.where(is_if, "interface",
                                   np.where(core, "core", "surface")))
    v["buried_rsa_lt_0.20"] = np.where(v["rsa"].isna(), None, core)
    return v, istatus


def compare(v: pd.DataFrame) -> pd.DataFrame:
    """Exploratory, uncorrected: scoliosis-positive vs unlabelled variants, per gene and pooled."""
    rows = []
    for gene, g in list(v.groupby("gene", sort=True)) + [("all five hubs (pooled, not stratified)", v)]:
        a, b = g[g["label"] == "scoliosis_positive"], g[g["label"] == "unlabelled"]
        row = {"gene": gene, "n_scoliosis_positive": int(len(a)), "n_unlabelled": int(len(b)),
               "n_other_label": int(len(g) - len(a) - len(b)),
               "n_with_am_score": int(g["am_pathogenicity"].notna().sum()),
               "median_am_scoliosis_positive": float(a["am_pathogenicity"].median()) if a["am_pathogenicity"].notna().any() else None,
               "median_am_unlabelled": float(b["am_pathogenicity"].median()) if b["am_pathogenicity"].notna().any() else None,
               "n_am_likely_pathogenic": int((g["am_class"] == "likely_pathogenic").sum()),
               "n_am_ambiguous": int((g["am_class"] == "ambiguous").sum()),
               "n_am_likely_benign": int((g["am_class"] == "likely_benign").sum()),
               "n_core": int((g["location_class"] == "core").sum()), "n_surface": int((g["location_class"] == "surface").sum()),
               "n_interface": int((g["location_class"] == "interface").sum()),
               "interface_status": "; ".join(sorted(set(g["interface_status"]))) if gene in set(v["gene"]) else "per gene",
               "median_plddt": float(g["plddt"].median())}
        xa, xb = a["am_pathogenicity"].dropna(), b["am_pathogenicity"].dropna()
        if min(len(xa), len(xb)) >= MIN_GROUP:
            row["p_mannwhitney_am"] = float(st.mannwhitneyu(xa, xb, alternative="two-sided").pvalue)
        else:
            row["p_mannwhitney_am"] = None
        ca_, cb_ = a[a["rsa"].notna()], b[b["rsa"].notna()]
        if min(len(ca_), len(cb_)) >= MIN_GROUP:
            ta = [[int((ca_["rsa"] < RSA_CORE).sum()), int((ca_["rsa"] >= RSA_CORE).sum())],
                  [int((cb_["rsa"] < RSA_CORE).sum()), int((cb_["rsa"] >= RSA_CORE).sum())]]
            row["buried_share_scoliosis_positive"] = ta[0][0] / len(ca_)
            row["buried_share_unlabelled"] = ta[1][0] / len(cb_)
            row["p_fisher_buried"] = float(st.fisher_exact(ta)[1])
        else:
            row["buried_share_scoliosis_positive"] = row["buried_share_unlabelled"] = row["p_fisher_buried"] = None
        rows.append(row)
    return pd.DataFrame(rows)
