"""M21 S10: ligand pocket of an experimental complex structure and its conservation across paralogues.

Pocket = polymer residues with a heavy atom within ``cutoff`` angstrom of a heavy atom of the ligand. Residues are
mapped to other sequences through a local pairwise alignment of the structure's polymer sequence (mmCIF
``_entity_poly.pdbx_seq_one_letter_code_can``) to each target sequence. Research hypothesis only.
"""
from __future__ import annotations

import io

import numpy as np
import pandas as pd

POCKET_CUTOFF = 4.5
GAP_OPEN, GAP_EXTEND = -10.0, -0.5


def read_fasta(text: str) -> tuple[str, str]:
    lines = text.strip().splitlines()
    return lines[0][1:], "".join(l.strip() for l in lines[1:])


def cif_tables(text: str) -> dict:
    from Bio.PDB.MMCIF2Dict import MMCIF2Dict
    return MMCIF2Dict(io.StringIO(text))


def atom_table(cif: dict) -> pd.DataFrame:
    cols = {"group": "_atom_site.group_PDB", "element": "_atom_site.type_symbol", "atom": "_atom_site.label_atom_id",
            "alt": "_atom_site.label_alt_id", "comp": "_atom_site.label_comp_id", "asym": "_atom_site.auth_asym_id",
            "label_seq": "_atom_site.label_seq_id", "auth_seq": "_atom_site.auth_seq_id",
            "x": "_atom_site.Cartn_x", "y": "_atom_site.Cartn_y", "z": "_atom_site.Cartn_z",
            "model": "_atom_site.pdbx_PDB_model_num", "entity": "_atom_site.label_entity_id"}
    a = pd.DataFrame({k: cif[v] for k, v in cols.items()})
    for c in ("x", "y", "z"):
        a[c] = a[c].astype(float)
    a = a[a["model"] == a["model"].iloc[0]]
    return a[a["element"] != "H"].reset_index(drop=True)


def entity_sequence(cif: dict, entity_id: str) -> str:
    ids = cif["_entity_poly.entity_id"]
    seq = cif["_entity_poly.pdbx_seq_one_letter_code_can"][ids.index(str(entity_id))]
    return "".join(seq.split())


def pocket_residues(atoms: pd.DataFrame, ligand: str, chain: str, cutoff: float = POCKET_CUTOFF) -> pd.DataFrame:
    """Polymer residues of ``chain`` within ``cutoff`` of ligand ``ligand`` (all copies bound to that chain)."""
    lig = atoms[(atoms["comp"] == ligand) & (atoms["asym"] == chain) & (atoms["group"] == "HETATM")]
    pol = atoms[(atoms["group"] == "ATOM") & (atoms["asym"] == chain)]
    if lig.empty or pol.empty:
        raise ValueError(f"ligand {ligand} or chain {chain} not found")
    d = np.linalg.norm(pol[["x", "y", "z"]].to_numpy()[:, None, :] - lig[["x", "y", "z"]].to_numpy()[None, :, :],
                       axis=2)
    pol = pol.assign(dmin=d.min(axis=1), contact=(d <= cutoff).any(axis=1))
    g = pol.groupby(["label_seq", "auth_seq", "comp", "entity"], sort=False).agg(
        min_distance=("dmin", "min"), n_atoms_in_contact=("contact", "sum")).reset_index()
    g = g[g["min_distance"] <= cutoff].copy()
    g["label_seq"], g["auth_seq"] = g["label_seq"].astype(int), g["auth_seq"].astype(int)
    return g.sort_values("label_seq").reset_index(drop=True)


def local_map(query: str, target: str) -> tuple[np.ndarray, float]:
    """1-based position in ``target`` aligned to each position of ``query`` (0 = unaligned or gap), and the score.
    Local alignment, BLOSUM62, affine gaps."""
    from Bio.Align import PairwiseAligner, substitution_matrices
    al = PairwiseAligner()
    al.mode = "local"
    al.substitution_matrix = substitution_matrices.load("BLOSUM62")
    al.open_gap_score, al.extend_gap_score = GAP_OPEN, GAP_EXTEND
    best = al.align(query, target)[0]
    out = np.zeros(len(query), dtype=int)
    for (q0, q1), (t0, t1) in zip(*best.aligned):
        out[q0:q1] = np.arange(t0, t1) + 1
    return out, float(best.score)


def conservation(pocket: pd.DataFrame, struct_seq: str, targets: dict[str, str], reference: str) -> pd.DataFrame:
    """Long table: one row per pocket residue and target sequence. ``targets`` = {name: sequence}."""
    rows = []
    maps = {name: local_map(struct_seq, seq)[0] for name, seq in targets.items()}
    for r in pocket.itertuples():
        q = struct_seq[r.label_seq - 1]
        ref_pos = maps[reference][r.label_seq - 1]
        ref_res = targets[reference][ref_pos - 1] if ref_pos else ""
        for name, seq in targets.items():
            pos = int(maps[name][r.label_seq - 1])
            res = seq[pos - 1] if pos else ""
            rows.append({"pocket_label_seq": r.label_seq, "pocket_auth_seq": r.auth_seq, "structure_residue": q,
                         "target": name, "target_position": pos if pos else np.nan, "target_residue": res,
                         "aligned": bool(pos), "identical_to_structure": bool(pos) and res == q,
                         f"identical_to_{reference}": bool(pos) and bool(ref_pos) and res == ref_res})
    return pd.DataFrame(rows)


def motor_identity(struct_seq: str, a: str, b: str) -> float:
    """Sequence identity of two targets over the structure positions aligned in both."""
    ma, mb = local_map(struct_seq, a)[0], local_map(struct_seq, b)[0]
    both = (ma > 0) & (mb > 0)
    if not both.any():
        return np.nan
    return float(np.mean([a[i - 1] == b[j - 1] for i, j in zip(ma[both], mb[both])]))
