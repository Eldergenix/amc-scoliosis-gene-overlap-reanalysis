"""M21: wrappers for two open-source folding-stability predictors that run locally on CPU.

ThermoMPNN (Dieckhaus et al. 2024, PNAS 121:e2314853121; MIT licence; code and weights cached under
data/raw/external/thermompnn/ at a pinned commit) needs PyTorch and is run in the separate conda environment
``m21-stab``. EvoEF2 (Huang, Pearce and Zhang 2020, Bioinformatics 36:1135; MIT licence file; source tarball cached
under data/raw/external/evoef2/) is compiled outside the repository; its executable is passed as a path.

Sign convention of every ddG in this module: **positive = destabilising** (ThermoMPNN's own convention, see
``datasets.ddgBenchDataset`` which multiplies the S669 values by -1; EvoEF2: total energy of the mutant model minus
total energy of the repaired wild type).

Pure-Python helpers (PDB cleaning, index maps, parsing of EvoEF2 output) have no heavy dependency and are unit-tested
in the ``amcsc`` environment; the functions that call a predictor import their dependencies lazily.
"""
from __future__ import annotations

import gzip
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

from . import EXTERNAL

TM_DIR = EXTERNAL / "thermompnn"
TM_COMMIT = "370f76ec62bd929f7425e311d8df04a0d094990f"
EVOEF2_COMMIT = "38df01d305ed728ef067c3e0d22072058f33e255"
EVOEF2_TARBALL = f"evoef2/EvoEF2-{EVOEF2_COMMIT[:12]}.tar.gz"
ALPHABET = "ACDEFGHIKLMNPQRSTVWYX"          # ThermoMPNN / ProteinMPNN output alphabet
AA20 = ALPHABET[:20]
THREE2ONE = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G",
             "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
             "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V"}


# ----------------------------------------------------------------------------- PDB helpers (no heavy dependency)
def read_text(path) -> str:
    raw = Path(path).read_bytes()
    return gzip.decompress(raw).decode() if str(path).endswith(".gz") else raw.decode("utf-8", "ignore")


def clean_pdb_chain(text: str, chain: str) -> tuple[str, list[tuple[int, str, str]]]:
    """First model, one chain, protein ATOM records (selenomethionine converted to methionine), first alternate
    location only. Returns (PDB text, [(residue number, insertion code, three-letter name), ...] in file order)."""
    out, residues, seen_atoms, first_alt = [], [], set(), {}
    for line in text.splitlines():
        rec = line[:6]
        if rec == "ENDMDL":
            break
        if rec == "HETATM" and line[17:20] == "MSE":
            line = "ATOM  " + line[6:17] + "MET" + line[20:]
            if line[12:16].strip() == "SE":
                line = line[:12] + " SD " + line[16:76] + " S" + line[78:]
            rec = "ATOM  "
        if rec != "ATOM  " or line[21] != chain or line[17:20] not in THREE2ONE:
            continue
        key = (int(line[22:26]), line[26].strip())
        alt = line[16]
        if alt != " ":
            if first_alt.setdefault(key, alt) != alt:
                continue
            line = line[:16] + " " + line[17:]
        atom = (key, line[12:16])
        if atom in seen_atoms:
            continue
        seen_atoms.add(atom)
        if not residues or residues[-1][:2] != key:
            if any(r[:2] == key for r in residues):
                continue                      # residue number re-used later in the chain: keep the first occurrence
            residues.append((key[0], key[1], line[17:20]))
        out.append(line[:80])
    return "\n".join(out) + "\nEND\n", residues


def seq_index_map(residues) -> dict[tuple[int, str], int]:
    """Index of each residue in the sequence that ``protein_mpnn_utils.alt_parse_PDB`` builds: the sequence runs
    from the lowest to the highest residue number, a missing number takes one gap position, and residues that share
    a number are ordered by insertion code."""
    by_num: dict[int, list[str]] = {}
    for num, ins, _ in residues:
        by_num.setdefault(num, []).append(ins)
    idx, out = 0, {}
    for num in range(min(by_num), max(by_num) + 1):
        if num in by_num:
            for ins in sorted(by_num[num]):
                out[(num, ins)] = idx
                idx += 1
        else:
            idx += 1
    return out


def parse_mutation(mut: str) -> tuple[str, int, str, str]:
    """'S11A' or 'G44AD' (insertion code) -> (wild type, residue number, insertion code, mutant)."""
    m = re.fullmatch(r"([A-Z])(-?\d+)([A-Za-z]?)([A-Z])", mut.strip())
    if not m:
        raise ValueError(f"cannot parse mutation {mut!r}")
    return m.group(1), int(m.group(2)), m.group(3), m.group(4)


# ----------------------------------------------------------------------------- ThermoMPNN (environment m21-stab)
def load_thermompnn(tm_dir: Path = TM_DIR):
    """ThermoMPNN default model (frozen ProteinMPNN v_48_020 + trained head), CPU, evaluation mode."""
    import torch
    from omegaconf import OmegaConf
    if str(tm_dir) not in sys.path:
        sys.path.insert(0, str(tm_dir))
    from transfer_model import TransferModel
    cfg = OmegaConf.create({"platform": {"thermompnn_dir": str(tm_dir)},
                            "model": {"hidden_dims": [64, 32], "subtract_mut": True, "num_final_layers": 2,
                                      "freeze_weights": True, "load_pretrained": True, "lightattn": True}})
    torch.manual_seed(42)
    model = TransferModel(cfg)
    ck = torch.load(tm_dir / "models" / "thermoMPNN_default.pt", map_location="cpu", weights_only=False)
    state = {k[len("model."):]: v for k, v in ck["state_dict"].items() if k.startswith("model.")}
    model.load_state_dict(state, strict=True)
    return model.eval()


def thermompnn_matrix(model, pdb_text: str, chain: str):
    """ddG (kcal/mol, positive = destabilising) of every substitution at every position of one chain.
    Returns (parsed dict of alt_parse_PDB, sequence with '-' at gaps, array [L, 21] in ALPHABET order)."""
    import torch
    from protein_mpnn_utils import alt_parse_PDB, tied_featurize
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, "model.pdb")
        Path(p).write_text(pdb_text)
        pdb = alt_parse_PDB(p, [chain])
    with torch.no_grad():
        feats = tied_featurize([pdb[0]], "cpu", None, None, None, None, None, None, ca_only=False)
        X, S, mask, _, chain_M, chain_enc = feats[:6]
        residue_idx = feats[12]
        all_hid, embed, _ = model.prot_mpnn(X, S, mask, chain_M, residue_idx, chain_enc, None)
        hid = torch.cat(all_hid[:model.num_final_layers], -1)[0]
        lin = torch.cat([hid, embed[0]], -1)                         # [L, 384]
        x = lin.unsqueeze(-1)                                        # each position as a length-1 "sequence"
        la = model.light_attention
        o = la.feature_convolution(x) * la.softmax(la.attention_convolution(x))
        out = model.ddg_out(model.both_out(o.squeeze(-1)).unsqueeze(-1)).squeeze(-1)   # [L, 21]
        seq = pdb[0]["seq"]
        wt = torch.tensor([ALPHABET.index(a) if a in ALPHABET else 20 for a in seq])
        ddg = out - out[torch.arange(len(seq)), wt].unsqueeze(-1)
    return pdb, seq, ddg.numpy().astype(np.float64)


def thermompnn_reference(model, pdb, mutations):
    """The repository's own forward pass (one Mutation object per substitution); used to verify the vectorised
    version. ``mutations`` = [(index, wild type, mutant), ...]."""
    import torch
    from types import SimpleNamespace          # TransferModel.forward reads position, wildtype and mutation only
    with torch.no_grad():
        pred, _ = model(pdb, [SimpleNamespace(position=i, wildtype=w, mutation=m) for i, w, m in mutations])
    return np.array([float(p["ddG"].item()) for p in pred])


def thermompnn_table(model, pdb_text: str, chain: str, mutations) -> pd.DataFrame:
    """Rows for ``mutations`` = iterable of 'S11A' strings in the numbering of the file; unmapped rows get NaN."""
    clean, residues = clean_pdb_chain(pdb_text, chain)
    rows = []
    if not residues:
        return pd.DataFrame([{"mutation": m, "ddg": np.nan, "status": "chain not found"} for m in mutations])
    imap = seq_index_map(residues)
    _, seq, ddg = thermompnn_matrix(model, clean, chain)
    for m in mutations:
        wt, num, ins, mt = parse_mutation(m)
        i = imap.get((num, ins))
        if i is None:
            rows.append({"mutation": m, "ddg": np.nan, "status": "residue not in structure"})
        elif seq[i] != wt:
            rows.append({"mutation": m, "ddg": np.nan, "status": f"wild-type mismatch (structure has {seq[i]})"})
        else:
            rows.append({"mutation": m, "ddg": float(ddg[i, ALPHABET.index(mt)]), "status": "ok"})
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------- EvoEF2
TOTAL_RE = re.compile(r"^Total\s*=\s*(-?\d+(?:\.\d+)?)\s*$", re.M)


def parse_evoef2_total(stdout: str) -> float:
    m = TOTAL_RE.findall(stdout)
    if not m:
        raise ValueError("no 'Total =' line in EvoEF2 output")
    return float(m[-1])


def _run(exe, args, cwd, timeout):
    r = subprocess.run([str(exe)] + args, cwd=cwd, capture_output=True, text=True, timeout=timeout)
    return r.stdout


def evoef2_ddg(exe, pdb_text: str, chain: str, mutations, timeout: float = 3600.0) -> pd.DataFrame:
    """EvoEF2 stability change for single substitutions of one chain.

    Protocol (EvoEF2 README): RepairStructure once; for each substitution BuildMutant on the repaired model;
    ddG = ComputeStability(mutant model) - ComputeStability(repaired wild type). Units: EvoEF2 energy units.
    """
    clean, residues = clean_pdb_chain(pdb_text, chain)
    have = {(n, i): THREE2ONE[r] for n, i, r in residues}
    rows = []
    # EvoEF2 copies its own path into a short fixed buffer: it is called through a short relative path from a
    # scratch directory created next to its source directory.
    with tempfile.TemporaryDirectory(dir=Path(exe).resolve().parent.parent) as d:
        exe = os.path.relpath(Path(exe).resolve(), d)
        Path(d, "wt.pdb").write_text(clean)
        _run(exe, ["--command=RepairStructure", "--pdb=wt.pdb"], d, timeout)
        if not Path(d, "wt_Repair.pdb").exists():
            return pd.DataFrame([{"mutation": m, "ddg": np.nan, "status": "RepairStructure failed"} for m in mutations])
        e_wt = parse_evoef2_total(_run(exe, ["--command=ComputeStability", "--pdb=wt_Repair.pdb"], d, timeout))
        for m in mutations:
            wt, num, ins, mt = parse_mutation(m)
            if (num, ins) not in have:
                rows.append({"mutation": m, "ddg": np.nan, "status": "residue not in structure"})
                continue
            if have[(num, ins)] != wt:
                rows.append({"mutation": m, "ddg": np.nan,
                             "status": f"wild-type mismatch (structure has {have[(num, ins)]})"})
                continue
            if ins:
                rows.append({"mutation": m, "ddg": np.nan, "status": "insertion code not supported"})
                continue
            Path(d, "ind.txt").write_text(f"{wt}{chain}{num}{mt};\n")
            mdl = Path(d, "wt_Repair_Model_0001.pdb")
            if mdl.exists():
                mdl.unlink()
            try:
                _run(exe, ["--command=BuildMutant", "--pdb=wt_Repair.pdb", "--mutant_file=ind.txt"], d, timeout)
                e_mut = parse_evoef2_total(_run(exe, ["--command=ComputeStability", f"--pdb={mdl.name}"], d, timeout))
                rows.append({"mutation": m, "ddg": e_mut - e_wt, "status": "ok"})
            except Exception as exc:                                   # noqa: BLE001 - recorded, never substituted
                rows.append({"mutation": m, "ddg": np.nan, "status": f"failed: {type(exc).__name__}"})
    return pd.DataFrame(rows)
