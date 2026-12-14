"""M21: runs the stability predictors and writes their raw output tables (intermediates under data/processed/).

These functions are the only part of M21 that needs PyTorch (ThermoMPNN, conda environment ``m21-stab``) or the
compiled EvoEF2 executable. ``amc_sc.m21.run()`` reads the tables written here and needs neither.
No function in this module reads a mechanism label.
"""
from __future__ import annotations

import re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from . import EXTERNAL, PROCESSED, RESULTS
from . import stabpred as SP

FRAG_STEP = 200                                   # AlphaFold DB fragment offset (as in M3 / M11)
S669_CSV = EXTERNAL / "thermompnn" / "data_all" / "testing" / "s669_clean_dir.csv"
S669_DIR = EXTERNAL / "rcsb" / "s669"
HUB_INPUT = PROCESSED / "m21_hub_prediction_input.csv"
HUB_TM = PROCESSED / "m21_hub_thermompnn.csv"
HUB_EV = PROCESSED / "m21_hub_evoef2.csv"
S669_TM = PROCESSED / "m21_s669_thermompnn.csv"
S669_EV = PROCESSED / "m21_s669_evoef2.csv"
SSM_MYH3 = PROCESSED / "m21_thermompnn_ssm_MYH3.parquet"
DEC = 4                                           # decimals kept for predictor output


def model_file(acc: str, fragment: int) -> Path:
    pat = re.compile(rf"^AF-{acc}-F{int(fragment)}-model_v\d+\.pdb(\.gz)?$")
    hits = sorted(p for p in (EXTERNAL / "alphafold").iterdir() if pat.match(p.name))
    if not hits:
        raise FileNotFoundError(f"AlphaFold model AF-{acc}-F{fragment} is not in the cache")
    return hits[0]


def n_fragments(acc: str) -> int:
    pat = re.compile(rf"^AF-{acc}-F(\d+)-model_v\d+\.pdb(\.gz)?$")
    return len({pat.match(p.name).group(1) for p in (EXTERNAL / "alphafold").iterdir() if pat.match(p.name)})


def hub_input() -> pd.DataFrame:
    """One row per unique (model, residue, substitution) of the 448 M3 alleles. Reads coordinates only."""
    cols = ["gene", "uniprot_acc", "position", "ref", "alt", "model_id", "fragment"]
    v = pd.read_parquet(RESULTS / "m3" / "variant_coordinates.parquet", columns=cols)
    # the UniProt-only alleles of M12 (secondary analysis S7); structural columns only, no label is read
    u = pd.read_parquet(PROCESSED / "m12_allele_labels.parquet",
                        columns=["gene", "uniprot_acc", "uniprot_position", "ref", "alt", "model_id",
                                 "in_clinvar_plp_m3"])
    u = u[~u["in_clinvar_plp_m3"]].rename(columns={"uniprot_position": "position"})
    u["fragment"] = u["model_id"].str.extract(r"-F(\d+)$")[0].astype(int)
    v = pd.concat([v, u[cols]], ignore_index=True)
    v["position"] = v["position"].astype(int)
    v = v.drop_duplicates().sort_values(["uniprot_acc", "fragment", "position", "alt"]).reset_index(drop=True)
    single = {a: n_fragments(a) == 1 for a in v["uniprot_acc"].unique()}
    v["model_file"] = [model_file(a, f).name for a, f in zip(v["uniprot_acc"], v["fragment"])]
    v["resseq"] = [int(p) - (0 if single[a] else FRAG_STEP * (int(f) - 1))
                   for a, f, p in zip(v["uniprot_acc"], v["fragment"], v["position"])]
    v["mutation"] = v["ref"] + v["resseq"].astype(str) + v["alt"]
    return v


def write_hub_input() -> pd.DataFrame:
    v = hub_input()
    v.to_csv(HUB_INPUT, index=False, lineterminator="\n")
    return v


def _finish(df: pd.DataFrame, path: Path, keys: list[str]) -> pd.DataFrame:
    df = df.sort_values(keys).reset_index(drop=True)
    df["ddg"] = df["ddg"].round(DEC)
    df.to_csv(path, index=False, lineterminator="\n")
    return df


# ----------------------------------------------------------------------------- ThermoMPNN
def run_thermompnn_hub() -> pd.DataFrame:
    inp = pd.read_csv(HUB_INPUT)
    model = SP.load_thermompnn()
    out = []
    for mf, g in inp.groupby("model_file", sort=True):
        text = SP.read_text(EXTERNAL / "alphafold" / mf)
        t = SP.thermompnn_table(model, text, "A", list(g["mutation"]))
        t.insert(0, "model_file", mf)
        out.append(t)
        if mf.startswith("AF-P11055-"):                         # full matrix of MYH3, kept for M22
            clean, residues = SP.clean_pdb_chain(text, "A")
            _, seq, ddg = SP.thermompnn_matrix(model, clean, "A")
            imap = SP.seq_index_map(residues)
            m = pd.DataFrame(np.round(ddg[:, :20], DEC), columns=[f"ddg_{a}" for a in SP.AA20])
            m.insert(0, "wild_type", list(seq))
            m.insert(0, "uniprot_position", [n for (n, _), _i in sorted(imap.items(), key=lambda kv: kv[1])])
            m.to_parquet(SSM_MYH3, index=False)
    return _finish(pd.concat(out, ignore_index=True), HUB_TM, ["model_file", "mutation"])


def s669_table() -> pd.DataFrame:
    s = pd.read_csv(S669_CSV, index_col=0)
    s["pdb_id"], s["chain"] = s["PDB"].str[:4], s["PDB"].str[4:]
    s["ddg_measured"] = -s["DDG"]                               # file: negative = destabilising
    return s.rename(columns={"MUT": "mutation"})[["pdb_id", "chain", "mutation", "ddg_measured"]]


def run_thermompnn_s669() -> pd.DataFrame:
    s = s669_table()
    model = SP.load_thermompnn()
    out = []
    for (pid, ch), g in s.groupby(["pdb_id", "chain"], sort=True):
        t = SP.thermompnn_table(model, SP.read_text(S669_DIR / f"{pid}.pdb"), ch, list(g["mutation"]))
        t.insert(0, "chain", ch)
        t.insert(0, "pdb_id", pid)
        out.append(t)
    return _finish(pd.concat(out, ignore_index=True), S669_TM, ["pdb_id", "chain", "mutation"])


# ----------------------------------------------------------------------------- EvoEF2
def run_evoef2_hub(exe, workers: int = 4, only=None) -> pd.DataFrame:
    """``only`` = optional set of (model_file, mutation) to restrict the run (declared when used)."""
    inp = pd.read_csv(HUB_INPUT)
    if only is not None:
        inp = inp[[k in only for k in zip(inp["model_file"], inp["mutation"])]]

    def task(item):
        mf, g = item
        t = SP.evoef2_ddg(exe, SP.read_text(EXTERNAL / "alphafold" / mf), "A", list(g["mutation"]))
        t.insert(0, "model_file", mf)
        return t
    with ThreadPoolExecutor(workers) as ex:
        out = list(ex.map(task, list(inp.groupby("model_file", sort=True))))
    return _finish(pd.concat(out, ignore_index=True), HUB_EV, ["model_file", "mutation"])


def run_evoef2_s669(exe, workers: int = 4) -> pd.DataFrame:
    s = s669_table()

    def task(item):
        (pid, ch), g = item
        t = SP.evoef2_ddg(exe, SP.read_text(S669_DIR / f"{pid}.pdb"), ch, list(g["mutation"]))
        t.insert(0, "chain", ch)
        t.insert(0, "pdb_id", pid)
        return t
    with ThreadPoolExecutor(workers) as ex:
        out = list(ex.map(task, list(s.groupby(["pdb_id", "chain"], sort=True))))
    return _finish(pd.concat(out, ignore_index=True), S669_EV, ["pdb_id", "chain", "mutation"])
