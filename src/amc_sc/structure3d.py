"""AlphaFold DB models, residue mapping and label-permutation spatial tests (track M3, part A).

Single-model proteins use AF-<acc>-F1.  Proteins above AlphaFold DB's single-model length (2,700 aa) are only
distributed as overlapping 1,400-residue fragments (step 200) inside the proteome archive; a distance is
defined only inside one fragment that contains both residues.
"""
from __future__ import annotations

import gzip
import json
import math
import re

import numpy as np
import pandas as pd

from . import EXTERNAL, SEED
from . import fetch as F
from . import remote as R

AFDB_API = "https://alphafold.ebi.ac.uk/api/prediction/{acc}"
AFDB_HUMAN_TAR = "https://ftp.ebi.ac.uk/pub/databases/alphafold/latest/UP000005640_9606_HUMAN_v6.tar"
UNIPROT = "https://rest.uniprot.org/uniprotkb/{acc}.json"
FRAG_LEN, FRAG_STEP, SINGLE_MAX = 1400, 200, 2700
AA3TO1 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G",
          "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S",
          "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V", "SEC": "U", "PYL": "O"}
DOMAIN_PRIORITY = ("Domain", "Repeat", "Zinc finger", "Transmembrane", "Intramembrane", "Topological domain",
                   "Coiled coil", "Region", "Motif")
B_PERM = 10000
MIN_POSITIONS = 5
PLDDT_MIN = 70.0


# ----------------------------------------------------------------------------- UniProt
def uniprot_entry(acc: str) -> dict:
    p = F.fetch(UNIPROT.format(acc=acc), f"uniprot/{acc}.json")
    return json.loads(p.read_text())


def uniprot_sequence(entry: dict) -> str:
    return entry["sequence"]["value"]


def uniprot_features(entry: dict) -> pd.DataFrame:
    rows = []
    for f in entry.get("features", []):
        if f["type"] not in DOMAIN_PRIORITY:
            continue
        try:
            s, e = int(f["location"]["start"]["value"]), int(f["location"]["end"]["value"])
        except (KeyError, TypeError, ValueError):
            continue
        rows.append({"type": f["type"], "description": f.get("description", ""), "start": s, "end": e})
    return pd.DataFrame(rows, columns=["type", "description", "start", "end"])


def domain_class(description: str) -> str:
    """Strip repeat numbering: 'EGF-like 12; calcium-binding' -> 'EGF-like; calcium-binding'."""
    return re.sub(r"\s+\d+\b", "", description).strip()


def annotate_domain(positions, feats: pd.DataFrame) -> tuple[list[str], list[str]]:
    """First containing feature by DOMAIN_PRIORITY (then by start): returns (domain, domain_class) per position."""
    order = {t: i for i, t in enumerate(DOMAIN_PRIORITY)}
    f = feats.assign(_o=feats["type"].map(order)).sort_values(["_o", "start", "end"]) if len(feats) else feats
    dom, cls = [], []
    for pos in positions:
        hit = f[(f["start"] <= pos) & (f["end"] >= pos)] if len(f) else f
        if len(hit):
            r = hit.iloc[0]
            dom.append(f"{r['type']}: {r['description']}".rstrip(": "))
            cls.append(f"{r['type']}: {domain_class(r['description'])}".rstrip(": "))
        else:
            dom.append("unannotated")
            cls.append("unannotated")
    return dom, cls


ENSEMBL_PROTEIN = "https://rest.ensembl.org/sequence/id/{enst}?type=protein;content-type=application/json"


def mane_protein(enst: str) -> dict:
    """Protein sequence of an Ensembl transcript (the MANE Select transcript ClinVar names variants on)."""
    p = F.fetch(ENSEMBL_PROTEIN.format(enst=enst), f"ensembl/protein_{enst}.json", retries=8)
    return json.loads(p.read_text())


def align_positions(query: str, target: str) -> np.ndarray:
    """Map 1-based positions of ``query`` to 1-based positions of ``target`` (0 = no identical aligned residue).

    Identity mapping when the sequences are equal; otherwise a global affine-gap alignment (match 2,
    mismatch -1, gap open -10, gap extend -0.5).  Only identically aligned residues are mapped.
    """
    out = np.zeros(len(query), dtype=np.int64)
    if query == target:
        out[:] = np.arange(1, len(query) + 1)
        return out
    from Bio import Align
    al = Align.PairwiseAligner()
    al.mode = "global"
    al.match_score, al.mismatch_score = 2.0, -1.0
    al.open_gap_score, al.extend_gap_score = -10.0, -0.5
    best = al.align(query, target)[0]
    for (qs, qe), (ts, te) in zip(*best.aligned):
        q = np.arange(qs, qe)
        t = np.arange(ts, te)
        same = np.frombuffer(query[qs:qe].encode(), dtype="S1") == np.frombuffer(target[ts:te].encode(), dtype="S1")
        out[q[same]] = t[same] + 1
    return out


# ----------------------------------------------------------------------------- AlphaFold models
def parse_pdb_ca(text: str) -> pd.DataFrame:
    """C-alpha records of a PDB file: resseq, aa (one letter), x, y, z, plddt (B-factor column)."""
    rows = []
    for line in text.splitlines():
        if line.startswith("ATOM") and line[12:16].strip() == "CA" and line[16] in (" ", "A"):
            rows.append((int(line[22:26]), AA3TO1.get(line[17:20], "X"), float(line[30:38]), float(line[38:46]),
                         float(line[46:54]), float(line[60:66])))
        elif line.startswith("ENDMDL"):
            break
    return pd.DataFrame(rows, columns=["resseq", "aa", "x", "y", "z", "plddt"])


def expected_fragments(length: int) -> int:
    if length <= SINGLE_MAX:
        return 1
    return math.ceil((length - FRAG_LEN) / FRAG_STEP) + 1


def fetch_single_model(acc: str) -> tuple[pd.DataFrame, dict]:
    api = json.loads(F.fetch(AFDB_API.format(acc=acc), f"alphafold/api_{acc}.json").read_text())
    entry = [e for e in api if e.get("entryId") == f"AF-{acc}-F1"]
    if not entry:
        raise F.FetchError(f"AlphaFold DB API has no canonical single model AF-{acc}-F1")
    e = entry[0]
    name = e["pdbUrl"].rsplit("/", 1)[-1]
    pdb = F.fetch(e["pdbUrl"], f"alphafold/{name}")
    ca = parse_pdb_ca(pdb.read_text())
    meta = {"model_id": e["entryId"], "version": e["latestVersion"], "file": name,
            "model_created": e.get("modelCreatedDate"), "uniprot_start": e["uniprotStart"],
            "uniprot_end": e["uniprotEnd"], "mean_plddt_api": e.get("globalMetricValue")}
    ca["fragment"] = 1
    ca["uniprot_pos"] = ca["resseq"] + e["uniprotStart"] - 1
    ca["model_id"] = e["entryId"]
    return ca, meta


def fragment_member_pattern(accs) -> re.Pattern:
    return re.compile(r"^AF-(" + "|".join(accs) + r")-F(\d+)-model_v(\d+)\.pdb\.gz$")


def fetch_fragment_models(acc_lengths: dict[str, int]) -> dict:
    """Extract the fragment models of the given accessions from the (name-sorted) human proteome archive."""
    pat = fragment_member_pattern(acc_lengths)
    need = {a: expected_fragments(n) for a, n in acc_lengths.items()}
    have = cached_fragments(acc_lengths)
    if all(len(have.get(a, {})) >= need[a] for a in need):
        return {"cached": True, "expected": need}

    entry = R.tar_extract_sorted(AFDB_HUMAN_TAR, "alphafold/UP000005640_9606_HUMAN_v6.tar",
                                 key=lambda n: n.split("-")[1], targets=sorted(acc_lengths),
                                 keep=lambda n: bool(pat.match(n)), dest_dir="alphafold",
                                 index_name="UP000005640_9606_HUMAN_v6.tar_index.json")
    entry["expected"] = need
    return entry


def cached_fragments(acc_lengths) -> dict[str, dict[int, str]]:
    pat = fragment_member_pattern(acc_lengths)
    out: dict[str, dict[int, str]] = {}
    d = EXTERNAL / "alphafold"
    if d.exists():
        for p in sorted(d.iterdir()):
            m = pat.match(p.name)
            if m:
                out.setdefault(m.group(1), {})[int(m.group(2))] = p.name
    return out


def load_fragment_models(acc: str, seq: str) -> tuple[pd.DataFrame, dict]:
    """Residue table over all fragments of ``acc``; the offset of each fragment is verified against ``seq``."""
    files = cached_fragments({acc: len(seq)}).get(acc, {})
    need = expected_fragments(len(seq))
    if len(files) < need:
        raise FileNotFoundError(f"{acc}: {len(files)} of {need} fragment models cached")
    parts, offsets = [], {}
    for k in sorted(files):
        ca = parse_pdb_ca(gzip.decompress((EXTERNAL / "alphafold" / files[k]).read_bytes()).decode())
        fseq = "".join(ca["aa"])
        off = FRAG_STEP * (k - 1)
        if seq[off:off + len(fseq)] != fseq:                      # numbering must match the UniProt sequence
            raise ValueError(f"{acc} fragment F{k}: sequence does not match UniProt at offset {off}")
        if not (ca["resseq"].to_numpy() == np.arange(1, len(ca) + 1)).all():
            raise ValueError(f"{acc} fragment F{k}: residue numbering is not 1..n")
        ca["fragment"] = k
        ca["uniprot_pos"] = ca["resseq"] + off
        ca["model_id"] = f"AF-{acc}-F{k}"
        offsets[k] = {"file": files[k], "uniprot_start": off + 1, "uniprot_end": off + len(fseq)}
        parts.append(ca)
    res = pd.concat(parts, ignore_index=True)
    covered = res["uniprot_pos"].nunique()
    version = int(re.search(r"model_v(\d+)", next(iter(files.values()))).group(1))
    meta = {"model_id": f"AF-{acc}-F1..F{max(files)}", "version": version, "n_fragments": len(files),
            "fragments": offsets, "residues_covered": int(covered), "sequence_length": len(seq)}
    return res, meta


def centrality(res: pd.DataFrame) -> pd.Series:
    """Distance (in residues) of each row's residue from the nearer end of its fragment."""
    g = res.groupby("fragment")["uniprot_pos"]
    return np.minimum(res["uniprot_pos"] - g.transform("min"), g.transform("max") - res["uniprot_pos"])


def representative_rows(res: pd.DataFrame) -> pd.DataFrame:
    """One row per UniProt position: the fragment in which the residue is most central (ties: lower fragment)."""
    r = res.assign(_c=centrality(res)).sort_values(["uniprot_pos", "_c", "fragment"], ascending=[True, False, True])
    return r.drop_duplicates("uniprot_pos").drop(columns="_c").set_index("uniprot_pos")


def pairwise_distances(positions: np.ndarray, res: pd.DataFrame) -> tuple[np.ndarray, np.ndarray]:
    """C-alpha distance matrix between ``positions`` (NaN = no common fragment) and the fragment used per pair."""
    positions = np.asarray(positions)
    n = len(positions)
    D = np.full((n, n), np.nan)
    used = np.zeros((n, n), dtype=int)
    best = np.full((n, n), -1.0)
    idx = {p: i for i, p in enumerate(positions)}
    sub = res[res["uniprot_pos"].isin(idx)].assign(_c=centrality(res))
    for k, g in sub.groupby("fragment", sort=True):
        ii = g["uniprot_pos"].map(idx).to_numpy()
        xyz = g[["x", "y", "z"]].to_numpy()
        c = g["_c"].to_numpy(dtype=float)
        d = np.sqrt(((xyz[:, None, :] - xyz[None, :, :]) ** 2).sum(-1))
        score = np.minimum(c[:, None], c[None, :])
        cur = best[np.ix_(ii, ii)]
        take = score > cur                                       # strictly better: ties keep the lower fragment
        Dsub, usub = D[np.ix_(ii, ii)], used[np.ix_(ii, ii)]
        Dsub[take], usub[take], cur[take] = d[take], k, score[take]
        D[np.ix_(ii, ii)], used[np.ix_(ii, ii)], best[np.ix_(ii, ii)] = Dsub, usub, cur
    np.fill_diagonal(D, np.nan)
    return D, used


# ----------------------------------------------------------------------------- statistics
def _perm_labels(y: np.ndarray, B: int, rng: np.random.Generator) -> np.ndarray:
    return rng.permuted(np.tile(y.astype(float), (B, 1)), axis=1)


def sep_statistic(D: np.ndarray, Y: np.ndarray) -> np.ndarray:
    """Mean between-class minus mean within-class distance for each row of the 0/1 label matrix ``Y``.

    NaN entries of ``D`` (diagonal, pairs without a common fragment) are ignored.
    """
    Y = np.atleast_2d(Y).astype(float)
    M = np.isfinite(D).astype(float)
    D0 = np.where(np.isfinite(D), D, 0.0)
    A, Bm = Y, 1.0 - Y
    AD, AM = A @ D0, A @ M
    BD, BM = Bm @ D0, Bm @ M
    between_sum, between_n = (AD * Bm).sum(1), (AM * Bm).sum(1)
    within_sum = ((AD * A).sum(1) + (BD * Bm).sum(1)) / 2.0
    within_n = ((AM * A).sum(1) + (BM * Bm).sum(1)) / 2.0
    with np.errstate(invalid="ignore", divide="ignore"):
        return between_sum / between_n - within_sum / within_n


def nn_matrix(D: np.ndarray) -> np.ndarray:
    """Row-normalised indicator of each point's nearest assessable neighbour(s) (ties share weight)."""
    Dm = np.where(np.isfinite(D), D, np.inf)
    mn = Dm.min(1, keepdims=True)
    N = ((Dm == mn) & np.isfinite(mn)).astype(float)
    s = N.sum(1, keepdims=True)
    return np.divide(N, s, out=np.zeros_like(N), where=s > 0)


def nn_statistic(N: np.ndarray, Y: np.ndarray) -> np.ndarray:
    """Fraction of points whose nearest neighbour has the same label (points without a neighbour are skipped)."""
    Y = np.atleast_2d(Y).astype(float)
    has = N.sum(1) > 0
    same = Y * (Y @ N.T) + (1.0 - Y) * ((1.0 - Y) @ N.T)
    return same[:, has].mean(1)


def residualise(D: np.ndarray, S: np.ndarray) -> np.ndarray:
    """Residuals of OLS  D ~ 1 + log(1 + S)  over the finite off-diagonal pairs (NaN elsewhere)."""
    iu = np.triu_indices_from(D, 1)
    ok = np.isfinite(D[iu])
    x = np.log1p(S[iu][ok].astype(float))
    X = np.column_stack([np.ones_like(x), x])
    beta, *_ = np.linalg.lstsq(X, D[iu][ok], rcond=None)
    Rm = np.full_like(D, np.nan, dtype=float)
    full = D - (beta[0] + beta[1] * np.log1p(S.astype(float)))
    Rm[np.isfinite(D)] = full[np.isfinite(D)]
    return Rm


def chi2_statistic(onehot: np.ndarray, Y: np.ndarray) -> np.ndarray:
    """Pearson chi-square of the 2 x K (label x category) table for each row of ``Y``."""
    Y = np.atleast_2d(Y).astype(float)
    tot = onehot.sum(0)
    keep = tot > 0
    n = onehot.shape[0]
    n1 = Y.sum(1, keepdims=True)
    O1 = Y @ onehot[:, keep]
    E1 = n1 * tot[keep] / n
    O0, E0 = tot[keep] - O1, (n - n1) * tot[keep] / n
    with np.errstate(invalid="ignore", divide="ignore"):
        return ((O1 - E1) ** 2 / E1 + (O0 - E0) ** 2 / E0).sum(1)


def perm_p(obs: float, null: np.ndarray) -> float:
    """One-sided upper-tail permutation p with the +1 correction; NaN null draws count as not exceeding."""
    null = null[np.isfinite(null)]
    return float((1 + np.sum(null >= obs - 1e-12)) / (len(null) + 1))


def spatial_test(positions: np.ndarray, y: np.ndarray, D: np.ndarray, categories=None,
                 B: int = B_PERM, seed: int = SEED) -> dict:
    """All pre-specified statistics for one protein.  ``y`` is 1 for scoliosis-positive, 0 for contracture-only."""
    positions, y = np.asarray(positions), np.asarray(y).astype(int)
    n1, n0 = int(y.sum()), int((1 - y).sum())
    out = {"n_scoliosis_positive": n1, "n_contracture_only": n0}
    if min(n1, n0) < MIN_POSITIONS:
        out["status"] = "not assessable"
        return out
    out["status"] = "assessed"
    rng = np.random.default_rng(seed)
    P = _perm_labels(y, B, rng)
    S = np.abs(positions[:, None] - positions[None, :]).astype(float)
    Sm = S.copy()
    np.fill_diagonal(Sm, np.nan)
    iu = np.triu_indices(len(y), 1)
    out["pairs_total"] = int(len(iu[0]))
    out["pairs_assessed_3d"] = int(np.isfinite(D[iu]).sum())
    stats = {"sep_3d": (sep_statistic, D), "sep_seq": (sep_statistic, Sm),
             "sep_3d_resid": (sep_statistic, residualise(D, S)),
             "nn_3d": (nn_statistic, nn_matrix(D)), "nn_seq": (nn_statistic, nn_matrix(Sm))}
    for name, (fn, M) in stats.items():
        obs = float(fn(M, y[None, :])[0])
        null = fn(M, P)
        out[f"T_{name}"] = obs
        out[f"null_mean_{name}"] = float(np.nanmean(null))
        out[f"null_sd_{name}"] = float(np.nanstd(null))
        out[f"p_{name}"] = perm_p(obs, null) if np.isfinite(obs) else float("nan")
    # mean distances for reporting
    Yv = y.astype(float)
    Mf = np.isfinite(D)
    D0 = np.where(Mf, D, 0.0)
    b = np.outer(Yv, 1 - Yv)
    out["mean_between_3d"] = float((D0 * b).sum() / (Mf * b).sum()) if (Mf * b).sum() else float("nan")
    w = np.outer(Yv, Yv) + np.outer(1 - Yv, 1 - Yv)
    out["mean_within_3d"] = float((D0 * w).sum() / (Mf * w).sum()) if (Mf * w).sum() else float("nan")
    if categories is not None:
        cats = pd.Categorical(categories)
        onehot = np.eye(len(cats.categories))[cats.codes]
        obs = float(chi2_statistic(onehot, y[None, :])[0])
        out["n_domain_classes"] = int(len(cats.categories))
        out["T_domain_chi2"] = obs
        out["p_domain_chi2"] = perm_p(obs, chi2_statistic(onehot, P))
    return out


def holm(p: np.ndarray) -> np.ndarray:
    """Holm step-down adjusted p-values (NaN entries are left out of the family)."""
    p = np.asarray(p, dtype=float)
    out = np.full_like(p, np.nan)
    ok = np.isfinite(p)
    m = int(ok.sum())
    if m == 0:
        return out
    idx = np.flatnonzero(ok)
    order = idx[np.argsort(p[idx], kind="stable")]
    adj = np.maximum.accumulate((m - np.arange(m)) * p[order])
    out[order] = np.minimum(adj, 1.0)
    return out
