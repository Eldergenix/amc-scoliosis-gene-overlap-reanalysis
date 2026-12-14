"""M5 core: signed directed causal graph, sign / time-window filters and the signed Katz reversal score.

Every constant in this module was fixed before any data content was inspected (CHANGELOG_m5.md, section 0) and
is exported to results/m5/m5_preregistration.json by the runner.
"""
from __future__ import annotations

import csv
import gzip
import io
from collections import Counter

import numpy as np
import pandas as pd
import scipy.sparse as sp

# ----------------------------------------------------------------------------------------------------------------
# Pre-registered constants
# ----------------------------------------------------------------------------------------------------------------
KATZ_ORDER = 3
BETA_FRACTION = 0.5                      # beta = BETA_FRACTION / rho(|A|)
CLINVAR_MIN_PLP = 10
CLINVAR_TRUNC_SHARE = 0.50
CLINVAR_TRUNCATING_MC = ("nonsense", "frameshift_variant", "splice_donor_variant", "splice_acceptor_variant")
CLINVAR_PLP = ("Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic")
CLINVAR_REVIEW_OK = ("criteria_provided,_single_submitter", "criteria_provided,_multiple_submitters,_no_conflicts",
                     "reviewed_by_expert_panel", "practice_guideline")
G2P_CONFIDENCE_OK = ("definitive", "strong", "moderate")
G2P_MECHANISM_MAP = {"loss of function": "LoF", "gain of function": "GoF", "dominant negative": "DN"}
TPM_EXPRESSED = 1.0
DOSING_WINDOWS = ("prenatal", "postnatal")

ACTION_POSITIVE = ("AGONIST", "PARTIAL AGONIST", "ACTIVATOR", "OPENER", "POSITIVE ALLOSTERIC MODULATOR",
                   "POSITIVE MODULATOR")
ACTION_NEGATIVE = ("ANTAGONIST", "INHIBITOR", "BLOCKER", "NEGATIVE ALLOSTERIC MODULATOR", "NEGATIVE MODULATOR",
                   "INVERSE AGONIST", "ALLOSTERIC ANTAGONIST", "ANTISENSE INHIBITOR", "RNAI INHIBITOR", "DEGRADER",
                   "SEQUESTERING AGENT", "DISRUPTING AGENT")

SAFE, REVIEW, REJECTED = "SAFE", "NEEDS_MANUAL_REVIEW", "REJECTED"
DISCLAIMER = ("Computational hypotheses for research only. Not treatment recommendations; no row is evidence "
              "of clinical efficacy or safety.")

PREREGISTRATION = {
    "katz_order": KATZ_ORDER, "beta_rule": "beta = 0.5 / spectral_radius(|A|) of the primary graph",
    "beta_fraction": BETA_FRACTION, "propagation": "K = sum_{k=1..3} beta^k (A^T)^k, A[u,v] = sign(u->v)",
    "clinvar_min_plp": CLINVAR_MIN_PLP, "clinvar_truncating_share": CLINVAR_TRUNC_SHARE,
    "clinvar_truncating_mc": CLINVAR_TRUNCATING_MC, "clinvar_plp": CLINVAR_PLP,
    "clinvar_review_ok": CLINVAR_REVIEW_OK, "g2p_confidence_ok": G2P_CONFIDENCE_OK,
    "g2p_mechanism_map": G2P_MECHANISM_MAP, "tpm_expressed": TPM_EXPRESSED,
    "action_positive": ACTION_POSITIVE, "action_negative": ACTION_NEGATIVE,
    "action_other": "undirected (never SAFE)",
    "omnipath_sign_rule": "directed; stimulation xor inhibition; if both, consensus_stimulation xor "
                          "consensus_inhibition; else dropped (conflicting); neither -> dropped (unsigned)",
    "signor_sign_rule": "up-regulates* -> +1, down-regulates* -> -1, else dropped; majority of rows per ordered "
                        "pair, tie dropped",
    "merge_rule": "one edge per ordered HGNC pair; OmniPath vs SIGNOR disagreement dropped; self-loops removed",
    "sign_filter": "undirected tau -> REVIEW; undefined m -> REVIEW; sign(tau)==sign(m) -> REJECTED; opposite -> "
                   "SAFE if gene call definite else REVIEW",
    "window_filter": "prenatal-only target rejects the postnatal dosing window",
    "targets": ["curarizing_agents_rejected_CHRNG_CHRNA1_LoF", "myosin_inhibitor_positive_MYH3_GoF",
                "hif_modulator_positive_TNNI2_GoF"],
}


# ----------------------------------------------------------------------------------------------------------------
# Identifier mapping
# ----------------------------------------------------------------------------------------------------------------
def uniprot_to_hgnc(hgnc: pd.DataFrame) -> tuple[dict, int]:
    """UniProt accession -> HGNC ID from the HGNC table; accessions listed for more than one gene are dropped."""
    h = hgnc.loc[(hgnc["status"] == "Approved") & hgnc["uniprot_ids"].notna(), ["hgnc_id", "uniprot_ids"]]
    pairs = h.assign(acc=h["uniprot_ids"].str.split("|")).explode("acc")
    n = pairs.groupby("acc")["hgnc_id"].nunique()
    ambiguous = set(n.index[n > 1])
    pairs = pairs[~pairs["acc"].isin(ambiguous)]
    return dict(zip(pairs["acc"], pairs["hgnc_id"])), len(ambiguous)


# ----------------------------------------------------------------------------------------------------------------
# Signed graph: parsing and sign resolution
# ----------------------------------------------------------------------------------------------------------------
def resolve_omnipath_sign(is_directed, is_stim, is_inh, cons_stim, cons_inh) -> np.ndarray:
    """Vectorized OmniPath rule. Returns +1 / -1, 0 = unsigned, 2 = conflicting, 3 = undirected."""
    is_directed, is_stim, is_inh = (np.asarray(x, bool) for x in (is_directed, is_stim, is_inh))
    cons_stim, cons_inh = np.asarray(cons_stim, bool), np.asarray(cons_inh, bool)
    out = np.zeros(len(is_stim), dtype=np.int8)
    out[is_stim & ~is_inh] = 1
    out[is_inh & ~is_stim] = -1
    both = is_stim & is_inh
    out[both & cons_stim & ~cons_inh] = 1
    out[both & cons_inh & ~cons_stim] = -1
    out[both & ~(cons_stim ^ cons_inh)] = 2
    out[~is_directed] = 3
    return out


def parse_omnipath(path, up2hgnc: dict) -> tuple[pd.DataFrame, dict]:
    o = pd.read_csv(path, sep="\t", low_memory=False)
    counts = {"rows": int(len(o))}
    code = resolve_omnipath_sign(o["is_directed"], o["is_stimulation"], o["is_inhibition"],
                                 o["consensus_stimulation"], o["consensus_inhibition"])
    o["src"], o["dst"] = o["source"].map(up2hgnc), o["target"].map(up2hgnc)
    non_protein = o["source"].str.contains(":") | o["target"].str.contains(":")      # COMPLEX:, MIMAT, ...
    unmapped = ~non_protein & (o["src"].isna() | o["dst"].isna())
    counts.update(dropped_complex_or_non_protein_endpoint=int(non_protein.sum()),
                  dropped_unmapped_uniprot=int(unmapped.sum()))
    ok_nodes = ~non_protein & ~unmapped
    counts.update(dropped_undirected=int((ok_nodes & (code == 3)).sum()),
                  dropped_unsigned=int((ok_nodes & (code == 0)).sum()),
                  dropped_conflicting_sign=int((ok_nodes & (code == 2)).sum()),
                  sign_resolved_by_consensus=int((ok_nodes & o["is_stimulation"] & o["is_inhibition"]
                                                  & np.isin(code, (1, -1))).sum()))
    keep = ok_nodes & np.isin(code, (1, -1))
    e = pd.DataFrame({"source_hgnc": o.loc[keep, "src"], "target_hgnc": o.loc[keep, "dst"],
                      "sign": code[keep.to_numpy()].astype(int),
                      "dataset": np.where(o.loc[keep, "dorothea"], "dorothea", "omnipath"),
                      "resources": o.loc[keep, "sources"].fillna(""),
                      "references": o.loc[keep, "references"].fillna("")})
    # several UniProt accessions of one gene can give duplicate ordered pairs: majority, tie dropped
    e, n_tie = _collapse_pairs(e)
    counts.update(dropped_tie_after_gene_collapse=n_tie, edges_kept=int(len(e)))
    return e, counts


SIGNOR_COLUMNS = ["ENTITYA", "TYPEA", "IDA", "DATABASEA", "ENTITYB", "TYPEB", "IDB", "DATABASEB", "EFFECT",
                  "MECHANISM", "RESIDUE", "SEQUENCE", "TAX_ID", "CELL_DATA", "TISSUE_DATA", "MODULATOR_COMPLEX",
                  "TARGET_COMPLEX", "MODIFICATIONA", "MODASEQ", "MODIFICATIONB", "MODBSEQ", "PMID", "DIRECT",
                  "NOTES", "ANNOTATOR", "SENTENCE", "SIGNOR_ID", "SCORE"]


def signor_sign(effect: pd.Series) -> np.ndarray:
    eff = effect.fillna("").str.lower()
    return np.where(eff.str.startswith("up-regulates"), 1, np.where(eff.str.startswith("down-regulates"), -1, 0))


def parse_signor(path, up2hgnc: dict) -> tuple[pd.DataFrame, dict]:
    with gzip.open(path, "rt", errors="replace", newline="") as fh:
        rows = list(csv.reader(fh, delimiter="\t", quoting=csv.QUOTE_NONE))
    width = Counter(len(r) for r in rows).most_common(1)[0][0]
    good = [r[:28] for r in rows if len(r) == width]
    s = pd.DataFrame(good, columns=SIGNOR_COLUMNS)
    if len(s) and s.iloc[0]["ENTITYA"] == "ENTITYA":
        s = s.iloc[1:]
    counts = {"rows": int(len(rows)), "rows_malformed": int(len(rows) - len(good))}
    prot = (s["TYPEA"] == "protein") & (s["TYPEB"] == "protein") & (s["DATABASEA"] == "UNIPROT") \
        & (s["DATABASEB"] == "UNIPROT")
    counts["dropped_complex_or_non_protein_endpoint"] = int((~prot).sum())
    s = s[prot].copy()
    strip = lambda x: x.str.split("-").str[0]                       # isoform suffix P12345-2 -> P12345
    s["src"], s["dst"] = strip(s["IDA"]).map(up2hgnc), strip(s["IDB"]).map(up2hgnc)
    unm = s["src"].isna() | s["dst"].isna()
    counts["dropped_unmapped_uniprot"] = int(unm.sum())
    s = s[~unm]
    s["sign"] = signor_sign(s["EFFECT"])
    counts["dropped_unsigned"] = int((s["sign"] == 0).sum())
    s = s[s["sign"] != 0]
    e = pd.DataFrame({"source_hgnc": s["src"], "target_hgnc": s["dst"], "sign": s["sign"].astype(int),
                      "dataset": "signor", "resources": "SIGNOR", "references": s["PMID"].fillna("")})
    e, n_tie = _collapse_pairs(e)
    counts.update(dropped_conflicting_sign=n_tie, edges_kept=int(len(e)))
    return e, counts


def _collapse_pairs(e: pd.DataFrame) -> tuple[pd.DataFrame, int]:
    """One row per ordered pair: sign = majority of rows, ties dropped; resources / references are unioned."""
    if e.empty:
        return e.assign(n_rows=pd.Series(dtype=int)), 0
    join = lambda x: ";".join(sorted({t for v in x for t in str(v).split(";") if t}))
    g = e.groupby(["source_hgnc", "target_hgnc"], sort=True).agg(
        vote=("sign", "sum"), n_rows=("sign", "size"), dataset=("dataset", join), resources=("resources", join),
        references=("references", join)).reset_index()
    tie = g["vote"] == 0
    g = g[~tie].copy()
    g["sign"] = np.sign(g["vote"]).astype(int)
    return g.drop(columns="vote"), int(tie.sum())


def merge_edges(om: pd.DataFrame, sg: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    """One edge per ordered HGNC pair; cross-database sign disagreements and self-loops are dropped."""
    m = om.merge(sg, on=["source_hgnc", "target_hgnc"], how="outer", suffixes=("_omnipath", "_signor"))
    both = m["sign_omnipath"].notna() & m["sign_signor"].notna()
    conflict = both & (m["sign_omnipath"] != m["sign_signor"])
    loops = m["source_hgnc"] == m["target_hgnc"]
    counts = {"pairs_union": int(len(m)), "pairs_in_both": int(both.sum()),
              "dropped_cross_database_conflict": int(conflict.sum()),
              "dropped_self_loops": int((loops & ~conflict).sum())}
    m = m[~conflict & ~loops].copy()
    m["sign"] = m["sign_omnipath"].fillna(m["sign_signor"]).astype(int)
    m["in_omnipath"], m["in_signor"] = m["sign_omnipath"].notna(), m["sign_signor"].notna()
    m["databases"] = np.where(m["in_omnipath"] & m["in_signor"], "OmniPath;SIGNOR",
                              np.where(m["in_omnipath"], "OmniPath", "SIGNOR"))
    f = lambda c: m[c].fillna("")
    m["omnipath_dataset"], m["omnipath_resources"] = f("dataset_omnipath"), f("resources_omnipath")
    m["omnipath_references"], m["signor_pmids"] = f("references_omnipath"), f("references_signor")
    m["source_type"] = "database"
    cols = ["source_hgnc", "target_hgnc", "sign", "databases", "in_omnipath", "in_signor", "omnipath_dataset",
            "omnipath_resources", "omnipath_references", "signor_pmids", "source_type"]
    m = m[cols].sort_values(["source_hgnc", "target_hgnc"]).reset_index(drop=True)
    counts.update(edges=int(len(m)), positive=int((m["sign"] == 1).sum()), negative=int((m["sign"] == -1).sum()))
    return m, counts


# ----------------------------------------------------------------------------------------------------------------
# Signed Katz operator and reversal score
# ----------------------------------------------------------------------------------------------------------------
def signed_adjacency(edges: pd.DataFrame, nodes: list[str]) -> sp.csr_matrix:
    """A[u, v] = sign of the edge u -> v (rows = sources, columns = targets)."""
    idx = {n: i for i, n in enumerate(nodes)}
    r = edges["source_hgnc"].map(idx).to_numpy()
    c = edges["target_hgnc"].map(idx).to_numpy()
    return sp.csr_matrix((edges["sign"].to_numpy(float), (r, c)), shape=(len(nodes), len(nodes)))


def spectral_radius_abs(A: sp.spmatrix, tol: float = 1e-10, max_iter: int = 20000) -> tuple[float, int]:
    """Spectral radius of |A|, computed on the entrywise absolute matrix.

    Deterministic power iteration on (|A| + I): the shift removes the periodicity a directed non-negative
    matrix can have, so the iteration converges to rho(|A|) + 1 (Perron-Frobenius). Returns (rho, iterations).
    """
    B = abs(A).tocsr() + sp.identity(A.shape[0], format="csr")
    x = np.full(A.shape[0], 1.0 / np.sqrt(A.shape[0]))
    lam = 0.0
    for it in range(1, max_iter + 1):
        y = B @ x
        new = float(np.linalg.norm(y))
        if new == 0.0:
            return 0.0, it
        x = y / new
        if abs(new - lam) <= tol * max(1.0, new):
            return max(new - 1.0, 0.0), it
        lam = new
    raise RuntimeError("power iteration for the spectral radius did not converge")


def katz_apply(A: sp.spmatrix, V: np.ndarray, beta: float, order: int = KATZ_ORDER,
               include_identity: bool = False) -> np.ndarray:
    """(sum_{k=1..order} beta^k (A^T)^k) V, computed by repeated sparse products (V: nodes x vectors)."""
    V = np.asarray(V, float)
    At = A.T.tocsr()
    out = V.copy() if include_identity else np.zeros_like(V)
    cur = V
    for _ in range(order):
        cur = beta * (At @ cur)
        out = out + cur
    return out


def katz_matrix_explicit(A: np.ndarray, beta: float, order: int = KATZ_ORDER) -> np.ndarray:
    """Dense K = sum_{k=1..order} beta^k (A^T)^k (reference implementation for tests)."""
    At = np.asarray(A, float).T
    return sum((beta ** k) * np.linalg.matrix_power(At, k) for k in range(1, order + 1))


def reversal_score(KVd: np.ndarray, KVdis: np.ndarray) -> np.ndarray:
    """-cos between the columns of KVd (nodes x drugs) and one propagated disease vector; NaN if a norm is 0."""
    KVd = np.atleast_2d(np.asarray(KVd, float).T).T
    nd = np.linalg.norm(KVd, axis=0)
    ns = float(np.linalg.norm(KVdis))
    out = np.full(KVd.shape[1], np.nan)
    ok = (nd > 0) & (ns > 0)
    if ok.any():
        out[ok] = -(KVd[:, ok].T @ KVdis) / (nd[ok] * ns)
    return np.clip(out, -1.0, 1.0)


# ----------------------------------------------------------------------------------------------------------------
# Drug action direction, sign filter, time-window filter
# ----------------------------------------------------------------------------------------------------------------
def action_direction(action_type) -> int:
    """+1 / -1 for directional ChEMBL action types, 0 for everything else (undirected)."""
    a = "" if action_type is None or (isinstance(action_type, float) and np.isnan(action_type)) \
        else str(action_type).strip().upper()
    return 1 if a in ACTION_POSITIVE else -1 if a in ACTION_NEGATIVE else 0


def allele_classes(call: str, has_lof: bool, has_gof: bool) -> list[tuple[str, float]]:
    """Documented allele classes of a gene as (label, m). Undefined m is NaN."""
    out = []
    if has_lof:
        out.append(("LoF", -1.0))
    if has_gof:
        out.append(("GoF", 1.0))
    if not out:
        out.append(("mixed_unresolved" if call == "mixed" else "unknown", np.nan))
    return out


def sign_filter(tau, m, gene_call) -> tuple[str, str]:
    """Return (status, reason) for one drug - gene - allele-class row.

    tau: +1 / -1, anything else = undirected.  m: -1 / +1 for the allele class, NaN / None if undefined.
    gene_call: '-1', '+1', 'mixed', 'unknown' (the gene-level call).
    """
    directed = tau in (1, -1, 1.0, -1.0)
    defined = m in (1, -1, 1.0, -1.0)
    if directed and defined and np.sign(tau) == np.sign(m):
        return REJECTED, ("sign_consistency: " + ("inhibitor on loss-of-function" if m < 0
                                                   else "activator on gain-of-function"))
    if not directed:
        return REVIEW, "drug action has no direction"
    if not defined:
        return REVIEW, f"mechanism {gene_call}: no defined allele class"
    if str(gene_call) not in ("-1", "+1"):
        return REVIEW, f"gene-level mechanism is {gene_call}: compatible only with this allele class"
    return SAFE, "sign(tau) = -sign(m)"


def window_filter(window_class: str, week_n, dosing_window: str) -> tuple[bool, str]:
    """(allowed, label). A prenatal-only target rejects postnatal dosing."""
    if dosing_window not in DOSING_WINDOWS:
        raise ValueError(dosing_window)
    if window_class == "prenatal_only":
        label = f"Prenatal <W{int(week_n)}"
        return dosing_window == "prenatal", label
    if window_class == "sustained":
        return True, "No prenatal-only restriction found (postnatal transcript in >= 1 Evo-Devo organ)"
    return True, "window unknown"
