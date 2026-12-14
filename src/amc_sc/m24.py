"""M24 runner: dataset registry, expression signatures, signature reversal and the primary test.

``run()`` regenerates results/m24/ and data/processed/m24_signatures.parquet offline from the cache.  The design
(contrasts, scores, the primary test) is the one logged in CHANGELOG_m24.md section 0 before any expression value
or perturbation profile was read; departures are listed in section 2 of that file.
"""
from __future__ import annotations

import json
import warnings

import numpy as np
import pandas as pd
import statsmodels.api as sm
from scipy.stats import rankdata, spearmanr

from . import PROCESSED, RESULTS, SEED
from . import m24_registry as RG
from . import m24_signatures as SG
from . import m24_sources as S
from . import reversal as RV

OUT = RESULTS / "m24"
DESIGN_UTC = "2026-11-30T12:14:05+00:00"
MIN_LANDMARK = 300
MIN_DRUGS_PER_CLASS = 10
MIN_MEDIAN_SAMPLE_CORR = 0.5         # integrity rule (a), fixed after the first QC pass (CHANGELOG_m24.md section 2)
N_PERM = 200_000
N_BOOT = 10_000
QUESTION = ("Do drugs that pass the M5 sign filter reverse disease expression signatures more than drugs the "
            "filter rejects?")
PRIMARY_STATEMENT = (
    "Unit = drug (ChEMBL ID, M5 database rows). Outcome = mean over the qualifying AIS-versus-reference signatures "
    "of the drug's standardised reversal score (-Spearman correlation between the disease moderated t and the "
    "L1000 level-5 z-scores on the landmark genes; highest dose per cell line, median over cell lines; GEO "
    "GSE70138). Classes on the scoliosis-annotated AMC genes: passing = at least one SAFE row and no REJECTED row; "
    "rejected = the reverse; drugs in both classes excluded. Mann-Whitney U, one-sided (passing drugs reverse "
    "more), p by 200,000 label permutations (seed 42); effect = AUROC with a bootstrap 95 % interval; at least 10 "
    "scored drugs per class, otherwise not assessable.")


def _write_json(path, obj) -> None:
    path.write_text(json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n")


# ------------------------------------------------------------------------------------------- 1. registry
def write_registry() -> dict:
    OUT.mkdir(parents=True, exist_ok=True)
    q, h, r = RG.queries_table(), RG.search_hits(), RG.registry()
    q.to_csv(OUT / "registry_search_queries.csv", index=False)
    h.to_csv(OUT / "registry_search_hits.csv", index=False)
    r.to_csv(OUT / "dataset_registry.csv", index=False)
    return {"n_queries": int(len(q)), "n_hits": int(len(h)), "n_candidates": int(len(r)),
            "n_included": int((r["decision"] == "included").sum())}


# ----------------------------------------------------------------------------------------- 2. signatures
def compute_signatures() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, list[SG.Contrast]]:
    """(long signature table, per-contrast summary, per-sample QC, contrasts)."""
    hg = S.hgnc_table().set_index("hgnc_id")
    sig_rows, summ, qc_rows, contrasts = [], [], [], []
    for loader in SG.LOADERS:
        for c in loader():
            contrasts.append(c)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                sig, rec = SG.differential_expression(c)
            corr = rec["corr"]
            iu = np.triu_indices_from(corr, 1)
            med_pair = float(np.median(corr[iu]))
            included = med_pair >= MIN_MEDIAN_SAMPLE_CORR
            reason = "" if included else (f"integrity rule (a): median pairwise sample correlation {med_pair:.3f} "
                                          f"< {MIN_MEDIAN_SAMPLE_CORR}")
            mapped = SG.map_to_hgnc(sig, c.organism, c.id_kind)
            n1, n2 = SG.n_units(c)
            flagged = [s for s, f in zip(rec["samples"], rec["outlier"]) if f]
            row = {"signature": c.name, "dataset": c.dataset, "contrast": c.contrast, "role": c.role,
                   "hub_gene": c.hub_gene or "", "organism": c.organism, "tissue": c.tissue,
                   "data_kind": c.data_kind, "id_source": c.id_kind, "first_group": c.first,
                   "second_group": c.second, "n_units_first": n1, "n_units_second": n2,
                   "n_samples": len(c.group), "paired": c.block is not None,
                   "n_genes_tested": rec["n_genes_tested"], "n_genes_hgnc": int(len(mapped)),
                   "df_prior": rec["df_prior"] if np.isfinite(rec["df_prior"]) else -1.0,
                   "n_q_below_0.05": int((sig["q"] < 0.05).sum()),
                   "min_pairwise_sample_corr": float(corr[iu].min()), "median_pairwise_sample_corr": med_pair,
                   "n_samples_flagged": len(flagged), "samples_flagged": ";".join(flagged),
                   "included": included, "exclusion_reason": reason, "notes": " | ".join(c.notes)}
            if flagged and included:
                keep = [i for i, f in enumerate(rec["outlier"]) if not f]
                sub = SG.Contrast(c.dataset, c.contrast, c.role, c.organism, c.tissue, c.data_kind, c.id_kind,
                                  c.values.iloc[:, keep], [c.group[i] for i in keep], c.first, c.second,
                                  None if c.block is None else [c.block[i] for i in keep], c.hub_gene)
                try:
                    if min(SG.n_units(sub)) < 2 or (sub.block is not None and
                                                    any(sub.block.count(b) < 2 for b in set(sub.block))):
                        raise ValueError("too few units")
                    with warnings.catch_warnings():
                        warnings.simplefilter("ignore")
                        s2, _ = SG.differential_expression(sub)
                    j = sig.merge(s2, on="source_gene_id", suffixes=("", "_wo"))
                    row["spearman_t_without_flagged"] = float(spearmanr(j["statistic"], j["statistic_wo"]).statistic)
                except ValueError:
                    row["spearman_t_without_flagged"] = float("nan")
            else:
                row["spearman_t_without_flagged"] = float("nan")
            summ.append(row)
            for s, mc, f in zip(rec["samples"], rec["median_corr"], rec["outlier"]):
                qc_rows.append({"signature": c.name, "unit": s, "group": c.group[rec["samples"].index(s)],
                                "median_corr_with_others": float(mc), "flagged": bool(f)})
            if included:
                m = mapped.copy()
                m.insert(0, "signature", c.name)
                m.insert(1, "dataset", c.dataset)
                m.insert(2, "contrast", c.contrast)
                m.insert(3, "role", c.role)
                m.insert(4, "organism", c.organism)
                m["id_source"] = c.id_kind
                m["entrez_id"] = m["hgnc_id"].map(hg["entrez_id"])
                m["ensembl_gene_id"] = m["hgnc_id"].map(hg["ensembl_gene_id"])
                m["approved_symbol"] = m["hgnc_id"].map(hg["symbol"])
                sig_rows.append(m)
    long = pd.concat(sig_rows, ignore_index=True)
    long = long[["signature", "dataset", "contrast", "role", "organism", "source_gene_id", "id_source", "hgnc_id",
                 "approved_symbol", "entrez_id", "ensembl_gene_id", "mean_log_expression", "logfc", "statistic",
                 "p", "q"]]
    return long, pd.DataFrame(summ), pd.DataFrame(qc_rows), contrasts


def signature_correlations(long: pd.DataFrame, landmark_hgnc: set[str] | None) -> pd.DataFrame:
    """S8: Spearman correlation of moderated t between all pairs of signatures (all shared genes; landmark genes)."""
    wide = long.pivot(index="hgnc_id", columns="signature", values="statistic")
    names = list(wide.columns)
    rows = []
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            j = wide[[a, b]].dropna()
            rec = {"signature_a": a, "signature_b": b, "n_shared_genes": int(len(j)),
                   "spearman_all_genes": float(spearmanr(j[a], j[b]).statistic) if len(j) > 2 else float("nan")}
            if landmark_hgnc is not None:
                k = j[j.index.isin(landmark_hgnc)]
                rec["n_shared_landmark"] = int(len(k))
                rec["spearman_landmark"] = float(spearmanr(k[a], k[b]).statistic) if len(k) > 2 else float("nan")
            rows.append(rec)
    return pd.DataFrame(rows)


# ------------------------------------------------------------------------------------------- 3. reversal
def lincs_signature_table(sig_ids: np.ndarray) -> pd.DataFrame:
    """Signature metadata in the order of the extract: pert_id, cell_id, dose_um, time, tas, gold."""
    si = S.lincs_table("sig_info").set_index("sig_id").loc[sig_ids].reset_index()
    met = S.lincs_table("sig_metrics").set_index("sig_id").loc[sig_ids]
    si["dose_um"] = RV.parse_dose_um(si["pert_idose"]).to_numpy()
    si["tas"] = pd.to_numeric(met["tas"], errors="coerce").to_numpy()
    cc = pd.to_numeric(met["distil_cc_q75"], errors="coerce").to_numpy()
    sr = pd.to_numeric(met["pct_self_rank_q25"], errors="coerce").to_numpy()
    si["gold"] = (cc >= 0.2) & (sr <= 0.05)
    return si


def drug_structure_map() -> pd.DataFrame:
    """M5 database drugs -> LINCS pert_id through the first block of the standard InChIKey."""
    pairs = pd.read_parquet(RESULTS / "m5" / "all_pairs_scored.parquet")
    drugs = pairs[pairs["source_type"] == "database"][["chembl_id", "drug"]].drop_duplicates("chembl_id")
    ik = S.chembl_inchikeys()
    drugs["inchikey"] = drugs["chembl_id"].map(ik)
    pert = S.lincs_table("pert_info")
    pert = pert[(pert["pert_type"] == "trt_cp") & pert["inchi_key"].str.len().eq(27)]
    by_block = pert.assign(block=pert["inchi_key"].str[:14]).groupby("block")["pert_id"].apply(
        lambda s: ";".join(sorted(set(s))))
    drugs["pert_ids"] = drugs["inchikey"].str[:14].map(by_block)
    drugs["status"] = np.where(drugs["inchikey"].isna(), "no structure in ChEMBL record",
                               np.where(drugs["pert_ids"].isna(), "structure not in GSE70138", "matched"))
    return drugs.sort_values("chembl_id").reset_index(drop=True)


def score_signatures(long: pd.DataFrame, summary: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    """Drug-level reversal scores (long: pert_id x signature x variant) and the landmark coverage per signature."""
    z, sig_ids, gene_ids = S.load_lincs_extract()
    meta = lincs_signature_table(sig_ids)
    e2h = S.human_map("entrez")
    lm_hgnc = np.array([e2h.get(g) for g in gene_ids], dtype=object)
    cover, rows = [], []
    for name in summary.loc[summary["included"], "signature"]:
        d = long[long["signature"] == name].set_index("hgnc_id")["statistic"]
        cols = np.array([i for i, h in enumerate(lm_hgnc) if h is not None and h in d.index])
        cover.append({"signature": name, "n_landmark_genes": int(cols.size), "scored": bool(cols.size >= MIN_LANDMARK)})
        if cols.size < MIN_LANDMARK:
            continue
        dv = d.loc[lm_hgnc[cols]].to_numpy(float)
        prof = z[:, cols]
        sp = RV.reversal_spearman(dv, prof)
        co = RV.reversal_cosine(dv, prof)
        variants = {"spearman_max_dose": RV.aggregate_to_drug(sp, meta, "max_dose"),
                    "spearman_all_doses": RV.aggregate_to_drug(sp, meta, "all_doses"),
                    "cosine_max_dose": RV.aggregate_to_drug(co, meta, "max_dose"),
                    "spearman_max_dose_gold": RV.aggregate_to_drug(sp[meta["gold"].to_numpy()],
                                                                   meta[meta["gold"]], "max_dose")}
        for v, s in variants.items():
            zs = RV.standardise(s)
            rows.append(pd.DataFrame({"signature": name, "variant": v, "pert_id": s.index,
                                      "reversal": s.to_numpy(), "reversal_z": zs.to_numpy()}))
    scores = pd.concat(rows, ignore_index=True) if rows else pd.DataFrame(
        columns=["signature", "variant", "pert_id", "reversal", "reversal_z"])
    info = {"n_l1000_signatures": int(z.shape[0]), "n_landmark_genes_extract": int(z.shape[1]),
            "n_landmark_genes_with_hgnc": int(sum(h is not None for h in lm_hgnc)),
            "n_compounds": int(meta["pert_id"].nunique()), "n_cell_lines": int(meta["cell_id"].nunique()),
            "landmark_hgnc": sorted(h for h in lm_hgnc if h is not None),
            "tas_by_pert": meta.groupby("pert_id")["tas"].median()}
    return scores, pd.DataFrame(cover), info


def chembl_scores(scores: pd.DataFrame, dmap: pd.DataFrame, variant: str) -> pd.DataFrame:
    """ChEMBL drug x signature table of standardised reversal (mean over the matched pert_ids)."""
    s = scores[scores["variant"] == variant].pivot(index="pert_id", columns="signature", values="reversal_z")
    rows = {}
    for cid, pids in zip(dmap["chembl_id"], dmap["pert_ids"]):
        if isinstance(pids, str):
            hit = [p for p in pids.split(";") if p in s.index]
            if hit:
                rows[cid] = s.loc[hit].mean(0)
    return pd.DataFrame(rows).T.sort_index()


def compare(x_pass: np.ndarray, x_rej: np.ndarray, seed, with_ci: bool = True) -> dict:
    """One-sided comparison (passing greater) with the minimum-sample rule."""
    n1, n2 = int(len(x_pass)), int(len(x_rej))
    out = {"n_passing": n1, "n_rejected": n2, "auroc": None, "ci95_lo": None, "ci95_hi": None,
           "p_one_sided": None, "assessable": bool(n1 >= MIN_DRUGS_PER_CLASS and n2 >= MIN_DRUGS_PER_CLASS)}
    if not out["assessable"]:
        if n1 >= 1 and n2 >= 1:
            out["auroc"] = RV.auroc(x_pass, x_rej)          # descriptive only, no test
        return out
    t = RV.mwu_permutation(x_pass, x_rej, N_PERM, seed)
    out.update(auroc=t["auroc"], p_one_sided=t["p_one_sided"])
    if with_ci:
        lo, hi = RV.auroc_bootstrap_ci(x_pass, x_rej, N_BOOT, (SEED, 24, 1))
        out.update(ci95_lo=lo, ci95_hi=hi)
    return out


def consensus_scores(long: pd.DataFrame, signatures: list[str]) -> pd.DataFrame:
    """Set-based reversal against the Enrichr LINCS consensus library (compound x signature, standardised).

    reversal = -(mean rank-normal score of the disease moderated t over the compound's up set - the same over its
    down set); at least 10 genes of each set must be in the signature; z-scores over all compounds of the library.
    """
    from scipy import sparse
    from scipy.stats import norm
    cons = S.enrichr_consensus()
    names = sorted(cons)
    out = {}
    for sig_name in signatures:
        d = long[long["signature"] == sig_name].set_index("hgnc_id")["statistic"]
        score = pd.Series(norm.ppf((rankdata(d.to_numpy()) - 0.5) / len(d)), index=d.index)
        pos = {h: i for i, h in enumerate(score.index)}
        vals = np.full(len(names), np.nan)
        mats = {}
        for direction in ("up", "down"):
            r, c = [], []
            for i, n in enumerate(names):
                idx = [pos[h] for h in cons[n][direction] if h in pos]
                r += [i] * len(idx)
                c += idx
            mats[direction] = sparse.csr_matrix((np.ones(len(r)), (r, c)), shape=(len(names), len(score)))
        sv = score.to_numpy()
        n_up = np.asarray(mats["up"].sum(1)).ravel()
        n_dn = np.asarray(mats["down"].sum(1)).ravel()
        ok = (n_up >= 10) & (n_dn >= 10)
        with np.errstate(divide="ignore", invalid="ignore"):
            raw = -((mats["up"] @ sv) / n_up - (mats["down"] @ sv) / n_dn)
        vals[ok] = raw[ok]
        out[sig_name] = RV.standardise(pd.Series(vals, index=names))
    return pd.DataFrame(out)


def consensus_analysis(long: pd.DataFrame, role: pd.Series, p_sigs: list[str], cls_int: pd.DataFrame,
                       cls_amc: pd.DataFrame) -> list[dict]:
    """S7: the class comparison on the consensus gene sets (drug matched by name); returns secondary-table rows."""
    if not S.ENRICHR_LIB.exists() or not p_sigs:
        return [{"analysis": "S7 consensus gene sets (Enrichr LINCS_L1000_Chem_Pert_Consensus_Sigs)",
                 "kind": "secondary", "n_passing": 0, "n_rejected": 0, "auroc": None, "ci95_lo": None,
                 "ci95_hi": None, "p_one_sided": None, "assessable": False, "note": "library not in the cache"}]
    all_sigs = sorted(role.index[role.isin(["P", "A", "C"])].intersection(long["signature"].unique()))
    zc = consensus_scores(long, all_sigs)
    by_name = {n.lower(): n for n in zc.index}
    names = S.chembl_names()
    rows = {}
    matched_name = {}
    for cid in sorted(set(cls_amc.index) | set(cls_int.index)):
        hit = sorted({by_name[n] for n in names.get(cid, set()) if n in by_name})
        if hit:
            rows[cid] = zc.loc[hit].mean(0)
            matched_name[cid] = ";".join(hit)
    zt = pd.DataFrame(rows).T.sort_index()
    tab = zt.copy()
    tab.insert(0, "drug", cls_amc["drug"].reindex(tab.index))
    tab.insert(1, "matched_library_names", pd.Series(matched_name).reindex(tab.index))
    tab.insert(2, "class_intersection_genes", cls_int["drug_class"].reindex(tab.index).fillna("no class"))
    tab.insert(3, "class_all_amc_genes", cls_amc["drug_class"].reindex(tab.index).fillna("no class"))
    tab.insert(4, "mean_z_ais_reference_signatures", zt[p_sigs].mean(1))
    tab.index.name = "chembl_id"
    tab.reset_index().to_csv(OUT / "consensus_drug_reversal_table.csv", index=False)
    out = []

    def one(label, kind, cls, cols, seed, both_as=None, ci=True):
        val = zt[cols].mean(1).dropna()
        c = cls["drug_class"].reindex(val.index)
        if both_as:
            c = c.replace("both", both_as)
        res = compare(val[c == "passing"].to_numpy(), val[c == "rejected"].to_numpy(), seed, with_ci=ci)
        out.append({"analysis": label, "kind": kind, **{k: res[k] for k in
                    ("n_passing", "n_rejected", "auroc", "ci95_lo", "ci95_hi", "p_one_sided", "assessable")},
                    "note": "consensus gene sets, drugs matched by name (not by structure); set-based score"})

    one("S7 consensus gene sets: passing vs rejected, intersection genes, mean over AIS-versus-reference signatures",
        "secondary", cls_int, p_sigs, SEED + 70)
    one("S7 consensus gene sets: relevant genes = all AMC genes", "secondary", cls_amc, p_sigs, SEED + 71)
    one("S7 consensus gene sets: drugs in both classes counted as passing", "secondary", cls_int, p_sigs, SEED + 72,
        both_as="passing")
    one("S7 consensus gene sets: drugs in both classes counted as rejected", "secondary", cls_int, p_sigs, SEED + 73,
        both_as="rejected")
    for i, sname in enumerate(all_sigs):
        one(f"S7 consensus gene sets, single signature: {sname}",
            "secondary" if role[sname] == "P" else "exploratory (no disease direction)", cls_int, [sname],
            SEED + 80 + i, ci=False)
    return out


def reversal_analysis(long: pd.DataFrame, summary: pd.DataFrame) -> dict:
    """Primary test and secondary analyses; writes the result tables; returns the primary record."""
    pairs = pd.read_parquet(RESULTS / "m5" / "all_pairs_scored.parquet")
    gs = pd.read_parquet(PROCESSED / "harmonized_gene_sets.parquet")
    inter = set(gs.loc[gs["partition"] == "amc_sc_intersection", "hgnc_id"])
    amc = set(gs.loc[gs["in_A"], "hgnc_id"])
    scores, cover, info = score_signatures(long, summary)
    dmap = drug_structure_map()
    cover.to_csv(OUT / "signature_landmark_coverage.csv", index=False)
    scores.to_parquet(OUT / "l1000_drug_reversal_scores.parquet", index=False)
    cls_int = RV.drug_classes(pairs, inter).set_index("chembl_id")
    cls_amc = RV.drug_classes(pairs, amc).set_index("chembl_id")
    dmap["class_intersection_genes"] = dmap["chembl_id"].map(cls_int["drug_class"]).fillna("no class")
    dmap["class_all_amc_genes"] = dmap["chembl_id"].map(cls_amc["drug_class"]).fillna("no class")
    role = summary.set_index("signature")["role"]
    zmat = chembl_scores(scores, dmap, "spearman_max_dose")
    dmap["scored"] = dmap["chembl_id"].isin(zmat.index)
    dmap.to_csv(OUT / "m5_drug_l1000_mapping.csv", index=False)

    def groups(z: pd.DataFrame, cls: pd.DataFrame, cols: list[str], both_as: str | None = None):
        val = z[cols].mean(1)
        c = cls["drug_class"].reindex(val.index)
        if both_as:
            c = c.replace("both", both_as)
        return val[c == "passing"], val[c == "rejected"]

    p_sigs = [s for s in zmat.columns if role[s] == "P"]
    qualifying = []
    for s in p_sigs:
        a, b = groups(zmat, cls_int, [s])
        if len(a) >= MIN_DRUGS_PER_CLASS and len(b) >= MIN_DRUGS_PER_CLASS:
            qualifying.append(s)
    sec = []

    def add(label: str, kind: str, res: dict, extra: str = "") -> None:
        sec.append({"analysis": label, "kind": kind, **{k: res[k] for k in
                    ("n_passing", "n_rejected", "auroc", "ci95_lo", "ci95_hi", "p_one_sided", "assessable")},
                    "note": extra})

    # ---------------- primary
    if qualifying:
        a, b = groups(zmat, cls_int, qualifying)
        prim = compare(a.to_numpy(), b.to_numpy(), SEED)
    else:
        a = b = pd.Series(dtype=float)
        counts = cls_int["drug_class"].reindex(zmat.index).value_counts()
        prim = {"n_passing": int(counts.get("passing", 0)), "n_rejected": int(counts.get("rejected", 0)),
                "auroc": None, "ci95_lo": None, "ci95_hi": None, "p_one_sided": None, "assessable": False}
    # drug-level table behind the primary test
    tab = zmat.copy()
    tab.insert(0, "drug", dmap.set_index("chembl_id")["drug"].reindex(tab.index))
    tab.insert(1, "class_intersection_genes", cls_int["drug_class"].reindex(tab.index).fillna("no class"))
    tab.insert(2, "class_all_amc_genes", cls_amc["drug_class"].reindex(tab.index).fillna("no class"))
    tab.insert(3, "safe_genes", cls_amc["safe_genes"].reindex(tab.index).fillna(""))
    tab.insert(4, "rejected_genes", cls_amc["rejected_genes"].reindex(tab.index).fillna(""))
    tab.insert(5, "primary_outcome_mean_z", zmat[qualifying].mean(1) if qualifying else np.nan)
    tab.insert(6, "mean_z_ais_reference_signatures", zmat[p_sigs].mean(1) if p_sigs else np.nan)
    pert_of = dmap.set_index("chembl_id")["pert_ids"]
    tab.insert(7, "median_tas", [float(np.mean([info["tas_by_pert"].get(p, np.nan) for p in pert_of[c].split(";")]))
                                 for c in tab.index])
    tab.index.name = "chembl_id"
    tab.reset_index().to_csv(OUT / "m5_drug_reversal_table.csv", index=False)

    # ---------------- secondary (uncorrected)
    # When no signature qualifies for the primary test, the secondary analyses use all scored AIS-versus-reference
    # signatures (CHANGELOG_m24.md section 2, deviation D4); every test keeps the minimum of 10 drugs per class.
    sec_sigs = qualifying if qualifying else p_sigs
    sec_note = "" if qualifying else ("primary not assessable; outcome = mean over all scored AIS-versus-reference "
                                      "signatures")
    if sec_sigs:
        a1, b1 = groups(zmat, cls_amc, sec_sigs)
        add("S1 relevant genes = all AMC genes", "secondary", compare(a1.to_numpy(), b1.to_numpy(), SEED + 1),
            sec_note)
        for i, lab in enumerate(("passing", "rejected")):
            a2, b2 = groups(zmat, cls_int, sec_sigs, both_as=lab)
            add(f"S2 drugs in both classes counted as {lab}", "secondary",
                compare(a2.to_numpy(), b2.to_numpy(), SEED + 2 + i), sec_note)
    for i, s in enumerate(sorted(zmat.columns)):
        if role[s] in ("P", "A", "C"):
            a3, b3 = groups(zmat, cls_int, [s])
            add(f"S3 single signature: {s}", "secondary" if role[s] == "P" else "exploratory (no disease direction)",
                compare(a3.to_numpy(), b3.to_numpy(), SEED + 10 + i, with_ci=False), f"role {role[s]}")
    if sec_sigs:
        for i, v in enumerate(("cosine_max_dose", "spearman_all_doses", "spearman_max_dose_gold")):
            zv = chembl_scores(scores, dmap, v)
            a4, b4 = groups(zv, cls_int, sec_sigs)
            add(f"S4 score variant: {v}", "secondary", compare(a4.to_numpy(), b4.to_numpy(), SEED + 40 + i),
                sec_note)
        # S5 linear model with transcriptional activity as covariate
        d5 = tab[tab["class_intersection_genes"].isin(["passing", "rejected"])].dropna(
            subset=["mean_z_ais_reference_signatures", "median_tas"])
        n5 = d5["class_intersection_genes"].value_counts()
        if min(int(n5.get("passing", 0)), int(n5.get("rejected", 0))) >= MIN_DRUGS_PER_CLASS:
            x = sm.add_constant(pd.DataFrame({"passing": (d5["class_intersection_genes"] == "passing").astype(float),
                                              "median_tas": d5["median_tas"]}))
            fit = sm.OLS(d5["mean_z_ais_reference_signatures"], x).fit()
            ci = fit.conf_int().loc["passing"]
            p1 = float(fit.pvalues["passing"] / 2 if fit.params["passing"] > 0 else 1 - fit.pvalues["passing"] / 2)
            sec.append({"analysis": "S5 linear model: outcome ~ passing + median TAS (coefficient of passing, in z "
                                    "units; auroc column = coefficient)", "kind": "secondary",
                        "n_passing": int((d5["class_intersection_genes"] == "passing").sum()),
                        "n_rejected": int((d5["class_intersection_genes"] == "rejected").sum()),
                        "auroc": float(fit.params["passing"]), "ci95_lo": float(ci[0]), "ci95_hi": float(ci[1]),
                        "p_one_sided": p1, "assessable": True,
                        "note": f"coefficient of median TAS {fit.params['median_tas']:.4f} "
                                f"(two-sided p {fit.pvalues['median_tas']:.4g})"})
        # S6 each class against all other compounds of the extract (descriptive AUROC, no test)
        allz = scores[scores["variant"] == "spearman_max_dose"].pivot(index="pert_id", columns="signature",
                                                                     values="reversal_z")[sec_sigs].mean(1)
        for lab in ("passing", "rejected"):
            ids = set()
            for c in tab.index[tab["class_intersection_genes"] == lab]:
                ids |= set(pert_of[c].split(";"))
            inside = allz[allz.index.isin(ids)]
            outside = allz[~allz.index.isin(ids)]
            sec.append({"analysis": f"S6 {lab} drugs versus all other compounds of the extract (descriptive)",
                        "kind": "descriptive", "n_passing": int(len(inside)), "n_rejected": int(len(outside)),
                        "auroc": RV.auroc(inside.to_numpy(), outside.to_numpy()) if len(inside) else None,
                        "ci95_lo": None, "ci95_hi": None, "p_one_sided": None, "assessable": False,
                        "note": "n_passing = compounds of the class, n_rejected = all other compounds"})
    sec += consensus_analysis(long, role, p_sigs, cls_int, cls_amc)
    pd.DataFrame(sec).to_csv(OUT / "secondary_tests.csv", index=False)

    # ---------------- hub-model signatures: descriptive percentiles of drugs rejected for the hub gene
    hub_rows = []
    hub_of = summary.set_index("signature")["hub_gene"]
    allz_sig = scores[scores["variant"] == "spearman_max_dose"].pivot(index="pert_id", columns="signature",
                                                                     values="reversal_z")
    hg = S.hgnc_table().set_index("symbol")["hgnc_id"]
    for s in sorted(zmat.columns):
        if role[s] != "H":
            continue
        g = hub_of[s]
        cl = RV.drug_classes(pairs, {hg[g]}).set_index("chembl_id")
        base = {"signature": s, "hub_gene": g, "n_m5_drugs_passing": int((cl["drug_class"] == "passing").sum()),
                "n_m5_drugs_rejected": int((cl["drug_class"] == "rejected").sum())}
        hits = [c for c in cl.index if c in zmat.index]
        if not hits:
            hub_rows.append({**base, "chembl_id": "", "drug": "", "drug_class": "", "reversal_z": np.nan,
                             "percentile_among_all_compounds": np.nan,
                             "note": "no M5 drug with a class for this gene is scored in GSE70138"})
        for c in hits:
            val = float(zmat.loc[c, s])
            hub_rows.append({**base, "chembl_id": c, "drug": cl.loc[c, "drug"], "drug_class": cl.loc[c, "drug_class"],
                             "reversal_z": val,
                             "percentile_among_all_compounds": float((allz_sig[s].dropna() <= val).mean() * 100),
                             "note": "descriptive; no test"})
    pd.DataFrame(hub_rows).to_csv(OUT / "hub_model_descriptive.csv", index=False)

    n_class = dmap.groupby(["class_intersection_genes", "status"]).size().unstack(fill_value=0)
    n_class.to_csv(OUT / "m5_drug_mapping_counts.csv")
    return {"prim": prim, "qualifying": qualifying, "p_signatures": p_sigs, "info": info,
            "n_scored_by_class": tab["class_intersection_genes"].value_counts().to_dict()}


# --------------------------------------------------------------------------------------------------- run
def primary_record(res: dict | None, reason: str = "") -> dict:
    caveats = [
        "The classes differ in target class: passing drugs are mostly kinase inhibitors (FGFR2, AKT1 gain of "
        "function), rejected drugs mostly ion-channel and receptor blockers; a difference can reflect drug class or "
        "transcriptional potency instead of the sign filter.",
        "L1000 profiles come from cancer and other cell lines, not from muscle, bone or stromal cells of patients.",
        "The M5 classes refer to congenital single-gene mechanisms; the scored signatures are idiopathic scoliosis "
        "tissue contrasts (one is confounded with age, one uses concave-side samples only, two rely on gene symbols).",
        "Only compounds profiled in LINCS phase II (GEO GSE70138, 1,796 compounds) can be scored; phase I "
        "(GSE92742) was not retrieved.",
        "'SAFE' in M5 is a sign statement only; nothing here is treatment guidance.",
        "Differential expression uses a numpy re-implementation of voom / limma that was not compared with the R "
        "packages.",
        "The M0 gene covariates do not apply (unit = drug, no intersection versus AMC-only gene contrast).",
    ]
    rec = {"step": "M24", "question": QUESTION, "primary_test": PRIMARY_STATEMENT, "design_logged_utc": DESIGN_UTC,
           "direction": "one-sided: passing drugs have higher reversal scores than rejected drugs",
           "effect_name": "AUROC (probability that a passing drug has a higher reversal score than a rejected drug)",
           "covariate_adjusted": False, "caveats": caveats}
    if res is None:
        rec.update(n_total=0, n_by_group={"passing": 0, "rejected": 0}, effect=None, ci95=[None, None], p_value=None,
                   outcome="not assessable", reason_if_not_assessable=reason, qualifying_signatures=[])
        return rec
    p = res["prim"]
    rec.update(n_total=p["n_passing"] + p["n_rejected"],
               n_by_group={"passing": p["n_passing"], "rejected": p["n_rejected"]},
               qualifying_signatures=res["qualifying"])
    if not p["assessable"]:
        rec.update(effect=None, ci95=[None, None], p_value=None, outcome="not assessable",
                   reason_if_not_assessable=(
                       f"fewer than {MIN_DRUGS_PER_CLASS} scored drugs in a class on every AIS-versus-reference "
                       f"signature (passing {p['n_passing']}, rejected {p['n_rejected']} scored drugs)"))
    else:
        supported = p["p_one_sided"] < 0.05 and p["auroc"] > 0.5
        rec.update(effect=p["auroc"], ci95=[p["ci95_lo"], p["ci95_hi"]], p_value=p["p_one_sided"],
                   outcome="supported" if supported else "not supported", reason_if_not_assessable="")
    return rec


def run() -> dict:
    OUT.mkdir(parents=True, exist_ok=True)
    reg = write_registry()
    SG.gse311180_alignment().to_csv(OUT / "gse311180_column_alignment.csv", index=False)
    long, summary, qc, _ = compute_signatures()
    long.to_parquet(PROCESSED / "m24_signatures.parquet", index=False)
    summary.to_csv(OUT / "signature_summary.csv", index=False)
    qc.to_csv(OUT / "signature_sample_qc.csv", index=False)
    have_lincs = S.LINCS_EXTRACT.exists()
    landmark = None
    if have_lincs:
        gene_ids = S.load_lincs_extract()[2]
        e2h = S.human_map("entrez")
        landmark = {e2h[g] for g in gene_ids if g in e2h}
    signature_correlations(long, landmark).to_csv(OUT / "signature_correlations.csv", index=False)
    if have_lincs:
        res = reversal_analysis(long, summary)
        rec = primary_record(res)
        extra = {"l1000": {k: v for k, v in res["info"].items() if k not in ("landmark_hgnc", "tas_by_pert")},
                 "n_scored_drugs_by_class_intersection_genes": res["n_scored_by_class"],
                 "ais_reference_signatures_scored": res["p_signatures"]}
    else:
        rec = primary_record(None, "no drug-perturbation resource in the cache (L1000 extract missing)")
        extra = {}
    _write_json(OUT / "m24_primary_test.json", rec)
    summ = {"registry": reg, "n_contrasts_computed": int(len(summary)),
            "n_signatures_included": int(summary["included"].sum()),
            "signatures_by_role": summary[summary["included"]].groupby("role").size().to_dict(),
            "n_signature_rows": int(len(long)), "seed": SEED, **extra}
    _write_json(OUT / "m24_summary.json", summ)
    return rec


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
