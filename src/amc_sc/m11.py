"""M11 runner: protein layer - network bridging (primary test), physical complexes and interactions, fetal
protein detection, hub-variant annotation, and the curated mechanical-coupling layer for the M5 causal graph.

``amc_sc.m11.run()`` regenerates every file in results/m11/ and the data/processed/m11_* intermediates from the
cache under data/raw/external/ (it downloads a file only when it is missing). The design, the single primary
test and all thresholds were fixed in CHANGELOG_m11.md (section 0) before any outcome was computed.
Outputs are research hypotheses, not treatment guidance.
"""
from __future__ import annotations

import json
import os

import numpy as np
import pandas as pd

from . import EXTERNAL, PROCESSED, RESULTS, SEED
from . import bridging as BR
from . import causal as ca
from . import complexes as CX
from . import diffusion as DF
from . import hubvariants as HV
from . import m0 as M0
from . import m11_sources as SRC
from . import mechlayer as ML
from . import network as NW
from .fetch import FetchError, _load_manifest

OUT = RESULTS / "m11"
PROC_OUT = PROCESSED            # where the m11_* intermediates are written (tests redirect it)
PRIMARY = "notm040_tissue"
SETS = ("amc_sc_intersection", "amc_only")
DESIGN_LOGGED_UTC = "2026-11-30T01:23:24Z"
QUESTION = ("Do intersection genes (AMC and scoliosis) bridge network modules, i.e. do they have a higher "
            "participation coefficient across modules of the primary interactome than degree-matched random "
            "gene sets?")
PRIMARY_STATEMENT = ("One-sided test that the mean participation coefficient of the intersection genes (median "
                     "over 25 Louvain runs, weighted, resolution 1.0, primary M1 interactome) is higher than for "
                     "10,000 degree-matched random gene sets (20 degree bins).")
DISCLAIMER = "Computational research hypotheses only; not treatment guidance."


def n_jobs_default() -> int:
    return int(os.environ.get("AMC_SC_JOBS", max(1, min(8, (os.cpu_count() or 2) - 2))))


def _clean(o):
    if isinstance(o, dict):
        return {str(k): _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, (np.floating, float)):
        o = float(o)
        return o if np.isfinite(o) else None
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.bool_):
        return bool(o)
    return o


def dump(obj, path) -> None:
    path.write_text(json.dumps(_clean(obj), indent=2, sort_keys=True, allow_nan=False) + "\n")


def write_csv(df: pd.DataFrame, path) -> None:
    df.to_csv(path, index=False, float_format="%.10g", lineterminator="\n")


def amc_design() -> pd.DataFrame:
    """M0 complete-case design of the AMC genes (covariates z-scored exactly as in amc_sc.m0.design)."""
    cov = pd.read_parquet(PROCESSED / "gene_covariates.parquet")
    return M0.design(cov[cov["in_A"]])


# ----------------------------------------------------------------------------------------------------------------
# 1. Bridging (primary test, S1-S4)
# ----------------------------------------------------------------------------------------------------------------
def bridging(n_jobs: int | None = None, log=print) -> dict:
    n_jobs = n_jobs_default() if n_jobs is None else n_jobs
    nodes, W = NW.load_network(PRIMARY)
    n = W.shape[0]
    deg = nodes["degree"].to_numpy()
    strength = np.asarray(W.sum(axis=1)).ravel()
    part = nodes["partition"].to_numpy()
    idx = {s: np.where(part == s)[0] for s in SETS}
    harm = pd.read_parquet(PROCESSED / "harmonized_gene_sets.parquet")
    n_catalogue = {s: int((harm["partition"] == s).sum()) for s in SETS}

    labels = {RESOLUTION: BR.run_partitions(W, BR.SEEDS, RESOLUTION, n_jobs)
              for RESOLUTION in (BR.RESOLUTION,) + BR.RESOLUTION_SENSITIVITY}
    log("[m11] partitions done")
    stab = {f"resolution_{r:g}": BR.stability(L, W, r) for r, L in labels.items()}
    L1 = labels[BR.RESOLUTION]
    P = BR.participation_matrix(W, L1, weighted=True)
    bins = DF.degree_bins(deg, BR.N_BINS)

    primary_ok = len(idx[SETS[0]]) >= BR.MIN_SET and \
        np.mean([m >= 2 for m in stab[f"resolution_{BR.RESOLUTION:g}"]["n_modules_per_run"]]) > 0.5
    res = {"network": PRIMARY, "n_nodes": int(n), "n_edges": int(W.nnz // 2), "seed": SEED,
           "louvain": {"implementation": "networkx.community.louvain_communities", "weight": "weight",
                       "resolution": BR.RESOLUTION, "threshold": BR.LOUVAIN_THRESHOLD, "seeds": list(BR.SEEDS)},
           "n_null": BR.B_NULL, "n_bootstrap": BR.B_BOOT, "degree_bins": BR.N_BINS,
           "set_sizes_in_network": {s: int(len(i)) for s, i in idx.items()}, "set_sizes_catalogue": n_catalogue,
           "p_value_definition": "(1 + #{null >= observed}) / (B + 1); p_lower uses <=", "sets": {}}

    # ---- primary (intersection) and S1 (AMC-only)
    null_sets, null_draws = {}, {}
    for s, stream, bstream in ((SETS[0], "primary_null", "bootstrap"), (SETS[1], "amc_only_null", "bootstrap_amc_only")):
        try:
            e, null, ns = BR.set_vs_matched_null(P, idx[s], bins, BR.rng_for(stream))
        except ValueError as exc:                           # a degree bin cannot supply the required nodes
            res["sets"][s] = {"status": "not assessable", "reason": str(exc)}
            if s == SETS[0]:
                primary_ok = False
            continue
        null_sets[s] = ns
        null_draws[s] = null
        e["ci95_bootstrap_effect"] = BR.bootstrap_interval(P, idx[s], e["null_mean"], BR.rng_for(bstream))
        per_run = P[idx[s]].mean(axis=0)
        null_run = P[ns].mean(axis=1)                        # B x runs
        p_run = (1 + (null_run >= per_run[None, :]).sum(axis=0)) / (len(ns) + 1)
        e["per_run_mean_participation"] = per_run.tolist()
        e["per_run_p_upper"] = {"min": float(p_run.min()), "median": float(np.median(p_run)),
                                "max": float(p_run.max()), "n_runs_p_lt_0.05": int((p_run < 0.05).sum())}
        e["n"] = int(len(idx[s]))
        e["median_degree"] = float(np.median(deg[idx[s]]))
        res["sets"][s] = e
    log("[m11] primary and S1 done")

    # ---- S2a: label permutation within degree bins among the AMC genes
    amc = np.r_[idx[SETS[0]], idx[SETS[1]]]
    cb = np.full(n, -1)
    cb[amc] = DF.degree_bins(deg[amc], BR.N_CONTRAST_BINS)
    res["contrast_permutation"] = {**BR.contrast_permutation(P, idx[SETS[0]], idx[SETS[1]], cb, BR.rng_for("contrast")),
                                   "degree_bins_among_amc_genes": BR.N_CONTRAST_BINS,
                                   "statistic": "T(intersection) - T(AMC-only)"}

    # ---- S2b: Firth regression with the M0 covariates
    p_gene = np.median(P, axis=1)
    d = amc_design()
    pos = pd.Series(np.arange(n), index=nodes["hgnc_id"])
    d = d[d["hgnc_id"].isin(pos.index)].copy()
    gi = pos[d["hgnc_id"]].to_numpy()
    y = d["in_S"].to_numpy(float)
    reg = BR.firth_contrast(d, y, BR.zscore(p_gene[gi]), "participation coefficient (z-score, median of 25 runs)",
                            extra={"z_log_degree": BR.zscore(np.log10(deg[gi]))})
    reg = pd.DataFrame(reg)
    reg["n_amc_genes_in_network"] = int(len(amc))
    reg["n_dropped_incomplete_m0_covariates"] = int(len(amc) - len(d))

    # ---- S3: sensitivity of the set statistic
    sens = []

    def add(label, Pm, sets_by, **kw):
        for s in SETS:
            if s not in sets_by:
                continue
            e, _, _ = BR.set_vs_matched_null(Pm, idx[s], None, None, null_sets=sets_by[s])
            sens.append({"analysis": label, "set": s, "n": int(len(idx[s])), **{k: e[k] for k in
                         ("observed", "null_mean", "null_sd", "effect", "z", "p_upper", "p_lower", "B")}, **kw})

    add("primary settings (resolution 1.0, weighted, 20 degree bins)", P, null_sets)
    for r in BR.RESOLUTION_SENSITIVITY:
        add(f"resolution {r:g}", BR.participation_matrix(W, labels[r], True), null_sets)
    add("unweighted participation coefficient", BR.participation_matrix(W, L1, False), null_sets)
    for label, b, stream in ((f"matching on {BR.N_BINS} bins of weighted strength (M1 convention)",
                              DF.degree_bins(strength, BR.N_BINS), "strength_bins"),
                             (f"matching on {BR.N_BINS_FINE} degree bins", DF.degree_bins(deg, BR.N_BINS_FINE),
                              "fine_bins")):
        alt = {}
        for k, s in enumerate(SETS):
            try:
                alt[s] = BR.matched_sets(BR.rng_for(stream, k + 1), b, idx[s], BR.B_NULL)
            except ValueError:
                pass
        add(label, P, alt)
    sens = pd.DataFrame(sens)

    # ---- S4: node roles in the reference partition
    ref = stab[f"resolution_{BR.RESOLUTION:g}"]["reference_run"]
    lab_ref = L1[:, ref]
    p_ref = BR.participation_coefficient(W, lab_ref, True)
    z_ref = BR.within_module_z(W, lab_ref, True)
    roles = []
    for s in SETS:
        for name, flag in (("connector (P > 0.62)", p_ref > BR.CONNECTOR_P), ("hub (z >= 2.5)", z_ref >= BR.HUB_Z),
                           ("connector hub (both)", (p_ref > BR.CONNECTOR_P) & (z_ref >= BR.HUB_Z))):
            row = {"set": s, "role": name, "n": int(len(idx[s])), "n_with_role": int(flag[idx[s]].sum()),
                   "share": float(flag[idx[s]].mean())}
            if s in null_sets:
                nul = flag[null_sets[s]].mean(axis=1)
                row.update(null_mean_share=float(nul.mean()),
                           p_upper=float((1 + (nul >= row["share"]).sum()) / (len(nul) + 1)),
                           p_lower=float((1 + (nul <= row["share"]).sum()) / (len(nul) + 1)))
            roles.append(row)
    roles = pd.DataFrame(roles)

    mem = pd.DataFrame({"hgnc_id": nodes["hgnc_id"], "symbol": nodes["symbol"], "partition": nodes["partition"],
                        "degree": deg, "strength": strength, "module": lab_ref.astype(int),
                        "participation_coefficient": p_ref, "within_module_degree_z": z_ref,
                        "participation_coefficient_median_25_runs": p_gene,
                        "participation_coefficient_unweighted": BR.participation_coefficient(W, lab_ref, False),
                        "reference_seed": BR.SEEDS[ref]})
    modsum = (mem.groupby("module").agg(n_nodes=("hgnc_id", "size"),
                                        n_intersection=("partition", lambda x: int((x == SETS[0]).sum())),
                                        n_amc_only=("partition", lambda x: int((x == SETS[1]).sum())),
                                        mean_participation=("participation_coefficient", "mean")).reset_index())
    top = mem.sort_values(["module", "strength", "hgnc_id"], ascending=[True, False, True]).groupby("module").head(8)
    modsum["highest_strength_genes"] = modsum["module"].map(top.groupby("module")["symbol"].agg(
        lambda x: ";".join(map(str, x))))
    res["stability"] = stab
    res["primary_assessable"] = bool(primary_ok)
    draws = pd.DataFrame({"draw": np.arange(BR.B_NULL), **{f"T_null_{s}": v for s, v in null_draws.items()}})
    return {"summary": res, "regression": reg, "sensitivity": sens, "roles": roles, "membership": mem,
            "modules": modsum, "null_draws": draws}


def primary_record(br: dict) -> dict:
    s = br["summary"]
    e = s["sets"][SETS[0]]
    base = {"step": "M11", "question": QUESTION, "primary_test": PRIMARY_STATEMENT,
            "design_logged_utc": DESIGN_LOGGED_UTC, "effect_name":
            "difference in mean participation coefficient (intersection genes minus mean of degree-matched random sets)",
            "sidedness": "one-sided (intersection higher)", "covariate_adjusted": False,
            "n_by_group": {"intersection_genes_in_network": s["set_sizes_in_network"][SETS[0]],
                           "intersection_genes_in_catalogue": s["set_sizes_catalogue"][SETS[0]],
                           "network_nodes": s["n_nodes"], "random_sets": s["n_null"]},
            "n_total": s["set_sizes_in_network"][SETS[0]]}
    caveats = [
        "Set-level permutation test: degree is controlled by matching in 20 degree bins; the M0 covariates "
        "(publication count, CDS length, tau, LOEUF) cannot enter this test. They enter the secondary "
        "intersection vs AMC-only regression, reported with and without adjustment.",
        "The 95% interval is a percentile bootstrap over the set's genes; it does not include the Monte-Carlo "
        "error of the null mean nor the dependence between genes that share modules.",
        "The participation coefficient depends on the module partition: Louvain, weighted, resolution 1.0, median "
        "of 25 seeds; other resolutions and matching schemes are secondary sensitivity analyses.",
        f"{s['set_sizes_catalogue'][SETS[0]] - s['set_sizes_in_network'][SETS[0]]} of "
        f"{s['set_sizes_catalogue'][SETS[0]]} intersection genes are not nodes of the primary interactome and are "
        "not assessed.",
        "The null is degree-matched random genes from the whole network; it does not separate a property of "
        "intersection genes from a property of disease genes in general (see the AMC-only result and the direct "
        "contrast).",
        "The raw p-value is not corrected for the family of primary tests M7-M13 (the lead applies "
        "Benjamini-Hochberg).",
    ]
    if not s["primary_assessable"] or e.get("status") == "not assessable":
        return {**base, "effect": None, "ci95": [None, None], "p_value": None, "outcome": "not assessable",
                "reason_if_not_assessable": e.get("reason", "fewer than 50 intersection genes in the network or "
                                                  "fewer than 2 modules"), "caveats": caveats}
    outcome = "supported" if (e["p_upper"] < 0.05 and e["effect"] > 0) else "not supported"
    return {**base, "effect": e["effect"], "ci95": e["ci95_bootstrap_effect"], "p_value": e["p_upper"],
            "outcome": outcome, "reason_if_not_assessable": "", "observed_statistic": e["observed"],
            "null_mean": e["null_mean"], "null_sd": e["null_sd"], "z": e["z"],
            "null_q025_q975": [e["null_q025"], e["null_q975"]], "caveats": caveats}


def write_bridging(br: dict) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    dump(br["summary"], OUT / "bridging_summary.json")
    dump(primary_record(br), OUT / "m11_primary_test.json")
    write_csv(br["regression"], OUT / "bridging_contrast_regression.csv")
    write_csv(br["sensitivity"], OUT / "bridging_sensitivity.csv")
    write_csv(br["roles"], OUT / "node_roles.csv")
    write_csv(br["modules"], OUT / "module_summary.csv")
    br["null_draws"].to_parquet(OUT / "bridging_null_draws.parquet", index=False)
    br["membership"].to_parquet(PROC_OUT / "m11_module_membership.parquet", index=False)


# ----------------------------------------------------------------------------------------------------------------
# Shared inputs
# ----------------------------------------------------------------------------------------------------------------
def load_hgnc() -> pd.DataFrame:
    return pd.read_csv(EXTERNAL / "hgnc" / "hgnc_complete_set.txt", sep="\t", dtype=str, low_memory=False)


def amc_genes() -> pd.DataFrame:
    harm = pd.read_parquet(PROCESSED / "harmonized_gene_sets.parquet")
    return harm[harm["in_A"]].sort_values("hgnc_id", key=lambda x: x.str[5:].astype(int)).reset_index(drop=True)


def _source_meta(name: str) -> dict:
    e = _load_manifest().get(name, {})
    return {k: e.get(k) for k in ("url", "retrieved_utc", "sha256", "bytes", "upstream_sha256", "upstream_bytes")}


# ----------------------------------------------------------------------------------------------------------------
# 2. Physical interaction network (S5)
# ----------------------------------------------------------------------------------------------------------------
def physical_network(hgnc: pd.DataFrame, n_jobs: int | None = None) -> dict:
    n_jobs = n_jobs_default() if n_jobs is None else n_jobs
    up2h, _ = ca.uniprot_to_hgnc(hgnc)
    e2h = SRC.entrez_to_hgnc(hgnc)
    tables, info, status = {}, {}, {}
    for cell in SRC.BIOPLEX:
        key = f"bioplex_{cell.lower()}"
        try:
            tables[key], info[key] = SRC.parse_bioplex(SRC.read_gz_text(SRC.bioplex_path(cell)), e2h, up2h)
            status[key] = "retrieved"
        except FetchError as exc:
            status[key] = f"not retrieved: {str(exc)[:160]}"
    try:
        pages = [SRC.read_gz_text(p) for p in SRC.huri_pages()]
        tables["huri_intact"], info["huri_intact"] = SRC.parse_huri(pages, up2h)
        info["huri_intact"]["psicquic_count"] = int(SRC.read_gz_text(SRC.huri_count_path()).strip())
        info["huri_intact"]["pages"] = len(pages)
        status["huri_intact"] = ("retrieved from IntAct (PSICQUIC, publication 32296183); substitution for "
                                 "HuRI.tsv of www.interactome-atlas.org, whose TLS certificate does not match its "
                                 "host name")
    except FetchError as exc:
        status["huri_intact"] = f"not retrieved: {str(exc)[:160]}"
    out = {"sources": status, "source_counts": info, "statistic": "as the primary test, on the unweighted union graph"}
    if not tables:
        out.update(status="not assessable", reason="no physical interaction source was retrieved")
        return {"summary": out, "edges": None}
    edges, nodes, W, counts = CX.union_graph(tables)
    out["graph"] = counts
    genes = amc_genes()
    part = nodes["hgnc_id"].map(genes.set_index("hgnc_id")["partition"])
    idx = {s: np.where(part.to_numpy() == s)[0] for s in SETS}
    out["set_sizes_in_component"] = {s: int(len(i)) for s, i in idx.items()}
    out["set_sizes_per_source"] = {k: {s: int(len(set(genes.loc[genes["partition"] == s, "hgnc_id"])
                                                 & (set(t["g1"]) | set(t["g2"])))) for s in SETS}
                                   for k, t in tables.items()}
    if min(len(i) for i in idx.values()) < BR.MIN_SET:
        out.update(status="not assessable", reason=f"fewer than {BR.MIN_SET} set genes in the largest component")
        return {"summary": out, "edges": edges}
    L = BR.run_partitions(W, BR.SEEDS, BR.RESOLUTION, n_jobs)
    P = BR.participation_matrix(W, L, True)
    deg = nodes["degree"].to_numpy()
    bins = DF.degree_bins(deg, BR.N_BINS)
    out["stability"] = BR.stability(L, W, BR.RESOLUTION)
    out["sets"] = {}
    for k, s in enumerate(SETS):
        try:
            e, _, _ = BR.set_vs_matched_null(P, idx[s], bins, BR.rng_for("physical", k + 1))
            e["n"] = int(len(idx[s]))
            e["median_degree"] = float(np.median(deg[idx[s]]))
            out["sets"][s] = e
        except ValueError as exc:
            out["sets"][s] = {"status": "not assessable", "reason": str(exc)}
    amc = np.r_[idx[SETS[0]], idx[SETS[1]]]
    cb = np.full(len(deg), -1)
    cb[amc] = DF.degree_bins(deg[amc], BR.N_CONTRAST_BINS)
    out["contrast_permutation"] = BR.contrast_permutation(P, idx[SETS[0]], idx[SETS[1]], cb,
                                                          BR.rng_for("physical", 3))
    # direct physical edges inside each set (descriptive)
    A = W.tocsr()
    out["within_set_edges"] = {s: {"edges": int(A[idx[s]][:, idx[s]].nnz // 2),
                                   "possible_pairs": int(len(idx[s]) * (len(idx[s]) - 1) // 2)} for s in SETS}
    out["status"] = "ok"
    return {"summary": out, "edges": edges}


# ----------------------------------------------------------------------------------------------------------------
# 3. Complex-level enrichment (S6)
# ----------------------------------------------------------------------------------------------------------------
def complexes(hgnc: pd.DataFrame) -> dict:
    up2h, _ = ca.uniprot_to_hgnc(hgnc)
    genes = amc_genes()
    ids = genes["hgnc_id"].tolist()
    y_all = (genes["partition"] == SETS[0]).to_numpy(float)
    d = amc_design()
    sources = {}
    try:
        sources["CORUM"] = SRC.parse_corum(SRC.read_gz_text(SRC.corum_path()), up2h) + (SRC.CORUM_NAME,)
    except FetchError as exc:
        sources["CORUM"] = (None, {"status": f"not retrieved: {str(exc)[:160]}"}, SRC.CORUM_NAME)
    try:
        sources["ComplexPortal"] = SRC.parse_complex_portal(SRC.read_gz_text(SRC.complex_portal_path()), up2h) \
            + (SRC.COMPLEX_PORTAL_NAME,)
    except FetchError as exc:
        sources["ComplexPortal"] = (None, {"status": f"not retrieved: {str(exc)[:160]}"}, SRC.COMPLEX_PORTAL_NAME)
    role = {"CORUM": "primary source for S6", "ComplexPortal": "sensitivity source"}
    if sources["CORUM"][0] is None:
        role["ComplexPortal"] = "declared substitute for CORUM (CORUM not retrieved)"
    gene_rows, scans, summary = [], [], {}
    for k, (name, (long, counts, mname)) in enumerate(sources.items()):
        summary[name] = {"role": role[name], "parse_counts": counts, "file": _source_meta(mname)}
        if long is None:
            continue
        long = long[long.groupby("complex_id")["hgnc_id"].transform("nunique") >= 2]      # at least two subunits
        in_any = set(long["hgnc_id"])
        x = d["hgnc_id"].isin(in_any).to_numpy(float)
        for r in BR.firth_contrast(d, d["in_S"].to_numpy(float), x, "member of at least one complex",
                                   min_exposed=CX.MIN_EXPOSED):
            gene_rows.append({"source": name, **r})
        M, cids = CX.membership_matrix(long, ids)
        A = CX.cocomplex_adjacency(M)
        pd_ = CX.pair_density_contrast(A, y_all, BR.rng_for("complex_pairs", k + 1))
        sc = CX.complex_scan(long, ids, y_all)
        sym = genes.set_index("hgnc_id")["approved_symbol"]
        sc["member_symbols"] = sc["member_hgnc_ids"].map(lambda t: ";".join(sym[g] for g in t.split(";")))
        sc.insert(0, "source", name)
        scans.append(sc)
        n_in = {s: int(genes.loc[genes["partition"] == s, "hgnc_id"].isin(in_any).sum()) for s in SETS}
        summary[name].update(complexes_with_two_or_more_mapped_subunits=int(long["complex_id"].nunique()),
                             complexes_containing_an_amc_gene=int(len(cids)),
                             amc_genes_in_a_complex=n_in, n_catalogue={s: int((genes["partition"] == s).sum())
                                                                        for s in SETS},
                             cocomplex_pair_density=pd_, complexes_tested_in_scan=int(len(sc)),
                             scan_min_q=float(sc["q_bh_within_scan"].min()) if len(sc) else None,
                             scan_n_p_lt_0_05=int((sc["p_fisher"] < 0.05).sum()))
    return {"summary": summary, "gene_level": pd.DataFrame(gene_rows),
            "scan": pd.concat(scans, ignore_index=True) if scans else pd.DataFrame()}


# ----------------------------------------------------------------------------------------------------------------
# 4. Fetal protein detection (S7)
# ----------------------------------------------------------------------------------------------------------------
def fetal_proteome(hgnc: pd.DataFrame) -> dict:
    genes = amc_genes()
    not_assessed = ("fetal skeletal muscle, cartilage and bone: not assessed (no open gene- or protein-level "
                    "dataset identified; the Human Proteome Map has no such fetal sample)")
    try:
        p_tsv, p_cfg = SRC.hpm_paths()
    except FetchError as exc:
        return {"summary": {"status": "not assessable", "reason": f"not retrieved: {str(exc)[:160]}",
                            "not_assessed": not_assessed}, "tests": pd.DataFrame(), "genes": None}
    groups = SRC.hpm_groups(SRC.read_gz_text(p_cfg))
    values, counts = SRC.parse_hpm(SRC.read_gz_text(p_tsv), groups, SRC.ensembl_to_hgnc(hgnc))
    det = CX.fetal_detection(values, groups, genes)
    d = amc_design()
    dm = det.set_index("hgnc_id").reindex(d["hgnc_id"])
    y = d["in_S"].to_numpy(float)
    rows = []
    for col, label in (("detected_fetal_heart", "protein detected in fetal heart"),
                       ("detected_any_fetal_tissue", "protein detected in any fetal tissue")):
        for r in BR.firth_contrast(d, y, dm[col].to_numpy(float), label, min_exposed=CX.MIN_EXPOSED):
            rows.append({"outcome_definition": "SpectralCount > 0 (Human Proteome Map, Expression Atlas E-PROT-1)", **r})
    shares = {c: {s: {"detected": int(det.loc[det["partition"] == s, c].sum()),
                      "n": int((det["partition"] == s).sum())} for s in SETS}
              for c in det.columns if c.startswith("detected_")}
    summary = {"status": "ok", "source": "Human Proteome Map (Kim et al. 2014) as Expression Atlas E-PROT-1",
               "file": _source_meta(SRC.HPM_NAME), "parse_counts": counts,
               "fetal_groups": groups.loc[groups["fetal"], "label"].tolist(),
               "detection_rule": "SpectralCount > 0; genes without a row are not detected",
               "detected_by_partition": shares, "not_assessed": not_assessed}
    return {"summary": summary, "tests": pd.DataFrame(rows), "genes": det}


def write_secondary(phys: dict, cx: dict, fp: dict) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    dump(phys["summary"], OUT / "physical_network_bridging.json")
    if phys["edges"] is not None:
        phys["edges"].to_parquet(PROC_OUT / "m11_physical_interaction_edges.parquet", index=False)
    dump(cx["summary"], OUT / "complex_enrichment_summary.json")
    write_csv(cx["gene_level"], OUT / "complex_gene_level_contrast.csv")
    write_csv(cx["scan"], OUT / "complex_scan.csv")
    dump(fp["summary"], OUT / "fetal_proteome_summary.json")
    write_csv(fp["tests"], OUT / "fetal_proteome_contrast.csv")
    if fp["genes"] is not None:
        fp["genes"].to_parquet(PROC_OUT / "m11_fetal_protein_detection.parquet", index=False)


# ----------------------------------------------------------------------------------------------------------------
# 5. Hub variants: AlphaMissense and structural location (S8)
# ----------------------------------------------------------------------------------------------------------------
def hub_variants(n_jobs: int | None = None) -> dict:
    n_jobs = n_jobs_default() if n_jobs is None else n_jobs
    v = pd.read_parquet(RESULTS / "m3" / "variant_coordinates.parquet")
    ann, istatus = HV.annotate(v, n_jobs)
    both = ann.dropna(subset=["am_afdb", "am_protvar"])
    cols = ["gene", "hgnc_id", "uniprot_acc", "clinvar_variation_id", "protein_change", "position",
            "clinvar_position", "numbering", "ref", "alt", "label", "model_id", "fragment", "plddt", "domain_class",
            "am_pathogenicity", "am_class", "am_source", "am_afdb", "am_protvar", "am_status", "sasa", "rsa",
            "buried_rsa_lt_0.20", "interface_partners", "interface_status", "location_class"]
    summary = {"n_variants": int(len(ann)), "am_status": ann["am_status"].value_counts().to_dict(),
               "am_source": ann["am_source"].value_counts().to_dict(),
               "am_class": ann["am_class"].value_counts().to_dict(),
               "location_class": ann["location_class"].value_counts().to_dict(),
               "interface_status_by_accession": istatus,
               "consistency_afdb_vs_protvar": {"n_variants_with_both": int(len(both)),
                                               "max_abs_difference": float((both["am_afdb"] - both["am_protvar"]).abs().max())
                                               if len(both) else None},
               "rsa_core_threshold": HV.RSA_CORE,
               "caveats": ["Every variant in this table is a ClinVar pathogenic or likely pathogenic missense "
                           "variant selected by M3, so high AlphaMissense scores are expected (the predictor was "
                           "calibrated on ClinVar-like labels); the comparison between M3 labels is exploratory.",
                           "Accessibility comes from AlphaFold monomer or fragment models: residues buried in "
                           "a complex, or close to a fragment end or to a low-confidence region, appear exposed.",
                           "Interface status exists only where PDBe-KB lists an experimental complex for the "
                           "human accession; elsewhere it is 'not assessed', not 'no interface'.",
                           "M3 labels are disease-level (HPO), not patient-level; M3 found no contracture-only class."]}
    return {"variants": ann[cols], "comparison": HV.compare(ann), "summary": summary}


def write_hub(hv: dict) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    write_csv(hv["variants"], OUT / "hub_variant_alphamissense_location.csv")
    write_csv(hv["comparison"], OUT / "hub_variant_label_comparison.csv")
    dump(hv["summary"], OUT / "hub_variant_summary.json")


# ----------------------------------------------------------------------------------------------------------------
# 6. Curated mechanical-coupling layer and the MYH3 reversal score
# ----------------------------------------------------------------------------------------------------------------
def mechanical_layer(hgnc: pd.DataFrame) -> dict:
    from . import m5 as M5
    symbols = dict(zip(hgnc["hgnc_id"], hgnc["symbol"]))
    m5_edges = pd.read_parquet(RESULTS / "m5" / "signed_graph_edges.parquet")
    table = pd.read_parquet(RESULTS / "m5" / "drug_target_actions.parquet")
    ginfo = json.loads((RESULTS / "m5" / "graph_summary.json").read_text())
    beta = float(ginfo["beta"])
    db = m5_edges[m5_edges["source_type"] == "database"]
    layer = ML.edge_table(symbols, set(zip(db["source_hgnc"], db["target_hgnc"])))
    genes = amc_genes()
    harm = pd.read_parquet(PROCESSED / "harmonized_gene_sets.parquet")
    partition = dict(zip(harm["hgnc_id"], harm["partition"]))
    layer["source_partition"] = layer["source_hgnc"].map(partition).fillna("not in catalogue")
    layer["target_partition"] = layer["target_hgnc"].map(partition).fillna("not in catalogue")
    nodes = ML.node_universe(m5_edges, table, genes["hgnc_id"], layer)
    graphs = ML.build_graphs(m5_edges, layer)
    A = {k: ca.signed_adjacency(e, nodes) for k, e in graphs.items()}
    rho, _ = ca.spectral_radius_abs(A[ML.GRAPHS[0]])
    cases = M5.case_scores(table, {k: (a, nodes) for k, a in A.items()}, beta, symbols)
    cases["m11_curated_edges_in_graph"] = cases["graph"].map(
        {k: int((e["layer"] == ML.SOURCE_TYPE).sum()) for k, e in graphs.items()})
    fp = ML.footprint(graphs, nodes, beta, ML.MYH3, symbols, partition)
    alld = ML.all_drug_scores(table, graphs, nodes, beta, ML.MYH3)

    k13 = cases[(cases["case"] == "MYH3_GoF") & (cases["operator"] == "K_k1to3")].set_index("graph")["reversal_score"]
    sc = {g: (None if pd.isna(k13.get(g, np.nan)) else float(k13[g])) for g in ML.GRAPHS}
    defined_without = sc[ML.GRAPHS[0]] is not None or sc[ML.GRAPHS[1]] is not None
    defined_with = {g: sc[g] is not None for g in ML.GRAPHS[2:]}
    idx = {n: i for i, n in enumerate(nodes)}
    out_deg = {g: int(abs(A[g][idx[ML.MYH3]]).sum()) for g in ML.GRAPHS}
    reach = fp.groupby("graph").agg(nodes_reached=("hgnc_id", "size"),
                                    intersection_genes_reached=("partition", lambda x: int((x == SETS[0]).sum())),
                                    amc_only_genes_reached=("partition", lambda x: int((x == SETS[1]).sum())))
    summary = {
        "disclaimer": DISCLAIMER,
        "layer": {"n_edges": int(len(layer)), "max_edges_by_design": ML.MAX_EDGES,
                  "by_evidence_level": layer["evidence_level"].value_counts().to_dict(),
                  "by_tier": layer["tier"].value_counts().to_dict(),
                  "all_quotes_found_verbatim": bool(layer["found_verbatim"].all()),
                  "edges_already_in_database_graph": int(layer["already_in_database_graph"].sum()),
                  "text_checked": layer["text_checked"].value_counts().to_dict(),
                  "source_type": ML.SOURCE_TYPE,
                  "gap": "No admitted edge links sarcomere force to a named mechanosensor gene; MYH3 connects "
                         "directly to signalling nodes. Candidates that failed the admission rules are listed in "
                         "mechanical_coupling_not_admitted.csv."},
        "graphs": {g: {"edges": int(len(e)), "m11_curated_edges": int((e["layer"] == ML.SOURCE_TYPE).sum()),
                       "m5_curated_edges": int((e["layer"] == "literature_curated_m5").sum()),
                       "myh3_outgoing_edges": out_deg[g]} for g, e in graphs.items()},
        "beta": beta, "beta_source": "results/m5/graph_summary.json (0.5 / spectral radius of the database graph)",
        "spectral_radius_database_graph_recomputed": rho, "beta_times_spectral_radius": beta * rho,
        "myh3_reversal_score_K_k1to3": sc,
        "myh3_score_defined_without_m11_layer": bool(defined_without),
        "myh3_score_defined_with_m11_layer": defined_with,
        "myh3_score_defined_only_because_of_curated_edges": bool(not defined_without and any(defined_with.values())),
        "interpretation": (
            "Para-aminoblebbistatin has one directed target, MYH3 (tau = -1), which is the disease gene itself "
            "(m = +1). Its propagated vector is therefore exactly the negative of the propagated disease vector "
            "and the reversal score equals +1 whenever MYH3 has an outgoing edge. The score is defined only "
            "because of the curated M11 edges; its value carries no information about efficacy, and it does not "
            "depend on which curated edges are used or on their signs."),
        "myh3_footprint": {g: {k: int(v) for k, v in r.items()} for g, r in reach.to_dict("index").items()},
        "all_drug_scores": {"n_drugs_with_directed_target": int(len(alld)),
                            "n_defined_without_m11_layer": int(alld["defined_without_m11_layer"].sum()),
                            "n_defined_only_with_m11_layer": int(alld["defined_only_with_m11_layer"].sum()),
                            "n_positive_G2": int((alld[f"reversal_score_{ML.GRAPHS[2]}"] > 0).sum()),
                            "n_positive_G3": int((alld[f"reversal_score_{ML.GRAPHS[3]}"] > 0).sum()),
                            "note": "Every score against the MYH3 vector is defined only because of the curated "
                                    "layer when MYH3 has no outgoing database edge. The ranking is not validated."},
        "caveats": [
            "The layer is hand-curated from six papers; it is not a systematic review and its coverage is uneven.",
            "MYH3 -> SMAD3 / MAPK14 rest on over-expression of wild-type MYH3 in HEK cells; in the same paper the "
            "spondylocarpotarsal-synostosis alleles lower this signalling, so a gain-of-function vector of +1 on "
            "MYH3 does not represent those alleles.",
            "The hypercontractile distal-arthrogryposis alleles (Whittle 2020) act through muscle tension on the "
            "notochord; that route is mechanical and has no gene-level target in the retrieved sources.",
            "Signs for FLNB and FBN2 edges are inferred from knock-out phenotypes; 'p38' and 'TGF-beta' are mapped "
            "to MAPK14 and TGFB1 by assumption.",
        ],
    }
    return {"layer": layer, "cases": cases, "footprint": fp, "all_drugs": alld, "summary": summary,
            "not_admitted": pd.DataFrame(ML.NOT_ADMITTED)}


def write_mechanical(ml: dict) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    write_csv(ml["layer"], PROC_OUT / "m11_mechanical_coupling_edges.csv")
    write_csv(ml["layer"][["source_symbol", "target_symbol", "sign", "evidence_level", "citation", "pmid",
                           "text_checked", "source_document", "quote", "found_verbatim"]],
              OUT / "mechanical_coupling_quote_verification.csv")
    write_csv(ml["not_admitted"], OUT / "mechanical_coupling_not_admitted.csv")
    write_csv(ml["cases"], OUT / "myh3_reversal_scores.csv")
    write_csv(ml["footprint"], OUT / "myh3_downstream_footprint.csv")
    write_csv(ml["all_drugs"], OUT / "myh3_all_drug_scores.csv")
    dump(ml["summary"], OUT / "mechanical_coupling_summary.json")


# ----------------------------------------------------------------------------------------------------------------
def run(n_jobs: int | None = None, log=print) -> dict:
    np.random.seed(SEED)                               # every sampler uses its own seeded generator (BR.rng_for)
    OUT.mkdir(parents=True, exist_ok=True)
    PROC_OUT.mkdir(parents=True, exist_ok=True)
    SRC.ensure_manifest_entries()
    hgnc = load_hgnc()
    br = bridging(n_jobs, log)
    write_bridging(br)
    phys = physical_network(hgnc, n_jobs)
    cx = complexes(hgnc)
    fp = fetal_proteome(hgnc)
    write_secondary(phys, cx, fp)
    log("[m11] secondary network, complex and proteome analyses done")
    hv = hub_variants(n_jobs)
    write_hub(hv)
    ml = mechanical_layer(hgnc)
    write_mechanical(ml)
    log("[m11] hub variants and mechanical layer done")
    return {"primary": primary_record(br), "bridging": br["summary"], "physical": phys["summary"],
            "complexes": cx["summary"], "fetal_proteome": fp["summary"], "hub_variants": hv["summary"],
            "mechanical": ml["summary"]}


if __name__ == "__main__":
    r = run()
    print(json.dumps({k: r["primary"][k] for k in ("effect", "ci95", "p_value", "outcome")}, indent=1))
