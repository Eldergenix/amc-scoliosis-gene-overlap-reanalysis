"""M2 runner: persistent homology of the AMC gene sets (blueprint 4.4) and finite-field
polynomial dynamical systems of two regulatory modules (blueprint 4.5).

Run with ``python -m amc_sc.m2`` (PYTHONPATH=src). Regenerates every file in results/m2/ from the
processed M1 network and the cached inputs. All designs and the single empirical target were
fixed before the disease-set results were computed (CHANGELOG_m2.md, section 0).
"""
from __future__ import annotations

import json
import os
import time

import numpy as np
import pandas as pd

from . import PROCESSED, RESULTS, SEED
from . import diffusion as DF
from . import network as NW
from . import topology as T

OUT = RESULTS / "m2"
PRIMARY = "notm040_tissue"
B_NULL = 500
HEAT_T_PRIMARY = 2.0                 # M1 nested-CV selection (results/m1/m1_params.json)
HEAT_T_SENSITIVITY = (0.5, 1.0)
TOP_GENERATORS = 5
ALPHA = 0.05
TARGET_NAME = "h1_persistence_intersection_gt_amc_only"
TARGET_STAT = "sub_diff_h1_total_persistence"
SETS = ("amc_sc_intersection", "amc_only")


def n_jobs_default() -> int:
    return int(os.environ.get("AMC_SC_JOBS", max(1, min(8, (os.cpu_count() or 2) - 2))))


def _cfg_name(metric: str, t) -> str:
    return f"{metric}_t{t:g}" if metric == "diffusion" else metric


def _jsonable(x):
    if isinstance(x, dict):
        return {k: _jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_jsonable(v) for v in x]
    if isinstance(x, (np.floating, float)):
        x = float(x)
        return x if np.isfinite(x) else None
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, np.bool_):
        return bool(x)
    return x


def compute_ph(B: int = B_NULL, n_jobs: int | None = None, log=print) -> dict:
    """Persistent homology of the intersection and AMC-only gene sets with both nulls.
    Nothing is written; ``write_ph`` saves the returned tables. Large operators (full heat kernel,
    all-pairs shortest paths; 2.3 GB each) live in memory one at a time and are never cached on disk."""
    n_jobs = n_jobs_default() if n_jobs is None else n_jobs
    nodes, W = NW.load_network(PRIMARY)
    _, L = NW.normalized_operators(W)
    n = W.shape[0]
    deg = nodes["degree"].to_numpy()
    sym = nodes["symbol"].to_numpy()
    pos = np.where(nodes["partition"].to_numpy() == SETS[0])[0]
    neg = np.where(nodes["partition"].to_numpy() == SETS[1])[0]
    amc = np.r_[pos, neg]
    lp, ln = np.arange(len(pos)), len(pos) + np.arange(len(neg))      # local indices into amc

    # ---- null draws (shared by every metric)
    rng = np.random.default_rng(SEED)
    cbins = DF.degree_bins(deg[amc], T.N_CONTRAST_BINS)
    perm_p, perm_n = DF.permute_labels_within_bins(rng, cbins, lp, ln, B)
    gbins = DF.degree_bins(deg, T.N_BACKGROUND_BINS)
    bg_sets = {SETS[0]: DF.matched_random_sets(rng, gbins, pos, B),
               SETS[1]: DF.matched_random_sets(rng, gbins, neg, B)}

    configs = [("diffusion", HEAT_T_PRIMARY, True), ("shortest_path", None, True)] + \
              [("diffusion", t, False) for t in HEAT_T_SENSITIVITY]
    summary = {"network": PRIMARY, "n_nodes": int(n), "set_sizes": {SETS[0]: int(len(pos)), SETS[1]: int(len(neg))},
               "B": int(B), "seed": SEED, "subsample_size": int(min(len(pos), len(neg))),
               "n_subsamples": T.R_SUBSAMPLES, "contrast_degree_bins": T.N_CONTRAST_BINS,
               "background_degree_bins": T.N_BACKGROUND_BINS, "primary_configurations": [],
               "p_value_definition": "(1 + #{null >= observed}) / (B + 1); p_lower uses <=",
               "configurations": {}}
    dgm_rows, betti_rows, generators, contrast_draws, background_draws = [], [], [], [], []
    for metric, t, primary in configs:
        name = _cfg_name(metric, t)
        maxdim = 2 if primary else 1
        t0 = time.time()
        # ---- operator for this configuration
        if metric == "shortest_path":
            op = T.shortest_path_rows(T.edge_length_graph(W), np.arange(n))

            def dist(idx, op=op):
                return T.symmetrize(op[np.ix_(idx, idx)])
        elif primary:
            op = T.heat_columns(L, np.arange(n), t)                   # symmetric kernel: rows = columns

            def dist(idx, op=op):
                Hs = op[idx]
                return T.gram_to_distance(Hs @ Hs.T)
        else:
            op = T.heat_columns(L, amc, t)
            D_amc = T.diffusion_distance(op)

            def dist(idx, D_amc=D_amc):                              # only the AMC genes are needed
                raise RuntimeError("sensitivity scales have no background null")
        log(f"[m2] {name}: operator ready after {time.time() - t0:.0f} s")
        D = dist(amc) if primary else D_amc
        cfg = {"metric": metric, "t": t, "primary": primary, "maxdim": maxdim, "sets": {}}
        if primary:
            summary["primary_configurations"].append(name)
        dgms = {}
        for sname, loc in ((SETS[0], lp), (SETS[1], ln)):
            Ds = D[np.ix_(loc, loc)]
            dg = T.rips(Ds, maxdim)
            dgms[sname] = dg
            cfg["sets"][sname] = {"observed": T.diagram_statistics(dg, Ds)}
            for k, d in enumerate(dg):
                for b_, d_ in d:
                    dgm_rows.append((name, metric, t, sname, k, b_, d_, d_ - b_))
        top = max(T.finite_bars(d)[:, 1].max() for dg in dgms.values() for d in dg if len(T.finite_bars(d)))
        grid = np.linspace(0.0, float(top), T.N_GRID)
        for sname, dg in dgms.items():
            for k, d in enumerate(dg):
                bc = T.betti_curve(d, grid)
                betti_rows += [(name, metric, t, sname, k, e, int(v)) for e, v in zip(grid, bc)]
        # between-set contrast: observed and label-permutation null
        obs = T.contrast_statistics(D, lp, ln, T.task_rng(T.STREAM_OBSERVED, 0), maxdim)
        null = pd.DataFrame(T.contrast_null(D, perm_p, perm_n, maxdim, n_jobs))
        cfg["contrast"] = {k: T.empirical_p(null[k].to_numpy(), v) for k, v in obs.items()}
        contrast_draws.append(null.assign(configuration=name, draw=np.arange(len(null))))
        cfg["wasserstein_persim_order1"] = _persim_w1(dgms)
        # each set against degree-matched random sets from the whole network
        if primary:
            for sname in SETS:
                bn = pd.DataFrame(T.set_null([dist(s) for s in bg_sets[sname]], maxdim, n_jobs))
                background_draws.append(bn[T.stat_keys(maxdim)].assign(
                    configuration=name, gene_set=sname, draw=np.arange(len(bn))))
                o = cfg["sets"][sname]["observed"]
                cfg["sets"][sname]["background_null"] = {
                    k: T.empirical_p(bn[k].to_numpy(), o[k]) for k in T.stat_keys(maxdim)}
            for g in T.h1_generators(D[np.ix_(lp, lp)], dgms[SETS[0]][1], TOP_GENERATORS):
                generators.append(_describe_generator(g, name, nodes, pos, W, sym))
        summary["configurations"][name] = cfg
        del op, dist
        log(f"[m2] {name}: done after {time.time() - t0:.0f} s")

    tgt = summary["configurations"][_cfg_name("diffusion", HEAT_T_PRIMARY)]["contrast"][TARGET_STAT]
    summary["target"] = {"name": TARGET_NAME, "statistic": TARGET_STAT,
                         "configuration": _cfg_name("diffusion", HEAT_T_PRIMARY), "alpha": ALPHA,
                         "observed_difference": tgt["observed"], "p_upper": tgt["p_upper"],
                         "supported": bool(tgt["p_upper"] < ALPHA)}
    summary["notes"] = [
        "Statistics use finite bars only; the infinite H0 bar is excluded.",
        "sub_* statistics: larger set subsampled to the smaller set's size (mean over subsamples); "
        "full_* statistics: complete sets of unequal size.",
        "Secondary statistics are descriptive; no multiplicity correction was applied.",
    ]
    diagrams = pd.DataFrame(dgm_rows, columns=["configuration", "metric", "t", "gene_set", "dim", "birth",
                                               "death", "persistence"])
    betti = pd.DataFrame(betti_rows, columns=["configuration", "metric", "t", "gene_set", "dim", "epsilon",
                                              "betti"])
    gens = {
        "gene_set": SETS[0],
        "method": "shortest loop through the birth edge: the birth edge of an H1 class plus the shortest path "
                  "(summed distance) between its endpoints in the Rips graph of strictly shorter edges",
        "non_uniqueness": "Generators are not unique. A cycle through the birth edge is a class born at that "
                          "filtration value; it equals the persistence generator only modulo earlier-born classes.",
        "interpretation": "Cycles are loops in the metric space of the gene set, not necessarily cycles of direct "
                          "interactions; n_direct_network_edges counts consecutive gene pairs that are STRING edges.",
        "generators": generators}
    def _long(frames, ids):
        df = pd.concat(frames, ignore_index=True).melt(id_vars=ids, var_name="statistic", value_name="value")
        return df.dropna(subset=["value"]).reset_index(drop=True)
    return {"summary": _jsonable(summary), "diagrams": diagrams, "betti": betti, "generators": _jsonable(gens),
            "contrast_draws": _long(contrast_draws, ["configuration", "draw"]),
            "background_draws": _long(background_draws, ["configuration", "gene_set", "draw"])}


def write_ph(ph: dict) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "persistent_homology_summary.json").write_text(json.dumps(ph["summary"], indent=1))
    ph["diagrams"].to_parquet(OUT / "persistence_diagrams.parquet", index=False)
    ph["betti"].to_csv(OUT / "betti_curves.csv", index=False, float_format="%.10g")
    (OUT / "h1_generators.json").write_text(json.dumps(ph["generators"], indent=1))
    ph["contrast_draws"].to_parquet(OUT / "ph_contrast_null_draws.parquet", index=False)
    ph["background_draws"].to_parquet(OUT / "ph_background_null_draws.parquet", index=False)


def run_ph(B: int = B_NULL, n_jobs: int | None = None, log=print) -> dict:
    ph = compute_ph(B, n_jobs, log)
    write_ph(ph)
    return ph["summary"]


def _persim_w1(dgms: dict) -> dict:
    import warnings
    import persim
    out = {}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for k in (0, 1):
            a, b = T.finite_bars(dgms[SETS[0]][k]), T.finite_bars(dgms[SETS[1]][k])
            out[f"h{k}"] = float(persim.wasserstein(a, b)) if len(a) and len(b) else \
                T.wasserstein(a, b, 1)
    return out


def _describe_generator(g: dict, cfg_name: str, nodes: pd.DataFrame, pos: np.ndarray, W, sym) -> dict:
    cyc = pos[np.asarray(g["cycle"])]                       # network node indices
    pairs = list(zip(cyc, np.r_[cyc[1:], cyc[:1]]))
    direct = int(sum(W[i, j] != 0 for i, j in pairs))
    return {"configuration": cfg_name, "rank": g["rank"], "birth": g["birth"], "death": g["death"],
            "persistence": g["persistence"], "n_vertices": int(len(cyc)),
            "cycle_symbols": [str(s) for s in sym[cyc]],
            "cycle_hgnc_ids": [str(h) for h in nodes["hgnc_id"].to_numpy()[cyc]],
            "birth_edge_symbols": [str(sym[pos[g["birth_edge"][0]]]), str(sym[pos[g["birth_edge"][1]]])],
            "birth_edge_ties": g["birth_edge_ties"],
            "n_direct_network_edges": direct, "n_cycle_edges": int(len(pairs)),
            "local_indices": [int(i) for i in g["cycle"]]}


def write_targets(ph: dict) -> dict:
    t = ph["target"]
    targets = {TARGET_NAME: {
        "observed": {"statistic": t["statistic"], "configuration": t["configuration"],
                     "difference_intersection_minus_amc_only": t["observed_difference"],
                     "p_one_sided": t["p_upper"], "alpha": t["alpha"], "B": ph["B"]},
        "met": bool(t["supported"])}}
    (OUT / "m2_targets.json").write_text(json.dumps(_jsonable(targets), indent=1))
    return targets


def run(B: int = B_NULL, n_jobs: int | None = None) -> dict:
    from . import pds as P
    ph = run_ph(B, n_jobs)
    targets = write_targets(ph)
    pds = P.run(OUT)
    return {"ph": ph, "targets": targets, "pds": pds}


if __name__ == "__main__":
    out = run()
    print(json.dumps(_jsonable(out["targets"]), indent=1))
