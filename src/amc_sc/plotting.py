"""Publication figures. Every number drawn is read from a file under results/.
Each function returns the Figure and writes figures/<name>.pdf and .png (300 dpi)."""
from __future__ import annotations

import json

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from . import FIGURES, RESULTS

FOCAL = "#1f5fa8"        # the method / quantity the panel is about
COMPARATOR = "#9aa0a6"   # baselines and unadjusted estimates
ALERT = "#c0392b"        # thresholds and targets only
SIZES = (8, 7, 6)        # titles+axis labels / legend+annotations / ticks
DOUBLE_COL = 7.2         # inches


def style():
    mpl.rcdefaults()          # start from library defaults so that figures do not depend on the calling session
    mpl.rcParams.update({
        "font.size": SIZES[0], "axes.titlesize": SIZES[0], "axes.labelsize": SIZES[0],
        "legend.fontsize": SIZES[1], "xtick.labelsize": SIZES[2], "ytick.labelsize": SIZES[2],
        "axes.titleweight": "regular", "axes.titlelocation": "left",
        "axes.spines.top": False, "axes.spines.right": False,
        "xtick.direction": "out", "ytick.direction": "out", "legend.frameon": False,
        "savefig.dpi": 300, "figure.dpi": 150, "pdf.fonttype": 42, "ps.fonttype": 42,
        "font.family": "sans-serif", "axes.linewidth": 0.6, "lines.linewidth": 1.0,
    })


def letter(ax, s, dx=-0.02, dy=1.04):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=SIZES[0] + 2, fontweight="bold",
            ha="right", va="bottom")


def save(fig, name):
    FIGURES.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGURES / f"{name}.pdf")
    fig.savefig(FIGURES / f"{name}.png", dpi=300)
    return fig


def fig_m0():
    """Overlap enrichment under two universes; category contrast before/after adjustment;
    covariate associations with intersection membership."""
    style()
    ov = pd.read_csv(RESULTS / "m0/overlap_enrichment.csv")
    pre = pd.read_csv(RESULTS / "m0/contrast_prespecified_categories.csv")
    cm = pd.read_csv(RESULTS / "m0/contrast_covariate_model.csv").set_index("term")
    summ = json.loads((RESULTS / "m0/m0_summary.json").read_text())
    fig = plt.figure(figsize=(DOUBLE_COL, 3.5))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.0, 1.55], height_ratios=[1, 1.15], wspace=1.05, hspace=0.95,
                          left=0.17, right=0.975, top=0.87, bottom=0.13)
    # a: fold enrichment, two universes
    ax = fig.add_subplot(gs[0, 0])
    rows = [("all protein-coding\ngenes", ov.iloc[0]), ("curated disease\ngenes only", ov.iloc[-1])]
    for i, (lab, r) in enumerate(rows):
        ax.plot([1, r.fold_enrichment], [i, i], color=COMPARATOR, lw=0.8, zorder=1)
        ax.plot(r.fold_enrichment, i, "o", color=FOCAL, ms=5, zorder=2)
        ax.text(r.fold_enrichment + 0.45, i, f"{r.fold_enrichment:.1f}×", va="center", fontsize=SIZES[1])
    ax.axvline(1, color="k", lw=0.6)
    ax.set_yticks([0, 1], [r[0] for r in rows])
    ax.set_ylim(1.6, -0.6)
    ax.set_xlim(0, 14)
    ax.set_xlabel("Fold enrichment of the overlap")
    ax.set_title("Overlap shrinks threefold among\ndisease genes", pad=6)
    letter(ax, "a", dx=-0.62)
    # c: covariates
    ax = fig.add_subplot(gs[1, 0])
    terms = [("z_log_pubmed", "publication count"), ("z_loeuf", "LoF tolerance (LOEUF)"),
             ("z_tau", "tissue specificity"), ("z_log_cds", "coding length")]
    for i, (t, lab) in enumerate(terms):
        r = cm.loc[t]
        col = FOCAL if r.p_plrt < 0.05 else COMPARATOR
        ax.plot([r.ci_low, r.ci_high], [i, i], color=col, lw=1.2)
        ax.plot(r.beta, i, "o", color=col, ms=4.5)
    ax.axvline(0, color="k", lw=0.6)
    ax.set_yticks(range(len(terms)), [t[1] for t in terms])
    ax.set_ylim(len(terms) - 0.4, -0.6)
    ax.set_xlabel("Log-odds of intersection per SD")
    ax.set_title("Only publication count predicts\nintersection membership", pad=6)
    letter(ax, "c", dx=-0.62)
    # b: forest, naive vs adjusted
    ax = fig.add_subplot(gs[:, 1])
    pre = pre.sort_values("or_adj").reset_index(drop=True)
    y = np.arange(len(pre))
    ax.plot(pre.or_naive, y, "o", mfc="white", mec=COMPARATOR, ms=4.5, mew=0.9, label="unadjusted", zorder=2)
    ax.hlines(y, pre.or_adj_ci_low, pre.or_adj_ci_high, color=FOCAL, lw=1.2, zorder=3)
    ax.plot(pre.or_adj, y, "o", color=FOCAL, ms=4.5, label="adjusted (95% CI)", zorder=4)
    ax.axvline(1, color="k", lw=0.6)
    ax.set_xscale("log")
    ax.set_xticks([0.25, 0.5, 1, 2, 4], ["0.25", "0.5", "1", "2", "4"])
    ax.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
    ax.set_xlim(0.17, 5.5)
    ax.set_yticks(y, [f"{c}  ({int(n)})" for c, n in zip(pre.table1_category, pre.n_in_category)])
    ax.set_ylim(-0.7, len(pre) - 0.3)
    ax.set_xlabel("Odds ratio, intersection vs AMC-only")
    ax.set_title("No functional category separates\nthe sets after FDR correction", pad=6)
    ax.legend(loc="lower left", bbox_to_anchor=(0.5, 0.0), handletextpad=0.3, borderaxespad=0.2)
    letter(ax, "b", dx=-0.6, dy=1.02)
    fig._caption = (f"n = {summ['n_contrast_complete_cases']} AMC genes with complete covariates; category sizes in parentheses; "
                    f"Firth logistic regression; adjustment for coding length, publication count, tissue specificity, LOEUF; smallest BH q = {pre.q_adj.min():.2f}.")
    return save(fig, "fig1_m0_overlap_and_contrast")


def _strip(ax, x, vals, color, filled=True):
    rng = np.random.default_rng(0)
    jit = rng.uniform(-0.16, 0.16, len(vals))
    ax.plot(x + jit, vals, "o", ms=2.6, mfc=color if filled else "white", mec=color, mew=0.6, alpha=0.75, zorder=2)
    ax.hlines(np.median(vals), x - 0.3, x + 0.3, color="k", lw=1.3, zorder=3)


def fig_m1():
    """Cross-validated ranking performance (two tasks) and the chr5 deletion profile."""
    style()
    f1 = pd.read_csv(RESULTS / "m1/cv_task1_folds.csv")
    f2 = pd.read_csv(RESULTS / "m1/cv_task2_folds.csv")
    t = pd.read_csv(RESULTS / "m1/chr5_cnv_dissection.csv")
    fig = plt.figure(figsize=(DOUBLE_COL, 3.3))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 0.95, 1.75], wspace=0.42, left=0.075, right=0.985, top=0.83, bottom=0.2)
    # a: task 1
    ax = fig.add_subplot(gs[0])
    order = [("random", "random", COMPARATOR), ("degree", "degree\nonly", COMPARATOR), ("rwr", "RWR", FOCAL), ("heat", "heat\nkernel", FOCAL)]
    for i, (m, lab, col) in enumerate(order):
        _strip(ax, i, f1.loc[f1.method == m, "auroc"].to_numpy(), col)
    ax.axhline(0.78, color=ALERT, lw=0.8, ls="--")
    ax.text(-0.45, 0.787, "target", color=ALERT, fontsize=SIZES[1], va="bottom", ha="left")
    ax.set_xticks(range(4), [o[1] for o in order])
    ax.set_xlim(-0.55, 3.55)
    ax.set_ylim(0.4, 0.86)
    ax.set_ylabel("AUROC, held-out genes")
    ax.set_title("Diffusion beats degree,\nmisses the 0.78 target", pad=6)
    letter(ax, "a", dx=-0.2)
    # b: task 2
    ax = fig.add_subplot(gs[1])
    order2 = [("degree", "degree\nonly", COMPARATOR), ("unsigned_rwr", "unsigned\nRWR", COMPARATOR), ("signed_rwr", "signed\nRWR", FOCAL)]
    for i, (m, lab, col) in enumerate(order2):
        _strip(ax, i, f2.loc[f2.method == m, "auroc"].to_numpy(), col)
    ax.axhline(0.5, color="k", lw=0.6)
    ax.set_xticks(range(3), [o[1] for o in order2])
    ax.set_xlim(-0.55, 2.55)
    ax.set_ylim(0.4, 0.86)
    ax.set_yticklabels([])
    ax.set_title("Within AMC genes:\nmodest separation", pad=6)
    letter(ax, "b", dx=-0.06)
    # c: chr5 profile
    ax = fig.add_subplot(gs[2])
    x = (t["start"] + t["end"]) / 2e6
    yv = t["rwr_z_leave_locus_out"]
    b38 = t["in_grch38_reading"]
    hl = t["approved_symbol"].isin(["FBN2", "MEGF10", "PITX1"])
    ax.axhline(0, color="k", lw=0.5)
    ax.vlines(x[~hl], 0, yv[~hl], color=COMPARATOR, lw=0.6, zorder=1)
    ax.plot(x[~hl & b38], yv[~hl & b38], "o", ms=3, color=COMPARATOR, zorder=2)
    ax.plot(x[~hl & ~b38], yv[~hl & ~b38], "o", ms=3, mfc="white", mec=COMPARATOR, mew=0.8, zorder=2)
    ax.vlines(x[hl], 0, yv[hl], color=FOCAL, lw=1.0, zorder=3)
    ax.plot(x[hl], yv[hl], "o", ms=4.5, color=FOCAL, zorder=4)
    lab = t[hl | (yv > 3)]
    for _, r in lab.iterrows():
        xx = (r["start"] + r["end"]) / 2e6
        is_hl = r["approved_symbol"] in ("FBN2", "MEGF10", "PITX1")
        ax.annotate(r["approved_symbol"], (xx, r["rwr_z_leave_locus_out"]), xytext=(0, 5), textcoords="offset points",
                    ha="center", va="bottom", fontsize=SIZES[1], fontstyle="italic", color=FOCAL if is_hl else "k")
    ax.plot([], [], "o", ms=4.5, color=FOCAL, label="highlighted in the paper")
    ax.plot([], [], "o", ms=3, color=COMPARATOR, label="other deleted gene")
    ax.plot([], [], "o", ms=3, mfc="white", mec=COMPARATOR, mew=0.8, label="inside only under GRCh37")
    ax.legend(loc="upper left", handletextpad=0.3, borderaxespad=0.0, labelspacing=0.3)
    ax.set_xlabel("Position on chromosome 5 (Mb, GRCh38)")
    ax.set_ylabel("Network proximity (z)")
    ax.set_ylim(min(-2.2, yv.min() - 0.3), yv.max() + 3.4)
    ax.set_xlim(x.min() - 0.4, x.max() + 0.4)
    ax.set_title("Of the three highlighted chr5 genes,\nonly FBN2 shows network proximity", pad=6)
    letter(ax, "c", dx=-0.13)
    fig._caption = ("a: held-out intersection genes ranked against all other genes; b: held-out AMC genes, intersection vs AMC-only. "
                    "5 repeats x 5 folds (25 points per method; bar = median); RWR = random walk with restart; hyper-parameters chosen on training folds. "
                    f"c: {len(t)} protein-coding genes in the DECIPHER 260667 interval that are network nodes; "
                    "z = proximity to the remaining AMC-scoliosis seed genes, from 10,000 degree-matched seed sets with all interval genes removed from the seeds.")
    return save(fig, "fig2_m1_crossvalidation_and_chr5")


SECOND = "#d98032"       # second gene set (AMC-only) wherever two sets are compared


def fig_m2():
    """Persistent homology: H1 diagrams, the between-set contrast null, and each set against
    degree-matched random gene sets (diffusion distance, t = 2)."""
    style()
    cfg = "diffusion_t2"
    pdg = pd.read_parquet(RESULTS / "m2/persistence_diagrams.parquet")
    cn = pd.read_parquet(RESULTS / "m2/ph_contrast_null_draws.parquet")
    bn = pd.read_parquet(RESULTS / "m2/ph_background_null_draws.parquet")
    ph = json.loads((RESULTS / "m2/persistent_homology_summary.json").read_text())
    c = ph["configurations"][cfg]
    sets = [("amc_sc_intersection", "intersection", FOCAL), ("amc_only", "AMC-only", SECOND)]
    fig = plt.figure(figsize=(DOUBLE_COL, 2.9))
    gs = fig.add_gridspec(1, 3, width_ratios=[1, 1, 1.15], wspace=0.5, left=0.085, right=0.985, top=0.8, bottom=0.19)
    # a: H1 diagram
    ax = fig.add_subplot(gs[0])
    h1 = pdg[(pdg.configuration == cfg) & (pdg.dim == 1)]
    lim = [h1.birth.min() * 0.97, h1.death.max() * 1.03]
    ax.plot(lim, lim, color="k", lw=0.6)
    for key, lab, col in sets:
        d = h1[h1.gene_set == key]
        ax.plot(d.birth, d.death, "o", ms=3.5, mfc="none" if key == "amc_only" else col, mec=col, mew=0.9,
                label=f"{lab} ({len(d)} loops)")
    ax.set_xlim(lim); ax.set_ylim(lim)
    ax.set_xlabel("Birth (diffusion distance)")
    ax.set_ylabel("Death (diffusion distance)")
    ax.legend(loc="lower right", handletextpad=0.2, borderaxespad=0.1)
    ax.set_title("Few, short-lived loops\nin either gene set", pad=6)
    letter(ax, "a", dx=-0.22)
    # b: contrast null
    ax = fig.add_subplot(gs[1])
    stat = ph["target"]["statistic"]
    null = cn[(cn.configuration == cfg) & (cn.statistic == stat)]["value"].to_numpy()
    obs = ph["target"]["observed_difference"]
    ax.hist(null, bins=30, color=COMPARATOR, edgecolor="white", linewidth=0.3)
    ax.axvline(obs, color=FOCAL, lw=1.4)
    ax.annotate(f"observed\np = {ph['target']['p_upper']:.2f}", (obs, ax.get_ylim()[1] * 0.93), xytext=(6, 0),
                textcoords="offset points", ha="left", va="top", fontsize=SIZES[1], color=FOCAL)
    ax.set_xlabel("Loop persistence, intersection − AMC-only")
    ax.set_ylabel(f"Label permutations (of {len(null)})")
    ax.set_title("Loop persistence does not\ndiffer between the sets", pad=6)
    letter(ax, "b", dx=-0.22)
    # c: each set vs degree-matched random sets
    ax = fig.add_subplot(gs[2])
    rng = np.random.default_rng(0)
    for i, (key, lab, col) in enumerate(sets):
        nv = bn[(bn.configuration == cfg) & (bn.gene_set == key) & (bn.statistic == "h1_total_persistence")]["value"].to_numpy()
        ax.plot(i + rng.uniform(-0.2, 0.2, len(nv)), nv, "o", ms=1.6, color=COMPARATOR, alpha=0.5, mew=0, zorder=1)
        o = c["sets"][key]["observed"]["h1_total_persistence"]
        ax.plot(i, o, "D", ms=5.5, color=col, mec="k", mew=0.5, zorder=3)
    ax.plot([], [], "o", ms=3, color=COMPARATOR, label="degree-matched random sets")
    ax.plot([], [], "D", ms=5, color="k", mfc="white", label="observed gene set")
    ax.set_xticks([0, 1], [s_[1] for s_ in sets])
    ax.set_xlim(-0.6, 1.6)
    ax.set_ylim(0, None)
    ax.set_ylabel("Total loop persistence")
    ax.legend(loc="upper right", handletextpad=0.2, borderaxespad=0.0)
    ax.set_title("Both AMC sets exceed random\ngene sets (nominal p ≈ 0.01)", pad=6)
    letter(ax, "c", dx=-0.2)
    pv = {k: c["sets"][k]["background_null"] for k, _, _ in sets}
    fig._caption = (f"Vietoris-Rips persistence on diffusion distance (t = 2) between {ph['set_sizes']['amc_sc_intersection']} intersection and "
                    f"{ph['set_sizes']['amc_only']} AMC-only genes in the network. b: {ph['B']} degree-stratified label permutations, sets size-matched by subsampling. "
                    f"c: {ph['B']} degree-matched random sets per gene set; p-values uncorrected.")
    fig._pv = pv
    return save(fig, "fig3_m2_persistent_homology")


def fig_m5():
    """Sign-filter outcomes per target gene, the neuromuscular-blocker negative control, and coverage."""
    style()
    ap = pd.read_parquet(RESULTS / "m5/all_pairs_scored.parquet")
    gsum = json.loads((RESULTS / "m5/graph_summary.json").read_text())
    ma = pd.read_csv(RESULTS / "m5/mechanism_annotations.csv", comment="#")
    db = ap[ap["source_type"] == "database"]
    order = ["SAFE", "NEEDS_MANUAL_REVIEW", "REJECTED"]
    labels = ["direction\nopposes\nmechanism", "needs\nmanual\nreview", "rejected"]
    inter = db[db["partition"] == "amc_sc_intersection"]
    tab = inter.groupby(["target_gene", "filter_status"]).size().unstack(fill_value=0).reindex(columns=order, fill_value=0)
    tab = tab.loc[tab.sum(axis=1).sort_values(ascending=False).index].head(16)
    fig = plt.figure(figsize=(DOUBLE_COL, 4.0))
    gs = fig.add_gridspec(2, 2, width_ratios=[0.72, 1.45], height_ratios=[0.5, 1.0], wspace=0.78, hspace=1.15,
                          left=0.095, right=0.975, top=0.88, bottom=0.11)
    # a: counts per gene
    ax = fig.add_subplot(gs[:, 0])
    m = tab.to_numpy()
    top = np.log10(m.max() + 1) * 1.25
    ax.imshow(np.log10(m + 1), cmap="Blues", aspect="auto", vmin=0, vmax=top)
    for i in range(m.shape[0]):
        for j in range(m.shape[1]):
            v = m[i, j]
            ax.text(j, i, str(v) if v else "·", ha="center", va="center", fontsize=SIZES[1],
                    color="white" if np.log10(v + 1) > 0.62 * top else "k")
    ax.set_xticks(range(3), labels)
    ax.set_yticks(range(len(tab)), tab.index, fontstyle="italic")
    ax.tick_params(length=0)
    for sp_ in ax.spines.values():
        sp_.set_visible(False)
    ax.set_title("Drug–gene pairs by\nsign-filter outcome", pad=6)
    letter(ax, "a", dx=-0.3, dy=1.02)
    # b: negative control
    ax = fig.add_subplot(gs[0, 1])
    cur = db[db["is_curarizing"] & (db["allele_class"] == "LoF")]
    genes = [g for g in ["CHRNA1", "CHRNG"] if g in set(cur["target_gene"])]
    drugs = sorted(cur["drug"].unique())
    grid = np.full((len(genes), len(drugs)), np.nan)
    for _, r in cur.iterrows():
        grid[genes.index(r["target_gene"]), drugs.index(r["drug"])] = 1.0 if r["filter_status"] == "REJECTED" else 0.0
    n_tot = int(np.sum(~np.isnan(grid))); n_rej = int(np.nansum(grid))
    assert n_rej == n_tot, "figure title claims all pairs rejected"
    ax.imshow(np.ma.masked_invalid(grid), cmap=mpl.colors.ListedColormap([COMPARATOR, ALERT]), vmin=0, vmax=1, aspect="auto")
    for i in range(len(genes)):
        for j in range(len(drugs)):
            if grid[i, j] == 1:
                ax.text(j, i, "×", ha="center", va="center", color="white", fontsize=SIZES[0], fontweight="bold")
    ax.set_xticks(range(len(drugs)), [d.capitalize() for d in drugs], rotation=40, ha="right", rotation_mode="anchor")
    ax.set_yticks(range(len(genes)), [f"{g} loss" for g in genes], fontstyle="italic")
    ax.set_xticks(np.arange(-0.5, len(drugs)), minor=True)
    ax.set_yticks(np.arange(-0.5, len(genes)), minor=True)
    ax.grid(which="minor", color="white", lw=1.5)
    ax.tick_params(which="both", length=0)
    for sp_ in ax.spines.values():
        sp_.set_visible(False)
    ax.set_title(f"Negative control: all {n_tot} neuromuscular-blocker pairs on\nacetylcholine-receptor loss of function are rejected (×)", pad=6)
    letter(ax, "b", dx=-0.2, dy=1.12)
    # c: coverage of the 229 intersection genes
    ax = fig.add_subplot(gs[1, 1])
    mi = ma[ma["partition"] == "amc_sc_intersection"]
    cov = gsum["coverage_intersection_genes"]
    rows = [("mechanism documented", int((mi["call"].astype(str) != "unknown").sum())),
            ("in the signed graph", cov["in_graph"]),
            ("has an outgoing edge", cov["with_outgoing_edges"]),
            ("has a drug of known action", inter["target_gene"].nunique()),
            ("has a mechanism-opposing drug", inter[inter["filter_status"] == "SAFE"]["target_gene"].nunique())]
    n = cov["n"]
    y = np.arange(len(rows))
    ax.barh(y, [r[1] for r in rows], color=FOCAL, height=0.62)
    for yi, (lab, v) in zip(y, rows):
        ax.text(v + 3, yi, str(v), va="center", fontsize=SIZES[1])
    ax.axvline(n, color="k", lw=0.6, ls=":")
    ax.text(n, -0.75, f"all {n}", ha="right", va="bottom", fontsize=SIZES[1])
    ax.set_yticks(y, [r[0] for r in rows])
    ax.set_ylim(len(rows) - 0.45, -0.95)
    ax.set_xlim(0, n * 1.04)
    ax.set_xlabel("Intersection genes")
    ax.set_title("Coverage limits the analysis: few genes are reachable", pad=6)
    letter(ax, "c", dx=-0.4, dy=1.02)
    fig._caption = ("a: database-derived drug-gene pairs (ChEMBL mechanisms) for the 16 intersection genes with most pairs; 'direction opposes mechanism' means only "
                    "that the drug's direction of action is opposite to the gene's documented mechanism class. b: non-depolarizing neuromuscular blockers retrieved "
                    "from ChEMBL against acetylcholine-receptor subunit genes in their loss-of-function class. c: number of the 229 intersection genes at each "
                    "stage. Computational hypotheses for research, not treatment recommendations.")
    return save(fig, "fig6_m5_sign_filter")


def fig_m3():
    """Allele labels along the five hub proteins, and AIS GWAS gene-set comparisons."""
    style()
    v = pd.read_parquet(RESULTS / "m3/variant_coordinates.parquet")
    e = json.loads((RESULTS / "m3/ais_gwas_enrichment.json").read_text())
    tg = json.loads((RESULTS / "m3/m3_targets.json").read_text())
    fig = plt.figure(figsize=(DOUBLE_COL, 3.0))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.2, 1.0], wspace=0.95, left=0.085, right=0.98, top=0.8, bottom=0.17)
    # a: unique residue positions per label
    ax = fig.add_subplot(gs[0])
    genes = ["RYR1", "FBN2", "PIEZO2", "MYH3", "TNNI2"]
    for i, g in enumerate(genes):
        d = v[v.gene == g]
        pos_s = d[d.label == "scoliosis_positive"]["position"].unique()
        pos_u = d[d.label == "unlabelled"]["position"].unique()
        n_c = int((d.label == "contracture_only").sum())
        ax.hlines(i, 0, d["position"].max(), color="k", lw=0.5)
        ax.vlines(pos_s, i, i - 0.34, color=FOCAL, lw=0.5)
        ax.vlines(pos_u, i, i + 0.34, color=COMPARATOR, lw=0.5)
        ax.text(5350, i, f"{len(pos_s)} / {n_c} / {len(pos_u)}", va="center", ha="left", fontsize=SIZES[1])
    ax.text(5350, -0.6, "sites: scoliosis /\ncontracture-only /\nunlabelled", va="bottom", ha="left", fontsize=SIZES[2])
    ax.plot([], [], color=FOCAL, lw=1.2, label="scoliosis-positive condition")
    ax.plot([], [], color=COMPARATOR, lw=1.2, label="unlabelled")
    ax.legend(loc="lower right", bbox_to_anchor=(0.97, 0.0), handlelength=1.0, handletextpad=0.4, borderaxespad=0.0)
    ax.set_yticks(range(len(genes)), genes, fontstyle="italic")
    ax.set_ylim(len(genes) - 0.4, -0.9)
    ax.set_xlim(-60, 5300)
    ax.set_xlabel("Residue position of pathogenic missense variants")
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.set_title("No hub has contracture-only alleles,\nso spatial separation cannot be tested", pad=6)
    letter(ax, "a", dx=-0.1)
    # b: GWAS forest
    ax = fig.add_subplot(gs[1])
    studies = list(e["studies"].keys())
    primary = "GCST008789"
    comps = [("intersection_vs_amc_only", "intersection vs\nAMC-only genes"),
             ("top200_candidates_vs_background", "top 200 diffusion\ncandidates vs rest")]
    yt, yl, y = [], [], 0.0
    for ci, (ck, clab) in enumerate(comps):
        ys = []
        for sname in [primary] + [x for x in studies if x != primary]:
            r = e["studies"][sname]["comparisons"][ck]["mean_chi2"]
            col = FOCAL if sname == primary else COMPARATOR
            b, se = r["regression_beta"], r["regression_se"]
            ax.plot([b - 1.96 * se, b + 1.96 * se], [y, y], color=col, lw=1.2)
            ax.plot(b, y, "o", color=col, ms=4.5 if sname == primary else 3.5)
            ys.append(y)
            y += 1
        yt.append(np.mean(ys)); yl.append(clab)
        y += 0.9
    ax.axvline(0, color="k", lw=0.6)
    ax.set_yticks(yt, yl)
    ax.set_ylim(y + 0.9, -0.9)
    ax.plot([], [], "o-", color=FOCAL, ms=4.5, label="primary study (pre-set)")
    ax.plot([], [], "o-", color=COMPARATOR, ms=3.5, label="secondary studies")
    ax.legend(loc="lower right", handlelength=1.6, handletextpad=0.7, borderaxespad=0.0)
    ax.set_xlabel("Shift in AIS association (SD, 95% CI)")
    ax.set_title("AIS association is not enriched\nin the primary GWAS", pad=6)
    letter(ax, "b", dx=-0.38)
    fig._caption = (f"a: {len(v)} ClinVar pathogenic or likely pathogenic single amino-acid substitutions; ticks above the line are sites whose submitted "
                    "condition carries an HPO scoliosis annotation, ticks below are unlabelled sites; numbers give unique sites per class. "
                    "b: competitive regression of the per-gene mean chi-square (no LD correction) on set membership, adjusted for gene length and SNP count; "
                    f"primary study {primary} fixed in advance; secondary studies shown for transparency and uncorrected for multiplicity.")
    return save(fig, "fig4_m3_variants_and_gwas")


REGIME_STYLE = {"homeostatic": ("#1f5fa8", "stays straight"), "hypotonic_collapse": ("#d98032", "hypotonic collapse"),
                "hypercontractile_fusion": ("#7b3294", "buckling with fusion"), "single_curve": ("#8c8c8c", "single curve, no fusion"),
                "out_of_range": ("#d9d9d9", "run stopped (not classified)")}


def fig_m4():
    """Rod model: analytical buckling check, a slice of the regime map, and the calibrated control case."""
    style()
    lb = pd.read_csv(RESULTS / "m4/linear_buckling_validation.csv")
    ph = pd.read_parquet(RESULTS / "m4/mechanobiological_phase_diagram.parquet")
    gm = pd.read_csv(RESULTS / "m4/genotype_mapping.csv")
    oc = pd.read_parquet(RESULTS / "m4/optimal_control_trajectories.parquet")
    fig = plt.figure(figsize=(DOUBLE_COL, 3.3))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.25, 1.0], wspace=0.5, left=0.075, right=0.985, top=0.83, bottom=0.31)
    # a: buckling loads
    ax = fig.add_subplot(gs[0])
    d = lb[(lb.method == "planar_finite_difference_eigenproblem") & (lb.N_s == 60) & (lb.Pi_E == 1.0)]
    kk = np.linspace(0, d.kbar.max(), 200)
    shades = ["#1f5fa8", "#6f9fd0", "#b3cde8"]
    for n, col in zip((1, 2, 3), shades):
        ax.plot(kk, n ** 2 + kk / n ** 2, color=col, lw=1.0)
        dn = d[d.mode_n == n]
        ax.plot(dn.kbar, dn.Pi_F_crit_numeric, "o", mfc="white", mec=col, ms=3.5, mew=0.9)
        ax.text(kk[-1] * 1.05, n ** 2 + kk[-1] / n ** 2, f"n = {n}", va="center", fontsize=SIZES[1], color="k")
    ax.axvline(4, color=ALERT, lw=0.7, ls="--")
    ax.text(4.3, 0.6, "mode switch", color=ALERT, fontsize=SIZES[1], va="bottom")
    ax.set_xlim(-0.5, kk[-1] * 1.27)
    ax.set_ylim(0, None)
    ax.set_xlabel("Foundation stiffness (dimensionless)")
    ax.set_ylabel("Critical load (Euler units)")
    ax.set_title("Solver recovers analytical\nbuckling loads (lines)", pad=6)
    letter(ax, "a", dx=-0.2)
    # b: regime map slice
    ax = fig.add_subplot(gs[1])
    sl = ph[(ph.Pi_delta == 0.01) & (ph.kbar == 1.0) & (ph.Pi_F <= 3.0)]
    for reg, (col, lab) in REGIME_STYLE.items():
        dd = sl[sl.regime == reg]
        if len(dd):
            ax.scatter(dd.Pi_F, dd.Pi_E, s=13, marker="s", color=col, label=lab, linewidths=0)
    lab_map = {"WT": "wild type", "MYH3_gain": "MYH3-type", "CHRNA1_loss": "CHRNA1-type"}
    for _, r in gm[gm.genotype_class.isin(lab_map)].iterrows():
        ax.plot(r.Pi_F, r.Pi_E_at_T, "*", ms=8, mfc="white", mec="k", mew=0.8, zorder=5)
        off = {"WT": (-4, 7), "MYH3_gain": (-4, 7), "CHRNA1_loss": (6, -3)}[r.genotype_class]
        ax.annotate(lab_map[r.genotype_class], (r.Pi_F, r.Pi_E_at_T), xytext=off, textcoords="offset points", fontsize=SIZES[1],
                    bbox=dict(facecolor="white", edgecolor="none", pad=0.6, alpha=0.9), zorder=6)
    ax.set_xlabel("Muscle load (Euler units)")
    ax.set_ylabel("Column stiffness (wild type = 1)")
    ax.set_ylim(0.05, 1.62)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.27), ncol=2, handletextpad=0.2, columnspacing=0.8, borderaxespad=0)
    ax.set_title("A straight column needs load\ninside a corridor", pad=6)
    letter(ax, "b", dx=-0.2)
    # c: control benchmark
    ax = fig.add_subplot(gs[2])
    a = oc[oc.benchmark == "a_MYH3_myosin_inhibitor"]
    for scen, col, lab in (("uncontrolled", REGIME_STYLE["hypercontractile_fusion"][0], "untreated"),
                           ("optimized", FOCAL, "optimized\ninhibitor")):
        dd = a[a.scenario == scen]
        ax.plot(dd.t_weeks, dd.cobb_deg, color=col, lw=1.3)
        ax.text(dd.t_weeks.iloc[-1] + 0.6, dd.cobb_deg.iloc[-1] - (6 if scen == "optimized" else 0), lab, color=col,
                va="center", fontsize=SIZES[1])
    end_opt = float(a[a.scenario == "optimized"].cobb_deg.iloc[-1])
    assert end_opt < 10, "panel title states the optimized case ends below 10 degrees"
    ax.axhline(10, color=ALERT, lw=0.7, ls="--")
    ax.text(a.t_weeks.max() * 1.4, 11.5, "10° threshold", color=ALERT, fontsize=SIZES[1], va="bottom", ha="right")
    ax.set_xlim(a.t_weeks.min(), a.t_weeks.max() * 1.42)
    ax.set_xlabel("Gestational age (weeks)")
    ax.set_ylabel("Cobb angle (degrees)")
    ax.set_xticks([10, 20, 30, 40])
    ax.set_title("Calibrated inhibitor case\nends just under 10°", pad=6)
    letter(ax, "c", dx=-0.22)
    fig._caption = ("Dimensionless model predictions; parameters are not fitted to measurements. a: planar eigenproblem at 60 segments (circles) against "
                    "n^2 + k/n^2 (lines). b: end states of the coupled model for asymmetry 0.01 and foundation stiffness 1; stars mark assumed genotype "
                    "parameter maps (final stiffness on the y-axis), not measurements. c: MYH3-type hypercontractile case; the behaviour was a calibration target.")
    return save(fig, "fig5_m4_rod_model")


def fig_ext1():
    """Extension M7-M13: cell-type specificity (M8), mechanism evidence before and after adjustment (M7), family of primary tests."""
    style()
    c = pd.read_csv(RESULTS / "m8/panel_coefficients.csv")
    d8 = json.loads((RESULTS / "m8/m8_primary_test.json").read_text())
    m7 = pd.read_csv(RESULTS / "m7/m7_models.csv")
    T = pd.read_csv(RESULTS / "m14/primary_tests_m7_m13.csv")
    fig = plt.figure(figsize=(DOUBLE_COL, 3.3))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 0.92, 1.0], wspace=1.18, left=0.125, right=0.97, top=0.80, bottom=0.19)
    # a: per-cell-type odds ratios (adjusted joint model); not-assessed entries are listed, not drawn as zero
    ax = fig.add_subplot(gs[0])
    cj = c[(c.atlas == "limb_cellxgene") & (c.model == "joint") & (c.covariate_adjusted) & c.analysis.str.startswith("primary")].set_index("panel_entry")
    entries = list(d8["panel_entries_assessed"]) + list(d8["panel_entries_not_assessed"])
    ys = np.arange(len(entries))[::-1]
    for y, name in zip(ys, entries):
        if name in cj.index:
            r = cj.loc[name]
            strong = r.or_ci_low > 1 or r.or_ci_high < 1
            col = FOCAL if strong else COMPARATOR
            ax.plot([r.or_ci_low, r.or_ci_high], [y, y], color=col, lw=1.2)
            ax.plot(r.or_per_z, y, "o", color=col, ms=4.5)
        else:
            ax.text(1.0, y, "not assessed", color=COMPARATOR, fontsize=SIZES[2], va="center", ha="center", style="italic",
                    bbox=dict(facecolor="white", edgecolor="none", pad=0.5))
    ax.axvline(1, color="k", lw=0.6)
    ax.set_xscale("log")
    ax.set_xticks([0.75, 1, 1.5, 2]); ax.set_xticklabels(["0.75", "1", "1.5", "2"]); ax.minorticks_off()
    ax.set_xlim(0.62, 2.1)
    ax.set_yticks(ys); ax.set_yticklabels([n.replace("proprioceptive sensory neuron", "proprioceptive\nneuron").replace("notochord/sclerotome", "notochord /\nsclerotome").replace("tenocyte/fibroblast", "tenocyte /\nfibroblast") for n in entries])
    ax.set_ylim(-0.6, len(entries) - 0.4)
    ax.set_xlabel("Odds ratio per unit specificity,\nshared vs AMC-only (95% CI)")
    n_strong = int(((cj.or_ci_low > 1) | (cj.or_ci_high < 1)).sum())
    assert n_strong == 2 and cj.loc["skeletal myocyte"].or_ci_low > 1 and cj.loc["tenocyte/fibroblast"].or_ci_low > 1, "panel a title names myocytes and tenocytes"
    ax.set_title("Shared genes are more myo-\ncyte- and tenocyte-specific", pad=6)
    letter(ax, "a", dx=-0.62)
    # b: M7 mechanism evidence, unadjusted vs adjusted
    ax = fig.add_subplot(gs[1])
    rows = [("P", "any_gof_or_dn", "gain-of-function or\ndominant-negative\n(primary)"), ("S5a", "has_gof_evidence", "gain-of-function\nalone"), ("S5b", "has_dn_evidence", "dominant-negative\nalone")]
    for i, (an, term, lab) in enumerate(rows):
        y = len(rows) - 1 - i
        for model, col, dy, filled in (("unadjusted", COMPARATOR, 0.14, False), ("adjusted", FOCAL, -0.14, True)):
            r = m7[(m7.analysis == an) & (m7.model == model) & (m7.term == term)].iloc[0]
            ax.plot([r.ci95_low, r.ci95_high], [y + dy, y + dy], color=col, lw=1.2)
            ax.plot(r.odds_ratio, y + dy, "o", ms=4.5, mfc=col if filled else "white", mec=col, mew=0.9,
                    label={"unadjusted": "unadjusted", "adjusted": "adjusted (95% CI)"}[model] if i == 0 else None)
    ax.axvline(1, color="k", lw=0.6)
    ax.set_xscale("log"); ax.set_xticks([0.25, 1, 4, 16]); ax.set_xticklabels(["0.25", "1", "4", "16"]); ax.minorticks_off()
    ax.set_xlim(0.17, 16)
    ax.set_yticks(range(len(rows))); ax.set_yticklabels([r[2] for r in rows][::-1])
    ax.set_ylim(-0.6, len(rows) + 0.25)
    ax.set_xlabel("Odds ratio, shared vs AMC-only")
    ax.legend(loc="upper left", handletextpad=0.9, borderaxespad=0.2, handlelength=1.0, ncol=1)
    prim = m7[(m7.analysis == "P") & (m7.model == "adjusted")].iloc[0]
    assert prim.ci95_low < 1 < prim.ci95_high, "panel b title states the adjusted primary interval includes 1"
    ax.set_title("Pooled mechanism evidence:\nnot separable from 1 if adjusted", pad=6)
    letter(ax, "b", dx=-0.72)
    # c: the family of seven primary tests
    ax = fig.add_subplot(gs[2])
    steps = list(T.step)
    ys = np.arange(len(steps))[::-1]
    for y, r in zip(ys, T.itertuples()):
        if r.outcome_after_correction == "not assessable":
            ax.text(0.5, y, "not assessable", color=COMPARATOR, fontsize=SIZES[2], va="center", ha="center", style="italic",
                    transform=ax.get_yaxis_transform())
        else:
            sup = r.outcome_after_correction == "supported"
            ax.plot(r.p_value, y, "o", ms=5, mfc=FOCAL if sup else "white", mec=FOCAL if sup else COMPARATOR, mew=1.0)
            ax.plot(r.bh_q, y, "D", ms=3.5, mfc="none", mec="k", mew=0.7)
    ax.axvline(0.05, color=ALERT, lw=0.7, ls="--")
    ax.text(0.058, len(steps) - 0.45, "0.05", color=ALERT, fontsize=SIZES[2], ha="right", va="bottom")
    ax.set_xscale("log"); ax.set_xlim(1e-3 if T.p_value.min() > 1e-3 else T.p_value.min() / 3, 1.6); ax.invert_xaxis()
    ax.set_yticks(ys); ax.set_yticklabels(steps)
    ax.set_ylim(-0.6, len(steps) - 0.2)
    ax.set_xlabel("p (circle), BH q (diamond)")
    n_sup = int((T.outcome_after_correction == "supported").sum())
    ax.set_title(f"{n_sup} of {len(T)} primary tests\nsupported after BH", pad=6)
    letter(ax, "c", dx=-0.2)
    fig._caption = ("Extension M7-M13. a: odds ratio of shared-set membership per unit cell-type specificity score, joint covariate-adjusted model (M8); "
                    "three panel cell types have no label in a reachable fetal atlas. b: mechanism evidence (M7), unadjusted and adjusted for the M0 covariates; "
                    "only the pooled predictor is a primary test. c: raw p-values and Benjamini-Hochberg q-values of the seven primary tests (family size fixed at 7).")
    return save(fig, "fig7_ext_primary_tests")


def fig_ext2():
    """Tier 3 (M15-M27): cross-species label by gene group (M17), predicted destabilisation by class and protein (M21), family of primary tests."""
    style()
    g = pd.read_csv(RESULTS / "m17/group_proportions.csv")
    pp = pd.read_csv(RESULTS / "m21/per_protein_contrasts.csv")
    T = pd.read_csv(RESULTS / "m28/primary_tests_tier3.csv")
    fig = plt.figure(figsize=(DOUBLE_COL, 3.3))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.0, 1.0, 1.0], wspace=0.95, left=0.085, right=0.97, top=0.80, bottom=0.19)
    # a: share with the label, by gene group
    ax = fig.add_subplot(gs[0])
    gu = g[g.label == "union"].set_index("group")
    order = [("intersection", "shared", FOCAL), ("amc_only", "AMC-\nonly", SECOND), ("scoliosis_only", "scoliosis-\nonly", COMPARATOR), ("background", "other\ngenes", COMPARATOR)]
    for i, (k, lab, col) in enumerate(order):
        r = gu.loc[k]
        ax.plot([i, i], [100 * r.wilson95_low, 100 * r.wilson95_high], color=col, lw=1.4)
        ax.plot(i, 100 * r.share, "o", color=col, ms=5)
        ax.text(i, 100 * r.wilson95_high + 1.2, f"{int(r.n_label1)}/{int(r.n_characterised)}", ha="center", va="bottom", fontsize=SIZES[2])
    ax.set_xticks(range(len(order))); ax.set_xticklabels([o[1] for o in order])
    ax.set_xlim(-0.5, len(order) - 0.5); ax.set_ylim(0, 100 * gu.wilson95_high.max() + 6)
    ax.set_ylabel("Orthologue with spine-curvature\nphenotype (%)")
    assert gu.loc["intersection", "wilson95_low"] > gu.loc["amc_only", "wilson95_high"], "panel a title states shared genes exceed AMC-only genes"
    ax.set_title("Shared genes more often curve\nthe spine in animal mutants", pad=6)
    letter(ax, "a", dx=-0.30)
    # b: mean predicted ddG by protein and class
    ax = fig.add_subplot(gs[1])
    t = pp[pp.predictor == "ddg_thermompnn"].set_index("gene")
    genes = [x for x in ("RYR1", "PIEZO2", "MYH3") if x in t.index]
    for i, gname in enumerate(genes):
        r = t.loc[gname]
        ax.plot(i - 0.14, r.mean_loss_type, "o", color=FOCAL, ms=5, label="loss-type" if i == 0 else None)
        ax.plot(i + 0.14, r.mean_gain_or_dn, "o", mfc="white", mec=SECOND, mew=1.1, ms=5, label="gain-of-function or\ndominant-negative" if i == 0 else None)
        ax.plot([i - 0.14, i + 0.14], [r.mean_loss_type, r.mean_gain_or_dn], color=COMPARATOR, lw=0.7, zorder=0)
        ax.text(i - 0.14, r.mean_loss_type + 0.09, f"{int(r.n_loss_type)}", ha="center", va="bottom", fontsize=SIZES[2])
        ax.text(i + 0.14, r.mean_gain_or_dn + 0.09, f"{int(r.n_gain_or_dn)}", ha="center", va="bottom", fontsize=SIZES[2])
    ax.set_xticks(range(len(genes))); ax.set_xticklabels(genes)
    ax.set_xlim(-0.5, len(genes) - 0.5); ax.set_ylim(0, max(t.mean_loss_type.max(), t.mean_gain_or_dn.max()) + 0.75)
    ax.set_ylabel("Mean predicted destabilisation\n(kcal/mol)")
    ax.legend(loc="upper right", handletextpad=0.4, borderaxespad=0.2, handlelength=1.0)
    d = (t.mean_loss_type - t.mean_gain_or_dn)
    assert d.idxmax() == "RYR1" and d["RYR1"] > 2 * d.drop("RYR1").abs().max(), "panel b title states the difference is carried by RYR1"
    ax.set_title("Stability difference is\ncarried by RYR1", pad=6)
    letter(ax, "b", dx=-0.30)
    # c: family of eight primary tests
    ax = fig.add_subplot(gs[2])
    steps = list(T.step)
    ys = np.arange(len(steps))[::-1]
    for y, r in zip(ys, T.itertuples()):
        if r.outcome_after_correction == "not assessable":
            ax.text(0.5, y, "not assessable", color=COMPARATOR, fontsize=SIZES[2], va="center", ha="center", style="italic", transform=ax.get_yaxis_transform(),
                    bbox=dict(facecolor="white", edgecolor="none", pad=1.0), zorder=3)
        else:
            sup = r.outcome_after_correction == "supported"
            ax.plot(r.p_value, y, "o", ms=5, mfc=FOCAL if sup else "white", mec=FOCAL if sup else COMPARATOR, mew=1.0)
            ax.plot(r.bh_q, y, "D", ms=3.5, mfc="none", mec="k", mew=0.7)
    ax.axvline(0.05, color=ALERT, lw=0.7, ls="--")
    ax.text(0.058, len(steps) - 0.45, "0.05", color=ALERT, fontsize=SIZES[2], ha="right", va="bottom")
    pmin = T.p_value.min()
    ax.set_xscale("log"); ax.set_xlim(1e-3 if pmin > 1e-3 else pmin / 3, 1.6); ax.invert_xaxis()
    ax.set_yticks(ys); ax.set_yticklabels(steps)
    ax.set_ylim(-0.6, len(steps) - 0.2)
    ax.set_xlabel("p (circle), BH q (diamond)")
    n_sup = int((T.outcome_after_correction == "supported").sum())
    ax.set_title(f"{n_sup} of {len(T)} primary tests\nsupported after BH", pad=6)
    letter(ax, "c", dx=-0.2)
    fig._caption = ("Tier 3 (M15-M27). a: share of genes whose mouse or zebrafish orthologue has a spine-curvature phenotype among genes with a characterised mutant (M17), 95% Wilson intervals, counts above. "
                    "b: mean ThermoMPNN-predicted folding free-energy change of loss-type and gain-of-function or dominant-negative substitutions by protein (M21), numbers of substitutions above the points. "
                    "c: raw p-values and Benjamini-Hochberg q-values of the eight primary tests (family size fixed at 8).")
    return save(fig, "fig8_tier3_primary_tests")
