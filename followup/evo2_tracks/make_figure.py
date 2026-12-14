"""ev5 figure: (a) repeat confound before / after normalisation on background windows; (b) primary universe ranking
with FBN2; (c) chr5 interval profile (50-kb bins) with breakpoints and FBN2; (d) Evo 2 score vs M1 diffusion score."""
import json, os, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, "src")
STYLE = sys.argv[1] if len(sys.argv) > 1 else None
E = pd.read_csv("results/ev5_elements.csv")
T = pd.read_csv("results/ev5_tests.csv")
BG = pd.read_csv("results/ev5_background_windows.csv"); BG = BG[BG.both_strands]
IG = pd.read_csv("results/ev5_intergenic_bins.csv")
iv = json.load(open("data/intervals_grch38_0based.json"))
U = E[(E.interval == "chr5_GRCh37") & (E.element == "exons") & E.scorable].copy()
prim = T.iloc[0]

FOCAL, GREY = "#c2410c", "#9ca3af"
GROUPS = [("protein-coding", lambda b: b == "protein_coding", "#1f4e79"),
          ("lncRNA", lambda b: b == "lncRNA", "#8fb3d1"),
          ("pseudogene", lambda b: "pseudogene" in b, "#7b5ea7"),
          ("other non-coding", lambda b: True, "#c4c4c4")]


def group_of(b):
    for name, f, col in GROUPS:
        if f(b):
            return name
U["group"] = U.biotype.map(group_of)

fig = plt.figure(figsize=(7.2, 6.4))
gs = fig.add_gridspec(2, 3, height_ratios=[1, 1], width_ratios=[1, 1.25, 1], hspace=0.5, wspace=0.5)
axA = fig.add_subplot(gs[0, 0]); axB = fig.add_subplot(gs[0, 1:]); axC = fig.add_subplot(gs[1, :2]); axD = fig.add_subplot(gs[1, 2])

# (a) confound
r_raw = T[T.analysis == "S9 Spearman raw_mean_c vs soft_combined (background windows)"].rho.iloc[0]
r_z = T[T.analysis == "S9 Spearman mean_z vs soft_combined (background windows)"].rho.iloc[0]
axA.scatter(BG.soft_combined, BG.raw_mean_c - BG.raw_mean_c.mean(), s=5, color="#6b7280", alpha=0.6, lw=0, label=f"raw log-likelihood (rho {r_raw:.2f})")
axA.scatter(BG.soft_combined, BG.mean_z, s=5, color="#1f4e79", alpha=0.6, lw=0, label=f"normalised z (rho {r_z:.2f})")
axA.set_xlabel("repeat-masked fraction of window")
axA.set_ylabel("window mean (centred)")
axA.set_title(f"Repeat confound ({len(BG)} windows)", loc="left", fontsize=7)
axA.legend(frameon=False, fontsize=6, loc="upper left", markerscale=2)
axA.margins(0.04)

# (b) primary ranking
U = U.sort_values("S", ascending=False).reset_index(drop=True)
U["rank"] = np.arange(1, len(U) + 1)
for name, f, col in GROUPS:
    d = U[U.group == name]
    axB.scatter(d["rank"], d.S, s=7, color=col, lw=0, label=f"{name} (n={len(d)})")
thr = int(prim.threshold_R)
axB.axvline(thr + 0.5, color="k", lw=0.6, ls="--")
axB.text(thr + 2, U.S.max(), "top 5%", fontsize=6, va="top")
fb = U[U.symbol == "FBN2"].iloc[0]
axB.scatter([fb["rank"]], [fb.S], s=40, facecolor="none", edgecolor=FOCAL, lw=1.2, zorder=5)
axB.annotate("FBN2", (fb["rank"], fb.S), xytext=(fb["rank"] + 25, fb.S + 0.15 * (U.S.max() - U.S.min())),
             fontsize=7, color=FOCAL, arrowprops=dict(arrowstyle="-", color=FOCAL, lw=0.6))
axB.set_xlabel("rank in deletion (1 = most predictable)")
axB.set_ylabel("normalised constraint score S\n(mean per-base z)")
axB.set_title(f"FBN2 rank {int(prim.R)} of {int(prim.N)}, p = {prim.p:.3f}: {prim.verdict}", loc="right", fontsize=7)
axB.legend(frameon=False, fontsize=6, loc="upper right", markerscale=1.5)
axB.margins(0.03)

# (c) profile
mid = (IG.bin_start0 + IG.bin_end0) / 2 / 1e6
axC.plot(mid, IG.mean_z_all, color="#1f4e79", lw=0.8, label="all bases")
axC.plot(mid, IG.mean_z_intergenic, color=GREY, lw=0.6, label="intergenic bases")
axC.axhline(0, color="k", lw=0.4)
fbg = E[(E.symbol == "FBN2") & (E.element == "exons") & (E.interval == "chr5_GRCh37")].iloc[0]
axC.axvspan(fbg.gene_start0 / 1e6, fbg.gene_end0 / 1e6, color=FOCAL, alpha=0.25, lw=0)
axC.text((fbg.gene_start0 + fbg.gene_end0) / 2e6, axC.get_ylim()[1], "FBN2", color=FOCAL, fontsize=6, ha="center", va="top")
for key, ls in (("chr5_GRCh37", "-"), ("chr5_GRCh38", ":")):
    for x in iv[key][1:]:
        axC.axvline(x / 1e6, color="k", lw=0.7, ls=ls)
axC.set_xlabel("chr5 position, GRCh38 (Mb)")
axC.set_ylabel("mean z per 50-kb bin")
axC.set_title("Profile along the primary deletion interval", loc="left", fontsize=7)
from matplotlib.lines import Line2D
h, l = axC.get_legend_handles_labels()
h += [Line2D([], [], color="k", lw=0.7), Line2D([], [], color="k", lw=0.7, ls=":")]
l += ["breakpoints, primary reading", "breakpoints, GRCh38 reading"]
axC.legend(h, l, frameon=False, fontsize=6, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=4)
axC.margins(x=0.01)

# (d) vs M1
J = U[U.m1_scored].dropna(subset=["rwr_z_leave_locus_out"])
axD.scatter(J.rwr_z_leave_locus_out, J.S, s=8, color="#1f4e79", lw=0)
fj = J[J.symbol == "FBN2"]
axD.scatter(fj.rwr_z_leave_locus_out, fj.S, s=40, facecolor="none", edgecolor=FOCAL, lw=1.2)
axD.annotate("FBN2", (fj.rwr_z_leave_locus_out.iloc[0], fj.S.iloc[0]), xytext=(5, 5), textcoords="offset points", fontsize=6, color=FOCAL)
s5 = T[T.analysis == "S5 Spearman S vs M1 rwr_z_leave_locus_out"].iloc[0]
axD.set_xlabel("M1 network diffusion z")
axD.set_ylabel("Evo 2 score S")
axD.set_title(f"vs M1 (n={int(s5.n)}): rho {s5.rho:.2f}, p {s5.p:.2f}", loc="left", fontsize=7)
axD.margins(0.05)

for ax, l in zip((axA, axB, axC, axD), "abcd"):
    ax.text(-0.16 if l in "ab" else -0.08, 1.08, l, transform=ax.transAxes, fontweight="bold", fontsize=9, ha="right")
fig.savefig("results/ev5_figure.png", dpi=300, bbox_inches="tight")
fig.savefig("results/ev5_figure.pdf", bbox_inches="tight")
print("saved")
