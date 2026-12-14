"""CG Part 1: chondrocyte specificity against zebrafish spinal curvature (design: CG_preregistration.md).
Inputs: kit/ (analysis kit) and xs_zebrafish_labels.csv (Track C per-gene zebrafish labels). Output: cg_results.csv"""
import sys
import numpy as np, pandas as pd
sys.path.insert(0, "kit"); import amc_kit as K

LABELS = sys.argv[1] if len(sys.argv) > 1 else "xs_zebrafish_labels.csv"
g = K.load_genes()
z = pd.read_csv(LABELS)
Z = z.merge(g[["hgnc_id", "in_S", "cds_length", "LOEUF", "pubmed_count", "gtex_tau"] + K.PANEL], on="hgnc_id", how="left")
assert len(Z) == len(z) == 1431 and Z.limb_z_chondrocyte.notna().all()
Z["K_comp"] = Z[K.KC].mean(axis=1); Z["ind_A"] = Z.in_A.astype(float); Z["ind_S"] = Z.in_S.astype(float)

def fit(D, y, pred, label, role, depth=True, extra=("ind_A",), min_events=0, binary=False):
    d = K.design(D); yy = d[y].to_numpy(float)
    base = {"analysis": label, "role": role, "outcome": y, "predictor": pred, "n": len(d), "events": int(yy.sum())}
    if yy.sum() < min_events: return {**base, "status": "not assessable"}
    X = d[["const"] + K.COV].copy()
    if depth: X["z_log_depth"] = K.zs(np.log10(1 + d.depth_main.astype(float))).to_numpy()
    for e in extra: X[e] = d[e].to_numpy(float)
    X["x"] = d[pred].to_numpy(float) if binary else K.zs(d[pred]).to_numpy()
    r = K.firth_logistic(X, yy, test=["x"]).set_index("term").loc["x"]; b, p2 = float(r.beta), float(r.p_plrt)
    return {**base, "status": "assessed", "or_per_sd": np.exp(b), "ci_low": float(np.exp(r.ci_low)), "ci_high": float(np.exp(r.ci_high)),
            "p_two_sided": p2, "p_one_sided_or_gt_1": p2 / 2 if b > 0 else 1 - p2 / 2, "se_log_or": float(r.se)}

out = Z[~Z.in_A & ~Z.in_S]
res = [
 fit(Z, "f_strict", "in_A", "check: Track C primary reproduced (AMC membership, no in_A covariate)", "handling check", extra=(), binary=True),
 fit(Z, "f_strict", "limb_z_chondrocyte", "PRIMARY: chondrocyte -> STRICT zebrafish spinal curvature, all disease genes", "primary", min_events=30),
 fit(Z, "f_liver", "limb_z_chondrocyte", "negative control: zebrafish liver phenotype", "control"),
 fit(Z, "f_pigment", "limb_z_chondrocyte", "negative control: zebrafish pigment-cell phenotype", "control"),
 fit(out, "f_strict", "limb_z_chondrocyte", "S1: genes on neither Latypova list (low power)", "secondary", extra=()),
 fit(Z, "f_strict", "K_comp", "S2: muscle-tendon composite K, primary model", "secondary"),
 fit(Z, "f_broad", "limb_z_chondrocyte", "S3: BROAD embryonic curvature (non-specific)", "secondary"),
 fit(Z, "f_strict_a", "limb_z_chondrocyte", "S4: vertebral-column-only outcome", "secondary"),
 fit(Z, "f_strict", "limb_z_chondrocyte", "S5: without depth covariate", "secondary", depth=False),
 fit(Z, "f_strict", "limb_z_chondrocyte", "S6: without in_A covariate", "secondary", extra=()),
 fit(Z, "f_strict", "limb_z_chondrocyte", "S7: with in_S added", "secondary", extra=("ind_A", "ind_S")),
]
R = pd.DataFrame(res); R.to_csv("cg_results.csv", index=False)
pd.set_option("display.width", 220); pd.set_option("display.max_colwidth", 75)
print(R[["analysis", "n", "events", "status", "or_per_sd", "ci_low", "ci_high", "p_two_sided", "p_one_sided_or_gt_1"]].to_string(index=False))
p = R[R.role == "primary"].iloc[0]
if p.status == "assessed": print("OR detectable with 80% power, one-sided 0.05:", round(float(np.exp(2.487 * p.se_log_or)), 2))

# ---------------- post hoc (exploratory; defined after the primary result)
def fit2(D, y, preds):
    d = K.design(D); X = d[["const"] + K.COV].copy(); X["z_log_depth"] = K.zs(np.log10(1 + d.depth_main.astype(float))).to_numpy()
    X["ind_A"] = d.ind_A.to_numpy(float)
    for p_ in preds: X[p_] = K.zs(d[p_]).to_numpy()
    r = K.firth_logistic(X, d[y].to_numpy(float), test=list(preds)).set_index("term")
    return {p_: (float(np.exp(r.loc[p_, "beta"])), float(np.exp(r.loc[p_, "ci_low"])), float(np.exp(r.loc[p_, "ci_high"])), float(r.loc[p_, "p_plrt"])) for p_ in preds}, d, X

def row(a, pred, t): return {"analysis": a, "predictor": pred, "or_per_sd": t[0], "ci_low": t[1], "ci_high": t[2], "p_two_sided": t[3]}
ph = []
for s_ in K.PANEL: ph.append(row("PH1: single limb score, primary model", s_, fit2(Z, "f_strict", [s_])[0][s_]))
o, _, _ = fit2(Z, "f_strict", K.PANEL)
for s_ in K.PANEL: ph.append(row("PH2: five limb scores jointly", s_, o[s_]))
_, d1, X1 = fit2(Z, "f_strict", ["limb_z_chondrocyte"]); Xm = X1.to_numpy(float); y = d1.f_strict.to_numpy(float); j = list(X1.columns).index("limb_z_chondrocyte")
b_obs = K._firth_fit(Xm, y)[0][j]; rng = np.random.default_rng(42); B = 2000
ge = sum(K._firth_fit(Xm, rng.permutation(y))[0][j] >= b_obs for _ in range(B))
ph.append({"analysis": "PH3: permutation test of the primary (B=2000, seed 42), one-sided", "predictor": "limb_z_chondrocyte", "p_one_sided": (ge + 1) / (B + 1)})
ev = d1[d1.f_strict == 1].sort_values("limb_z_chondrocyte", ascending=False)
ph.append(row("PH4: primary without the 5 event genes of highest chondrocyte score", "limb_z_chondrocyte", fit2(Z[~Z.hgnc_id.isin(ev.hgnc_id.head(5))], "f_strict", ["limb_z_chondrocyte"])[0]["limb_z_chondrocyte"]))
Zr = Z.assign(chon_rank=Z.limb_z_chondrocyte.rank())
ph.append(row("PH5: rank-transformed chondrocyte score", "chon_rank", fit2(Zr, "f_strict", ["chon_rank"])[0]["chon_rank"]))
ph.append(row("PH6: primary without collagen (COL*) genes", "limb_z_chondrocyte", fit2(Z[~Z.symbol.str.match(r"^COL\d")], "f_strict", ["limb_z_chondrocyte"])[0]["limb_z_chondrocyte"]))
loo = [(s_,) + fit2(Z[Z.hgnc_id != h], "f_strict", ["limb_z_chondrocyte"])[0]["limb_z_chondrocyte"] for h, s_ in zip(ev.hgnc_id, ev.symbol)]
L = pd.DataFrame(loo, columns=["dropped", "or", "lo", "hi", "p2"]).sort_values("or"); L.to_csv("cg_leave_one_out.csv", index=False)
ph.append(row("PH7: leave-one-event-gene-out, smallest OR (dropped " + L.iloc[0].dropped + ")", "limb_z_chondrocyte", tuple(L.iloc[0][["or", "lo", "hi", "p2"]])))
pd.DataFrame(ph).to_csv("cg_posthoc.csv", index=False); ev[["hgnc_id", "symbol", "in_A", "limb_z_chondrocyte"]].to_csv("cg_zebrafish_event_genes.csv", index=False)
print("post hoc: LOO OR range", round(L["or"].min(), 3), round(L["or"].max(), 3), "| max p", round(L.p2.max(), 4), "| perm p", round((ge + 1) / (B + 1), 4),
      "| chondrocyte-osteoblast Spearman", round(float(Z[["limb_z_chondrocyte", "limb_z_osteoblast"]].corr(method="spearman").iloc[0, 1]), 3))
