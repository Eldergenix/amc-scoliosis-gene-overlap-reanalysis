"""M8-C1: wide-universe confirmation of the M8 cell-type signal (design: M8C1_preregistration.md).

Inputs (paths relative to the working directory):
  m8c/data/processed/m8_celltype_expression.parquet   M8 cell-type expression table (limb_cellxgene, cao2020)
  m8c/data/raw/external/...                            M0/M8 caches: HGNC, gene2pubmed, gnomAD v2.1.1, GTEx v8, HPO
  m8c/amc-sc-mechanogenomics/                          pipeline repository (amc_sc.stats, amc_sc.m0, amc_sc.covariates)
Outputs: m8c1_results.csv, m8c1_universe_counts.json, m8c1_label_agreement.csv
"""
import collections, json, os, re, sys
import numpy as np, pandas as pd

R = "m8c/amc-sc-mechanogenomics"
os.makedirs(f"{R}/data/raw", exist_ok=True)
if not os.path.exists(f"{R}/data/raw/external"):
    os.symlink(os.path.abspath("m8c/data/raw/external"), f"{R}/data/raw/external")
sys.path.insert(0, f"{R}/src")
import amc_sc.covariates as C, amc_sc.stats as S, amc_sc.m0 as M0  # noqa: E402

H = "m8c/data/raw/external/hpo/"
COV = ["z_log_cds", "z_log_pubmed", "z_tau", "z_loeuf"]
KC = ["limb_z_skeletal_myocyte", "limb_z_tenocyte_fibroblast"]
PANEL = ["skeletal myocyte", "tenocyte/fibroblast", "chondrocyte", "osteoblast", "Schwann cell"]


def specificity(E):  # identical to amc_sc.celltype_atlas.specificity (M8)
    X = E.to_numpy(float); mu, sd = X.mean(1, keepdims=True), X.std(1, ddof=0, keepdims=True); flat = sd[:, 0] == 0
    return pd.DataFrame(np.where(flat[:, None], 0.0, (X - mu) / np.where(sd == 0, 1.0, sd)), index=E.index, columns=E.columns)


def zs(v):
    v = v.astype(float); return (v - v.mean()) / v.std(ddof=0)


def hpo():
    txt = open(H + "hp.obo").read(); ch = collections.defaultdict(set); alt = {}
    for blk in txt.split("\n[Term]\n")[1:]:
        blk = blk.split("\n[Typedef]")[0]; tid = re.search(r"^id: (HP:\d+)", blk, re.M).group(1)
        for a in re.findall(r"^alt_id: (HP:\d+)", blk, re.M): alt[a] = tid
        for p in re.findall(r"^is_a: (HP:\d+)", blk, re.M): ch[p].add(tid)
    def desc(root):
        out, st = {root}, [root]
        while st:
            for c in ch[st.pop()]:
                if c not in out: out.add(c); st.append(c)
        return out
    return desc, alt


def main():
    ce = pd.read_parquet("m8c/data/processed/m8_celltype_expression.parquet")
    L = ce[ce.atlas == "limb_cellxgene"].pivot(index="ensembl_gene_id", columns="cell_type", values="expr")
    Cc = ce[ce.atlas == "cao2020"].pivot(index="ensembl_gene_id", columns="cell_type", values="expr")
    nc = ce[ce.atlas == "limb_cellxgene"].drop_duplicates("cell_type").set_index("cell_type")["n_cells"]
    ZL, ZC = specificity(L), specificity(np.log2(1 + Cc))
    pr = pd.DataFrame({"limb_z_" + p.replace(" ", "_").replace("/", "_"): ZL[p] for p in PANEL})
    pr["cao_z_skeletal_myocyte"] = ZC["Muscle-Skeletal muscle cells"].reindex(pr.index)
    pr["cao_z_tenocyte_fibroblast"] = ZC["Muscle-Stromal cells"].reindex(pr.index)
    pool = ["skeletal myocyte", "skeletal muscle myoblast [CL:0000515]", "myoblast [CL:0000056]"]
    L7 = L.drop(columns=pool).copy(); L7["myocyte+myoblast"] = (L[pool] * nc[pool].values).sum(1) / nc[pool].sum()
    Z7 = specificity(L7); pr["z7_myo"] = Z7["myocyte+myoblast"]; pr["z7_teno"] = Z7["tenocyte/fibroblast"]
    pr = pr.rename_axis("ensembl_gene_id").reset_index()

    pm = C.pubmed_counts(); pm["entrez_id"] = pm["entrez_id"].astype(str)
    g2 = C.gnomad_constraint_v2(); gx = C.gtex_expression()
    hg = pd.read_csv("m8c/data/raw/external/hgnc/hgnc_complete_set.txt", sep="\t", dtype=str, low_memory=False)
    hg = hg[hg.status == "Approved"][["hgnc_id", "symbol", "locus_group", "entrez_id", "ensembl_gene_id", "location"]]
    cov = (hg.merge(pm, on="entrez_id", how="left").merge(g2[["ensembl_gene_id", "cds_length", "LOEUF"]], on="ensembl_gene_id", how="left")
             .merge(gx[["ensembl_gene_id", "gtex_tau"]], on="ensembl_gene_id", how="left"))

    desc, alt = hpo()
    g2p = pd.read_csv(H + "genes_to_phenotype.txt", sep="\t", dtype=str); g2p["hpo_id"] = g2p.hpo_id.map(lambda x: alt.get(x, x))
    fq = g2p.frequency.fillna("-"); g2p = g2p[~(fq.str.match(r"^0/\d+$") | (fq == "HP:0040285"))]
    SCOL, PA = desc("HP:0002650"), desc("HP:0000118")
    CON = set().union(*[desc(r) for r in ["HP:0034392", "HP:0001371", "HP:0002803", "HP:0002804", "HP:0002828", "HP:0005684"]])
    sets = {"y_scol": SCOL, "y_contracture": CON, "y_myopathy": desc("HP:0003198"), "y_hearing": desc("HP:0000365"), "y_id": desc("HP:0001249")}
    gs = g2p.groupby("ncbi_gene_id").hpo_id.apply(set)
    lab = pd.DataFrame({"entrez_id": gs.index.astype(str), "depth": [len((s & PA) - SCOL) for s in gs]})
    for k, T in sets.items(): lab[k] = [int(bool(s & T)) for s in gs]

    harm = pd.read_parquet(f"{R}/data/processed/harmonized_gene_sets.parquet")[["hgnc_id", "in_A", "in_S"]].astype({"in_A": bool, "in_S": bool})
    U = cov[cov.locus_group == "protein-coding gene"].merge(lab, on="entrez_id").merge(harm, on="hgnc_id", how="left")
    U[["in_A", "in_S"]] = U[["in_A", "in_S"]].astype("boolean").fillna(False).astype(bool); U["latypova"] = U.in_A | U.in_S
    U = U.merge(pr, on="ensembl_gene_id", how="left")
    counts = {"genes in genes_to_phenotype": int(gs.shape[0]), "protein-coding HGNC match": len(U)}
    U = U[U.limb_z_skeletal_myocyte.notna()]; counts["in limb atlas"] = len(U)
    U = U.dropna(subset=["cds_length", "LOEUF", "pubmed_count", "gtex_tau"]); counts["complete covariates"] = len(U)
    U = U[U.depth > 0]; counts["depth > 0 (deviation: log of depth undefined at 0)"] = len(U)
    P = U[~U.latypova].copy(); counts["primary universe (Latypova excluded)"] = len(P); counts["primary y=1"] = int(P.y_scol.sum())

    def one(D, y, xcols, label, role, depth=True, extra=(), composite=True):
        d = M0.design(D)
        X = d[["const"] + COV].copy()
        if depth: X["z_log_depth"] = zs(np.log10(d.depth))
        for e in extra: X[e] = d[e].astype(float)
        if composite: X["K"] = zs(d[xcols].mean(axis=1)); test = ["K"]
        else:
            for c in xcols: X[c] = zs(d[c])
            test = list(xcols)
        yy = d[y].to_numpy(float); r = S.firth_logistic(X, yy, test=test).set_index("term"); rows = []
        for t in test:
            b, se, p2 = r.loc[t, "beta"], r.loc[t, "se"], r.loc[t, "p_plrt"]
            rows.append({"analysis": label, "role": role, "outcome": y, "predictor": t if not composite else "+".join(xcols),
                         "n": len(d), "n_y1": int(yy.sum()), "or_per_sd": np.exp(b), "ci_low": np.exp(b - 1.96 * se),
                         "ci_high": np.exp(b + 1.96 * se), "p_two_sided": p2, "p_one_sided_or_gt_1": p2 / 2 if b > 0 else 1 - p2 / 2,
                         "depth_covariate": depth})
        return rows

    res = []
    res += one(P, "y_scol", KC, "PRIMARY: Latypova genes excluded", "primary")
    res += one(P, "y_myopathy", ["limb_z_skeletal_myocyte"], "positive control: myopathy", "control")
    res += one(P, "y_hearing", KC, "negative control: hearing impairment", "control")
    res += one(P, "y_id", KC, "negative control: intellectual disability", "control")
    res += one(P, "y_scol", KC, "S1: both entries in one model", "secondary", composite=False)
    for c in KC: res += one(P, "y_scol", [c], f"S1: {c} alone", "secondary")
    d = M0.design(P); X = d[["const"] + COV].copy(); X["z_log_depth"] = zs(np.log10(d.depth))
    ent = [c for c in pr.columns if c.startswith("limb_z_")]
    for c in ent: X[c] = d[c].astype(float)
    yy = d.y_scol.to_numpy(float); beta, _, pll, _ = S._firth_fit(X.to_numpy(float), yy)
    _, _, pll0, _ = S._firth_fit(X.to_numpy(float), yy, fixed_zero=tuple(X.columns.get_loc(c) for c in ent))
    from scipy.stats import chi2
    lr = 2 * (pll - pll0)
    res.append({"analysis": "S2: M8 omnibus, 5 limb entries", "role": "secondary", "outcome": "y_scol", "predictor": "chi2 df 5; coefficients per z: " +
                "; ".join(f"{c}={beta[X.columns.get_loc(c)]:+.3f}" for c in ent), "n": len(d), "n_y1": int(yy.sum()),
                "or_per_sd": np.nan, "ci_low": np.nan, "ci_high": np.nan, "p_two_sided": chi2.sf(lr, 5), "p_one_sided_or_gt_1": np.nan, "depth_covariate": True, "chi2": lr})
    res += one(P[P.cao_z_skeletal_myocyte.notna()], "y_scol", ["cao_z_skeletal_myocyte", "cao_z_tenocyte_fibroblast"], "S3: Cao 2020 composite", "secondary")
    Ua = U.assign(ind_A=U.in_A.astype(float), ind_S=U.in_S.astype(float))
    res += one(Ua, "y_scol", KC, "S4: Latypova genes included, in_A and in_S as covariates", "secondary", extra=("ind_A", "ind_S"))
    res += one(P[P.y_contracture == 0], "y_scol", KC, "S5: genes without any contracture annotation", "secondary")
    res += one(P, "y_scol", KC, "S6: without depth covariate", "secondary", depth=False)
    res += one(P, "y_scol", ["z7_myo", "z7_teno"], "S7: myocytes pooled with myoblasts", "secondary")

    amc = cov.merge(harm, on="hgnc_id"); amc = amc[amc.in_A].merge(pr, on="ensembl_gene_id", how="left")
    amc = amc[amc.limb_z_skeletal_myocyte.notna()].assign(y_latypova_scol=lambda x: x.in_S.astype(int))
    res += one(amc, "y_latypova_scol", KC, "PH1: M8 genes, Latypova intersection label", "post hoc", depth=False)
    A_ = U[U.in_A]
    res += one(A_, "y_scol", KC, "PH2: M8 genes, HPO scoliosis label", "post hoc")
    res += one(A_, "y_scol", KC, "PH2b: M8 genes, HPO scoliosis label, no depth covariate", "post hoc", depth=False)
    d = M0.design(Ua); X = d[["const"] + COV].copy(); X["z_log_depth"] = zs(np.log10(d.depth)); X["K"] = zs(d[KC].mean(1))
    X["ind_A"] = d.in_A.astype(float); X["ind_S"] = d.in_S.astype(float); X["K_x_A"] = X.K * X.ind_A
    r = S.firth_logistic(X, d.y_scol.to_numpy(float), test=["K", "K_x_A"]).set_index("term")
    for t in ["K", "K_x_A"]:
        b, p2 = r.loc[t, "beta"], r.loc[t, "p_plrt"]
        res.append({"analysis": "PH4: all genes, HPO label, interaction with AMC membership", "role": "post hoc", "outcome": "y_scol", "predictor": t,
                    "n": len(d), "n_y1": int(d.y_scol.sum()), "or_per_sd": np.exp(b), "ci_low": np.exp(r.loc[t, "ci_low"]), "ci_high": np.exp(r.loc[t, "ci_high"]),
                    "p_two_sided": p2, "p_one_sided_or_gt_1": p2 / 2 if b > 0 else 1 - p2 / 2, "depth_covariate": True})
    PC = P[P.y_contracture == 1]
    res += one(PC, "y_scol", KC, "PH5: non-Latypova genes with an HPO contracture annotation", "post hoc")
    A6 = A_.assign(ind_myo=A_.y_myopathy.astype(float))
    res += one(A6, "y_scol", KC, "PH6: M8 genes, HPO scoliosis label, adjusted for HPO myopathy annotation", "post hoc", extra=("ind_myo",))
    d = M0.design(A6); X = d[["const"] + COV].copy(); X["z_log_depth"] = zs(np.log10(d.depth)); X["ind_myo"] = d.ind_myo; X["K"] = zs(d[KC].mean(1))
    r = S.firth_logistic(X, d.y_scol.to_numpy(float), test=["ind_myo"]).set_index("term")
    res.append({"analysis": "PH6: same model, coefficient of the myopathy indicator (odds ratio, not per SD)", "role": "post hoc", "outcome": "y_scol",
                "predictor": "ind_myo", "n": len(d), "n_y1": int(d.y_scol.sum()), "or_per_sd": np.exp(r.loc["ind_myo", "beta"]),
                "ci_low": np.exp(r.loc["ind_myo", "ci_low"]), "ci_high": np.exp(r.loc["ind_myo", "ci_high"]), "p_two_sided": r.loc["ind_myo", "p_plrt"],
                "p_one_sided_or_gt_1": np.nan, "depth_covariate": True})
    res += one(A6[A6.y_myopathy == 0], "y_scol", KC, "PH6b: M8 genes without an HPO myopathy annotation", "post hoc")
    out = pd.DataFrame(res); out.to_csv("m8c1_results.csv", index=False)
    pd.crosstab(A_.in_S.rename("in_Latypova_scoliosis_list"), A_.y_scol.rename("HPO_scoliosis_annotation")).to_csv("m8c1_label_agreement.csv")
    json.dump(counts, open("m8c1_universe_counts.json", "w"), indent=1)
    print(json.dumps(counts)); print(out[["analysis", "predictor", "n", "n_y1", "or_per_sd", "ci_low", "ci_high", "p_two_sided"]].to_string(index=False))


if __name__ == "__main__":
    main()
