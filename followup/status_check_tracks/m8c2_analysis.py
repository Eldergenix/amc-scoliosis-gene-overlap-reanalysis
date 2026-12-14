"""M8-C2: within-AMC confirmation of the M8 cell-type signal with a mouse spine-curvature label
(design: M8C2_preregistration.md). The intersection-vs-AMC-only contrast on the mouse label is deliberately NOT
computed here (reserved for roadmap step M17).

Inputs: as m8c1_analysis.py, plus m8c2/raw/{MGI_GenePheno.rpt, HMD_HumanPhenotype.rpt, mp.obo, impc_gp_ALL.csv.gz,
impc_procedureCompleteness.csv.gz}. Outputs: m8c2_results.csv, m8c2_counts.json, m8c2_mouse_labels_amc.csv
"""
import collections, json, os, re, sys
import numpy as np, pandas as pd
from scipy.stats import chi2

R = "m8c/amc-sc-mechanogenomics"
os.makedirs(f"{R}/data/raw", exist_ok=True)
if not os.path.exists(f"{R}/data/raw/external"):
    os.symlink(os.path.abspath("m8c/data/raw/external"), f"{R}/data/raw/external")
sys.path.insert(0, f"{R}/src")
import amc_sc.covariates as C, amc_sc.stats as S, amc_sc.m0 as M0  # noqa: E402

RAW = "m8c2/raw/"; H = "m8c/data/raw/external/hpo/"
COV = ["z_log_cds", "z_log_pubmed", "z_tau", "z_loeuf"]
KC = ["limb_z_skeletal_myocyte", "limb_z_tenocyte_fibroblast"]
ENT = KC + ["limb_z_chondrocyte", "limb_z_osteoblast", "limb_z_Schwann_cell"]


def zs(v):
    v = v.astype(float); return (v - v.mean()) / v.std(ddof=0)


def obo_desc(path, prefix):
    txt = open(path).read(); ch = collections.defaultdict(set); alt = {}
    for blk in txt.split("\n[Term]\n")[1:]:
        blk = blk.split("\n[Typedef]")[0]; m = re.search(rf"^id: ({prefix}:\d+)", blk, re.M)
        if not m: continue
        tid = m.group(1)
        for a in re.findall(rf"^alt_id: ({prefix}:\d+)", blk, re.M): alt[a] = tid
        for p in re.findall(rf"^is_a: ({prefix}:\d+)", blk, re.M): ch[p].add(tid)
    def desc(*roots):
        out, st = set(roots), list(roots)
        while st:
            for c in ch[st.pop()]:
                if c not in out: out.add(c); st.append(c)
        return out
    return desc, alt


def main():
    counts = {}
    # ---------------- predictor and covariates (as M8-C1)
    pr = pd.read_parquet("m8c/genomewide_specificity.parquet")
    pm = C.pubmed_counts(); pm["entrez_id"] = pm["entrez_id"].astype(str)
    g2 = C.gnomad_constraint_v2(); gx = C.gtex_expression()
    hg = pd.read_csv("m8c/data/raw/external/hgnc/hgnc_complete_set.txt", sep="\t", dtype=str, low_memory=False)
    hg = hg[hg.status == "Approved"][["hgnc_id", "symbol", "locus_group", "entrez_id", "ensembl_gene_id"]]
    cov = (hg.merge(pm, on="entrez_id", how="left").merge(g2[["ensembl_gene_id", "cds_length", "LOEUF"]], on="ensembl_gene_id", how="left")
             .merge(gx[["ensembl_gene_id", "gtex_tau"]], on="ensembl_gene_id", how="left").merge(pr, on="ensembl_gene_id", how="left"))
    harm = pd.read_parquet(f"{R}/data/processed/harmonized_gene_sets.parquet")[["hgnc_id", "in_A", "in_S"]].astype({"in_A": bool, "in_S": bool})
    cov = cov.merge(harm, on="hgnc_id", how="left")
    cov[["in_A", "in_S"]] = cov[["in_A", "in_S"]].astype("boolean").fillna(False).astype(bool)

    # ---------------- mouse labels
    mp, mp_alt = obo_desc(RAW + "mp.obo", "MP")
    SPINE, LATERAL = mp("MP:0004174"), mp("MP:0000161", "MP:0000069")
    MUSC_MORPH, MUSC_ANY = mp("MP:0000759"), mp("MP:0000759", "MP:0002106")
    HEAR, EYE = mp("MP:0001963"), mp("MP:0002092")
    counts["MP terms in spine-curvature branch"] = len(SPINE)
    gp = pd.read_csv(RAW + "MGI_GenePheno.rpt", sep="\t", header=None, dtype=str,
                     names=["allelic", "allele", "allele_id", "background", "mp", "pmid", "marker", "genotype"])
    counts["MGI_GenePheno rows"] = len(gp)
    gp = gp[~gp.marker.str.contains(r"[|,]", na=True)]; counts["rows after dropping multi-marker rows"] = len(gp)
    gp["mp"] = gp.mp.map(lambda x: mp_alt.get(x, x))
    ms = gp.groupby("marker").mp.apply(set); counts["mouse genes with a characterised single-gene mutant"] = len(ms)
    mouse = pd.DataFrame({"mgi_id": ms.index})
    for k, T in {"m_spine": SPINE, "m_lateral": LATERAL, "m_musc_morph": MUSC_MORPH, "m_musc_any": MUSC_ANY, "m_hear": HEAR, "m_eye": EYE}.items():
        mouse[k] = [int(bool(s & T)) for s in ms]
        mouse["depth_ex_" + k] = [len(s - T - {"MP:0002169"}) for s in ms]
    # IMPC
    comp = pd.read_csv(RAW + "impc_procedureCompleteness.csv.gz", dtype=str, usecols=["Gene Accession Id", "Procedure Name: Successful"])
    xr = set(comp[comp["Procedure Name: Successful"].fillna("").str.split("|").map(lambda L: "X-ray" in L)]["Gene Accession Id"])
    ia = pd.read_csv(RAW + "impc_gp_ALL.csv.gz", dtype=str, usecols=["marker_accession_id", "mp_term_id"])
    ia["mp_term_id"] = ia.mp_term_id.map(lambda x: mp_alt.get(x, x))
    ihit = set(ia[ia.mp_term_id.isin(SPINE)].marker_accession_id)
    counts["IMPC genes with X-ray successful"] = len(xr); counts["IMPC genes with a significant spine-curvature call"] = len(ihit)
    counts["IMPC spine-curvature genes among X-ray genes"] = len(ihit & xr)

    # ---------------- orthology
    hmd = pd.read_csv(RAW + "HMD_HumanPhenotype.rpt", sep="\t", header=None, dtype=str, usecols=[0, 1, 2, 3], names=["hsym", "entrez_id", "msym", "mgi_id"])
    hmd = hmd.apply(lambda s: s.str.strip()).dropna(subset=["entrez_id", "mgi_id"]).drop_duplicates(["entrez_id", "mgi_id"])
    counts["orthology pairs"] = len(hmd)
    n_h, n_m = hmd.groupby("entrez_id").mgi_id.transform("nunique"), hmd.groupby("mgi_id").entrez_id.transform("nunique")
    o2o = hmd[(n_h == 1) & (n_m == 1)]; counts["one-to-one pairs"] = len(o2o)

    def attach(D, pairs, any_orth=False):
        d = D.merge(pairs[["entrez_id", "mgi_id", "msym"]], on="entrez_id", how="inner").merge(mouse, on="mgi_id", how="inner")
        d["impc_xray"] = d.mgi_id.isin(xr).astype(int); d["impc_spine"] = d.mgi_id.isin(ihit).astype(int)
        if any_orth:
            agg = {c: "max" for c in d.columns if c.startswith("m_") or c.startswith("impc_")}
            agg.update({c: "sum" for c in d.columns if c.startswith("depth_ex_")})
            keep = [c for c in D.columns]
            d = d.groupby("hgnc_id", as_index=False).agg({**{c: "first" for c in keep if c != "hgnc_id"}, **agg, "mgi_id": lambda x: "|".join(sorted(set(x))), "msym": lambda x: "|".join(sorted(set(x)))})
        return d

    def one(D, y, xcols, label, role, depth="depth_ex_m_spine", extra=(), composite=True, min_n=0, min_y=0):
        d = M0.design(D)
        yy = d[y].to_numpy(float)
        base = {"analysis": label, "role": role, "outcome": y, "n": len(d), "n_y1": int(yy.sum())}
        if len(d) < min_n or yy.sum() < min_y or yy.sum() < 3 or (len(d) - yy.sum()) < 3:
            return [{**base, "predictor": "+".join(xcols), "status": "not assessable"}]
        X = d[["const"] + COV].copy()
        if depth: X["z_log_depth"] = zs(np.log10(1 + d[depth].astype(float)))
        for e in extra: X[e] = d[e].astype(float)
        if composite: X["K"] = zs(d[xcols].mean(axis=1)); test = ["K"]
        else:
            for c in xcols: X[c] = zs(d[c])
            test = list(xcols)
        r = S.firth_logistic(X, yy, test=test).set_index("term"); rows = []
        for t in test:
            b, se, p2 = r.loc[t, "beta"], r.loc[t, "se"], r.loc[t, "p_plrt"]
            rows.append({**base, "predictor": t if not composite else "+".join(xcols), "status": "assessed", "or_per_sd": np.exp(b),
                         "ci_low": np.exp(b - 1.96 * se), "ci_high": np.exp(b + 1.96 * se), "p_two_sided": p2,
                         "p_one_sided_or_gt_1": p2 / 2 if b > 0 else 1 - p2 / 2})
        return rows

    # ---------------- universes
    pc = cov[cov.limb_z_skeletal_myocyte.notna()]
    A0 = pc[pc.in_A]; counts["AMC genes in limb atlas"] = len(A0)
    A1 = M0.design(A0); counts["AMC genes with complete covariates"] = len(A1)
    A1 = A0[A0.hgnc_id.isin(A1.hgnc_id)]
    counts["... with a one-to-one mouse orthologue"] = int(A1.entrez_id.isin(o2o.entrez_id).sum())
    A = attach(A1, o2o); counts["PRIMARY universe: ... with a characterised mouse mutant"] = len(A)
    counts["primary y=1 (mouse spine curvature)"] = int(A.m_spine.sum())
    counts["AMC genes not assessed (no one-to-one orthologue or no characterised mutant)"] = len(A1) - len(A)

    res = []
    res += one(A, "m_spine", KC, "PRIMARY: AMC genes, mouse spine curvature (MGI)", "primary", min_n=100, min_y=20)
    res += one(A, "m_musc_morph", ["limb_z_skeletal_myocyte"], "positive control: mouse abnormal skeletal muscle morphology", "control", depth="depth_ex_m_musc_morph")
    res += one(A, "m_hear", KC, "negative control: mouse abnormal hearing physiology", "control", depth="depth_ex_m_hear")
    res += one(A, "m_eye", KC, "negative control: mouse abnormal eye morphology", "control", depth="depth_ex_m_eye")
    for c in KC: res += one(A, "m_spine", [c], f"S1: {c} alone", "secondary")
    res += one(A, "m_spine", KC, "S2: adjusted for any mouse muscle phenotype", "secondary", extra=("m_musc_any",))
    res += one(A, "m_lateral", KC, "S3: lateral curvature only (scoliosis, kyphoscoliosis)", "secondary")
    AI = A[A.impc_xray == 1]; counts["S4: AMC genes with IMPC X-ray"] = len(AI); counts["S4: of these, IMPC spine-curvature call"] = int(AI.impc_spine.sum())
    res += one(AI, "impc_spine", KC, "S4: IMPC-only label (systematic screen)", "secondary", depth=None, min_n=50, min_y=10)
    A5 = attach(A1, hmd, any_orth=True); counts["S5: AMC genes, any-orthologue mapping"] = len(A5)
    res += one(A5, "m_spine", KC, "S5: any-orthologue mapping", "secondary")
    d = M0.design(A); X = d[["const"] + COV].copy(); X["z_log_depth"] = zs(np.log10(1 + d.depth_ex_m_spine.astype(float)))
    for c in ENT: X[c] = d[c].astype(float)
    yy = d.m_spine.to_numpy(float); beta, _, pll, _ = S._firth_fit(X.to_numpy(float), yy)
    _, _, pll0, _ = S._firth_fit(X.to_numpy(float), yy, fixed_zero=tuple(X.columns.get_loc(c) for c in ENT)); lr = 2 * (pll - pll0)
    res.append({"analysis": "S6: M8 omnibus, 5 limb entries (df 5)", "role": "secondary", "outcome": "m_spine", "n": len(d), "n_y1": int(yy.sum()), "status": "assessed",
                "predictor": "; ".join(f"{c}={beta[X.columns.get_loc(c)]:+.3f}" for c in ENT), "chi2": lr, "p_two_sided": chi2.sf(lr, 5)})
    # S7: M8-C1 primary universe (HPO disease genes outside both Latypova lists)
    g2p = pd.read_csv(H + "genes_to_phenotype.txt", sep="\t", dtype=str, usecols=["ncbi_gene_id"])
    hpo_genes = set(g2p.ncbi_gene_id.astype(str))
    W = pc[(pc.locus_group == "protein-coding gene") & pc.entrez_id.isin(hpo_genes) & ~pc.in_A & ~pc.in_S]
    W = attach(W, o2o); counts["S7: non-Latypova HPO disease genes with a characterised mouse mutant"] = len(W)
    res += one(W, "m_spine", KC, "S7: HPO disease genes outside both Latypova lists", "secondary")
    res += one(A, "m_spine", KC, "S8: without mouse-depth covariate", "secondary", depth=None)

    # ---------------- post hoc (defined after the primary result; exploratory). AMC membership vs other disease genes.
    # Not the M17 contrast: intersection vs AMC-only is not computed.
    D = pc[(pc.locus_group == "protein-coding gene") & (pc.entrez_id.isin(hpo_genes) | pc.in_A)]
    D = attach(D, o2o).assign(ind_A=lambda x: x.in_A.astype(float))
    counts["PH1: disease genes with a characterised mouse mutant"] = len(D)
    counts["PH1: mouse spine curvature, AMC genes"] = f"{int(D[D.in_A].m_spine.sum())} of {int(D.in_A.sum())}"
    counts["PH1: mouse spine curvature, other disease genes"] = f"{int(D[~D.in_A].m_spine.sum())} of {int((~D.in_A).sum())}"
    d = M0.design(D); X = d[["const"] + COV].copy(); X["z_log_depth"] = zs(np.log10(1 + d.depth_ex_m_spine.astype(float))); X["ind_A"] = d.ind_A
    r = S.firth_logistic(X, d.m_spine.to_numpy(float), test=["ind_A"]).set_index("term").loc["ind_A"]
    res.append({"analysis": "PH1: AMC membership -> mouse spine curvature, all disease genes (odds ratio for membership, not per SD)", "role": "post hoc",
                "outcome": "m_spine", "predictor": "in_A", "n": len(d), "n_y1": int(d.m_spine.sum()), "status": "assessed", "or_per_sd": np.exp(r.beta),
                "ci_low": np.exp(r.ci_low), "ci_high": np.exp(r.ci_high), "p_two_sided": r.p_plrt})
    X0 = d[["const"]].copy(); X0["ind_A"] = d.ind_A
    r0 = S.firth_logistic(X0, d.m_spine.to_numpy(float), test=["ind_A"]).set_index("term").loc["ind_A"]
    res.append({"analysis": "PH1b: same, unadjusted", "role": "post hoc", "outcome": "m_spine", "predictor": "in_A", "n": len(d), "n_y1": int(d.m_spine.sum()),
                "status": "assessed", "or_per_sd": np.exp(r0.beta), "ci_low": np.exp(r0.ci_low), "ci_high": np.exp(r0.ci_high), "p_two_sided": r0.p_plrt})
    # PH2: IMPC systematic screen, all one-to-one orthologues of protein-coding genes with X-ray
    G = pc[pc.locus_group == "protein-coding gene"].merge(o2o[["entrez_id", "mgi_id"]], on="entrez_id")
    G = G[G.mgi_id.isin(xr)].assign(impc_spine=lambda x: x.mgi_id.isin(ihit).astype(int))
    a, b = int(G[G.in_A].impc_spine.sum()), int(G.in_A.sum()); c, e = int(G[~G.in_A].impc_spine.sum()), int((~G.in_A).sum())
    from scipy.stats import fisher_exact
    orr, pf = fisher_exact([[a, b - a], [c, e - c]])
    counts["PH2: IMPC X-ray genes (human one-to-one orthologues)"] = len(G)
    counts["PH2: IMPC spine-curvature call, AMC genes"] = f"{a} of {b}"; counts["PH2: IMPC spine-curvature call, all other genes"] = f"{c} of {e}"
    res.append({"analysis": "PH2: AMC membership -> IMPC spine-curvature call (systematic screen; Fisher exact, sample odds ratio)", "role": "post hoc",
                "outcome": "impc_spine", "predictor": "in_A", "n": len(G), "n_y1": a + c, "status": "assessed", "or_per_sd": orr, "p_two_sided": pf})
    G[G.in_A & (G.impc_spine == 1)][["symbol", "mgi_id"]].to_csv("m8c2_impc_spine_amc_genes.csv", index=False)
    out = pd.DataFrame(res); out.to_csv("m8c2_results.csv", index=False)
    json.dump(counts, open("m8c2_counts.json", "w"), indent=1)
    A.assign(K=zs(A[KC].mean(axis=1)))[["hgnc_id", "symbol", "mgi_id", "msym", "m_spine", "m_lateral", "m_musc_any", "impc_xray", "impc_spine",
                                          "depth_ex_m_spine", "K"] + KC].sort_values("symbol").to_csv("m8c2_mouse_labels_amc.csv", index=False)
    print(json.dumps(counts, indent=0))
    pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 60)
    print(out[["analysis", "predictor", "n", "n_y1", "status", "or_per_sd", "ci_low", "ci_high", "p_two_sided", "p_one_sided_or_gt_1"]].to_string(index=False))


if __name__ == "__main__":
    main()
