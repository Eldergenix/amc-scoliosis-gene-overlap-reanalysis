"""Independent recomputation of the two supported Tier 3 estimates by the lead (M28). Writes results/m28/lead_audit.json.

M17: the mouse spine-curvature label is rebuilt from the raw MGI files (MGI_GenePheno.rpt, the Mammalian Phenotype
ontology closure of MP:0004174, HGNC_AllianceHomology.rpt) without the step's modules, and the Firth model is refitted
with a penalized likelihood written here (profile penalized likelihood-ratio test).
M21: the stratified within-protein difference and its permutation p-value are recomputed from the per-variant table.
Needs data/raw/external/mgi (raw cache). Seed 12345 for the permutation (independent of the step's seed).
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize, stats

ROOT = Path(__file__).resolve().parents[1]
MGI = ROOT / "data/raw/external/mgi"


def mp_closure(root="MP:0004174"):
    kids, cur = {}, None
    for line in open(MGI / "MPheno_OBO.ontology", encoding="utf-8", errors="replace"):
        line = line.strip()
        if line == "[Term]":
            cur = None
        elif line.startswith("id: "):
            cur = line[4:]
        elif cur and line.startswith("is_a: "):
            kids.setdefault(line[6:].split(" ! ")[0].strip(), set()).add(cur)
    out, stack = {root}, [root]
    while stack:
        for k in kids.get(stack.pop(), ()):
            if k not in out:
                out.add(k)
                stack.append(k)
    return out


def m17():
    terms = mp_closure()
    gp = pd.read_csv(MGI / "MGI_GenePheno.rpt", sep="\t", header=None, dtype=str)
    gp = gp.assign(marker=gp[6].str.split(r"[|,]")).explode("marker")
    gp["marker"] = gp.marker.str.strip()
    characterised, spine = set(gp.marker), set(gp[gp[4].isin(terms)].marker)
    hh = pd.read_csv(MGI / "HGNC_AllianceHomology.rpt", sep="\t", dtype=str, index_col=False)[["MGI Accession ID", "HGNC ID"]].dropna()
    hh = hh.assign(h=hh["HGNC ID"].str.split("|")).explode("h")
    h2m = hh.groupby("h")["MGI Accession ID"].agg(set)
    cov = pd.read_parquet(ROOT / "data/processed/gene_covariates.parquet")
    a = cov[cov.in_A].copy()
    a["m_char"] = a.hgnc_id.map(lambda h: bool(h2m.get(h, set()) & characterised))
    a["m_spine"] = a.hgnc_id.map(lambda h: bool(h2m.get(h, set()) & spine))
    lab = pd.read_csv(ROOT / "results/m17/amc_gene_labels.csv")
    x = a.merge(lab[["hgnc_id", "mouse_characterised", "mouse_spine", "any_characterised", "any_spine"]], on="hgnc_id")
    same = bool((x.m_char == x.mouse_characterised).all() and (x.m_spine == x.mouse_spine).all())
    d = x[x.any_characterised].dropna(subset=["cds_length", "LOEUF", "pubmed_count", "gtex_tau"])
    Z = np.column_stack([np.ones(len(d)), d.any_spine.astype(float), np.log10(d.cds_length.astype(float)), np.log10(1 + d.pubmed_count.astype(float)),
                         d.gtex_tau.astype(float), d.LOEUF.astype(float)])
    Z[:, 2:] = (Z[:, 2:] - Z[:, 2:].mean(0)) / Z[:, 2:].std(0)
    y = d.in_S.astype(float).values

    def pll(b):
        eta = Z @ b
        p = 1 / (1 + np.exp(-eta))
        return (y * eta - np.logaddexp(0, eta)).sum() + 0.5 * np.linalg.slogdet(Z.T @ (Z * (p * (1 - p))[:, None]))[1]

    def maximise(free):
        def f(bf):
            b = np.zeros(Z.shape[1])
            b[free] = bf
            return -pll(b)
        r = optimize.minimize(f, np.zeros(len(free)), method="Nelder-Mead", options=dict(xatol=1e-9, fatol=1e-12, maxiter=40000, maxfev=40000))
        r = optimize.minimize(f, r.x, method="BFGS", options=dict(gtol=1e-9))
        b = np.zeros(Z.shape[1])
        b[free] = r.x
        return b, -r.fun
    bf, lf = maximise(list(range(Z.shape[1])))
    _, l0 = maximise([i for i in range(Z.shape[1]) if i != 1])
    lr = 2 * (lf - l0)
    p2 = float(stats.chi2.sf(lr, 1))
    return {"n": int(len(d)), "n_mouse_characterised": int(x.m_char.sum()), "n_mouse_spine": int(x.m_spine.sum()), "mouse_label_identical_to_step_table": same,
            "label_by_group": {("intersection" if k else "amc_only"): [int(v.any_spine.sum()), int(len(v))] for k, v in d.groupby("in_S")},
            "odds_ratio": float(np.exp(bf[1])), "penalized_lr": float(lr), "p_two_sided": p2, "p_one_sided": p2 / 2}


def m21(n_perm=200000, seed=12345):
    v = pd.read_parquet(ROOT / "data/processed/m21_variant_stability.parquet")
    u = v[v.unit_mechanism_label.isin(["loss_type", "gain_or_dn"]) & (v.plddt >= 70) & v.ddg_thermompnn.notna()]
    u = u.groupby(["gene", "unit_id"], as_index=False).agg(ddg=("ddg_thermompnn", "first"), lab=("unit_mechanism_label", "first"))
    u = u[u.gene.isin([g for g, d in u.groupby("gene") if d.lab.nunique() == 2])]
    y, L = u.ddg.values, (u.lab == "loss_type").astype(float).values
    groups = [np.where(u.gene.values == g)[0] for g in sorted(u.gene.unique())]

    def beta(Lv):
        num = den = 0.0
        for idx in groups:
            lc = Lv[idx] - Lv[idx].mean()
            num += (lc * (y[idx] - y[idx].mean())).sum()
            den += (lc * lc).sum()
        return num / den
    b = beta(L)
    rng = np.random.default_rng(seed)
    ge, Lp = 0, L.copy()
    for _ in range(n_perm):
        for idx in groups:
            Lp[idx] = rng.permutation(L[idx])
        ge += beta(Lp) >= b - 1e-12
    return {"n": int(len(u)), "by_protein_loss_gain": {g: [int(((u.gene == g) & (u.lab == "loss_type")).sum()), int(((u.gene == g) & (u.lab == "gain_or_dn")).sum())] for g in sorted(u.gene.unique())},
            "beta": float(b), "p_permutation_one_sided": float((ge + 1) / (n_perm + 1)), "n_permutations": n_perm, "seed": seed}


if __name__ == "__main__":
    out = {"what": "independent recomputation by the lead; not part of any step's code path", "m17": m17(), "m21": m21()}
    p = ROOT / "results/m28/lead_audit.json"
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(out, indent=1))
    print(json.dumps(out)[:900])
