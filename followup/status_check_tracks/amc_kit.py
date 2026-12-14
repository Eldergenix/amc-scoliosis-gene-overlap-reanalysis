"""Shared helpers for the AMC-SC follow-up tracks. Everything reads from this kit directory.

load_genes()        one row per HGNC-approved gene: IDs, M0 covariates, limb/Cao specificity z-scores, Latypova flags
design(df)          M0 complete-case design: z_log_cds, z_log_pubmed, z_tau, z_loeuf (z-scored within df), const
firth_logistic      Firth-penalized logistic regression with penalized-likelihood-ratio tests (pipeline's amc_sc.stats)
obo(path, prefix)   -> (descendants(*roots) -> set, alt_id map, names dict)
hpo_gene_sets()     -> Series: Entrez ID -> set of retained HPO terms (v2026-09-01; absent-frequency rows dropped)
mouse_gene_sets()   -> Series: MGI ID -> set of MP terms (MGI_GenePheno, single-marker rows)
one_to_one()        -> DataFrame of one-to-one human Entrez / mouse MGI pairs (HMD report)
selftest()          reproduces the M8-C1 and M8-C2 primary estimates from the kit alone
"""
import collections, importlib.util, os, re
import numpy as np, pandas as pd

KIT = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location("amc_stats", os.path.join(KIT, "stats.py"))
S = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(S)
firth_logistic, _firth_fit, bh_fdr = S.firth_logistic, S._firth_fit, S.bh_fdr

COV = ["z_log_cds", "z_log_pubmed", "z_tau", "z_loeuf"]
KC = ["limb_z_skeletal_myocyte", "limb_z_tenocyte_fibroblast"]          # the M8 composite K = mean of these two, then z-scored
PANEL = KC + ["limb_z_chondrocyte", "limb_z_osteoblast", "limb_z_Schwann_cell"]
SCOLIOSIS_ROOT = "HP:0002650"
CONTRACTURE_ROOTS = ["HP:0034392", "HP:0001371", "HP:0002803", "HP:0002804", "HP:0002828", "HP:0005684"]
MOUSE_SPINE_ROOT = "MP:0004174"                                           # abnormal spine curvature


def zs(v):
    v = pd.Series(v).astype(float); return (v - v.mean()) / v.std(ddof=0)


def load_genes():
    cov = pd.read_parquet(os.path.join(KIT, "tables/genomewide_covariates.parquet"))
    pr = pd.read_parquet(os.path.join(KIT, "tables/genomewide_specificity.parquet"))
    harm = pd.read_parquet(os.path.join(KIT, "tables/harmonized_gene_sets.parquet"))[["hgnc_id", "in_A", "in_S"]].astype({"in_A": bool, "in_S": bool})
    g = cov.merge(pr, on="ensembl_gene_id", how="left").merge(harm, on="hgnc_id", how="left")
    g[["in_A", "in_S"]] = g[["in_A", "in_S"]].astype("boolean").fillna(False).astype(bool)
    return g


def design(df, cds="cds_length", loeuf="LOEUF", pubmed="pubmed_count"):
    """Identical to the pipeline's amc_sc.m0.design."""
    d = df.dropna(subset=[cds, loeuf, pubmed, "gtex_tau"]).copy()
    raw = {"z_log_cds": np.log10(d[cds].astype(float)), "z_log_pubmed": np.log10(1 + d[pubmed].astype(float)),
           "z_tau": d["gtex_tau"].astype(float), "z_loeuf": d[loeuf].astype(float)}
    for k, v in raw.items():
        d[k] = (v - v.mean()) / v.std(ddof=0)
    d["const"] = 1.0
    return d


def obo(path, prefix):
    txt = open(path).read(); ch = collections.defaultdict(set); alt, names = {}, {}
    for blk in txt.split("\n[Term]\n")[1:]:
        blk = blk.split("\n[Typedef]")[0]; m = re.search(rf"^id: ({prefix}:\d+)", blk, re.M)
        if not m: continue
        tid = m.group(1); names[tid] = re.search(r"^name: (.*)$", blk, re.M).group(1)
        for a in re.findall(rf"^alt_id: ({prefix}:\d+)", blk, re.M): alt[a] = tid
        for p in re.findall(rf"^is_a: ({prefix}:\d+)", blk, re.M): ch[p].add(tid)
    def descendants(*roots):
        out, st = set(roots), list(roots)
        while st:
            for c in ch[st.pop()]:
                if c not in out: out.add(c); st.append(c)
        return out
    return descendants, alt, names


def hpo_gene_sets():
    _, alt, _ = obo(os.path.join(KIT, "hpo/hp.obo"), "HP")
    g = pd.read_csv(os.path.join(KIT, "hpo/genes_to_phenotype.txt"), sep="\t", dtype=str)
    g["hpo_id"] = g.hpo_id.map(lambda x: alt.get(x, x)); fq = g.frequency.fillna("-")
    g = g[~(fq.str.match(r"^0/\d+$") | (fq == "HP:0040285"))]
    return g.groupby("ncbi_gene_id").hpo_id.apply(set)


def mouse_gene_sets():
    _, alt, _ = obo(os.path.join(KIT, "mouse/mp.obo"), "MP")
    gp = pd.read_csv(os.path.join(KIT, "mouse/MGI_GenePheno.rpt"), sep="\t", header=None, dtype=str,
                     names=["allelic", "allele", "allele_id", "background", "mp", "pmid", "marker", "genotype"])
    gp = gp[~gp.marker.str.contains(r"[|,]", na=True)]; gp["mp"] = gp.mp.map(lambda x: alt.get(x, x))
    return gp.groupby("marker").mp.apply(set)


def one_to_one():
    h = pd.read_csv(os.path.join(KIT, "mouse/HMD_HumanPhenotype.rpt"), sep="\t", header=None, dtype=str, usecols=[0, 1, 2, 3],
                    names=["hsym", "entrez_id", "msym", "mgi_id"]).apply(lambda s: s.str.strip())
    h = h.dropna(subset=["entrez_id", "mgi_id"]).drop_duplicates(["entrez_id", "mgi_id"])
    return h[(h.groupby("entrez_id").mgi_id.transform("nunique") == 1) & (h.groupby("mgi_id").entrez_id.transform("nunique") == 1)]


def _fit(D, y, depth):
    d = design(D); X = d[["const"] + COV].copy(); X["z_log_depth"] = zs(depth(d)).to_numpy(); X["K"] = zs(d[KC].mean(axis=1)).to_numpy()
    r = firth_logistic(X, d[y].to_numpy(float), test=["K"]).set_index("term").loc["K"]
    return len(d), int(d[y].sum()), float(np.exp(r.beta)), float(r.p_plrt)


def selftest():
    g = load_genes(); g = g[g.limb_z_skeletal_myocyte.notna()]
    hp_desc, _, _ = obo(os.path.join(KIT, "hpo/hp.obo"), "HP"); hs = hpo_gene_sets()
    SC, PA = hp_desc(SCOLIOSIS_ROOT), hp_desc("HP:0000118")
    lab = pd.DataFrame({"entrez_id": hs.index.astype(str), "y": [int(bool(s & SC)) for s in hs], "depth": [len((s & PA) - SC) for s in hs]})
    U = g[g.locus_group == "protein-coding gene"].merge(lab, on="entrez_id"); U = U[(U.depth > 0) & ~U.in_A & ~U.in_S]
    r1 = _fit(U, "y", lambda d: np.log10(d.depth))
    mp_desc, _, _ = obo(os.path.join(KIT, "mouse/mp.obo"), "MP"); ms = mouse_gene_sets(); SP = mp_desc(MOUSE_SPINE_ROOT)
    m = pd.DataFrame({"mgi_id": ms.index, "y": [int(bool(s & SP)) for s in ms], "depth": [len(s - SP - {"MP:0002169"}) for s in ms]})
    A = g[g.in_A].merge(one_to_one()[["entrez_id", "mgi_id"]], on="entrez_id").merge(m, on="mgi_id")
    r2 = _fit(A, "y", lambda d: np.log10(1 + d.depth))
    print("M8-C1 primary (expect n=4039, events=316, OR=0.9369, p=0.3887):", r1)
    print("M8-C2 primary (expect n=411, events=66, OR=1.3008, p=0.0801):", r2)
    assert r1[:2] == (4039, 316) and abs(r1[2] - 0.9369) < 1e-3 and r2[:2] == (411, 66) and abs(r2[2] - 1.3008) < 1e-3
    return r1, r2


if __name__ == "__main__":
    selftest(); print("kit self-test passed")
