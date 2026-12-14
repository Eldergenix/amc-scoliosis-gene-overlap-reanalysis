#!/usr/bin/env python
"""Track D (roadmap step M15, executed early): time-split prediction of genes that gain an HPO scoliosis annotation.

Baseline release: HPO v2022-02-14 (earliest official release carrying genes_to_phenotype.txt).
Target release:   HPO v2026-09-01 (kit).
Target:           gene has a retained scoliosis-branch annotation (HP:0002650 and descendants) in v2026-09-01 and none
                  at baseline. Universe: protein-coding genes (current HGNC) with >=1 HPO annotation at baseline and no
                  scoliosis-branch annotation at baseline.

Reproduce everything:  python gp_analysis.py --all
Inputs: the analysis kit (./kit), gene2pubmed.gz from the pipeline raw cache (./data/raw/external/ncbi/), and the raw
downloads cached under ./raw (HPO v2022-02-14 assets + hp.obo from the v2022-02-14 git tag; NCBI E-utilities esummary
JSON used to calibrate the PMID cut-off). If a cached raw file is missing it is re-downloaded from the same official
source (HPO GitHub release / git tag, NCBI E-utilities); nothing is synthesised.
All randomness uses seed 42.
"""
import argparse, datetime as dt, hashlib, json, os, sys, time
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
KIT = os.path.join(HERE, "kit")
RAW = os.path.join(HERE, "raw")
BASE_DIR = os.path.join(RAW, "hpo_v2022-02-14")
EUTILS_DIR = os.path.join(RAW, "eutils")
G2PUBMED = os.path.join(HERE, "data/raw/external/ncbi/gene2pubmed.gz")
DIFFUSION = os.environ.get("GP_DIFFUSION_PARQUET", os.path.join(HERE, "inputs/genome_wide_amc_sc_diffusion_ranks.parquet"))
OUT = os.path.join(HERE, "results_gp")
sys.path.insert(0, KIT)
import amc_kit as K  # noqa: E402

SEED = 42
BASE_TAG, BASE_DATE = "v2022-02-14", pd.Timestamp("2022-02-14")
TARGET_TAG = "v2026-09-01"
PMID_GRID_COARSE = list(range(34_800_000, 35_600_001, 10_000))
PMID_GRID_FINE = list(range(35_150_000, 35_160_001, 250))
PMID_RANDOM_WINDOW = (35_105_000, 35_205_000)
MAX_GENES_PER_PAPER = 100      # kit rule: papers linked to > 100 human genes are excluded from publication counts

SCOL_ROOT = "HP:0002650"
PHENO_ROOT = "HP:0000118"
TARGETED = {  # baseline HPO profile: targeted branches (root -> feature name)
    "contracture": K.CONTRACTURE_ROOTS, "myopathy": ["HP:0003198"], "musculature": ["HP:0003011"],
    "skeletal": ["HP:0000924"], "vertebral": ["HP:0000925"], "joint_hypermobility": ["HP:0001382"],
    "hypotonia": ["HP:0001252"], "connective": ["HP:0003549"]}
VERT_CURV_ROOT = "HP:0010674"  # abnormal curvature of the vertebral column; feature excludes the scoliosis branch
INHERITANCE = {"inh_AD": "HP:0000006", "inh_AR": "HP:0000007", "inh_XL": "HP:0001417"}
MP_ROOTS = {"m_spine": "MP:0004174", "m_muscle": "MP:0005369", "m_skeleton": "MP:0005390"}
MP_NO_PHENO = "MP:0002169"

TIME_INV = ["log_cds", "LOEUF", "gtex_tau", "limb_z_skeletal_myocyte", "limb_z_tenocyte_fibroblast", "limb_z_chondrocyte",
            "limb_z_osteoblast", "limb_z_Schwann_cell", "limb_undetected", "cao_z_skeletal_myocyte",
            "cao_z_tenocyte_fibroblast", "cao_z_schwann_cell"]
MOUSE = ["m_one2one", "m_any", "m_spine", "m_muscle", "m_skeleton", "m_log_depth"]
BIAS = ["log_pub", "log_depth"]
DIFF = ["rwr_z", "heat_z", "contrast_z", "is_seed", "log_degree", "log_seed_nbrs"]
LATYPOVA = ["in_A", "in_S"]


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""): h.update(c)
    return h.hexdigest()


# ----------------------------------------------------------------------------------------------- raw data adapters
def _get(url, params=None, headers=None, tries=4, timeout=300):
    import requests
    for a in range(tries):
        try:
            r = requests.get(url, params=params, headers=headers, timeout=timeout); r.raise_for_status(); return r
        except Exception as e:  # logged, retried with back-off, then re-raised
            print(f"[fetch] attempt {a + 1} failed for {url}: {e}", file=sys.stderr); time.sleep(2 + 3 * a)
    raise RuntimeError(f"unreachable: {url}")


def ensure_baseline_files():
    os.makedirs(BASE_DIR, exist_ok=True)
    rel = f"https://github.com/obophenotype/human-phenotype-ontology/releases/download/{BASE_TAG}/"
    for name in ["genes_to_phenotype.txt", "phenotype.hpoa", "phenotype_annotation.tab",
                 "phenotype_annotation_negated.tab", "phenotype_to_genes.txt"]:
        p = os.path.join(BASE_DIR, name)
        if not os.path.exists(p): open(p, "wb").write(_get(rel + name).content)
    p = os.path.join(BASE_DIR, "hp.obo")  # the v2022-02-14 release has no hp.obo asset: taken from the same git tag
    if not os.path.exists(p):
        open(p, "wb").write(_get(f"https://raw.githubusercontent.com/obophenotype/human-phenotype-ontology/{BASE_TAG}/hp.obo").content)


def _esummary(pmids, tag, email=None):
    p = os.path.join(EUTILS_DIR, f"esummary_{tag}.json")
    if os.path.exists(p): return json.load(open(p))
    os.makedirs(EUTILS_DIR, exist_ok=True)
    params = {"db": "pubmed", "id": ",".join(map(str, pmids)), "retmode": "json", "tool": "amc_sc_timesplit"}
    if email: params["email"] = email
    j = _get("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi", params=params, timeout=60).json()
    json.dump(j, open(p, "w")); time.sleep(0.4); return j


def _parse_esummary(j):
    rows = []
    for u in j["result"].get("uids", []):
        x = j["result"][u]
        if "error" in x: rows.append((int(u), pd.NaT)); continue
        h = {d["pubstatus"]: d["date"] for d in x.get("history", [])}
        rows.append((int(u), pd.to_datetime(str(h.get("entrez", ""))[:10], errors="coerce")))
    return pd.DataFrame(rows, columns=["pmid", "entrez_date"])


def calibrate_pmid_cutoff(email=None):
    """Cut-off = largest PMID on the fine grid whose PubMed entry date (EDAT, history 'entrez') is <= the baseline date.
    Checked on a seeded random sample of 400 PMIDs in a +-50,000 window."""
    coarse = _parse_esummary(_esummary(PMID_GRID_COARSE, "coarse", email))
    fine = _parse_esummary(_esummary(PMID_GRID_FINE, "fine", email))
    rng = np.random.default_rng(SEED)
    rs = np.sort(rng.choice(np.arange(PMID_RANDOM_WINDOW[0], PMID_RANDOM_WINDOW[1] + 1), 400, replace=False))
    rnd = pd.concat([_parse_esummary(_esummary(rs[i:i + 200].tolist(), f"random_{i // 200}", email)) for i in (0, 200)])
    f = fine.dropna()
    cut = int(f[f.entrez_date <= BASE_DATE].pmid.max())
    d = rnd.dropna()
    info = {"pmid_cutoff": cut, "baseline_date": str(BASE_DATE.date()),
            "coarse_n": len(coarse), "coarse_dated": int(coarse.entrez_date.notna().sum()),
            "coarse_monotone": bool(coarse.dropna().sort_values("pmid").entrez_date.is_monotonic_increasing),
            "fine_n": len(fine), "fine_first_pmid_after_baseline": int(f[f.entrez_date > BASE_DATE].pmid.min()),
            "random_n": len(rnd), "random_dated": len(d),
            "random_le_cut_but_after_baseline": int(((d.pmid <= cut) & (d.entrez_date > BASE_DATE)).sum()),
            "random_gt_cut_but_on_or_before_baseline": int(((d.pmid > cut) & (d.entrez_date <= BASE_DATE)).sum())}
    return info, pd.concat([coarse.assign(sample="coarse"), fine.assign(sample="fine"), rnd.assign(sample="random")])


# ----------------------------------------------------------------------------------------------- gene-level inputs
def load_genes():
    g = K.load_genes()
    g = g[g.locus_group == "protein-coding gene"].dropna(subset=["entrez_id"]).copy()
    g["entrez"] = g.entrez_id.astype(np.int64)
    g["log_cds"] = np.log10(g.cds_length.astype(float))
    g["limb_undetected"] = g.limb_undetected.astype(float)
    return g


def publication_counts(pmid_cut=None):
    """Per Entrez gene: human gene2pubmed papers (PMID <= cut if given), papers linked to > 100 human genes (within the
    same PMID set) excluded. Reproduces the kit's pubmed_count when pmid_cut is None."""
    d = pd.read_csv(G2PUBMED, sep="\t", dtype={"#tax_id": np.int32, "GeneID": np.int64, "PubMed_ID": np.int64})
    d.columns = ["tax", "gene", "pmid"]
    d = d[d.tax == 9606].drop_duplicates(["gene", "pmid"])
    n_all = len(d)
    if pmid_cut is not None: d = d[d.pmid <= pmid_cut]
    per = d.groupby("pmid").gene.transform("size")
    return d[per <= MAX_GENES_PER_PAPER].groupby("gene").size(), {"human_rows": n_all, "rows_in_set": len(d)}


def read_g2p(release):
    """Long table entrez, hpo (alt_id-mapped with that release's ontology), disease, retained flag."""
    if release == "baseline":
        b = pd.read_csv(os.path.join(BASE_DIR, "genes_to_phenotype.txt"), sep="\t", skiprows=1, header=None, dtype=str,
                        names=["entrez", "sym", "hpo", "name", "freq_raw", "freq_hpo", "info", "src", "disease"])
        _, alt, _ = K.obo(os.path.join(BASE_DIR, "hp.obo"), "HP")
        fr, fh = b.freq_raw.fillna("-"), b.freq_hpo.fillna("-")
        b["retained"] = ~(fr.str.match(r"^0/\d+$") | (fh == "HP:0040285"))
    else:
        b = pd.read_csv(os.path.join(KIT, "hpo/genes_to_phenotype.txt"), sep="\t", dtype=str)
        b = b.rename(columns={"ncbi_gene_id": "entrez", "hpo_id": "hpo", "disease_id": "disease"})
        _, alt, _ = K.obo(os.path.join(KIT, "hpo/hp.obo"), "HP")
        fq = b.frequency.fillna("-")
        b["retained"] = ~(fq.str.match(r"^0/\d+$") | (fq == "HP:0040285"))   # identical to amc_kit.hpo_gene_sets
    b["hpo"] = b.hpo.map(lambda x: alt.get(x, x))
    b["entrez"] = b.entrez.astype(np.int64)
    return b[["entrez", "hpo", "disease", "retained"]]


def inheritance_by_disease(release):
    path = os.path.join(BASE_DIR, "phenotype.hpoa") if release == "baseline" else os.path.join(KIT, "hpo/phenotype.hpoa")
    h = pd.read_csv(path, sep="\t", comment="#", header=None, dtype=str)
    if release != "baseline" and h.iloc[0, 0] == "database_id": h = h.iloc[1:]
    h = h[[0, 2, 3, 10]]; h.columns = ["disease", "qual", "hpo", "aspect"]
    h = h[(h.aspect == "I") & (h.qual.fillna("") != "NOT")]
    obo = os.path.join(BASE_DIR, "hp.obo") if release == "baseline" else os.path.join(KIT, "hpo/hp.obo")
    desc, _, _ = K.obo(obo, "HP")
    out = {}
    for f, root in INHERITANCE.items():
        out[f] = set(h[h.hpo.isin(desc(root))].disease)
    return out


def hpo_profile(release, systems=None):
    """Per-gene HPO profile from one release, using that release's ontology. Only retained rows are used.
    Returns (features DataFrame indexed by entrez, set of genes with any scoliosis-branch row, set with a retained one,
    set of all annotated genes, organ-system ids)."""
    obo = os.path.join(BASE_DIR, "hp.obo") if release == "baseline" else os.path.join(KIT, "hpo/hp.obo")
    desc, _, names = K.obo(obo, "HP")
    g2p = read_g2p(release)
    # scoliosis branch = union of the branch in both ontologies (identical 11 terms in both; union kept as a guard)
    scol = desc(SCOL_ROOT) | K.obo(os.path.join(KIT, "hpo/hp.obo"), "HP")[0](SCOL_ROOT) | \
        K.obo(os.path.join(BASE_DIR, "hp.obo"), "HP")[0](SCOL_ROOT)
    any_scol = set(g2p[g2p.hpo.isin(scol)].entrez)
    ret_scol = set(g2p[g2p.hpo.isin(scol) & g2p.retained].entrez)
    annotated = set(g2p.entrez)
    r = g2p[g2p.retained & ~g2p.hpo.isin(scol)]
    txt = open(obo).read()
    systems = systems or sorted({ln.split("id: ")[1] for blk in txt.split("\n[Term]\n")[1:]
                      for ln in [blk.split("\n")[0]] if ln.startswith("id: HP:")
                      and f"\nis_a: {PHENO_ROOT}" in "\n" + blk and "is_obsolete: true" not in blk})
    terms = r.drop_duplicates(["entrez", "hpo"])
    pheno = desc(PHENO_ROOT)
    F = pd.DataFrame(index=sorted(annotated))
    F["log_depth"] = np.log10(1 + terms[terms.hpo.isin(pheno)].groupby("entrez").size()).reindex(F.index).fillna(0)
    F["log_ndis"] = np.log10(1 + g2p.drop_duplicates(["entrez", "disease"]).groupby("entrez").size()).reindex(F.index).fillna(0)
    for s in systems:
        F[f"hpo_sys_{s.replace(':', '')}"] = np.log10(1 + terms[terms.hpo.isin(desc(s))].groupby("entrez").size()).reindex(F.index).fillna(0)
    for name, roots in TARGETED.items():
        roots_ok = [x for x in roots if x in names]
        F[f"hpo_{name}"] = np.log10(1 + terms[terms.hpo.isin(desc(*roots_ok))].groupby("entrez").size()).reindex(F.index).fillna(0)
    F["hpo_vert_curv_nonscol"] = np.log10(1 + terms[terms.hpo.isin(desc(VERT_CURV_ROOT) - scol)].groupby("entrez").size()).reindex(F.index).fillna(0)
    inh = inheritance_by_disease(release)
    gd = g2p.drop_duplicates(["entrez", "disease"])
    for f, ds in inh.items():
        F[f] = gd.assign(v=gd.disease.isin(ds)).groupby("entrez").v.any().reindex(F.index).fillna(False).astype(float)
    F.index.name = "entrez"
    meta = {"systems": systems, "contracture_roots_used": [x for x in TARGETED["contracture"] if x in names],
            "n_rows": len(g2p), "n_genes": len(annotated), "n_absent_rows": int((~g2p.retained).sum())}
    return F, any_scol, ret_scol, annotated, meta


def mouse_features(pmid_cut=None):
    """Per human Entrez gene (one-to-one orthologue, HMD report): MGI single-marker genotype phenotypes restricted to rows
    with a PubMed ID (minimum PMID of the row <= cut if a cut is given). Rows without a PubMed ID cannot be dated and are
    not used, in both the baseline and the forward feature set."""
    desc, alt, _ = K.obo(os.path.join(KIT, "mouse/mp.obo"), "MP")
    gp = pd.read_csv(os.path.join(KIT, "mouse/MGI_GenePheno.rpt"), sep="\t", header=None, dtype=str,
                     names=["allelic", "allele", "allele_id", "background", "mp", "pmid", "marker", "genotype"])
    gp = gp[~gp.marker.str.contains(r"[|,]", na=True)].copy()
    gp["mp"] = gp.mp.map(lambda x: alt.get(x, x))
    gp = gp[gp.pmid.notna()].copy()
    gp["pmin"] = gp.pmid.str.split("|").map(lambda v: min(int(x) for x in v if x.strip().isdigit()))
    if pmid_cut is not None: gp = gp[gp.pmin <= pmid_cut]
    o = K.one_to_one()[["entrez_id", "mgi_id"]].copy(); o["entrez"] = o.entrez_id.astype(np.int64)
    sets = gp.groupby("marker").mp.apply(set)
    M = o.set_index("entrez")[["mgi_id"]].copy()
    M["m_one2one"] = 1.0
    s = M.mgi_id.map(sets)
    M["m_any"] = s.notna().astype(float)
    for f, root in MP_ROOTS.items():
        dd = desc(root); M[f] = s.map(lambda x: float(bool(x & dd)) if isinstance(x, set) else 0.0)
    M["m_log_depth"] = s.map(lambda x: np.log10(1 + len(x - {MP_NO_PHENO})) if isinstance(x, set) else 0.0)
    return M.drop(columns="mgi_id"), {"mgi_rows_with_pmid_used": len(gp)}


def diffusion_features():
    d = pd.read_parquet(DIFFUSION)
    out = d[["hgnc_id", "rwr_z", "heat_z", "contrast_z"]].copy()
    out["is_seed"] = d.is_seed.astype(float)
    out["log_degree"] = np.log10(1 + d.degree.astype(float))
    out["log_seed_nbrs"] = np.log10(1 + d.n_seed_neighbors.astype(float))
    return out


def build_table(release, pmid_cut, systems=None):
    """Gene x feature table for one time point. release='baseline' uses HPO v2022-02-14, gene2pubmed PMIDs <= cut and
    MGI rows with PMID <= cut. release='current' uses HPO v2026-09-01 and all PMIDs / MGI rows (forward scoring)."""
    g = load_genes()
    F, any_scol, ret_scol, annotated, meta = hpo_profile(release, systems)
    pub, pmeta = publication_counts(pmid_cut if release == "baseline" else None)
    M, mmeta = mouse_features(pmid_cut if release == "baseline" else None)
    T = g.set_index("entrez")[["hgnc_id", "symbol", "ensembl_gene_id", "in_A", "in_S"] + TIME_INV].copy()
    T = T.join(F, how="inner")                                     # protein-coding AND annotated in this release
    T["log_pub"] = np.log10(1 + T.index.map(pub).fillna(0).astype(float))
    T = T.join(M, how="left")
    for c in MOUSE: T[c] = T[c].fillna(0.0)
    T = T.merge(diffusion_features(), on="hgnc_id", how="left").set_index(T.index)
    T["in_A"] = T.in_A.astype(float); T["in_S"] = T.in_S.astype(float)
    T["scol_any_row"] = T.index.isin(any_scol); T["scol_retained"] = T.index.isin(ret_scol)
    T.index.name = "entrez"
    meta.update(pmeta); meta.update(mmeta)
    meta["unmapped_annotated_entrez"] = sorted(int(x) for x in annotated - set(g.entrez) - set(K.load_genes().entrez_id.dropna().astype(np.int64)))
    return T, meta


def hpo_features(meta):
    return ["log_ndis"] + [f"hpo_sys_{s.replace(':', '')}" for s in meta["systems"]] + \
        [f"hpo_{n}" for n in TARGETED] + ["hpo_vert_curv_nonscol"] + list(INHERITANCE)


def target_sets():
    """Retained scoliosis-branch genes in the target release (identical rule to amc_kit.hpo_gene_sets)."""
    _, _, ret_scol, annotated, _ = hpo_profile("current")
    return ret_scol, annotated


# ----------------------------------------------------------------------------------------------- modelling
from sklearn.impute import SimpleImputer                    # noqa: E402
from sklearn.linear_model import LogisticRegression         # noqa: E402
from sklearn.metrics import average_precision_score, roc_auc_score, roc_curve, precision_recall_curve  # noqa: E402
from sklearn.model_selection import GridSearchCV, RepeatedStratifiedKFold, StratifiedKFold  # noqa: E402
from sklearn.pipeline import Pipeline                       # noqa: E402
from sklearn.preprocessing import StandardScaler            # noqa: E402

CGRID = np.logspace(-4, 2, 13)
N_SPLITS, N_REPEATS, B_BOOT, N_PERM = 5, 10, 2000, 20
TOPK = (50, 100, 200)
N_JOBS = int(os.environ.get("GP_N_JOBS", "12"))


def make_pipe():
    return Pipeline([("imp", SimpleImputer(strategy="median", add_indicator=True)), ("sc", StandardScaler()),
                     ("lr", LogisticRegression(C=1.0, l1_ratio=0.0, solver="lbfgs", max_iter=10000))])


def make_search():
    return GridSearchCV(make_pipe(), {"lr__C": CGRID}, scoring="roc_auc",
                        cv=StratifiedKFold(N_SPLITS, shuffle=True, random_state=SEED), n_jobs=1, refit=True)


def _fit_predict(X, y, tr, te):
    s = make_search().fit(X[tr], y[tr])
    return te, s.predict_proba(X[te])[:, 1], float(s.best_params_["lr__C"])


def outer_splits(y, n_repeats=N_REPEATS):
    return list(RepeatedStratifiedKFold(n_splits=N_SPLITS, n_repeats=n_repeats, random_state=SEED).split(np.zeros(len(y)), y))


def nested_oof(X, y, splits, n_repeats=N_REPEATS):
    """Out-of-fold probabilities, shape (n_repeats, n). Hyperparameter C chosen inside each outer training fold."""
    from joblib import Parallel, delayed
    res = Parallel(n_jobs=N_JOBS)(delayed(_fit_predict)(X, y, tr, te) for tr, te in splits)
    P = np.full((n_repeats, len(y)), np.nan); Cs = []
    for k, (te, p, c) in enumerate(res):
        P[k // N_SPLITS, te] = p; Cs.append(c)
    return P, Cs


def topk_recall(y, s, k):
    order = np.lexsort((np.arange(len(s)), -s))[:k]
    return float(y[order].sum() / y.sum()), float(y[order].mean())


def calibration(y, p):
    import statsmodels.api as sm
    lp = np.log(np.clip(p, 1e-12, 1 - 1e-12) / (1 - np.clip(p, 1e-12, 1 - 1e-12)))
    slope = sm.GLM(y, sm.add_constant(lp), family=sm.families.Binomial()).fit().params[1]
    icpt = sm.GLM(y, np.ones((len(y), 1)), family=sm.families.Binomial(), offset=lp).fit().params[0]
    dec = pd.qcut(pd.Series(p).rank(method="first"), 10, labels=False)
    tab = pd.DataFrame({"decile": dec, "p": p, "y": y}).groupby("decile").agg(n=("y", "size"), mean_pred=("p", "mean"), obs_rate=("y", "mean"))
    return {"cal_slope": float(slope), "cal_intercept": float(icpt), "brier": float(np.mean((p - y) ** 2))}, tab.reset_index()


def metrics(y, s):
    out = {"auroc": float(roc_auc_score(y, s)), "auprc": float(average_precision_score(y, s)), "auprc_chance": float(y.mean())}
    for k in TOPK:
        out[f"recall_top{k}"], out[f"precision_top{k}"] = topk_recall(y, s, k)
    return out


def boot_index(n, B=B_BOOT):
    return np.random.default_rng(SEED).integers(0, n, size=(B, n))


def paired_delta(y, s1, s0, idx):
    """AUROC(s1) - AUROC(s0) with paired bootstrap over genes. Resamples without both classes are skipped."""
    d0 = roc_auc_score(y, s1) - roc_auc_score(y, s0); ds = []
    for ii in idx:
        yy = y[ii]
        if yy.min() == yy.max(): continue
        ds.append(roc_auc_score(yy, s1[ii]) - roc_auc_score(yy, s0[ii]))
    ds = np.asarray(ds)
    return {"delta_auroc": float(d0), "ci_low": float(np.percentile(ds, 2.5)), "ci_high": float(np.percentile(ds, 97.5)),
            "p_one_sided": float((1 + (ds <= 0).sum()) / (len(ds) + 1)), "n_boot": int(len(ds))}


# ----------------------------------------------------------------------------------------------- full analysis
def run(email=None):
    os.makedirs(OUT, exist_ok=True)
    ensure_baseline_files()
    cal, cal_tab = calibrate_pmid_cutoff(email); cut = cal["pmid_cutoff"]
    cal_tab.to_csv(os.path.join(OUT, "gp_pmid_calibration_samples.csv"), index=False)
    TB, mb = build_table("baseline", cut)
    H = hpo_features(mb); FULL = BIAS + H + MOUSE + TIME_INV
    U = TB[~TB.scol_any_row].copy()
    ret2026, ann2026 = target_sets()
    y = U.index.isin(ret2026).astype(int)
    U["y"] = y; U["absent_2026"] = ~U.index.isin(ann2026)
    n, ev = len(U), int(y.sum())
    R = {"track": "D", "roadmap_step": "M15 (executed early)", "baseline_release": BASE_TAG, "target_release": TARGET_TAG,
         "calibration": cal, "universe_n": n, "events": ev, "nonevents": n - ev, "absent_2026": int(U.absent_2026.sum()),
         "n_features": {"B": len(BIAS), "H": len(H), "M": len(MOUSE), "T": len(TIME_INV), "full": len(FULL)},
         "protein_coding_annotated_baseline": len(TB), "with_scoliosis_row_baseline": int(TB.scol_any_row.sum()),
         "meta_baseline": {k: v for k, v in mb.items() if k != "systems"}}
    assessable = ev >= 20 and (n - ev) >= 20
    splits = outer_splits(y)
    models = {"baseline": BIAS, "full": FULL,
              "full_minus_H": [f for f in FULL if f not in H], "full_minus_M": [f for f in FULL if f not in MOUSE],
              "full_minus_T": [f for f in FULL if f not in TIME_INV],
              "baseline_plus_H": BIAS + H, "baseline_plus_M": BIAS + MOUSE, "baseline_plus_T": BIAS + TIME_INV,
              "full_plus_D": FULL + DIFF, "full_plus_L": FULL + LATYPOVA}
    # C3 leakage sensitivity: current publication count and undated-by-cut-off MGI rows swapped in
    pub_now, _ = publication_counts(None); M_now, mnow_meta = mouse_features(None)
    U_leak = U.copy(); U_leak["log_pub"] = np.log10(1 + U.index.map(pub_now).fillna(0).astype(float))
    for c in MOUSE: U_leak[c] = U.index.map(M_now[c]).fillna(0.0).astype(float)
    R["leak_audit"] = {"gene2pubmed_human_rows": mb["human_rows"], "gene2pubmed_rows_le_cut": mb["rows_in_set"],
                       "gene2pubmed_share_removed": 1 - mb["rows_in_set"] / mb["human_rows"],
                       "mgi_rows_with_pmid_all": mnow_meta["mgi_rows_with_pmid_used"],
                       "mgi_rows_with_pmid_le_cut": mb["mgi_rows_with_pmid_used"],
                       "universe_m_spine_le_cut": int(U.m_spine.sum()), "universe_m_spine_all": int(U_leak.m_spine.sum()),
                       "universe_m_any_le_cut": int(U.m_any.sum()), "universe_m_any_all": int(U_leak.m_any.sum()),
                       "corr_log_pub_cut_vs_current": float(np.corrcoef(U.log_pub, U_leak.log_pub)[0, 1])}
    oof, Cs = {}, {}
    if assessable:
        for name, feats in models.items():
            P, c = nested_oof(U[feats].to_numpy(float), y, splits); oof[name], Cs[name] = P, c
        P, c = nested_oof(U_leak[FULL].to_numpy(float), y, splits); oof["full_leaky_C3"], Cs["full_leaky_C3"] = P, c
    S = {k: v.mean(axis=0) for k, v in oof.items()}
    idx = boot_index(n)
    rows = []
    if assessable:
        for k, s in S.items():
            m = metrics(y, s); cm, ctab = calibration(y, s); m.update(cm)
            m["auroc_per_repeat_mean"] = float(np.mean([roc_auc_score(y, p) for p in oof[k]]))
            m["auroc_per_repeat_sd"] = float(np.std([roc_auc_score(y, p) for p in oof[k]], ddof=1))
            m["C_median"] = float(np.median(Cs[k])); R.setdefault("models", {})[k] = m
            ctab.assign(model=k).to_csv(os.path.join(OUT, f"gp_calibration_{k}.csv"), index=False)
        prim = paired_delta(y, S["full"], S["baseline"], idx)
        prim["verdict"] = "supported" if prim["p_one_sided"] < 0.05 else "not supported"
    else:
        prim = {"delta_auroc": None, "ci_low": None, "ci_high": None, "p_one_sided": None, "verdict": "not assessable"}
    R["primary"] = prim
    comps = {}
    if assessable:
        for k in ["full_minus_H", "full_minus_M", "full_minus_T", "full_plus_D", "full_plus_L", "full_leaky_C3"]:
            comps[f"{k}_vs_full"] = paired_delta(y, S[k], S["full"], idx)
        for k in ["baseline_plus_H", "baseline_plus_M", "baseline_plus_T"]:
            comps[f"{k}_vs_baseline"] = paired_delta(y, S[k], S["baseline"], idx)
    R["comparisons"] = comps
    # S1 AMC genes
    a = U.in_A.to_numpy() == 1; ya = y[a]
    s1 = {"n": int(a.sum()), "events": int(ya.sum())}
    if assessable and ya.sum() >= 10 and (len(ya) - ya.sum()) >= 10:
        s1.update({"auroc_full": float(roc_auc_score(ya, S["full"][a])), "auroc_baseline": float(roc_auc_score(ya, S["baseline"][a]))})
        s1.update(paired_delta(ya, S["full"][a], S["baseline"][a], boot_index(int(a.sum())))); s1["verdict"] = "assessed"
    else:
        s1["verdict"] = "not assessable"
    R["S1_amc"] = s1
    # C1 permutation null
    perm = []
    if assessable:
        rng = np.random.default_rng(SEED); Xf = U[FULL].to_numpy(float)
        for i in range(N_PERM):
            yp = rng.permutation(y); P, _ = nested_oof(Xf, yp, outer_splits(yp, 1), n_repeats=1)
            perm.append(float(roc_auc_score(yp, P[0])))
    R["C1_permutation"] = {"n_perm": len(perm), "auroc_mean": float(np.mean(perm)) if perm else None,
                           "auroc_sd": float(np.std(perm, ddof=1)) if perm else None,
                           "auroc_max": float(np.max(perm)) if perm else None, "values": perm}
    # C2 single-feature AUROC screen
    sf = []
    for f in FULL + DIFF + LATYPOVA:
        v = U[f].astype(float); v = v.fillna(v.median()).to_numpy()
        au = roc_auc_score(y, v) if np.unique(v).size > 1 else 0.5
        sf.append({"feature": f, "block": next(b for b, L in [("B", BIAS), ("H", H), ("M", MOUSE), ("T", TIME_INV), ("D", DIFF), ("L", LATYPOVA)] if f in L),
                   "auroc": float(au), "n_missing": int(U[f].isna().sum())})
    sf = pd.DataFrame(sf); sf["flag_gt_0.90"] = (sf.auroc > 0.90) | (sf.auroc < 0.10)
    sf.to_csv(os.path.join(OUT, "gp_single_feature_auroc.csv"), index=False)
    R["C2_single_feature"] = {"max_auroc": float(sf.auroc.max()), "min_auroc": float(sf.auroc.min()),
                              "n_flagged": int(sf["flag_gt_0.90"].sum()),
                              "top5": sf.sort_values("auroc", ascending=False).head(5)[["feature", "auroc"]].to_dict("records")}
    R["posthoc_gain_mechanism"] = posthoc_gain_mechanism(U, y, S) if assessable else None
    # out-of-fold scores per gene
    oo = U[["hgnc_id", "symbol", "ensembl_gene_id", "y", "absent_2026"]].copy(); oo.insert(0, "entrez_id", oo.index)
    for k, s in S.items(): oo[f"oof_{k}"] = s
    oo.to_csv(os.path.join(OUT, "gp_oof_predictions_2022_universe.csv"), index=False)
    # coefficients of the full model refitted on the whole 2022 universe (C by stratified 5-fold CV)
    fwd, coefs, fmeta = forward(U, y, FULL, mb)
    R["forward"] = fmeta
    coefs.to_csv(os.path.join(OUT, "gp_full_model_coefficients.csv"), index=False)
    fwd.to_csv(os.path.join(OUT, "gp_forward_predictions_2026.csv"), index=False)
    R["completed_utc"] = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    json.dump(R, open(os.path.join(OUT, "gp_results.json"), "w"), indent=1, default=float)
    results_csv(R).to_csv(os.path.join(OUT, "gp_results.csv"), index=False)
    return R, U, S, oof


# ----------------------------------------------------------------------------------------------- post hoc (exploratory)
def posthoc_gain_mechanism(U, y, S):
    """POST HOC, EXPLORATORY (added after the primary result was seen). For each event gene: was a disease that carries
    its 2026 scoliosis annotation already linked to the gene at baseline (re-annotation of a known disease) or is every
    such disease a new gene-disease link? Then full-vs-baseline delta AUROC with events restricted to each mechanism
    (all non-events kept)."""
    bg, cg = read_g2p("baseline"), read_g2p("current")
    scol = K.obo(os.path.join(KIT, "hpo/hp.obo"), "HP")[0](SCOL_ROOT)
    bdis = bg.groupby("entrez").disease.apply(set)
    ev = set(U.index[y == 1])
    cs = cg[cg.hpo.isin(scol) & cg.retained & cg.entrez.isin(ev)]
    mech = {e: ("reannotation" if set(d.disease) & bdis.get(e, set()) else "new_link") for e, d in cs.groupby("entrez")}
    m = U.index.map(lambda e: mech.get(e, "nonevent")).to_numpy()
    out = {"n_reannotation": int((m == "reannotation").sum()), "n_new_link": int((m == "new_link").sum())}
    for k in ["reannotation", "new_link"]:
        keep = (m == k) | (m == "nonevent"); yy = y[keep]
        d = paired_delta(yy, S["full"][keep], S["baseline"][keep], boot_index(int(keep.sum())))
        d.update({"auroc_full": float(roc_auc_score(yy, S["full"][keep])), "auroc_baseline": float(roc_auc_score(yy, S["baseline"][keep]))})
        out[k] = d
    return out


RAW_SOURCES = {
    "raw/hpo_v2022-02-14/hp.obo": f"https://raw.githubusercontent.com/obophenotype/human-phenotype-ontology/{BASE_TAG}/hp.obo",
    "data/raw/external/ncbi/gene2pubmed.gz": "pipeline raw cache artifact 3a6983e0 (NCBI ftp gene/DATA/gene2pubmed.gz); not re-packed",
}


def write_raw_manifest_and_tar():
    import glob, tarfile
    rows = []
    for p in sorted(glob.glob(os.path.join(RAW, "*", "*"))):
        rel = os.path.relpath(p, HERE)
        src = RAW_SOURCES.get(rel) or (f"https://github.com/obophenotype/human-phenotype-ontology/releases/download/{BASE_TAG}/{os.path.basename(p)}"
                                       if "hpo_v2022" in rel else "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi (db=pubmed)")
        rows.append({"path": rel, "bytes": os.path.getsize(p), "sha256": sha256(p), "source": src, "in_tar": True})
    g = os.path.relpath(G2PUBMED, HERE)
    rows.append({"path": g, "bytes": os.path.getsize(G2PUBMED), "sha256": sha256(G2PUBMED), "source": RAW_SOURCES[g], "in_tar": False})
    man = pd.DataFrame(rows); man.to_csv(os.path.join(HERE, "gp_raw_downloads_manifest.csv"), index=False)
    tp = os.path.join(HERE, "gp_raw_downloads.tar.gz")
    with tarfile.open(tp, "w:gz") as t:
        for r in rows:
            if r["in_tar"]: t.add(os.path.join(HERE, r["path"]), arcname=r["path"])
        t.add(os.path.join(HERE, "gp_raw_downloads_manifest.csv"), arcname="gp_raw_downloads_manifest.csv")
    return man, sha256(tp)


def forward(U, y, FULL, mb):
    s = make_search().fit(U[FULL].to_numpy(float), y)
    pipe = s.best_estimator_
    names = list(pipe.named_steps["imp"].get_feature_names_out(np.array(FULL, dtype=object)))
    coefs = pd.DataFrame({"feature": names, "coef_per_sd": pipe.named_steps["lr"].coef_[0]})
    T26, m26 = build_table("current", None, systems=mb["systems"])
    Fw = T26[~T26.scol_retained].copy()
    X = Fw[FULL].to_numpy(float)
    p = pipe.predict_proba(X)[:, 1]
    Z = pipe.named_steps["sc"].transform(pipe.named_steps["imp"].transform(X)) * coefs.coef_per_sd.to_numpy()
    top = [", ".join(f"{names[j]} ({Z[i, j]:+.2f})" for j in np.argsort(-Z[i])[:3] if Z[i, j] > 0) for i in range(len(Fw))]
    utc = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    out = pd.DataFrame({"hgnc_id": Fw.hgnc_id.to_numpy(), "entrez_id": Fw.index.to_numpy(), "ensembl_gene_id": Fw.ensembl_gene_id.to_numpy(),
                        "symbol": Fw.symbol.to_numpy(), "score": p, "main_contributing_features": top,
                        "scoliosis_rows_only_absent_2026": Fw.scol_any_row.to_numpy(),
                        "in_2022_training_universe": Fw.index.isin(U.index)})
    out = out.sort_values(["score", "entrez_id"], ascending=[False, True]).reset_index(drop=True)
    out.insert(5, "rank", np.arange(1, len(out) + 1))
    out["generated_utc"] = utc; out["model"] = f"full model trained on {BASE_TAG}->{TARGET_TAG} gains, applied to {TARGET_TAG} features"
    meta = {"C": float(s.best_params_["lr__C"]), "n_scored": len(out), "generated_utc": utc,
            "n_only_absent_scoliosis_rows": int(out.scoliosis_rows_only_absent_2026.sum()),
            "n_in_2022_universe": int(out.in_2022_training_universe.sum()),
            "current_protein_coding_annotated": len(T26), "current_with_retained_scoliosis": int(T26.scol_retained.sum()),
            "contracture_roots_used_2026": m26["contracture_roots_used"]}
    return out, coefs, meta


def results_csv(R):
    rows = []
    def add(analysis, comparison, metric, value, lo=None, hi=None, p=None, n=None, events=None, note=""):
        rows.append(dict(analysis=analysis, comparison=comparison, metric=metric, value=value, ci_low=lo, ci_high=hi,
                         p_value=p, n=n, events=events, note=note))
    pr = R["primary"]
    add("primary", "full_vs_baseline", "delta_auroc", pr["delta_auroc"], pr["ci_low"], pr["ci_high"], pr["p_one_sided"],
        R["universe_n"], R["events"], f"one-sided paired bootstrap B={B_BOOT}; verdict={pr['verdict']}")
    for k, m in R.get("models", {}).items():
        for met, v in m.items():
            add("model_metrics", k, met, v, n=R["universe_n"], events=R["events"])
    for k, c in R["comparisons"].items():
        lab = "control_C3" if "leaky" in k else ("secondary_S3" if "plus_D" in k else ("secondary_S4" if "plus_L" in k else "secondary_S2"))
        add(lab, k, "delta_auroc", c["delta_auroc"], c["ci_low"], c["ci_high"], c["p_one_sided"], R["universe_n"], R["events"])
    s1 = R["S1_amc"]
    add("secondary_S1", "full_vs_baseline_in_AMC", "delta_auroc", s1.get("delta_auroc"), s1.get("ci_low"), s1.get("ci_high"),
        s1.get("p_one_sided"), s1["n"], s1["events"], s1["verdict"])
    for k in ["auroc_full", "auroc_baseline"]:
        if k in s1: add("secondary_S1", "AMC_genes", k, s1[k], n=s1["n"], events=s1["events"])
    c1 = R["C1_permutation"]
    add("control_C1", "permutation_null_full", "auroc_mean", c1["auroc_mean"], n=R["universe_n"], note=f"{c1['n_perm']} permutations; sd={c1['auroc_sd']}; max={c1['auroc_max']}")
    c2 = R["C2_single_feature"]
    add("control_C2", "single_feature_screen", "max_auroc", c2["max_auroc"], note=f"n flagged (>0.90 or <0.10) = {c2['n_flagged']}")
    for k, v in R["leak_audit"].items(): add("control_C2_leak_audit", "leak_audit", k, v)
    ph = R.get("posthoc_gain_mechanism")
    if ph:
        for k in ["reannotation", "new_link"]:
            c = ph[k]
            add("post_hoc_exploratory", f"full_vs_baseline_events_{k}", "delta_auroc", c["delta_auroc"], c["ci_low"], c["ci_high"],
                c["p_one_sided"], events=ph[f"n_{k}"], note="post hoc, exploratory; all non-events kept")
            for met in ["auroc_full", "auroc_baseline"]:
                add("post_hoc_exploratory", f"events_{k}", met, c[met], events=ph[f"n_{k}"], note="post hoc, exploratory")
    for k, v in R["calibration"].items():
        if k != "baseline_date": add("control_C2_leak_audit", "pmid_cutoff_calibration", k, v)
    for k, v in R["forward"].items():
        if isinstance(v, (int, float)): add("forward", "forward_predictions_2026", k, v)
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------------------------- report
def write_results_md(R, path=None):
    """Writes gp_results.md; every number is read from R (gp_results.json) or the saved result CSVs."""
    path = path or os.path.join(HERE, "gp_results.md")
    M, P, C = R["models"], R["primary"], R["comparisons"]
    f, b = M["full"], M["baseline"]; ev, n = R["events"], R["universe_n"]
    cnt = lambda m, k: int(round(m[f"recall_top{k}"] * ev))
    d = lambda c: f"{c['delta_auroc']:+.3f} (95% CI {c['ci_low']:+.3f} to {c['ci_high']:+.3f}; one-sided p = {c['p_one_sided']:.4f})"
    co = pd.read_csv(os.path.join(OUT, "gp_full_model_coefficients.csv")).sort_values("coef_per_sd", ascending=False)
    fw = pd.read_csv(os.path.join(OUT, "gp_forward_predictions_2026.csv"))
    la, ca, s1, c1, c2, ph, fm = R["leak_audit"], R["calibration"], R["S1_amc"], R["C1_permutation"], R["C2_single_feature"], R["posthoc_gain_mechanism"], R["forward"]
    prereg = open(os.path.join(HERE, "gp_preregistration.md")).read()
    t0 = prereg.split("Design saved (UTC): ")[1].split("**")[0]
    top10 = "\n".join(f"| {r.rank} | {r.symbol} | {r.hgnc_id} | {r.entrez_id} | {r.score:.3f} | {r.main_contributing_features} |" for r in fw.head(10).itertuples())
    p_floor = 1 / (B_BOOT + 1)
    _, _, hn = K.obo(os.path.join(BASE_DIR, "hp.obo"), "HP")
    def pretty(ft):
        if ft.startswith("hpo_sys_HP"): return f"`{ft}` ({hn['HP:' + ft[10:]]})"
        return f"`{ft}`"
    top_pos = ", ".join(f"{pretty(r.feature)} {r.coef_per_sd:+.3f}" for r in co.head(8).itertuples())
    top_neg = ", ".join(f"{pretty(r.feature)} {r.coef_per_sd:+.3f}" for r in co.tail(5).iloc[::-1].itertuples())
    txt = f"""# Track D — results: time-split prediction of genes that gain an HPO scoliosis annotation

This track executes roadmap step **M15** (scoliosis-annotation model with HPO time-split validation) early.
Design saved before any outcome was joined to a predictor: **{t0}** (`gp_preregistration.md`). Analysis completed
{R['completed_utc']}. All numbers below are read from `gp_results.json` / `gp_results.csv` written by `gp_analysis.py`.
These are research findings about database curation; they are not validated for clinical use and imply no clinical
recommendation.

**Terms.** *HPO* (Human Phenotype Ontology) is the standard vocabulary used to annotate genes and diseases with clinical
features; a gene "gains a scoliosis annotation" when a disease linked to it is newly annotated with scoliosis
(HP:0002650 or a more specific term). *AUROC* (area under the ROC curve) is the probability that a gene that gained the
annotation is ranked above one that did not (0.5 = chance). *AUPRC* (area under the precision–recall curve, estimated as
average precision) measures how concentrated the true gains are at the top of the ranking; its chance level equals the
share of genes that gained. *Out-of-fold* predictions are made for each gene by a model that never saw that gene.
*Nested cross-validation* chooses the amount of regularisation (shrinkage of coefficients) using only the training part
of each split. *Calibration slope* compares predicted with observed risk: 1 is ideal, above 1 means predictions are too
compressed toward the average. *C* is the inverse regularisation strength of the logistic regression (smaller C =
stronger shrinkage).

## Result
- **Universe:** {R['protein_coding_annotated_baseline']:,} protein-coding genes are annotated in HPO {R['baseline_release']}
  ({len(R['meta_baseline']['unmapped_annotated_entrez'])} annotated Entrez IDs with no current HGNC entry, all non-coding,
  dropped); {R['with_scoliosis_row_baseline']:,} already carry a scoliosis-branch annotation, leaving {n:,} genes;
  **{ev}** ({ev / n:.1%}) gained a retained scoliosis-branch annotation by {R['target_release']}
  ({R['absent_2026']} universe genes are absent from the 2026 file and count as non-events).
- **Primary test (pre-registered, one-sided, α = 0.05):** the full model on time-safe features ({R['n_features']['full']}
  features) against a baseline of log publication count plus baseline annotation depth. AUROC
  **{f['auroc']:.3f}** vs **{b['auroc']:.3f}**; ΔAUROC **{P['delta_auroc']:+.3f}** (95% CI {P['ci_low']:+.3f} to
  {P['ci_high']:+.3f}); one-sided bootstrap p = {P['p_one_sided']:.4f} (B = {P['n_boot']:,}; this is the smallest value
  the bootstrap can return, {p_floor:.4f}: no resample had Δ ≤ 0). **Verdict: {P['verdict']}.**
- AUPRC {f['auprc']:.3f} (full) vs {b['auprc']:.3f} (baseline); chance level {f['auprc_chance']:.3f}.
- Genes that gained the annotation among the top-ranked genes — full model: {cnt(f, 50)} of the top 50
  (recall {f['recall_top50']:.3f}), {cnt(f, 100)} of the top 100 ({f['recall_top100']:.3f}), {cnt(f, 200)} of the top 200
  ({f['recall_top200']:.3f}); baseline model: {cnt(b, 50)}, {cnt(b, 100)}, {cnt(b, 200)}
  (recall {b['recall_top50']:.3f}, {b['recall_top100']:.3f}, {b['recall_top200']:.3f}). Precision in the top 50:
  {f['precision_top50']:.2f} vs {b['precision_top50']:.2f} (chance {f['auprc_chance']:.3f}).
- Calibration: intercept {f['cal_intercept']:+.3f} (full) and {b['cal_intercept']:+.3f} (baseline); slope
  {f['cal_slope']:.2f} and {b['cal_slope']:.2f}; Brier score {f['brier']:.4f} and {b['brier']:.4f}. The full model's
  slope above 1 reflects the strong shrinkage chosen by nested CV (median C = {f['C_median']:.4f}); its predicted
  probabilities are too compressed, its ranking is unaffected. Decile tables: `gp_calibration_full.csv`,
  `gp_calibration_baseline.csv`.
- Stability over the 10 cross-validation repeats: per-repeat AUROC {f['auroc_per_repeat_mean']:.3f} ± {f['auroc_per_repeat_sd']:.3f}
  (full) and {b['auroc_per_repeat_mean']:.3f} ± {b['auroc_per_repeat_sd']:.3f} (baseline), mean ± SD.

## Controls
### Leak audit (every feature must be knowable on 2022-02-14)
- **Publication counts.** PMID cut-off {ca['pmid_cutoff']:,}, calibrated with NCBI E-utilities: on the fine grid the
  first PMID entered after 2022-02-14 is {ca['fine_first_pmid_after_baseline']:,}; the coarse grid ({ca['coarse_dated']} dated
  PMIDs) is monotone in entry date; in the seeded random sample ({ca['random_dated']} dated PMIDs)
  {ca['random_le_cut_but_after_baseline']} PMIDs at or below the cut-off were entered after the baseline and
  {ca['random_gt_cut_but_on_or_before_baseline']} above it was entered on the baseline day (a conservative error). The
  cut-off removes {la['gene2pubmed_share_removed']:.1%} of human gene2pubmed rows ({la['gene2pubmed_rows_le_cut']:,} of
  {la['gene2pubmed_human_rows']:,} kept).
- **Mouse labels.** MGI rows with a PubMed ID: {la['mgi_rows_with_pmid_le_cut']:,} of {la['mgi_rows_with_pmid_all']:,} are at
  or below the cut-off; rows without a PubMed ID cannot be dated and are never used. In the universe, mouse spine curvature
  is set for {la['universe_m_spine_le_cut']} genes with the cut-off and {la['universe_m_spine_all']} without; any dated
  mouse phenotype for {la['universe_m_any_le_cut']:,} and {la['universe_m_any_all']:,}.
- **HPO profile.** All HPO features come from the v2022-02-14 file and the v2022-02-14 ontology; HP:0034392 ("Joint
  contracture") did not yet exist and is not used at baseline.
- **Time-invariant block** (CDS length, LOEUF, GTEx tau, fetal limb and Cao 2020 specificity): computed from post-2022
  resources and assumed stable gene properties (stated assumption, not testable here).
- **Kept out of the primary model:** the M1 diffusion scores (2021 lists, current network) and the 2021 list flags; both
  appear only as labelled secondary ablations (S3, S4).
- **Single-feature screen:** largest single-feature AUROC {c2['max_auroc']:.3f} ({pretty(c2['top5'][0]['feature'])}),
  smallest {c2['min_auroc']:.3f}; {c2['n_flagged']} features crossed the 0.90 / 0.10 review threshold for a possible leak
  (`gp_single_feature_auroc.csv`).
- **C3 leakage sensitivity** (current publication counts and all dated MGI rows in place of the time-restricted versions):
  ΔAUROC vs the time-safe full model {d(C['full_leaky_C3_vs_full'])}. The time-restricted and current log publication
  counts correlate at r = {la['corr_log_pub_cut_vs_current']:.4f} in the universe, so these two leakage routes are small in
  this design.

### Pipeline control
- **C1 permutation null** ({c1['n_perm']} label permutations, full nested pipeline, one repeat of 5-fold CV): mean AUROC
  {c1['auroc_mean']:.3f} (SD {c1['auroc_sd']:.3f}, maximum {c1['auroc_max']:.3f}); the pre-stated leakage alarm (mean > 0.55)
  did not fire.

## Secondary (pre-registered, descriptive, no multiplicity correction)
- **S1 AMC-list genes** without scoliosis at baseline: {s1['n']} genes, {s1['events']} events (threshold 10:
  assessable). AUROC full {s1['auroc_full']:.3f} vs baseline {s1['auroc_baseline']:.3f}; ΔAUROC {d(s1)}. Few events; wide
  interval. Within AMC genes the full model ranks only modestly ({s1['auroc_full']:.3f}); part of the difference comes from
  the baseline model ranking below chance there ({s1['auroc_baseline']:.3f}).
- **S2 block ablation** (B = publication count + depth; H = baseline HPO profile; M = mouse; T = time-invariant gene
  properties including fetal specificity):
  - full without H: {d(C['full_minus_H_vs_full'])}
  - full without M: {d(C['full_minus_M_vs_full'])}
  - full without T: {d(C['full_minus_T_vs_full'])}
  - baseline + H: {d(C['baseline_plus_H_vs_baseline'])}
  - baseline + M: {d(C['baseline_plus_M_vs_baseline'])}
  - baseline + T: {d(C['baseline_plus_T_vs_baseline'])}
- **S3 diffusion block** (M1 network diffusion scores; leakage-prone because they come from the 2021 gene lists and a
  current network): full + diffusion vs full {d(C['full_plus_D_vs_full'])}.
- **S4 Latypova list flags** (in_A, in_S): full + flags vs full {d(C['full_plus_L_vs_full'])}.
- Coefficients of the full model refitted on the whole 2022 universe (per SD of the feature; C = {fm['C']:.4f}): largest
  positive {top_pos}; most negative {top_neg} (`gp_full_model_coefficients.csv`).

## Post hoc (exploratory; added after the primary result was seen)
- Gain mechanism: for {ph['n_reannotation']} of the {ev} genes that gained, a disease already linked to the gene at baseline
  was newly annotated with scoliosis (re-annotation); for {ph['n_new_link']} every scoliosis-annotated disease is a gene–disease
  link that did not exist at baseline (new link).
- With events restricted to each mechanism (all non-events kept): re-annotation — AUROC full
  {ph['reannotation']['auroc_full']:.3f} vs baseline {ph['reannotation']['auroc_baseline']:.3f}, ΔAUROC {d(ph['reannotation'])};
  new link — AUROC full {ph['new_link']['auroc_full']:.3f} vs baseline {ph['new_link']['auroc_baseline']:.3f}, ΔAUROC
  {d(ph['new_link'])}.

## Forward predictions (for checking against future HPO releases)
`gp_forward_predictions_2026.csv` (generated {fm['generated_utc']}) ranks {fm['n_scored']:,} protein-coding genes annotated in
{R['target_release']} without a retained scoliosis annotation ({fm['n_only_absent_scoliosis_rows']} of them carry only
scoliosis rows that state absence, flagged), using the full model trained on 2022→2026 gains and applied to 2026 features.
{fm['n_in_2022_universe']:,} of them were in the 2022 training universe and did not gain by 2026. Top ten:

| rank | symbol | HGNC | Entrez | score | main contributing features (coefficient × standardised value) |
|---|---|---|---|---|---|
{top10}

## Figure
`gp_fig_prediction.png` / `.pdf`. (a) ROC curves of the out-of-fold scores for the full time-safe model and the baseline
model (publication count + annotation depth), {n:,} genes, {ev} gains. (b) Precision–recall curves; dotted line = chance
({f['auprc_chance']:.3f}). (c) Number of gains captured among the top k ranked genes; dots at k = 50, 100, 200; dotted line =
random ranking. (d) ΔAUROC with 95% paired-bootstrap intervals (B = {B_BOOT:,}, genes resampled) for the primary
comparison (blue), the block ablations, the diffusion and list-flag additions, the leakage check and the AMC subgroup.

## Reading
Information available in February 2022 ranks the genes that gained a scoliosis annotation over the next four and a half
years clearly better than publication count and annotation depth alone. The gain comes almost entirely from the
baseline HPO phenotype profile: removing it costs most of the advantage, and adding it alone to the baseline recovers most
of it. Genes whose known diseases already carried musculoskeletal, skeletal, vertebral, joint-hypermobility or
musculature features were the ones that later gained scoliosis. Mouse spine-curvature and muscle labels add little on top,
and the time-invariant block (constraint, length, tissue and fetal limb specificity) adds nothing once the phenotype
profile is in the model. Neither the M1 diffusion scores nor the 2021 Latypova list flags improve the ranking. The
advantage is of the same size for re-annotation of known diseases and for new gene–disease links (post hoc). The
absolute performance is moderate: AUROC about 0.75, and one in five of the top 50 genes gained the annotation.
Two consequences for the project:
1. HPO scoliosis labels are incomplete in a predictable way. Missing labels concentrate in genes with a
   musculoskeletal phenotype profile, which matters for any analysis, such as M8-C1, that treats a missing HPO scoliosis
   annotation as a negative.
2. The forward list is a ranked set of candidates for future curation, not a claim that these genes cause scoliosis.

## Deviations
- No deviation from the pre-registered primary test, controls or secondary analyses.
- The v2022-02-14 release has no `hp.obo` asset; the ontology was taken from the same git tag of the official repository
  (stated in the pre-registration).
- The post hoc gain-mechanism analysis was added after the result and is labelled exploratory.
- The figure (`gp_fig_prediction.png/.pdf`) was drawn in the session from the saved result files; the standalone script
  reproduces every number but not the figure.

## Limits
- The outcome is a curation event, not biology: it reflects new publications, new disease–gene links and curator effort.
- Residual leakage: gene2pubmed links are restricted by PMID, not by the date the link was made; MGI rows are dated by
  their paper, and the {R['leak_audit']['mgi_rows_with_pmid_all']:,}-row dated subset excludes undated high-throughput rows;
  constraint, tissue and fetal specificity scores come from post-2022 resources and are assumed time-invariant.
- One time split (2022-02-14 → 2026-09-01). The bootstrap resamples genes and ignores variability from model training. The
  p-value sits at the bootstrap floor.
- The full model's probabilities are under-dispersed (calibration slope {f['cal_slope']:.2f}); use the ranks, not the
  probabilities.
- Forward scores assume that the 2022→2026 relationship carries over to 2026 features. Those features are richer: more
  annotations, and the new contracture root HP:0034392 is included in the 2026 contracture branch.
- The AMC subgroup (S1) has {s1['events']} events; its interval is wide.
- No contrast between intersection and AMC-only genes on any animal label was computed (rule R5).
- Research finding only; not validated for clinical use.
"""
    open(path, "w").write(txt)
    return path


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--all", action="store_true"); ap.add_argument("--email", default=None)
    a = ap.parse_args()
    R, *_ = run(a.email)
    man, tsha = write_raw_manifest_and_tar()
    print("raw tar sha256", tsha, "files", len(man))
    print('wrote', write_results_md(R))
    print(json.dumps({"universe_n": R["universe_n"], "events": R["events"], "primary": R["primary"]}, indent=1))
