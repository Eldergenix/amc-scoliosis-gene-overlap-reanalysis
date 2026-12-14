"""Track A - scoliosis penetrance atlas (prefix pa_).

Reproduces every number of the track from the AMC-SC analysis kit plus two cached GO downloads.

    python pa_analysis.py                     # defaults below, or set PA_KIT / PA_RAW / PA_OUT
    PA_KIT=pa_work/kit PA_RAW=pa_work/raw PA_OUT=pa_out python pa_analysis.py

Inputs (sha256 in pa_preregistration.md): kit/hpo/{genes_to_phenotype.txt, genes_to_disease.txt, hp.obo,
phenotype.hpoa}, kit/patient/all_phenopackets.zip, kit/tables/*.parquet, kit/prior/m0_reference_TABLE1_TO_GO.py,
raw/go-basic.obo, raw/goa_human.gaf.gz (current.geneontology.org).

'Penetrance' = curated fraction k/n of reported patients with scoliosis for a gene-disease (HPO frequency field).
It is conditional on scoliosis having been recorded and comes from selectively reported cohorts. Research use only;
not validated for clinical use.
"""
from __future__ import annotations

import ast
import collections
import gzip
import json
import os
import re
import statistics
import sys
import zipfile

import numpy as np
import pandas as pd
from scipy import optimize, special, stats

SEED = 42
KIT = os.environ.get("PA_KIT", "pa_work/kit")
RAW = os.environ.get("PA_RAW", "pa_work/raw")
OUT = os.environ.get("PA_OUT", "pa_out")

SC_ROOT = "HP:0002650"          # Scoliosis
MW_ROOT = "HP:0001324"          # Muscle weakness (positive control)
PA_ROOT = "HP:0000118"          # Phenotypic abnormality
# HPO frequency classes, ordered from Excluded (0) to Obligate (5)
CLASSES = ["HP:0040285", "HP:0040284", "HP:0040283", "HP:0040282", "HP:0040281", "HP:0040280"]
CLASS_NAME = {"HP:0040285": "Excluded", "HP:0040284": "Very rare", "HP:0040283": "Occasional",
              "HP:0040282": "Frequent", "HP:0040281": "Very frequent", "HP:0040280": "Obligate"}
CLASS_RANK = {c: i for i, c in enumerate(CLASSES)}
PRIMARY_N = 5
MIN_UNIVERSE, MIN_CATS, MIN_MEMBERS = 100, 6, 5
N_PERM = 1000
ORCID_RE = re.compile(r"\d{4}-\d{4}-\d{4}-\d{3}[\dX]")

sys.path.insert(0, KIT)
import amc_kit as K  # noqa: E402  (kit helpers: obo parser, load_genes, design, firth_logistic)


# ----------------------------------------------------------------------------------------------- loading helpers
def table1_to_go(path=None):
    """Read the TABLE1_TO_GO literal from the pipeline's m0.py without importing it."""
    path = path or os.path.join(KIT, "prior/m0_reference_TABLE1_TO_GO.py")
    tree = ast.parse(open(path).read())
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(getattr(t, "id", None) == "TABLE1_TO_GO" for t in node.targets):
            return ast.literal_eval(node.value)
    raise KeyError("TABLE1_TO_GO not found")


def load_hpo():
    desc, alt, names = K.obo(os.path.join(KIT, "hpo/hp.obo"), "HP")
    g2p = pd.read_csv(os.path.join(KIT, "hpo/genes_to_phenotype.txt"), sep="\t", dtype=str)
    g2p["hpo_id"] = g2p.hpo_id.map(lambda x: alt.get(x, x))
    g2p["entrez_id"] = g2p.ncbi_gene_id.astype(str)
    return desc, alt, names, g2p


def gene_map():
    """HGNC-approved genes with Entrez/Ensembl IDs, covariates, specificity and Latypova flags (kit)."""
    g = K.load_genes()
    g["entrez_id"] = g.entrez_id.astype("string")
    return g


def parse_frequency(fq: pd.Series) -> pd.DataFrame:
    fq = fq.fillna("-")
    out = pd.DataFrame(index=fq.index)
    is_kn = fq.str.match(r"^\d+/\d+$")
    is_cls = fq.str.match(r"^HP:\d+$")
    is_pct = fq.str.match(r"^\d+(\.\d+)?%$")
    out["kind"] = np.select([is_kn, is_cls, is_pct, fq == "-"], ["kn", "class", "pct", "none"], "other")
    kn = fq.where(is_kn).str.split("/", expand=True)
    out["k"] = pd.to_numeric(kn[0], errors="coerce") if kn.shape[1] else np.nan
    out["n"] = pd.to_numeric(kn[1], errors="coerce") if kn.shape[1] > 1 else np.nan
    out["freq_class"] = fq.where(is_cls)
    out["pct"] = pd.to_numeric(fq.where(is_pct).str.rstrip("%"), errors="coerce")
    return out


def branch_rows(g2p, terms):
    r = g2p[g2p.hpo_id.isin(terms)].copy()
    return pd.concat([r, parse_frequency(r.frequency)], axis=1)


def class_of_fraction(f):
    """HPO frequency-class boundaries applied to a fraction (half-open intervals)."""
    if pd.isna(f):
        return None
    if f <= 0:
        return "HP:0040285"
    if f < 0.05:
        return "HP:0040284"
    if f < 0.30:
        return "HP:0040283"
    if f < 0.80:
        return "HP:0040282"
    if f < 1.0:
        return "HP:0040281"
    return "HP:0040280"


def select_kn(rows: pd.DataFrame, root: str, rule: str = "root") -> pd.DataFrame:
    """One k/n per (entrez_id, disease_id). rule='root': root-term row, else largest n (ties: larger k, lower ID).
    rule='largest_n': largest n among all branch rows (ties: larger k, lower ID)."""
    kn = rows[rows.kind == "kn"].copy()
    kn["is_root"] = (kn.hpo_id == root).astype(int)
    keys = ["is_root", "n", "k"] if rule == "root" else ["n", "k"]
    kn = kn.sort_values(keys + ["hpo_id"], ascending=[False] * len(keys) + [True], kind="mergesort")
    sel = kn.drop_duplicates(["entrez_id", "disease_id"], keep="first")
    nkn = kn.groupby(["entrez_id", "disease_id"]).size().rename("n_kn_rows")
    return sel.merge(nkn, left_on=["entrez_id", "disease_id"], right_index=True)[
        ["entrez_id", "disease_id", "hpo_id", "k", "n", "n_kn_rows"]].rename(columns={"hpo_id": "kn_term"})


def disease_gene_counts(g2p):
    return g2p.groupby("disease_id").entrez_id.nunique().rename("n_genes_for_disease")


def gene_disease_values(rows: pd.DataFrame, root: str) -> pd.DataFrame:
    """Per (entrez_id, disease_id): ordinal class value (root preferred, else highest), percentage, counts by kind."""
    def per(d):
        cls = d[d.kind == "class"]
        rc = cls[cls.hpo_id == root]
        use = rc if len(rc) else cls
        c = max(use.freq_class, key=lambda x: CLASS_RANK.get(x, -1)) if len(use) else None
        pc = d[d.kind == "pct"]
        rp = pc[pc.hpo_id == root]
        pct = (rp if len(rp) else pc).pct.max() if len(pc) else np.nan
        return pd.Series({"freq_class": c, "pct": pct, "n_rows_branch": len(d),
                          "n_rows_kn": int((d.kind == "kn").sum()), "n_rows_class": int((d.kind == "class").sum()),
                          "n_rows_pct": int((d.kind == "pct").sum()), "n_rows_nofreq": int((d.kind == "none").sum()),
                          "branch_terms": "|".join(sorted(set(d.hpo_id)))})
    return rows.groupby(["entrez_id", "disease_id"]).apply(per, include_groups=False).reset_index()


# ----------------------------------------------------------------------------------------------- phenopackets
def parse_phenopackets(sc_terms, alt):
    z = zipfile.ZipFile(os.path.join(KIT, "patient/all_phenopackets.zip"))
    recs = []
    for name in sorted(n for n in z.namelist() if n.endswith(".json")):
        pp = json.loads(z.read(name))
        genes, dis = set(), None
        for it in pp.get("interpretations", []):
            dg = it.get("diagnosis", {})
            dis = dis or dg.get("disease", {}).get("id")
            for gi in dg.get("genomicInterpretations", []):
                vi = gi.get("variantInterpretation")
                if vi and vi.get("variationDescriptor", {}).get("geneContext"):
                    genes.add(vi["variationDescriptor"]["geneContext"].get("valueId"))
                if gi.get("gene"):
                    genes.add(gi["gene"].get("valueId"))
        if dis is None and pp.get("diseases"):
            dis = pp["diseases"][0].get("term", {}).get("id")
        obs = exc = False
        for f in pp.get("phenotypicFeatures", []):
            t = alt.get(f.get("type", {}).get("id"), f.get("type", {}).get("id"))
            if t in sc_terms:
                if f.get("excluded", False):
                    exc = True
                else:
                    obs = True
        status = "observed" if obs else ("excluded" if exc else "not_recorded")
        md = pp.get("metaData", {})
        pmids = [r["id"] for r in md.get("externalReferences", []) if str(r.get("id", "")).startswith("PMID:")]
        orc = ORCID_RE.findall(str(md.get("createdBy", "")))
        recs.append({"file": name, "n_genes": len(genes), "hgnc_id": next(iter(genes)) if len(genes) == 1 else None,
                     "disease_id": dis, "status": status, "pmid": pmids[0] if pmids else None,
                     "creator_orcid": orc[0] if orc else None})
    return pd.DataFrame(recs)


def phenopacket_counts(pp: pd.DataFrame, keys):
    d = pp[pp.hgnc_id.notna()]
    c = pd.crosstab([d[k] for k in keys], d.status).reindex(columns=["observed", "excluded", "not_recorded"],
                                                              fill_value=0)
    c.columns = ["pp_scol_observed", "pp_scol_excluded", "pp_scol_not_recorded"]
    c["pp_individuals"] = c.sum(axis=1)
    c["pp_n_pmids"] = d.groupby(keys).pmid.nunique()
    return c.reset_index()


# ----------------------------------------------------------------------------------------------- GO categories
def parse_go_obo(path):
    names, parents, children = {}, collections.defaultdict(set), collections.defaultdict(set)
    version, block, in_term = None, {}, False

    def flush():
        if block.get("id") and not block.get("obsolete"):
            names[block["id"]] = block.get("name", "")
            for p in block.get("parents", ()):
                parents[block["id"]].add(p)
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("data-version:"):
                version = line.split(":", 1)[1].strip()
            if line.startswith("["):
                if in_term:
                    flush()
                in_term, block = line == "[Term]", {"parents": set()}
                continue
            if not in_term or ": " not in line:
                continue
            k, v = line.split(": ", 1)
            if k == "id":
                block["id"] = v
            elif k == "name":
                block["name"] = v
            elif k == "is_obsolete" and v == "true":
                block["obsolete"] = True
            elif k == "is_a":
                block["parents"].add(v.split(" ! ")[0].strip())
            elif k == "relationship" and v.startswith("part_of "):
                block["parents"].add(v.split()[1])
        if in_term:
            flush()
    for c, ps in parents.items():
        for p in ps:
            children[p].add(c)
    return names, children, version


def descendants(children, root):
    out, st = {root}, [root]
    while st:
        for c in children.get(st.pop(), ()):
            if c not in out:
                out.add(c)
                st.append(c)
    return out


def go_direct(gaf_path, hgnc: pd.DataFrame, valid_terms, drop_iea=False):
    """Direct GO annotations per HGNC ID; UniProtKB accession -> HGNC only (no symbol fallback); NOT rows dropped."""
    uni = {}
    for hid, u in zip(hgnc.hgnc_id, hgnc.uniprot_ids.fillna("")):
        for acc in u.split("|"):
            if acc:
                uni.setdefault(acc, hid)
    direct = collections.defaultdict(set)
    stats_ = collections.Counter()
    with gzip.open(gaf_path, "rt") as fh:
        for line in fh:
            if line.startswith("!"):
                continue
            f = line.rstrip("\n").split("\t")
            if "NOT" in f[3]:
                stats_["not_rows"] += 1
                continue
            if drop_iea and f[6] == "IEA":
                stats_["iea_rows_dropped"] += 1
                continue
            stats_["rows_used"] += 1
            hid = uni.get(f[1]) if f[0] == "UniProtKB" else None
            if hid is None:
                stats_["rows_unmapped"] += 1
                continue
            if f[4] in valid_terms:
                direct[hid].add(f[4])
            else:
                stats_["rows_obsolete_or_unknown_term"] += 1
    return direct, dict(stats_)


def go_categories(direct, children, cats):
    desc = {c: set().union(*(descendants(children, t) for t in terms)) for c, terms in cats.items()}
    rows = [{"hgnc_id": h, **{c: int(bool(ts & desc[c])) for c in cats}} for h, ts in direct.items() if ts]
    return pd.DataFrame(rows)


# ----------------------------------------------------------------------------------------------- beta-binomial
def _bb_parts(params, X, k, n):
    p = X.shape[1]
    b, ls = params[:p], params[p]
    s = np.exp(ls)
    mu = np.clip(special.expit(X @ b), 1e-12, 1 - 1e-12)
    a, bb = mu * s, (1 - mu) * s
    return b, s, mu, a, bb


def bb_loglik(params, X, k, n):
    _, _, _, a, bb = _bb_parts(params, X, k, n)
    lc = special.gammaln(n + 1) - special.gammaln(k + 1) - special.gammaln(n - k + 1)
    return float(np.sum(lc + special.betaln(k + a, n - k + bb) - special.betaln(a, bb)))


def bb_grad(params, X, k, n):
    b, s, mu, a, bb = _bb_parts(params, X, k, n)
    da = special.digamma(k + a) - special.digamma(n + s) - special.digamma(a) + special.digamma(s)
    db = special.digamma(n - k + bb) - special.digamma(n + s) - special.digamma(bb) + special.digamma(s)
    w = s * mu * (1 - mu)
    gb = X.T @ ((da - db) * w)
    gls = np.sum(da * a + db * bb)
    return np.concatenate([gb, [gls]])


def num_hessian(fun_grad, x, eps=1e-5):
    m = len(x)
    H = np.zeros((m, m))
    for i in range(m):
        e = np.zeros(m)
        e[i] = eps
        H[:, i] = (fun_grad(x + e) - fun_grad(x - e)) / (2 * eps)
    return (H + H.T) / 2


def fit_bb(X, k, n, ls_starts=(0.0, 1.0, 2.0, 3.0, 5.0), names=None, want_se=True):
    """ML beta-binomial regression; mean logit-linear in X (include a constant column), common precision s.
    Returns loglik, coefficients, Wald SEs, rho = 1/(1+s) (intra-class correlation), convergence flag."""
    X, k, n = np.asarray(X, float), np.asarray(k, float), np.asarray(n, float)
    p = X.shape[1]
    pool = np.clip(k.sum() / n.sum(), 1e-3, 1 - 1e-3)
    best = None
    for ls0 in ls_starts:
        x0 = np.zeros(p + 1)
        x0[0] = special.logit(pool)
        x0[p] = ls0
        r = optimize.minimize(lambda x: -bb_loglik(x, X, k, n), x0, jac=lambda x: -bb_grad(x, X, k, n),
                              method="L-BFGS-B", bounds=[(-30, 30)] * p + [(-8, 15)],
                              options={"maxiter": 10000, "gtol": 1e-9, "ftol": 1e-14})
        if best is None or r.fun < best.fun - 1e-10:
            best = r
    g = bb_grad(best.x, X, k, n)
    on_bound = best.x[p] >= 15 - 1e-6 or best.x[p] <= -8 + 1e-6
    free = np.r_[np.ones(p, bool), [not on_bound]]
    conv = bool(best.success or np.max(np.abs(g[free])) < 1e-4)
    se = np.full(p + 1, np.nan)
    if want_se:
        H = -num_hessian(lambda x: bb_grad(x, X, k, n), best.x)
        Hf = H[np.ix_(free, free)]
        try:
            cov = np.linalg.inv(Hf)
            se[free] = np.sqrt(np.clip(np.diag(cov), 0, None))
        except np.linalg.LinAlgError:
            conv = False
    return {"loglik": -float(best.fun), "params": best.x, "se": se, "names": names or [f"x{i}" for i in range(p)],
            "rho": float(1 / (1 + np.exp(best.x[p]))), "converged": conv, "rho_on_bound": bool(on_bound),
            "max_abs_grad": float(np.max(np.abs(g[free])))}


def lrt(full, null, df):
    chi = max(0.0, 2 * (full["loglik"] - null["loglik"]))
    return chi, float(stats.chi2.sf(chi, df)) if df > 0 else np.nan


def bb_marginal(k, n):
    """Intercept-only beta-binomial: mean penetrance with 95% Wald interval on the logit scale."""
    f = fit_bb(np.ones((len(k), 1)), k, n)
    b, se = f["params"][0], f["se"][0]
    return {"mean": float(special.expit(b)), "ci_low": float(special.expit(b - 1.96 * se)),
            "ci_high": float(special.expit(b + 1.96 * se)), "rho": f["rho"], "converged": f["converged"]}


def beta_prior(k, n):
    """ML Beta(a, b) prior for empirical-Bayes shrinkage (intercept-only beta-binomial)."""
    f = fit_bb(np.ones((len(k), 1)), k, n, want_se=False)
    mu, s = special.expit(f["params"][0]), np.exp(f["params"][1])
    return float(mu * s), float((1 - mu) * s), f


def eb_posterior(k, n, a, b):
    k, n = np.asarray(k, float), np.asarray(n, float)
    A, B = a + k, b + n - k
    return A / (A + B), stats.beta.ppf(0.025, A, B), stats.beta.ppf(0.975, A, B)


# ----------------------------------------------------------------------------------------------- binomial GLMM
def glmm_loglik(params, Xg, gidx, k, n, nq=25):
    """Binomial GLMM, logit link, normal gene random intercept; adaptive Gauss-Hermite quadrature per gene.
    Xg: gene-level design (G x p); gidx: gene index of each row; k, n: row counts."""
    p = Xg.shape[1]
    b, sig = params[:p], np.exp(params[p])
    G = Xg.shape[0]
    eta_g = Xg @ b
    u = np.zeros(G)
    for _ in range(60):
        m = special.expit(eta_g[gidx] + sig * u[gidx])
        g1 = np.bincount(gidx, sig * (k - n * m), minlength=G) - u
        h2 = -np.bincount(gidx, sig ** 2 * n * m * (1 - m), minlength=G) - 1.0
        step = g1 / h2
        u = u - step
        if np.max(np.abs(step)) < 1e-10:
            break
    sd = 1 / np.sqrt(-h2)
    t, w = np.polynomial.hermite.hermgauss(nq)
    uq = u[:, None] + np.sqrt(2) * sd[:, None] * t[None, :]                       # G x nq
    e = eta_g[gidx][:, None] + sig * uq[gidx]                                     # rows x nq
    lb = k[:, None] * special.log_expit(e) + (n - k)[:, None] * special.log_expit(-e)
    h = np.zeros((G, nq))
    np.add.at(h, gidx, lb)
    h = h - uq ** 2 / 2
    lg = special.logsumexp(h + t[None, :] ** 2 + np.log(w)[None, :], axis=1) + np.log(np.sqrt(2) * sd) \
        - 0.5 * np.log(2 * np.pi)
    lc = special.gammaln(n + 1) - special.gammaln(k + 1) - special.gammaln(n - k + 1)
    return float(lg.sum() + lc.sum())


def fit_glmm(Xg, gidx, k, n, ls_starts=(-1.0, 0.0, 0.7)):
    Xg, k, n = np.asarray(Xg, float), np.asarray(k, float), np.asarray(n, float)
    p = Xg.shape[1]
    best = None
    for ls0 in ls_starts:
        x0 = np.zeros(p + 1)
        x0[0] = special.logit(np.clip(k.sum() / n.sum(), 1e-3, 1 - 1e-3))
        x0[p] = ls0
        r = optimize.minimize(lambda x: -glmm_loglik(x, Xg, gidx, k, n), x0, method="L-BFGS-B",
                              bounds=[(-30, 30)] * p + [(-6, 3)], options={"maxiter": 5000})
        if best is None or r.fun < best.fun - 1e-10:
            best = r
    return {"loglik": -float(best.fun), "params": best.x, "sigma": float(np.exp(best.x[p])),
            "converged": bool(best.success)}


# ----------------------------------------------------------------------------------------------- universe assembly
def assemble(sel, dgc, genes, n_min=PRIMARY_N, single_gene=True):
    """Gene-disease rows passing the inclusion rules, joined to HGNC IDs via Entrez (protein-coding genes only)."""
    d = sel.merge(dgc, left_on="disease_id", right_index=True, how="left")
    d = d[d.n >= n_min]
    if single_gene:
        d = d[d.n_genes_for_disease == 1]
    gm = genes.loc[genes.locus_group == "protein-coding gene", ["hgnc_id", "entrez_id"]].dropna()
    gm = gm.astype({"entrez_id": str})
    return d.merge(gm, on="entrez_id", how="inner")


def pool_gene(d):
    return d.groupby("hgnc_id").agg(k=("k", "sum"), n=("n", "sum"), n_diseases=("disease_id", "nunique")).reset_index()


def retain_categories(U, cats):
    """Drop categories with < MIN_MEMBERS members or non-members; merge identical indicator vectors."""
    kept, log, seen = [], [], {}
    for c in cats:
        m = int(U[c].sum())
        if m < MIN_MEMBERS or len(U) - m < MIN_MEMBERS:
            log.append((c, m, "dropped (<5 members or non-members)"))
            continue
        key = tuple(U[c].to_numpy())
        if key in seen:
            log.append((c, m, f"merged with {seen[key]} (identical vector)"))
            continue
        seen[key] = c
        kept.append(c)
        log.append((c, m, "retained"))
    return kept, log


def omnibus(U, cats, k="k", n="n"):
    kept, log = retain_categories(U, cats)
    res = {"n_genes": int(len(U)), "events_k": int(U[k].sum()), "patients_n": int(U[n].sum()),
           "kept": kept, "category_log": log, "df": len(kept)}
    if len(U) < MIN_UNIVERSE or len(kept) < MIN_CATS:
        res.update(verdict="not assessable", chi2=np.nan, p=np.nan)
        return res
    X0 = np.ones((len(U), 1))
    X1 = np.column_stack([X0, U[kept].to_numpy(float)])
    f0 = fit_bb(X0, U[k], U[n], names=["const"])
    f1 = fit_bb(X1, U[k], U[n], names=["const"] + kept)
    chi, p = lrt(f1, f0, len(kept))
    ok = f0["converged"] and f1["converged"] and f1["loglik"] >= f0["loglik"] - 1e-6
    res.update(null=f0, full=f1, chi2=chi, p=p,
               verdict=("not assessable" if not ok else ("supported" if p < 0.05 else "not supported")))
    return res


def permutation_control(U, kept, n_perm=N_PERM, seed=SEED):
    rng = np.random.default_rng(seed)
    X0 = np.ones((len(U), 1))
    f0 = fit_bb(X0, U.k, U.n, want_se=False)
    C = U[kept].to_numpy(float)
    ps = []
    for _ in range(n_perm):
        Cp = C[rng.permutation(len(U))]
        f1 = fit_bb(np.column_stack([X0, Cp]), U.k, U.n, ls_starts=(f0["params"][1],), want_se=False)
        ps.append(lrt(f1, f0, len(kept))[1])
    return np.array(ps)


def single_predictor(U, xcol, covs=(), k="k", n="n"):
    """Beta-binomial LRT (df 1) for one predictor, optional covariates; returns OR per unit with Wald CI."""
    X0 = np.column_stack([np.ones(len(U))] + [U[c].to_numpy(float) for c in covs])
    X1 = np.column_stack([X0, U[xcol].to_numpy(float)])
    f0 = fit_bb(X0, U[k], U[n])
    f1 = fit_bb(X1, U[k], U[n])
    chi, p = lrt(f1, f0, 1)
    j = X1.shape[1] - 1
    b, se = f1["params"][j], f1["se"][j]
    p_one = p / 2 if b > 0 else 1 - p / 2
    return {"n_genes": int(len(U)), "events_k": int(U[k].sum()), "patients_n": int(U[n].sum()),
            "estimate": float(np.exp(b)), "ci_low": float(np.exp(b - 1.96 * se)), "ci_high": float(np.exp(b + 1.96 * se)),
            "chi2": chi, "p": p, "p_one_sided_gt1": p_one, "converged": f0["converged"] and f1["converged"],
            "rho": f1["rho"]}


def ordinal_lrt(y_codes, X):
    from statsmodels.miscmodels.ordinal_model import OrderedModel
    y = pd.Series(y_codes)
    levels = sorted(y.unique())
    yc = pd.Categorical(y.map({v: i for i, v in enumerate(levels)}), categories=range(len(levels)), ordered=True)
    cnt = pd.Series(yc).value_counts().to_numpy()
    ll0 = float(np.sum(cnt * np.log(cnt / cnt.sum())))
    m = OrderedModel(yc, X, distr="logit").fit(method="bfgs", disp=False, maxiter=5000)
    chi = max(0.0, 2 * (m.llf - ll0))
    return {"n_genes": int(len(y)), "levels": [CLASS_NAME[CLASSES[v]] for v in levels], "chi2": float(chi),
            "df": X.shape[1], "p": float(stats.chi2.sf(chi, X.shape[1])), "converged": bool(m.mle_retvals["converged"])}


def zcol(v):
    v = pd.Series(v, dtype=float)
    return (v - v.mean()) / v.std(ddof=0)


# ----------------------------------------------------------------------------------------------- main pipeline
def build_outcomes(root, desc, alt, g2p):
    terms = desc(root)
    rows = branch_rows(g2p, terms)
    return terms, rows


def build_atlas(genes, g2p, sc_rows, sel, dgc, pp, hpoa_refs):
    """Gene-disease and gene tables. Join keys: Entrez (HPO) -> HGNC (kit), HGNC (phenopackets)."""
    em = genes[["hgnc_id", "entrez_id", "symbol", "locus_group", "in_A", "in_S"]].dropna(subset=["entrez_id"])
    em = em.astype({"entrez_id": str})
    vals = gene_disease_values(sc_rows, SC_ROOT)
    gd = vals.merge(sel, on=["entrez_id", "disease_id"], how="left").merge(dgc, left_on="disease_id",
                                                                           right_index=True, how="left")
    gd = gd.merge(em[["hgnc_id", "entrez_id"]], on="entrez_id", how="left")
    gd["raw_freq"] = gd.k / gd.n
    a, b, _ = beta_prior(gd.dropna(subset=["k"]).k, gd.dropna(subset=["k"]).n)
    m, lo, hi = eb_posterior(gd.k.fillna(0), gd.n.fillna(0), a, b)
    has = gd.k.notna()
    gd["eb_mean"], gd["eb_ci_low"], gd["eb_ci_high"] = np.where(has, m, np.nan), np.where(has, lo, np.nan), \
        np.where(has, hi, np.nan)
    gd["freq_class_name"] = gd.freq_class.map(CLASS_NAME)
    gd["kn_as_class_name"] = gd.raw_freq.map(class_of_fraction).map(CLASS_NAME)
    gd["primary_eligible_row"] = has & (gd.n >= PRIMARY_N) & (gd.n_genes_for_disease == 1)
    # phenopacket side, gene-disease level
    ppc = phenopacket_counts(pp, ["hgnc_id", "disease_id"])
    gd = gd.merge(ppc, on=["hgnc_id", "disease_id"], how="outer")
    gd["in_hpo_scoliosis_branch"] = gd.n_rows_branch.notna()
    gd["primary_eligible_row"] = gd.primary_eligible_row.astype("boolean").fillna(False).astype(bool)
    for c in ["pp_scol_observed", "pp_scol_excluded", "pp_scol_not_recorded", "pp_individuals", "pp_n_pmids"]:
        gd[c] = gd[c].fillna(0).astype(int)
    # entrez for phenopacket-only rows
    gd["entrez_id"] = gd.entrez_id.fillna(gd.hgnc_id.map(dict(zip(em.hgnc_id, em.entrez_id))))
    # same-publication flag
    pmids_gene = pp[pp.hgnc_id.notna()].groupby("hgnc_id").pmid.apply(set).to_dict()
    orc_gd = pp[pp.hgnc_id.notna()].groupby(["hgnc_id", "disease_id"]).creator_orcid.apply(
        lambda s: set(x for x in s if x)).to_dict()
    flags, shared = [], []
    for r in gd.itertuples():
        hp = bool(r.in_hpo_scoliosis_branch)
        ref = hpoa_refs.get(r.disease_id, {"pmids": set(), "orcids": set()})
        sp = ref["pmids"] & pmids_gene.get(r.hgnc_id, set()) if hp else set()
        if hp and sp:
            f = "pmid_shared"
        elif hp and ref["orcids"] & orc_gd.get((r.hgnc_id, r.disease_id), set()):
            f = "probable_same_curation"
        elif hp and r.pp_individuals > 0:
            f = "disease_in_both"
        elif hp:
            f = "hpo_only"
        else:
            f = "phenopacket_only"
        flags.append(f)
        shared.append(";".join(sorted(sp)))
    gd["source_overlap_flag"], gd["shared_pmids"] = flags, shared
    gd = gd.merge(em[["hgnc_id", "symbol", "locus_group", "in_A", "in_S"]], on="hgnc_id", how="left")
    cols = ["hgnc_id", "entrez_id", "symbol", "locus_group", "disease_id", "in_A", "in_S", "n_genes_for_disease",
            "branch_terms", "n_rows_branch", "n_rows_kn", "n_rows_class", "n_rows_pct", "n_rows_nofreq", "kn_term",
            "k", "n", "raw_freq", "eb_mean", "eb_ci_low", "eb_ci_high", "kn_as_class_name", "freq_class",
            "freq_class_name", "pct", "primary_eligible_row", "in_hpo_scoliosis_branch", "pp_individuals",
            "pp_scol_observed", "pp_scol_excluded", "pp_scol_not_recorded", "pp_n_pmids", "source_overlap_flag",
            "shared_pmids"]
    gd = gd[cols].sort_values(["hgnc_id", "disease_id"], na_position="last").reset_index(drop=True)
    return gd, (a, b)


def gene_level(gd, genes, pp):
    em = genes[["hgnc_id", "entrez_id", "symbol", "locus_group", "in_A", "in_S"]]
    key = gd.hgnc_id.fillna("ENTREZ:" + gd.entrez_id.astype(str))
    g = gd.assign(key=key)
    kn = g[g.k.notna()]
    agg = pd.DataFrame({"n_diseases_scoliosis_branch": g[g.in_hpo_scoliosis_branch].groupby("key").disease_id.nunique(),
                        "n_diseases_kn": kn.groupby("key").disease_id.nunique(),
                        "k_sum": kn.groupby("key").k.sum(), "n_sum": kn.groupby("key").n.sum()})
    pe = g[g.primary_eligible_row.astype(bool)]
    agg["k_primary"] = pe.groupby("key").k.sum()
    agg["n_primary"] = pe.groupby("key").n.sum()
    agg["n_diseases_primary"] = pe.groupby("key").disease_id.nunique()
    agg["any_multi_gene_disease_kn"] = kn.groupby("key").n_genes_for_disease.max().gt(1)
    cls = g[g.freq_class.notna()]
    for c in reversed(CLASSES):
        agg[f"n_dis_class_{CLASS_NAME[c].replace(' ', '_').lower()}"] = cls[cls.freq_class == c].groupby("key").size()
    agg["n_dis_pct"] = g[g.pct.notna()].groupby("key").size()
    agg["n_dis_nofreq_only"] = g[(g.n_rows_branch > 0) & (g.n_rows_branch == g.n_rows_nofreq)].groupby("key").size()
    # gene-level ordinal (S5 scale, all values): lower median class over gene-disease values
    agg["ordinal_class_lower_median"] = g.assign(v=g.apply(ordinal_value, axis=1)).dropna(subset=["v"]).groupby(
        "key").v.apply(lambda s: CLASS_NAME[CLASSES[int(statistics.median_low(sorted(s)))]])
    ppg = phenopacket_counts(pp, ["hgnc_id"]).set_index("hgnc_id")
    out = agg.join(ppg, how="outer")
    out.index.name = "key"
    out = out.reset_index()
    for c in [c for c in out.columns if c.startswith(("n_dis", "pp_"))] + ["k_sum", "n_sum"]:
        if c in ("k_sum", "n_sum"):
            continue
        out[c] = out[c].fillna(0).astype(int)
    out["hgnc_id"] = out.key.where(out.key.str.startswith("HGNC:"))
    out["entrez_id"] = out.key.str.replace("ENTREZ:", "").where(out.key.str.startswith("ENTREZ:"))
    out = out.drop(columns="key").merge(em.rename(columns={"entrez_id": "entrez_hgnc"}), on="hgnc_id", how="left")
    out["entrez_id"] = out.entrez_id.fillna(out.entrez_hgnc)
    out = out.drop(columns="entrez_hgnc")
    out["n_diseases_scoliosis_branch"] = out.n_diseases_scoliosis_branch.fillna(0).astype(int)
    out["n_diseases_kn"] = out.n_diseases_kn.fillna(0).astype(int)
    out["raw_freq"] = out.k_sum / out.n_sum
    out["raw_freq_primary"] = out.k_primary / out.n_primary
    out["pp_scol_fraction_recorded"] = out.pp_scol_observed / (out.pp_scol_observed + out.pp_scol_excluded)
    # gene-level overlap flag: strongest gene-disease flag
    order = ["pmid_shared", "probable_same_curation", "disease_in_both", "hpo_only", "phenopacket_only"]
    rank = {f: i for i, f in enumerate(order)}
    gf = g.groupby("key").source_overlap_flag.apply(lambda s: min(s, key=rank.get))
    out["source_overlap_flag"] = out.hgnc_id.fillna("ENTREZ:" + out.entrez_id.astype(str)).map(gf)
    return out


def ordinal_value(r):
    """Gene-disease value on the HPO class scale: k/n converted; else class as given; else percentage converted."""
    if pd.notna(r.get("k")):
        return CLASS_RANK[class_of_fraction(r["k"] / r["n"])]
    if isinstance(r.get("freq_class"), str) and r["freq_class"] in CLASS_RANK:
        return CLASS_RANK[r["freq_class"]]
    if pd.notna(r.get("pct")):
        return CLASS_RANK[class_of_fraction(r["pct"] / 100)]
    return np.nan


def hpoa_references(terms, alt):
    h = pd.read_csv(os.path.join(KIT, "hpo/phenotype.hpoa"), sep="\t", comment="#", dtype=str)
    h["hpo_id"] = h.hpo_id.map(lambda x: alt.get(x, x))
    h = h[h.hpo_id.isin(terms)]
    out = {}
    for dis, d in h.groupby("database_id"):
        pm = set(x for r in d.reference.fillna("") for x in r.split(";") if x.startswith("PMID:"))
        oc = set(x for r in d.biocuration.fillna("") for x in ORCID_RE.findall(r))
        out[dis] = {"pmids": pm, "orcids": oc}
    return out, h


def rows_out(rows, analysis, role, res=None, **kw):
    rows.append({"analysis": analysis, "role": role, **kw})


def main():
    os.makedirs(OUT, exist_ok=True)
    R = []                                      # long results table
    desc, alt, names, g2p = load_hpo()
    genes = gene_map()
    hg = pd.read_csv(os.path.join(KIT, "hgnc/hgnc_complete_set.txt"), sep="\t", dtype=str, low_memory=False)
    hg = hg[hg.status == "Approved"]
    sc_terms, sc_rows = build_outcomes(SC_ROOT, desc, alt, g2p)
    dgc = disease_gene_counts(g2p)
    sel = select_kn(sc_rows, SC_ROOT, "root")
    sel_alt = select_kn(sc_rows, SC_ROOT, "largest_n")
    pp = parse_phenopackets(sc_terms, alt)
    refs, hpoa_sc = hpoa_references(sc_terms, alt)

    # ------------------------------------------------ A1 atlas
    gd, (a_gd, b_gd) = build_atlas(genes, g2p, sc_rows, sel, dgc, pp, refs)
    gl = gene_level(gd, genes, pp)
    has = gl.k_sum.notna()
    a_g, b_g, _ = beta_prior(gl.loc[has, "k_sum"], gl.loc[has, "n_sum"])
    m, lo, hi = eb_posterior(gl.k_sum.fillna(0), gl.n_sum.fillna(0), a_g, b_g)
    gl["eb_mean"], gl["eb_ci_low"], gl["eb_ci_high"] = [np.where(has, v, np.nan) for v in (m, lo, hi)]
    gcols = ["hgnc_id", "entrez_id", "symbol", "locus_group", "in_A", "in_S", "n_diseases_scoliosis_branch",
             "n_diseases_kn", "k_sum", "n_sum", "raw_freq", "eb_mean", "eb_ci_low", "eb_ci_high",
             "n_diseases_primary", "k_primary", "n_primary", "raw_freq_primary", "any_multi_gene_disease_kn"] + \
        [c for c in gl.columns if c.startswith("n_dis_")] + \
        ["ordinal_class_lower_median", "pp_individuals", "pp_scol_observed", "pp_scol_excluded",
         "pp_scol_not_recorded", "pp_n_pmids", "pp_scol_fraction_recorded", "source_overlap_flag"]
    gl = gl[gcols].sort_values(["hgnc_id", "entrez_id"], na_position="last").reset_index(drop=True)
    gd.to_csv(os.path.join(OUT, "pa_scoliosis_penetrance_atlas_gene_disease.csv"), index=False)
    gl.to_csv(os.path.join(OUT, "pa_scoliosis_penetrance_atlas_gene.csv"), index=False)
    rows_out(R, "atlas", "eb_prior", term="gene-disease prior Beta(a,b)", estimate=a_gd, ci_low=b_gd,
             note="estimate=a, ci_low column holds b; prior mean a/(a+b)=%.4f" % (a_gd / (a_gd + b_gd)))
    rows_out(R, "atlas", "eb_prior", term="gene prior Beta(a,b)", estimate=a_g, ci_low=b_g,
             note="estimate=a, ci_low column holds b; prior mean a/(a+b)=%.4f" % (a_g / (a_g + b_g)))
    cnt = {"branch_rows": len(sc_rows), "branch_genes": sc_rows.entrez_id.nunique(),
           "kn_rows": int((sc_rows.kind == "kn").sum()), "kn_gene_disease": len(sel),
           "kn_genes": sel.entrez_id.nunique(), "atlas_gene_disease_rows": len(gd), "atlas_gene_rows": len(gl),
           "atlas_genes_with_kn": int(has.sum()), "pp_files": len(pp), "pp_with_one_gene": int(pp.hgnc_id.notna().sum()),
           "pp_genes": int(pp.hgnc_id.nunique()), "kn_entrez_without_hgnc": int(gd[gd.k.notna() & gd.hgnc_id.isna()].entrez_id.nunique())}
    for c, v in sc_rows.kind.value_counts().items():
        cnt[f"branch_rows_kind_{c}"] = int(v)
    for f, v in gd.source_overlap_flag.value_counts().items():
        cnt[f"gd_flag_{f}"] = int(v)
    kn_gd = gd[gd.k.notna()]
    for f, v in kn_gd.source_overlap_flag.value_counts().items():
        cnt[f"gd_kn_flag_{f}"] = int(v)
    for f, v in gl[gl.k_sum.notna()].source_overlap_flag.value_counts().items():
        cnt[f"gene_kn_flag_{f}"] = int(v)
    both = gl[(gl.n_primary >= 1) & ((gl.pp_scol_observed + gl.pp_scol_excluded) >= 5)]
    cnt["genes_primary_and_pp_recorded_ge5"] = len(both)
    if len(both) >= 5:
        rs = stats.spearmanr(both.raw_freq_primary, both.pp_scol_fraction_recorded)
        rows_out(R, "atlas", "source_agreement", term="Spearman HPO primary freq vs phenopacket recorded fraction",
                 estimate=float(rs.statistic), p=float(rs.pvalue), n_genes=len(both))
        for fl in ["pmid_shared", "probable_same_curation", "disease_in_both", "hpo_only"]:
            bb_ = both[both.source_overlap_flag == fl]
            if len(bb_) >= 5:
                r2 = stats.spearmanr(bb_.raw_freq_primary, bb_.pp_scol_fraction_recorded)
                rows_out(R, "atlas", "source_agreement", term=f"Spearman, gene flag {fl}",
                         estimate=float(r2.statistic), p=float(r2.pvalue), n_genes=len(bb_))
    for kk, v in cnt.items():
        rows_out(R, "atlas", "count", term=kk, estimate=v)

    # ------------------------------------------------ GO categories
    cats = table1_to_go()
    go_names, children, go_ver = parse_go_obo(os.path.join(RAW, "go-basic.obo"))
    direct, gstat = go_direct(os.path.join(RAW, "goa_human.gaf.gz"), hg, set(go_names))
    gocat = go_categories(direct, children, cats)
    direct9, gstat9 = go_direct(os.path.join(RAW, "goa_human.gaf.gz"), hg, set(go_names), drop_iea=True)
    gocat9 = go_categories(direct9, children, cats)
    rows_out(R, "go", "count", term="go_version", note=go_ver)
    for kk, v in gstat.items():
        rows_out(R, "go", "count", term=kk, estimate=v)
    rows_out(R, "go", "count", term="genes_with_propagated_go", estimate=len(gocat))
    rows_out(R, "go", "count", term="genes_with_propagated_go_nonIEA", estimate=len(gocat9))
    catl = list(cats)

    # ------------------------------------------------ primary
    D = assemble(sel, dgc, genes)
    Ug_noGO = pool_gene(D)
    Ug = Ug_noGO.merge(gocat, on="hgnc_id", how="inner")
    rows_out(R, "primary", "count", term="eligible_gene_disease_rows", estimate=len(D))
    rows_out(R, "primary", "count", term="genes_before_GO_requirement", estimate=len(Ug_noGO))
    rows_out(R, "primary", "count", term="genes_without_GO_excluded", estimate=len(Ug_noGO) - len(Ug))
    P = omnibus(Ug, catl)
    rows_out(R, "primary", "primary", term="omnibus LRT, 11 TABLE1_TO_GO categories", estimate=P["chi2"],
             p=P["p"], df=P["df"], n_genes=P["n_genes"], events_k=P["events_k"], patients_n=P["patients_n"],
             verdict=P["verdict"], note="effect = LRT chi-square; two-sided; alpha 0.05")
    for c, mcount, st in P["category_log"]:
        rows_out(R, "primary", "category_retention", term=c, estimate=mcount, note=st)
    if "full" in P:
        f1 = P["full"]
        rows_out(R, "primary", "model", term="rho (intra-class correlation), full model", estimate=f1["rho"])
        rows_out(R, "primary", "model", term="rho, null model", estimate=P["null"]["rho"])
        rows_out(R, "primary", "model", term="loglik null / full", estimate=P["null"]["loglik"],
                 ci_low=f1["loglik"])
        for j, c in enumerate(f1["names"]):
            if c == "const":
                continue
            b, se = f1["params"][j], f1["se"][j]
            sub = Ug[Ug[c] == 1]
            mg = bb_marginal(sub.k, sub.n)
            rows_out(R, "primary", "category_or", term=c, estimate=float(np.exp(b)), ci_low=float(np.exp(b - 1.96 * se)),
                     ci_high=float(np.exp(b + 1.96 * se)), p=float(2 * stats.norm.sf(abs(b / se))),
                     n_genes=int(len(sub)), note="OR conditional on other categories; Wald")
            rows_out(R, "primary", "category_marginal", term=c, estimate=mg["mean"], ci_low=mg["ci_low"],
                     ci_high=mg["ci_high"], n_genes=int(len(sub)), events_k=int(sub.k.sum()),
                     patients_n=int(sub.n.sum()), note=f"intercept-only beta-binomial in members; rho={mg['rho']:.3f}")
        mg = bb_marginal(Ug.k, Ug.n)
        rows_out(R, "primary", "category_marginal", term="ALL genes in universe", estimate=mg["mean"],
                 ci_low=mg["ci_low"], ci_high=mg["ci_high"], n_genes=len(Ug), events_k=int(Ug.k.sum()),
                 patients_n=int(Ug.n.sum()))
    Ug.to_csv(os.path.join(OUT, "pa_primary_universe.csv"), index=False)

    # ------------------------------------------------ controls
    if P["verdict"] != "not assessable":
        perm = permutation_control(Ug, P["kept"])
        pd.DataFrame({"perm": np.arange(len(perm)), "p": perm}).to_csv(os.path.join(OUT, "pa_permutation_pvalues.csv"),
                                                                       index=False)
        rows_out(R, "control", "calibration", term="fraction permuted p < 0.05", estimate=float(np.mean(perm < 0.05)),
                 n_genes=len(Ug), note=f"{len(perm)} permutations of category rows, seed {SEED}")
        rows_out(R, "control", "calibration", term="permutation p of observed chi2",
                 estimate=float((1 + np.sum(perm <= P["p"])) / (1 + len(perm))))
    mw_terms, mw_rows = build_outcomes(MW_ROOT, desc, alt, g2p)
    mw_sel = select_kn(mw_rows, MW_ROOT, "root")
    Umw = pool_gene(assemble(mw_sel, dgc, genes)).merge(gocat, on="hgnc_id", how="inner")
    pc = single_predictor(Umw, "Structural")
    rows_out(R, "control", "positive", term="muscle weakness ~ Structural (GO:0043292), OR", estimate=pc["estimate"],
             ci_low=pc["ci_low"], ci_high=pc["ci_high"], p=pc["p_one_sided_gt1"], n_genes=pc["n_genes"],
             events_k=pc["events_k"], patients_n=pc["patients_n"], note="one-sided p (OR>1); expected OR>1")
    Pmw = omnibus(Umw, catl)
    rows_out(R, "control", "positive", term="muscle weakness omnibus LRT", estimate=Pmw["chi2"], p=Pmw["p"],
             df=Pmw["df"], n_genes=Pmw["n_genes"], verdict=Pmw["verdict"], note="expected heterogeneity")

    # ------------------------------------------------ A2 bias diagnostics
    allkn = gd[gd.k.notna()].copy()
    rs = stats.spearmanr(allkn.n, allkn.raw_freq)
    rows_out(R, "bias", "D1_small_study", term="Spearman n vs k/n (gene-disease, n>=1)", estimate=float(rs.statistic),
             p=float(rs.pvalue), n_genes=len(allkn))
    bins = pd.cut(allkn.n, [0, 1, 4, 9, 19, np.inf], labels=["1", "2-4", "5-9", "10-19", ">=20"])
    for lab, d in allkn.groupby(bins, observed=True):
        rows_out(R, "bias", "D1_stratum", term=f"n {lab}", estimate=float(d.raw_freq.median()),
                 ci_low=float(d.raw_freq.quantile(0.25)), ci_high=float(d.raw_freq.quantile(0.75)),
                 n_genes=len(d), events_k=int(d.k.sum()), patients_n=int(d.n.sum()),
                 note=f"median [IQR] raw k/n; pooled {d.k.sum() / d.n.sum():.4f}; share k=n {np.mean(d.k == d.n):.3f}")
    sg = allkn[allkn.n_genes_for_disease == 1]
    for lab, d in sg.groupby(bins[sg.index], observed=True):
        rows_out(R, "bias", "D1_stratum_single_gene", term=f"n {lab}", estimate=float(d.k.sum() / d.n.sum()),
                 n_genes=len(d), events_k=int(d.k.sum()), patients_n=int(d.n.sum()),
                 note="pooled k/n, diseases attached to one gene only; post hoc descriptive (added after seeing D1)")
    allkn["z_log_n"] = zcol(np.log10(allkn.n))
    sp = single_predictor(allkn, "z_log_n")
    rows_out(R, "bias", "D1_small_study", term="beta-binomial OR per SD log10 n (gene-disease rows)",
             estimate=sp["estimate"], ci_low=sp["ci_low"], ci_high=sp["ci_high"], p=sp["p"], n_genes=sp["n_genes"])
    a0, b0 = a_gd, b_gd
    exp0 = float(np.sum(stats.betabinom.pmf(0, allkn.n.astype(int), a0, b0)))
    rows_out(R, "bias", "D2_zeros", term="observed 0/n rows (gene-disease)", estimate=int((allkn.k == 0).sum()))
    rows_out(R, "bias", "D2_zeros", term="expected 0/n rows under fitted prior", estimate=exp0)
    rows_out(R, "bias", "D2_zeros", term="Excluded-class rows in branch", estimate=int((sc_rows.freq_class == "HP:0040285").sum()))
    rows_out(R, "bias", "D2_zeros", term="raw 0/n rows (all branch rows)", estimate=int(((sc_rows.kind == "kn") & (sc_rows.k == 0)).sum()))
    g2d = pd.read_csv(os.path.join(KIT, "hpo/genes_to_disease.txt"), sep="\t", dtype=str)
    g2d["entrez_id"] = g2d.ncbi_gene_id.str.replace("NCBIGene:", "", regex=False)
    pcg = genes.loc[genes.locus_group == "protein-coding gene", ["hgnc_id", "entrez_id"]].dropna().astype({"entrez_id": str})
    dis_genes = set(g2d.entrez_id) & set(pcg.entrez_id)
    br_genes, kn_genes = set(sc_rows.entrez_id), set(sel.entrez_id)
    rows_out(R, "bias", "D3_not_recorded", term="protein-coding HPO disease genes (genes_to_disease)", estimate=len(dis_genes))
    rows_out(R, "bias", "D3_not_recorded", term="... with no scoliosis-branch row", estimate=len(dis_genes - br_genes))
    rows_out(R, "bias", "D3_not_recorded", term="... with branch rows but no k/n", estimate=len((dis_genes & br_genes) - kn_genes))
    rows_out(R, "bias", "D3_not_recorded", term="... with a scoliosis k/n row", estimate=len(dis_genes & kn_genes))
    gfreq = g2p.assign(kn=parse_frequency(g2p.frequency).kind == "kn")
    dis_kn_any = set(gfreq.loc[gfreq.kn, "disease_id"])
    dis_sc_any, dis_sc_kn = set(sc_rows.disease_id), set(sel.disease_id)
    rows_out(R, "bias", "D3_not_recorded", term="diseases with any k/n row (any term)", estimate=len(dis_kn_any))
    rows_out(R, "bias", "D3_not_recorded", term="... with a scoliosis k/n row", estimate=len(dis_kn_any & dis_sc_kn))
    rows_out(R, "bias", "D3_not_recorded", term="... with any scoliosis-branch row", estimate=len(dis_kn_any & dis_sc_any))
    # D4 publication count
    PA_ = desc(PA_ROOT)
    gp = g2p[g2p.hpo_id.isin(PA_ - sc_terms)].groupby("entrez_id").hpo_id.nunique().rename("depth")
    L = pcg.merge(gp, left_on="entrez_id", right_index=True).merge(genes[["hgnc_id", "pubmed_count"]], on="hgnc_id")
    L = L.dropna(subset=["pubmed_count"])
    L["y"] = L.entrez_id.isin(br_genes).astype(float)
    L["z_log_pubmed"], L["z_log_depth"] = zcol(np.log10(1 + L.pubmed_count)), zcol(np.log10(L.depth))
    fr = K.firth_logistic(L[["z_log_pubmed", "z_log_depth"]].assign(const=1.0)[["const", "z_log_pubmed", "z_log_depth"]],
                          L.y.to_numpy(), test=["z_log_pubmed", "z_log_depth"]).set_index("term")
    for t in ["z_log_pubmed", "z_log_depth"]:
        rows_out(R, "bias", "D4_publication", term=f"any scoliosis row ~ {t} (Firth, joint model), OR per SD",
                 estimate=float(np.exp(fr.loc[t, "beta"])), ci_low=float(np.exp(fr.loc[t, "ci_low"])),
                 ci_high=float(np.exp(fr.loc[t, "ci_high"])), p=float(fr.loc[t, "p_plrt"]), n_genes=len(L),
                 events_k=int(L.y.sum()))
    Up = Ug_noGO.merge(genes[["hgnc_id", "pubmed_count", "in_A"]], on="hgnc_id").dropna(subset=["pubmed_count"])
    Up["z_log_pubmed"] = zcol(np.log10(1 + Up.pubmed_count))
    sp = single_predictor(Up, "z_log_pubmed")
    rows_out(R, "bias", "D4_publication", term="gene penetrance ~ z log pubmed (beta-binomial), OR per SD",
             estimate=sp["estimate"], ci_low=sp["ci_low"], ci_high=sp["ci_high"], p=sp["p"], n_genes=sp["n_genes"])
    rs = stats.spearmanr(Up.pubmed_count, Up.k / Up.n)
    rows_out(R, "bias", "D4_publication", term="Spearman pubmed vs gene raw penetrance", estimate=float(rs.statistic),
             p=float(rs.pvalue), n_genes=len(Up))
    rs = stats.spearmanr(Up.pubmed_count, Up.n)
    rows_out(R, "bias", "D4_publication", term="Spearman pubmed vs gene pooled n", estimate=float(rs.statistic),
             p=float(rs.pvalue), n_genes=len(Up))

    # ------------------------------------------------ secondary
    S1 = Up.copy()
    S1["in_A_f"] = S1.in_A.astype(float)
    for covs, lab in [((), "unadjusted"), (("z_log_pubmed",), "adjusted z log pubmed")]:
        r = single_predictor(S1, "in_A_f", covs)
        rows_out(R, "S1_in_A", "secondary", term=f"OR AMC-list vs other genes, {lab}", estimate=r["estimate"],
                 ci_low=r["ci_low"], ci_high=r["ci_high"], p=r["p"], n_genes=r["n_genes"],
                 events_k=r["events_k"], patients_n=r["patients_n"], note=f"n in_A = {int(S1.in_A.sum())}; two-sided LRT")
    for lab, sub in [("in_A", S1[S1.in_A]), ("not in_A", S1[~S1.in_A])]:
        mg = bb_marginal(sub.k, sub.n)
        rows_out(R, "S1_in_A", "secondary", term=f"marginal penetrance, {lab}", estimate=mg["mean"], ci_low=mg["ci_low"],
                 ci_high=mg["ci_high"], n_genes=len(sub), events_k=int(sub.k.sum()), patients_n=int(sub.n.sum()))
    LG = Ug_noGO.merge(genes, on="hgnc_id")
    LG = LG[LG.limb_z_skeletal_myocyte.notna()].copy()
    LG["zK"] = zcol(LG[K.KC].mean(axis=1))
    LG["zChon"] = zcol(LG.limb_z_chondrocyte)
    for x, lab in [("zK", "composite K (myocyte+tenocyte)"), ("zChon", "chondrocyte z")]:
        r = single_predictor(LG, x)
        rows_out(R, "S2_S3_limb", "secondary", term=f"OR per SD {lab}, unadjusted", estimate=r["estimate"],
                 ci_low=r["ci_low"], ci_high=r["ci_high"], p=r["p"], n_genes=r["n_genes"], events_k=r["events_k"],
                 note="feeds the two-route model; secondary")
        dd = K.design(LG)
        dd["zK"], dd["zChon"] = zcol(dd[K.KC].mean(axis=1)).to_numpy(), zcol(dd.limb_z_chondrocyte).to_numpy()
        r = single_predictor(dd, x, K.COV)
        rows_out(R, "S2_S3_limb", "secondary", term=f"OR per SD {lab}, adjusted 4 M0 covariates", estimate=r["estimate"],
                 ci_low=r["ci_low"], ci_high=r["ci_high"], p=r["p"], n_genes=r["n_genes"], events_k=r["events_k"],
                 note="feeds the two-route model; secondary")
    for thr in (1, 10, 20):
        Ut = pool_gene(assemble(sel, dgc, genes, n_min=thr)).merge(gocat, on="hgnc_id")
        o = omnibus(Ut, catl)
        rows_out(R, "S4_n_threshold", "secondary", term=f"omnibus, row n >= {thr}", estimate=o["chi2"], p=o["p"],
                 df=o["df"], n_genes=o["n_genes"], events_k=o["events_k"], patients_n=o["patients_n"], verdict=o["verdict"])
    # S5 ordinal
    gdo = gd[gd.hgnc_id.notna() & gd.in_hpo_scoliosis_branch].copy()
    gdo["v"] = gdo.apply(ordinal_value, axis=1)
    gdo = gdo.dropna(subset=["v"])
    gdo = gdo[gdo.locus_group == "protein-coding gene"]
    for lab, sub in [("primary rules (k/n rows n>=5, single-gene diseases) + class/pct rows",
                      gdo[(gdo.n_genes_for_disease == 1) & (gdo.k.isna() | (gdo.n >= PRIMARY_N))]),
                     ("S5b all values (any n, all diseases)", gdo)]:
        gv = sub.groupby("hgnc_id").v.apply(lambda s: statistics.median_low(sorted(s))).rename("v").reset_index()
        gv = gv.merge(gocat, on="hgnc_id")
        kept, _ = retain_categories(gv, catl)
        o = ordinal_lrt(gv.v.astype(int).to_numpy(), gv[kept].to_numpy(float))
        rows_out(R, "S5_ordinal", "secondary", term=f"proportional-odds omnibus, {lab}", estimate=o["chi2"], p=o["p"],
                 df=o["df"], n_genes=o["n_genes"], note="levels: " + ",".join(o["levels"]) +
                 f"; converged={o['converged']}")
    U6 = pool_gene(assemble(sel, dgc, genes, single_gene=False)).merge(gocat, on="hgnc_id")
    o = omnibus(U6, catl)
    rows_out(R, "S6_multigene", "secondary", term="omnibus incl. multi-gene diseases", estimate=o["chi2"], p=o["p"],
             df=o["df"], n_genes=o["n_genes"], events_k=o["events_k"], verdict=o["verdict"])
    # S7 GLMM on gene-disease rows
    D7 = D.merge(gocat, on="hgnc_id")
    kept = P["kept"]
    gi = {h: i for i, h in enumerate(sorted(D7.hgnc_id.unique()))}
    Xg = D7.drop_duplicates("hgnc_id").set_index("hgnc_id").loc[sorted(gi), kept].to_numpy(float)
    gidx = D7.hgnc_id.map(gi).to_numpy()
    g0 = fit_glmm(np.ones((len(gi), 1)), gidx, D7.k.to_numpy(float), D7.n.to_numpy(float))
    g1 = fit_glmm(np.column_stack([np.ones(len(gi)), Xg]), gidx, D7.k.to_numpy(float), D7.n.to_numpy(float))
    chi, p = lrt(g1, g0, len(kept))
    rows_out(R, "S7_glmm", "secondary", term="binomial GLMM omnibus (gene random intercept)", estimate=chi, p=p,
             df=len(kept), n_genes=len(gi), patients_n=int(D7.n.sum()),
             note=f"sigma null {g0['sigma']:.3f}, full {g1['sigma']:.3f}; converged {g0['converged'] and g1['converged']}; rows {len(D7)}")
    # S8 covariates
    U8 = Ug.merge(genes[["hgnc_id", "pubmed_count"]], on="hgnc_id").dropna(subset=["pubmed_count"]).copy()
    U8["z_log_pubmed"], U8["z_log_n"] = zcol(np.log10(1 + U8.pubmed_count)), zcol(np.log10(U8.n))
    kept8, _ = retain_categories(U8, catl)
    Xc = np.column_stack([np.ones(len(U8)), U8[["z_log_pubmed", "z_log_n"]].to_numpy()])
    f0 = fit_bb(Xc, U8.k, U8.n)
    f1 = fit_bb(np.column_stack([Xc, U8[kept8].to_numpy(float)]), U8.k, U8.n)
    chi, p = lrt(f1, f0, len(kept8))
    rows_out(R, "S8_covariates", "secondary", term="omnibus + z log pubmed + z log n", estimate=chi, p=p, df=len(kept8),
             n_genes=len(U8))
    for j, c in enumerate(["z_log_pubmed", "z_log_n"], start=1):
        rows_out(R, "S8_covariates", "secondary", term=f"covariate OR per SD {c} (full model)",
                 estimate=float(np.exp(f1["params"][j])), ci_low=float(np.exp(f1["params"][j] - 1.96 * f1["se"][j])),
                 ci_high=float(np.exp(f1["params"][j] + 1.96 * f1["se"][j])), n_genes=len(U8))
    U9 = Ug_noGO.merge(gocat9, on="hgnc_id")
    o = omnibus(U9, catl)
    rows_out(R, "S9_nonIEA", "secondary", term="omnibus, GO without IEA", estimate=o["chi2"], p=o["p"], df=o["df"],
             n_genes=o["n_genes"], verdict=o["verdict"])
    U10 = pool_gene(assemble(sel_alt, dgc, genes)).merge(gocat, on="hgnc_id")
    o = omnibus(U10, catl)
    rows_out(R, "S10_row_rule", "secondary", term="omnibus, largest-n row rule", estimate=o["chi2"], p=o["p"],
             df=o["df"], n_genes=o["n_genes"], verdict=o["verdict"])

    # ------------------------------------------------ POST HOC, EXPLORATORY (added after seeing S1 and S3)
    LG["in_A_f"] = LG.in_A.astype(float)
    for xs, lab in [(("zChon", "in_A_f"), "chondrocyte z + in_A jointly"), (("zK", "in_A_f"), "K + in_A jointly")]:
        X1 = np.column_stack([np.ones(len(LG))] + [LG[c].to_numpy(float) for c in xs])
        f1 = fit_bb(X1, LG.k, LG.n)
        for j, c in enumerate(xs, start=1):
            f0 = fit_bb(np.delete(X1, j, axis=1), LG.k, LG.n)
            chi, p = lrt(f1, f0, 1)
            b, se = f1["params"][j], f1["se"][j]
            rows_out(R, "PH1_post_hoc", "post_hoc", term=f"{lab}: OR for {c}", estimate=float(np.exp(b)),
                     ci_low=float(np.exp(b - 1.96 * se)), ci_high=float(np.exp(b + 1.96 * se)), p=p, n_genes=len(LG),
                     note="post hoc, exploratory; unadjusted for M0 covariates")
    for lab, sub in [("in_A", LG[LG.in_A]), ("not in_A", LG[~LG.in_A])]:
        r = single_predictor(sub, "zChon")
        rows_out(R, "PH1_post_hoc", "post_hoc", term=f"chondrocyte z within {lab} (z from full set)",
                 estimate=r["estimate"], ci_low=r["ci_low"], ci_high=r["ci_high"], p=r["p"], n_genes=r["n_genes"],
                 events_k=r["events_k"], note="post hoc, exploratory")

    res = pd.DataFrame(R)
    cols = ["analysis", "role", "term", "estimate", "ci_low", "ci_high", "p", "df", "n_genes", "events_k", "patients_n",
            "verdict", "note"]
    for c in cols:
        if c not in res:
            res[c] = np.nan
    res = res[cols]
    res.to_csv(os.path.join(OUT, "pa_results.csv"), index=False)
    return res, gd, gl, Ug


# ----------------------------------------------------------------------------------------------- figure
def make_figure(out=OUT):
    """pa_fig_penetrance_atlas.png/.pdf from the saved result tables (no new numbers are computed here)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8, "legend.fontsize": 7,
                         "xtick.labelsize": 6, "ytick.labelsize": 6, "axes.spines.top": False,
                         "axes.spines.right": False, "xtick.direction": "out", "ytick.direction": "out",
                         "legend.frameon": False, "savefig.dpi": 300, "pdf.fonttype": 42, "ps.fonttype": 42,
                         "axes.titleweight": "normal"})
    gd = pd.read_csv(os.path.join(out, "pa_scoliosis_penetrance_atlas_gene_disease.csv"), dtype={"entrez_id": str})
    gl = pd.read_csv(os.path.join(out, "pa_scoliosis_penetrance_atlas_gene.csv"), dtype={"entrez_id": str})
    res = pd.read_csv(os.path.join(out, "pa_results.csv"))
    gl["in_A"] = gl.in_A.astype("boolean").fillna(False).astype(bool)
    FOC, GREY, ACC = "#1f5fa8", "#9a9a9a", "#d07a1e"
    fig, axs = plt.subplots(2, 2, figsize=(7.2, 6.2))
    ax = axs[0, 0]
    a = gl[gl.k_sum.notna()].sort_values("eb_mean").reset_index(drop=True)
    x = np.arange(len(a))
    ax.vlines(x, a.eb_ci_low, a.eb_ci_high, color="#c8c8c8", lw=0.25, alpha=0.45, zorder=1)
    ax.scatter(x[~a.in_A], a.eb_mean[~a.in_A], s=3, color=GREY, lw=0, zorder=2,
               label=f"other genes ({int((~a.in_A).sum())})")
    ax.scatter(x[a.in_A], a.eb_mean[a.in_A], s=6, color=FOC, lw=0, zorder=3,
               label=f"AMC-list genes ({int(a.in_A.sum())})")
    ax.set_xlabel("genes ranked by shrunken penetrance")
    ax.set_ylabel("scoliosis penetrance\n(empirical-Bayes mean, 95% interval)")
    ax.set_ylim(-0.02, 1.02)
    ax.set_xlim(-8, len(a) + 8)
    ax.set_title("Gene estimates span almost the full range", loc="left")
    ax.legend(loc="upper left", handletextpad=0.2, markerscale=2.5)
    ax = axs[0, 1]
    kn = gd[gd.k.notna()]
    rng = np.random.default_rng(SEED)
    ax.scatter(kn.n * np.exp(rng.uniform(-0.06, 0.06, len(kn))), kn.raw_freq, s=4, color=GREY, alpha=0.5, lw=0,
               zorder=1, label=f"gene-disease rows ({len(kn)})")
    st = res[res.role == "D1_stratum"]
    cent = {"n 1": 1, "n 2-4": 2.8, "n 5-9": 7, "n 10-19": 14, "n >=20": 40}
    ax.scatter([cent[t] for t in st.term], st.note.str.extract(r"pooled ([0-9.]+)")[0].astype(float), marker="D",
               s=22, color=FOC, zorder=3, label="pooled k/n per n stratum")
    ax.set_xscale("log")
    ax.set_xticks([1, 10, 100])
    ax.set_xticklabels(["1", "10", "100"])
    ax.set_xlabel("patients in cohort (n)")
    ax.set_ylabel("raw fraction with scoliosis (k/n)")
    ax.set_ylim(-0.04, 1.32)
    ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.spines["left"].set_bounds(0, 1)
    rs = res[(res.analysis == "bias") & (res.term == "Spearman n vs k/n (gene-disease, n>=1)")].estimate.iloc[0]
    ax.set_title("Small cohorts report scoliosis more often", loc="left")
    ax.text(0.98, 0.80, f"Spearman \u03c1 (n, k/n) = {rs:.2f}", transform=ax.transAxes, ha="right", va="center", fontsize=7)
    ax.legend(loc="upper left", bbox_to_anchor=(0.0, 1.02), handletextpad=0.2, borderaxespad=0.2)
    ax = axs[1, 0]
    cm = res[(res.role == "category_marginal") & (res.term != "ALL genes in universe")].sort_values("estimate")
    allr = res[(res.role == "category_marginal") & (res.term == "ALL genes in universe")].iloc[0]
    y = np.arange(len(cm))
    ax.axvline(allr.estimate, color=GREY, lw=0.8, ls="--", zorder=1)
    ax.hlines(y, cm.ci_low, cm.ci_high, color=FOC, lw=1.2)
    ax.scatter(cm.estimate, y, color=FOC, s=14, zorder=3)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{t} ({int(n)})" for t, n in zip(cm.term, cm.n_genes)])
    ax.set_xlabel("mean penetrance of member genes (95% CI)")
    pr = res[res.role == "primary"].iloc[0]
    ax.set_title("Categories do not differ clearly", loc="left")
    ax.text(0.98, 0.03, f"omnibus LRT \u03c7\u00b2 = {pr.estimate:.1f}, df {int(pr.df)}\np = {pr.p:.3f}; "
            f"{int(pr.n_genes)} genes", transform=ax.transAxes, ha="right", va="bottom", fontsize=7)
    ax.text(allr.estimate, len(cm) - 0.45, " all genes", color=GREY, fontsize=6, va="bottom", ha="left")
    ax.set_ylim(-0.7, len(cm) - 0.05)
    ax.set_xlim(0.2, 0.80)
    ax = axs[1, 1]
    b = gl[(gl.n_primary >= 1) & ((gl.pp_scol_observed + gl.pp_scol_excluded) >= 5)]
    sh = b.source_overlap_flag == "pmid_shared"
    ax.plot([0, 1], [0, 1], color=GREY, lw=0.8, ls="--", zorder=1)
    ax.scatter(b.raw_freq_primary[sh], b.pp_scol_fraction_recorded[sh], s=12, color=ACC, lw=0, zorder=3,
               label=f"shared publication ({int(sh.sum())})")
    ax.scatter(b.raw_freq_primary[~sh], b.pp_scol_fraction_recorded[~sh], s=16, facecolor="white", edgecolor="k",
               lw=0.7, zorder=4, label=f"no shared publication ({int((~sh).sum())})")
    ax.set_xlabel("HPO k/n penetrance (primary rows)")
    ax.set_ylabel("Phenopacket fraction with scoliosis\n(individuals where recorded)")
    sa = res[(res.role == "source_agreement") & (res.term.str.startswith("Spearman HPO"))].iloc[0]
    ax.set_title("Both sources mostly cite the same papers", loc="left")
    ax.text(0.02, 0.98, f"Spearman \u03c1 = {sa.estimate:.2f}, {int(sa.n_genes)} genes", transform=ax.transAxes,
            ha="left", va="top", fontsize=7)
    ax.set_xlim(-0.04, 1.04)
    ax.set_ylim(-0.04, 1.04)
    ax.legend(loc="lower right", handletextpad=0.2, borderaxespad=0.2)
    for a_, l in zip(axs.flat, "abcd"):
        a_.text(-0.16 if l in "ac" else -0.2, 1.04, l, transform=a_.transAxes, fontsize=10, fontweight="bold",
                va="bottom")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(out, f"pa_fig_penetrance_atlas.{ext}"))
    return fig


if __name__ == "__main__":
    res, *_ = main()
    make_figure()
    print(res[res.role.isin(["primary", "calibration", "positive"])].to_string())
