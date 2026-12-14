"""Track C (xs_): cross-species link between contracture (AMC) genes and spinal curvature.

Design: xs_preregistration.md (saved 2026-11-30T05:27:59Z before any outcome was joined to a human gene or predictor).
Part 1: zebrafish (ZFIN) replication of the mouse AMC -> spine-curvature association (primary test, controls, S1-S10).
Part 2: mouse (MGI, kit) co-annotation typology of curvature genes and the pre-registered Part 2 test.
NOT computed anywhere (rule R5): any contrast between intersection and AMC-only genes (partition / in_S within in_A).

Usage:  python xs_analysis.py [--kit xs_work/kit] [--raw xs_work/raw] [--out .]
Inputs: the AMC-SC analysis kit directory and the cached ZFIN / OBO downloads (see xs_raw_downloads_sha256.csv).
Outputs (in --out): xs_results.csv, xs_counts.csv, xs_zebrafish_labels.csv, xs_mouse_curvature_typology.csv,
                    xs_mouse_class_proportions.csv, xs_zebrafish_proportions.csv
Deterministic: no random numbers are drawn here (seed 42 is set for completeness).
"""
import argparse, collections, importlib.util, os, re, sys
import numpy as np, pandas as pd

SEED = 42
np.random.seed(SEED)

# ----------------------------------------------------------------------------- fixed definitions (pre-registered)
UNKNOWN_STAGE = "ZDB-STAGE-050211-1"
CONTROL_ZECO = {"standard conditions", "control conditions", "generic control"}
VC_ROOT, PCAS = "ZFA:0001559", "ZFA:0000317"            # vertebral column; postcranial axial skeleton (term itself only)
BODY_STRICT_ENT = {"ZFA:0001094", "ZFA:0001115", "ZFA:0001117", "ZFA:0000242", "ZFA:0000303"}
AXIS_ZFA = "ZFA:0000092"
NOTO_ROOT = "ZFA:0000135"
BODY_SUB_OK = {"", "BSPO:0000010", "BSPO:0000013", "BSPO:0000016", "BSPO:0001001", "BSPO:0000071", "BSPO:0000072", AXIS_ZFA}
STRICT_MIN_H = 336.0                                     # Larval:Days 14-20 onward for whole-body curvature
BROAD_MAX_H = 72.0                                       # embryonic periods (start before Larval:Protruding-mouth)
Q_EXCLUDE = {"PATO:0001593", "PATO:0045013", "PATO:0001785", "PATO:0002150", "PATO:0002151", "PATO:0002152", "PATO:0002153",
             "PATO:0002154", "PATO:0001789", "PATO:0005019", "PATO:0002237", "PATO:0002238", "PATO:0002211", "PATO:0002031"}
Q_EXTRA = {"PATO:0001592", "PATO:0001787", "PATO:0002049", "PATO:0001989", "PATO:0000967", "PATO:0001594"}
CURL_COIL = {"PATO:0000405", "PATO:0000404"}
ZF_MUSCLE_ROOT, ZF_MUSCLE_EXCL = "ZFA:0000548", r"cardi|myocard|smooth|heart|pericardial"
ZF_LIVER_ROOT, ZF_PIGMENT_ROOT = "ZFA:0000123", "ZFA:0009090"
MOUSE_SPINE = "MP:0004174"
MP_EXC_ROOTS = ["MP:0000767", "MP:0010630", "MP:0005330", "MP:0004215", "MP:0005595", "MP:0010154", "MP:0003221", "MP:0003567",
                "MP:0005503", "MP:0030802", "MP:0010290", "MP:0012413"]
MP_MUSCLE_EXCL = r"cardi|heart|myocard|smooth|vascular|sphincter|uter|bladder|gastro|esophag|intestin|detrusor|tendon|aort|arter|vein|tumor"
MP_NEURO_ROOTS = ["MP:0002752", "MP:0001053", "MP:0000937", "MP:0000958", "MP:0004220", "MP:0005403", "MP:0001106", "MP:0002651"]
MP_CT_ROOTS = ["MP:0005503", "MP:0030802", "MP:0005504"]
NOT_ASSESS = dict(min_n=500, min_events=30, min_amc=50, min_events_group=5)
COV = ["z_log_cds", "z_log_pubmed", "z_tau", "z_loeuf"]
KC = ["limb_z_skeletal_myocyte", "limb_z_tenocyte_fibroblast"]
STMT = ["e1a_sub", "e1_super", "quality", "e2_sub", "e2_super"]


def zs(v):
    v = pd.Series(v).astype(float); return (v - v.mean()) / v.std(ddof=0)


def parse_obo(path, prefix):
    txt = open(path).read(); terms = {}
    for blk in txt.split("\n[Term]\n")[1:]:
        blk = blk.split("\n[Typedef]")[0]
        m = re.search(rf"^id: ({prefix}:\d+)", blk, re.M)
        if not m: continue
        nm = re.search(r"^name: (.*)$", blk, re.M)
        terms[m.group(1)] = {"name": nm.group(1) if nm else "",
                             "is_a": re.findall(rf"^is_a: ({prefix}:\d+)", blk, re.M),
                             "part_of": re.findall(rf"^relationship: part_of ({prefix}:\d+)", blk, re.M),
                             "alt": re.findall(rf"^alt_id: ({prefix}:\d+)", blk, re.M),
                             "obsolete": bool(re.search(r"^is_obsolete: true", blk, re.M))}
    return terms


def make_desc(terms, rels):
    ch = collections.defaultdict(set)
    for t, d in terms.items():
        for r in rels:
            for p in d[r]: ch[p].add(t)
    def desc(*roots):
        out, st = set(roots), list(roots)
        while st:
            for c in ch[st.pop()]:
                if c not in out: out.add(c); st.append(c)
        return out
    return desc


def wilson(k, n, z=1.959964):
    if n == 0: return (np.nan, np.nan, np.nan)
    p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (p, max(0.0, min(c - h, p)), min(1.0, max(c + h, p)))   # clip float round-off at k = 0 or k = n


# ----------------------------------------------------------------------------- term sets
def term_sets(raw, kit):
    zfa, pato = parse_obo(os.path.join(raw, "zfa.obo"), "ZFA"), parse_obo(os.path.join(raw, "pato.obo"), "PATO")
    zd, pd_ = make_desc(zfa, ("is_a", "part_of")), make_desc(pato, ("is_a",))
    T = {}
    T["Q"] = (pd_("PATO:0000406") | pd_("PATO:0000617") | Q_EXTRA) - Q_EXCLUDE
    T["STRICT_ENT"] = zd(VC_ROOT) | {PCAS}
    T["NOTO"] = zd(NOTO_ROOT)
    T["BROAD_ENT"] = BODY_STRICT_ENT | {AXIS_ZFA} | T["NOTO"]
    T["ZF_MUSCLE"] = {t for t in zd(ZF_MUSCLE_ROOT) if not re.search(ZF_MUSCLE_EXCL, zfa[t]["name"], re.I)}
    T["ZF_LIVER"], T["ZF_PIGMENT"] = zd(ZF_LIVER_ROOT), zd(ZF_PIGMENT_ROOT)
    mp = parse_obo(os.path.join(kit, "mouse/mp.obo"), "MP"); md = make_desc(mp, ("is_a",))
    exc = set().union(*[md(r) for r in MP_EXC_ROOTS])
    T["MSP"] = md(MOUSE_SPINE)
    T["M_MUSCLE"] = {t for t in md("MP:0002108") | md("MP:0002106") if t not in exc and not re.search(MP_MUSCLE_EXCL, mp[t]["name"], re.I)}
    T["M_NEURO"] = set().union(*[md(r) for r in MP_NEURO_ROOTS])
    fib = [t for t, d in mp.items() if re.search(r"collagen fibril morphology|elastic fiber morphology", d["name"]) and not d["obsolete"]]
    lax = [t for t, d in mp.items() if d["name"] == "joint laxity"]
    T["M_CT"] = {t for t in md(*MP_CT_ROOTS, *fib, *lax) if not re.search(r"spiral ligament", mp[t]["name"])}
    T["M_SKEL"] = md("MP:0005508") - T["MSP"] - T["M_CT"]
    T["M_VERT"] = md("MP:0004703") - T["MSP"] - T["M_CT"]
    T["M_KYPH"], T["M_SCOL"], T["M_LORD"] = md("MP:0000160"), md("MP:0000161"), md("MP:0000162")
    T["names"] = {**{k: v["name"] for k, v in zfa.items()}, **{k: v["name"] for k, v in pato.items()}, **{k: v["name"] for k, v in mp.items()}}
    return T


# ----------------------------------------------------------------------------- zebrafish statements
def zebrafish_statements(raw, counts):
    pg_cols = ["id", "gene_symbol", "gene_id", "e1a_sub", "e1a_sub_name", "rel1", "rel1_name", "e1_super", "e1_super_name", "quality",
               "quality_name", "tag", "e2_sub", "e2_sub_name", "rel2", "rel2_name", "e2_super", "e2_super_name", "fish_id", "fish_name",
               "start_stage", "end_stage", "genox", "pub", "fig"]
    rd = dict(sep="\t", header=None, dtype=str, quoting=3, keep_default_na=False)
    pg = pd.read_csv(os.path.join(raw, "phenoGeneCleanData_fish.txt"), names=pg_cols, **rd)
    counts["ZFIN phenoGeneCleanData rows"] = len(pg)
    fc = pd.read_csv(os.path.join(raw, "fish_components_fish.txt"), **rd,
                     names=["fish_id", "fish_name", "gene_id", "gene_symbol", "affector_id", "affector_symbol", "construct_id",
                            "construct_symbol", "background_id", "background_name", "genotype_id", "genotype_name"])
    fc["atype"] = fc.affector_id.str.extract(r"^ZDB-([A-Z]+)")[0].map({"ALT": "ALT", "MRPHLNO": "MO", "CRISPR": "CRISPR", "TALEN": "TALEN"})
    fish_t = fc.groupby("fish_id").atype.apply(lambda s: frozenset(s.dropna())).to_dict()
    fg_t = fc[fc.gene_id != ""].groupby(["fish_id", "gene_id"]).atype.apply(lambda s: frozenset(s.dropna())).to_dict()
    ft = pg.fish_id.map(lambda f: fish_t.get(f, frozenset()))
    gt = pd.Series([fg_t.get(k, frozenset()) for k in zip(pg.fish_id, pg.gene_id)], index=pg.index)
    has_alt = gt.map(lambda s: "ALT" in s); fish_mo = ft.map(lambda s: "MO" in s); fish_str = ft.map(lambda s: bool(s & {"MO", "CRISPR", "TALEN"}))
    gene_ct = gt.map(lambda s: bool(s & {"CRISPR", "TALEN"}))
    pg["ev_primary"] = has_alt & ~fish_str
    pg["ev_s4"] = ~fish_mo & (has_alt | gene_ct)
    pg["ev_s5"] = True
    # experimental conditions: keep statements recorded in at least one control-only environment
    pf_cols = ["fish_id", "fish_name", "start_stage", "start_name", "end_stage", "end_name", "e1a_sub", "e1a_sub_name", "rel1", "rel1_name",
               "e1_super", "e1_super_name", "quality", "quality_name", "tag", "e2_sub", "e2_sub_name", "rel2", "rel2_name", "e2_super",
               "e2_super_name", "pub", "env_id"]
    pf = pd.read_csv(os.path.join(raw, "phenotype_fish.txt"), names=pf_cols, **rd)
    env = pd.read_csv(os.path.join(raw, "pheno_environment_fish.txt"), **rd,
                      names=["env_id", "zeco_name", "zeco_id", "chebi_name", "chebi_id", "zfa_name", "zfa_id", "sub_name", "sub_id", "taxon_name", "taxon_id"])
    env_ctrl = env.groupby("env_id").zeco_name.apply(lambda s: set(s) <= CONTROL_ZECO)
    kc = ["fish_id", "e1a_sub", "e1_super", "quality", "e2_sub", "e2_super", "start_stage", "end_stage", "pub"]
    pfa = pf[pf.tag == "abnormal"][kc + ["env_id"]].drop_duplicates()
    pfa["ctrl"] = pfa.env_id.map(env_ctrl).fillna(False).astype(bool)
    key_ctrl = pfa.groupby(kc).ctrl.any().to_dict()
    pg["ctrl_env"] = [bool(key_ctrl.get(k, False)) for k in pg[kc].itertuples(index=False, name=None)]
    stg = pd.read_csv(os.path.join(raw, "stage_ontology.txt"), sep="\t", header=None, names=["zdb", "zfs", "name", "begin_h", "end_h"])
    pg["start_h"] = pg.start_stage.map(dict(zip(stg.zdb, stg.begin_h.astype(float))))
    assert pg.start_h.notna().all()
    counts["ZFIN rows: primary evidence (allele, no MO/CRISPR/TALEN in fish)"] = int(pg.ev_primary.sum())
    counts["ZFIN rows: primary evidence and control environment"] = int((pg.ev_primary & pg.ctrl_env).sum())
    counts["ZFIN rows: S4 evidence (allele or crispant, no MO) and control environment"] = int((pg.ev_s4 & pg.ctrl_env).sum())
    counts["ZFIN rows: S5 evidence (all, incl. MO) and control environment"] = int(pg.ctrl_env.sum())
    return pg


def statement_flags(pg, T):
    ent1 = lambda S: pg.e1_super.isin(S) | pg.e1a_sub.isin(S)
    q = pg.quality.isin(T["Q"]); known = pg.start_stage != UNKNOWN_STAGE
    a = ent1(T["STRICT_ENT"]) & q
    b = pg.e1_super.isin(BODY_STRICT_ENT) & pg.e1a_sub.isin(BODY_SUB_OK) & q & known & (pg.start_h >= STRICT_MIN_H)
    pg["f_strict"], pg["f_strict_a"] = a | b, a
    pg["f_broad"] = pg.e1_super.isin(T["BROAD_ENT"]) & pg.e1a_sub.isin(BODY_SUB_OK | T["NOTO"]) & q & known & (pg.start_h < BROAD_MAX_H)
    qq = pg.quality.isin(T["Q"] | CURL_COIL)
    pg["f_axialcurv"] = qq & (ent1(T["STRICT_ENT"]) | ent1(T["BROAD_ENT"]))
    pg["f_muscle"], pg["f_liver"], pg["f_pigment"] = ent1(T["ZF_MUSCLE"]), ent1(T["ZF_LIVER"]), ent1(T["ZF_PIGMENT"])
    pg["f_late_noncurv"] = ~pg.f_axialcurv & known & (pg.start_h >= STRICT_MIN_H)
    pg["stmt"] = list(pg[STMT].itertuples(index=False, name=None))
    return pg


def zf_gene_table(pg, evcol):
    d = pg[pg[evcol] & pg.ctrl_env]
    flags = ["f_strict", "f_strict_a", "f_broad", "f_muscle", "f_liver", "f_pigment", "f_late_noncurv"]
    g = d.groupby("gene_id")
    out = g[flags].max().astype(int)
    out["stmts"] = g.stmt.apply(set)
    for f, ex in [("depth_main", "f_axialcurv"), ("depth_muscle", "f_muscle"), ("depth_liver", "f_liver"), ("depth_pigment", "f_pigment")]:
        out[f.replace("depth", "stmts_ex")] = d[~d[ex]].groupby("gene_id").stmt.apply(set).reindex(out.index).map(lambda s: s if isinstance(s, set) else set())
    return out.drop(columns=["stmts"])


# ----------------------------------------------------------------------------- models
def load_kit(kit):
    spec = importlib.util.spec_from_file_location("amc_kit", os.path.join(kit, "amc_kit.py"))
    K = importlib.util.module_from_spec(spec); spec.loader.exec_module(K); return K


def fit(K, D, y, pred, depth=None, extra=(), rules=NOT_ASSESS, label="", role="", outcome="", cov=True, onesided=True):
    """Firth logistic regression; returns one result row (dict)."""
    d = K.design(D) if cov else D.copy().assign(const=1.0)
    yy = d[y].to_numpy(float); n, ev = len(d), int(yy.sum())
    row = {"analysis": label, "role": role, "outcome": outcome or y, "predictor": pred, "n": n, "n_y1": ev}
    if pred == "in_A":
        a = d["in_A"].astype(bool); row.update(n_amc=int(a.sum()), n_y1_amc=int(yy[a.to_numpy()].sum()),
                                               n_other=int((~a).sum()), n_y1_other=int(yy[~a.to_numpy()].sum()))
    reasons = []
    if n < rules.get("min_n", 0): reasons.append(f"n<{rules['min_n']}")
    if ev < rules.get("min_events", 0): reasons.append(f"events<{rules['min_events']}")
    if pred == "in_A":
        if row["n_amc"] < rules.get("min_amc", 0): reasons.append(f"AMC genes<{rules['min_amc']}")
        if min(row["n_y1_amc"], row["n_y1_other"]) < rules.get("min_events_group", 0): reasons.append(f"events per group<{rules['min_events_group']}")
    if ev < 3 or n - ev < 3: reasons.append("fewer than 3 events or non-events")
    if reasons:
        row.update(status="not assessable", reason="; ".join(reasons)); return row
    X = d[["const"] + (COV if cov else [])].copy()
    if depth is not None: X["z_log_depth"] = zs(np.log10(1 + d[depth].astype(float))).to_numpy()
    for e in extra: X[e] = d[e].astype(float).to_numpy()
    X[pred] = d[pred].astype(float).to_numpy() if pred != "K" else zs(d[KC].mean(axis=1)).to_numpy()
    try:
        r = K.firth_logistic(X, yy, test=[pred]).set_index("term").loc[pred]
    except (RuntimeError, np.linalg.LinAlgError) as e:
        row.update(status="not assessable", reason=f"Firth fit failed: {e}"); return row
    p2 = float(r.p_plrt); b = float(r.beta)
    row.update(status="assessed", reason="", odds_ratio=float(np.exp(b)), ci_low=float(np.exp(r.ci_low)), ci_high=float(np.exp(r.ci_high)),
               beta=b, se=float(r.se), p_two_sided=p2, p_one_sided_or_gt_1=(p2 / 2 if b > 0 else 1 - p2 / 2), n_iter=int(r.n_iter))
    return row


def verdict(row, alpha=0.05):
    if row["status"] != "assessed": return "not assessable"
    return "supported" if row["p_one_sided_or_gt_1"] < alpha else "not supported"


# ----------------------------------------------------------------------------- main
def main(kit, raw, out):
    K = load_kit(kit); counts = {}; res = []
    T = term_sets(raw, kit)
    counts["PATO curvature qualities in Q"] = len(T["Q"]); counts["ZFA terms in STRICT entity set"] = len(T["STRICT_ENT"])
    g = K.load_genes()
    g2p = pd.read_csv(os.path.join(kit, "hpo/genes_to_phenotype.txt"), sep="\t", dtype=str, usecols=["ncbi_gene_id"])
    hpo_genes = set(g2p.ncbi_gene_id.astype(str))
    D0 = g[(g.locus_group == "protein-coding gene") & (g.entrez_id.isin(hpo_genes) | g.in_A)].copy()
    counts["disease genes (protein-coding; HPO-annotated or AMC list)"] = len(D0); counts["disease genes: AMC list"] = int(D0.in_A.sum())

    # ---------- zebrafish
    pg = statement_flags(zebrafish_statements(raw, counts), T)
    ho = pd.read_csv(os.path.join(raw, "human_orthos.txt"), sep="\t", header=None, dtype=str, quoting=3, keep_default_na=False,
                     names=["zfin_id", "zfin_symbol", "zfin_name", "human_symbol", "human_name", "omim_id", "entrez_id", "hgnc_num",
                            "evidence", "pub_id", "evidence_name", "eco_id", "eco_name"])
    ho = ho[ho.hgnc_num != ""].assign(hgnc_id=lambda x: "HGNC:" + x.hgnc_num)
    pairs = ho[["hgnc_id", "zfin_id"]].drop_duplicates()
    counts["ZFIN human-zebrafish orthology pairs (with HGNC ID)"] = len(pairs)
    o2o = pairs[(pairs.groupby("hgnc_id").zfin_id.transform("nunique") == 1) & (pairs.groupby("zfin_id").hgnc_id.transform("nunique") == 1)]
    counts["one-to-one human-zebrafish pairs"] = len(o2o)

    def human_table(evcol, pair_set):
        zt = zf_gene_table(pg, evcol)
        p = pair_set[pair_set.zfin_id.isin(zt.index)]
        agg = []
        for h, sub in p.groupby("hgnc_id"):
            z = zt.loc[sub.zfin_id]
            r = {"hgnc_id": h, "zfin_ids": "|".join(sorted(sub.zfin_id)), "n_zf_orthologues_with_phenotype": len(sub)}
            for f in ["f_strict", "f_strict_a", "f_broad", "f_muscle", "f_liver", "f_pigment", "f_late_noncurv"]: r[f] = int(z[f].max())
            for f in ["stmts_ex_main", "stmts_ex_muscle", "stmts_ex_liver", "stmts_ex_pigment"]:
                r[f.replace("stmts_ex", "depth")] = len(set().union(*z[f]))
            agg.append(r)
        H = pd.DataFrame(agg)
        return D0.merge(H, on="hgnc_id", how="inner")

    U = human_table("ev_primary", pairs)
    counts["primary universe before covariate filter"] = len(U); counts["primary universe before covariate filter: AMC genes"] = int(U.in_A.sum())
    Ud = K.design(U)
    counts["primary universe with complete covariates"] = len(Ud); counts["primary universe with complete covariates: AMC genes"] = int(Ud.in_A.sum())
    counts["primary universe: genes with 2+ zebrafish co-orthologues with phenotype"] = int((Ud.n_zf_orthologues_with_phenotype > 1).sum())

    prim = fit(K, U, "f_strict", "in_A", "depth_main", label="PRIMARY: AMC membership -> STRICT zebrafish spinal curvature", role="primary", outcome="zf_strict")
    prim["verdict"] = verdict(prim); res.append(prim)
    res.append(fit(K, U, "f_muscle", "in_A", "depth_muscle", label="Positive control: zebrafish skeletal-muscle phenotype", role="control", outcome="zf_muscle"))
    res.append(fit(K, U, "f_liver", "in_A", "depth_liver", label="Negative control: zebrafish liver phenotype", role="control", outcome="zf_liver"))
    res.append(fit(K, U, "f_pigment", "in_A", "depth_pigment", label="Negative control: zebrafish pigment-cell phenotype", role="control", outcome="zf_pigment"))
    res.append(fit(K, U, "f_broad", "in_A", "depth_main", label="S1: BROAD outcome (embryonic body/notochord curvature)", role="secondary", outcome="zf_broad"))
    A = U[U.in_A & U.limb_z_skeletal_myocyte.notna()]
    res.append(fit(K, A, "f_strict", "K", "depth_main", rules=dict(min_n=100, min_events=20), label="S2: M8 composite K -> STRICT, within AMC genes", role="secondary", outcome="zf_strict"))
    U3 = human_table("ev_primary", o2o)
    res.append(fit(K, U3, "f_strict", "in_A", "depth_main", label="S3: one-to-one orthologues only", role="secondary", outcome="zf_strict"))
    U4 = human_table("ev_s4", pairs)
    res.append(fit(K, U4, "f_strict", "in_A", "depth_main", label="S4: evidence incl. F0 crispants (no morpholinos)", role="secondary", outcome="zf_strict"))
    U5 = human_table("ev_s5", pairs)
    res.append(fit(K, U5, "f_strict", "in_A", "depth_main", label="S5: evidence incl. morpholinos", role="secondary", outcome="zf_strict"))
    res.append(fit(K, U5, "f_broad", "in_A", "depth_main", label="S5b: BROAD, evidence incl. morpholinos", role="secondary", outcome="zf_broad"))
    res.append(fit(K, U, "f_strict_a", "in_A", "depth_main", label="S6: STRICT component (a) only (vertebral column entities)", role="secondary", outcome="zf_strict_a"))
    res.append(fit(K, U, "f_strict", "in_A", None, label="S7: without depth covariate", role="secondary", outcome="zf_strict"))
    res.append(fit(K, U, "f_strict", "in_A", "depth_main", extra=("f_broad",), label="S8: adjusted for BROAD indicator", role="secondary", outcome="zf_strict"))
    U9 = U[U.in_A | ~U.in_S]
    res.append(fit(K, U9, "f_strict", "in_A", "depth_main", label="S9: comparison = genes on neither Latypova list", role="secondary", outcome="zf_strict"))
    res.append(fit(K, Ud, "f_strict", "in_A", None, cov=False, label="S10: unadjusted (same complete-covariate genes)", role="secondary", outcome="zf_strict"))
    counts["S3 universe (one-to-one)"] = len(U3); counts["S4 universe"] = len(U4); counts["S5 universe"] = len(U5)
    counts["S2 AMC genes in limb atlas (before covariate filter)"] = len(A)

    # descriptive proportions (complete-covariate primary universe)
    prop = []
    for lab, col in [("zebrafish STRICT", "f_strict"), ("zebrafish BROAD", "f_broad"), ("zebrafish STRICT (a) vertebral only", "f_strict_a")]:
        for grp, m in [("AMC genes", Ud.in_A), ("other disease genes", ~Ud.in_A)]:
            k, n = int(Ud.loc[m, col].sum()), int(m.sum()); p, lo, hi = wilson(k, n)
            prop.append({"label": lab, "group": grp, "k": k, "n": n, "prop": p, "lo": lo, "hi": hi})
    Ud[["hgnc_id", "symbol", "entrez_id", "in_A", "zfin_ids", "n_zf_orthologues_with_phenotype", "f_strict", "f_strict_a", "f_broad",
        "f_muscle", "f_liver", "f_pigment", "f_late_noncurv", "depth_main"]].sort_values("symbol").to_csv(os.path.join(out, "xs_zebrafish_labels.csv"), index=False)

    # ---------- mouse typology (Part 2)
    ms = K.mouse_gene_sets(); o2m = K.one_to_one()[["entrez_id", "mgi_id", "msym"]]
    M = D0.merge(o2m, on="entrez_id").merge(pd.DataFrame({"mgi_id": ms.index, "mp_terms": ms.values}), on="mgi_id")
    counts["mouse universe: disease genes with one-to-one orthologue and characterised mutant"] = len(M)
    counts["mouse universe: AMC genes"] = int(M.in_A.sum())
    M["curv"] = M.mp_terms.map(lambda s: bool(s & T["MSP"]))
    for grp, m in [("AMC genes", M.in_A), ("other disease genes", ~M.in_A)]:
        k, n = int(M.loc[m, "curv"].sum()), int(m.sum()); p, lo, hi = wilson(k, n)
        prop.append({"label": "mouse spine curvature (MP:0004174 branch)", "group": grp, "k": k, "n": n, "prop": p, "lo": lo, "hi": hi})
    pd.DataFrame(prop).to_csv(os.path.join(out, "xs_zebrafish_proportions.csv"), index=False)
    C = M[M.curv].copy()
    counts["mouse curvature genes"] = len(C); counts["mouse curvature genes: AMC"] = int(C.in_A.sum()); counts["mouse curvature genes: other"] = int((~C.in_A).sum())
    cls = {"muscle": "M_MUSCLE", "nmj_motor_peripheral_nerve": "M_NEURO", "skeletal_other_than_curvature": "M_SKEL",
           "vertebral_other_than_curvature": "M_VERT", "connective_tissue_tendon": "M_CT"}
    for c, k in cls.items():
        C[c] = C.mp_terms.map(lambda s, S=T[k]: int(bool(s & S)))
        C["terms_" + c] = C.mp_terms.map(lambda s, S=T[k]: "|".join(sorted(s & S)))
    C["none_of_these"] = (C[["muscle", "nmj_motor_peripheral_nerve", "skeletal_other_than_curvature", "connective_tissue_tendon"]].sum(axis=1) == 0).astype(int)
    C["muscle_or_neuromuscular"] = ((C.muscle + C.nmj_motor_peripheral_nerve) > 0).astype(int)
    C["kyphosis"] = C.mp_terms.map(lambda s: int(bool(s & T["M_KYPH"]))); C["scoliosis"] = C.mp_terms.map(lambda s: int(bool(s & T["M_SCOL"])))
    C["lordosis"] = C.mp_terms.map(lambda s: int(bool(s & T["M_LORD"])))
    C["curvature_unspecified_only"] = ((C.kyphosis + C.scoliosis + C.lordosis) == 0).astype(int)
    C["curvature_terms"] = C.mp_terms.map(lambda s: "|".join(sorted(s & T["MSP"])))
    C["n_mp_terms"] = C.mp_terms.map(len)
    C["depth_typology"] = C.mp_terms.map(lambda s: len(s - T["MSP"] - {"MP:0002169"} - T["M_MUSCLE"] - T["M_NEURO"]))
    keep = ["hgnc_id", "symbol", "entrez_id", "mgi_id", "msym", "in_A", "curvature_terms", "kyphosis", "scoliosis", "lordosis",
            "curvature_unspecified_only", "muscle", "nmj_motor_peripheral_nerve", "muscle_or_neuromuscular", "skeletal_other_than_curvature",
            "vertebral_other_than_curvature", "connective_tissue_tendon", "none_of_these", "n_mp_terms", "depth_typology"] + ["terms_" + c for c in cls]
    C[keep].sort_values("symbol").to_csv(os.path.join(out, "xs_mouse_curvature_typology.csv"), index=False)
    rules2 = dict()
    na = []
    if C.in_A.sum() < 15: na.append("AMC curvature genes<15")
    if (~C.in_A).sum() < 15: na.append("other curvature genes<15")
    if C.muscle_or_neuromuscular.sum() < 10 or (1 - C.muscle_or_neuromuscular).sum() < 10: na.append("y2=1 or y2=0 genes<10")
    if na:
        p2row = {"analysis": "PART 2 TEST: AMC membership -> muscle or neuromuscular co-phenotype among mouse curvature genes", "role": "part2 primary",
                 "outcome": "mouse_muscle_or_neuromuscular", "predictor": "in_A", "n": len(C), "n_y1": int(C.muscle_or_neuromuscular.sum()),
                 "status": "not assessable", "reason": "; ".join(na)}
    else:
        p2row = fit(K, C, "muscle_or_neuromuscular", "in_A", "depth_typology", rules=rules2, cov=False, role="part2 primary",
                    label="PART 2 TEST: AMC membership -> muscle or neuromuscular co-phenotype among mouse curvature genes", outcome="mouse_muscle_or_neuromuscular")
    p2row["verdict"] = verdict(p2row); res.append(p2row)
    res.append(fit(K, C, "muscle_or_neuromuscular", "in_A", "depth_typology", rules=rules2, label="Part 2 secondary: + four M0 covariates", role="part2 secondary", outcome="mouse_muscle_or_neuromuscular"))
    res.append(fit(K, C, "muscle", "in_A", "depth_typology", rules=rules2, cov=False, label="Part 2 secondary: muscle class alone", role="part2 secondary", outcome="mouse_muscle"))
    res.append(fit(K, C, "nmj_motor_peripheral_nerve", "in_A", "depth_typology", rules=rules2, cov=False, label="Part 2 secondary: NMJ / motor neuron / peripheral nerve alone", role="part2 secondary", outcome="mouse_neuro"))
    cp = []
    for c in ["muscle", "nmj_motor_peripheral_nerve", "muscle_or_neuromuscular", "skeletal_other_than_curvature", "vertebral_other_than_curvature",
              "connective_tissue_tendon", "none_of_these", "kyphosis", "scoliosis", "lordosis", "curvature_unspecified_only"]:
        for grp, m in [("AMC genes", C.in_A), ("other disease genes", ~C.in_A)]:
            k, n = int(C.loc[m, c].sum()), int(m.sum()); p, lo, hi = wilson(k, n)
            cp.append({"class": c, "group": grp, "k": k, "n": n, "prop": p, "lo": lo, "hi": hi})
    pd.DataFrame(cp).to_csv(os.path.join(out, "xs_mouse_class_proportions.csv"), index=False)


    # ---------- POST HOC (defined after the primary result; exploratory; not pre-registered)
    from scipy.stats import fisher_exact
    M["depth_mouse"] = M.mp_terms.map(lambda s: len(s - T["MSP"] - {"MP:0002169"})); M["m_curv"] = M.curv.astype(int)
    B = Ud[["hgnc_id", "f_strict", "f_broad"]].merge(M[["hgnc_id", "m_curv", "depth_mouse"]], on="hgnc_id")
    PB = U.merge(M[["hgnc_id", "m_curv", "depth_mouse"]], on="hgnc_id")
    counts["post hoc: primary-universe genes that also have mouse data"] = len(B)
    res.append(fit(K, PB, "m_curv", "in_A", "depth_mouse", label="PH1: mouse curvature ~ AMC membership, within genes of the zebrafish primary universe with mouse data",
                   role="post hoc", outcome="mouse_spine_curvature"))
    for zcol, lab in [("f_strict", "STRICT"), ("f_broad", "BROAD")]:
        a = int(((B.m_curv == 1) & (B[zcol] == 1)).sum()); b_ = int(((B.m_curv == 1) & (B[zcol] == 0)).sum())
        c = int(((B.m_curv == 0) & (B[zcol] == 1)).sum()); d_ = int(((B.m_curv == 0) & (B[zcol] == 0)).sum())
        o, p = fisher_exact([[a, b_], [c, d_]])
        counts[f"post hoc PH2 {lab}: mouse+/zf+, mouse+/zf-, mouse-/zf+, mouse-/zf-"] = f"{a}, {b_}, {c}, {d_}"
        res.append({"analysis": f"PH2: cross-species label agreement, mouse curvature vs zebrafish {lab} (Fisher exact, sample odds ratio)",
                    "role": "post hoc", "outcome": f"zf_{lab.lower()}", "predictor": "mouse_spine_curvature", "status": "assessed", "reason": "",
                    "n": len(B), "n_y1": a + c, "odds_ratio": o, "p_two_sided": p})

    # PH3: ascertainment diagnostic - examined after 14 dpf (non-curvature statement at >= 336 h), AMC vs other genes
    a = int(Ud[Ud.in_A].f_late_noncurv.sum()); b_ = int(Ud.in_A.sum()); c = int(Ud[~Ud.in_A].f_late_noncurv.sum()); e = int((~Ud.in_A).sum())
    o, p = fisher_exact([[a, b_ - a], [c, e - c]])
    counts["post hoc PH3: genes with a non-curvature phenotype recorded at >= 14 dpf, AMC"] = f"{a} of {b_}"
    counts["post hoc PH3: genes with a non-curvature phenotype recorded at >= 14 dpf, other"] = f"{c} of {e}"
    res.append({"analysis": "PH3: AMC membership -> any non-curvature zebrafish phenotype recorded at >= 14 dpf (Fisher exact, sample odds ratio)",
                "role": "post hoc", "outcome": "zf_examined_late", "predictor": "in_A", "status": "assessed", "reason": "", "n": len(Ud),
                "n_y1": a + c, "n_amc": b_, "n_y1_amc": a, "n_other": e, "n_y1_other": c, "odds_ratio": o, "p_two_sided": p})
    # PH4: primary model restricted to genes examined at >= 14 dpf (late flag excludes curvature statements)
    res.append(fit(K, U[U.f_late_noncurv == 1], "f_strict", "in_A", "depth_main", label="PH4: primary model within genes examined at >= 14 dpf",
                   role="post hoc", outcome="zf_strict"))

    R = pd.DataFrame(res)
    cols = ["analysis", "role", "outcome", "predictor", "status", "reason", "verdict", "n", "n_y1", "n_amc", "n_y1_amc", "n_other", "n_y1_other",
            "odds_ratio", "ci_low", "ci_high", "p_two_sided", "p_one_sided_or_gt_1", "beta", "se", "n_iter"]
    R = R.reindex(columns=cols)
    R.to_csv(os.path.join(out, "xs_results.csv"), index=False)
    pd.DataFrame({"count": list(counts.keys()), "value": list(counts.values())}).to_csv(os.path.join(out, "xs_counts.csv"), index=False)
    return R, counts


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--kit", default="xs_work/kit"); ap.add_argument("--raw", default="xs_work/raw"); ap.add_argument("--out", default=".")
    a = ap.parse_args()
    R, counts = main(a.kit, a.raw, a.out)
    pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 70)
    for k, v in counts.items(): print(f"{k}: {v}")
    print(R[["analysis", "status", "n", "n_y1", "n_y1_amc", "n_amc", "odds_ratio", "ci_low", "ci_high", "p_two_sided", "p_one_sided_or_gt_1", "verdict"]].to_string(index=False))
