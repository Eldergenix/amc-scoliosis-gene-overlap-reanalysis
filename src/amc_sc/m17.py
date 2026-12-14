"""M17 runner: cross-species phenotype label (zebrafish / mouse spine curvature of orthologues).

Run with ``python scripts/run_milestone.py m17``.  Works offline from the cache (data/raw/external/); the sources are
fetched with ``amc_sc.modelorg.fetch_all()``.  Design and the single primary test: CHANGELOG_m17.md, sections 0-1
(logged before any model-organism table was merged with the gene lists).
"""
from __future__ import annotations

import json
import math

import numpy as np
import pandas as pd
from scipy import stats as st

from . import PROCESSED, REPO_ROOT, RESULTS, SEED
from . import covariates as C
from . import firthx as FX
from . import hygiene as H
from . import m0 as M0
from . import modelorg as MO

OUT = RESULTS / "m17"
LABELS_FILE = PROCESSED / "m17_model_organism_spine_labels.parquet"
FOLLOWUP_DIR = REPO_ROOT / "data" / "external" / "followup"
DESIGN_LOGGED_UTC = "2026-11-30T08:07:58+00:00"
DESIGN_DRAFT_UTC = "2026-11-30T07:46:46+00:00"
COVARS = M0.COVARS
MIN_LABEL = 10              # minimum number of genes with x = 1 and with x = 0
MIN_GROUP = 30              # minimum number of genes per partition group
N_DRAWS = 10_000
POWER_GRID = np.round(np.arange(1.1, 10.0001, 0.1), 1)
GROUPS = {"intersection": "amc_sc_intersection", "amc_only": "amc_only", "scoliosis_only": "scoliosis_only"}
QUESTION = ("Do orthologues of intersection genes show spine-curvature phenotypes in zebrafish and mouse more often "
            "than orthologues of AMC-only genes?")
PRIMARY_STATEMENT = (
    "Among AMC genes with at least one characterised mutant in mouse (MGI) or zebrafish (ZFIN stable mutants), genes "
    "whose orthologue has a spine-curvature phenotype (mouse: MP:0004174 and descendants; zebrafish: strict axial "
    "curvature) are more often intersection genes than AMC-only genes: Firth logistic regression of intersection "
    "membership on the phenotype label, adjusted for the M0 covariates (log CDS length, log publication count, tau, "
    "LOEUF); odds ratio with 95% profile-penalized-likelihood interval; one-sided penalized likelihood-ratio test "
    "(H1: odds ratio > 1). Supported if one-sided p < 0.05 and odds ratio > 1. Not assessable if fewer than 10 genes "
    "carry the label, fewer than 10 lack it, or either group has fewer than 30 genes.")
CAVEATS = [
    "Model-organism curators and human case reports are not independent: a gene known for human scoliosis is more "
    "likely to be examined and annotated for spine phenotypes in animals. Only the IMPC label comes from a "
    "hypothesis-free screen.",
    "The union label is driven by mouse; the zebrafish component has few events.",
    "'Characterised' means at least one curated phenotype annotation of a mutant; in zebrafish the gene-level file "
    "holds abnormal statements only, so mutants found normal are not counted as characterised.",
    "AMC-only means 'not annotated with scoliosis in the 2021 catalogue'; a missing scoliosis annotation is "
    "predictable from a gene's phenotype profile, so AMC-only genes are not verified negatives.",
    "Mouse spine curvature is mostly kyphosis; embryonic-lethal mutants cannot show postnatal curvature.",
    "Marginal counts for AMC genes as a whole (mouse 66 of 411, zebrafish 10 of 158) were known from a separate "
    "session before the design was logged; no count by partition had been computed.",
    "Raw p-value; multiplicity across the Tier 3 family is handled by the lead.",
]


# ---------------------------------------------------------------------------------------------------------- helpers
def _clean(o):
    """JSON-safe copy: numpy scalars to Python, non-finite floats to None."""
    if isinstance(o, dict):
        return {str(k): _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, (np.bool_, bool)):
        return bool(o)
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, (np.floating, float)):
        f = float(o)
        return f if math.isfinite(f) else None
    if isinstance(o, np.ndarray):
        return [_clean(v) for v in o.tolist()]
    return o


def _dump(path, obj):
    path.write_text(json.dumps(_clean(obj), indent=2) + "\n")


def _hgnc_sort(df: pd.DataFrame) -> pd.DataFrame:
    return df.sort_values("hgnc_id", key=lambda s: s.str[5:].astype(int)).reset_index(drop=True)


def wilson(k: int, n: int, z: float = 1.959963984540054) -> tuple[float, float]:
    """Wilson score interval for a binomial proportion."""
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    den = 1 + z * z / n
    mid = (p + z * z / (2 * n)) / den
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return (max(0.0, mid - half), min(1.0, mid + half))


def one_sided_p(p_two: float, beta: float) -> float:
    """One-sided p for H1: beta > 0 from a two-sided likelihood-ratio p-value."""
    return p_two / 2 if beta > 0 else 1 - p_two / 2


def cohen_kappa(a: np.ndarray, b: np.ndarray) -> float:
    a, b = np.asarray(a, bool), np.asarray(b, bool)
    n = len(a)
    if n == 0:
        return float("nan")
    po = float((a == b).mean())
    pe = float(a.mean() * b.mean() + (1 - a.mean()) * (1 - b.mean()))
    return float("nan") if pe == 1 else (po - pe) / (1 - pe)


# ----------------------------------------------------------------------------------------------------------- labels
def build_labels() -> tuple[pd.DataFrame, dict]:
    """Human-gene label table (all HGNC protein-coding genes plus all list genes; no list-membership column)."""
    mp_hdr, mp = MO.parse_obo(MO.path("mgi/MPheno_OBO.ontology"))
    pato_hdr, pato = MO.parse_obo(MO.path("pato/pato.obo"))
    zfa_items, zfa_rel = MO.load_zfa()
    stages = MO.load_stages()
    check = MO.verify_term_names(mp, pato, zfa_items, stages)
    if not check["ok"]:
        raise RuntimeError(f"ontology IDs of the design do not match the cached ontologies: {check['problems']}")
    spine_mp = MO.mp_spine_terms(mp)
    if set(spine_mp) != set(MO.MP_SPINE_EXPECTED):
        raise RuntimeError("closure of MP:0004174 differs from the term set fixed in the design")
    spine_sets = MO.zfa_spine_entities(zfa_rel)

    # mouse
    mpairs = MO.load_mouse_orthology()
    gp = MO.load_mgi_genepheno()
    mg = MO.mouse_gene_labels(gp, spine_mp)
    mg_pm = MO.mouse_gene_labels(gp, spine_mp, pmid_only=True).rename(
        columns={"characterised": "characterised_pmid", "spine": "spine_pmid"})[
        ["mgi_id", "characterised_pmid", "spine_pmid"]]
    impc = MO.load_impc(spine_mp).rename(columns={"spine": "impc_spine", "spine_terms": "impc_spine_terms",
                                                  "xray_done": "impc_xray_done"})
    mouse = mg.merge(mg_pm, on="mgi_id", how="outer").merge(impc, on="mgi_id", how="outer")
    hm = MO.to_human(mouse, mpairs, "mgi_id",
                     ["characterised", "spine", "characterised_pmid", "spine_pmid", "impc_xray_done", "impc_spine"],
                     ["n_annotations"], ["spine_terms", "impc_spine_terms"])
    hm = hm.rename(columns={"n_orthologues": "mouse_n_orthologues", "one_to_one": "mouse_one_to_one",
                            "orthologue_ids": "mouse_orthologue_ids", "characterised": "mouse_characterised",
                            "spine": "mouse_spine", "n_annotations": "mouse_n_annotations",
                            "spine_terms": "mouse_spine_terms", "characterised_pmid": "mouse_characterised_pmid",
                            "spine_pmid": "mouse_spine_pmid"})
    # zebrafish
    zpairs = MO.load_zfin_orthology()
    pg = MO.load_zfin_phenotype()
    fish_class = MO.fish_evidence_class(MO.load_fish_components())
    cs = MO.classify_statements(pg, spine_sets, stages)
    zs = MO.zfish_gene_labels(cs, fish_class, stable_only=True)
    za = MO.zfish_gene_labels(cs, fish_class, stable_only=False)
    ren = {"characterised": "zfish_characterised", "n_annotations": "zfish_n_annotations",
           "strict": "zfish_spine_strict", "broad": "zfish_spine_broad", "strict_72h": "zfish_spine_strict_72h",
           "strict_720h": "zfish_spine_strict_720h", "vertebral_only": "zfish_spine_vertebral_only",
           "strict_terms": "zfish_spine_terms"}
    hz = MO.to_human(zs, zpairs, "zfin_id", ["characterised", *MO.ZF_LABELS], ["n_annotations"], ["strict_terms"],
                     term_sep=";").rename(columns={"n_orthologues": "zfish_n_orthologues",
                                                   "one_to_one": "zfish_one_to_one",
                                                   "orthologue_ids": "zfish_orthologue_ids", **ren})
    hza = MO.to_human(za, zpairs, "zfin_id", ["characterised", "strict", "broad"], ["n_annotations"], [],
                      term_sep=";")[["hgnc_id", "characterised", "strict", "broad", "n_annotations"]].rename(
        columns={"characterised": "zfish_all_characterised", "strict": "zfish_all_spine_strict",
                 "broad": "zfish_all_spine_broad", "n_annotations": "zfish_all_n_annotations"})

    hgnc = H.load_hgnc()
    lists = pd.read_parquet(PROCESSED / "harmonized_gene_sets.parquet", columns=["hgnc_id"])
    uni = hgnc[(hgnc["locus_group"] == "protein-coding gene") | hgnc["hgnc_id"].isin(lists["hgnc_id"])]
    lab = uni[["hgnc_id", "symbol", "locus_group", "entrez_id"]].rename(columns={"symbol": "approved_symbol"})
    lab = lab.merge(hm, on="hgnc_id", how="left").merge(hz, on="hgnc_id", how="left").merge(hza, on="hgnc_id",
                                                                                             how="left")
    for c in lab.columns:
        if c.endswith("_n_orthologues") or c.endswith("_n_annotations"):
            lab[c] = lab[c].fillna(0).astype(int)
        elif c.endswith("_terms") or c.endswith("_orthologue_ids"):
            lab[c] = lab[c].fillna("")
        elif c not in ("hgnc_id", "approved_symbol", "locus_group", "entrez_id"):
            lab[c] = lab[c].eq(True)
    lab["any_characterised"] = lab["mouse_characterised"] | lab["zfish_characterised"]
    lab["any_spine"] = (lab["mouse_characterised"] & lab["mouse_spine"]) | \
                       (lab["zfish_characterised"] & lab["zfish_spine_strict"])
    lab = _hgnc_sort(lab)
    if not lab["hgnc_id"].is_unique:
        raise RuntimeError("label table is not unique by hgnc_id")

    # orthology QA against the HGNC complete set (mgd_id column); not used for the labels
    hg = pd.read_csv(H.HGNC_FILE, sep="\t", dtype=str, usecols=["hgnc_id", "mgd_id", "status"], low_memory=False)
    hg = hg[(hg["status"] == "Approved") & hg["mgd_id"].notna()]
    hg = hg.assign(mgi_id=hg["mgd_id"].str.split("|")).explode("mgi_id")
    a = set(map(tuple, mpairs[mpairs["hgnc_id"].isin(lab["hgnc_id"])][["hgnc_id", "mgi_id"]].to_numpy()))
    b = set(map(tuple, hg[hg["hgnc_id"].isin(lab["hgnc_id"])][["hgnc_id", "mgi_id"]].to_numpy()))
    meta = {
        "term_sets": {
            "mouse_spine_mp_terms": spine_mp,
            "zebrafish_curvature_pato_terms": MO.PATO_CURVATURE,
            "zebrafish_excluded_pato_terms": MO.PATO_EXCLUDED,
            "zebrafish_vertebral_entities": {i: n for i, n in sorted(
                (i, dict(zip(zfa_items["zfa_id"], zfa_items["name"])).get(i)) for i in spine_sets["vertebral"])},
            "zebrafish_notochord_entities": {i: n for i, n in sorted(
                (i, dict(zip(zfa_items["zfa_id"], zfa_items["name"])).get(i)) for i in spine_sets["notochord"])},
            "zebrafish_body_entities": MO.ZFA_BODY,
            "vertebral_period_begin_h": MO.VERTEBRAL_PERIOD_H,
            "stage_variants_h": list(MO.STAGE_VARIANTS_H),
            "mp_ontology_version": mp_hdr.get("data-version"), "pato_version": pato_hdr.get("data-version"),
            "impc_release": MO.IMPC_RELEASE,
        },
        "source_counts": {
            "mgi_genepheno_rows_after_marker_split": int(len(gp)),
            "mgi_markers_with_annotation": int(mg["mgi_id"].nunique()),
            "mgi_markers_with_spine_curvature": int(mg["spine"].sum()),
            "impc_markers_xray_done": int(impc["impc_xray_done"].sum()),
            "impc_markers_spine_call": int(impc["impc_spine"].sum()),
            "zfin_statements": int(len(pg)),
            "zfin_statements_by_fish_class": {k: int(v) for k, v in
                                              pg["fish_id"].map(fish_class).fillna("other").value_counts()
                                              .sort_index().items()},
            "zfin_genes_stable_mutant_statement": int(len(zs)),
            "zfin_genes_strict_curvature_stable": int(zs["strict"].sum()),
            "zfin_genes_broad_curvature_stable": int(zs["broad"].sum()),
            "zfin_curvature_statements_stable_by_entity_class": {
                k: int(v) for k, v in cs[cs["is_q"] & (cs["fish_id"].map(fish_class) == "stable_mutant")]
                ["entity_class"].value_counts().sort_index().items()},
            "mouse_orthology_pairs": int(len(mpairs)), "zebrafish_orthology_pairs": int(len(zpairs)),
        },
        "orthology_qa": {"pairs_mgi_alliance_report": len(a), "pairs_hgnc_mgd_id": len(b), "shared": len(a & b),
                         "only_mgi_report": len(a - b), "only_hgnc": len(b - a),
                         "jaccard": len(a & b) / len(a | b) if a | b else None},
    }
    return lab, meta


# ------------------------------------------------------------------------------------------------------- contrasts
def contrast(frame: pd.DataFrame, x_col: str, analysis: str, role: str, label: str, restriction: str,
             extra: list[str] | None = None) -> list[dict]:
    """Unadjusted and M0-covariate-adjusted Firth contrast of intersection (1) vs AMC-only (0) on a binary label.

    ``frame``: AMC genes already restricted to the 'characterised' set, with M0 raw covariates, ``y`` and ``x_col``.
    The M0 design (complete cases, z-scores within the analysis set) is built here.  ``extra`` = names of additional
    raw count columns entered as z-scored log10(1 + count).  Below the pre-set minimum sizes only counts are
    returned ('not assessable')."""
    d = M0.design(frame)
    y = d["y"].to_numpy(float)
    x = d[x_col].to_numpy(float)
    base = {"analysis": analysis, "role": role, "label": label, "restriction": restriction,
            "n": int(len(d)), "n_dropped_incomplete_covariates": int(len(frame) - len(d)),
            "n_intersection": int(y.sum()), "n_amc_only": int((1 - y).sum()),
            "n_label1": int(x.sum()), "n_label1_intersection": int((x * y).sum()),
            "n_label1_amc_only": int((x * (1 - y)).sum())}
    base["share_label1_intersection"] = base["n_label1_intersection"] / base["n_intersection"] \
        if base["n_intersection"] else np.nan
    base["share_label1_amc_only"] = base["n_label1_amc_only"] / base["n_amc_only"] if base["n_amc_only"] else np.nan
    reasons = []
    if base["n_label1"] < MIN_LABEL:
        reasons.append(f"{base['n_label1']} genes with the label (< {MIN_LABEL})")
    if base["n"] - base["n_label1"] < MIN_LABEL:
        reasons.append(f"{base['n'] - base['n_label1']} genes without the label (< {MIN_LABEL})")
    if min(base["n_intersection"], base["n_amc_only"]) < MIN_GROUP:
        reasons.append(f"a partition group has fewer than {MIN_GROUP} genes")
    models = [("unadjusted", []), ("adjusted", list(COVARS))]
    zextra = []
    for c in extra or []:
        v = np.log10(1 + d[c].astype(float))
        sd = v.std(ddof=0)
        d["z_log_" + c] = (v - v.mean()) / sd if sd > 0 else 0.0
        if sd > 0:
            zextra.append("z_log_" + c)
    if extra:
        models.append(("adjusted_plus_intensity", list(COVARS) + zextra))
    rows = []
    for tag, cv in models:
        r = {**base, "model": tag, "covariates": "+".join(cv), "assessable": not reasons,
             "reason_not_assessable": "; ".join(reasons), "odds_ratio": np.nan, "ci95_low": np.nan,
             "ci95_high": np.nan, "beta": np.nan, "se_wald": np.nan, "p_two_sided": np.nan, "p_one_sided": np.nan}
        if not reasons:
            X = d[["const"] + cv].assign(x=x)
            try:
                t = FX.firth_table(X, y, ["x"]).iloc[0]
                r.update({"odds_ratio": t["odds_ratio"], "ci95_low": t["ci95_low"], "ci95_high": t["ci95_high"],
                          "beta": t["beta"], "se_wald": t["se_wald"], "p_two_sided": t["p_plrt"],
                          "p_one_sided": one_sided_p(t["p_plrt"], t["beta"])})
            except (FX.FirthNotConverged, np.linalg.LinAlgError) as exc:
                r.update({"assessable": False, "reason_not_assessable": f"not estimable: {exc}"})
        rows.append(r)
    return rows


def group_table(lab: pd.DataFrame, specs: list[tuple[str, str, str]]) -> pd.DataFrame:
    """Share of genes with a label among characterised genes, per gene group (Wilson intervals)."""
    rows = []
    for label, char_col, x_col in specs:
        for g in ("intersection", "amc_only", "scoliosis_only", "background"):
            s = lab[lab["group"] == g]
            c = s[s[char_col]]
            k, n = int(c[x_col].sum()), int(len(c))
            lo, hi = wilson(k, n)
            rows.append({"label": label, "group": g, "n_genes": int(len(s)), "n_characterised": n, "n_label1": k,
                         "share": k / n if n else np.nan, "wilson95_low": lo, "wilson95_high": hi})
    return pd.DataFrame(rows)


def pub_bins(counts: pd.Series, n_bins: int = 10) -> pd.Series:
    """Decile bin (0..n_bins-1) of a publication count within the given set (ties share a bin; rank-based)."""
    r = counts.rank(method="average", pct=True)
    return np.minimum((r * n_bins).astype(int), n_bins - 1)


def random_background(lab: pd.DataFrame, specs: list[tuple[str, str, str]], rng: np.random.Generator,
                      n_draws: int = N_DRAWS) -> pd.DataFrame:
    """Random-background context: number of label-positive genes in random sets of characterised background genes of
    the same size as each list group, unmatched and matched on publication-count decile.

    Drawing k genes without replacement from a pool with G positives and counting positives is simulated exactly with
    a hypergeometric variate (per decile bin for the matched version; a bin with fewer background genes than needed
    is sampled with replacement, i.e. binomially)."""
    rows = []
    for label, char_col, x_col in specs:
        c = lab[lab[char_col]].copy()
        c["bin"] = pub_bins(c["pubmed_count"])
        bg = c[c["group"] == "background"]
        G, N = int(bg[x_col].sum()), int(len(bg))
        for g in ("intersection", "amc_only", "scoliosis_only"):
            s = c[c["group"] == g]
            k, obs = int(len(s)), int(s[x_col].sum())
            base = {"label": label, "group": g, "n_group_characterised": k, "observed_label1": obs,
                    "n_background_characterised": N, "n_background_label1": G, "n_draws": n_draws}
            if k == 0 or N == 0 or k > N:
                rows.append({**base, "matching": "none", "null_mean": np.nan, "null_p2_5": np.nan,
                             "null_p97_5": np.nan, "p_upper_empirical": np.nan, "bins_with_replacement": 0})
                continue
            null = rng.hypergeometric(G, N - G, k, size=n_draws)
            rows.append({**base, "matching": "none", "null_mean": float(null.mean()),
                         "null_p2_5": float(np.percentile(null, 2.5)), "null_p97_5": float(np.percentile(null, 97.5)),
                         "p_upper_empirical": float((1 + (null >= obs).sum()) / (1 + n_draws)),
                         "bins_with_replacement": 0})
            tot = np.zeros(n_draws, dtype=np.int64)
            with_repl = 0
            for b in range(10):
                kb = int((s["bin"] == b).sum())
                if kb == 0:
                    continue
                pool = bg[bg["bin"] == b]
                Nb, Gb = int(len(pool)), int(pool[x_col].sum())
                if Nb == 0:
                    with_repl += 1          # no background gene in this bin: contributes no positives (noted)
                    continue
                if kb <= Nb:
                    tot += rng.hypergeometric(Gb, Nb - Gb, kb, size=n_draws)
                else:
                    with_repl += 1
                    tot += rng.binomial(kb, Gb / Nb, size=n_draws)
            rows.append({**base, "matching": "publication_decile", "null_mean": float(tot.mean()),
                         "null_p2_5": float(np.percentile(tot, 2.5)), "null_p97_5": float(np.percentile(tot, 97.5)),
                         "p_upper_empirical": float((1 + (tot >= obs).sum()) / (1 + n_draws)),
                         "bins_with_replacement": with_repl})
    return pd.DataFrame(rows)


def background_contrasts(lab: pd.DataFrame, specs: list[tuple[str, str, str]]) -> pd.DataFrame:
    """Exploratory: Firth regression of the label on list-group indicators (reference: background) with
    z-scored log10(1 + publication count), among characterised genes."""
    rows = []
    for label, char_col, x_col in specs:
        c = lab[lab[char_col]]
        yv = c[x_col].to_numpy(float)
        v = np.log10(1 + c["pubmed_count"].astype(float))
        X = pd.DataFrame({"const": 1.0, "z_log_pubmed": ((v - v.mean()) / v.std(ddof=0)).to_numpy()})
        terms = []
        for g in ("intersection", "amc_only", "scoliosis_only"):
            X[g] = (c["group"] == g).to_numpy(float)
            terms.append(g)
        ok = yv.sum() >= MIN_LABEL and all(X[g].sum() >= MIN_GROUP for g in terms)
        for adj, cols in (("unadjusted", ["const"] + terms), ("publication_adjusted", list(X.columns))):
            if ok:
                try:
                    tab = FX.firth_table(X[cols], yv, terms).set_index("term")
                except (FX.FirthNotConverged, np.linalg.LinAlgError):
                    tab = None
            else:
                tab = None
            for g in terms:
                r = {"label": label, "group_vs_background": g, "model": adj, "n": int(len(c)),
                     "n_label1": int(yv.sum()), "n_group": int(X[g].sum()),
                     "n_group_label1": int((X[g].to_numpy() * yv).sum()), "assessable": tab is not None,
                     "odds_ratio": np.nan, "ci95_low": np.nan, "ci95_high": np.nan, "p_two_sided": np.nan}
                if tab is not None:
                    r.update({"odds_ratio": tab.loc[g, "odds_ratio"], "ci95_low": tab.loc[g, "ci95_low"],
                              "ci95_high": tab.loc[g, "ci95_high"], "p_two_sided": tab.loc[g, "p_plrt"]})
                rows.append(r)
    return pd.DataFrame(rows)


def followup_agreement(lab: pd.DataFrame) -> pd.DataFrame:
    """QA: agreement with the label tables of the follow-up session (list-membership columns are never read)."""
    rows = []
    # (file, their label column, their 'characterised' column or a name absent from the file, my label, my filter).
    # m8c2 table: one row per AMC gene with a one-to-one mouse orthologue and a characterised MGI mutant ('m_spine' =
    # MP:0004174 branch).  xs table: one row per disease gene of that session's zebrafish universe ('f_strict' =
    # strict post-embryonic curvature in stable mutants).  Column 'in_A' and all predictor columns are not read.
    spec = [("m8c2_mouse_labels_amc.csv", "m_spine", "-", "mouse_spine", "mouse_characterised", None),
            ("xs_zebrafish_labels.csv", "f_strict", "-", "zfish_spine_strict", "zfish_characterised", None)]
    for fname, their_x, their_char, my_x, my_char, _ in spec:
        p = FOLLOWUP_DIR / fname
        if not p.exists():
            rows.append({"table": fname, "status": "file not present", "n_common": np.nan})
            continue
        hdr = pd.read_csv(p, nrows=0).columns.tolist()
        need = [c for c in ("hgnc_id", their_x, their_char) if c in hdr]
        if "hgnc_id" not in hdr or their_x not in hdr:
            rows.append({"table": fname, "status": f"expected columns missing ({their_x})", "n_common": np.nan})
            continue
        t = pd.read_csv(p, usecols=need)
        for c in (their_x, their_char):
            if c in t.columns:
                t[c] = t[c].astype(str).str.lower().isin(["true", "1", "1.0"])
        m = t.merge(lab[["hgnc_id", my_x, my_char]], on="hgnc_id", how="inner", validate="one_to_one")
        row = {"table": fname, "status": "compared", "n_their_rows": int(len(t)), "n_common": int(len(m)),
               "n_common_characterised_here": int(m[my_char].sum())}
        if their_char not in m.columns:
            m = m[m[my_char]]
        if their_char in m.columns:
            row.update({"characterised_both": int((m[their_char] & m[my_char]).sum()),
                        "characterised_only_theirs": int((m[their_char] & ~m[my_char]).sum()),
                        "characterised_only_mine": int((~m[their_char] & m[my_char]).sum())})
            m = m[m[their_char] & m[my_char]]
        row.update({"n_compared_labels": int(len(m)), "label_both": int((m[their_x] & m[my_x]).sum()),
                    "label_only_theirs": int((m[their_x] & ~m[my_x]).sum()),
                    "label_only_mine": int((~m[their_x] & m[my_x]).sum()),
                    "label_neither": int((~m[their_x] & ~m[my_x]).sum()),
                    "cohen_kappa": cohen_kappa(m[their_x].to_numpy(), m[my_x].to_numpy())})
        rows.append(row)
    return pd.DataFrame(rows)


# -------------------------------------------------------------------------------------------------------------- run
def run() -> dict:
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    lab, meta = build_labels()
    lab.drop(columns=["entrez_id"]).to_parquet(LABELS_FILE, index=False)

    # ---- join with the M0 partition and covariates (first join of outcome and predictor tables)
    cov = pd.read_parquet(PROCESSED / "gene_covariates.parquet")
    part = cov[["hgnc_id", "partition", "in_A", "in_S", "pubmed_count", "cds_length", "LOEUF", "gtex_tau"]]
    amc = part[part["in_A"]].merge(lab.drop(columns=["entrez_id"]), on="hgnc_id", how="left", validate="one_to_one")
    if amc["approved_symbol"].isna().any():
        raise RuntimeError("AMC gene missing from the label table")
    amc["y"] = (amc["partition"] == "amc_sc_intersection").astype(float)
    if not (amc["y"] == amc["in_S"].astype(float)).all():
        raise RuntimeError("in_S and partition disagree")
    amc = _hgnc_sort(amc)

    # union variants
    amc["union_all_characterised"] = amc["mouse_characterised"] | amc["zfish_all_characterised"]
    amc["union_all_spine"] = (amc["mouse_characterised"] & amc["mouse_spine"]) | \
                             (amc["zfish_all_characterised"] & amc["zfish_all_spine_strict"])
    m11 = amc["mouse_characterised"] & amc["mouse_one_to_one"]
    z11 = amc["zfish_characterised"] & amc["zfish_one_to_one"]
    amc["union_1to1_characterised"] = m11 | z11
    amc["union_1to1_spine"] = (m11 & amc["mouse_spine"]) | (z11 & amc["zfish_spine_strict"])
    amc["mouse_1to1_characterised"], amc["zfish_1to1_characterised"] = m11, z11
    amc["union_pmid_characterised"] = amc["mouse_characterised_pmid"] | amc["zfish_characterised"]
    amc["union_pmid_spine"] = (amc["mouse_characterised_pmid"] & amc["mouse_spine_pmid"]) | \
                              (amc["zfish_characterised"] & amc["zfish_spine_strict"])

    plan = [  # analysis, role, label, characterised column, label column, extra intensity columns
        ("P", "primary", "union: mouse (MGI) or zebrafish strict (stable mutants)", "any_characterised", "any_spine",
         ["mouse_n_annotations", "zfish_n_annotations"]),
        ("S1", "secondary", "mouse (MGI), MP:0004174 closure", "mouse_characterised", "mouse_spine",
         ["mouse_n_annotations"]),
        ("S2", "secondary", "zebrafish strict, stable mutants", "zfish_characterised", "zfish_spine_strict",
         ["zfish_n_annotations"]),
        ("S2b", "secondary", "zebrafish broad (any stage), stable mutants", "zfish_characterised",
         "zfish_spine_broad", None),
        ("S2c-72h", "secondary", "zebrafish strict with 72 h body threshold", "zfish_characterised",
         "zfish_spine_strict_72h", None),
        ("S2c-720h", "secondary", "zebrafish strict with 720 h body threshold", "zfish_characterised",
         "zfish_spine_strict_720h", None),
        ("S2c-vertebral", "secondary", "zebrafish vertebral-column-only (no notochord)", "zfish_characterised",
         "zfish_spine_vertebral_only", None),
        ("S3", "secondary", "mouse IMPC X-ray screen", "impc_xray_done", "impc_spine", None),
        ("S4-zfish", "secondary", "zebrafish strict, all fish (morphants and F0 included)",
         "zfish_all_characterised", "zfish_all_spine_strict", None),
        ("S4-zfish-broad", "secondary", "zebrafish broad, all fish (morphants and F0 included)",
         "zfish_all_characterised", "zfish_all_spine_broad", None),
        ("S4-union", "secondary", "union with zebrafish all fish", "union_all_characterised", "union_all_spine",
         None),
        ("S7-union", "secondary", "union, one-to-one orthologues only", "union_1to1_characterised",
         "union_1to1_spine", None),
        ("S7-mouse", "secondary", "mouse (MGI), one-to-one orthologues only", "mouse_1to1_characterised",
         "mouse_spine", None),
        ("S7-zfish", "secondary", "zebrafish strict, one-to-one orthologues only", "zfish_1to1_characterised",
         "zfish_spine_strict", None),
        ("S10-mouse", "secondary", "mouse (MGI), rows with PubMed ID only", "mouse_characterised_pmid",
         "mouse_spine_pmid", None),
        ("S10-union", "secondary", "union with mouse rows with PubMed ID only", "union_pmid_characterised",
         "union_pmid_spine", None),
    ]
    rows = []
    for analysis, role, label, char_col, x_col, extra in plan:
        sub = amc[amc[char_col]]
        rows += contrast(sub, x_col, analysis, role, label, f"AMC genes with {char_col}", extra)
    con = pd.DataFrame(rows)
    con.loc[(con["analysis"] == "P") & (con["model"] != "adjusted"), "role"] = "primary (companion model)"
    con.to_csv(OUT / "contrasts.csv", index=False)

    # ---- per-gene AMC table
    keep = ["hgnc_id", "approved_symbol", "partition", "mouse_n_orthologues", "mouse_one_to_one",
            "mouse_characterised", "mouse_n_annotations", "mouse_spine", "mouse_spine_terms",
            "mouse_characterised_pmid", "mouse_spine_pmid", "impc_xray_done", "impc_spine", "impc_spine_terms",
            "zfish_n_orthologues", "zfish_one_to_one", "zfish_characterised", "zfish_n_annotations",
            "zfish_spine_strict", "zfish_spine_broad", "zfish_spine_terms", "zfish_all_characterised",
            "zfish_all_spine_strict", "zfish_all_spine_broad", "any_characterised", "any_spine"]
    d_primary = M0.design(amc[amc["any_characterised"]])
    amc_out = amc[keep].copy()
    amc_out["in_primary_analysis_set"] = amc_out["hgnc_id"].isin(d_primary["hgnc_id"])
    amc_out.to_csv(OUT / "amc_gene_labels.csv", index=False)

    # ---- context: all list groups and background
    grp = pd.read_parquet(PROCESSED / "harmonized_gene_sets.parquet", columns=["hgnc_id", "partition"])
    inv = {v: k for k, v in GROUPS.items()}
    allg = lab.merge(grp, on="hgnc_id", how="left")
    allg["group"] = allg["partition"].map(inv).fillna("background")
    allg = allg[(allg["group"] != "background") | (allg["locus_group"] == "protein-coding gene")].copy()
    pm = C.pubmed_counts()
    pm["entrez_id"] = pm["entrez_id"].astype(str)
    allg = allg.merge(pm[["entrez_id", "pubmed_count"]], on="entrez_id", how="left")
    allg["pubmed_count"] = allg["pubmed_count"].fillna(0).astype(int)
    allg = _hgnc_sort(allg)
    specs = [("union", "any_characterised", "any_spine"), ("mouse_mgi", "mouse_characterised", "mouse_spine"),
             ("zebrafish_strict", "zfish_characterised", "zfish_spine_strict"),
             ("zebrafish_broad", "zfish_characterised", "zfish_spine_broad"),
             ("mouse_impc_xray", "impc_xray_done", "impc_spine"),
             ("zebrafish_strict_all_fish", "zfish_all_characterised", "zfish_all_spine_strict")]
    gt = group_table(allg, specs)
    gt.to_csv(OUT / "group_proportions.csv", index=False)
    rb = random_background(allg, specs, rng)
    rb.to_csv(OUT / "random_background.csv", index=False)
    bc = background_contrasts(allg, specs[:5])
    bc.to_csv(OUT / "background_contrasts_exploratory.csv", index=False)

    # ---- S8 mouse term breakdown
    tb = []
    mc = allg[allg["mouse_characterised"]]
    for tid, tname in meta["term_sets"]["mouse_spine_mp_terms"].items():
        has = mc["mouse_spine_terms"].str.split("|").map(lambda v: tid in v)
        for g in ("intersection", "amc_only", "scoliosis_only", "background"):
            s = mc["group"] == g
            tb.append({"mp_id": tid, "mp_name": tname, "group": g, "n_characterised": int(s.sum()),
                       "n_genes_with_term": int((has & s).sum()),
                       "share": float((has & s).sum() / s.sum()) if s.sum() else np.nan})
    pd.DataFrame(tb).to_csv(OUT / "mouse_term_breakdown.csv", index=False)

    # ---- S9 cross-species agreement
    ag = []
    for uni_name, s in (("amc_genes", allg[allg["group"].isin(["intersection", "amc_only"])]),
                        ("all_list_genes", allg[allg["group"] != "background"]), ("all_genes", allg)):
        b = s[s["mouse_characterised"] & s["zfish_characterised"]]
        m_, z_ = b["mouse_spine"].to_numpy(), b["zfish_spine_strict"].to_numpy()
        ag.append({"universe": uni_name, "n_characterised_both": int(len(b)), "both": int((m_ & z_).sum()),
                   "mouse_only": int((m_ & ~z_).sum()), "zebrafish_only": int((~m_ & z_).sum()),
                   "neither": int((~m_ & ~z_).sum()), "cohen_kappa": cohen_kappa(m_, z_)})
    pd.DataFrame(ag).to_csv(OUT / "species_agreement.csv", index=False)

    # ---- S11 power at the observed margins (unadjusted 2 x 2 Firth test, two-sided alpha 0.05)
    prim = con[(con["analysis"] == "P") & (con["model"] == "adjusted")].iloc[0]
    power = {}
    for a in ("P", "S1", "S2"):
        r = con[(con["analysis"] == a) & (con["model"] == "unadjusted")].iloc[0]
        p0 = r["n_label1"] / r["n"] if r["n"] else np.nan
        if r["n"] and 0 < p0 < 1 and min(r["n_intersection"], r["n_amc_only"]) > 0:
            mdo = FX.minimal_detectable_or(int(r["n_intersection"]), int(r["n_amc_only"]), float(p0), POWER_GRID)
            pw2 = float(FX.exact_power_2x2(int(r["n_intersection"]), int(r["n_amc_only"]), float(p0), 2.0)[0])
        else:
            mdo, pw2 = np.nan, np.nan
        power[a] = {"n_intersection": int(r["n_intersection"]), "n_amc_only": int(r["n_amc_only"]),
                    "pooled_label_share_used_as_amc_only_rate": p0, "min_detectable_or_80pct_power": mdo,
                    "power_at_or_2": pw2, "grid": [float(POWER_GRID[0]), float(POWER_GRID[-1]), 0.1],
                    "alpha_two_sided": 0.05}
    _dump(OUT / "power.json", power)

    # ---- QA against the follow-up session's tables
    fa = followup_agreement(lab)
    fa.to_csv(OUT / "followup_label_agreement.csv", index=False)

    # ---- term sets and source info
    man = MO.manifest_entries()
    _dump(OUT / "term_sets_and_sources.json", {
        **meta, "sources": {k: (None if v is None else {"url": v["url"], "sha256": v["sha256"], "bytes": v["bytes"],
                                                        "retrieved_utc": v["retrieved_utc"]})
                            for k, v in man.items()}})

    # ---- primary test record
    assessable = bool(prim["assessable"])
    una = con[(con["analysis"] == "P") & (con["model"] == "unadjusted")].iloc[0]
    inten = con[(con["analysis"] == "P") & (con["model"] == "adjusted_plus_intensity")].iloc[0]
    if assessable:
        outcome = "supported" if (prim["p_one_sided"] < 0.05 and prim["odds_ratio"] > 1) else "not supported"
    else:
        outcome = "not assessable"
    primary = {
        "step": "M17", "question": QUESTION, "primary_test": PRIMARY_STATEMENT,
        "design_logged_utc": DESIGN_LOGGED_UTC, "design_draft_logged_utc": DESIGN_DRAFT_UTC,
        "n_total": int(prim["n"]),
        "n_by_group": {"intersection": {"n": int(prim["n_intersection"]),
                                        "with_spine_curvature_label": int(prim["n_label1_intersection"])},
                       "amc_only": {"n": int(prim["n_amc_only"]),
                                    "with_spine_curvature_label": int(prim["n_label1_amc_only"])}},
        "n_amc_genes_not_characterised_excluded": int((~amc["any_characterised"]).sum()),
        "n_dropped_incomplete_covariates": int(prim["n_dropped_incomplete_covariates"]),
        "effect_name": "odds ratio of intersection membership for genes with the cross-species spine-curvature label "
                       "(Firth logistic regression, adjusted for the four M0 covariates)",
        "effect": prim["odds_ratio"] if assessable else None,
        "ci95": [prim["ci95_low"], prim["ci95_high"]] if assessable else [None, None],
        "p_value": prim["p_one_sided"] if assessable else None,
        "p_value_sidedness": "one-sided (H1: odds ratio > 1, intersection higher)",
        "p_value_two_sided": prim["p_two_sided"] if assessable else None,
        "direction_prestated": "odds ratio > 1 (intersection higher)",
        "outcome": outcome,
        "reason_if_not_assessable": prim["reason_not_assessable"] if not assessable else "",
        "covariate_adjusted": True,
        "unadjusted": {"odds_ratio": una["odds_ratio"], "ci95": [una["ci95_low"], una["ci95_high"]],
                       "p_one_sided": una["p_one_sided"], "p_two_sided": una["p_two_sided"]},
        "adjusted_plus_annotation_counts": {"odds_ratio": inten["odds_ratio"],
                                            "ci95": [inten["ci95_low"], inten["ci95_high"]],
                                            "p_one_sided": inten["p_one_sided"], "p_two_sided": inten["p_two_sided"]},
        "caveats": CAVEATS,
    }
    _dump(OUT / "m17_primary_test.json", primary)

    summary = {
        "step": "M17", "seed": SEED, "design_logged_utc": DESIGN_LOGGED_UTC,
        "label_table": {"file": str(LABELS_FILE.relative_to(REPO_ROOT)), "n_genes": int(len(lab)),
                        "n_mouse_characterised": int(lab["mouse_characterised"].sum()),
                        "n_mouse_spine": int((lab["mouse_characterised"] & lab["mouse_spine"]).sum()),
                        "n_zfish_characterised": int(lab["zfish_characterised"].sum()),
                        "n_zfish_spine_strict": int(lab["zfish_spine_strict"].sum()),
                        "n_zfish_spine_broad": int(lab["zfish_spine_broad"].sum()),
                        "n_impc_xray_done": int(lab["impc_xray_done"].sum()),
                        "n_impc_spine": int((lab["impc_xray_done"] & lab["impc_spine"]).sum())},
        "amc_genes": {"n": int(len(amc)), "mouse_orthologue": int((amc["mouse_n_orthologues"] > 0).sum()),
                      "zfish_orthologue": int((amc["zfish_n_orthologues"] > 0).sum()),
                      "mouse_characterised": int(amc["mouse_characterised"].sum()),
                      "zfish_characterised": int(amc["zfish_characterised"].sum()),
                      "any_characterised": int(amc["any_characterised"].sum()),
                      "impc_xray_done": int(amc["impc_xray_done"].sum())},
        "primary": {k: primary[k] for k in ("n_total", "n_by_group", "effect", "ci95", "p_value",
                                            "p_value_two_sided", "outcome")},
        "source_counts": meta["source_counts"], "orthology_qa": meta["orthology_qa"],
        "min_sizes": {"label": MIN_LABEL, "group": MIN_GROUP}, "n_draws": N_DRAWS,
    }
    _dump(OUT / "m17_summary.json", summary)
    return {"labels": lab, "amc": amc, "contrasts": con, "groups": gt, "random_background": rb,
            "background_contrasts": bc, "primary": primary, "summary": summary, "all_genes": allg,
            "followup": fa, "power": power}


if __name__ == "__main__":
    run()
