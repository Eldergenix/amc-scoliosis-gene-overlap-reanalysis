"""Track PW: cis-pQTL Mendelian randomisation (MR) screen for adolescent idiopathic scoliosis (AIS).

Implements PW_preregistration.md (artifact b2815e7d, version d2df1cf9). Stages:
  q1        outcome effect-allele gate (GCST90179478 vs GCST006902 TSRH file) + outcome QC
  instr     exposure instrument selection, liftover, outcome match, LD clumping
  mr        Wald / IVW estimates, primary screen, FDR, sensitivities
  coloc     credible-set colocalisation for passing / top proteins
  steiger   Steiger directionality for p < 0.05
Conventions
  * exposure beta = effect of the ALT allele of the Open Targets GRCh38 variant id, SD units of protein
  * outcome beta  = log odds ratio of AIS for the outcome's effect allele
  * every estimate is expressed per exposure-increasing direction of the exposure ALT allele
"""
from __future__ import annotations

import gzip
import json
import math
import os
import glob
from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy import stats

SEED = 20261130
WORK = os.environ.get("PW_WORK", "pw_work")
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
MHC38 = ("6", 25_000_000, 34_000_000)

# ----------------------------------------------------------------------------- allele helpers

def complement(a: str) -> str:
    return "".join(COMP.get(x, "N") for x in a.upper())


def is_palindromic(a1: str, a2: str) -> bool:
    a1, a2 = a1.upper(), a2.upper()
    return len(a1) == 1 and len(a2) == 1 and COMP.get(a1) == a2


def harmonise_pair(exp_ea, exp_oa, out_ea, out_oa, out_beta):
    """Align an outcome effect to the exposure effect allele.

    Returns (aligned_beta, status). status in
    'match', 'flip', 'strand_match', 'strand_flip', 'palindromic', 'mismatch'.
    Palindromic pairs are never resolved here (frequency-based alignment is outcome specific).
    """
    e1, e2, o1, o2 = (str(x).upper() for x in (exp_ea, exp_oa, out_ea, out_oa))
    if is_palindromic(e1, e2):
        if {e1, e2} == {o1, o2}:
            return np.nan, "palindromic"
        return np.nan, "mismatch"
    if (o1, o2) == (e1, e2):
        return out_beta, "match"
    if (o1, o2) == (e2, e1):
        return -out_beta, "flip"
    c1, c2 = complement(o1), complement(o2)
    if (c1, c2) == (e1, e2):
        return out_beta, "strand_match"
    if (c1, c2) == (e2, e1):
        return -out_beta, "strand_flip"
    return np.nan, "mismatch"


def harmonise_frame(df, exp_ea="exp_ea", exp_oa="exp_oa", out_ea="out_ea", out_oa="out_oa", out_beta="out_beta"):
    res = [harmonise_pair(a, b, c, d, e) for a, b, c, d, e in
           zip(df[exp_ea], df[exp_oa], df[out_ea], df[out_oa], df[out_beta])]
    out = df.copy()
    out["by"] = [r[0] for r in res]
    out["harm_status"] = [r[1] for r in res]
    return out

# ----------------------------------------------------------------------------- MR estimators

def wald_ratio(bx, by, sey):
    """Wald ratio by/bx with first-order SE sey/|bx|."""
    b = by / bx
    se = sey / abs(bx)
    z = b / se
    return dict(beta=b, se=se, p=2 * stats.norm.sf(abs(z)), method="Wald ratio", k=1, Q=np.nan, Q_df=0, Q_p=np.nan)


def ivw(bx, by, sey):
    """Inverse-variance-weighted MR with multiplicative random effects (SE floored at fixed-effect SE)."""
    bx, by, sey = (np.asarray(x, float) for x in (bx, by, sey))
    w = bx ** 2 / sey ** 2
    b = np.sum(bx * by / sey ** 2) / np.sum(w)
    se_fe = 1 / np.sqrt(np.sum(w))
    k = len(bx)
    ratio = by / bx
    ratio_se = sey / np.abs(bx)
    Q = float(np.sum(((ratio - b) / ratio_se) ** 2))
    df = k - 1
    phi = max(1.0, Q / df) if df > 0 else 1.0
    se = se_fe * math.sqrt(phi)
    p = 2 * stats.norm.sf(abs(b / se))
    return dict(beta=b, se=se, se_fixed=se_fe, p=p, method="IVW (multiplicative random effects)", k=k, Q=Q, Q_df=df,
                Q_p=float(stats.chi2.sf(Q, df)) if df > 0 else np.nan)


def mr_estimate(bx, by, sey):
    bx, by, sey = (np.atleast_1d(np.asarray(x, float)) for x in (bx, by, sey))
    if len(bx) == 1:
        return wald_ratio(bx[0], by[0], sey[0])
    return ivw(bx, by, sey)


def bh_fdr(p):
    p = np.asarray(p, float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(q, 1.0)
    return out

# ----------------------------------------------------------------------------- colocalisation

def wakefield_logabf(beta, se, prior_sd=0.2):
    """Natural-log Wakefield approximate Bayes factor (association vs null)."""
    v = np.asarray(se, float) ** 2
    w = prior_sd ** 2
    r = w / (v + w)
    z2 = (np.asarray(beta, float) / np.asarray(se, float)) ** 2
    return 0.5 * np.log(1 - r) + 0.5 * r * z2


def _lse(x):
    x = np.asarray(x, float)
    if x.size == 0:
        return -np.inf
    m = np.max(x)
    if not np.isfinite(m):
        return m
    return m + math.log(np.sum(np.exp(x - m)))


def coloc_bf(logbf1: dict, logbf2: dict, p1=1e-4, p2=1e-4, p12=1e-5):
    """Single-causal-variant colocalisation from per-variant natural-log Bayes factors.

    logbf1: protein credible-set variants -> logBF (variants outside the set are BF = 0).
    logbf2: all outcome variants in the region -> logABF.
    Returns posterior probabilities PP.H0..PP.H4.
    """
    keys = [k for k in logbf1 if k in logbf2]
    l1 = np.array([logbf1[k] for k in keys], float)
    l2_all = np.array(list(logbf2.values()), float)
    l2_shared = np.array([logbf2[k] for k in keys], float)
    lS1 = _lse(l1)
    lS2 = _lse(l2_all)
    lS12 = _lse(l1 + l2_shared)
    lH0 = 0.0
    lH1 = math.log(p1) + lS1
    lH2 = math.log(p2) + lS2
    # S1*S2 - S12 in log space
    a = lS1 + lS2
    diff = 1 - math.exp(lS12 - a) if np.isfinite(lS12) else 1.0
    lH3 = math.log(p1) + math.log(p2) + a + (math.log(diff) if diff > 0 else -np.inf)
    lH4 = math.log(p12) + lS12
    lv = np.array([lH0, lH1, lH2, lH3, lH4])
    tot = _lse(lv)
    pp = np.exp(lv - tot)
    return dict(zip(["PP.H0", "PP.H1", "PP.H2", "PP.H3", "PP.H4"], pp))

# ----------------------------------------------------------------------------- Steiger

def r2_from_z(z, n):
    z = np.asarray(z, float)
    return z ** 2 / (z ** 2 + n - 2)


def _contingency(af, prop, odds_ratio, eps=1e-15):
    """TwoSampleMR::contingency - 2x2 allele table from sample AF, case proportion and OR."""
    a = odds_ratio - 1
    b = (af + prop) * (1 - odds_ratio) - 1
    c_ = odds_ratio * af * prop
    if abs(a) < eps:
        zs = [-c_ / b]
    else:
        d = b * b - 4 * a * c_
        s = [0.0] if d < eps * eps else [-1.0, 1.0]
        zs = [(-b + si * math.sqrt(max(0.0, d))) / (2 * a) for si in s]
    for x in zs:
        o = np.array([x, prop - x, af - x, 1 + x - af - prop])
        if np.all(o >= 0):
            return o.reshape(2, 2, order="F")  # [[a11, a12], [a21, a22]] column-major like R matrix(o, 2, 2)
    return None


def population_af(af, prop, odds_ratio, prevalence):
    co = _contingency(af, prop, odds_ratio)
    if co is None:
        return np.nan
    af_controls = co[0, 1] / (co[0, 1] + co[1, 1])
    af_cases = co[0, 0] / (co[0, 0] + co[1, 0])
    return af_controls * (1 - prevalence) + af_cases * prevalence


def r2_from_lor(lor, af, ncase, ncontrol, prevalence=0.025, model="logit"):
    """Variance explained on the liability scale, TwoSampleMR get_r_from_lor (logit, correction=FALSE).

    popaf = get_population_allele_frequency(af, ncase/(ncase+ncontrol), exp(|lor|), prevalence);
    vg = lor^2 * popaf * (1 - popaf); r2 = vg / (vg + pi^2/3). `af` is the effect-allele frequency of the
    sample; the outcome file reports none, so the 1000G EUR frequency is supplied (stated in the design).
    """
    lor = np.abs(np.atleast_1d(np.asarray(lor, float)))
    af = np.atleast_1d(np.asarray(af, float))
    prop = ncase / (ncase + ncontrol)
    ve = math.pi ** 2 / 3 if model == "logit" else 1.0
    popaf = np.array([population_af(f, prop, math.exp(l), prevalence) for l, f in zip(lor, af)])
    vg = lor ** 2 * popaf * (1 - popaf)
    return vg / (vg + ve)


def steiger_test(r2x, nx, r2y, ny):
    """Fisher z test that sqrt(r2x) > sqrt(r2y) (independent samples)."""
    rx, ry = math.sqrt(max(r2x, 0)), math.sqrt(max(r2y, 0))
    zx, zy = np.arctanh(rx), np.arctanh(ry)
    se = math.sqrt(1 / (nx - 3) + 1 / (ny - 3))
    zz = (zx - zy) / se
    return dict(correct_direction=bool(r2x > r2y), steiger_z=zz, steiger_p=2 * stats.norm.sf(abs(zz)))

# ----------------------------------------------------------------------------- exposure (Open Targets)

def load_ot_credible_sets(cs_dir):
    prot, rows = [], []
    for fn in sorted(glob.glob(os.path.join(cs_dir, "*.json"))):
        s = json.load(open(fn))
        t = s.get("target") or {}
        gl = t.get("genomicLocation") or {}
        prot.append(dict(study_id=s["id"], ensembl_id=t.get("id"), symbol=t.get("approvedSymbol"),
                         g_chr=gl.get("chromosome"), g_start=gl.get("start"), g_end=gl.get("end"),
                         n_samples=s.get("nSamples")))
        for c in s["credibleSets"]:
            v = c["variant"] or {}
            af = {a["populationName"]: a["alleleFrequency"] for a in (v.get("alleleFrequencies") or [])}
            rows.append(dict(study_id=s["id"], study_locus_id=c["studyLocusId"], beta=c["beta"], z=c["zScore"],
                             se_src=c.get("standardError"),
                             p_mant=c["pValueMantissa"], p_exp=c["pValueExponent"], locus_start=c["locusStart"],
                             locus_end=c["locusEnd"], variant_id=v.get("id"), chr38=v.get("chromosome"),
                             pos38=v.get("position"), ref=v.get("referenceAllele"), alt=v.get("alternateAllele"),
                             rsids=";".join(v.get("rsIds") or []), af_nfe=af.get("nfe_adj")))
    P = pd.DataFrame(prot)
    C = pd.DataFrame(rows).merge(P, on="study_id", how="left")
    C["log10p"] = np.log10(C.p_mant.astype(float)) + C.p_exp.astype(float)
    # SE: deposited standardError when present (Sun 2018), else |beta / z| (UKB-PPP has z, null SE)
    se_src = pd.to_numeric(C.se_src, errors="coerce")
    z = pd.to_numeric(C.z, errors="coerce")
    C["se"] = np.where(se_src.notna() & (se_src > 0), se_src, np.abs(C.beta / z))
    C["z"] = np.where(z.notna(), z, C.beta / C["se"])
    C["F"] = C.z ** 2
    same = C.chr38 == C.g_chr
    dist = np.maximum(0, np.maximum(C.g_start - C.pos38, C.pos38 - C.g_end))
    C["dist_gene"] = np.where(same, dist, np.nan)
    C["cis1mb"] = same & (C.dist_gene <= 1_000_000)
    C["snv"] = C.ref.str.len().eq(1) & C.alt.str.len().eq(1)
    C["palindromic"] = [is_palindromic(a, b) if s else False for a, b, s in zip(C.ref, C.alt, C.snv)]
    C["maf_nfe"] = np.minimum(C.af_nfe, 1 - C.af_nfe)
    def in_mhc(ch, pos):
        return (ch == MHC38[0]) & (pos >= MHC38[1]) & (pos <= MHC38[2])
    C["mhc"] = in_mhc(C.chr38, C.pos38) | in_mhc(C.g_chr, C.g_start) | in_mhc(C.g_chr, C.g_end)
    return P, C


def eligible_instruments(C, p_thresh=5e-8, outcome_has_eaf=False):
    m = (C.cis1mb & (C.log10p < math.log10(p_thresh)) & (C.F > 10) & ~C.mhc & C.snv
         & (C.maf_nfe >= 0.01).fillna(False))
    if outcome_has_eaf:
        m &= ~(C.palindromic & (C.maf_nfe > 0.42))
    else:
        m &= ~C.palindromic
    return C[m].copy()

# ----------------------------------------------------------------------------- liftover

_LO = {}


def liftover_38_to_37(chrom, pos38, chain=os.path.join(WORK, "raw/ref/GRCh38_to_GRCh37.chain.gz")):
    """Return (chr37, pos37, strand) or (None, None, None). pos are 1-based."""
    from pyliftover import LiftOver
    if chain not in _LO:
        _LO[chain] = LiftOver(chain)
    lo = _LO[chain]
    r = lo.convert_coordinate(str(chrom), int(pos38) - 1)
    # The Ensembl chain also maps onto GRCh37 patch/haplotype contigs (e.g. HG185_PATCH); keep primary-assembly
    # targets only, then require exactly one mapping (logged as an implementation clarification).
    primary = {str(i) for i in range(1, 23)} | {"X", "Y", "MT"}
    r = [x for x in (r or []) if str(x[0]).replace("chr", "") in primary]
    if len(r) != 1:
        return None, None, None
    c, p, s, _ = r[0]
    c = str(c).replace("chr", "")
    return c, int(p) + 1, s


def lift_frame(df, chrom_col="chr38", pos_col="pos38"):
    out = [liftover_38_to_37(c, p) for c, p in zip(df[chrom_col], df[pos_col])]
    df = df.copy()
    df["chr37"] = [o[0] for o in out]
    df["pos37"] = [o[1] for o in out]
    df["lift_strand"] = [o[2] for o in out]
    return df

# ----------------------------------------------------------------------------- outcomes

def load_gcst90179478(path):
    """European AIS (GRCh37). Effect allele = Alt_Allele.1 (risk allele), beta = EFFECT_RA (log OR >= 0)."""
    d = pd.read_csv(path, sep="\t", dtype={"chromosome": str}, low_memory=False)
    a1 = d["Alt_Allele.1"].astype(str).str.upper()
    ref = d["Ref_Allele"].astype(str).str.upper()
    alt = d["Alt_Allele"].astype(str).str.upper()
    oa = np.where(a1 == ref, alt, np.where(a1 == alt, ref, None))
    out = pd.DataFrame(dict(chr37=d["chromosome"].astype(str), pos37=d["base_pair_location"].astype(int),
                            rsid=d["variant_id"], out_ea=a1, out_oa=oa, out_beta=d["EFFECT_RA"].astype(float),
                            out_se=d["EFFECT_SE"].astype(float), out_p=d["p_value"].astype(float),
                            ref37=ref, alt37=alt))
    out = out[out.out_oa.notna() & np.isfinite(out.out_se) & (out.out_se > 0)]
    return out.reset_index(drop=True)


def load_gcst006902(path):
    d = pd.read_csv(path, sep="\t", dtype={"chromosome": str}, low_memory=False)
    return pd.DataFrame(dict(chr37=d["chromosome"].astype(str), pos37=d["base_pair_location"].astype(int),
                             rsid=d["variant_id"], out_ea=d["effect_allele"].astype(str).str.upper(),
                             out_oa=d["other_allele"].astype(str).str.upper(), out_beta=d["beta"].astype(float),
                             out_se=d["standard_error"].astype(float), out_p=d["p_value"].astype(float)))


def load_gcst008789(path):
    """Japanese AIS PLINK meta-analysis (GRCh37). A1 = OR allele; fixed-effect OR and P; SE = |ln OR| / z(P)."""
    d = pd.read_csv(path, sep=r"\s+", dtype={"CHR": str}, low_memory=False)
    b = np.log(d["OR"].astype(float))
    p = d["P"].astype(float)
    z = stats.norm.isf(p / 2)
    se = np.abs(b) / z
    out = pd.DataFrame(dict(chr37=d["CHR"].astype(str), pos37=d["BP"].astype(int), rsid=d["SNP"],
                            out_ea=d["A1"].astype(str).str.upper(), out_oa=d["A2"].astype(str).str.upper(),
                            out_beta=b, out_se=se, out_p=p))
    return out[np.isfinite(out.out_se) & (out.out_se > 0)].reset_index(drop=True)


def lambda_gc(beta, se):
    z2 = (np.asarray(beta, float) / np.asarray(se, float)) ** 2
    z2 = z2[np.isfinite(z2)]
    return float(np.median(z2) / stats.chi2.ppf(0.5, 1))

# ----------------------------------------------------------------------------- LD panel (PLINK1 bed)

class Panel:
    """Minimal PLINK1 .bed reader for r^2 between a few variants (1000G Phase 3 v5b GRCh37)."""

    def __init__(self, root):
        self.root = root
        self._bim = {}
        self._n = None

    def n(self, chrom):
        if self._n is None:
            self._n = sum(1 for _ in open(os.path.join(self.root, f"chr{chrom}.fam")))
        return self._n

    def bim(self, chrom):
        chrom = str(chrom)
        if chrom not in self._bim:
            b = pd.read_csv(os.path.join(self.root, f"chr{chrom}.bim"), sep="\t", header=None,
                            names=["chr", "id", "cm", "pos", "a1", "a2"], dtype={"chr": str})
            b["idx"] = np.arange(len(b))
            self._bim[chrom] = b
        return self._bim[chrom]

    def has(self, chrom):
        return os.path.exists(os.path.join(self.root, f"chr{chrom}.bim"))

    def lookup(self, chrom, pos, alleles):
        if not self.has(chrom):
            return None
        b = self.bim(chrom)
        hit = b[b.pos == int(pos)]
        al = {a.upper() for a in alleles}
        for _, r in hit.iterrows():
            if {r.a1, r.a2} == al or {complement(r.a1), complement(r.a2)} == al:
                return int(r.idx)
        return None

    def dosages(self, chrom, idxs):
        n = self.n(chrom)
        nb = (n + 3) // 4
        out = np.empty((len(idxs), n))
        with open(os.path.join(self.root, f"chr{chrom}.bed"), "rb") as f:
            magic = f.read(3)
            assert magic == b"\x6c\x1b\x01", "not SNP-major PLINK1 bed"
            for j, i in enumerate(idxs):
                f.seek(3 + i * nb)
                raw = np.frombuffer(f.read(nb), dtype=np.uint8)
                g = np.stack([(raw >> s) & 3 for s in (0, 2, 4, 6)], axis=1).ravel()[:n]
                d = np.choose(g, [0.0, np.nan, 1.0, 2.0])
                out[j] = d
        return out

    def r2(self, chrom, idxs):
        X = self.dosages(chrom, idxs)
        k = X.shape[0]
        R = np.full((k, k), np.nan)
        for a in range(k):
            for b in range(a, k):
                ok = ~np.isnan(X[a]) & ~np.isnan(X[b])
                xa, xb = X[a][ok], X[b][ok]
                if xa.std() == 0 or xb.std() == 0:
                    continue
                r = np.corrcoef(xa, xb)[0, 1]
                R[a, b] = R[b, a] = r * r
        return R

    def usable(self, chrom, idx):
        x = self.dosages(chrom, [idx])[0]
        x = x[~np.isnan(x)]
        return x.size > 0 and x.std() > 0 and not np.all(x == 1.0)


def clump_protein(cands, panel, r2_max=0.01):
    """Greedy |z|-ordered selection; later candidates need panel presence for all accepted and r2 < r2_max."""
    cands = cands.sort_values("F", ascending=False)
    acc = []
    log = []
    for _, r in cands.iterrows():
        if not acc:
            acc.append(r)
            log.append((r.variant_id, "accepted_first"))
            continue
        ids = [a.panel_idx for a in acc] + [r.panel_idx]
        if any(pd.isna(i) for i in ids) or any(str(a.chr37) != str(r.chr37) for a in acc):
            log.append((r.variant_id, "rejected_not_in_panel"))
            continue
        R = panel.r2(r.chr37, [int(i) for i in ids])
        rr = R[-1, :-1]
        if np.any(np.isnan(rr)):
            log.append((r.variant_id, "rejected_r2_undefined"))
            continue
        if np.all(rr < r2_max):
            acc.append(r)
            log.append((r.variant_id, "accepted_independent"))
        else:
            log.append((r.variant_id, f"rejected_ld_r2max_{np.nanmax(rr):.3f}"))
    return pd.DataFrame(acc), log

# ============================================================================= pipeline stages

OK_STATUS = ("match", "flip", "strand_match", "strand_flip")


def gate_q1(prim, ref, p_ref=1e-5, min_n=20, hi=0.90, lo=0.10):
    """Outcome effect-allele gate: direction concordance of `prim` with `ref` at ref p < p_ref."""
    r = ref[ref.out_p < p_ref]
    m = prim.merge(r, on=["chr37", "pos37"], suffixes=("_p", "_r"))
    m = m[[not is_palindromic(a, b) for a, b in zip(m.out_ea_r, m.out_oa_r)]]
    res = [harmonise_pair(a, b, c, d, e) for a, b, c, d, e in
           zip(m.out_ea_r, m.out_oa_r, m.out_ea_p, m.out_oa_p, m.out_beta_p)]
    m = m.assign(bp_aligned=[x[0] for x in res], st=[x[1] for x in res])
    m = m[m.st.isin(OK_STATUS) & (m.bp_aligned != 0) & (m.out_beta_r != 0)]
    n = len(m)
    conc = float(np.mean(np.sign(m.bp_aligned) == np.sign(m.out_beta_r))) if n else np.nan
    zc = float(np.corrcoef(m.bp_aligned / m.out_se_p, m.out_beta_r / m.out_se_r)[0, 1]) if n > 2 else np.nan
    if n < min_n:
        verdict = "fail_too_few"
    elif conc >= hi:
        verdict = "pass_as_read"
    elif conc <= lo:
        verdict = "pass_reversed"
    else:
        verdict = "fail_ambiguous"
    return dict(n_variants=n, concordance=conc, z_correlation=zc, verdict=verdict), m


def match_outcome(L, out):
    """Merge lifted exposure rows (chr37,pos37,ea37,oa37) with an outcome table; harmonise to exposure ALT."""
    m = L.merge(out, on=["chr37", "pos37"], how="inner")
    m = harmonise_frame(m, exp_ea="ea37", exp_oa="oa37")
    m = m[m.harm_status.isin(OK_STATUS) & np.isfinite(m.by) & np.isfinite(m.out_se)]
    # an exposure credible set matched to >1 outcome rows with the same alleles is ambiguous: drop it
    dup = m.study_locus_id.duplicated(keep=False)
    return m[~dup].copy(), int(dup.sum())


def choose_assay(E):
    """One assay per Ensembl gene: the assay whose strongest eligible instrument has the largest |z|."""
    best = E.loc[E.groupby("study_id").F.idxmax()][["study_id", "ensembl_id", "F"]]
    keep = best.loc[best.groupby("ensembl_id").F.idxmax()].study_id
    return set(keep)


def build_instruments(L, out, panel, p_thresh=5e-8):
    """L: lifted exposure eligible rows (superset); returns accepted instruments, per-step log, clump log."""
    E = L[L.log10p < math.log10(p_thresh)].copy()
    assays = choose_assay(E)
    E = E[E.study_id.isin(assays)]
    M, n_dup = match_outcome(E, out)
    acc, clog = [], []
    for gene, g in M.groupby("ensembl_id"):
        a, lg = clump_protein(g, panel)
        acc.append(a)
        clog += [(gene, v, s) for v, s in lg]
    A = pd.concat(acc, ignore_index=True) if acc else pd.DataFrame()
    steps = dict(eligible_sets=len(E), eligible_genes=E.ensembl_id.nunique(), matched_sets=len(M),
                 matched_genes=M.ensembl_id.nunique(), ambiguous_dup_dropped=n_dup, instruments=len(A),
                 proteins=A.ensembl_id.nunique() if len(A) else 0,
                 harm_status=M.harm_status.value_counts().to_dict())
    return A, steps, pd.DataFrame(clog, columns=["ensembl_id", "variant_id", "clump_status"])


def run_mr(A, se_col="out_se", by_col="by"):
    rows = []
    for gene, g in A.groupby("ensembl_id"):
        r = mr_estimate(g.beta.values, g[by_col].values, g[se_col].values)
        rows.append(dict(ensembl_id=gene, symbol=g.symbol.iloc[0], study_id=g.study_id.iloc[0],
                         n_instruments=len(g), instruments=";".join(g.variant_id), **r))
    R = pd.DataFrame(rows)
    if len(R):
        R["OR_per_SD"] = np.exp(R.beta)
        R["OR_lo95"] = np.exp(R.beta - 1.959964 * R.se)
        R["OR_hi95"] = np.exp(R.beta + 1.959964 * R.se)
        R["q_bh"] = bh_fdr(R.p.values)
        R = R.sort_values("p").reset_index(drop=True)
    return R


def panel_af(panel, chrom, idx, ea37):
    """Frequency of the exposure ALT (=ea37) allele in the panel; bim a2 is the dosage-counted allele."""
    if idx is None or (isinstance(idx, float) and np.isnan(idx)) or not panel.has(chrom):
        return np.nan
    b = panel.bim(chrom).iloc[int(idx)]
    x = panel.dosages(chrom, [int(idx)])[0]
    x = x[~np.isnan(x)]
    f2 = x.mean() / 2  # frequency of bim a2
    if b.a2 == ea37 or complement(b.a2) == ea37:
        return f2
    return 1 - f2


def lift_variant_id(vid):
    c, p, ref, alt = vid.split("_", 3)
    c37, p37, s = liftover_38_to_37(c, int(p))
    if c37 is None or c37 != c:
        return None
    if s == "-":
        ref, alt = complement(ref), complement(alt)
    return c37, p37, ref, alt


def coloc_for_set(locus_rows, lead_row, out, half_width_default=750_000, p1=1e-4, p2=1e-4, p12=1e-5, prior_sd=0.2):
    """Credible-set colocalisation for one protein credible set against the outcome region."""
    # protein side
    pv = {}
    tot_pip = 0.0
    for r in locus_rows:
        vid = r["variant"]["id"]
        pip = r.get("posteriorProbability") or 0.0
        tot_pip += pip
        if r.get("logBF") is None:
            continue
        lv = lift_variant_id(vid)
        if lv is None:
            continue
        pv[lv] = (r["logBF"], pip)
    # outcome window (lift endpoints; fall back to lead +/- default)
    c37 = str(lead_row.chr37)
    s = liftover_38_to_37(lead_row.chr38, int(lead_row.locus_start))
    e = liftover_38_to_37(lead_row.chr38, int(lead_row.locus_end))
    lo_ = s[1] if s[0] == c37 else int(lead_row.pos37) - half_width_default
    hi_ = e[1] if e[0] == c37 else int(lead_row.pos37) + half_width_default
    lo_, hi_ = min(lo_, hi_), max(lo_, hi_)
    W = out[(out.chr37 == c37) & (out.pos37 >= lo_) & (out.pos37 <= hi_)]
    if len(W) < 50:
        return dict(coloc_status="not_computable_window_lt50", n_window=len(W))
    lab = W.copy()
    lab["labf"] = wakefield_logabf(lab.out_beta, lab.out_se, prior_sd)
    lab = lab.drop_duplicates(["chr37", "pos37", "out_ea", "out_oa"])
    keyed = {}
    for c, p, a, b, l in zip(lab.chr37, lab.pos37, lab.out_ea, lab.out_oa, lab.labf):
        keyed[(c, p, frozenset((a, b)))] = l
    # map protein variants to outcome keys (allele pair unordered; strand complement accepted)
    l1, present_pip = {}, 0.0
    for (c, p, ref, alt), (lbf, pip) in pv.items():
        k = (c, p, frozenset((ref, alt)))
        kc = (c, p, frozenset((complement(ref), complement(alt))))
        if k in keyed:
            l1[k] = lbf; present_pip += pip
        elif kc in keyed and not is_palindromic(ref, alt):
            l1[kc] = lbf; present_pip += pip
    frac = present_pip / tot_pip if tot_pip > 0 else 0.0
    base = dict(n_window=len(lab), n_cs_variants=len(locus_rows), n_cs_in_outcome=len(l1), cs_pip_mass_in_outcome=frac)
    if frac < 0.8 or not l1:
        return dict(coloc_status="not_computable_cs_mass_lt0.8", **base)
    pp = coloc_bf(l1, keyed, p1, p2, p12)
    pp_s = coloc_bf(l1, keyed, p1, p2, 5e-6)
    return dict(coloc_status="computed", **base, **pp, **{"PP.H4_p12_5e-6": pp_s["PP.H4"]})

# ============================================================================= driver

PRIMARY_OUT = "raw/gwas/GCST90179478_buildGRCh37.tsv.gz"
TSRH_OUT = "raw/gwas/Genomewide_Summmary_Stats_TSRH.tsv.valid.gz"
JPN_OUT = "raw/gwas/AIS_ImputationMETA.RSQR03_MAF005.txt.gz"
N_CASE, N_CONTROL = 1358, 12507


def _p(*a):
    return os.path.join(WORK, *a)


def load_outcome_cached(kind):
    cache = _p("cache", f"outcome_{kind}.parquet")
    if os.path.exists(cache):
        return pd.read_parquet(cache)
    os.makedirs(_p("cache"), exist_ok=True)
    fn = {"primary": (load_gcst90179478, PRIMARY_OUT), "tsrh": (load_gcst006902, TSRH_OUT),
          "jpn": (load_gcst008789, JPN_OUT)}[kind]
    d = fn[0](_p(fn[1]))
    d.to_parquet(cache)
    return d


def stage_exposure(p_loose=5e-6):
    """Exposure-only: eligible cis instruments at the loosest pre-registered threshold, lifted to GRCh37."""
    cache = _p("pw_exposure_eligible_grch37.parquet")
    if os.path.exists(cache):
        return pd.read_parquet(cache)
    _, C = load_ot_credible_sets(_p("ot/ukb_cs"))
    E = eligible_instruments(C, p_thresh=p_loose)
    L = lift_frame(E)
    L = L[L.chr37.notna() & (L.chr37 == L.chr38)].copy()
    L["ea37"] = np.where(L.lift_strand == "-", L.alt.map(complement), L.alt)
    L["oa37"] = np.where(L.lift_strand == "-", L.ref.map(complement), L.ref)
    panel = Panel(_p("ld_eur/EUR"))
    pidx = {}
    for ch, g in L.groupby("chr37"):
        if not panel.has(ch):
            continue
        b = panel.bim(ch)
        posset = set(b.pos.values)
        for i, r in g.iterrows():
            if r.pos37 in posset:
                for _, h in b[b.pos == r.pos37].iterrows():
                    if {h.a1, h.a2} == {r.ea37, r.oa37}:
                        pidx[i] = int(h.idx)
                        break
    L["panel_idx"] = pd.Series(pidx)
    L.to_parquet(cache)
    return L


def annotate_lists(R):
    """Descriptive only: Latypova AMC / scoliosis list membership by Ensembl ID (no test, no partition)."""
    g = pd.read_parquet(_p("kit/kit/tables/harmonized_gene_sets.parquet"),
                        columns=["hgnc_id", "approved_symbol", "in_A", "in_S", "ensembl_gene_id"])
    g = g[g.ensembl_gene_id.notna()].drop_duplicates("ensembl_gene_id")
    R = R.merge(g.rename(columns={"ensembl_gene_id": "ensembl_id", "in_A": "on_amc_list", "in_S": "on_scoliosis_list"})
                [["ensembl_id", "hgnc_id", "on_amc_list", "on_scoliosis_list"]], on="ensembl_id", how="left")
    R["on_amc_list"] = R.on_amc_list.fillna(False).astype(bool)
    R["on_scoliosis_list"] = R.on_scoliosis_list.fillna(False).astype(bool)
    return R


def near_gws(A, out, kb=500):
    """Per protein: does any instrument lie within `kb` of a genome-wide-significant outcome variant?"""
    g = out[out.out_p < 5e-8]
    res = {}
    for gene, a in A.groupby("ensembl_id"):
        hit = False
        for c, p in zip(a.chr37, a.pos37):
            gg = g[g.chr37 == str(c)]
            if len(gg) and np.any(np.abs(gg.pos37.values - int(p)) <= kb * 1000):
                hit = True
                break
        res[gene] = hit
    return res


def effective_n_ratio(A, panel, n_case=N_CASE, n_control=N_CONTROL):
    """SE * sqrt(2 f (1-f) N phi (1-phi)); ~1 if the outcome SE is consistent with its sample size."""
    N = n_case + n_control
    phi = n_case / N
    f = np.array([panel_af(panel, c, i, ea) if pd.notna(i) else np.nan for c, i, ea in zip(A.chr37, A.panel_idx, A.ea37)])
    f = np.where(np.isfinite(f), f, A.af_nfe.values)
    return A.out_se.values * np.sqrt(2 * f * (1 - f) * N * phi * (1 - phi)), f

# ============================================================================= Stage 3 triage (Open Targets)

OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"
# pre-registered sets: inhibitor, antagonist, blocker, negative modulator, degrader, inverse agonist, antisense/RNAi
# (beta > 0); agonist, activator, positive modulator, opener, protein replacement (beta < 0). 'BINDING AGENT',
# 'DISRUPTING AGENT', 'CROSS-LINKING AGENT', 'HYDROLYTIC ENZYME' are NOT in the pre-registered lists -> 'unclear'.
PREREG_LOWER_IF_POSITIVE = {"INHIBITOR", "ANTAGONIST", "BLOCKER", "NEGATIVE ALLOSTERIC MODULATOR", "NEGATIVE MODULATOR",
                            "DEGRADER", "INVERSE AGONIST", "ANTISENSE INHIBITOR", "RNAI INHIBITOR",
                            "ALLOSTERIC ANTAGONIST"}
PREREG_LOWER_IF_NEGATIVE = {"AGONIST", "ACTIVATOR", "POSITIVE ALLOSTERIC MODULATOR", "POSITIVE MODULATOR", "OPENER",
                            "PARTIAL AGONIST", "PROTEIN REPLACEMENT", "EXOGENOUS PROTEIN"}

TRIAGE_Q = """query($id:String!){ target(ensemblId:$id){ id approvedSymbol approvedName
  tractability{ label modality value }
  safetyLiabilities{ event eventId datasource literature url effects{direction dosing} }
  drugAndClinicalCandidates{ count rows{ id maxClinicalStage
     drug{ id name drugType maximumClinicalStage mechanismsOfAction{ rows{ actionType mechanismOfAction targets{ id } } } } } } } }"""


def direction_match(action_type, mr_beta):
    a = (action_type or "").upper()
    if mr_beta > 0:
        return "matches (lowers protein; MR says lower is lower risk)" if a in PREREG_LOWER_IF_POSITIVE else \
            ("opposite (raises protein)" if a in PREREG_LOWER_IF_NEGATIVE else "unclear")
    return "matches (raises protein; MR says higher is lower risk)" if a in PREREG_LOWER_IF_NEGATIVE else \
        ("opposite (lowers protein)" if a in PREREG_LOWER_IF_POSITIVE else "unclear")


def triage_rows(gene_id, symbol, mr_beta, mr_p, q, label, ot_json):
    t = (ot_json or {}).get("data", {}).get("target") or {}
    tract = t.get("tractability") or []
    sm = sorted({x["label"] for x in tract if x.get("value") and x.get("modality") == "SM"})
    ab = sorted({x["label"] for x in tract if x.get("value") and x.get("modality") == "AB"})
    oth = sorted({f'{x["modality"]}:{x["label"]}' for x in tract if x.get("value") and x.get("modality") not in ("SM", "AB")})
    saf = t.get("safetyLiabilities") or []
    saf_txt = "; ".join(sorted({f'{s.get("event")} [{s.get("datasource")}]' for s in saf if s.get("event")}))
    base = dict(ensembl_id=gene_id, symbol=symbol, mr_log_or_per_sd=mr_beta, mr_p=mr_p, mr_q_bh=q, triage_label=label,
                risk_lowering_direction=("lower the protein" if mr_beta > 0 else "raise the protein"),
                tractability_small_molecule="; ".join(sm), tractability_antibody="; ".join(ab),
                tractability_other="; ".join(oth), n_safety_liabilities=len(saf), safety_liabilities=saf_txt,
                caveat=("Research hypothesis only. AIS arises during adolescent growth; adult safety and efficacy data "
                        "do not transfer to children or adolescents. Not a treatment suggestion."))
    rows = []
    dc = (t.get("drugAndClinicalCandidates") or {}).get("rows") or []
    for r in dc:
        d = r.get("drug") or {}
        moas = ((d.get("mechanismsOfAction") or {}).get("rows")) or []
        acts = sorted({m.get("actionType") for m in moas
                       if gene_id in {x.get("id") for x in (m.get("targets") or [])} and m.get("actionType")})
        if not acts:
            acts = sorted({m.get("actionType") for m in moas if m.get("actionType")}) or ["(none recorded)"]
        for a in acts:
            rows.append(dict(base, drug_chembl_id=d.get("id"), drug_name=d.get("name"), drug_type=d.get("drugType"),
                             action_type=a, max_clinical_stage_for_target=r.get("maxClinicalStage"),
                             drug_max_clinical_stage=d.get("maximumClinicalStage"),
                             direction_vs_mr=direction_match(a, mr_beta)))
    if not rows:
        rows.append(dict(base, drug_chembl_id=None, drug_name=None, drug_type=None, action_type=None,
                         max_clinical_stage_for_target=None, drug_max_clinical_stage=None,
                         direction_vs_mr="no known drug in Open Targets"))
    return rows


def load_mvp_rows(path):
    """GCST90479003 harmonised rows (GRCh38) from tabix range reads. OR per effect_allele; SE from the 95% CI
    because the deposited standard_error column is NA: se = (ln ci_upper - ln ci_lower) / (2 * 1.959964)."""
    cols = ["chromosome", "base_pair_location", "effect_allele", "other_allele", "odds_ratio", "standard_error",
            "effect_allele_frequency", "p_value", "rsid", "ci_upper", "ci_lower", "alt", "n", "case_af", "num_cases",
            "control_af", "num_controls", "r2", "q_pval", "i2", "direction", "hm_coordinate_conversion", "hm_code",
            "variant_id"]
    rows = [l.rstrip("\n").split("\t") for l in open(path) if not l.startswith("#Q") and l.strip()]
    d = pd.DataFrame([r[:len(cols)] for r in rows if len(r) >= len(cols)], columns=cols)
    num = ["odds_ratio", "standard_error", "effect_allele_frequency", "p_value", "ci_upper", "ci_lower"]
    for c in num:
        d[c] = pd.to_numeric(d[c], errors="coerce")
    se_ci = (np.log(d.ci_upper) - np.log(d.ci_lower)) / (2 * 1.959964)
    out = pd.DataFrame(dict(chr38=d.chromosome.astype(str), pos38=d.base_pair_location.astype(int),
                            out_ea=d.effect_allele.str.upper(), out_oa=d.other_allele.str.upper(),
                            out_beta=np.log(d.odds_ratio), out_se=np.where(d.standard_error.notna(), d.standard_error, se_ci),
                            out_p=d.p_value, out_eaf=d.effect_allele_frequency, rsid=d.rsid))
    out = out[np.isfinite(out.out_beta) & np.isfinite(out.out_se) & (out.out_se > 0)].drop_duplicates()
    return out.reset_index(drop=True)


def match_outcome_38(A, out):
    """Match instruments to a GRCh38 outcome on chrom:pos and allele pair; harmonise to the exposure ALT allele."""
    m = A.merge(out, on=["chr38", "pos38"], how="inner")
    m = harmonise_frame(m, exp_ea="alt", exp_oa="ref")
    m = m[m.harm_status.isin(OK_STATUS) & np.isfinite(m.by)]
    dup = m.study_locus_id.duplicated(keep=False)
    return m[~dup].copy(), int(dup.sum())


# ============================================================================= full run from caches

def _curated_risk_alleles():
    """Curated GWAS Catalog AIS/scoliosis risk alleles (cached REST v2 responses), lifted to GRCh37."""
    recs = []
    for fn in glob.glob(_p("meta/assoc/*.json")):
        acc = os.path.basename(fn)[:-5]
        for x in json.load(open(fn)):
            try:
                orv = float(x.get("or_value")) if x.get("or_value") not in (None, "-", "") else np.nan
            except (TypeError, ValueError):
                orv = np.nan
            for sea in (x.get("snp_effect_allele") or []):
                if "-" not in sea:
                    continue
                rs, al = sea.rsplit("-", 1)
                if al in ("?", ""):
                    continue
                for loc in (x.get("locations") or []):
                    recs.append(dict(accession=acc, rsid=rs, risk_allele=al.upper(), or_value=orv, loc38=loc))
    RA = pd.DataFrame(recs)
    RA = RA[np.isfinite(RA.or_value) & (RA.or_value > 0) & RA.risk_allele.isin(list("ACGT"))].copy()
    RA["chr38"] = RA.loc38.str.split(":").str[0]
    RA["pos38"] = pd.to_numeric(RA.loc38.str.split(":").str[1], errors="coerce")
    RA = RA[RA.pos38.notna()]
    lf = [liftover_38_to_37(c, int(p)) for c, p in zip(RA.chr38, RA.pos38)]
    RA["chr37"] = [l[0] for l in lf]
    RA["pos37"] = [l[1] for l in lf]
    RA = RA[RA.chr37.notna() & (RA.chr37 == RA.chr38)].copy()
    RA["pos37"] = RA.pos37.astype(int)
    return RA


def risk_allele_check(RA, outc, p_max=1e-3, kb=500):
    """Amendment A1 rule: direction agreement with curated risk alleles, one variant per 500 kb."""
    m = RA.merge(outc, on=["chr37", "pos37"], suffixes=("_cat", ""))
    m = m[[(ra in (a, b)) and not is_palindromic(a, b) for ra, a, b in zip(m.risk_allele, m.out_ea, m.out_oa)]].copy()
    m["b_risk"] = np.where(m.risk_allele == m.out_ea, m.out_beta, -m.out_beta)
    m = m[m.out_p < p_max].sort_values("out_p")
    keep = []
    for _, r in m.iterrows():
        if any((r.chr37 == k.chr37) and abs(r.pos37 - k.pos37) <= kb * 1000 for k in keep):
            continue
        keep.append(r)
    K = pd.DataFrame(keep)
    if not len(K):
        return dict(n_loci=0, agreement=np.nan, verdict="not_assessable"), K
    K["agree"] = np.where(K.or_value > 1, K.b_risk > 0, K.b_risk < 0)
    ag = float(K.agree.mean())
    v = ("as_read" if (ag >= 0.8 and len(K) >= 3) else "reversed" if (ag <= 0.2 and len(K) >= 3) else "not_assessable")
    return dict(n_loci=len(K), agreement=ag, verdict=v), K


def run_all(write=True):
    """Reproduce every PW table from cached inputs (Open Targets JSON, GWAS files, LD panel, supplements)."""
    rep = {}
    panel = Panel(_p("ld_eur/EUR"))
    L = stage_exposure()
    O = load_outcome_cached("primary")
    T = load_outcome_cached("tsrh")
    J = load_outcome_cached("jpn")
    rep["lambda_gc"] = dict(primary=lambda_gc(O.out_beta, O.out_se), tsrh=lambda_gc(T.out_beta, T.out_se),
                            japanese=lambda_gc(J.out_beta, J.out_se))
    # ---- gate Q1 (original rule) and amendment A1
    q1, _ = gate_q1(O, T)
    RA = _curated_risk_alleles()
    a1_prim, K1 = risk_allele_check(RA, O)
    a1_tsrh, K2 = risk_allele_check(RA, T)
    a1_jpn, K3 = risk_allele_check(RA, J)
    rep["gate_q1_original"] = q1
    rep["amendment_a1"] = dict(primary=a1_prim, tsrh=a1_tsrh, japanese=a1_jpn)
    assert a1_prim["verdict"] == "as_read", "primary outcome convention not established"
    T = T.assign(out_beta=-T.out_beta) if a1_tsrh["verdict"] == "reversed" else T
    # ---- primary
    A, steps, clog = build_instruments(L, O, panel, p_thresh=5e-8)
    R = run_mr(A)
    K = len(R)
    alpha = 0.05 / K
    rep["primary"] = dict(K=K, alpha=alpha, n_bonferroni=int((R.p < alpha).sum()), n_fdr05=int((R.q_bh <= 0.05).sum()),
                          n_p05=int((R.p < 0.05).sum()), min_p=float(R.p.min()), top=R.iloc[0].symbol, steps=steps)
    # ---- QC and sensitivities
    ratio, faf = effective_n_ratio(A, panel)
    A["neff_ratio"] = ratio
    A["af_ea_panel_or_gnomad"] = faf
    A["qc_flag"] = (A.neff_ratio < 0.5) | (A.neff_ratio > 2)
    A["r2x_z"] = r2_from_z(A.z.values, A.n_samples.values.astype(float))
    sens = {"S4a_drop_neff_flagged": run_mr(A[~A.qc_flag]),
            "S4b_gc_corrected": run_mr(A.assign(out_se_gc=A.out_se * math.sqrt(max(1.0, rep["lambda_gc"]["primary"]))),
                                       se_col="out_se_gc")}
    sens_steps = {}
    for thr, nm in [(5e-6, "S3_p5e-6"), (1e-10, "S3_p1e-10")]:
        At, st_, _ = build_instruments(L, O, panel, p_thresh=thr)
        sens[nm] = run_mr(At)
        sens_steps[nm] = st_
    S = []
    for k, v in sens.items():
        mm = R[["ensembl_id", "beta"]].merge(v[["ensembl_id", "beta"]], on="ensembl_id", suffixes=("", "_s"))
        S.append(dict(analysis=k, K=len(v), alpha=0.05 / len(v), n_bonferroni=int((v.p < 0.05 / len(v)).sum()),
                      n_fdr05=int((v.q_bh <= 0.05).sum()), n_p05=int((v.p < 0.05).sum()), min_p=float(v.p.min()),
                      top_protein=v.iloc[0].symbol, spearman_beta_vs_primary=float(stats.spearmanr(mm.beta, mm.beta_s).correlation),
                      n_common=len(mm)))
    # ---- Steiger (p < 0.05)
    st_rows = []
    for gene in R[R.p < 0.05].ensembl_id:
        a = A[A.ensembl_id == gene]
        nx = float(a.n_samples.iloc[0])
        r2x = float(np.sum(r2_from_z(a.z.values, nx)))
        f_risk = np.where(a.by >= 0, a.af_ea_panel_or_gnomad, 1 - a.af_ea_panel_or_gnomad)
        r2y = float(np.sum(r2_from_lor(a.by.values, f_risk, N_CASE, N_CONTROL, 0.025)))
        st_rows.append(dict(ensembl_id=gene, steiger_r2_exposure=r2x, steiger_r2_outcome_liability=r2y,
                            **{("steiger_" + k if not k.startswith("steiger") else k): v
                               for k, v in steiger_test(r2x, nx, r2y, N_CASE + N_CONTROL).items()}))
    ST = pd.DataFrame(st_rows)
    # ---- colocalisation: none pass -> 20 smallest p (illustration only)
    passing = R[(R.p < alpha) | (R.q_bh <= 0.05)].ensembl_id.tolist()
    coloc_genes = passing if passing else R.head(20).ensembl_id.tolist()
    coloc_label = "primary: passing protein" if passing else "primary top-20 by p: illustration only (no protein passed)"
    crow = []
    for gene in coloc_genes:
        for _, inst in A[A.ensembl_id == gene].iterrows():
            lr = json.load(open(_p(f"ot/locus/{inst.study_locus_id}.json")))["rows"]
            crow.append(dict(analysis=coloc_label, outcome="GCST90179478", ensembl_id=gene, symbol=inst.symbol,
                             study_locus_id=inst.study_locus_id, instrument=inst.variant_id, **coloc_for_set(lr, inst, O)))
    # ---- exploratory outcomes with the primary's instruments
    cols = ["study_id", "study_locus_id", "ensembl_id", "symbol", "variant_id", "beta", "z", "se", "F", "chr37", "pos37",
            "ea37", "oa37", "chr38", "pos38", "ref", "alt", "n_samples", "af_nfe", "panel_idx"]
    MJ, _ = match_outcome(A[cols], J)
    RJ = run_mr(MJ)
    RJgc = run_mr(MJ.assign(out_se_gc=MJ.out_se * math.sqrt(rep["lambda_gc"]["japanese"])), se_col="out_se_gc")
    MT, _ = match_outcome(A[cols], T)
    RT = run_mr(MT)
    MV = load_mvp_rows(_p("raw/mvp/mvp_rows.tsv"))
    MM, _ = match_outcome_38(A[cols], MV)
    RM = run_mr(MM)
    expl = {"jpn": RJ, "jpn_gc_posthoc": RJgc, "tsrh_signfixed": RT, "mvp": RM}
    rep["exploratory"] = {k: dict(K=len(v), n_bonferroni=int((v.p < 0.05 / len(v)).sum()), n_fdr05=int((v.q_bh <= 0.05).sum()),
                                  n_p05=int((v.p < 0.05).sum()), top=v.iloc[0].symbol, min_p=float(v.p.min()))
                          for k, v in expl.items()}
    # post hoc cross-ancestry coloc for Japanese FDR hits
    fq = RJ[RJ.q_bh <= 0.05].ensembl_id.tolist()
    for g in fq:
        for _, inst in MJ[MJ.ensembl_id == g].iterrows():
            lead = A[A.study_locus_id == inst.study_locus_id].iloc[0]
            lr = json.load(open(_p(f"ot/locus/{inst.study_locus_id}.json")))["rows"]
            crow.append(dict(analysis="POST HOC cross-ancestry coloc (European protein credible set vs Japanese AIS)",
                             outcome="GCST008789", ensembl_id=g, symbol=inst.symbol, study_locus_id=inst.study_locus_id,
                             instrument=inst.variant_id, **coloc_for_set(lr, lead, J)))
    CO = pd.DataFrame(crow)
    # ---- Sun 2018 replication (top 20 or passing)
    Ls = pd.read_parquet(_p("pw_exposure_sun2018_eligible_grch37.parquet"))
    rep_genes = passing if passing else R.head(20).ensembl_id.tolist()
    As, sts, _ = build_instruments(Ls[Ls.ensembl_id.isin(rep_genes)], O, panel, p_thresh=5e-8)
    Rs = run_mr(As) if len(As) else pd.DataFrame(columns=["ensembl_id", "beta", "se", "p"])
    # ---- assemble the per-protein table
    Rf = annotate_lists(R.copy())
    Rf["uniprot_from_assay"] = Rf.study_id.str.extract(r"_([A-Z0-9]{6,10})_OID")[0]
    Rf["instrument_within_500kb_of_gws_ais_variant"] = Rf.ensembl_id.map(near_gws(A, O))
    g = A.groupby("ensembl_id")
    Rf = Rf.merge(pd.DataFrame(dict(min_F=g.F.min(), max_F=g.F.max(), r2x_sum=g.r2x_z.sum(),
                                    n_instruments_qc_flagged=g.qc_flag.sum())).reset_index(), on="ensembl_id", how="left")
    Rf["bonferroni_alpha"] = alpha
    Rf["passes_bonferroni"] = Rf.p < alpha
    Rf["min_detectable_OR_per_SD_80pct"] = np.exp((stats.norm.isf(alpha / 2) + stats.norm.isf(0.2)) *
                                                  (1 / np.sqrt(N_CASE * N_CONTROL / (N_CASE + N_CONTROL) * Rf.r2x_sum)))
    Rf = Rf.merge(ST, on="ensembl_id", how="left")
    cm = CO[(CO.outcome == "GCST90179478") & (CO.coloc_status == "computed")].groupby("ensembl_id")["PP.H4"].max()
    Rf["coloc_max_PP.H4_primary_illustrative"] = Rf.ensembl_id.map(cm)
    for k, v in sens.items():
        Rf = Rf.merge(v[["ensembl_id", "beta", "p"]].rename(columns={"beta": f"beta_{k}", "p": f"p_{k}"}), on="ensembl_id", how="left")
    Rf = Rf.merge(Rs[["ensembl_id", "beta", "se", "p"]].rename(columns={"beta": "beta_sun2018_exposure", "se": "se_sun2018_exposure",
                                                                        "p": "p_sun2018_exposure"}), on="ensembl_id", how="left")
    for k, v in expl.items():
        Rf = Rf.merge(v[["ensembl_id", "n_instruments", "beta", "se", "p", "q_bh"]].rename(
            columns={c: f"{c}_expl_{k}" for c in ["n_instruments", "beta", "se", "p", "q_bh"]}), on="ensembl_id", how="left")
    # ---- proteomics cross-check (Stage 4, descriptive)
    px, pxs = proteomics_crosscheck(Rf)
    rep["proteomics"] = pxs
    Rf = Rf.merge(px[["ensembl_id", "proteomics_cohen_d", "proteomics_ttest_p", "proteomics_DEP"]], on="ensembl_id", how="left")
    # ---- instrument table (+ exploratory outcome effects)
    keep_out = ["out_ea", "out_oa", "out_beta", "out_se", "out_p", "by", "harm_status"]
    I = A.copy()
    for nm, M in [("jpn", MJ), ("tsrh_signfixed", MT), ("mvp", MM)]:
        I = I.merge(M[["study_locus_id"] + keep_out].rename(columns={c: f"{c}_expl_{nm}" for c in keep_out}),
                    on="study_locus_id", how="left")
    I = I.merge(clog.rename(columns={"variant_id": "variant_id_clog"}).drop_duplicates(["ensembl_id", "variant_id_clog"]),
                left_on=["ensembl_id", "variant_id"], right_on=["ensembl_id", "variant_id_clog"], how="left").drop(columns="variant_id_clog")
    rep["sensitivity_steps"] = sens_steps
    rep["sun2018_steps"] = sts
    if write:
        I.to_csv(_p("pw_instruments.csv"), index=False)
        Rf.to_csv(_p("pw_mr_results.csv"), index=False)
        CO.to_csv(_p("pw_coloc.csv"), index=False)
        pd.DataFrame(S).to_csv(_p("pw_sensitivity_summary.csv"), index=False)
        px.to_csv(_p("pw_proteomics_crosscheck.csv"), index=False)
        pd.concat([K1.assign(file="GCST90179478 as read"), K2.assign(file="GCST006902 TSRH as labelled"),
                   K3.assign(file="GCST008789 as read")]).to_csv(_p("pw_gate_q1_risk_allele_loci.csv"), index=False)
        clog.to_csv(_p("logs/clump_log_primary.csv"), index=False)
        json.dump(rep, open(_p("pw_run_summary.json"), "w"), indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
    return rep, Rf, I, CO


def proteomics_crosscheck(Rf):
    """Stage 4: AIS case-control plasma proteomics (PMID 41380998, Supplementary Data 2, sheet 2e).
    The paper's UniProt column is misaligned, so its gene symbols are mapped to HGNC/Ensembl (approved symbol,
    else a unique previous symbol) and joined on Ensembl ID. DEP = t-test p < 0.05 and |Cohen's d| > 0.5 (paper)."""
    px = pd.read_excel(_p("raw/proteomics/mmc2.xlsx"), sheet_name="2e").rename(columns={"Genes Symbol": "paper_symbol"})
    mp = pd.read_excel(_p("raw/proteomics/mmc2.xlsx"), sheet_name="2c")
    mp.columns = ["paper_symbol", "paper_uniprot"]
    px = px.merge(mp.drop_duplicates("paper_symbol"), on="paper_symbol", how="left")
    h = pd.read_csv(_p("kit/kit/hgnc/hgnc_complete_set.txt"), sep="\t", dtype=str,
                    usecols=["hgnc_id", "symbol", "prev_symbol", "ensembl_gene_id", "uniprot_ids", "status"])
    h = h[h.status == "Approved"]
    appr = {s: (a, e, u) for s, a, e, u in zip(h.symbol, h.hgnc_id, h.ensembl_gene_id, h.uniprot_ids)}
    prev = {}
    for s0, a, e, u in zip(h.prev_symbol, h.hgnc_id, h.ensembl_gene_id, h.uniprot_ids):
        if isinstance(s0, str):
            for s in s0.split("|"):
                prev.setdefault(s, []).append((a, e, u))
    rule, hid, eid, hu = [], [], [], []
    for s in px.paper_symbol:
        if s in appr:
            r = ("approved",) + appr[s]
        elif s in prev and len(prev[s]) == 1:
            r = ("previous",) + prev[s][0]
        else:
            r = ("unmapped", None, None, None)
        rule.append(r[0]); hid.append(r[1]); eid.append(r[2]); hu.append(r[3])
    px["map_rule"], px["hgnc_id"], px["ensembl_id"], px["hgnc_uniprot"] = rule, hid, eid, hu
    px["paper_uniprot_agrees_with_hgnc"] = [(u in (x or "").split("|")) if isinstance(u, str) else np.nan
                                            for u, x in zip(px.paper_uniprot, px.hgnc_uniprot)]
    px["proteomics_DEP"] = (px.ttest_pvalues < 0.05) & (px.cohen_d.abs() > 0.5)
    px = px.rename(columns={"cohen_d": "proteomics_cohen_d", "ttest_pvalues": "proteomics_ttest_p"})
    X = px.merge(Rf[["ensembl_id", "symbol", "beta", "p", "q_bh"]].rename(columns={"beta": "mr_beta", "p": "mr_p", "q_bh": "mr_q"}),
                 on="ensembl_id", how="left")
    X["mr_tested"] = X.mr_p.notna()
    X["directions_agree"] = np.where(X.mr_tested, np.sign(X.mr_beta) == np.sign(X.proteomics_cohen_d), np.nan)
    t = X[X.mr_tested]
    summ = dict(n_quantified=len(px), n_mapped=int((px.map_rule != "unmapped").sum()),
                paper_uniprot_agrees=int(np.nansum(px.paper_uniprot_agrees_with_hgnc.astype(float))),
                paper_uniprot_checked=int(px.paper_uniprot_agrees_with_hgnc.notna().sum()),
                n_DEP=int(px.proteomics_DEP.sum()), n_mr_tested=len(t), n_mr_tested_DEP=int(t.proteomics_DEP.sum()),
                n_DEP_with_mr_p05=int((t.proteomics_DEP & (t.mr_p < 0.05)).sum()),
                n_DEP_direction_agree=int((t.proteomics_DEP & (t.directions_agree == True)).sum()))
    return X, summ


if __name__ == "__main__":
    rep, Rf, I, CO = run_all()
    print(json.dumps({k: rep[k] for k in ["lambda_gc", "gate_q1_original", "amendment_a1", "primary", "exploratory", "proteomics"]},
                     indent=1, default=str))


def stage_triage(Rf, fetch=False):
    """Stage 3: Open Targets triage of FDR<=5% primary proteins, else the 20 smallest p (illustration only);
    plus, labelled POST HOC, the Japanese exploratory FDR<=5% proteins. Uses cached API JSON unless fetch=True."""
    import requests
    pas = Rf[Rf.q_bh <= 0.05]
    lab = "PRIMARY FDR<=5%"
    if not len(pas):
        pas = Rf.sort_values("p").head(20)
        lab = "PRIMARY top-20 by p (EUR AIS): not significant, shown to illustrate the pipeline only"
    items = [(r.ensembl_id, r.symbol, r.beta, r.p, r.q_bh, lab) for r in pas.itertuples()]
    ex = Rf[Rf.q_bh_expl_jpn <= 0.05]
    items += [(r.ensembl_id, r.symbol, r.beta_expl_jpn, r.p_expl_jpn, r.q_bh_expl_jpn,
               "POST HOC: exploratory cross-ancestry (EUR pQTL -> Japanese AIS GCST008789) FDR<=5%; not the primary")
              for r in ex.itertuples()]
    rows = []
    for gid, sym, b, p, q, lb in items:
        fn = _p(f"ot/triage_{gid}.json")
        if fetch or not os.path.exists(fn):
            j = requests.post(OT_URL, json={"query": TRIAGE_Q, "variables": {"id": gid}}, timeout=180).json()
            json.dump(j, open(fn, "w"))
        rows += triage_rows(gid, sym, b, p, q, lb, json.load(open(fn)))
    TR = pd.DataFrame(rows)
    TR["source"] = "Open Targets Platform GraphQL API, release 26.09 (cached JSON pw_work/ot/triage_<ensembl>.json)"
    return TR
