"""M16 onset steepness: how abruptly a gene's expression rises in a developmental time series.

Every definition and threshold is fixed in CHANGELOG_m16.md section 0 (logged before the outcome was joined).

Per gene and organ (profile x_s = log2(1 + median TPM) at the stages s of one organ, time t_s):

1. robust pre-smoothing: running median of three with Tukey's end-point rule (``runmed3``);
2. least-squares monotone (non-decreasing) fit of the smoothed profile over the whole window (``pava``): the
   primary, 'sustained onset' model; amplitude A_up = fit(last stage) - fit(first stage). A least-squares unimodal
   (rise, then fall) fit (``unimodal_fit``; exact: the best split into an isotonic prefix and an antitonic suffix)
   separates transient, decreasing and flat profiles, and gives the 'rise to peak' sensitivity model;
3. (sensitivity model only) rising limb = unimodal fit from the first stage to its mode;
4. rise time = time between the 10% and the 90% level of the rise on the piecewise-linear interpolant of
   the fit (``crossing_times``); onset steepness S = 0.8 / rise time (fraction of the rise per unit time);
   onset timing t50 = first time the interpolant reaches the 50% level;
5. category per organ (``profile_metrics``): not_expressed | onset | unresolved | transient | decreasing | flat;
6. gene-level summary (``gene_summary``): S in the 'onset organ' (the organ with the largest A_up among the
   organs whose category is 'onset'); S = 0 when no organ shows an onset.

``unimodal_fit_batch`` is the vectorized implementation used by the runner (min-max formula of isotonic
regression); ``pava`` / ``unimodal_fit`` are the scalar reference implementations used in the tests.
"""
from __future__ import annotations

import gzip
import re

import numpy as np
import pandas as pd

from . import EXTERNAL

TPM_EXPRESSED = 1.0      # organ profile 'expressed': maximum median TPM over its stages >= 1 (same value as M5, M8)
AMP_MIN = 1.0            # onset amplitude: A_up >= 1 log2 unit (twofold rise of 1 + TPM)
R2_MIN = 0.5             # fit-quality filter: R^2 of the unimodal fit against the raw profile
LEVELS = (0.1, 0.5, 0.9)
TOL = 1e-9               # tolerance of threshold comparisons and of the tie rule of the split
BIRTH_WPC = 38.0         # birth in post-conception weeks (sampling gap '20 to 38 wpc', Cardoso-Moreira et al. 2019)
DAYS_PER_YEAR = 365.25
CATEGORIES = ["onset", "unresolved", "transient", "decreasing", "flat", "not_expressed"]
ZERO_CATEGORIES = ["transient", "decreasing", "flat", "not_expressed"]      # steepness 0: no sustained onset
SDRF = EXTERNAL / "evodevo" / "E-MTAB-6814.condensed-sdrf.tsv.gz"
CONFIG = EXTERNAL / "evodevo" / "E-MTAB-6814-configuration.xml.gz"


# ------------------------------------------------------------------------------------------------- time axis
def age_to_weeks(age: str) -> float:
    """SDRF 'age' value ('10 week', '34 day', '6 month', '25 year') in weeks."""
    m = re.fullmatch(r"\s*([0-9.]+)\s+(day|week|month|year)s?\s*", str(age))
    if not m:
        raise ValueError(f"unparsed age: {age!r}")
    v, unit = float(m.group(1)), m.group(2)
    days = {"day": 1.0, "week": 7.0, "month": DAYS_PER_YEAR / 12, "year": DAYS_PER_YEAR}[unit]
    return v * days / 7.0


def stage_week(stage: str) -> float:
    """Post-conception week of a prenatal stage label ('10 week post conception'); NaN for postnatal labels."""
    m = re.fullmatch(r"(\d+) week post conception", stage)
    return float(m.group(1)) if m else float("nan")


def group_ages() -> pd.DataFrame:
    """Assay groups of E-MTAB-6814 with their time coordinates.

    Columns: group, stage, organ, prenatal, n_assays, median_age_weeks, wpc (post-conception weeks: the stage
    label for prenatal groups; BIRTH_WPC + median postnatal age of the group's samples for postnatal groups).
    """
    with gzip.open(CONFIG, "rt") as fh:
        xml = fh.read()
    rows = []
    for gid, label, body in re.findall(r'<assay_group id="(g\d+)" label="([^"]+)">(.*?)</assay_group>', xml, re.S):
        stage, organ = (z.strip() for z in label.split(";"))
        for run in re.findall(r"<assay[^>]*>([^<]+)</assay>", body):
            rows.append({"group": gid, "stage": stage, "organ": organ, "run": run.strip()})
    a = pd.DataFrame(rows)
    s = pd.read_csv(SDRF, sep="\t", header=None, usecols=[2, 3, 4, 5], names=["run", "kind", "key", "val"])
    age = s[(s["kind"] == "characteristic") & (s["key"] == "age")].set_index("run")["val"]
    if not a["run"].isin(age.index).all():
        raise RuntimeError("Evo-Devo assays without an age in the SDRF")
    a["age_weeks"] = a["run"].map(age).map(age_to_weeks)
    g = a.groupby(["group", "stage", "organ"], as_index=False).agg(n_assays=("run", "size"),
                                                                   median_age_weeks=("age_weeks", "median"))
    g["prenatal"] = g["stage"].str.contains("post conception")
    g["wpc"] = np.where(g["prenatal"], g["stage"].map(stage_week), BIRTH_WPC + g["median_age_weeks"])
    return g.sort_values(["organ", "wpc"]).reset_index(drop=True)[
        ["group", "stage", "organ", "prenatal", "n_assays", "median_age_weeks", "wpc"]]


# ------------------------------------------------------------------------------------------------- smoothing
def runmed3(x: np.ndarray) -> np.ndarray:
    """Running median of three along the last axis with Tukey's end-point rule
    y_1 = median(x_1, y_2, 3 y_2 - 2 y_3) (and symmetrically at the other end). Fewer than 3 points: unchanged."""
    x = np.asarray(x, float)
    n = x.shape[-1]
    if n < 3:
        return x.copy()
    y = x.copy()
    y[..., 1:-1] = np.median(np.stack([x[..., :-2], x[..., 1:-1], x[..., 2:]]), axis=0)
    y[..., 0] = np.median(np.stack([x[..., 0], y[..., 1], 3 * y[..., 1] - 2 * y[..., 2]]), axis=0)
    y[..., -1] = np.median(np.stack([x[..., -1], y[..., -2], 3 * y[..., -2] - 2 * y[..., -3]]), axis=0)
    return y


# ------------------------------------------------------------------------------------- scalar reference fits
def pava(y: np.ndarray) -> np.ndarray:
    """Least-squares non-decreasing fit (pool adjacent violators), equal weights."""
    vals, wts = [], []
    for v in np.asarray(y, float):
        vals.append(float(v))
        wts.append(1)
        while len(vals) > 1 and vals[-2] > vals[-1]:
            w = wts[-2] + wts[-1]
            v2 = (vals[-2] * wts[-2] + vals[-1] * wts[-1]) / w
            vals[-2:], wts[-2:] = [v2], [w]
    return np.repeat(vals, wts) if vals else np.zeros(0)


def unimodal_fit(y: np.ndarray) -> tuple[np.ndarray, int]:
    """Least-squares unimodal fit: non-decreasing on the first k points, non-increasing on the rest, for the split
    k in 0..n with the smallest squared error (ties within TOL: the smallest k). Returns (fit, k)."""
    y = np.asarray(y, float)
    n = len(y)
    best = None
    for k in range(n + 1):
        m = np.concatenate([pava(y[:k]), pava(y[k:][::-1])[::-1]])
        sse = float(((y - m) ** 2).sum())
        if best is None or sse < best[0] - TOL:
            best = (sse, m, k)
    return best[1], best[2]


# --------------------------------------------------------------------------------------------- vectorized fit
def _prefix_isotonic(Y: np.ndarray) -> np.ndarray:
    """Isotonic (non-decreasing) fits of every prefix. Y: (G, n). Returns F (G, n + 1, n): F[:, k, i] is the fit at
    position i of the prefix of length k (NaN for i >= k). Min-max formula:
    fit_i = max_{a <= i} min_{i <= b < k} mean(y[a..b])."""
    G, n = Y.shape
    cs = np.concatenate([np.zeros((G, 1)), np.cumsum(Y, axis=1)], axis=1)
    a, b = np.arange(n)[:, None], np.arange(n)[None, :]
    den = np.where(b >= a, b - a + 1, 1)
    av = (cs[:, None, 1:] - cs[:, :n, None]) / den                           # (G, a, b), valid for b >= a
    av = np.where(b >= a, av, np.inf)
    F = np.full((G, n + 1, n), np.nan)
    for k in range(1, n + 1):
        # mn[:, a, i] = min_{i <= b < k} av[:, a, b]  (running minimum from the right end of the prefix)
        mn = np.minimum.accumulate(av[:, :k, :k][:, :, ::-1], axis=2)[:, :, ::-1]
        mn = np.where(np.arange(k)[:, None] <= np.arange(k)[None, :], mn, -np.inf)   # a <= i only
        F[:, k, :k] = mn.max(axis=1)
    return F


def unimodal_fit_batch(Y: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Vectorized ``unimodal_fit`` for the rows of Y (G, n). Returns (fits (G, n), split k (G,))."""
    Y = np.asarray(Y, float)
    G, n = Y.shape
    Fi = _prefix_isotonic(Y)                       # increasing fits of prefixes
    Fd = _prefix_isotonic(Y[:, ::-1])              # increasing fits of prefixes of the reversed series
    sse = np.empty((G, n + 1))
    fits = np.empty((G, n + 1, n))
    for k in range(n + 1):
        m = np.concatenate([Fi[:, k, :k], Fd[:, n - k, :n - k][:, ::-1]], axis=1)
        fits[:, k] = m
        sse[:, k] = ((Y - m) ** 2).sum(axis=1)
    best = np.zeros(G, dtype=int)                  # same sequential tie rule as the scalar reference
    cur = sse[:, 0].copy()
    for k in range(1, n + 1):
        better = sse[:, k] < cur - TOL
        best[better], cur[better] = k, sse[better, k]
    return fits[np.arange(G), best], best


# --------------------------------------------------------------------------------------------- rise geometry
def crossing_times(t: np.ndarray, m: np.ndarray, levels=LEVELS) -> tuple[float, float, float]:
    """10%, 50% and 90% times of a non-decreasing sequence m (m[-1] > m[0]) on the piecewise-linear interpolant.
    t10 = last time at or below the 10% level; t50, t90 = first time at or above the 50% and the 90% level."""
    t, m = np.asarray(t, float), np.asarray(m, float)
    lo, amp = m[0], m[-1] - m[0]
    if not amp > 0:
        raise ValueError("no rise")

    def first_at_or_above(level):
        j = int(np.argmax(m >= level))
        if j == 0:
            return float(t[0])
        return float(t[j - 1] + (level - m[j - 1]) / (m[j] - m[j - 1]) * (t[j] - t[j - 1]))

    def last_at_or_below(level):
        i = int(len(m) - 1 - np.argmax(m[::-1] <= level))
        return float(t[i] + (level - m[i]) / (m[i + 1] - m[i]) * (t[i + 1] - t[i]))

    l10, l50, l90 = (lo + f * amp for f in levels)
    return last_at_or_below(l10), first_at_or_above(l50), first_at_or_above(l90)


def isotonic_fit_batch(Y: np.ndarray) -> np.ndarray:
    """Vectorized least-squares non-decreasing fits of the rows of Y (G, n) (min-max formula)."""
    Y = np.asarray(Y, float)
    return _prefix_isotonic(Y)[:, Y.shape[1], :]


def profile_metrics(x: np.ndarray, t: np.ndarray, tpm_max: float, mono: np.ndarray | None = None,
                    uni: np.ndarray | None = None, *, model: str = "monotone", amp_min: float = AMP_MIN,
                    r2_min: float = R2_MIN, smooth: bool = True) -> dict:
    """Onset metrics of one organ profile x (log scale) at times t. ``tpm_max``: maximum median TPM of the profile.
    ``mono`` / ``uni``: monotone and unimodal fits of the (smoothed) profile if already computed.

    model 'monotone' (primary, sustained onset): the rise is the non-decreasing fit over the whole window.
    model 'unimodal' (sensitivity, rise to peak): the rise is the rising limb of the unimodal fit; a later fall is
    ignored, so transient profiles count as onsets.

    Categories: not_expressed (tpm_max < 1); onset (rise amplitude >= amp_min and R^2 of the rise model against the
    raw profile >= r2_min); unresolved (amplitude >= amp_min, R^2 below r2_min); otherwise, from the unimodal fit,
    transient (its rising limb >= amp_min: rise, then fall), decreasing (its falling limb >= amp_min) or flat.
    Steepness is 0 for transient, decreasing, flat and not_expressed profiles and NaN for unresolved ones.
    """
    x, t = np.asarray(x, float), np.asarray(t, float)
    y = runmed3(x) if smooth else x
    if uni is None:
        uni, _ = unimodal_fit(y)
    if mono is None:
        mono = pava(y)
    mode = int(np.argmax(uni))                                    # first maximum of the unimodal fit
    u_up, u_down = float(uni[mode] - uni[0]), float(uni[mode] - uni[-1])
    if model == "monotone":
        rise_t, rise_m, fit = t, mono, mono
    elif model == "unimodal":
        rise_t, rise_m, fit = t[:mode + 1], uni[:mode + 1], uni
    else:
        raise ValueError(model)
    a_up = float(rise_m[-1] - rise_m[0])
    sst = float(((x - x.mean()) ** 2).sum())
    r2 = float(1 - ((x - fit) ** 2).sum() / sst) if sst > 0 else float("nan")
    out = {"category": None, "steepness": 0.0, "t10": np.nan, "t50": np.nan, "t90": np.nan, "rise_time": np.nan,
           "amp_up": a_up, "r2": r2, "unimodal_amp_up": u_up, "unimodal_amp_down": u_down,
           "t_peak": float(t[mode]), "max_tpm": float(tpm_max)}
    if not tpm_max >= TPM_EXPRESSED:
        out["category"] = "not_expressed"
    elif a_up >= amp_min - TOL and a_up > 0:
        t10, t50, t90 = crossing_times(rise_t, rise_m)
        out.update(t10=t10, t50=t50, t90=t90, rise_time=t90 - t10)
        if r2 >= r2_min - TOL:
            out.update(category="onset", steepness=(LEVELS[2] - LEVELS[0]) / (t90 - t10))
        else:
            out.update(category="unresolved", steepness=np.nan)
    elif u_up >= amp_min - TOL:
        out["category"] = "transient"
    else:
        out["category"] = "decreasing" if u_down >= amp_min - TOL else "flat"
    return out


def organ_table(X: np.ndarray, T: np.ndarray, tpm_max: np.ndarray, *, model: str = "monotone",
                amp_min: float = AMP_MIN, r2_min: float = R2_MIN, smooth: bool = True) -> pd.DataFrame:
    """Metrics for the rows of X (genes x stages of one organ) at times T (one row per gene, same order)."""
    X = np.asarray(X, float)
    Y = runmed3(X) if smooth else X
    uni, _ = unimodal_fit_batch(Y)
    mono = isotonic_fit_batch(Y)
    return pd.DataFrame([profile_metrics(X[i], T, tpm_max[i], mono[i], uni[i], model=model, amp_min=amp_min,
                                         r2_min=r2_min, smooth=smooth) for i in range(len(X))])


# --------------------------------------------------------------------------------------------- gene summary
def gene_summary(per: pd.DataFrame) -> pd.DataFrame:
    """Gene-level summary of the per-organ table (columns: ensembl_gene_id, organ, category, steepness, t50,
    rise_time, amp_up). One row per gene:

    * category 'onset' if at least one organ is 'onset'; onset organ = the one with the largest amp_up (ties:
      alphabetical); steepness, t50, rise_time and amp_up are taken from it;
    * else 'unresolved' if at least one organ is 'unresolved' (steepness NaN: undetermined);
    * else 'not_expressed' if every organ is 'not_expressed'; else 'transient' if any organ is; else 'decreasing'
      if any organ is; else 'flat'. These four categories have steepness 0 (no sustained onset within the
      window: infinite rise time).
    Also: n_organs_onset, steepness_max and steepness_median over the organs with an onset.
    """
    p = per.sort_values(["ensembl_gene_id", "organ"], kind="stable").reset_index(drop=True)
    cat = p["category"]
    g = p["ensembl_gene_id"]
    on = p[cat == "onset"]
    out = pd.DataFrame(index=pd.Index(sorted(g.unique()), name="ensembl_gene_id"))
    out["n_organs"] = g.value_counts().reindex(out.index).to_numpy()
    out["n_organs_expressed"] = (cat != "not_expressed").groupby(g).sum().reindex(out.index).to_numpy()
    out["n_organs_onset"] = (cat == "onset").groupby(g).sum().reindex(out.index).to_numpy()
    any_unres = (cat == "unresolved").groupby(g).any().reindex(out.index)
    any_dec = (cat == "decreasing").groupby(g).any().reindex(out.index)
    any_tr = (cat == "transient").groupby(g).any().reindex(out.index)
    out["category"] = np.where(out["n_organs_onset"] > 0, "onset",
                      np.where(any_unres, "unresolved",
                      np.where(out["n_organs_expressed"] == 0, "not_expressed",
                      np.where(any_tr, "transient",
                      np.where(any_dec, "decreasing", "flat")))))
    # onset organ: largest amp_up, ties (within TOL) broken alphabetically (rows are sorted by organ)
    amax = on.groupby("ensembl_gene_id")["amp_up"].transform("max")
    top = on[on["amp_up"] >= amax - TOL].drop_duplicates("ensembl_gene_id").set_index("ensembl_gene_id")
    out["onset_organ"] = top["organ"].reindex(out.index).fillna("")
    for c in ("steepness", "t50", "rise_time", "amp_up"):
        out[c] = top[c].reindex(out.index)
    out.loc[out["category"].isin(ZERO_CATEGORIES), "steepness"] = 0.0
    out["steepness_max"] = on.groupby("ensembl_gene_id")["steepness"].max().reindex(out.index)
    out["steepness_median"] = on.groupby("ensembl_gene_id")["steepness"].median().reindex(out.index)
    cols = ["category", "onset_organ", "steepness", "t50", "rise_time", "amp_up", "n_organs",
            "n_organs_expressed", "n_organs_onset", "steepness_max", "steepness_median"]
    return out[cols].reset_index()


# --------------------------------------------------------------------------------------------- driver
def steepness_tables(ts: pd.DataFrame, ages: pd.DataFrame, *, axis: str = "weeks", scale: str = "log2",
                     model: str = "monotone", amp_min: float = AMP_MIN, r2_min: float = R2_MIN,
                     smooth: bool = True, organs: list[str] | None = None) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Per-organ and per-gene onset tables from the tidy time series ``ts`` (ensembl_gene_id, group, median_tpm).

    axis: 'weeks' (prenatal stages, linear post-conception weeks; the primary definition),
          'stage' (prenatal stages, ordinal position 0, 1, 2, ... within the organ),
          'log2age' (all stages of the organ, log2 of post-conception age in weeks).
    scale: 'log2' (x = log2(1 + TPM), primary) or 'linear' (x = TPM; the amplitude rule becomes
           fit(end of rise) - fit(start of rise) >= amp_min x (1 + fit(start of rise)), i.e. the same fold rise of
           1 + TPM for amp_min = 1, evaluated through ``linear_amp``).
    model: 'monotone' (primary) or 'unimodal' (see ``profile_metrics``).
    """
    g = ages if axis == "log2age" else ages[ages["prenatal"]]
    per = []
    for organ, go in g.groupby("organ", sort=True):
        if organs is not None and organ not in organs:
            continue
        go = go.sort_values("wpc")
        T = {"weeks": go["wpc"].to_numpy(float), "stage": np.arange(len(go), dtype=float),
             "log2age": np.log2(go["wpc"].to_numpy(float))}[axis]
        w = ts[ts["group"].isin(go["group"])].pivot(index="ensembl_gene_id", columns="group", values="median_tpm")
        w = w[go["group"].tolist()].sort_index()
        tpm = w.to_numpy(float)
        if np.isnan(tpm).any():
            raise RuntimeError(f"missing cells in the {organ} series")
        if scale == "log2":
            tab = organ_table(np.log2(1 + tpm), T, tpm.max(axis=1), model=model, amp_min=amp_min, r2_min=r2_min,
                              smooth=smooth)
        elif scale == "linear":
            tab = linear_table(tpm, T, model=model, amp_min=amp_min, r2_min=r2_min, smooth=smooth)
        else:
            raise ValueError(scale)
        tab.insert(0, "ensembl_gene_id", w.index.to_numpy())
        tab.insert(1, "organ", organ)
        tab.insert(2, "n_stages", len(go))
        per.append(tab)
    per = pd.concat(per, ignore_index=True)
    return per, gene_summary(per)


def linear_table(tpm: np.ndarray, T: np.ndarray, *, model: str = "monotone", amp_min: float = AMP_MIN,
                 r2_min: float = R2_MIN, smooth: bool = True) -> pd.DataFrame:
    """Linear-TPM variant: fits, R^2 and rise times on TPM. The amplitude thresholds keep their meaning (a rise of
    amp_min log2 units of 1 + TPM) because every amplitude is re-expressed as log2(1 + fit_high) - log2(1 + fit_low)
    before it is compared with amp_min."""
    Y = runmed3(tpm) if smooth else tpm
    uni, _ = unimodal_fit_batch(Y)
    mono = isotonic_fit_batch(Y)
    lg = lambda v: np.log2(1 + np.maximum(v, 0.0))
    rows = []
    for i in range(len(tpm)):
        x, u, m = tpm[i], uni[i], mono[i]
        mode = int(np.argmax(u))
        rise = m if model == "monotone" else u[:mode + 1]
        a_up = float(lg(rise[-1]) - lg(rise[0]))
        u_up, u_down = float(lg(u[mode]) - lg(u[0])), float(lg(u[mode]) - lg(u[-1]))
        # geometry on TPM with the amplitude rule switched on (0) or off (inf) according to the log-scale amplitude
        r = profile_metrics(x, T, x.max(), m, u, model=model, r2_min=r2_min, smooth=smooth,
                            amp_min=0.0 if a_up >= amp_min - TOL else np.inf)
        if r["category"] in ("transient", "decreasing", "flat"):
            r["category"] = ("transient" if u_up >= amp_min - TOL else
                             "decreasing" if u_down >= amp_min - TOL else "flat")
        r.update(amp_up=a_up, unimodal_amp_up=u_up, unimodal_amp_down=u_down)
        rows.append(r)
    return pd.DataFrame(rows)
