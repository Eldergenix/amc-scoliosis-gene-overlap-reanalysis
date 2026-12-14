"""Family tables of the pre-registered primary tests of the extension.

Usage: python scripts/primary_tests.py            -> results/m14/primary_tests_m7_m13.csv (+ .json)
       python scripts/primary_tests.py tier3      -> results/m28/primary_tests_tier3.csv (+ .json)

Benjamini-Hochberg is applied within a family with the family size fixed in advance (7 for M7-M13; 8 for the
empirical Tier 3 steps). A test that is not assessable has no p-value and no q-value but still counts towards the
family size: q_(i) = min over j >= i of p_(j) * m / j, with ranks taken among the assessable tests and m the fixed
family size. This equals Benjamini-Hochberg with the not-assessable tests entered as p = 1.
Outcome after correction: 'supported' needs the step's own rule (raw p < 0.05 in the pre-stated direction) AND
q < 0.05; a test supported before but not after correction is 'supported before correction only'.
"""
import json
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
FAMILIES = {"m7_m13": ((7, 8, 9, 10, 11, 12, 13), "m14", "primary_tests_m7_m13"),
            "tier3": ((15, 16, 17, 21, 24, 25, 26, 27), "m28", "primary_tests_tier3")}
ALPHA = 0.05
_dec = ROOT / "results/m28/family_entry_decisions.json"
DECISIONS = {k: v for k, v in json.loads(_dec.read_text()).items() if not k.startswith("_")} if _dec.exists() else {}


def bh_fixed_family(pvals, m):
    """q-values for the assessable p-values (None = not assessable) with a fixed family size m."""
    idx = [i for i, p in enumerate(pvals) if p is not None]
    order = sorted(idx, key=lambda i: pvals[i])
    q = [None] * len(pvals)
    running = 1.0
    for rank in range(len(order), 0, -1):
        i = order[rank - 1]
        running = min(running, pvals[i] * m / rank)
        q[i] = min(running, 1.0)
    return q


def table(family: str) -> pd.DataFrame:
    steps, _, _ = FAMILIES[family]
    rows = []
    for k in steps:
        f = ROOT / f"results/m{k}/m{k}_primary_test.json"
        if not f.exists():
            rows.append({"step": f"M{k}", "status": "result file missing", "p_value": None, "outcome_step": "not assessable",
                         "primary_test": "", "n_total": None, "effect_name": "", "effect": None, "ci95_low": None, "ci95_high": None,
                         "reason_if_not_assessable": "step produced no primary-test file", "design_logged_utc": ""})
            continue
        d = json.loads(f.read_text())
        ci = d.get("ci95") or [None, None]
        p = d.get("p_value")
        out = d.get("outcome")
        note = ""
        dec = DECISIONS.get(f"M{k}") if family == "tier3" else None
        if dec and dec["enter_as"] == "not assessable":
            note = f"step record: {out}, p = {p}; entered as not assessable by decision of the lead ({dec['reason']})"
            d = dict(d, reason_if_not_assessable=dec["reason"])
            p, out = None, "not assessable"
        assert out in ("supported", "not supported", "not assessable"), (k, out)
        assert (p is None) == (out == "not assessable") or out == "not assessable", (k, p, out)
        rows.append({"step": f"M{k}", "status": "ok", "primary_test": d.get("primary_test", ""), "n_total": d.get("n_total"),
                     "effect_name": d.get("effect_name", ""), "effect": None if note else d.get("effect"),
                     "ci95_low": None if note else (ci[0] if isinstance(ci, (list, tuple)) else None), "ci95_high": None if note else (ci[1] if isinstance(ci, (list, tuple)) else None),
                     "p_value": None if out == "not assessable" else p, "outcome_step": out,
                     "reason_if_not_assessable": d.get("reason_if_not_assessable") or "", "design_logged_utc": d.get("design_logged_utc", ""), "entry_note": note})
    df = pd.DataFrame(rows)
    m = len(steps)
    df["family_size"] = m
    df["bh_q"] = bh_fixed_family([None if pd.isna(p) else float(p) for p in df["p_value"]], m)

    def final(r):
        if r.outcome_step == "not assessable":
            return "not assessable"
        if r.outcome_step == "supported":
            return "supported" if r.bh_q < ALPHA else "supported before correction only"
        return "not supported"
    df["outcome_after_correction"] = df.apply(final, axis=1)
    return df


if __name__ == "__main__":
    fam = sys.argv[1] if len(sys.argv) > 1 else "m7_m13"
    _, outdir, stem = FAMILIES[fam]
    df = table(fam)
    out = ROOT / "results" / outdir
    out.mkdir(parents=True, exist_ok=True)
    df.to_csv(out / f"{stem}.csv", index=False)
    summary = {"family": fam, "family_size": int(df.family_size.iloc[0]), "alpha": ALPHA,
               "n_assessable": int(df.p_value.notna().sum()),
               "outcomes": df.outcome_after_correction.value_counts().to_dict(),
               "rule": "Benjamini-Hochberg with fixed family size; not-assessable tests count towards the family size"}
    (out / f"{stem}.json").write_text(json.dumps(summary, indent=1))
    print(df[["step", "p_value", "bh_q", "outcome_step", "outcome_after_correction"]].to_string(index=False))
    if fam == "tier3":
        # M15 was not an unseen test (see CHANGELOG_RESEARCH.md, M14 addendum). The family table enters it as the pipeline
        # ran it; this file shows the family under the two alternatives. The follow-up session's p-value is read from
        # the citation table, never typed here.
        fu = pd.read_csv(ROOT / "data/external/followup/followup_tests.csv", keep_default_na=False).set_index("item")
        p_d = float(fu.loc["D", "p_text"].split()[-1])
        p27 = json.loads((ROOT / "results/m27/m27_primary_test.json").read_text())
        p26 = json.loads((ROOT / "results/m26/m26_primary_test.json").read_text())
        p26c = (p26.get("p_value_posthoc_calibrated") or {}).get("empirical_40_control_records")
        options = [("family as entered", {}),
                   ("M15 entered with the follow-up session's primary test (item D)", {"M15": (p_d, "supported")}),
                   ("M15 counted as not assessable", {"M15": (None, "not assessable")}),
                   ("M27 entered with the estimate of its step record", {"M27": (p27.get("p_value"), p27.get("outcome"))})]
        if p26c is not None:
            options.append(("M26 entered with its post hoc calibrated p-value", {"M26": (float(p26c), "supported" if p26c < ALPHA else "not supported")}))
        rows = []
        for name, changes in options:
            d2 = df.copy()
            for st, (pv, oc_) in changes.items():
                ii = d2.index[d2.step == st][0]
                d2.loc[ii, "p_value"] = pv
                d2.loc[ii, "outcome_step"] = oc_
            d2["bh_q"] = bh_fixed_family([None if pd.isna(p) else float(p) for p in d2["p_value"]], int(d2.family_size.iloc[0]))

            def fin(r):
                if r.outcome_step == "not assessable":
                    return "not assessable"
                if r.outcome_step == "supported":
                    return "supported" if r.bh_q < ALPHA else "supported before correction only"
                return "not supported"
            oc = d2.apply(fin, axis=1)
            keep = ~d2.step.isin(list(changes))
            rows.append({"option": name, "changed_step": ";".join(changes), "changed_step_p_value": ";".join("" if v[0] is None else f"{v[0]:.4g}" for v in changes.values()),
                         "changed_step_outcome": ";".join(oc[d2.step == st].iloc[0] for st in changes),
                         "n_supported": int((oc == "supported").sum()), "n_supported_before_correction_only": int((oc == "supported before correction only").sum()),
                         "n_not_supported": int((oc == "not supported").sum()), "n_not_assessable": int((oc == "not assessable").sum()),
                         "supported_steps": ";".join(d2.step[oc == "supported"]),
                         "other_steps_unchanged": bool((oc[keep].values == df.outcome_after_correction[keep].values).all())})
        pd.DataFrame(rows).to_csv(out / f"{stem}_options.csv", index=False)
