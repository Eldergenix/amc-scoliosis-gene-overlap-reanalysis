"""M29 helpers: rendering and validating registered items, hashing, deterministic archives.  No data analysis."""
from __future__ import annotations

import gzip
import hashlib
import io
import json
import tarfile
from pathlib import Path

import pandas as pd

from . import registration_items as R

RULE_FIELDS = ["item_id", "registrable", "origin", "source_step", "source_row", "prediction_files", "claim",
               "direction", "model_level", "scoring_source", "new_data_rule", "reference_state", "unit",
               "statistic", "rule_type", "params", "sidedness", "alpha", "min_counts", "look_schedule",
               "confirmed_if", "refuted_if", "not_assessable_if", "secondary", "earliest_scoring_date",
               "last_scoring_date", "outcome_data_status", "caveats", "reason_not_registrable"]


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def sha256_file(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def render_item(it: dict) -> str:
    """Markdown block of one item (same text in the design section and in REGISTRATION.md)."""
    head = f"#### {it['item_id']} ({'registered' if it['registrable'] else 'inventoried, not registrable'})"
    if not it["registrable"]:
        return "\n".join([head, f"- Source: {it['origin']}; row {it['source_row']}; files: "
                          + ", ".join(it["prediction_files"]),
                          f"- Model level: {it['model_level']}",
                          f"- Reason not registrable: {it['reason_not_registrable']}",
                          "- Verdict at any time: not assessable (not an empirical prediction)", ""])
    rows = [("Source", f"{it['origin']}; row {it['source_row']}; files: " + ", ".join(it["prediction_files"])),
            ("Claim", it["claim"]), ("Predicted direction", it["direction"]), ("Model level", it["model_level"]),
            ("Data that will score it", it["scoring_source"]), ("How a new release or report is recognised",
                                                                it["new_data_rule"]),
            ("Reference state", it["reference_state"]), ("Unit / analysis set", it["unit"]),
            ("Statistic", it["statistic"]),
            ("Scorer rule type and fixed parameters", f"`{it['rule_type']}` " + json.dumps(it["params"], sort_keys=True)),
            ("Sidedness, alpha", f"{it['sidedness']}, {it['alpha']}"), ("Minimum counts", it["min_counts"]),
            ("Look schedule", it["look_schedule"]), ("Confirmed", it["confirmed_if"]), ("Refuted", it["refuted_if"]),
            ("Not assessable", it["not_assessable_if"]), ("Secondary (not deciding)", it["secondary"]),
            ("Scoring window", f"{it['earliest_scoring_date']} to {it['last_scoring_date']}"),
            ("Outcome data at the freeze", it["outcome_data_status"]), ("Caveats", it["caveats"])]
    return "\n".join([head] + [f"- **{k}.** {v}" for k, v in rows] + [""])


def render_items(items=None) -> str:
    return "\n".join(render_item(i) for i in (items or R.ITEMS))


def rules_frame(items=None) -> pd.DataFrame:
    rows = []
    for it in (items or R.ITEMS):
        r = {k: it.get(k, "") for k in RULE_FIELDS}
        r["prediction_files"] = "|".join(it["prediction_files"])
        r["params"] = json.dumps(it["params"], sort_keys=True)
        rows.append(r)
    return pd.DataFrame(rows, columns=RULE_FIELDS)


def validate_item(it: dict) -> list[str]:
    """Problems with an item's scoring rule (empty list = complete)."""
    out = []
    if it["registrable"]:
        for f in R.REQUIRED_FIELDS:
            v = it.get(f)
            if v is None or (isinstance(v, (str, list)) and len(v) == 0) or v == "none":
                out.append(f"{it['item_id']}: field {f} empty")
        if it["rule_type"] not in R.RULE_TYPES:
            out.append(f"{it['item_id']}: unknown rule type {it['rule_type']}")
        if not it["earliest_scoring_date"] > R.FREEZE_DATE:
            out.append(f"{it['item_id']}: earliest scoring date not after the freeze")
        if not it["last_scoring_date"] > it["earliest_scoring_date"]:
            out.append(f"{it['item_id']}: empty scoring window")
        src = it["scoring_source"] + " " + it["new_data_rule"]
        for ex in R.EXISTING_DATA:          # an existing source may be named only as excluded / reference
            if ex in it["scoring_source"] and "Exclud" not in it["scoring_source"]:
                out.append(f"{it['item_id']}: scoring source names existing data {ex}")
        if FIRST_NEW_TOKEN not in src and "new release" not in src.lower() and "release-<N>" not in src \
                and "as CG-IMPC" not in src:
            out.append(f"{it['item_id']}: no post-freeze rule for its scoring data")
    else:
        if not it.get("reason_not_registrable"):
            out.append(f"{it['item_id']}: not registrable without a reason")
        if it["rule_type"] != "not_registrable":
            out.append(f"{it['item_id']}: non-registrable item with a rule type")
    return out


FIRST_NEW_TOKEN = R.FIRST_NEW_DATE


def deterministic_targz(members: list[tuple[str, bytes]], out_path: Path) -> str:
    """Write a .tar.gz with fixed metadata (mtime 0, uid/gid 0, mode 0644, sorted names); returns its SHA-256."""
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w", format=tarfile.PAX_FORMAT) as tar:
        for name, data in sorted(members, key=lambda m: m[0]):
            ti = tarfile.TarInfo(name)
            ti.size, ti.mtime, ti.mode, ti.uid, ti.gid, ti.uname, ti.gname = len(data), 0, 0o644, 0, 0, "", ""
            tar.addfile(ti, io.BytesIO(data))
    raw = buf.getvalue()
    gz = io.BytesIO()
    with gzip.GzipFile(filename="", mode="wb", fileobj=gz, mtime=0, compresslevel=9) as fh:
        fh.write(raw)
    out_path.write_bytes(gz.getvalue())
    return sha256_bytes(gz.getvalue())
