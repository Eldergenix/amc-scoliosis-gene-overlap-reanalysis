"""Merge one track bundle (and its raw cache) into this repository.

Usage: python scripts/merge_track.py <bundle.tar.gz> [raw_cache.tar] [--report out.json]

Rules: a file that does not exist here is added. A file that exists with the same bytes is left alone. For a file
that exists with different bytes the copy in this repository is kept and the path is reported as a conflict, except
data/raw/MANIFEST.json and data/raw/MANIFEST_*_entries.json, whose new entries are appended to data/raw/MANIFEST.json
(an entry whose key already exists with a different SHA-256 is reported and not overwritten). Paths outside the
repository, absolute paths and macOS resource-fork files are refused.
"""
import hashlib
import json
import sys
import tarfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PREFIXES = ("amc-sc-mechanogenomics/", "./")


def _rel(name: str):
    for p in PREFIXES:
        if name.startswith(p):
            name = name[len(p):]
    path = Path(name)
    if path.is_absolute() or ".." in path.parts or path.name.startswith("._") or path.name == ".DS_Store":
        return None
    if path.parts and path.parts[0] in (".git", "__pycache__", ".pytest_cache"):
        return None
    if "__pycache__" in path.parts:
        return None
    return path


def _merge_manifest(new_entries: dict, report: dict):
    mp = ROOT / "data/raw/MANIFEST.json"
    man = json.loads(mp.read_text())
    if isinstance(new_entries, list):          # a step that downloaded nothing may deliver an empty list
        if new_entries:
            raise ValueError("manifest entries delivered as a non-empty list; expected a mapping path -> entry")
        new_entries = {}
    for k, v in new_entries.items():
        if k not in man:
            man[k] = v
            report["manifest_new"] += 1
        elif man[k].get("sha256") != v.get("sha256"):
            report["manifest_conflicts"].append(k)
    mp.write_text(json.dumps(man, indent=1, sort_keys=True))


def merge(tar_path: Path, report: dict, raw: bool = False):
    with tarfile.open(tar_path) as tf:
        for m in tf.getmembers():
            if not m.isfile():
                continue
            rel = _rel(m.name)
            if rel is None:
                report["refused"].append(m.name)
                continue
            data = tf.extractfile(m).read()
            if rel.as_posix() == "data/raw/MANIFEST.json" or (rel.parent.as_posix() == "data/raw" and rel.name.startswith("MANIFEST_")):
                _merge_manifest(json.loads(data), report)
                if rel.name != "MANIFEST.json" and not (ROOT / rel).exists():
                    (ROOT / rel).write_bytes(data)
                    report["added"].append(rel.as_posix())
                continue
            dest = ROOT / rel
            if dest.exists():
                if hashlib.sha256(dest.read_bytes()).hexdigest() == hashlib.sha256(data).hexdigest():
                    report["identical"] += 1
                else:
                    report["conflict_kept_main"].append(rel.as_posix())
                continue
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(data)
            report["added_raw" if raw else "added"].append(rel.as_posix())


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    out = sys.argv[sys.argv.index("--report") + 1] if "--report" in sys.argv else None
    args = [a for a in args if a != out]
    report = {"added": [], "added_raw": [], "identical": 0, "conflict_kept_main": [], "refused": [], "manifest_new": 0, "manifest_conflicts": []}
    merge(Path(args[0]), report)
    if len(args) > 1:
        merge(Path(args[1]), report, raw=True)
    summary = {k: (len(v) if isinstance(v, list) and k in ("added", "added_raw") else v) for k, v in report.items()}
    print(json.dumps(summary))
    if out:
        Path(out).write_text(json.dumps(report, indent=1))
