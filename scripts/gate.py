"""Milestone gate: run one milestone's tests and require zero failures, errors AND skips.

Usage: python scripts/gate.py m0
Writes results/gates/<milestone>.json. Exit code 0 only if the gate passes.
"""
import json
import os
import subprocess
import sys
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def main(milestone: str) -> int:
    out = ROOT / "results" / "gates"
    out.mkdir(parents=True, exist_ok=True)
    xml = out / f"{milestone}.junit.xml"
    proc = subprocess.run([sys.executable, "-m", "pytest", f"tests/test_{milestone}.py", "-q",
                           "-p", "no:cacheprovider", f"--junitxml={xml}"], cwd=ROOT,
                          capture_output=True, text=True,
                          env={**os.environ, "PYTHONPATH": str(ROOT / "src")})
    suite = ET.parse(xml).getroot()
    suite = suite if suite.tag == "testsuite" else suite.find("testsuite")
    counts = {k: int(suite.get(k, 0)) for k in ("tests", "failures", "errors", "skipped")}
    passed = counts["tests"] > 0 and not (counts["failures"] or counts["errors"] or counts["skipped"])
    commit = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT, capture_output=True,
                            text=True).stdout.strip()
    rec = {"milestone": milestone, **counts, "gate_passed": passed, "git_commit": commit,
           "utc": datetime.now(timezone.utc).isoformat(timespec="seconds")}
    (out / f"{milestone}.json").write_text(json.dumps(rec, indent=2))
    xml.unlink()
    print(json.dumps(rec))
    if not passed:
        print(proc.stdout[-3000:])
    return 0 if passed else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
