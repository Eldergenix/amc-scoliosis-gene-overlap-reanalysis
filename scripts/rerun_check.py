"""Clean re-run check of step runners: python scripts/rerun_check.py <record.json> m15 m16 ...

For each step the files under results/<step>/ are hashed, the folder is moved to a backup, the runner
(scripts/run_milestone.py <step>) is run, and the regenerated files are compared by SHA-256. If the runner fails, the
backup is restored. The record is updated after every step, so the check can be run in several calls.
"""
import hashlib
import json
import shutil
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def hashes(d):
    return {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in sorted(d.rglob("*")) if p.is_file() and not p.name.startswith(".")}


if __name__ == "__main__":
    rec_path = Path(sys.argv[1])
    rec = json.loads(rec_path.read_text()) if rec_path.exists() else {"steps": {}}
    backup = ROOT.parent / "rerun_backup"
    backup.mkdir(exist_ok=True)
    for mk in sys.argv[2:]:
        d = ROOT / "results" / mk
        before = hashes(d)
        b = backup / mk
        if b.exists():
            shutil.rmtree(b)
        shutil.move(str(d), str(b))
        t0 = time.time()
        r = subprocess.run([sys.executable, "scripts/run_milestone.py", mk], cwd=ROOT, capture_output=True, text=True)
        secs = round(time.time() - t0)
        if r.returncode != 0:
            if d.exists():
                shutil.rmtree(d)
            shutil.move(str(b), str(d))
            rec["steps"][mk] = {"runner_failed": True, "seconds": secs, "stderr_tail": r.stderr[-1500:]}
        else:
            after = hashes(d)
            changed = sorted(k for k in before if k in after and after[k] != before[k])
            missing = sorted(set(before) - set(after))
            for k in missing:                      # files the runner does not write (written by a build stage) are put back
                (ROOT / k).parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(b / Path(k).relative_to(Path("results") / mk), ROOT / k)
            rec["steps"][mk] = {"runner_failed": False, "seconds": secs, "files_before": len(before),
                                "regenerated": len(before) - len(missing), "regenerated_identical": len(before) - len(missing) - len(changed),
                                "changed": changed, "not_regenerated_by_runner": missing, "new_after": sorted(set(after) - set(before))}
            if changed:                              # keep the merged (gated) state; the difference is recorded
                for k in changed:
                    shutil.copy2(b / Path(k).relative_to(Path("results") / mk), ROOT / k)
            shutil.rmtree(b)
        rec_path.parent.mkdir(parents=True, exist_ok=True)
        rec_path.write_text(json.dumps(rec, indent=1))
        print(mk, json.dumps({k: v for k, v in rec["steps"][mk].items() if k not in ("stderr_tail",)})[:400], flush=True)
