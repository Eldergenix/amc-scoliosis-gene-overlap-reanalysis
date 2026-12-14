"""Launcher for the M20 runner (inserts src into sys.path, as scripts/run_milestone.py does for other steps)."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

if __name__ == "__main__":
    import amc_sc.m20 as m20
    ans = m20.run(steps=tuple(sys.argv[1:]) or m20.ALL_STEPS)
    print("[m20]", ans["answer_statement"])
