"""Launcher for the M22 runner (inserts src into sys.path, as scripts/run_milestone.py does for other steps).

Usage: python scripts/run_m22.py [--out DIR] [stage ...]
stages: sources xbridge chain uncertainty stability validation summary (default: all)
--out DIR writes every output to DIR instead of results/m22/ (second run for the byte-identity check).
"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

if __name__ == "__main__":
    import amc_sc.m22 as m22
    args = sys.argv[1:]
    out = None
    if args and args[0] == "--out":
        out, args = args[1], args[2:]
    m22.run(stages=tuple(args) or m22.ALL_STAGES, out=out)
