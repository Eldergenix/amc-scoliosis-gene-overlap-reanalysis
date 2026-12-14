"""Run one milestone's runner from this checkout: python scripts/run_milestone.py m3"""
import importlib
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

if __name__ == "__main__":
    mk = sys.argv[1]
    t0 = time.time()
    importlib.import_module(f"amc_sc.{mk}").run()
    print(f"{mk}: runner finished in {time.time() - t0:.0f} s")
