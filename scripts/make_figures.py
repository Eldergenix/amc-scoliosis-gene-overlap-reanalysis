"""Regenerate all publication figures (figures/*.pdf and *.png) from results/."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import matplotlib

matplotlib.use("Agg")
from amc_sc import plotting as PL  # noqa: E402

if __name__ == "__main__":
    captions = {}
    fns = [PL.fig_m0, PL.fig_m1, PL.fig_m2, PL.fig_m3, PL.fig_m4, PL.fig_m5]
    if (ROOT / "results/m14/primary_tests_m7_m13.csv").exists():
        fns.append(PL.fig_ext1)
    if (ROOT / "results/m28/primary_tests_tier3.csv").exists():
        fns.append(PL.fig_ext2)
    for fn in fns:
        fig = fn()
        captions[fn.__name__] = getattr(fig, "_caption", "")
        print("wrote", fn.__name__)
    (ROOT / "figures" / "captions.md").write_text("\n\n".join(f"**{k}** — {v}" for k, v in captions.items()) + "\n")
