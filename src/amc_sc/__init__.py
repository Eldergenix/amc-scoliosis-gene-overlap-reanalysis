"""AMC-SC MechanoGenomics pipeline."""
from pathlib import Path

SEED = 42
REPO_ROOT = Path(__file__).resolve().parents[2]
RAW = REPO_ROOT / "data" / "raw"
EXTERNAL = RAW / "external"
PROCESSED = REPO_ROOT / "data" / "processed"
RESULTS = REPO_ROOT / "results"
FIGURES = REPO_ROOT / "figures"
