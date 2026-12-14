#!/usr/bin/env bash
# One-command reproduction: runs every milestone from the cached public data (data/raw/external),
# then every gate, the figures and the manuscript sources. Requires the pinned environment (pyproject.toml / requirements.txt).
# Milestone runners never download anything that is already cached; see README.md for the files that must be present.
set -euo pipefail
cd "$(dirname "$0")"
PY="${PYTHON:-python}"
for m in m0 m1 m2 m3 m4 m5; do
  echo "=== running $m ==="
  "$PY" scripts/run_milestone.py "$m"
done
for m in m0 m1 m2 m3 m4 m5; do
  "$PY" scripts/gate.py "$m"
done
# Extension M7-M13 (runners read cached raw files and the intermediates data/processed/m<k>_*)
for m in m7 m8 m9 m10 m11 m12 m13; do
  echo "=== running $m ==="
  "$PY" scripts/run_milestone.py "$m"
done
for m in m7 m8 m9 m10 m11 m12 m13; do
  "$PY" scripts/gate.py "$m"
done
"$PY" scripts/primary_tests.py             # results/m14/primary_tests_m7_m13.csv (Benjamini-Hochberg, family size 7)
# Tier 3, M15-M27 (M23 was not run). Runners read cached raw files and the intermediates data/processed/m<k>_*;
# M19 takes about one hour, M20 about 20 minutes with AMC_SC_JOBS=6. Predictor and sampler build stages (M18, M21) are not re-run.
for m in m15 m16 m17 m18 m19 m20 m21 m22 m24 m25 m26 m27; do
  echo "=== running $m ==="
  "$PY" scripts/run_milestone.py "$m"
done
for m in m15 m16 m17 m18 m19 m20 m21 m22 m24 m25 m26 m27; do
  "$PY" scripts/gate.py "$m"
done
"$PY" scripts/primary_tests.py tier3       # results/m28/primary_tests_tier3.csv and _options.csv (family size 8)
"$PY" scripts/lead_audit.py                # results/m28/lead_audit.json (independent recomputation of M17 and M21)
"$PY" scripts/make_figures.py
"$PY" scripts/network_absence.py          # results/m6/network_absence_breakdown.json
"$PY" scripts/tier3_notes.py               # results/m28/tier3_notes.json (M22 paragraph and prediction-table rows, from result files)
"$PY" scripts/generate_report.py          # paper/manuscript.md and .tex from the result files
"$PY" scripts/gate.py m6                   # integration gate (needs results/m6/reproducibility.json, see README.md)
"$PY" scripts/gate.py m14                  # integration gate of the extension (needs results/m14/reproducibility.json)
"$PY" scripts/gate.py m28                  # integration gate of Tier 3 (needs results/m28/reproducibility.json)
echo "all milestones, gates, figures and manuscript sources completed"
