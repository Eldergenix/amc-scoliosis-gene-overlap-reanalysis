"""M27 bookkeeping after the downloads: manifest entries of this step, the list of upstream files that are not in
the raw cache, and copies of the download logs under data/processed/.  Usage: python scripts/m27_finalize.py"""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import pandas as pd                                            # noqa: E402

from amc_sc import EXTERNAL, PROCESSED, RAW                    # noqa: E402
from amc_sc import fetch as F                                  # noqa: E402
from amc_sc import mr_sources as S                             # noqa: E402


def main():
    man = F._load_manifest()
    mine = {k: v for k, v in man.items() if k.startswith("m27/")}
    missing = [k for k in mine if not (EXTERNAL / k).exists()]
    stale = [k for k in mine if k not in missing and F.sha256_file(EXTERNAL / k) != mine[k]["sha256"]]
    if missing or stale:
        raise SystemExit(f"manifest entries without a matching file: missing {missing}, stale {stale}")
    (RAW / "MANIFEST_m27_entries.json").write_text(json.dumps(mine, indent=2, sort_keys=True))
    rows = []
    for key in S.PRIORITY:
        e = mine.get(S.extract_name(key))
        s = S.SOURCES[key]
        rows.append({"key": key, "accession": s["accession"], "url": s["url"],
                     "status": "fetched whole, reduced to an extract, not stored" if e else "not retrieved",
                     "bytes": e["upstream_bytes"] if e else "", "sha256": e["upstream_sha256"] if e else "",
                     "md5": e["upstream_md5"] if e else "",
                     "md5_verified_against_publisher": e["upstream_md5_verified_against_publisher"] if e else "",
                     "retrieved_utc": e["retrieved_utc"] if e else "", "extract_in_raw_cache": S.extract_name(key) if e else ""})
    pd.DataFrame(rows).to_csv(PROCESSED / "m27_files_not_in_raw_cache.csv", index=False, lineterminator="\n")
    for name in ("fetch_progress.log", "upstream_records.json", "panel_EUR_build.log", "panel_EAS_build.log"):
        src = EXTERNAL / "m27" / name
        if src.exists():
            (PROCESSED / f"m27_{name}").write_bytes(src.read_bytes())
    print(len(mine), "manifest entries;", sum(1 for r in rows if r["sha256"]), "upstream files recorded")


if __name__ == "__main__":
    main()
