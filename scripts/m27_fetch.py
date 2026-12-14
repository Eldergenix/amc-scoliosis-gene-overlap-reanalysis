"""M27 downloads (design 1.9).  Usage: python scripts/m27_fetch.py <exposure key> [<exposure key> ...]

Both AIS files are fetched first and held in memory; each exposure file is then fetched, verified, reduced to its
extract and dropped; after every exposure the two AIS extracts are rewritten so that they hold the rows needed by
all exposures fetched so far.  Nothing but the extracts is written to disk.  Progress goes to
data/raw/external/m27/fetch_progress.log.  Exposures that already have an extract are skipped."""
import json
import os
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import numpy as np                                             # noqa: E402

from amc_sc import EXTERNAL                                    # noqa: E402
from amc_sc import mr_sources as S                             # noqa: E402

LOG = EXTERNAL / "m27" / "fetch_progress.log"
UPSTREAM = EXTERNAL / "m27" / "upstream_records.json"
WORKERS = int(os.environ.get("M27_WORKERS", "24"))


def log(msg):
    LOG.parent.mkdir(parents=True, exist_ok=True)
    with open(LOG, "a") as fh:
        fh.write(f"{datetime.now(timezone.utc).isoformat(timespec='seconds')} {msg}\n")


def remember(key, rec):
    d = json.loads(UPSTREAM.read_text()) if UPSTREAM.exists() else {}
    d.setdefault(key, []).append(rec)
    UPSTREAM.write_text(json.dumps(d, indent=1, sort_keys=True))


def get(key):
    t0 = time.time()
    log(f"{key}: download start ({S.SOURCES[key]['url']}), free disk {S.free_bytes() / 1e9:.2f} GB")
    body, rec = S.download_bytes(key, workers=WORKERS, log=log)
    remember(key, rec)
    log(f"{key}: complete, {rec['bytes']} bytes, md5 {rec['md5']} (publisher check: "
        f"{rec['md5_verified_against_publisher']}), sha256 {rec['sha256']}, {time.time() - t0:.0f} s")
    return body, rec


def write_outcomes(ais, akeys=None):
    have = [k for k in S.CANDIDATE_EXPOSURES if S.have_extract(k)]
    keep = (np.unique(np.concatenate([S.gws_keys(k) for k in have])) if have else np.empty(0, dtype=np.int64))
    desc = ("rows with p < 5e-8" + ("" if not have else ", plus rows at positions of exposure candidates (Wald "
            "chi-square >= 29.7168) in: " + ", ".join(S.SOURCES[k]["accession"] for k in have)))
    if akeys is not None:                                      # positions with p < 5e-8 in the other AIS file
        keep = np.union1d(keep, akeys)
        desc += ", plus rows at positions with p < 5e-8 in GCST90179478 or GCST008789"
    for k, (body, rec) in ais.items():
        p = S.write_extract(k, body, rec, keep, desc)
        log(f"{k}: extract written, {p.stat().st_size} bytes (exposures covered: {have})")


def main(keys):
    if keys == ["--outcomes-only"]:                            # final pass: AIS extracts for all exposures present
        log("run start: final outcome extracts")
        ais = {k: get(k) for k in ("ais_eur", "ais_jp")}
        akeys = np.unique(np.concatenate([S.gws_keys(k, ais[k][0]) for k in ais]))
        write_outcomes(ais, akeys)
        log("run finished")
        return
    todo = [k for k in keys if not S.have_extract(k)]
    log(f"run start: requested {keys}, to do {todo}, workers {WORKERS}")
    if not todo:
        return
    ais, held = {}, {}
    order = ["ais_eur"] + ([todo[0]] if todo[0] == "grip_r" else []) + ["ais_jp"]     # design priority order
    for k in order:
        try:
            (ais if k.startswith("ais") else held)[k] = get(k)
        except Exception as exc:                               # noqa: BLE001 - logged; outcome files are required
            log(f"{k}: download FAILED {exc!r}"[:400])
            if k.startswith("ais"):
                raise
    akeys = np.unique(np.concatenate([S.gws_keys(k, ais[k][0]) for k in ais]))
    write_outcomes(ais, akeys)                                 # interim: covers the exposures already present
    log(f"AIS position keys (p < 5e-8 in either AIS file): {len(akeys)}")
    for k in todo:
        try:
            body, rec = held.pop(k) if k in held else get(k)
            if k in S.COVARIATE_EXPOSURES:
                keep = np.unique(np.concatenate([akeys, S.gws_keys("grip_r")]))
                desc = ("rows at positions that are grip-strength (GCST90691861) candidates (Wald chi-square >= "
                        "29.7168) or have p < 5e-8 in GCST90179478 or GCST008789")
            else:
                keep = akeys
                desc = ("rows with Wald chi-square (beta/se)^2 >= 29.7168, plus rows at positions with p < 5e-8 "
                        "in GCST90179478 or GCST008789")
            p = S.write_extract(k, body, rec, keep, desc)
            del body
            log(f"{k}: extract written, {p.stat().st_size} bytes")
            if k in S.CANDIDATE_EXPOSURES:
                write_outcomes(ais, akeys)
        except Exception as exc:                               # noqa: BLE001 - logged, next file
            log(f"{k}: FAILED {exc!r}"[:400])
    log("run finished")


if __name__ == "__main__":
    main(sys.argv[1:])
