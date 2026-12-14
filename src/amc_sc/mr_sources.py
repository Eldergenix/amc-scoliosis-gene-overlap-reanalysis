"""M27 data sources: registry, resumable download, row-subset extracts (stream filter) and manifest records.

Every upstream file is fetched whole INTO MEMORY with parallel Range requests (``remote._fill``; the publisher's
MD5 is verified where one is published), hashed, and reduced to an extract that keeps the header and a subset of
the data rows VERBATIM.  The complete file is never written to disk (free disk was at the 6 GB floor).  The extract's manifest entry records the SHA-256, MD5 and
byte count of the complete upstream file, the filter and the number of rows read and kept.  Nothing is
substituted for a failed download.
"""
from __future__ import annotations

import concurrent.futures as cf
import gzip
import hashlib
import io
import itertools
import shutil
import time
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

from . import EXTERNAL
from . import fetch as F
from . import remote as RM

FTP = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/"
CHI2_GWS = 29.7168                       # Wald chi-square for two-sided p = 5e-8 (design 1.4)
MIN_FREE_BYTES = 6 * 10**9               # design 1.9: stop downloading below 6 GB free
DIR = "m27"

PANUKB = dict(sep="\t", chr="chromosome", pos="base_pair_location", ea="effect_allele", oa="other_allele",
              beta="beta", se="standard_error", eaf="effect_allele_frequency", nlp="neg_log_10_p_value")


def _panukb(acc, trait, n, md5, role):
    return dict(accession=acc, trait=trait, n=n, ancestry="European", role=role, md5=md5,
                url=f"{FTP}GCST90691001-GCST90692000/{acc}/{acc}.tsv.gz", cols=PANUKB, kind="exposure")


SOURCES = {
    "ais_eur": dict(accession="GCST90179478", trait="Adolescent idiopathic scoliosis", ancestry="European (U.S.)",
                    n_cases=1358, n_controls=12507, role="primary outcome", kind="outcome",
                    md5="ff19b75efae12c582e87c5054643b073",
                    url=FTP + "GCST90179001-GCST90180000/GCST90179478/GCST90179478_buildGRCh37.tsv.gz",
                    cols=dict(sep="\t", chr="chromosome", pos="base_pair_location", p="p_value")),
    "ais_jp": dict(accession="GCST008789", trait="Adolescent idiopathic scoliosis", ancestry="East Asian (Japanese)",
                   n_cases=5327, n_controls=73884, role="secondary outcome (cross-ancestry)", kind="outcome",
                   md5="31c702165df7e29ba49923f8a30febeb",
                   url=FTP + "GCST008001-GCST009000/GCST008789/AIS_ImputationMETA.RSQR03_MAF005.txt.gz",
                   cols=dict(sep=r"\s+", chr="CHR", pos="BP", p="P")),
    "grip_r": _panukb("GCST90691861", "Hand grip strength right (UKB field 47)", 418827,
                      "4d7e808075fde522a1ebf2dd66b6bbd8", "primary exposure"),
    "alm": dict(accession="GCST90000025", trait="Appendicular lean mass", n=450243, ancestry="European",
                role="secondary exposure", kind="exposure", md5="1dcc733e167e3b1dac5841ad50d3fc0b",
                url=FTP + "GCST90000001-GCST90001000/GCST90000025/harmonised/"
                          "33097823-GCST90000025-EFO_0004980-Build37.f.tsv.gz",
                cols=dict(sep="\t", chr="chromosome", pos="base_pair_location", ea="effect_allele",
                          oa="other_allele", beta="beta", se="standard_error", eaf="effect_allele_frequency",
                          p="p_value")),
    "ebmd": dict(accession="GCST006979", trait="Heel bone mineral density (eBMD)", n=426824,
                 ancestry="European (British)", role="secondary exposure", kind="exposure", md5=None,
                 url=FTP + "GCST006001-GCST007000/GCST006979/Biobank2-British-Bmd-As-C-Gwas-SumStats.txt.gz",
                 cols=dict(sep="\t", chr="CHR", pos="BP", ea="EA", oa="NEA", beta="BETA", se="SE", eaf="EAF",
                           p="P.NI")),
    "height": _panukb("GCST90691864", "Standing height (UKB field 50)", 419596,
                      "fa496e6cec31aa2f63dfc3eb8e23e9f1", "exploratory covariate exposure"),
    "bmi": _panukb("GCST90691769", "Body mass index (UKB field 21001)", 419163,
                   "27d63e97431eb62640b0b68ec49f90d9", "exploratory covariate exposure"),
    "grip_l": _panukb("GCST90691860", "Hand grip strength left (UKB field 46)", 418776,
                      "dfc9cf07fae1a84032daf95cbf433458", "exploratory replicate exposure"),
}
PRIORITY = ["ais_eur", "grip_r", "ais_jp", "alm", "ebmd", "height", "bmi", "grip_l"]
CANDIDATE_EXPOSURES = ["grip_r", "alm", "ebmd", "grip_l"]      # exposures whose GWS rows define instruments
COVARIATE_EXPOSURES = ["height", "bmi"]                         # kept only at grip-candidate and AIS positions


def extract_name(key: str) -> str:
    return f"{DIR}/{SOURCES[key]['accession']}.{key}.extract.tsv.gz"


def extract_path(key: str) -> Path:
    return EXTERNAL / extract_name(key)


def have_extract(key: str) -> bool:
    m = F._load_manifest()
    p = extract_path(key)
    return p.exists() and extract_name(key) in m and m[extract_name(key)]["sha256"] == F.sha256_file(p)


def free_bytes() -> int:
    return shutil.disk_usage(EXTERNAL).free


def wait_for_disk(log=lambda m: None, poll: float = 30.0, max_wait: float = 3600.0) -> None:
    """Pause while free disk is below the floor (design 1.9); give up after ``max_wait`` seconds."""
    t0 = time.time()
    told = False
    while free_bytes() < MIN_FREE_BYTES:
        if not told:
            log(f"free disk {free_bytes() / 1e9:.2f} GB below the 6 GB floor: download paused")
            told = True
        if time.time() - t0 > max_wait:
            raise OSError(f"free disk stayed below the floor for {max_wait:.0f} s")
        time.sleep(poll)
    if told:
        log(f"free disk {free_bytes() / 1e9:.2f} GB: download resumed after {time.time() - t0:.0f} s")


def download_bytes(key: str, workers: int = 24, chunk: int = 1 << 20, log=lambda m: None) -> tuple[bytes, dict]:
    """Fetch the complete upstream file INTO MEMORY with parallel Range requests (nothing is written to disk).

    Returns (body, record) with the body's SHA-256 and MD5; a published MD5 that does not match raises.
    """
    s = SOURCES[key]
    url = s["url"]
    try:
        _, info = RM._range(url, 0, 0)
        total = info["total"]
        buf = bytearray(total)
        n_chunks = (total + chunk - 1) // chunk

        def work(i: int) -> int:
            a = i * chunk
            data = RM._fill(url, a, min(a + chunk, total) - 1)
            buf[a:a + len(data)] = data
            return len(data)

        got, t0 = 0, time.time()
        batch = workers * 4
        with cf.ThreadPoolExecutor(workers) as ex:
            for start in range(0, n_chunks, batch):
                wait_for_disk(log)
                got += sum(ex.map(work, range(start, min(start + batch, n_chunks))))
                log(f"{key}: {got / 1e6:.0f} of {total / 1e6:.0f} MB, {got / 1e6 / max(time.time() - t0, 1e-9):.2f} MB/s")
        if got != total:
            raise F.FetchError(f"{url}: received {got} of {total} bytes")
        body = bytes(buf)
        md5 = hashlib.md5(body).hexdigest()
        if s["md5"] is not None and md5 != s["md5"]:
            raise F.FetchError(f"{url}: md5 mismatch ({md5} != {s['md5']})")
    except F.FetchError as exc:
        F._log_failure(url, extract_name(key), str(exc)[:300])
        raise
    rec = {"url": url, "bytes": total, "md5": md5, "md5_verified_against_publisher": s["md5"] is not None,
           "sha256": hashlib.sha256(body).hexdigest(), "last_modified": info["last_modified"],
           "retrieved_utc": datetime.now(timezone.utc).isoformat(timespec="seconds")}
    return body, rec


def pos_key(chrom, pos) -> np.ndarray:
    """Integer key chromosome * 1e10 + position; non-autosomal or unparsable chromosomes give -1."""
    c = pd.to_numeric(pd.Series(chrom).astype(str).str.replace("chr", "", regex=False), errors="coerce")
    q = pd.to_numeric(pd.Series(pos), errors="coerce")
    ok = c.between(1, 22) & q.notna()
    out = np.full(len(c), -1, dtype=np.int64)
    out[ok.to_numpy()] = (c[ok].astype(np.int64) * 10**10 + q[ok].astype(np.int64)).to_numpy()
    return out


def _chunks(src, cols: dict, usecols: list[str], chunksize: int = 1_000_000):
    """Chunked string table from a gzip file given as a path or as bytes."""
    path = io.BytesIO(src) if isinstance(src, (bytes, bytearray)) else src
    return pd.read_csv(path, sep=cols["sep"], usecols=usecols, chunksize=chunksize, dtype=str,
                       compression="gzip", engine="c")


def keep_mask(key: str, chunk: pd.DataFrame, keys_keep: np.ndarray) -> np.ndarray:
    """Row filter of design 1.9 for one chunk (all columns are strings)."""
    s = SOURCES[key]
    c = s["cols"]
    k = pos_key(chunk[c["chr"]], chunk[c["pos"]])
    at_keys = np.isin(k, keys_keep) & (k >= 0)
    if s["kind"] == "outcome":
        p = pd.to_numeric(chunk[c["p"]], errors="coerce").to_numpy()
        return at_keys | (p < 5e-8)
    if key in COVARIATE_EXPOSURES:
        return at_keys
    b = pd.to_numeric(chunk[c["beta"]], errors="coerce").to_numpy()
    se = pd.to_numeric(chunk[c["se"]], errors="coerce").to_numpy()
    with np.errstate(divide="ignore", invalid="ignore"):
        chi2 = (b / se) ** 2
    return at_keys | (np.nan_to_num(chi2, nan=0.0) >= CHI2_GWS)


def gws_keys(key: str, src=None) -> np.ndarray:
    """Position keys of the rows that define candidates: p < 5e-8 (outcomes) or Wald chi-square >= 29.7168."""
    s = SOURCES[key]
    c = s["cols"]
    src = extract_path(key) if src is None else src
    use = [c["chr"], c["pos"]] + ([c["p"]] if s["kind"] == "outcome" else [c["beta"], c["se"]])
    out = []
    for ch in _chunks(src, c, use):
        m = keep_mask(key, ch, np.empty(0, dtype=np.int64))
        out.append(pos_key(ch.loc[m, c["chr"]], ch.loc[m, c["pos"]]))
    k = np.concatenate(out) if out else np.empty(0, dtype=np.int64)
    return np.unique(k[k >= 0])


def write_extract(key: str, body: bytes, up: dict, keys_keep: np.ndarray, description: str,
                  chunksize: int = 1_000_000) -> Path:
    """Reduce the full file (held in memory) to header + kept rows (verbatim lines); record it in the manifest."""
    s = SOURCES[key]
    c = s["cols"]
    use = [c["chr"], c["pos"]] + ([c["p"]] if s["kind"] == "outcome" else
                                  ([] if key in COVARIATE_EXPOSURES else [c["beta"], c["se"]]))
    dest = extract_path(key)
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_name(dest.name + ".part")
    n_read = n_kept = 0
    with gzip.GzipFile(fileobj=io.BytesIO(body)) as lines, open(tmp, "wb") as raw, \
            gzip.GzipFile(fileobj=raw, mode="wb", mtime=0, compresslevel=6) as out:
        out.write(lines.readline())                                     # header, verbatim
        for ch in _chunks(body, c, use, chunksize):
            mask = keep_mask(key, ch, keys_keep)
            block = list(itertools.islice(lines, len(ch)))
            if len(block) != len(ch):
                raise RuntimeError(f"{key}: line reader and table reader disagree on the number of rows")
            n_read += len(ch)
            for i in np.flatnonzero(mask):
                out.write(block[i])
            n_kept += int(mask.sum())
        if lines.readline():
            raise RuntimeError(f"{key}: lines left after the table reader finished")
    tmp.replace(dest)
    F._record(extract_name(key), {
        "url": s["url"], "sha256": F.sha256_file(dest), "bytes": dest.stat().st_size, "http_status": 206,
        "retrieved_utc": up["retrieved_utc"], "stored_as": "header plus a verbatim subset of the data rows",
        "filter": description, "rows_read": n_read, "rows_kept": n_kept,
        "upstream_sha256": up["sha256"], "upstream_md5": up["md5"], "upstream_bytes": up["bytes"],
        "upstream_md5_verified_against_publisher": up["md5_verified_against_publisher"],
        "upstream_last_modified": up["last_modified"],
        "extract_written_utc": datetime.now(timezone.utc).isoformat(timespec="seconds")})
    return dest
