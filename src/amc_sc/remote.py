"""Fetch adapters for large remote files (track M3).

``amc_sc.fetch.fetch`` downloads a file in one request.  During M3 the connection through the sandbox proxy
was slow and stalled at random (single requests took between 3 s and several minutes per megabyte, and
long-lived transfers broke), so large files are fetched here with HTTP Range requests:

* ``fetch_ranged``        chunked download into data/raw/external/ with parallel chunks, a deadline per
                          chunk and resume; same cache and manifest conventions as ``fetch.fetch``; length
                          and the publisher's MD5 are verified before the SHA-256 is recorded;
* ``tar_extract_sorted``  extract selected members from a remote, name-sorted tar archive without downloading
                          it: binary search over 512-byte-aligned tar headers, then a header-by-header walk.

Small requests are "hedged": the same request is issued on a few connections and the first complete,
length-checked answer is used.  Failures are appended to data/raw/fetch_failures.jsonl and raised; nothing
is substituted.
"""
from __future__ import annotations

import concurrent.futures as cf
import hashlib
import json
import os
import threading
import time
from datetime import datetime, timezone
from typing import Callable

import requests

from . import EXTERNAL
from . import fetch as F

CHUNK = 1 << 20
WORKERS = 6
HEDGE = 3
_POOL = cf.ThreadPoolExecutor(max_workers=24, thread_name_prefix="range")
_LOCAL = threading.local()


def _now() -> str:
    return datetime.now(timezone.utc).isoformat()


def _session() -> requests.Session:
    if getattr(_LOCAL, "session", None) is None:
        _LOCAL.session = requests.Session()
    return _LOCAL.session


def _get_range(url: str, start: int, end: int, deadline: float) -> tuple[bytes, dict]:
    """One attempt at bytes ``start..end`` (inclusive) with a total time limit; raises on any shortfall."""
    t0 = time.monotonic()
    try:
        r = _session().get(url, headers={"Range": f"bytes={start}-{end}"}, timeout=(15.0, 15.0), stream=True)
    except requests.exceptions.RequestException:
        _LOCAL.session = None
        raise
    try:
        if F._is_block(None, r):
            raise F.NetworkBlocked(f"{url}: blocked by network policy")
        if r.status_code != 206:
            raise F.FetchError(f"HTTP {r.status_code}")
        total = int(r.headers["Content-Range"].split("/")[1])
        want = min(end, total - 1) - start + 1
        buf = bytearray()
        for piece in r.iter_content(1 << 16):
            buf += piece
            if time.monotonic() - t0 > deadline:
                raise requests.exceptions.Timeout(f"deadline {deadline:.0f}s exceeded at {len(buf)} of {want} bytes")
        if len(buf) != want:
            raise F.FetchError(f"short read {len(buf)} of {want}")
        return bytes(buf), {"total": total, "last_modified": r.headers.get("Last-Modified")}
    except Exception:
        _LOCAL.session = None
        raise
    finally:
        r.close()


def _fill(url: str, start: int, end: int, max_idle: int = 25) -> bytes:
    """Bytes ``start..end`` (inclusive), continuing after every stall from the last byte received.

    Nothing already received is thrown away; the call fails only after ``max_idle`` consecutive attempts
    that deliver no byte.
    """
    buf = bytearray()
    want = end - start + 1
    idle = 0
    last = "unknown"
    while len(buf) < want:
        got = 0
        try:
            r = _session().get(url, headers={"Range": f"bytes={start + len(buf)}-{end}"}, timeout=(15.0, 15.0),
                               stream=True)
            try:
                if F._is_block(None, r):
                    raise F.NetworkBlocked(f"{url}: blocked by network policy")
                if r.status_code != 206:
                    raise F.FetchError(f"HTTP {r.status_code}")
                for piece in r.iter_content(1 << 15):
                    piece = piece[: want - len(buf)]
                    buf += piece
                    got += len(piece)
            finally:
                r.close()
        except F.NetworkBlocked:
            raise
        except Exception as exc:                               # noqa: BLE001 - stall or drop: continue from here
            last = repr(exc)[:200]
            _LOCAL.session = None
        if got == 0:
            idle += 1
            if idle >= max_idle:
                raise F.FetchError(f"{url} bytes {start}-{end}: no progress in {max_idle} attempts ({last})")
            time.sleep(min(10.0, float(idle)))
        else:
            idle = 0
    return bytes(buf)


def _range(url: str, start: int, end: int, *, retries: int = 30, hedge: int = HEDGE) -> tuple[bytes, dict]:
    """Bytes ``start..end`` of ``url`` with hedged attempts and retries; returns (data, info)."""
    deadline = 20.0 + (end - start + 1) / 20_000.0            # allow down to 20 kB/s
    last = "unknown"
    for attempt in range(retries):
        futs = [_POOL.submit(_get_range, url, start, end, deadline) for _ in range(hedge)]
        for fut in cf.as_completed(futs):
            try:
                res = fut.result()
                for other in futs:
                    other.cancel()
                return res
            except F.NetworkBlocked:
                raise
            except Exception as exc:                          # noqa: BLE001 - every failure is retried, then logged
                last = repr(exc)[:200]
                if "HTTP 404" in last or "HTTP 416" in last:
                    raise F.FetchError(f"{url} bytes {start}-{end}: {last}") from exc
        time.sleep(min(10.0, 1.0 + attempt))
    raise F.FetchError(f"{url} bytes {start}-{end}: failed after {retries} hedged attempts ({last})")


def fetch_ranged(url: str, name: str, *, md5: str | None = None, chunk: int = CHUNK, workers: int = WORKERS,
                 force: bool = False, max_rounds: int = 200):
    """Download ``url`` to data/raw/external/``name`` in parallel Range chunks (resumable); returns the path."""
    dest = EXTERNAL / name
    dest.parent.mkdir(parents=True, exist_ok=True)
    man = F._load_manifest()
    if dest.exists() and not force and name in man and man[name]["sha256"] == F.sha256_file(dest):
        return dest
    part = dest.with_suffix(dest.suffix + ".part")
    state_p = dest.with_suffix(dest.suffix + ".part.json")
    try:
        _, info = _range(url, 0, 0)
        total = info["total"]
        state = json.loads(state_p.read_text()) if state_p.exists() and part.exists() else None
        if not state or state.get("total") != total or state.get("chunk") != chunk \
                or state.get("last_modified") != info["last_modified"]:
            state = {"total": total, "chunk": chunk, "last_modified": info["last_modified"], "done": []}
            with open(part, "wb") as fh:
                fh.truncate(total)
        done = set(state["done"])
        n_chunks = (total + chunk - 1) // chunk
        fd = os.open(part, os.O_RDWR)
        lock = threading.Lock()

        def work(i: int):
            a = i * chunk
            data = _fill(url, a, min(a + chunk, total) - 1)
            os.pwrite(fd, data, a)
            with lock:
                done.add(i)
                if len(done) % 8 == 0:
                    state["done"] = sorted(done)
                    state_p.write_text(json.dumps(state))

        try:
            for _ in range(max_rounds):
                todo = [i for i in range(n_chunks) if i not in done]
                if not todo:
                    break
                with cf.ThreadPoolExecutor(workers) as ex:
                    for fut in cf.as_completed([ex.submit(work, i) for i in todo]):
                        exc = fut.exception()
                        if isinstance(exc, F.NetworkBlocked):
                            raise exc
        finally:
            os.close(fd)
            state["done"] = sorted(done)
            state_p.write_text(json.dumps(state))
        if len(done) != n_chunks:
            raise F.FetchError(f"{url}: {len(done)} of {n_chunks} chunks after {max_rounds} rounds (partial file kept)")
        got_md5 = hashlib.md5(part.read_bytes()).hexdigest()
        if md5 is not None and got_md5 != md5:
            part.unlink()
            state_p.unlink()
            raise F.FetchError(f"{url}: md5 mismatch ({got_md5} != {md5}); partial file removed")
    except F.FetchError as exc:
        F._log_failure(url, name, str(exc)[:300])
        raise
    part.replace(dest)
    state_p.unlink()
    F._record(name, {"url": url, "sha256": F.sha256_file(dest), "md5": got_md5,
                     "md5_verified_against_publisher": md5 is not None, "bytes": dest.stat().st_size,
                     "http_status": 206, "retrieved_utc": _now(), "last_modified": info["last_modified"]})
    return dest


# ----------------------------------------------------------------------------- remote tar
def parse_tar_header(block: bytes):
    """Return (name, size) if ``block`` is a valid ustar header (magic and checksum), else None."""
    if len(block) < 512 or block[257:262] != b"ustar":
        return None
    try:
        stored = int(block[148:156].rstrip(b"\0 ").decode() or "0", 8)
        size = int(block[124:136].rstrip(b"\0 ").decode() or "0", 8)
    except ValueError:
        return None
    if sum(block[:148]) + 8 * 32 + sum(block[156:512]) != stored:
        return None
    return block[:100].rstrip(b"\0").decode("utf-8", "replace"), size


def _first_header(url: str, offset: int, window: int = 128 << 10, max_windows: int = 64):
    """First valid tar header at or after ``offset`` (512-aligned): (abs_offset, name, size, total)."""
    offset -= offset % 512
    for _ in range(max_windows):
        data, info = _range(url, offset, offset + window - 1)
        for k in range(0, len(data) - 511, 512):
            h = parse_tar_header(data[k:k + 512])
            if h:
                return offset + k, h[0], h[1], info["total"]
        offset += len(data) - (len(data) % 512)
        if offset >= info["total"] or len(data) < 512:
            break
    return None


def tar_extract_sorted(url: str, name: str, key: Callable[[str], str], targets: list[str],
                       keep: Callable[[str], bool], dest_dir: str, index_name: str | None = None) -> dict:
    """Extract members of a remote tar whose member names are sorted by ``key(name)``.

    For each target key: binary-search the archive for the first member with that key, then walk the
    512-byte headers one by one and download only the members with ``keep(member_name)`` to
    EXTERNAL/dest_dir.  Headers seen are written to an index file (member -> offset, size) after every
    step, so an interrupted run resumes without repeating requests.  The archive is never downloaded as a
    whole, so no whole-file hash exists; each stored member is hashed and its byte offset recorded.
    """
    out_dir = EXTERNAL / dest_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    idx_path = out_dir / (index_name or "tar_index.json")
    idx = json.loads(idx_path.read_text()) if idx_path.exists() else {"url": url, "members": {}, "complete_keys": []}

    def save():
        idx_path.write_text(json.dumps(idx, indent=1, sort_keys=True))

    try:
        _, info = _range(url, 0, 511)
        total = info["total"]
        idx["bytes_total"], idx["last_modified"] = total, info["last_modified"]
        for target in targets:
            if target not in idx["complete_keys"]:
                known = [(m["offset"], n) for n, m in idx["members"].items()]
                below = [o for o, n in known if key(n) < target]
                lo, hi = (max(below) if below else 0), total
                at_or_above = [o for o, n in known if key(n) >= target]
                if at_or_above:
                    hi = min(at_or_above)
                while hi - lo > (1 << 20):
                    mid = (lo + hi) // 2
                    h = _first_header(url, mid)
                    if h is None or h[0] >= hi or key(h[1]) >= target:
                        hi = mid
                    else:
                        lo = h[0]
                        idx["members"][h[1]] = {"offset": h[0], "size": h[2]}
                        save()
                off = lo
                while off < total:
                    block, _ = _range(url, off, off + 511)
                    h = parse_tar_header(block)
                    if h is None:
                        if off == lo and off != 0:
                            raise F.FetchError(f"{url}: no tar header at offset {off}")
                        break                                       # end-of-archive padding
                    idx["members"][h[0]] = {"offset": off, "size": h[1]}
                    save()
                    if key(h[0]) > target:
                        break
                    off += 512 + ((h[1] + 511) // 512) * 512
                idx["complete_keys"].append(target)
                save()
            for mname, m in sorted(idx["members"].items()):
                if key(mname) == target and keep(mname) and not (out_dir / mname).exists():
                    data, _ = _range(url, m["offset"] + 512, m["offset"] + 511 + m["size"])
                    tmp = out_dir / (mname + ".part")
                    tmp.write_bytes(data)
                    tmp.replace(out_dir / mname)
    except F.FetchError as exc:
        F._log_failure(url, name, str(exc)[:300])
        raise
    kept = sorted(n for n in idx["members"] if key(n) in targets and keep(n) and (out_dir / n).exists())
    F._record(name, {"url": url, "bytes_total": total, "last_modified": info["last_modified"], "stored": False,
                     "sha256": None, "note": "archive read by HTTP Range requests only; members hashed individually",
                     "members_kept": kept, "retrieved_utc": _now(), "http_status": 206})
    for n in kept:
        f = out_dir / n
        F._record(f"{dest_dir}/{n}", {"url": f"{url}#{n}", "sha256": F.sha256_file(f), "bytes": f.stat().st_size,
                                      "http_status": 206, "retrieved_utc": _now(), "member_of": name,
                                      "tar_offset": idx["members"][n]["offset"]})
    F.register_local(idx_path, f"{dest_dir}/{idx_path.name}", f"member offsets located in {url}")
    return {"url": url, "bytes_total": total, "members_kept": kept}
