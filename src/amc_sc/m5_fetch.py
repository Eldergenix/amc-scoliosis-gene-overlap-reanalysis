"""Disk-frugal fetch helpers for the M5 track (same manifest and failure log as ``fetch.py``).

``fetch_gz``       streams a response to a gzip-compressed cache file (no uncompressed copy on disk).
``fetch_filtered`` streams a (possibly gzip-compressed) text resource and keeps only the lines accepted
                   by a filter, so that a multi-hundred-MB upstream file leaves a few-MB extract.

Both record, in data/raw/MANIFEST.json: URL, UTC retrieval time, HTTP status, SHA-256 and byte count of the
complete upstream body (hashed while streaming), SHA-256 and byte count of the stored file, the upstream
Content-Length when the server sends one (a mismatch aborts), and, for filtered files, the filter description
and the number of lines read / kept.  A full disk (ENOSPC) removes the partial file and raises ``DiskFull``;
it is not logged as a data-source failure.  Nothing is ever substituted for a failed download.
"""
from __future__ import annotations

import errno
import threading
import gzip
import hashlib
import time
import zlib
from datetime import datetime, timezone
from pathlib import Path
from typing import Callable

import requests

from . import EXTERNAL
from .fetch import (FetchError, NetworkBlocked, _is_block, _load_manifest, _log_failure, _record,
                    sha256_file)


_MANIFEST_LOCK = threading.Lock()          # manifest writes are read-modify-write


class DiskFull(OSError):
    """No space left on device while caching a download (a disk problem, not a data-source failure)."""


def _is_policy_block(exc: Exception) -> bool:
    """A proxy refusal (HTTP 403 on CONNECT) is an allowlist decision; any other proxy error (broken pipe,
    timeout while reaching the proxy) is transient and is retried.  ``fetch._is_block`` treats every ProxyError
    as a block, which mislabels transient proxy failures on allowlisted hosts."""
    return isinstance(exc, requests.exceptions.ProxyError) and "Tunnel connection failed: 403" in str(exc)


def _cached(name: str) -> Path | None:
    dest = EXTERNAL / name
    m = _load_manifest()
    if dest.exists() and name in m and m[name].get("sha256") == sha256_file(dest):
        return dest
    return None


def _stream(url: str, name: str, sink: Callable, *, retries: int, backoff: float, timeout: float,
            params: dict | None, headers: dict | None, method: str = "GET", data=None, json=None):
    """Run one streamed request with retries; ``sink(resp)`` consumes the body and returns extra manifest fields."""
    dest = EXTERNAL / name
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_name(dest.name + ".part")
    last = "unknown"
    for attempt in range(retries):
        resp = None
        try:
            resp = requests.request(method, url, params=params, headers=headers, data=data, json=json,
                                    timeout=timeout, stream=True)
            if _is_block(None, resp):
                _log_failure(url, name, f"blocked by network policy (HTTP {resp.status_code})")
                raise NetworkBlocked(f"{url}: blocked by network policy")
            if resp.status_code in (429, 500, 502, 503, 504):
                last = f"HTTP {resp.status_code}"
                time.sleep(backoff ** attempt)
                continue
            ok = (200, 206) if headers and "Range" in headers else (200,)
            if resp.status_code not in ok:
                last = f"HTTP {resp.status_code}: {resp.text[:200]}"
                break
            extra = sink(resp, tmp)
            clen = resp.headers.get("Content-Length")
            if clen is not None and resp.headers.get("Content-Encoding") in (None, "identity") \
                    and int(clen) != extra["upstream_bytes"]:
                tmp.unlink(missing_ok=True)
                last = f"truncated body: {extra['upstream_bytes']} of {clen} bytes"
                time.sleep(backoff ** attempt)
                continue
            tmp.replace(dest)
            with _MANIFEST_LOCK:
                _record(name, {"url": resp.url, "sha256": sha256_file(dest), "bytes": dest.stat().st_size,
                               "http_status": resp.status_code, "content_length_header": clen,
                               "retrieved_utc": datetime.now(timezone.utc).isoformat(), **extra})
            return dest
        except NetworkBlocked:
            raise
        except OSError as exc:
            if exc.errno == errno.ENOSPC:
                tmp.unlink(missing_ok=True)
                raise DiskFull(errno.ENOSPC, f"no space left on device while caching {name}") from exc
            if not isinstance(exc, requests.exceptions.RequestException):
                raise
            if _is_policy_block(exc):
                _log_failure(url, name, f"blocked by proxy: {exc!r}"[:400])
                raise NetworkBlocked(f"{url}: {exc!r}"[:400]) from exc
            last = repr(exc)[:300]
            tmp.unlink(missing_ok=True)
            time.sleep(backoff ** attempt)
        except (zlib.error, EOFError) as exc:          # corrupt / truncated compressed stream
            last = f"corrupt stream: {exc!r}"[:300]
            tmp.unlink(missing_ok=True)
            time.sleep(backoff ** attempt)
    _log_failure(url, name, last)
    raise FetchError(f"{url}: failed after {retries} attempts ({last})")


def fetch_gz(url: str, name: str, *, retries: int = 6, backoff: float = 2.0, timeout: float = 180.0,
             params: dict | None = None, headers: dict | None = None, force: bool = False,
             method: str = "GET", data=None, json=None) -> Path:
    """Download ``url`` and store the body gzip-compressed as data/raw/external/``name`` (must end in .gz)."""
    assert name.endswith(".gz"), "fetch_gz stores gzip files"
    if not force and (hit := _cached(name)) is not None:
        return hit

    def sink(resp, tmp):
        h, n = hashlib.sha256(), 0
        with open(tmp, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0, compresslevel=6) as gz:
            for chunk in resp.iter_content(1 << 20):
                h.update(chunk)
                n += len(chunk)
                gz.write(chunk)
        return {"upstream_sha256": h.hexdigest(), "upstream_bytes": n, "stored_as": "gzip of the complete body"}

    return _stream(url, name, sink, retries=retries, backoff=backoff, timeout=timeout, params=params,
                   headers=headers, method=method, data=data, json=json)


def fetch_filtered(url: str, name: str, keep: Callable[[str], bool], filter_description: str, *,
                   upstream_gzip: bool, retries: int = 8, backoff: float = 2.0, timeout: float = 30.0,
                   force: bool = False, progress: Callable[[int, int | None], None] | None = None,
                   min_speed: float = 60_000.0, slow_after: float = 6.0) -> Path:
    """Stream a line-oriented text resource and store only the lines for which ``keep(line)`` is true (gzip).

    The download is resumable: after a dropped connection the request is re-issued with an HTTP ``Range`` header
    from the last byte received, while the running SHA-256, the decompressor and the line buffer are kept, so the
    recorded upstream hash covers the complete file. ``retries`` counts consecutive attempts without progress.
    A connection that averages less than ``min_speed`` bytes/s after ``slow_after`` seconds is dropped and
    re-opened from the current byte (throughput through the proxy varies strongly between connections).
    """
    assert name.endswith(".gz"), "fetch_filtered stores gzip files"
    if not force and (hit := _cached(name)) is not None:
        return hit
    dest = EXTERNAL / name
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_name(dest.name + ".part")
    h = hashlib.sha256()
    st = {"n": 0, "lines": 0, "kept": 0, "buf": b"", "total": None, "status": None, "url": url}
    dec = [zlib.decompressobj(16 + zlib.MAX_WBITS) if upstream_gzip else None]
    try:
        with open(tmp, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0, compresslevel=6) as gz:
            def consume(block: bytes, final: bool = False):
                st["buf"] += block
                lines = st["buf"].split(b"\n")
                st["buf"] = b"" if final else lines.pop()
                for ln in lines:
                    if not ln and final:
                        continue
                    st["lines"] += 1
                    if keep(ln.decode("utf-8", "replace")):
                        gz.write(ln + b"\n")
                        st["kept"] += 1

            def feed(chunk: bytes):
                h.update(chunk)
                st["n"] += len(chunk)
                if dec[0] is None:
                    consume(chunk)
                    return
                data = chunk
                while data:                                   # multi-member gzip (bgzip)
                    consume(dec[0].decompress(data))
                    data = dec[0].unused_data
                    if dec[0].eof:
                        dec[0] = zlib.decompressobj(16 + zlib.MAX_WBITS)

            stalled, last = 0, "unknown"
            while st["total"] is None or st["n"] < st["total"]:
                if stalled >= retries:
                    _log_failure(url, name, f"{last}; stopped at byte {st['n']} of {st['total']}")
                    raise FetchError(f"{url}: no progress after {retries} attempts ({last}); "
                                     f"{st['n']} of {st['total']} bytes")
                before = st["n"]
                hdr = {"Accept-Encoding": "identity"}
                if st["n"]:
                    hdr["Range"] = f"bytes={st['n']}-"
                try:
                    resp = requests.get(url, headers=hdr, timeout=(30, timeout), stream=True)
                    if _is_block(None, resp):
                        _log_failure(url, name, f"blocked by network policy (HTTP {resp.status_code})")
                        raise NetworkBlocked(f"{url}: blocked by network policy")
                    if resp.status_code not in ((206,) if st["n"] else (200,)):
                        last = f"HTTP {resp.status_code}"
                        if resp.status_code not in (429, 500, 502, 503, 504):
                            _log_failure(url, name, last)
                            raise FetchError(f"{url}: {last}")
                    else:
                        st["status"], st["url"] = resp.status_code, resp.url
                        if st["total"] is None:
                            clen = resp.headers.get("Content-Length")
                            st["total"] = int(clen) if clen is not None else None
                        t_conn, n_conn = time.monotonic(), st["n"]
                        for chunk in resp.raw.stream(1 << 16, decode_content=False):
                            feed(chunk)
                            if progress is not None:
                                progress(st["n"], st["total"])
                            dt = time.monotonic() - t_conn
                            if dt > slow_after and (st["n"] - n_conn) / dt < min_speed \
                                    and st["total"] is not None and st["n"] < st["total"]:
                                resp.close()                  # slow connection: reconnect from this byte
                                break
                        if st["total"] is None:               # no length announced: a clean end of stream is the end
                            st["total"] = st["n"]
                except NetworkBlocked:
                    raise
                except FetchError:
                    raise
                except OSError as exc:
                    if exc.errno == errno.ENOSPC:
                        raise
                    if _is_policy_block(exc):
                        _log_failure(url, name, f"blocked by proxy: {exc!r}"[:400])
                        raise NetworkBlocked(f"{url}: {exc!r}"[:400]) from exc
                    last = repr(exc)[:300]
                except Exception as exc:                      # urllib3 read timeouts / protocol errors
                    last = repr(exc)[:300]
                if st["n"] > before:
                    stalled = 0
                else:
                    stalled += 1
                    time.sleep(min(backoff ** stalled, 60.0))
            if st["n"] != st["total"]:
                raise FetchError(f"{url}: received {st['n']} of {st['total']} bytes")
            consume(b"", final=True)
    except OSError as exc:
        tmp.unlink(missing_ok=True)
        if exc.errno == errno.ENOSPC:
            raise DiskFull(errno.ENOSPC, f"no space left on device while caching {name}") from exc
        raise
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise
    with gzip.open(tmp, "rb") as chk:                         # integrity check of the stored file
        for _ in iter(lambda: chk.read(1 << 20), b""):
            pass
    tmp.replace(dest)
    _record(name, {"url": st["url"], "sha256": sha256_file(dest), "bytes": dest.stat().st_size,
                   "http_status": 200, "content_length_header": st["total"],
                   "retrieved_utc": datetime.now(timezone.utc).isoformat(),
                   "upstream_sha256": h.hexdigest(), "upstream_bytes": st["n"], "upstream_lines": st["lines"],
                   "kept_lines": st["kept"], "stored_as": "gzip of the lines kept by the filter",
                   "filter": filter_description})
    return dest


def gzip_existing(name: str) -> Path:
    """Replace an already cached plain file by its gzip (keeps the upstream hash in the manifest)."""
    src = EXTERNAL / name
    dest = EXTERNAL / (name + ".gz")
    m = _load_manifest()
    if not src.exists():
        return dest
    entry = dict(m[name])
    with open(src, "rb") as fi, open(dest, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as gz:
        for block in iter(lambda: fi.read(1 << 20), b""):
            gz.write(block)
    entry.update({"upstream_sha256": entry["sha256"], "upstream_bytes": entry["bytes"],
                  "sha256": sha256_file(dest), "bytes": dest.stat().st_size,
                  "stored_as": "gzip of the complete body"})
    _record(name + ".gz", entry)
    src.unlink()
    m = _load_manifest()
    m.pop(name, None)
    from .fetch import MANIFEST
    import json as _json
    MANIFEST.write_text(_json.dumps(m, indent=2, sort_keys=True))
    return dest
