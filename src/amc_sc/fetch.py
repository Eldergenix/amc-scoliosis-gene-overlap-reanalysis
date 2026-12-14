"""Fetch/cache adapter for public databases.

Every download is cached under data/raw/external/, hashed (SHA-256) and recorded in
data/raw/MANIFEST.json with URL, byte size, HTTP status and UTC retrieval time.
Failures are appended to data/raw/fetch_failures.jsonl and raised; nothing is ever
substituted for a failed download.
"""
from __future__ import annotations

import hashlib
import json
import time
from datetime import datetime, timezone
from pathlib import Path

import requests

from . import EXTERNAL, RAW

MANIFEST = RAW / "MANIFEST.json"
FAILURES = RAW / "fetch_failures.jsonl"


class FetchError(RuntimeError):
    """Download failed after retries (transient or HTTP error)."""


class NetworkBlocked(FetchError):
    """Sandbox/proxy policy block: retrying cannot succeed without an allowlist change."""


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def _load_manifest() -> dict:
    return json.loads(MANIFEST.read_text()) if MANIFEST.exists() else {}


def _record(name: str, entry: dict) -> None:
    m = _load_manifest()
    m[name] = entry
    MANIFEST.write_text(json.dumps(m, indent=2, sort_keys=True))


def _log_failure(url: str, name: str, err: str) -> None:
    with open(FAILURES, "a") as fh:
        fh.write(json.dumps({"url": url, "name": name, "error": err,
                             "utc": datetime.now(timezone.utc).isoformat()}) + "\n")


def _is_block(exc: Exception | None, resp: requests.Response | None) -> bool:
    if isinstance(exc, requests.exceptions.ProxyError):
        return True
    if exc is not None and "403" in str(exc) and "proxy" in str(exc).lower():
        return True
    if resp is not None and resp.status_code == 403:
        body = resp.text[:500].lower()
        return "sandbox" in body or "blocked by network policy" in body
    return False


def fetch(url: str, name: str, *, retries: int = 4, backoff: float = 2.0,
          timeout: float = 120.0, params: dict | None = None,
          headers: dict | None = None, force: bool = False,
          method: str = "GET", data=None) -> Path:
    """Download ``url`` to data/raw/external/``name`` (cached) and return the path."""
    dest = EXTERNAL / name
    dest.parent.mkdir(parents=True, exist_ok=True)
    manifest = _load_manifest()
    if dest.exists() and not force and name in manifest \
            and manifest[name]["sha256"] == sha256_file(dest):
        return dest
    last = "unknown"
    for attempt in range(retries):
        resp = None
        try:
            resp = requests.request(method, url, params=params, headers=headers, data=data,
                                    timeout=timeout, stream=True)
            if _is_block(None, resp):
                _log_failure(url, name, f"blocked by network policy (HTTP {resp.status_code})")
                raise NetworkBlocked(f"{url}: blocked by network policy")
            if resp.status_code in (429, 500, 502, 503, 504):
                last = f"HTTP {resp.status_code}"
                time.sleep(backoff ** attempt)
                continue
            if resp.status_code != 200:
                last = f"HTTP {resp.status_code}: {resp.text[:200]}"
                break
            tmp = dest.with_suffix(dest.suffix + ".part")
            with open(tmp, "wb") as fh:
                for chunk in resp.iter_content(1 << 20):
                    fh.write(chunk)
            tmp.replace(dest)
            _record(name, {"url": resp.url, "sha256": sha256_file(dest),
                           "bytes": dest.stat().st_size, "http_status": resp.status_code,
                           "retrieved_utc": datetime.now(timezone.utc).isoformat()})
            return dest
        except NetworkBlocked:
            raise
        except requests.exceptions.RequestException as exc:  # network-level failure
            if _is_block(exc, None):
                _log_failure(url, name, f"blocked by proxy: {exc!r}"[:400])
                raise NetworkBlocked(f"{url}: {exc!r}"[:400]) from exc
            last = repr(exc)[:300]
            time.sleep(backoff ** attempt)
    _log_failure(url, name, last)
    raise FetchError(f"{url}: failed after {retries} attempts ({last})")


def register_local(path: Path, name: str, source: str) -> None:
    """Record a file placed in data/raw/ by hand (user-supplied inputs)."""
    _record(name, {"url": source, "sha256": sha256_file(path), "bytes": path.stat().st_size,
                   "http_status": None,
                   "retrieved_utc": datetime.now(timezone.utc).isoformat()})
