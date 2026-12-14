"""evA track library: 1000G panel access, LD, GRCh37 reference windows, TSS distances and an Evo 2 client.

All coordinates are GRCh37, 1-based. Panel variant IDs are chrom:pos:ref:alt (1000G Phase 3 v5b, no rsIDs).
"""
from __future__ import annotations

import base64, gzip, hashlib, io, json, os, random, time, zipfile
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]          # evA/
PANEL = {"EAS": ROOT / "inputs/ld_eas/EAS", "EUR": ROOT / "inputs/ld_eur/EUR"}
LDSC = {"EAS": ROOT / "inputs/ldsc_eas/ld_scores_EAS/1000G_phase3_v5b_EAS_maf01_1Mb",
        "EUR": ROOT / "inputs/ldsc_eur/ld_scores_EUR/1000G_phase3_v5b_EUR_maf01_1Mb"}
REF = ROOT / "raw/ref"
WIN = 8192                 # Evo 2 window length (bp)
HALF = WIN // 2            # variant sits at 0-based index HALF (4096) of the + strand window
COMP = str.maketrans("ACGTN", "TGCAN")


# ----------------------------------------------------------------------------- panel
def read_bim(pop: str, chrom: int) -> pd.DataFrame:
    b = pd.read_csv(PANEL[pop] / f"chr{chrom}.bim", sep="\t", header=None,
                    names=["chr", "id", "cm", "pos", "a1", "a2"], dtype={"id": str, "a1": str, "a2": str})
    sp = b["id"].str.split(":", expand=True)
    b["ref"], b["alt"] = sp[2], sp[3]
    b["row"] = np.arange(len(b))
    return b


def n_samples(pop: str, chrom: int) -> int:
    return sum(1 for _ in open(PANEL[pop] / f"chr{chrom}.fam"))


_LUT = None


def _lut():
    global _LUT
    if _LUT is None:
        # PLINK1 2-bit codes (A1 count): 00 -> 2, 01 -> missing, 10 -> 1, 11 -> 0
        code = np.array([2.0, np.nan, 1.0, 0.0])
        lut = np.empty((256, 4))
        for byte in range(256):
            for k in range(4):
                lut[byte, k] = code[(byte >> (2 * k)) & 3]
        _LUT = lut
    return _LUT


def genotypes(pop: str, chrom: int, rows: np.ndarray) -> np.ndarray:
    """A1-allele dosage matrix (len(rows) x n_samples), NaN for missing."""
    n = n_samples(pop, chrom)
    nb = (n + 3) // 4
    mm = np.memmap(PANEL[pop] / f"chr{chrom}.bed", dtype=np.uint8, mode="r")
    assert mm[0] == 0x6C and mm[1] == 0x1B and mm[2] == 0x01, "not a SNP-major PLINK1 bed"
    rows = np.asarray(rows, dtype=np.int64)
    blk = np.stack([np.asarray(mm[3 + r * nb: 3 + (r + 1) * nb]) for r in rows]) if len(rows) else \
        np.zeros((0, nb), np.uint8)
    g = _lut()[blk].reshape(len(rows), nb * 4)[:, :n]
    return g


def defect_mask(G: np.ndarray) -> np.ndarray:
    """True for variants to drop: every non-missing sample heterozygous, or zero variance (known panel defect)."""
    with np.errstate(invalid="ignore"):
        allhet = np.nanmin(np.abs(G - 1.0), axis=1) == 0
        allhet &= np.nanmax(np.abs(G - 1.0), axis=1) == 0
        sd = np.nanstd(G, axis=1)
    return allhet | ~(sd > 0)


def r2_to(G: np.ndarray, g0: np.ndarray) -> np.ndarray:
    """Squared Pearson correlation of each row of G with vector g0 (pairwise-complete)."""
    out = np.full(G.shape[0], np.nan)
    for i in range(G.shape[0]):
        ok = ~np.isnan(G[i]) & ~np.isnan(g0)
        a, b = G[i, ok], g0[ok]
        if a.std() > 0 and b.std() > 0:
            out[i] = np.corrcoef(a, b)[0, 1] ** 2
    return out


def maf_from(G: np.ndarray) -> np.ndarray:
    f = np.nanmean(G, axis=1) / 2.0
    return np.minimum(f, 1 - f)


def ldscores(pop: str, chrom: int) -> pd.DataFrame:
    return pd.read_csv(f"{LDSC[pop]}.{chrom}.l2.ldscore.gz", sep="\t")


# ----------------------------------------------------------------------------- reference
_SEQ: dict[int, str] = {}


def chrom_seq(chrom: int) -> str:
    """Soft-masked GRCh37 chromosome sequence (Ensembl dna_sm); lower case = repeat-masked."""
    if chrom not in _SEQ:
        with gzip.open(REF / f"Homo_sapiens.GRCh37.dna_sm.chromosome.{chrom}.fa.gz", "rt") as fh:
            head = fh.readline()
            assert head.startswith(f">{chrom} "), head
            _SEQ[chrom] = fh.read().replace("\n", "")
    return _SEQ[chrom]


def window(chrom: int, pos: int) -> str:
    """8,192 bp soft-masked window, 1-based [pos-4096, pos+4095]; variant at 0-based index 4096."""
    s = chrom_seq(chrom)
    return s[pos - 1 - HALF: pos - 1 + HALF]


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def gc_frac(seq: str) -> float:
    u = seq.upper()
    acgt = sum(u.count(b) for b in "ACGT")
    return (u.count("G") + u.count("C")) / acgt if acgt else np.nan


def repeat_frac(seq: str) -> float:
    return sum(c.islower() for c in seq) / len(seq)


# ----------------------------------------------------------------------------- TSS
def tss_table(gtf=REF / "Homo_sapiens.GRCh37.87.gtf.gz") -> pd.DataFrame:
    """TSS of every transcript of protein-coding genes (gene_biotype protein_coding), Ensembl GRCh37.87."""
    rows = []
    with gzip.open(gtf, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 9)
            if f[2] != "transcript" or 'gene_biotype "protein_coding"' not in f[8]:
                continue
            if not f[0].isdigit():
                continue
            st, en = int(f[3]), int(f[4])
            gid = f[8].split('gene_id "')[1].split('"')[0]
            gname = f[8].split('gene_name "')[1].split('"')[0] if 'gene_name "' in f[8] else gid
            rows.append((int(f[0]), st if f[6] == "+" else en, gid, gname))
    return pd.DataFrame(rows, columns=["chr", "tss", "gene_id", "gene_name"]).drop_duplicates()


def tss_distance(tss: pd.DataFrame, chrom: int, pos: np.ndarray) -> np.ndarray:
    t = np.sort(tss.loc[tss.chr == chrom, "tss"].to_numpy())
    pos = np.asarray(pos)
    i = np.searchsorted(t, pos)
    lo = np.abs(pos - t[np.clip(i - 1, 0, len(t) - 1)])
    hi = np.abs(t[np.clip(i, 0, len(t) - 1)] - pos)
    return np.minimum(lo, hi)


# ----------------------------------------------------------------------------- Evo 2
URL = "https://health.api.nvidia.com/v1/biology/arc/evo2-40b/forward"


class Evo2Client:
    """Rate-limited client; every request body and a response summary is appended to a JSONL log."""

    def __init__(self, log_path: Path, min_interval: float = 7.0, jitter: float = 1.5):
        self.log_path = Path(log_path)
        self.min_interval, self.jitter = min_interval, jitter
        self._last = 0.0

    def _headers(self):
        return {"Authorization": f"Bearer {os.environ['NVIDIA_API_KEY']}", "Content-Type": "application/json",
                "Accept": "application/json", "NVCF-POLL-SECONDS": "300"}

    def forward(self, seq: str, tag: dict, max_tries: int = 6) -> np.ndarray:
        import requests
        body = {"sequence": seq, "output_layers": ["unembed"]}
        for attempt in range(max_tries):
            wait = self.min_interval + random.uniform(0, self.jitter) - (time.time() - self._last)
            if wait > 0:
                time.sleep(wait)
            t0 = time.time(); self._last = t0
            rec = {"utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "endpoint": URL, "attempt": attempt,
                   "tag": tag, "request_body": body, "sequence_sha256": hashlib.sha256(seq.encode()).hexdigest()}
            try:
                r = requests.post(URL, headers=self._headers(), json=body, timeout=600)
                rec["http_status"] = r.status_code
                rec["wall_s"] = round(time.time() - t0, 2)
                if r.status_code == 200:
                    j = r.json()
                    zf = zipfile.ZipFile(io.BytesIO(base64.b64decode(j["data"])))
                    name = [n for n in zf.namelist() if n.endswith(".npy")][0]
                    raw = zf.read(name)
                    arr = np.load(io.BytesIO(raw))
                    rec.update({"elapsed_ms": j.get("elapsed_ms"), "npy_name": name, "npy_sha256":
                                hashlib.sha256(raw).hexdigest(), "shape": list(arr.shape), "dtype": str(arr.dtype)})
                    self._log(rec)
                    return arr
                rec["error_text"] = r.text[:300]
            except Exception as e:  # network error
                rec["http_status"] = None; rec["error_text"] = repr(e)[:300]
            self._log(rec)
            time.sleep(min(300, 10 * 2 ** attempt) + random.uniform(0, 5))
        raise RuntimeError(f"Evo 2 request failed after {max_tries} tries: {tag}")

    def _log(self, rec):
        with open(self.log_path, "a") as fh:
            fh.write(json.dumps(rec) + "\n")


def per_base_logprob(logits: np.ndarray, seq: str) -> np.ndarray:
    """log P(x_i | x_<i) for i = 1..L-1 (0-based), log-softmax over the full 512-symbol vocabulary
    (as in the evo2 reference scoring: logits at position i-1 predict token i; first base unscored)."""
    lg = logits[0] if logits.ndim == 3 else logits
    m = lg.max(axis=1, keepdims=True)
    lse = (m[:, 0] + np.log(np.exp(lg - m).sum(axis=1)))
    ids = np.frombuffer(seq.upper().encode(), dtype=np.uint8)
    return lg[np.arange(len(ids) - 1), ids[1:]] - lse[:-1]
