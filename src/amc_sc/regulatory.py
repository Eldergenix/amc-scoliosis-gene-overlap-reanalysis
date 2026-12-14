"""Regulatory-DNA data for M9: ENCODE enhancer-gene links, candidate cis-regulatory elements, fetal chromatin
accessibility atlas, GRCh37 -> GRCh38 liftover, and interval helpers.

Everything here is NOT LD-aware.  Coordinates: BED intervals are 0-based half-open [start, end); variant
positions are 1-based.  A variant at position p lies in an element when start < p <= end.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import threading
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests

from . import EXTERNAL
from . import fetch as F

ENCODE = "https://www.encodeproject.org"
JSON_HEADERS = {"Accept": "application/json"}
ANNOTATION_SEARCH = (
    ENCODE + "/search/?type=Annotation&annotation_type=element+gene+regulatory+interaction+predictions"
    "&status=released&software_used.software.name=distal-regulation-encode_re2g&limit=all&format=json"
    "&field=accession&field=status&field=date_released&field=assembly&field=description&field=donor"
    "&field=experimental_input&field=biosample_ontology.term_name&field=biosample_ontology.term_id"
    "&field=biosample_ontology.classification&field=software_used.software.name&field=files.accession"
    "&field=files.file_type&field=files.output_type&field=files.file_size&field=files.md5sum&field=files.status"
    "&field=files.aliases")
EXPERIMENT_SEARCH = (
    ENCODE + "/search/?type=Experiment&limit=all&format=json&field=accession&field=status&field=assay_term_name"
    "&field=biosample_summary&field=replicates.library.biosample.life_stage"
    "&field=replicates.library.biosample.age&field=replicates.library.biosample.age_units")
CCRE_FILE = {"accession": "ENCFF420VPZ", "annotation": "ENCSR800VNX", "md5": "ea1820bd71581ba01c94fc600fbf794d"}
CHAIN_URL = "https://ftp.ensembl.org/pub/assembly_mapping/homo_sapiens/GRCh37_to_GRCh38.chain.gz"
CHAIN_NAME = "ensembl/GRCh37_to_GRCh38.chain.gz"
GEO_ATLAS = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE149nnn/GSE149683/suppl/"
ATLAS_FILES = {"master": "GSE149683_File_S1.Master_list_of_sites.txt.gz",
               "specificity": "GSE149683_File_S4.Specificity_scores_for_top_10000_sites_per_cell_type.txt.gz"}

# Tissue set fixed in CHANGELOG_m9.md section 1.3 (ENCODE biosample term name -> tissue group).
TISSUE_GROUPS = {
    **{t: "skeletal muscle, tissue" for t in ("muscle of arm", "muscle of back", "muscle of leg", "muscle of trunk",
                                              "psoas muscle", "gastrocnemius medialis", "forelimb muscle",
                                              "hindlimb muscle")},
    **{t: "skeletal muscle, cultured cells" for t in ("skeletal muscle cell", "skeletal muscle myoblast", "myotube",
                                                      "myocyte")},
    "chondrocyte": "cartilage",
    "osteoblast": "bone", "osteocyte": "bone", "femur": "bone",
    "spinal cord": "spinal cord",
    **{t: "embryonic limb" for t in ("limb", "left forelimb", "right forelimb", "left hindlimb", "right hindlimb")},
}
ALLOWED_CLASSIFICATIONS = ("tissue", "primary cell", "in vitro differentiated cells")
LINK_MODELS = {"rE2G": "encode_re2g_predictions", "ABC": "abc_predictions"}
LINK_COLUMNS = ["#chr", "start", "end", "class", "isSelfPromoter"]
GENE_COLUMN = {"rE2G": "TargetGeneEnsemblID", "ABC": "TargetGeneEnsembl_ID"}
SCORE_COLUMN = {"rE2G": "Score", "ABC": "ABC.Score"}
_LOCK = threading.Lock()


# ----------------------------------------------------------------------------- ENCODE metadata and files
def encode_annotations() -> list[dict]:
    """All released ENCODE-rE2G annotations with their files (one cached search response)."""
    p = F.fetch(ANNOTATION_SEARCH, "encode/meta/re2g_annotation_search.json", headers=JSON_HEADERS, timeout=300)
    return json.loads(p.read_text())["@graph"]


def select_tissue_set(graph: list[dict]) -> pd.DataFrame:
    """Annotations of the pre-registered tissue set with their thresholded rE2G and ABC files."""
    rows = []
    for a in graph:
        b = a.get("biosample_ontology", {})
        term = b.get("term_name")
        if term not in TISSUE_GROUPS or b.get("classification") not in ALLOWED_CLASSIFICATIONS:
            continue
        exps = a.get("experimental_input", [])
        row = {"annotation": a["accession"], "term": term, "term_id": b.get("term_id"),
               "classification": b.get("classification"), "tissue_group": TISSUE_GROUPS[term],
               "experiment": "|".join(sorted(e.strip("/").split("/")[-1] for e in exps)),
               "donor": (a.get("donor") or "").strip("/").split("/")[-1], "date_released": a.get("date_released"),
               "assembly": "|".join(a.get("assembly", []))}
        for model, tag in LINK_MODELS.items():
            fs = [f for f in a.get("files", [])
                  if f.get("output_type") == "thresholded element gene links" and f.get("file_type") == "bed bed3+"
                  and f.get("status") == "released" and any(tag in al for al in f.get("aliases", []))]
            if len(fs) != 1:
                raise ValueError(f"{a['accession']}: expected one thresholded {model} file, found {len(fs)}")
            row.update({f"{model}_file": fs[0]["accession"], f"{model}_md5": fs[0]["md5sum"],
                        f"{model}_bytes": int(fs[0]["file_size"]),
                        f"{model}_variant": fs[0]["aliases"][0].rsplit("_thresholded", 1)[0].rsplit("_", 1)[-1]})
        rows.append(row)
    return pd.DataFrame(rows).sort_values(["tissue_group", "term", "annotation"]).reset_index(drop=True)


def experiment_life_stage(experiments: list[str]) -> pd.DataFrame:
    """ENCODE life stage and age of the biosamples behind each DNase-seq experiment (one cached search)."""
    url = EXPERIMENT_SEARCH + "".join(f"&accession={e}" for e in sorted(experiments))
    p = F.fetch(url, "encode/meta/tissue_set_experiments.json", headers=JSON_HEADERS, timeout=300)
    rows = []
    for e in json.loads(p.read_text())["@graph"]:
        bs = [r["library"]["biosample"] for r in e.get("replicates", []) if "biosample" in r.get("library", {})]
        ages = sorted({f"{b.get('age', 'unknown')} {b.get('age_units', '')}".strip() for b in bs})
        rows.append({"experiment": e["accession"], "assay": e.get("assay_term_name"),
                     "life_stage": "|".join(sorted({b.get("life_stage", "unknown") for b in bs})),
                     "age": "|".join(ages), "biosample_summary": e.get("biosample_summary")})
    return pd.DataFrame(rows)


def fetch_encode_file(accession: str, name: str, md5: str, suffix: str = "bed.gz", retries: int = 6) -> Path:
    """Download one ENCODE file to data/raw/external/``name``; verify the portal MD5; record the stable portal URL.

    The portal redirects to a time-limited signed bucket URL; the manifest keeps the portal URL instead.
    """
    dest = EXTERNAL / name
    dest.parent.mkdir(parents=True, exist_ok=True)
    with _LOCK:
        man = F._load_manifest()
    if dest.exists() and name in man and man[name]["sha256"] == F.sha256_file(dest):
        return dest
    url = f"{ENCODE}/files/{accession}/@@download/{accession}.{suffix}"
    last = "unknown"
    for attempt in range(retries):
        try:
            resp = requests.get(url, timeout=180, stream=True)
            if resp.status_code != 200:
                last = f"HTTP {resp.status_code}"
                time.sleep(2.0 ** attempt)
                continue
            tmp = dest.with_suffix(dest.suffix + ".part")
            h = hashlib.md5()
            with open(tmp, "wb") as fh:
                for chunk in resp.iter_content(1 << 20):
                    fh.write(chunk)
                    h.update(chunk)
            if h.hexdigest() != md5:
                last = f"md5 mismatch ({h.hexdigest()} != {md5})"
                tmp.unlink()
                continue
            tmp.replace(dest)
            with _LOCK:
                F._record(name, {"url": url, "sha256": F.sha256_file(dest), "md5": md5,
                                 "md5_verified_against_publisher": True, "bytes": dest.stat().st_size,
                                 "http_status": 200,
                                 "retrieved_utc": time.strftime("%Y-%m-%dT%H:%M:%S+00:00", time.gmtime())})
            return dest
        except requests.exceptions.RequestException as exc:
            if F._is_block(exc, None):
                with _LOCK:
                    F._log_failure(url, name, f"blocked by proxy: {exc!r}"[:400])
                raise F.NetworkBlocked(f"{url}: {exc!r}"[:400]) from exc
            last = repr(exc)[:300]
            time.sleep(2.0 ** attempt)
    with _LOCK:
        F._log_failure(url, name, last)
    raise F.FetchError(f"{url}: failed after {retries} attempts ({last})")


def link_file_name(model: str, accession: str) -> str:
    return f"encode/{model.lower()}_thresholded/{accession}.bed.gz"


def read_links(path: Path, model: str) -> pd.DataFrame:
    """One thresholded link file -> chrom, start, end, element_class, ensembl_gene_id, self_promoter, score."""
    d = pd.read_csv(path, sep="\t", compression="gzip",
                    usecols=LINK_COLUMNS + [GENE_COLUMN[model], SCORE_COLUMN[model]],
                    dtype={"#chr": str, "class": str, GENE_COLUMN[model]: str})
    d = d.rename(columns={"#chr": "chrom", "class": "element_class", GENE_COLUMN[model]: "ensembl_gene_id",
                          "isSelfPromoter": "self_promoter", SCORE_COLUMN[model]: "score"})
    d["self_promoter"] = d["self_promoter"].astype(str).str.lower().eq("true")
    return d[["chrom", "start", "end", "element_class", "ensembl_gene_id", "self_promoter", "score"]]


def read_ccres(path: Path) -> pd.DataFrame:
    """ENCODE registry cCREs (bed9+): chrom, start, end, accession, classification."""
    d = pd.read_csv(path, sep="\t", compression="gzip", header=None, usecols=[0, 1, 2, 3, 9],
                    names=["chrom", "start", "end", "accession", "ccre_class"], dtype={0: str, 3: str, 9: str})
    return d


def read_atlas(master: Path, specificity: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Fetal chromatin accessibility atlas (hg19): master site list and top-10,000 specific sites per cell type."""
    m = pd.read_csv(master, sep="\t", compression="gzip")
    m["chrom"] = m["peak"].str.split("_").str[0]
    s = pd.read_csv(specificity, sep="\t", compression="gzip")
    parts = s["feature"].str.split("_", expand=True)
    s["chrom"], s["start"], s["end"] = parts[0], parts[1].astype(np.int64), parts[2].astype(np.int64)
    return m[["chrom", "start", "end", "peak"]], s[["chrom", "start", "end", "feature", "cell_type"]]


def is_muscle_lineage(cell_type: str) -> bool:
    """Pre-registered rule: name contains 'muscle', 'satellite' or 'myo'; smooth and cardiac excluded."""
    c = cell_type.lower()
    return any(k in c for k in ("muscle", "satellite", "myo")) and not any(k in c for k in ("smooth", "cardi"))


# ----------------------------------------------------------------------------- liftover
class Chain:
    """UCSC-format chain file reduced to ungapped blocks, for lifting single positions.

    Blocks are stored 0-based: source [s0, s0 + size) maps to target t0 + (x - s0) on the plus strand or
    t0 - (x - s0) on the minus strand (t0 already converted to plus-strand coordinates).
    """

    def __init__(self, path: Path):
        blocks: dict[str, list[tuple]] = {}
        opener = gzip.open if str(path).endswith(".gz") else open
        with opener(path, "rt") as fh:
            cur = None
            for line in fh:
                f = line.split()
                if not f:
                    continue
                if f[0] == "chain":
                    if f[4] != "+":
                        raise ValueError("source strand of a chain must be +")
                    cur = {"s": f[2], "sp": int(f[5]), "t": f[7], "tsize": int(f[8]), "tstrand": f[9],
                           "tp": int(f[10])}
                    continue
                size = int(f[0])
                if cur["tstrand"] == "+":
                    t0, sign = cur["tp"], 1
                else:
                    t0, sign = cur["tsize"] - 1 - cur["tp"], -1
                blocks.setdefault(cur["s"], []).append((cur["sp"], size, cur["t"], t0, sign))
                if len(f) == 3:
                    cur["sp"] += size + int(f[1])
                    cur["tp"] += size + int(f[2])
        self.targets = sorted({b[2] for v in blocks.values() for b in v})
        tix = {t: i for i, t in enumerate(self.targets)}
        self.blocks = {}
        for c, v in blocks.items():
            a = np.array([(b[0], b[1], tix[b[2]], b[3], b[4]) for b in v], dtype=np.int64)
            a = a[np.argsort(a[:, 0], kind="stable")]
            self.blocks[c] = a
        self.n_blocks = int(sum(len(v) for v in self.blocks.values()))

    def source_overlaps(self) -> int:
        """Number of adjacent block pairs that overlap on the source assembly (0 = single coverage)."""
        n = 0
        for a in self.blocks.values():
            n += int((a[1:, 0] < np.maximum.accumulate(a[:-1, 0] + a[:-1, 1])).sum())
        return n

    def lift(self, chrom: str, pos: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Lift 1-based positions on ``chrom``.  Returns (new 1-based positions, status).

        status: 0 lifted to the same chromosome; 1 not in any block; 2 in more than one block;
        3 lifted to a different sequence.  Positions with status != 0 are returned as -1.
        """
        pos = np.asarray(pos, dtype=np.int64)
        out = np.full(len(pos), -1, dtype=np.int64)
        status = np.ones(len(pos), dtype=np.int8)
        a = self.blocks.get(str(chrom))
        if a is None or len(pos) == 0:
            return out, status
        x = pos - 1
        starts, ends = a[:, 0], a[:, 0] + a[:, 1]
        j = np.searchsorted(starts, x, side="right") - 1
        ok = j >= 0
        jj = np.where(ok, j, 0)
        inside = ok & (x < ends[jj])
        # multi-coverage: an earlier block that also covers x (running maximum of ends before block j)
        run = np.maximum.accumulate(ends)
        multi = inside & (jj > 0) & (x < run[np.maximum(jj - 1, 0)])
        y = a[jj, 3] + a[jj, 4] * (x - starts[jj]) + 1
        same = np.array(self.targets, dtype=object)[a[jj, 2]] == str(chrom)
        status[inside] = 0
        status[inside & ~same] = 3
        status[multi] = 2
        good = status == 0
        out[good] = y[good]
        return out, status


def lift_table(chain: Chain, chrom: np.ndarray, pos: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Vector version of ``Chain.lift`` for integer chromosomes 1-22."""
    chrom = np.asarray(chrom)
    out = np.full(len(pos), -1, dtype=np.int64)
    status = np.ones(len(pos), dtype=np.int8)
    for c in np.unique(chrom):
        m = chrom == c
        out[m], status[m] = chain.lift(str(int(c)), np.asarray(pos)[m])
    return out, status


LIFT_STATUS = {0: "lifted", 1: "not_in_chain", 2: "multiple_blocks", 3: "different_chromosome"}


def ensembl_rsid_positions(path: Path, assembly: str) -> dict[str, set]:
    """rsID -> {(chromosome, start)} from a cached Ensembl REST variation response (M3 sentinel lookups)."""
    out: dict[str, set] = {}
    for rid, rec in json.loads(Path(path).read_text()).items():
        for m in rec.get("mappings", []):
            if m.get("assembly_name") == assembly:
                out.setdefault(rid, set()).add((str(m.get("seq_region_name")), int(m.get("start"))))
    return out


def verify_chain(chain: Chain, pairs: list[tuple[Path, Path]]) -> dict:
    """Lift Ensembl GRCh37 positions of sentinel rsIDs and compare with their Ensembl GRCh38 positions."""
    autosomes = {str(i) for i in range(1, 23)}
    n = agree = failed = 0
    used = set()
    mism = []
    for p37, p38 in pairs:
        a, b = ensembl_rsid_positions(p37, "GRCh37"), ensembl_rsid_positions(p38, "GRCh38")
        for rid in sorted(set(a) & set(b)):
            if rid in used or len(a[rid]) != 1 or len(b[rid]) != 1:
                continue
            (c37, x37), (c38, x38) = next(iter(a[rid])), next(iter(b[rid]))
            if c37 != c38 or c37 not in autosomes:
                continue
            used.add(rid)
            y, st = chain.lift(c37, np.array([x37]))
            n += 1
            if st[0] != 0:
                failed += 1
                mism.append({"rsid": rid, "status": LIFT_STATUS[int(st[0])]})
            elif int(y[0]) == x38:
                agree += 1
            else:
                mism.append({"rsid": rid, "lifted": int(y[0]), "ensembl_grch38": x38})
    return {"n_rsids_compared": n, "n_identical": agree, "n_lift_failed": failed,
            "concordance": (agree / n) if n else None, "mismatches": mism[:20]}


# ----------------------------------------------------------------------------- intervals
def merge_intervals(chrom: np.ndarray, start: np.ndarray, end: np.ndarray) -> pd.DataFrame:
    """Union of half-open intervals per chromosome (intervals sharing >= 1 bp are merged; abutting ones are not).

    Returns columns chrom, start, end sorted by (chrom, start).
    """
    d = pd.DataFrame({"chrom": np.asarray(chrom), "start": np.asarray(start, dtype=np.int64),
                      "end": np.asarray(end, dtype=np.int64)}).drop_duplicates()
    d = d.sort_values(["chrom", "start", "end"], kind="stable").reset_index(drop=True)
    if d.empty:
        return d
    new_chrom = d["chrom"].to_numpy()[1:] != d["chrom"].to_numpy()[:-1]
    run_end = d.groupby("chrom", sort=False)["end"].cummax().to_numpy()
    new = np.concatenate([[True], new_chrom | (d["start"].to_numpy()[1:] >= run_end[:-1])])
    gid = np.cumsum(new) - 1
    out = d.groupby(gid).agg(chrom=("chrom", "first"), start=("start", "min"), end=("end", "max"))
    return out.reset_index(drop=True)


def assign_union(union: pd.DataFrame, chrom: np.ndarray, start: np.ndarray) -> np.ndarray:
    """Index (row of ``union``) of the union interval containing each interval start (-1 if none)."""
    chrom, start = np.asarray(chrom), np.asarray(start, dtype=np.int64)
    out = np.full(len(start), -1, dtype=np.int64)
    uc = union["chrom"].to_numpy()
    for c in pd.unique(chrom):
        ui = np.flatnonzero(uc == c)
        m = np.flatnonzero(chrom == c)
        if len(ui) == 0:
            continue
        us, ue = union["start"].to_numpy()[ui], union["end"].to_numpy()[ui]
        j = np.searchsorted(us, start[m], side="right") - 1
        ok = (j >= 0) & (start[m] < ue[np.maximum(j, 0)])
        out[m[ok]] = ui[j[ok]]
    return out


def points_in_intervals(pchrom: np.ndarray, ppos: np.ndarray, ichrom: np.ndarray, istart: np.ndarray,
                        iend: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """All (point index, interval index) pairs with istart < ppos <= iend on the same chromosome.

    Intervals may overlap each other.  Points are 1-based positions, intervals 0-based half-open.
    """
    pchrom, ppos = np.asarray(pchrom), np.asarray(ppos, dtype=np.int64)
    ichrom = np.asarray(ichrom)
    istart, iend = np.asarray(istart, dtype=np.int64), np.asarray(iend, dtype=np.int64)
    P, I = [], []
    for c in pd.unique(pchrom):
        pi = np.flatnonzero(pchrom == c)
        ii = np.flatnonzero(ichrom == c)
        if len(ii) == 0 or len(pi) == 0:
            continue
        order = np.argsort(istart[ii], kind="stable")
        ii = ii[order]
        s, e = istart[ii], iend[ii]
        width = int((e - s).max())
        x = ppos[pi]
        lo = np.searchsorted(s, x - width, side="left")       # start >= x - width
        hi = np.searchsorted(s, x, side="left")               # start < x
        n = hi - lo
        if n.sum() == 0:
            continue
        rep = np.repeat(np.arange(len(pi)), n)
        offs = np.arange(n.sum()) - np.repeat(np.cumsum(n) - n, n)
        cand = np.repeat(lo, n) + offs
        keep = e[cand] >= x[rep]
        P.append(pi[rep[keep]])
        I.append(ii[cand[keep]])
    if not P:
        return np.array([], dtype=np.int64), np.array([], dtype=np.int64)
    return np.concatenate(P), np.concatenate(I)


def intervals_overlapping(achrom, astart, aend, bchrom, bstart, bend) -> np.ndarray:
    """Boolean per interval of A: overlaps at least one interval of B by >= 1 bp (half-open)."""
    achrom, bchrom = np.asarray(achrom), np.asarray(bchrom)
    astart, aend = np.asarray(astart, dtype=np.int64), np.asarray(aend, dtype=np.int64)
    out = np.zeros(len(astart), dtype=bool)
    u = merge_intervals(bchrom, bstart, bend)
    uc = u["chrom"].to_numpy()
    for c in pd.unique(achrom):
        ui = np.flatnonzero(uc == c)
        m = np.flatnonzero(achrom == c)
        if len(ui) == 0:
            continue
        us, ue = u["start"].to_numpy()[ui], u["end"].to_numpy()[ui]
        # first union interval whose end > astart; it overlaps if its start < aend
        j = np.searchsorted(ue, astart[m], side="right")
        ok = j < len(ui)
        out[m[ok]] = us[j[ok]] < aend[m[ok]]
    return out


def distance_loci(chrom: np.ndarray, pos: np.ndarray, gap: int) -> np.ndarray:
    """Single-linkage locus index for variants: consecutive variants on a chromosome <= ``gap`` bp apart share a
    locus.  Returns one integer per variant (numbered in (chromosome, position) order)."""
    chrom, pos = np.asarray(chrom), np.asarray(pos, dtype=np.int64)
    if len(pos) == 0:
        return np.array([], dtype=np.int64)
    order = np.lexsort((pos, chrom))
    c, p = chrom[order], pos[order]
    new = np.concatenate([[True], (c[1:] != c[:-1]) | (p[1:] - p[:-1] > gap)])
    out = np.empty(len(pos), dtype=np.int64)
    out[order] = np.cumsum(new) - 1
    return out


def nearest_genes(vchrom: np.ndarray, vpos: np.ndarray, genes: pd.DataFrame) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Nearest gene(s) by distance to the gene body (0 inside); ties keep all.

    Returns (variant index, gene row index, distance) for every nearest pair.
    """
    vchrom, vpos = np.asarray(vchrom), np.asarray(vpos, dtype=np.int64)
    gc, gs, ge = genes["chr"].to_numpy(), genes["start"].to_numpy(np.int64), genes["end"].to_numpy(np.int64)
    V, Gi, D = [], [], []
    for c in np.unique(vchrom):
        vi, gi = np.flatnonzero(vchrom == c), np.flatnonzero(gc == c)
        if len(gi) == 0:
            continue
        for a in range(0, len(vi), 2000):
            v = vi[a:a + 2000]
            x = vpos[v][:, None]
            d = np.maximum(0, np.maximum(gs[gi][None, :] - x, x - ge[gi][None, :]))
            dmin = d.min(axis=1)
            r, k = np.nonzero(d == dmin[:, None])
            V.append(v[r]); Gi.append(gi[k]); D.append(dmin[r])
    if not V:
        z = np.array([], dtype=np.int64)
        return z, z, z
    return np.concatenate(V), np.concatenate(Gi), np.concatenate(D)
