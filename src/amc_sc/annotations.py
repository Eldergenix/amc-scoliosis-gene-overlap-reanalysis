"""Gene Ontology annotations propagated to ancestors, keyed by HGNC ID."""
from __future__ import annotations

import gzip
from collections import defaultdict

import pandas as pd

from . import EXTERNAL

GO_OBO = EXTERNAL / "go" / "go-basic.obo"
GOA = EXTERNAL / "go" / "goa_human.gaf.gz"


def parse_obo(path=GO_OBO):
    """Return (names, namespace, parents) using is_a and part_of edges; obsolete terms dropped."""
    names, ns, parents = {}, {}, defaultdict(set)
    version = None
    cur, obsolete = None, False
    block: dict = {}

    def flush():
        if block.get("id") and not block.get("obsolete"):
            names[block["id"]] = block.get("name", "")
            ns[block["id"]] = block.get("namespace", "")
            parents[block["id"]] |= block.get("parents", set())

    in_term = False
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("data-version:"):
                version = line.split(":", 1)[1].strip()
            if line.startswith("["):
                if in_term:
                    flush()
                in_term = line == "[Term]"
                block = {"parents": set()}
                continue
            if not in_term or ": " not in line:
                continue
            k, v = line.split(": ", 1)
            if k == "id":
                block["id"] = v
            elif k == "name":
                block["name"] = v
            elif k == "namespace":
                block["namespace"] = v
            elif k == "is_obsolete" and v == "true":
                block["obsolete"] = True
            elif k == "is_a":
                block["parents"].add(v.split(" ! ")[0].strip())
            elif k == "relationship" and v.startswith("part_of "):
                block["parents"].add(v.split()[1])
        if in_term:
            flush()
    return names, ns, dict(parents), version


def ancestors_closure(parents: dict) -> dict:
    memo: dict[str, frozenset] = {}

    def anc(t):
        if t in memo:
            return memo[t]
        out = {t}
        for p in parents.get(t, ()):
            out |= anc(p)
        memo[t] = frozenset(out)
        return memo[t]
    import sys
    sys.setrecursionlimit(10000)
    for t in list(parents):
        anc(t)
    return memo


def gene_go_matrix(hgnc: pd.DataFrame, goa_path=GOA, obo_path=GO_OBO) -> tuple[pd.DataFrame, dict]:
    """Long table (hgnc_id, go_id) of propagated annotations for human genes.

    GAF rows with a NOT qualifier are dropped. Gene products are mapped to HGNC by
    UniProt accession first, then by approved symbol.
    """
    names, ns, parents, version = parse_obo(obo_path)
    closure = ancestors_closure(parents)
    uni = {}
    for hid, u in zip(hgnc["hgnc_id"], hgnc["uniprot_ids"].fillna("")):
        for acc in u.split("|"):
            if acc:
                uni.setdefault(acc, hid)
    sym = dict(zip(hgnc["symbol"], hgnc["hgnc_id"]))
    direct = defaultdict(set)
    n_rows = n_unmapped = 0
    gaf_date = None
    with gzip.open(goa_path, "rt") as fh:
        for line in fh:
            if line.startswith("!"):
                if line.startswith("!date-generated:") or line.startswith("!generated-by"):
                    gaf_date = gaf_date or line.strip("!\n ")
                continue
            f = line.split("\t")
            if "NOT" in f[3]:
                continue
            n_rows += 1
            hid = uni.get(f[1]) or sym.get(f[2])
            if hid is None:
                n_unmapped += 1
                continue
            if f[4] in closure:
                direct[hid].add(f[4])
    rows = [(hid, t) for hid, terms in direct.items()
            for t in set().union(*(closure[x] for x in terms))]
    long = pd.DataFrame(rows, columns=["hgnc_id", "go_id"])
    meta = {"go_version": version, "gaf_header": gaf_date, "gaf_rows_used": n_rows,
            "gaf_rows_unmapped": n_unmapped, "genes_annotated": len(direct),
            "names": names, "namespace": ns}
    return long, meta
