"""Why catalogue genes are absent from the primary interactome: results/m6/network_absence_breakdown.json.

Causes, checked in this order: no STRING v12 protein maps to the gene; the gene has no edge at or above the
threshold once the text-mining channel is removed; the gene has such an edge but lies outside the largest component.
"""
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import pandas as pd  # noqa: E402

from amc_sc import PROCESSED, RESULTS  # noqa: E402
from amc_sc import hygiene as H  # noqa: E402
from amc_sc import network as NW  # noqa: E402

CAUSES = ("no_string_protein", "no_edge_at_threshold_without_text_mining", "outside_largest_component")

if __name__ == "__main__":
    harm = pd.read_parquet(PROCESSED / "harmonized_gene_sets.parquet")
    nodes = pd.read_parquet(PROCESSED / "interactome_nodes_notm040_tissue.parquet")
    edges = pd.read_parquet(PROCESSED / "string_notm_edges_040.parquet")
    mapped = set(NW.protein_to_hgnc(H.load_hgnc()).values)
    in_edges = set(edges.g1) | set(edges.g2)
    absent = harm[~harm.hgnc_id.isin(set(nodes.hgnc_id))].sort_values("approved_symbol")
    cause = absent.hgnc_id.map(lambda h: CAUSES[0] if h not in mapped else CAUSES[1] if h not in in_edges else CAUSES[2])
    out = {"catalogue_genes": int(len(harm)), "absent_from_primary_network": int(len(absent)), "threshold": 0.40,
           "by_cause": {c: int((cause == c).sum()) for c in CAUSES},
           "by_cause_and_partition": {c: absent[cause == c].partition.value_counts().sort_index().to_dict() for c in CAUSES},
           "genes": {c: absent[cause == c].approved_symbol.tolist() for c in CAUSES}}
    assert sum(out["by_cause"].values()) == out["absent_from_primary_network"]
    (RESULTS / "m6").mkdir(exist_ok=True)
    (RESULTS / "m6" / "network_absence_breakdown.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out["by_cause"]))
