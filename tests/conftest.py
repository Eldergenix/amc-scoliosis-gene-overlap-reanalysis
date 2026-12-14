"""Shared fixtures. SYNTHETIC fixtures are labelled as such and never written to results/."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))   # use this checkout, not an installed copy

import pandas as pd
import pytest

from amc_sc import PROCESSED, RAW


@pytest.fixture(scope="session")
def raw():
    return json.loads((RAW / "latypova_2021_genes_raw.json").read_text())


@pytest.fixture(scope="session")
def synthetic_hgnc():
    """SYNTHETIC table in the HGNC column layout, for testing resolution logic only."""
    cols = ["hgnc_id", "symbol", "name", "locus_group", "locus_type", "status", "location",
            "alias_symbol", "prev_symbol", "entrez_id", "ensembl_gene_id"]
    pc = ("protein-coding gene", "gene with protein product", "Approved")
    rows = [
        ("HGNC:1", "ADGRG6", "x", *pc, "6q24.2", "DREG|VIGR", "GPR126", "1", "ENSG1"),
        ("HGNC:2", "CRPPA", "x", *pc, "7p21.2", "IspD", "ISPD", "2", "ENSG2"),
        ("HGNC:3", "HUWE1", "x", *pc, "Xp11.22", "MULE", None, "3", "ENSG3"),
        ("HGNC:4", "MHS3", "x", "phenotype", "phenotype only", "Approved", "7q21-q22", None, None, None, None),
        ("HGNC:5", "FBN2", "x", *pc, "5q23.3", "DA9", "CCA", "5", "ENSG5"),
        ("HGNC:6", "AAA1", "x", *pc, "1p", "ZZ", None, "6", "ENSG6"),
        ("HGNC:7", "BBB1", "x", *pc, "1p", "ZZ", None, "7", "ENSG7"),
    ]
    return pd.DataFrame(rows, columns=cols)


@pytest.fixture(scope="session")
def real_outputs():
    """Real harmonization outputs; tests needing them are skipped until M0 has been run."""
    a, h = PROCESSED / "harmonization_audit.csv", PROCESSED / "harmonized_gene_sets.parquet"
    if not (a.exists() and h.exists()):
        pytest.skip("harmonization outputs not present (HGNC file not supplied yet)")
    return pd.read_csv(a), pd.read_parquet(h)
