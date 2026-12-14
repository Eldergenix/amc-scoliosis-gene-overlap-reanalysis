"""Cache the public listings on which the M27 design decision 'no East Asian exposure GWAS is retrievable' rests.

Usage: python scripts/m27_probe_evidence.py
The listings were first read during the probes (data/processed/m27_source_probes.jsonl); this script stores them
through the fetch adapter (SHA-256 in the manifest) so that results/m27/exposure_availability.csv can be rebuilt
offline.  The GWAS Catalog study lists were paged through the REST API during the probes and saved as tables; those
tables are registered as local files with their source."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from amc_sc import EXTERNAL, PROCESSED                         # noqa: E402
from amc_sc import fetch as F                                  # noqa: E402

LISTINGS = {
    "m27/probes/pheweb_jp_phenotypes.json": "https://pheweb.jp/api/phenotypes.json",
    "m27/probes/koges_phenotypes.json": "https://koges.leelabsg.org/api/phenotypes.json",
    "m27/probes/ckb_phenotypes.json": "https://pheweb.ckbiobank.org/api/phenotypes.json",
    "m27/probes/twb_phenotypes.json": "https://pheweb.twbiobank.org.tw/api/phenotypes.json",
    "m27/probes/twb_download_note.html": "https://taiwanview.twbiobank.org.tw/downloadNote.php",
    "m27/probes/eqtl_catalogue_dataset_metadata_r7.tsv":
        "https://raw.githubusercontent.com/eQTL-Catalogue/eQTL-Catalogue-resources/master/data_tables/"
        "dataset_metadata_r7.tsv",
}
CATALOG_TABLES = ["grip_strength", "appendicular_lean_mass", "lean_body_mass", "heel_bone_mineral_density",
                  "femoral_neck_bone_mineral_density", "spine_bone_mineral_density"]


def main():
    for name, url in LISTINGS.items():
        try:
            p = F.fetch(url, name, retries=3)
            print(name, p.stat().st_size)
        except F.FetchError as exc:
            print(name, "FAILED", str(exc)[:200])
    (EXTERNAL / "m27" / "probes").mkdir(parents=True, exist_ok=True)
    for t in CATALOG_TABLES:
        src = PROCESSED / f"m27_catalog_{t}_studies.csv"
        if src.exists():
            dest = EXTERNAL / "m27" / "probes" / f"gwas_catalog_{t}_studies.csv"
            dest.write_bytes(src.read_bytes())
            F.register_local(dest, f"m27/probes/gwas_catalog_{t}_studies.csv",
                             "table of https://www.ebi.ac.uk/gwas/rest/api/v2/studies?efo_trait=<trait> (all pages), "
                             "built during the M27 probes on 2026-11-30")
            print(dest.name, dest.stat().st_size)


if __name__ == "__main__":
    main()
