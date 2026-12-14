"""Cross-check of the project LD panel against the Ensembl REST LD endpoint (1000 Genomes phase 3 EUR).

Usage: python scripts/m27_ld_crosscheck.py
Pairs: adjacent variants (1 kb to 50 kb apart) of the cached GCST90179478 extract that carry an rsID and are in
the EUR panel subset; 12 pairs evenly spaced along the genome-ordered list (deterministic).  Each answer is cached
through the fetch adapter under data/raw/external/m27/ensembl_ld/.  The runner compares r2 offline."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import numpy as np                                             # noqa: E402

from amc_sc import EXTERNAL                                    # noqa: E402
from amc_sc import fetch as F                                  # noqa: E402
from amc_sc import ldpanel as L                                # noqa: E402
from amc_sc import mr_data as D                                # noqa: E402

URL = "https://grch37.rest.ensembl.org/ld/human/pairwise/{a}/{b}"
N_PAIRS = 12


def main():
    out = EXTERNAL / "m27" / "ensembl_ld"
    out.mkdir(parents=True, exist_ok=True)
    panel = L.Panel(EXTERNAL / "m27" / "ldpanel" / "EUR_m27_subset")
    single = np.unique(panel.key, return_counts=True)
    single = set(single[0][single[1] == 1].tolist())
    e = D.load_ais_eur()
    e = e[e.rsid.astype(str).str.fullmatch(r"rs\d+") & e.key.isin(single)].drop_duplicates("key", keep=False)
    e = e.sort_values("key").reset_index(drop=True)
    gap = e.key.diff().shift(-1)
    cand = np.flatnonzero((gap >= 1000) & (gap <= 50_000) & (e.chr == e.chr.shift(-1)))
    pick = cand[np.unique(np.linspace(0, len(cand) - 1, N_PAIRS).round().astype(int))]
    pairs = [{"rsid_1": e.rsid[i], "rsid_2": e.rsid[i + 1], "key_1": int(e.key[i]), "key_2": int(e.key[i + 1])}
             for i in pick]
    pf = out / "pairs.json"
    pf.write_text(json.dumps(pairs, indent=1))
    F.register_local(pf, "m27/ensembl_ld/pairs.json", "variant pairs chosen by scripts/m27_ld_crosscheck.py")
    for p in pairs:
        try:
            F.fetch(URL.format(a=p["rsid_1"], b=p["rsid_2"]), f"m27/ensembl_ld/{p['rsid_1']}_{p['rsid_2']}.json",
                    params={"population_name": "1000GENOMES:phase_3:EUR", "r2": 0, "d_prime": 0,
                            "content-type": "application/json"}, retries=3)
            print(p["rsid_1"], p["rsid_2"], "cached")
        except F.FetchError as exc:
            print(p["rsid_1"], p["rsid_2"], "FAILED", str(exc)[:150])


if __name__ == "__main__":
    main()
