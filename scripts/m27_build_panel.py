"""Copy the panel variants M27 needs into a small PLINK subset and verify the panel on the way.

Usage: python scripts/m27_build_panel.py <EUR|EAS> <panel tar.gz> <panel manifest csv>
The archive (project artifact, 1000 Genomes Phase 3 v5b GRCh37) is read as a stream; nothing is unpacked to disk.
Writes data/raw/external/m27/ldpanel/<POP>_m27_subset.{bed,bim,fam} and <POP>_panel_verification.json."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import numpy as np                                             # noqa: E402
import pandas as pd                                            # noqa: E402

from amc_sc import EXTERNAL                                    # noqa: E402
from amc_sc import fetch as F                                  # noqa: E402
from amc_sc import ldpanel as L                                # noqa: E402
from amc_sc import mr_sources as S                             # noqa: E402


def extract_keys(key):
    c = S.SOURCES[key]["cols"]
    t = pd.read_csv(S.extract_path(key), sep=c["sep"], usecols=[c["chr"], c["pos"]], dtype=str)
    k = S.pos_key(t[c["chr"]], t[c["pos"]])
    return np.unique(k[k >= 0])


def main(pop, tar_path, manifest_csv):
    wanted = extract_keys("ais_jp") if pop == "EAS" else np.union1d(extract_keys("ais_eur"), extract_keys("ais_jp"))
    man = pd.read_csv(manifest_csv).set_index("chr")
    out = EXTERNAL / "m27" / "ldpanel"
    out.mkdir(parents=True, exist_ok=True)
    bims, rows, per_chr, decay, fam = [], [], [], None, None
    for stem, bim, packed, n_samp, fam_bytes in L.iter_panel_archive(Path(tar_path)):
        c = int(stem.rsplit("chr", 1)[1])
        fam = fam_bytes
        key = c * 10**10 + bim["pos"].to_numpy(np.int64)
        ids_ok = bool((bim["id"] == bim["chr"].astype(str) + ":" + bim["pos"].astype(str) + ":" + bim["a2"] + ":"
                       + bim["a1"]).all())
        per_chr.append({"chr": c, "n_variants": len(bim), "n_samples": n_samp,
                        "n_variants_manifest": int(man.loc[c, f"n_var_{pop}"]),
                        "n_samples_manifest": int(man.loc[c, f"n_samp_{pop}"]),
                        "ids_are_chr_pos_a2_a1": ids_ok, "positions_sorted": bool(bim["pos"].is_monotonic_increasing)})
        if c == 22:
            decay = L.ld_decay(packed, bim["pos"].to_numpy(), n_samp)
        sel = np.flatnonzero(np.isin(key, wanted))
        bims.append(bim.iloc[sel].assign(chr=c))
        rows.append(np.array(packed[sel]))
        print(stem, len(bim), len(sel), flush=True)
    bim = pd.concat(bims, ignore_index=True)
    packed = np.concatenate(rows)
    order = np.lexsort((bim["a1"], bim["a2"], bim["pos"], bim["chr"]))
    bim, packed = bim.iloc[order], packed[order]
    prefix = out / f"{pop}_m27_subset"
    with open(prefix.with_suffix(".bed"), "wb") as fh:
        fh.write(L.MAGIC)
        fh.write(packed.tobytes())
    bim.to_csv(prefix.with_suffix(".bim"), sep="\t", header=False, index=False, lineterminator="\n")
    prefix.with_suffix(".fam").write_bytes(fam)
    sha = F.sha256_file(Path(tar_path))
    per = pd.DataFrame(per_chr).sort_values("chr")
    ver = {"population": pop, "archive_sha256": sha, "archive_bytes": Path(tar_path).stat().st_size,
           "source": "project artifact: LD reference panel, 1000 Genomes Phase 3 v5b, GRCh37, biallelic SNPs, "
                     "MAF >= 0.01 (see LD_PANEL_STATUS.md)",
           "chromosomes": int(len(per)), "variants_total": int(per.n_variants.sum()),
           "all_variant_counts_match_manifest": bool((per.n_variants == per.n_variants_manifest).all()),
           "all_sample_counts_match_manifest": bool((per.n_samples == per.n_samples_manifest).all()),
           "all_ids_are_chr_pos_a2_a1": bool(per.ids_are_chr_pos_a2_a1.all()),
           "all_positions_sorted": bool(per.positions_sorted.all()),
           "ld_decay_chr22": decay, "unlinked_expectation_1_over_n": 1.0 / int(per.n_samples.iloc[0]),
           "positions_wanted": int(len(wanted)), "subset_variants": int(len(bim)),
           "subset_positions_found": int(len(np.unique(bim["chr"].to_numpy(np.int64) * 10**10 + bim["pos"]))),
           "per_chromosome": per.to_dict("records")}
    (out / f"{pop}_panel_verification.json").write_text(json.dumps(ver, indent=1, sort_keys=True))
    for ext in (".bed", ".bim", ".fam"):
        F.register_local(prefix.with_suffix(ext), f"m27/ldpanel/{pop}_m27_subset{ext}",
                         f"subset (variants at M27 candidate positions) of project artifact LD panel {pop}, "
                         f"archive sha256 {sha}")
    F.register_local(out / f"{pop}_panel_verification.json", f"m27/ldpanel/{pop}_panel_verification.json",
                     f"verification record written while reading project artifact LD panel {pop}, archive sha256 {sha}")
    print(json.dumps({k: v for k, v in ver.items() if k != "per_chromosome"}, indent=1))


if __name__ == "__main__":
    main(*sys.argv[1:4])
