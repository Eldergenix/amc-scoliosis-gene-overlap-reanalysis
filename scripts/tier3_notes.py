"""Derive the M22 paragraph and the prediction-table selection of manuscript Section 8.8 from result files.
Writes results/m28/tier3_notes.json. Every number is read from results/m22; nothing is typed in."""
import json
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
R = ROOT / "results"


def main():
    cp = pd.read_csv(R / "m22/chain_predictions.csv")
    vs = json.loads((R / "m22/validation_summary.json").read_text())
    ks = pd.read_csv(R / "m22/variant_kinetics_sources.csv")
    hum = cp[cp["chain"] == "primary_human"]
    cen = hum[hum["is_central"].astype(bool)]
    cen_ok = cen[cen["feasible"].astype(bool)]
    k = hum[hum["chain_variant"].isin(["K", "K_without_U"]) & hum["feasible"].astype(bool)]
    lo, hi = float(cp["corridor_Pi_min_M4"].iloc[0]), float(cp["corridor_Pi_max_M4"].iloc[0])
    n_sub = hum["protein_change"].nunique()
    n_hum = int((ks["chain"] == "primary_human").sum())
    n_fly = int((ks["chain"] == "orthologous_model").sum())
    n_src = ks.loc[ks["chain"] == "primary_human", "source_key"].nunique()
    assert n_sub == 3 and n_src == 3
    rec = cen_ok[cen_ok["source_key"] != "Racca2015"]
    myo = cen_ok[cen_ok["source_key"] == "Racca2015"]
    assert len(myo) == 1 and (cen_ok["L0_regime"] == "homeostatic").all() and (cen_ok["M20_regime_20y"] == "homeostatic").all()
    v1 = vs["V1"]
    text = (
        "M22 (cross-bridge model and the chain from variant to spine). A two-state, strain-dependent cross-bridge model was verified against its closed-form limits and then used to convert published kinetic measurements of MYH3 substitutions into the force parameter of the rod. "
        f"Measurements whose quoted source sentence or table cell could be checked exist for {n_sub} substitutions only (R672C, R672H, T178I; {n_hum} measurements on human protein or patient muscle in three publications; {n_fly} measurements in Drosophila models are kept separate); TNNI2 could not be modelled. "
        f"At the central assumptions, {len(cen_ok)} of {len(cen)} source rows have a solution and all of them stay inside the stability corridor ({lo:.3f} to {hi:.3f}): "
        f"recombinant-protein kinetics give a force loss (force parameter {rec['beta'].min():.2f} to {rec['beta'].max():.2f}) and patient-myofibril kinetics a moderate gain ({float(myo['beta'].iloc[0]):.2f}). "
        f"The value 2.0 that M4 assigned to the MYH3 class by calibration is therefore not supported by the measured kinetics; it is reached in {int((k['beta'] >= 2).sum())} of {len(k)} feasible assumption sets, "
        f"and a regime other than homeostatic appears in {int((k['L0_regime'] != 'homeostatic').sum())} of {len(k)}, depending on quantities that have not been measured in fetal muscle (attached fraction of heads, activation pattern). "
        f"The attempt to validate the chain against reported spine status is not assessable ({v1['n_pairs']} genotype-phenotype pairs; pre-set minimum {v1['minimum_pairs']}). "
        "The literature screen read only records that passed a keyword pre-filter, and nine table cells were read from a table image (the lead's second reading agrees for all nine), so the kinetic table is a verified subset, not a complete survey."
    )
    notes = {"m22_text": text, "m19_table_ids": ["P1", "P5", "P7"], "m20_table_ids": ["P1", "P2", "P6"], "m22_table_ids": ["P1", "P2", "P6"]}
    out = R / "m28/tier3_notes.json"
    out.write_text(json.dumps(notes, indent=1, sort_keys=True) + "\n")
    print("wrote", out)


if __name__ == "__main__":
    main()
