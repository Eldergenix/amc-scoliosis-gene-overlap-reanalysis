"""Step M19: table of model predictions, built from the result files (no number is typed in by hand).

Every row is a prediction of a dimensionless model whose parameters are modelling assumptions of M4, not
fitted to data.  None of them has been tested against a measurement.
"""
from __future__ import annotations

import json

import numpy as np
import pandas as pd

from . import rod_reduced as rr

BASE = ("M4 rod model with its a-priori parameter values (configs/m4_rod_params.yaml): pinned column on a Winkler "
        "foundation, chord-directed muscle load with force-length attenuation, stiffness law driven by "
        "mechanotransduction and Vegf, Hueter-Volkmann growth, Hif3a/Vegf axis; exponential force onset from week 8")
STATUS = "model prediction, not tested against any measurement"


def _f(x, nd=3):
    return f"{float(x):.{nd}f}"


def predictions_table(out):
    T = pd.read_csv(out / "critical_rate_asymptotic_vs_numeric.csv")
    gate = json.loads((out / "tipping_gate_summary.json").read_text())
    C = json.loads((out / "pontryagin_vs_numeric.json").read_text())
    P = pd.read_csv(out / "penetrance_curve.csv")
    S = json.loads((out / "stochastic_summary.json").read_text())
    A = T[T.quantity.str.startswith("A")]
    B = T[T.quantity.str.startswith("B")]
    a1 = A[A.s == 1].sort_values("tau_k_weeks")
    b1 = B[B.s == 1].sort_values("Pi_F")
    b8 = B[B.s == 8].sort_values("Pi_F")
    sp, m4 = C["schedules"]["S_pmp_33_nodes_L1p"], C["schedules"]["M4_numeric_5_knots_L0"]
    prim = P[np.isclose(P.tau_c_weeks, 1.0)]

    def pen(noise, sigma, force, tau=1.0):
        g = P[(P.noise_type == noise) & np.isclose(P.sigma, sigma) & np.isclose(P.Pi_F, force)
              & (np.isclose(P.tau_c_weeks, tau) if np.isfinite(tau) else ~np.isfinite(P.tau_c_weeks))]
        return float(g.penetrance.iloc[0])

    def band(noise, sigma):
        g = prim[(prim.noise_type == noise) & np.isclose(prim.sigma, sigma)].sort_values("Pi_F")
        low = g[g.penetrance < 0.05].Pi_F
        return (float(low.min()), float(low.max()), float(g.penetrance.min())) if len(low) else (np.nan, np.nan, float(g.penetrance.min()))

    bA = {s: band("A_force_multiplicative", s) for s in (0.05, 0.1, 0.2, 0.3)}
    imin = a1.value_L0_full_numeric.idxmin()
    rows = [
        ("P1", "rate-induced tipping",
         "At an equal final muscle force inside the steady-state corridor, the outcome depends on how fast the force is "
         "established: the column stays straight only if the force rise time exceeds a critical value tau_c(Pi_F).",
         "full model, critical rise time in weeks at Pi_F = " + ", ".join(f"{_f(r.Pi_F, 1)}: {_f(r.value_L0_full_numeric, 2)}" for r in b1.itertuples())
         + " (critical rate 1/tau_c = " + ", ".join(_f(r.critical_rate_per_week_L0) for r in b1.itertuples()) + " per week)",
         "critical_rate_asymptotic_vs_numeric.csv (quantity B, s = 1)", "L0 full rod",
         BASE + "; tipping = Cobb angle at term >= 10 degrees",
         "Animal model with a hypercontractile allele under inducible or graded onset (for example a MYH3-type zebrafish "
         "line with timed release of a myosin inhibitor): equal final force, different onset rates, spinal curvature at a fixed stage."),
        ("P2", "rate-induced tipping",
         "The critical force is not monotone in the rise time: it is lowest for a rise time near two weeks, rises for slower "
         "onsets, and a very slow onset fails for a different reason (disuse softening before mechanotransduction is established).",
         "full model, upper edge Pi_c at tau_k = " + ", ".join(f"{_f(r.tau_k_weeks, 1)} wk: {_f(r.value_L0_full_numeric)}" for r in a1.itertuples())
         + f"; minimum at tau_k = {_f(a1.loc[imin, 'tau_k_weeks'], 1)} weeks",
         "critical_rate_asymptotic_vs_numeric.csv (quantity A, s = 1)", "L0 full rod", BASE,
         "Same design as P1 with at least four onset rates spanning a factor of 30."),
        ("P3", "rate-induced tipping",
         "When stiffness adaptation is slow compared with curvature growth and Hif3a/Vegf turnover, the critical onset is set "
         "by the ratio rho = rise time / stiffness adaptation time alone; the critical rise time then scales with the "
         "adaptation time. At the M4 baseline the scale separation is weak and this law is only approximate.",
         "critical ratio rho_c (full model, time-scale ratio epsilon about 0.03) at Pi_F = "
         + ", ".join(f"{_f(r.Pi_F, 1)}: {_f(r.critical_ratio_rho_c_L0, 2)}" for r in b8.itertuples())
         + "; asymptotic: " + ", ".join(_f(r.critical_ratio_rho_c_L2, 2) for r in b8.itertuples())
         + f"; error of the asymptotic critical force at the M4 baseline up to {_f(100 * gate['outside_regime_reported_not_gated']['s_1']['critical_force_max_abs_rel_err_L2'], 1)} %",
         "critical_rate_asymptotic_vs_numeric.csv; tipping_gate_summary.json", "L2 asymptotics against L0",
         BASE + "; slow-adaptation limit epsilon <= 0.07 (the M4 baseline, epsilon about 0.25, is outside)",
         "Slow matrix maturation independently of force (for example a lysyl-oxidase or ossification delay) and measure whether the tolerated onset time lengthens in proportion."),
        ("P4", "rate-induced tipping",
         "The curve is a second stable state of the same column at the same force (bent, low Vegf, stiffness not maturing): "
         "returning the force to a value inside the corridor after tipping does not straighten the column, and a force "
         "above the step-onset threshold tips only if it arrives fast.",
         f"slow-limit step-onset threshold Pi_c0 = {_f(gate['step_onset_threshold_Pi_c0_slow_limit'])}; full-model edge for a one-week rise {_f(a1[a1.tau_k_weeks == 1.0].value_L0_full_numeric.iloc[0])}",
         "tipping_gate_summary.json; critical_rate_asymptotic_vs_numeric.csv", "L2 and L0",
         BASE + "; bistability rests on the assumed Hif3a -> Vegf -> ossification coupling",
         "Late normalization of contractility in a hypercontractile model after a curve has formed: the model predicts persistence; Vegf and Hif3a in vertebral tissue should stay shifted."),
        ("P5", "optimal control",
         "The cheapest inhibitor schedule that prevents the curve is front-loaded but does not start at onset: no dose in the "
         "first week, peak when the force ramp completes, monotone taper to almost nothing; the dose bound is never reached "
         "(no bang-bang arc, no singular arc).",
         f"Pontryagin schedule (33 weekly nodes, lumped model): dose 0 at week 8, peak {_f(sp['peak_dose'])} at week {_f(sp['peak_week'], 0)}, "
         f"{_f(100 * sp['share_before_week_24'], 0)} % of the squared dose before week 24; M4 numerical schedule: "
         f"{_f(m4['knots_at_weeks_8_16_24_32_40'][0])} at week 8, peak {_f(m4['peak_dose'])} at week {_f(m4['peak_week'], 0)}, {_f(100 * m4['share_before_week_24'], 0)} % before week 24",
         "pontryagin_vs_numeric.json", "L1' lumped amplitude equations; M4 schedule from L0",
         BASE + "; MYH3-type gain beta = 2; cost and dose bound of M4 benchmark (a); the inhibitor scales load and mechanotransduction together",
         "Timed dosing of a myosin inhibitor (para-aminoblebbistatin) in a MYH3-type zebrafish model: early-window treatment against the same total dose given late or constantly."),
        ("P6", "optimal control",
         "The minimal schedule lies on the tipping boundary, so it has no safety margin: a model error of a fraction of a "
         "per cent moves it to the wrong side. A schedule with a margin costs more dose.",
         f"squared-dose integral {_f(sp['dose_integral'], 5)} (Pontryagin, lumped) against {_f(m4['dose_integral'], 5)} (M4); the Pontryagin schedule run in the full rod ends at "
         f"{_f(sp['full_model_L0']['cobb_deg'], 2)} degrees, the M4 schedule at {_f(m4['full_model_L0']['cobb_deg'], 2)} degrees",
         "pontryagin_vs_numeric.json", "L1' optimum evaluated in L0",
         BASE + "; cost with a dead zone below 10 degrees and no robustness term",
         "Dose-response of curve incidence around the minimal early dose should be switch-like, not graded."),
        ("P7", "stochastic rod",
         "Penetrance as a function of muscle force is U-shaped: complete at very low force (hypotonic side) and at high force "
         "(hypercontractile side), near zero in between. With weak force noise incomplete penetrance occurs only in narrow "
         "bands next to the two edges; with strong noise no force is fully protected.",
         "force noise sigma_F = 0.05 / 0.1 / 0.2 / 0.3: forces with penetrance below 5 % span "
         + " / ".join(f"{_f(bA[s][0], 2)}-{_f(bA[s][1], 2)}" if np.isfinite(bA[s][0]) else "none" for s in (0.05, 0.1, 0.2, 0.3))
         + "; lowest penetrance " + " / ".join(_f(bA[s][2]) for s in (0.05, 0.1, 0.2, 0.3)),
         "penetrance_curve.csv", "L1' lumped amplitude equations (full rod: spot check only)",
         BASE + "; multiplicative Ornstein-Uhlenbeck noise on the delivered force, correlation time 1 week; noise type, intensity and correlation time are assumptions",
         "Penetrance of scoliosis across an allelic series ordered by measured contractile force (or residual neuromuscular activity) within one gene."),
        ("P8", "stochastic rod",
         "Slow, individual-level variability of force broadens the penetrance curve far more than fast fluctuations of the "
         "same variance.",
         f"sigma_F = 0.1 at Pi_F = 1.60: penetrance {_f(pen('A_force_multiplicative', 0.1, 1.6))} for a correlation time of 1 week, "
         f"{_f(pen('A_force_multiplicative', 0.1, 1.6, 4.0))} for 4 weeks, {_f(pen('A_force_multiplicative', 0.1, 1.6, 16.0))} for 16 weeks, "
         f"{_f(pen('A_force_multiplicative', 0.1, 1.6, np.inf))} frozen",
         "penetrance_curve.csv", "L1' lumped amplitude equations", BASE + "; as P7",
         "Compare variance of curve incidence between clutches or litters (slow variability) with within-individual fluctuation of movement."),
        ("P9", "stochastic rod",
         "Fluctuating left-right asymmetry alone produces curves inside the corridor only if it is about ten times the "
         "assumed physiological imbalance; its effect is described by a Gaussian linear response while the column stays "
         "below the growth threshold.",
         f"asymmetry noise sigma_delta = 0.05 / 0.1 at Pi_F = 1.0: penetrance {_f(pen('B_asymmetry_additive', 0.05, 1.0))} / {_f(pen('B_asymmetry_additive', 0.1, 1.0))}; "
         f"largest error of the Gaussian formula in its stated range {_f(S['gaussian_approximation_noise_B']['max_abs_difference_in_range'])}",
         "penetrance_curve.csv; stochastic_summary.json", "L1' lumped amplitude equations",
         BASE + "; additive Ornstein-Uhlenbeck noise on Pi_delta, correlation time 1 week, mean 0.01",
         "Unilateral perturbation of paraspinal muscle activity of graded size at normal force."),
        ("P10", "stochastic rod",
         "Under force noise some columns that were straight at mid-gestation acquire a curve later (late onset); the share "
         "of such late curves grows with the noise intensity.",
         "share of curves at term that were straight at week 24, force noise sigma_F = 0.05 / 0.1 / 0.2 / 0.3: "
         + " / ".join(_f(S["share_of_curves_at_T_that_were_straight_at_week_24"][f"A_force_multiplicative|sigma={s}"]) for s in (0.05, 0.1, 0.2, 0.3)),
         "stochastic_summary.json", "L1' lumped amplitude equations", BASE + "; as P7; summed over the 47 forces of the grid",
         "Longitudinal imaging of the spine in a model near the edge of its tolerated force range."),
    ]
    cols = ["prediction_id", "part", "prediction", "value_from_results", "source_file", "model_level", "assumptions",
            "measurement_that_would_test_it"]
    df = pd.DataFrame(rows, columns=cols)
    df["status"] = STATUS
    df["quantity_type"] = rr.DISCLAIMER
    return df
