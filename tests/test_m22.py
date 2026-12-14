"""Gate of step M22 (cross-bridge model and the variant-to-spine chain).  Tests assert analytic limits of the
cross-bridge scheme, conservation of state probabilities, convergence, agreement with brute force, source
verification, schemas and reproducibility.  M22 is a modelling step: no test asserts an empirical outcome.  The
verification criteria X1-X9 (tolerances fixed in CHANGELOG_m22.md 1.10 before any code was run) are mathematical
or bookkeeping statements and are asserted.  Fixtures labelled SYNTHETIC are made-up inputs for testing logic
only and are never written to results/."""
import hashlib
import json

import numpy as np
import pandas as pd
import pytest
from scipy.integrate import quad
from scipy.stats import mannwhitneyu

from amc_sc import EXTERNAL, PROCESSED, RAW, REPO_ROOT, RESULTS
from amc_sc import m22
from amc_sc import rod_kinetics as rk
from amc_sc import rod_reduced as rr
from amc_sc import xb_chain as xc
from amc_sc import xb_sources as xs
from amc_sc import xbridge as xb

OUT = RESULTS / "m22"
DESIGN_BYTES = 18347
DESIGN_SHA256 = "372f6b7fac661642dda6ccc9583ffc883df04212091c61f050f824062683aa33"
ADDENDUM_BYTES = 23891
ADDENDUM_SHA256 = "e7f9862af13b479f4467b048879551d8b66d19579de5cc8ff520d4273f7d10eb"
G2 = xc.G2_OVER_LAMBDA


@pytest.fixture(scope="module")
def cfg():
    return rk.load_config()


@pytest.fixture(scope="module")
def p(cfg):
    return rk.base_params(cfg)


@pytest.fixture(scope="module")
def curated():
    return xs.load_curated()


@pytest.fixture(scope="module")
def chain():
    return pd.read_csv(OUT / "chain_predictions.csv")


@pytest.fixture(scope="module")
def synthetic_input():
    """SYNTHETIC chain row (made-up ratios) for testing the sampling and solution logic."""
    return {"row_id": "SYN", "gene": "SYN", "hgnc_id": "HGNC:0", "protein_change": "p.X1Y", "chain": "synthetic",
            "source_key": "SYNTHETIC", "species": "", "mixture": "pure_mutant", "m": 0.5, "case": "A",
            "D": [{"id": "d0", "mtype": "D2", "ratio": 0.8, "cv": 0.1, "cv_assumed": False},
                  {"id": "d1", "mtype": "D3", "ratio": 0.6, "cv": 0.2, "cv_assumed": False}],
            "J": {"id": "j", "ratio": 0.5, "cv": 0.1, "cv_assumed": False}, "R": None, "S": None,
            "U": {"id": "u", "ratio": 0.7, "cv": 0.05, "cv_assumed": False}, "F1w_source": None}


# ------------------------------------------------------------------------------------------------
# Cross-bridge model: analytic limits (X1, X2), conservation (X3), periodic activation (X4), solution (X5)
# ------------------------------------------------------------------------------------------------
def test_R_function_against_quadrature_and_series():
    for z in (0.0, 1e-5, 1e-3, 0.05, 1.0, 7.0, 60.0):
        ref = quad(lambda x: 2.0 * x * np.exp(-z * x), 0.0, 1.0, epsabs=1e-13, epsrel=1e-13)[0]
        assert float(xb.R(z)) == pytest.approx(ref, abs=1e-10)
    assert float(xb.R(0.0)) == 1.0
    assert float(xb.R(xb.HALF_TIME_CONSTANT)) == pytest.approx(0.5, abs=1e-12)
    z = np.linspace(0.0, 50.0, 400)
    assert np.all(np.diff(xb.R(z)) < 0)


@pytest.mark.parametrize("F1", [0.1, 0.25, 0.5, 0.8])
def test_isometric_steady_state_is_the_duty_ratio(F1):
    f1, g1 = F1, 1.0 - F1
    s = xb.HuxleySolver(f1, g1, G2, nx=500, x_lo=-0.5, x_hi=1.5)
    s.step_isometric(1e12)
    inside = (s.xc > 0) & (s.xc < 1)
    assert np.allclose(s.att[inside], F1, atol=1e-10) and np.all(s.att[~inside] == 0.0)
    assert s.force() == pytest.approx(xb.isometric_force(f1, g1), rel=1e-10)        # midpoint rule exact for linear x n
    assert s.turnover() == pytest.approx(xb.isometric_turnover(f1, g1), rel=1e-10)
    assert xb.isometric_force(f1, g1, unitary=3.0) == pytest.approx(3.0 * F1 / 2.0)


@pytest.mark.parametrize("F1", [0.25, 0.5, 0.8])
def test_X1_isometric_rise_and_relaxation_against_closed_forms(F1):
    f1, g1 = F1, 1.0 - F1
    F0 = xb.isometric_force(f1, g1)
    times = np.array([0.25, 0.5, 1.0, 2.0, 5.0, 10.0, 40.0])
    s = xb.HuxleySolver(f1, g1, G2, nx=100000, x_lo=-2e-5, x_hi=1.00002)
    rise = s.run_isometric(times)
    assert np.max(np.abs(rise / (F0 * xb.rise(times, f1, g1)) - 1.0)) <= 1e-8
    s.step_isometric(1e12)
    assert abs(s.force() / F0 - 1.0) <= 1e-8
    rel = s.run_isometric(times, a=0.0)
    assert np.max(np.abs(rel / (F0 * xb.relax(times, g1)) - 1.0)) <= 1e-8
    # pointwise distribution during relaxation, and convergence of the force integral (second order in the cell width)
    assert np.allclose(s.att[(s.xc > 0) & (s.xc < 1)], F1 * np.exp(-g1 * s.xc[(s.xc > 0) & (s.xc < 1)] * times[-1]), atol=1e-12)


def test_half_times_scale_with_the_rates():
    assert float(xb.rise(xb.half_rise_time(0.3, 0.9), 0.3, 0.9)) == pytest.approx(0.5, abs=1e-12)
    assert float(xb.relax(xb.half_relaxation_time(0.9), 0.9)) == pytest.approx(0.5, abs=1e-12)
    assert xb.half_rise_time(0.6, 1.8) == pytest.approx(xb.half_rise_time(0.3, 0.9) / 2.0)
    assert xb.half_relaxation_time(0.45) == pytest.approx(2.0 * xb.half_relaxation_time(0.9))


@pytest.mark.parametrize("F1", [0.25, 0.5, 0.8])
def test_X2_force_velocity_against_closed_form_and_convergence(F1):
    f1, g1 = F1, 1.0 - F1
    vm = xb.v_max(f1, g1, G2)
    assert abs(float(xb.force_velocity(vm, f1, g1, G2))) <= 1e-10
    assert float(xb.force_velocity(1e-9, f1, g1, G2)) == pytest.approx(1.0, abs=1e-8)
    for frac in (0.1, 0.25, 0.5, 0.75, 0.9):
        v = frac * vm
        exact = float(xb.force_velocity(v, f1, g1, G2))
        err = {nx: abs(xb.numeric_force_velocity(v, f1, g1, G2, nx=nx)[0] - exact) for nx in (400, 1000, 2000)}
        assert err[2000] <= 2e-3
        assert err[2000] < err[400]
        assert np.log(err[400] / err[2000]) / np.log(5.0) >= 0.9
    v = np.linspace(0.0, vm, 200)
    assert np.all(np.diff(xb.force_velocity(v, f1, g1, G2)) < 0)                  # monotone force-velocity relation


def test_force_velocity_closed_form_equals_integral_of_closed_form_distribution():
    f1, g1, v = 0.4, 0.6, 0.35
    num = quad(lambda x: x * float(xb.steady_shortening_distribution(x, v, f1, g1, G2)), -60.0, 1.0, points=[0.0],
               epsabs=1e-13, epsrel=1e-13, limit=400)[0]
    assert num / xb.isometric_force(f1, g1) == pytest.approx(float(xb.force_velocity(v, f1, g1, G2)), abs=1e-9)


def test_steady_sweep_equals_time_marching_and_closed_form_distribution():
    f1, g1, v = 0.5, 0.5, 0.4
    sw = xb.steady_shortening_sweep(v, f1, g1, G2, nx=80)
    tm = xb.HuxleySolver(f1, g1, G2, nx=80, x_lo=sw.xc[0] - sw.dx / 2, x_hi=1.0 + 2.0 / 80)
    tm.run_shortening(v)
    assert len(tm.xc) == len(sw.xc) and np.max(np.abs(tm.att - sw.att)) <= 1e-14
    fine = xb.steady_shortening_sweep(v, f1, g1, G2, nx=4000)
    exact = xb.steady_shortening_distribution(fine.xc, v, f1, g1, G2)
    assert np.max(np.abs(fine.att - exact)) <= 1e-3                               # cell-centre values of a second-order scheme


def test_X3_conservation_of_state_probabilities():
    s = xb.HuxleySolver(0.5, 0.5, G2, nx=100, x_lo=-3.0, x_hi=1.2)
    s.run_isometric(np.array([0.3, 1.0, 4.0]))
    s.run_shortening(0.5)
    s.run_isometric(np.array([0.5, 2.0]), a=0.0)
    s.run_isometric(np.array([0.5, 2.0]), a=0.4)
    assert s.max_conservation_error <= 1e-12
    assert s.min_att >= 0.0 and s.max_att <= 1.0
    assert np.all(s.det >= -1e-15) and np.all(s.att + s.det <= 1.0 + 1e-12)
    stored = json.loads((OUT / "xbridge_verification.json").read_text())["X3_conservation"]
    assert stored["max_abs_attached_plus_detached_minus_1"] <= 1e-12


@pytest.mark.parametrize("pattern", [k for k, v in xc.PATTERNS.items() if v is not None])
def test_X4_periodic_activation_closed_form_against_brute_force(pattern):
    T_on, T_off = xc.PATTERNS[pattern]
    for F1 in (0.25, 0.5, 0.8):
        a = xb.periodic_force(F1, 1 - F1, T_on, T_off)
        b = xb.periodic_force_bruteforce(F1, 1 - F1, T_on, T_off)
        assert abs(a["mean"] / b - 1.0) <= 1e-8
        assert 0.0 <= a["residual"] <= a["mean"] <= a["peak"] <= xb.isometric_force(F1, 1 - F1) + 1e-15


def test_periodic_activation_limits():
    F0 = xb.isometric_force(0.5, 0.5)
    assert xb.periodic_force(0.5, 0.5, 1e9, 1.0)["mean"] == pytest.approx(F0, rel=1e-6)       # sustained activation
    assert xb.periodic_force(0.5, 0.5, 1.0, 1e12)["mean"] == pytest.approx(0.0, abs=1e-9)     # no activation
    slow = xb.periodic_force(0.5, 0.05, 2.0, 2.0)
    fast = xb.periodic_force(0.5, 0.5, 2.0, 2.0)
    assert slow["residual"] / slow["peak"] > fast["residual"] / fast["peak"]                    # slower detachment, less relaxation


def test_periodic_vectorized_equals_scalar():
    f1 = np.array([0.2, 0.5, 0.9])
    g1 = np.array([0.7, 0.5, 0.05])
    vec = xc.periodic_mean_vec(f1, g1, 2.0, 20.0)
    ref = [xb.periodic_force(a, b, 2.0, 20.0)["mean"] for a, b in zip(f1, g1)]
    assert np.allclose(vec, ref, rtol=1e-13)


def test_X5_parameter_solution_round_trip_and_infeasible_cases():
    for F1 in xc.F1W_GRID:
        for pg, pj in ((0.9, 0.5), (0.3, 0.2), (1.2, 0.03)):
            f1m, g1m = xb.solve_case_A(pg, pj, F1)
            r = xb.ratios_from_parameters(f1m, g1m, F1)
            assert r["phi_g"] == pytest.approx(pg, rel=1e-12) and r["phi_J"] == pytest.approx(pj, rel=1e-12)
        f1m, g1m = xb.solve_case_B(0.3, 0.9, F1)
        r = xb.ratios_from_parameters(f1m, g1m, F1)
        assert r["phi_g"] == pytest.approx(0.3, rel=1e-12) and r["phi_lambda"] == pytest.approx(0.9, rel=1e-12)
    with pytest.raises(xb.Infeasible):
        xb.solve_case_A(0.2, 0.5, 0.5)                    # flux would exceed the detachment rate
    with pytest.raises(xb.Infeasible):
        xb.solve_case_B(0.9, 0.3, 0.5)
    assert xb.ratios_from_parameters(0.5, 0.5, 0.5) == {"phi_g": 1.0, "phi_J": 1.0, "phi_lambda": 1.0, "phi_F": 1.0}
    j = xb.solve_case_J_only(0.5, 0.5)
    for f1m, g1m in j.values():
        assert xb.isometric_turnover(f1m, g1m) == pytest.approx(0.5 * xb.isometric_turnover(0.5, 0.5), rel=1e-12)
    assert j["f_only"][1] == 0.5 and j["g_only"][0] == 0.5


def test_vectorized_solution_equals_scalar_and_marks_infeasible():
    F1w = np.array([0.1, 0.5, 0.5, 0.8])
    pg = np.array([0.9, 0.3, 0.2, 1.2])
    pj = np.array([0.5, 0.2, 0.5, 0.03])
    f1m, g1m = xc.solve_vec("A", F1w, pg, pj)
    assert np.isnan(f1m[2]) and np.isnan(g1m[2])
    for i in (0, 1, 3):
        assert (f1m[i], g1m[i]) == pytest.approx(xb.solve_case_A(pg[i], pj[i], F1w[i]), rel=1e-13)
    fb, gb = xc.solve_vec("B", F1w, pg, None, np.array([0.9, 0.9, 0.05, 0.9]))
    assert np.isnan(fb[2]) and fb[0] == pytest.approx(0.9 - 0.9 * 0.9)
    fd, gd = xc.solve_vec("D_only", F1w, pg)
    assert np.allclose(fd, F1w) and np.allclose(gd, pg * (1 - F1w))


def test_stored_verification_file_meets_the_preregistered_tolerances():
    v = json.loads((OUT / "xbridge_verification.json").read_text())
    assert v["X1_isometric"]["max_error"] <= 1e-8 == v["X1_isometric"]["tolerance"]
    assert v["X2_force_velocity"]["max_error_nx2000"] <= 2e-3 == v["X2_force_velocity"]["tolerance_nx2000"]
    assert v["X2_force_velocity"]["min_observed_order"] >= 0.9 == v["X2_force_velocity"]["min_order_required"]
    assert max(v["X2_force_velocity"]["P_at_vmax"]) <= 1e-10
    assert v["X4_periodic"]["max_error"] <= 1e-8 and v["X5_round_trip"]["max_rel_error"] <= 1e-12
    assert len(v["X2_force_velocity"]["cases"]) == 15 and len(v["X4_periodic"]["cases"]) == 12


# ------------------------------------------------------------------------------------------------
# Sources: verification against the cached text (X9), identifiers, cache integrity
# ------------------------------------------------------------------------------------------------
def test_X9_every_quote_is_in_the_cached_source_and_contains_the_value(curated):
    v = xs.verify(curated)
    assert len(v) >= 60
    assert v["quote_in_cached_text"].all() and v["value_in_quote"].all() and v["image_cached"].all()
    img = curated[curated["source_form"] == "table_image"]
    assert img["corroborating_quote"].notna().all() and img["image_file"].notna().all()
    assert set(curated["source_form"]) <= {"text", "xml_table", "table_image"}


def test_verify_detects_a_wrong_quote_and_a_wrong_number(curated):
    """SYNTHETIC corruption of two curated rows: the checker must flag both."""
    bad = curated[curated["source_form"] == "text"].head(2).copy()
    bad.iloc[0, bad.columns.get_loc("quote_mut")] = "SYNTHETIC sentence that is not in any source"
    bad.iloc[1, bad.columns.get_loc("value_mut")] = 123456.0
    bad.iloc[1, bad.columns.get_loc("quote_number_mut")] = np.nan
    v = xs.verify(bad).set_index(["measurement_id", "column"])
    assert not v.loc[(bad.iloc[0]["measurement_id"], "quote_mut"), "quote_in_cached_text"]
    assert not v.loc[(bad.iloc[1]["measurement_id"], "quote_mut"), "value_in_quote"]


def test_curated_table_schema_and_identifiers(curated):
    need = {"measurement_id", "row_id", "chain", "gene", "hgnc_id", "protein_change", "species", "preparation", "mixture",
            "source_key", "pmid", "doi", "source_file", "source_form", "mtype", "quantity", "units", "value_mut", "err_mut",
            "value_wt", "err_wt", "err_kind", "quote_mut", "quote_wt", "use"}
    assert need <= set(curated.columns)
    assert curated["measurement_id"].is_unique
    hs = pd.read_parquet(PROCESSED / "harmonized_gene_sets.parquet").set_index("hgnc_id")
    assert set(curated["hgnc_id"]) <= set(hs.index)                                # joined by HGNC ID
    assert (hs.loc[curated["hgnc_id"], "approved_symbol"].to_numpy() == curated["gene"].to_numpy()).all()
    assert set(curated["chain"]) == {"primary_human", "orthologous_model"}
    assert (curated.loc[curated["chain"] == "primary_human", "species"] == "Homo sapiens").all()
    assert curated["pmid"].notna().all() and curated["doi"].notna().all()
    assert set(curated["use"]) <= {"central", "alternative", "recorded_only", "grid_value"}
    for f in curated["source_file"].unique():
        assert (EXTERNAL / "m22" / f).exists()


def test_cached_sources_match_the_manifest():
    man = json.loads((RAW / "MANIFEST.json").read_text())
    mine = json.loads((RAW / "MANIFEST_m22_entries.json").read_text())
    assert len(mine) >= 20 and all(k.startswith("m22/") for k in mine)
    for name, e in mine.items():
        assert man[name]["sha256"] == e["sha256"]
        f = EXTERNAL / name
        assert f.exists() and hashlib.sha256(f.read_bytes()).hexdigest() == e["sha256"] and f.stat().st_size == e["bytes"]
    on_disk = {str(f.relative_to(EXTERNAL)) for f in (EXTERNAL / "m22").rglob("*") if f.is_file()}
    assert on_disk == set(mine)


def test_measurement_ratios_delta_method_on_synthetic_numbers():
    """SYNTHETIC measurements."""
    d = pd.DataFrame([
        {"measurement_id": "a", "value_mut": 2.0, "err_mut": 0.2, "n_mut": 4, "value_wt": 4.0, "err_wt": 0.4, "n_wt": 16, "err_kind": "SEM"},
        {"measurement_id": "b", "value_mut": 2.0, "err_mut": 0.2, "n_mut": 4, "value_wt": 4.0, "err_wt": 0.4, "n_wt": 16, "err_kind": "SD"},
        {"measurement_id": "c", "value_mut": 0.9, "err_mut": np.nan, "n_mut": np.nan, "value_wt": 1.0, "err_wt": np.nan, "n_wt": np.nan, "err_kind": "none"}])
    r = xc.measurement_ratios(d).set_index("measurement_id")
    assert r.loc["a", "ratio"] == 0.5 and r.loc["a", "cv"] == pytest.approx(np.hypot(0.1, 0.1))
    assert r.loc["b", "cv"] == pytest.approx(np.hypot(0.1 / 2, 0.1 / 4))
    assert r.loc["c", "cv"] == xc.ASSUMED_CV and bool(r.loc["c", "cv_assumed"]) and not bool(r.loc["a", "cv_assumed"])


def test_row_inputs_follow_the_assignment_rules(curated):
    inp = xc.row_inputs(curated)
    for rid, i in inp.items():
        expect = "A" if (i["D"] and i["J"]) else "B" if (i["D"] and i["R"]) else "D_only" if i["D"] else "J_only" if i["J"] else "S_only"
        assert i["case"] == expect
        assert i["m"] == (xc.M_CENTRAL if i["mixture"] == "pure_mutant" else 1.0)
        used = curated[(curated["row_id"] == rid) & curated["use"].isin(["central", "alternative"])]
        d = used[used["mtype"].str.startswith("D")]
        assert [x["id"] for x in i["D"]] == list(d[d["use"] == "central"]["measurement_id"]) + list(d[d["use"] == "alternative"]["measurement_id"])
    rec = curated[curated["use"] == "recorded_only"]["measurement_id"]
    ids = {x["id"] for i in inp.values() for x in i["D"]} | {i[k]["id"] for i in inp.values() for k in "JRU" if i[k]}
    assert not (set(rec) & ids)


def test_screening_table_is_regenerated_from_the_cache():
    st = xs.screening_table(("K1", "K2", "P1", "P2"))
    stored = pd.read_csv(OUT / "literature_screening.csv", dtype={"pmid": str, "id": str, "year": str})
    assert len(st) == len(stored) and list(st.columns) == list(stored.columns)
    assert (st["passes_prefilter"].to_numpy() == stored["passes_prefilter"].to_numpy()).all()
    assert not (st["passes_prefilter"] & st["duplicate_of_earlier_record"]).any()
    assert set(st["query"]) == set(xs.QUERIES)


# ------------------------------------------------------------------------------------------------
# Chain: cross-bridge link, mixing, activation patterns, rod link (X7)
# ------------------------------------------------------------------------------------------------
def test_force_ratio_limits():
    for pat in xc.PATTERN_NAMES:
        assert float(xc.force_ratio_pattern(0.5, 0.5, 0.5, pat)) == pytest.approx(1.0, rel=1e-12)      # wild type on itself
        assert float(xc.force_ratio_pattern(0.3, 0.7, 0.3, pat, phi_u=0.4)) == pytest.approx(0.4, rel=1e-12)
    assert float(xc.force_ratio_pattern(0.6, 0.2, 0.5, "tet")) == pytest.approx((0.6 / 0.8) / 0.5)
    assert np.isnan(xc.force_ratio_pattern(np.nan, np.nan, 0.5, "int_2_2"))
    assert xc.beta_mixture(0.3, 0.0) == 1.0 and xc.beta_mixture(0.3, 1.0) == 0.3
    assert xc.beta_mixture(0.3, 0.5) == pytest.approx(0.65)


def test_point_solution_and_readouts_on_synthetic_row(synthetic_input):
    sol = xc.point_solution(synthetic_input, 0.5)
    assert sol["feasible"] and sol["phi_u"] == 0.7
    r = xb.ratios_from_parameters(sol["f1m"], sol["g1m"], 0.5)
    assert r["phi_g"] == pytest.approx(0.8) and r["phi_J"] == pytest.approx(0.5)
    ro = xc.kinetic_readouts(sol["f1m"], sol["g1m"], 0.5, sol["phi_u"])
    assert ro["half_relax_ratio"] == pytest.approx(1.0 / 0.8) and ro["turnover_ratio"] == pytest.approx(0.5)
    assert ro["phi_F_isometric"] == pytest.approx(0.7 * r["phi_F"])
    assert ro["half_rise_ratio"] == pytest.approx(1.0 / (sol["f1m"] + sol["g1m"]))
    alt = xc.point_solution(synthetic_input, 0.5, d_index=1, use_U=False)
    assert alt["phi_g"] == 0.6 and alt["phi_u"] == 1.0
    bad = xc.point_solution(dict(synthetic_input, J={"id": "j", "ratio": 3.0, "cv": 0.1, "cv_assumed": False}), 0.8)
    assert not bad["feasible"] and bad["reason"].startswith("infeasible") and np.isnan(bad["f1m"])


def test_sampling_at_the_centre_of_the_cube_reproduces_the_point_prediction(synthetic_input):
    U = np.full((1, xc.N_COLS), 0.5)
    U[0, xc.COLS["xbridge_form"][0]] = 0.6           # third grid value, F1w = 0.5
    U[0, xc.COLS["xbridge_form"][1]] = 0.1           # first detachment proxy
    U[0, xc.COLS["activation"][0]] = 0.05            # sustained activation
    sol = xc.point_solution(synthetic_input, 0.5)
    ref = xc.beta_mixture(float(xc.force_ratio_pattern(sol["f1m"], sol["g1m"], 0.5, "tet", sol["phi_u"])), 0.5)
    assert float(xc.beta_samples(synthetic_input, U)[0]) == pytest.approx(ref, rel=1e-12)
    U[0, xc.COLS["activation"][0]] = 0.5             # third pattern
    ref2 = xc.beta_mixture(float(xc.force_ratio_pattern(sol["f1m"], sol["g1m"], 0.5, xc.PATTERN_NAMES[2], sol["phi_u"])), 0.5)
    assert float(xc.beta_samples(synthetic_input, U)[0]) == pytest.approx(ref2, rel=1e-12)
    rng = np.random.default_rng(0)
    b = xc.beta_samples(synthetic_input, rng.random((500, xc.N_COLS)))
    assert np.all((b[~np.isnan(b)] > 0.25))          # (1 - m) is a lower bound with m <= 0.75


def test_stability_mapping_limits():
    assert xc.RT_KCAL == pytest.approx(8.31446261815324 * 310.15 / 4184.0, rel=1e-12)
    assert float(xc.functional_fraction(4.0, 4.0)) == pytest.approx(0.5)
    q = xc.functional_fraction(np.linspace(-3, 12, 50), 4.0)
    assert np.all(np.diff(q) < 0) and q[0] > 0.999 and q[-1] < 1e-4
    U = np.full((3, xc.N_COLS), 0.5)
    U[:, xc.COLS["stability_mapping"][0]] = [0.1, 0.5, 0.9]
    b = xc.beta_stability_samples(4.0, 1.5, U)
    assert b[1] == pytest.approx(0.75) and b[0] < b[1] < b[2] <= 1.0


def test_lumped_classification_equals_the_M4_rules(p, cfg):
    """SYNTHETIC end states."""
    beta = np.array([1.0, 0.3, 2.0, 1.2])
    cobb = np.array([1.0, 40.0, 60.0, 20.0])
    phi = np.array([0.0, 0.01, 0.9, 0.01])
    got = xc.classify_lumped(p, beta, cobb, phi, rules=cfg["regime_rules"])
    kick = 1.0 - np.exp(-(p["T_gest_weeks"] - p["t_start_weeks"]) / p["tau_kick_weeks"])
    for b, c, f, g in zip(beta, cobb, phi, got):
        final = {"cobb_deg": c, "phi_max": f, "Pi_M": p["Pi_M_WT"] * b * kick, "half_waves": 1}
        assert g == rk.classify(final, cfg["regime_rules"])
    assert list(got) == ["homeostatic", "hypotonic_collapse", "hypercontractile_fusion", "single_curve"]


def test_rod_link_reproduces_M4_classes(p, cfg):
    gm = pd.read_csv(RESULTS / "m4" / "genotype_mapping.csv").set_index("genotype_class")
    wt = xc.rod_full_job({"beta": 1.0})
    assert wt["L0_cobb_deg"] == pytest.approx(gm.loc["WT", "cobb_deg_at_T"], rel=1e-5) and wt["L0_regime"] == gm.loc["WT", "regime"]
    my = xc.rod_full_job({"beta": cfg["genotypes"]["MYH3_gain"]["mods"]["beta"]})
    assert my["L0_cobb_deg"] == pytest.approx(gm.loc["MYH3_gain", "cobb_deg_at_T"], rel=1e-5) and my["L0_regime"] == gm.loc["MYH3_gain", "regime"]
    c, ph, reg = xc.rod_lumped(p, np.array([1.0, 2.0]), rules=cfg["regime_rules"])
    ref = rr.simulate_ode(p, beta=np.array([1.0, 2.0]), n_paths=2, record=False)["final"]["cobb_deg"]
    assert np.array_equal(c, ref) and list(reg) == [wt["L0_regime"], my["L0_regime"]]


def test_rod_parameters_from_the_unit_cube(cfg):
    names = cfg["sensitivity"]["parameters"]
    mid = xc.rod_params_from_uniform(cfg, np.full(25, 0.5))
    base = rk.base_params(cfg)
    for n in names:
        assert mid[n] == pytest.approx(base[n], rel=1e-12)
    assert mid["tau_kick_weeks"] == pytest.approx(np.sqrt(0.5 * 16.0))
    lo, hi = xc.rod_params_from_uniform(cfg, np.zeros(25)), xc.rod_params_from_uniform(cfg, np.ones(25))
    assert lo["tau_kick_weeks"] == 0.5 and hi["tau_kick_weeks"] == pytest.approx(16.0)
    assert lo["kbar"] == pytest.approx(base["kbar"] / 1.5) and hi["kbar"] == pytest.approx(base["kbar"] * 1.5)
    assert hi["E_max"] == pytest.approx(1.0 + 1.5 * (base["E_max"] - 1.0))


def test_X7_lumped_and_full_rod_agree_away_from_the_corridor_edges(chain):
    d = chain[chain["L0_regime"].notna()]
    far = d[d["rel_distance_to_nearest_edge"] > 0.02]
    assert len(far) > 100 and (far["L1_regime"] == far["L0_regime"]).all()
    near = d[d["rel_distance_to_nearest_edge"] <= 0.02]
    assert ((d["L1_regime"] == d["L0_regime"]) == d["L1_equals_L0_regime"].astype(bool)).all()
    assert len(near) + len(far) == len(d)


# ------------------------------------------------------------------------------------------------
# Variance decomposition (X6), small statistics helpers
# ------------------------------------------------------------------------------------------------
def test_X6_sobol_estimators_on_additive_and_ishigami_functions():
    N = 8192
    A, B = xc.sobol_design(N, seed=42, n_cols=4)
    groups = {"g1": [0], "g2": [1], "g3": [2, 3]}
    w = np.array([1.0, 2.0, 0.5, 0.5])
    lin = lambda U: U @ w                                              # noqa: E731
    idx, n, var = xc.sobol_indices(lin(A), lin(B), {g: lin(xc.pick_freeze(A, B, c)) for g, c in groups.items()})
    tot = (w ** 2).sum()
    exact = {"g1": 1.0 / tot, "g2": 4.0 / tot, "g3": 0.5 / tot}
    for g in groups:
        assert idx[g][0] == pytest.approx(exact[g], abs=0.05) and idx[g][1] == pytest.approx(exact[g], abs=0.05)
    a, b = 7.0, 0.1

    def ish(U):
        x = np.pi * (2.0 * U[:, :3] - 1.0)
        return np.sin(x[:, 0]) + a * np.sin(x[:, 1]) ** 2 + b * x[:, 2] ** 4 * np.sin(x[:, 0])

    V = a ** 2 / 8 + b * np.pi ** 4 / 5 + b ** 2 * np.pi ** 8 / 18 + 0.5
    V1, V2, V13 = 0.5 * (1 + b * np.pi ** 4 / 5) ** 2, a ** 2 / 8, b ** 2 * np.pi ** 8 * (1 / 18 - 1 / 50)
    g3 = {"x1": [0], "x2": [1], "x3": [2]}
    idx, n, var = xc.sobol_indices(ish(A), ish(B), {g: ish(xc.pick_freeze(A, B, c)) for g, c in g3.items()})
    assert n == N and var == pytest.approx(V, rel=0.05)
    for g, s1, st in (("x1", V1 / V, (V1 + V13) / V), ("x2", V2 / V, V2 / V), ("x3", 0.0, V13 / V)):
        assert idx[g][0] == pytest.approx(s1, abs=0.05) and idx[g][1] == pytest.approx(st, abs=0.05)
    ci = xc.sobol_bootstrap(ish(A[:512]), ish(B[:512]), {g: ish(xc.pick_freeze(A[:512], B[:512], c)) for g, c in g3.items()}, n_boot=200)
    assert ci["x2"][1][0] < V2 / V < ci["x2"][1][1]


def test_sobol_drops_incomplete_base_points_and_handles_zero_variance():
    A, B = xc.sobol_design(64, seed=1, n_cols=2)
    f = lambda U: U[:, 0] + 0.0 * U[:, 1]                             # noqa: E731
    fA, fB = f(A), f(B)
    fAB = {"a": f(xc.pick_freeze(A, B, [0])), "b": f(xc.pick_freeze(A, B, [1]))}
    fA[:5] = np.nan
    idx, n, var = xc.sobol_indices(fA, fB, fAB)
    assert n == 59 and idx["b"] == (0.0, 0.0) and idx["a"][1] == pytest.approx(1.0, abs=0.3)
    idx0, n0, var0 = xc.sobol_indices(np.ones(8), np.ones(8), {"a": np.ones(8)})
    assert var0 == 0.0 and np.isnan(idx0["a"][0])


def test_origin_fit_and_auroc_against_reference_implementations():
    rng = np.random.default_rng(3)                                    # SYNTHETIC numbers
    x, y = rng.normal(size=7), rng.normal(size=7)
    fit = xc.origin_fit(x, y)
    assert fit["slope"] == pytest.approx(np.linalg.lstsq(x[:, None], y, rcond=None)[0][0])
    assert fit["residual_sd"] == pytest.approx(np.sqrt(np.sum((y - fit["slope"] * x) ** 2) / 6))
    i = 2
    keep = np.arange(7) != i
    assert fit["loo_errors"][i] == pytest.approx(y[i] - np.linalg.lstsq(x[keep, None], y[keep], rcond=None)[0][0] * x[i])
    a, b = rng.normal(size=9), rng.normal(0.5, 1, size=12)
    assert xc.auroc(a, b) == pytest.approx(mannwhitneyu(b, a).statistic / (9 * 12))
    assert xc.auroc([1.0, 1.0], [1.0]) == 0.5


# ------------------------------------------------------------------------------------------------
# Result files: schemas, internal consistency, stored values against fresh computation
# ------------------------------------------------------------------------------------------------
def test_result_files_exist_with_schemas():
    files = {"variant_kinetics_sources.csv", "chain_predictions.csv", "predictions.csv", "m22_primary_test.json",
             "xbridge_verification.json", "uncertainty_by_link.csv", "uncertainty_summary.csv", "stability_entry_predictions.csv",
             "stability_kinetics_link.csv", "validation_pairs.csv", "validation_summary.json", "literature_screening.csv",
             "sources_not_modelled.csv"}
    assert {f.name for f in OUT.iterdir() if f.is_file()} == files
    pr = pd.read_csv(OUT / "predictions.csv")
    assert list(pr.columns) == ["id", "prediction", "model_value", "kind", "assumptions", "measurement_that_would_test_it", "status"]
    assert pr["id"].is_unique and pr.notna().all().all() and pr["status"].str.contains("research hypothesis").all()
    src = pd.read_csv(OUT / "variant_kinetics_sources.csv")
    assert {"value_mut", "units", "preparation", "pmid", "doi", "quote_mut", "ratio_mut_over_wt", "ratio_cv", "quotes_verified",
            "verification"} <= set(src.columns)
    assert src["quotes_verified"].all() and src["values_in_quotes"].all()
    ch = pd.read_csv(OUT / "chain_predictions.csv")
    assert {"row_id", "hgnc_id", "protein_change", "chain_variant", "F1w", "pattern", "beta", "half_rise_ratio", "half_relax_ratio",
            "L1_regime", "L0_regime", "M20_regime_20y", "note"} <= set(ch.columns)
    assert ch["note"].str.contains("not a measurement").all()


def test_primary_test_record():
    r = json.loads((OUT / "m22_primary_test.json").read_text())
    assert {"step", "question", "primary_test", "design_logged_utc", "n_total", "n_by_group", "effect_name", "effect", "ci95",
            "p_value", "outcome", "reason_if_not_assessable", "covariate_adjusted", "caveats"} <= set(r)
    assert r["step"] == "M22" and r["outcome"] == "not assessable"
    assert r["reason_if_not_assessable"] == "modelling step: verification gates only"
    assert r["p_value"] is None and r["effect"] is None and r["ci95"] == [None, None] and r["covariate_adjusted"] is False
    assert r["design_logged_utc"] == "2026-11-30T18:09:19Z"


def test_no_p_value_is_reported_anywhere():
    for f in OUT.iterdir():
        if f.suffix == ".csv":
            cols = pd.read_csv(f, nrows=0).columns
            assert not [c for c in cols if c.lower() in ("p", "p_value", "pvalue", "q_value") or c.lower().startswith("p_value")], f.name
    v = json.loads((OUT / "validation_summary.json").read_text())
    assert "p_value" not in json.dumps(v)


def test_chain_table_internal_consistency(chain):
    ok = chain[chain["feasible"]]
    assert np.allclose(ok["beta"], (1.0 - ok["m_mutant_fraction"]) + ok["m_mutant_fraction"] * ok["phi_force_pattern"], rtol=1e-9)
    bad = chain[~chain["feasible"]]
    assert bad["beta"].isna().all() and bad["L0_regime"].isna().all() and bad["reason"].str.len().gt(0).all()
    cen = chain[chain["is_central"]]
    assert cen["row_id"].is_unique
    assert set(chain["pattern"]) == set(xc.PATTERN_NAMES)
    tet = ok[(ok["pattern"] == "tet") & ok["chain_variant"].isin(["K", "K_without_U"])]
    assert np.allclose(tet["phi_force_pattern"], tet["phi_F_isometric"], rtol=1e-9)
    a = ok[ok["case"] == "A"]
    assert np.allclose(a["turnover_ratio"], a["phi_J"], rtol=1e-8) and np.allclose(a["half_relax_ratio"], 1.0 / a["phi_g"], rtol=1e-8)
    assert chain["M20_regime_20y"].notna().sum() == (ok["is_central"] | (ok["chain_variant"] == "S_measured_force")).sum()
    wt = chain[chain["row_id"] == "WT"].iloc[0]
    assert wt["beta"] == 1.0 and wt["L0_regime"] == "homeostatic"


def test_stored_point_predictions_equal_a_fresh_computation(chain, p, cfg):
    tab, _ = m22.point_table()
    key = ["row_id", "chain_variant", "F1w_kind", "F1w", "d_proxy_rank", "pattern"]
    tab = tab.sort_values(key, kind="stable").reset_index(drop=True)
    assert len(tab) == len(chain)
    assert np.allclose(tab["beta"].to_numpy(float), chain["beta"].to_numpy(float), rtol=1e-9, equal_nan=True)
    sel = chain[chain["L0_regime"].notna()].drop_duplicates("beta").iloc[[0, 40, 120]]
    for r in sel.itertuples():
        fresh = xc.rod_full_job({"beta": r.beta})
        assert fresh["L0_cobb_deg"] == pytest.approx(r.L0_cobb_deg, rel=1e-8) and fresh["L0_regime"] == r.L0_regime
    c, ph, reg = xc.rod_lumped(p, sel["beta"].to_numpy(), rules=cfg["regime_rules"])
    assert np.allclose(c, sel["L1_cobb_deg"], rtol=1e-8)
    m = chain[chain["M20_regime_20y"].notna()].iloc[0]
    assert xc.rod_m20_job({"beta": m["beta"], "fusion_locks": 0})["cobb_20y_deg"] == pytest.approx(m["M20_cobb_20y_deg"], rel=1e-8)


def test_uncertainty_tables_invariants():
    bl = pd.read_csv(OUT / "uncertainty_by_link.csv")
    us = pd.read_csv(OUT / "uncertainty_summary.csv")
    assert set(bl["link"]) == set(xc.COLS) and set(bl["output"]) == {"ln_beta", "cobb_term_deg", "not_homeostatic"}
    assert len(bl) == len(us) * 3 * len(xc.COLS)
    assert (bl["n_base_points_used"] <= m22.N_BASE).all()
    v = bl[bl["output_variance"] > 0]
    assert v["total_order"].between(-0.05, 1.5).all()
    # links that cannot act on a row have a total-order index of exactly zero
    meas = bl[bl["entry"].isin(["measured_kinetics", "measured_force"]) & bl["link"].isin(["ddG_error", "stability_mapping"]) & (bl["output_variance"] > 0)]
    assert (meas["total_order"] == 0.0).all()
    stab = bl[(bl["entry"] == "M21_stability_M-A") & bl["link"].isin(["measurement", "xbridge_form", "activation"]) & (bl["output_variance"] > 0)]
    assert (stab["total_order"] == 0.0).all()
    assert (bl[(bl["output"] == "ln_beta") & (bl["link"] == "rod") & (bl["output_variance"] > 0)]["total_order"] == 0.0).all()
    pc = ["p_homeostatic", "p_hypotonic_collapse", "p_hypercontractile_fusion", "p_single_curve"]
    assert np.allclose(us[pc].sum(axis=1), 1.0) and np.allclose(us["p_not_homeostatic"], 1.0 - us["p_homeostatic"])
    assert us["share_infeasible"].between(0, 1).all() and (us["beta_q05"] <= us["beta_median"]).all()
    wt = us[us["row"] == "WT"].iloc[0]
    assert wt["beta_median"] == 1.0 and wt["p_regime_differs_from_wild_type_same_rod_parameters"] == 0.0
    assert us["note"].str.contains("not data-based").all()


def test_propagation_is_deterministic_and_matches_the_design(cfg, synthetic_input):
    samplers = {"WT": lambda U: np.ones(len(U)), "SYN": lambda U: xc.beta_samples(synthetic_input, U)}
    r1 = xc.propagate(samplers, cfg, N=6, seed=42)
    r2 = xc.propagate(samplers, cfg, N=6, seed=42)
    for k in samplers:
        for key in r1[k]["cobb"]:
            assert np.array_equal(r1[k]["cobb"][key], r2[k]["cobb"][key], equal_nan=True)
        assert np.array_equal(r1[k]["regime_A"], r2[k]["regime_A"])
    A, B = xc.sobol_design(6, 42)
    assert np.array_equal(r1["SYN"]["beta"]["A"], xc.beta_samples(synthetic_input, A), equal_nan=True)
    assert np.array_equal(r1["SYN"]["beta"]["mixing"], xc.beta_samples(synthetic_input, xc.pick_freeze(A, B, xc.COLS["mixing"])), equal_nan=True)
    assert np.array_equal(r1["SYN"]["beta"]["rod"], r1["SYN"]["beta"]["A"], equal_nan=True)
    assert m22.N_BASE == 1024 and m22.N_BOOT == 1000 and m22.SEED == 42
    assert xc.F1W_GRID == (0.1, 0.25, 0.5, 0.8) and xc.MARGIN_GRID == (2.0, 4.0, 6.0) and xc.M_RANGE == (0.25, 0.75)
    assert xc.TAU_KICK_RANGE == (0.5, 16.0) and xc.ROD_FACTOR == 1.5 and len(xc.PATTERNS) == 5


def test_stability_entry_table():
    st = pd.read_csv(OUT / "stability_entry_predictions.csv")
    units = m22.stability_units()
    assert len(st) == len(units) == units["unit_id"].nunique() and set(st["hgnc_id"]) <= set(m22.HUBS.values())
    assert np.allclose(st["ddg_thermompnn"], units["ddg_thermompnn"])
    q = xc.functional_fraction(st["ddg_thermompnn"], xc.MARGIN_CENTRAL)
    assert np.allclose(st["beta_MA_central"], 1.0 - xc.M_CENTRAL * (1.0 - q)) and (st["beta_MA_central"] <= 1.0).all()
    assert (st["functional_fraction_margin_2"] <= st["functional_fraction_margin_4"]).all()
    assert m22.ddg_rmse() == pytest.approx(pd.read_csv(RESULTS / "m21" / "benchmark_s669.csv").query("predictor == 'ThermoMPNN'")["rmse_kcal_per_mol"].iloc[0])
    lk = pd.read_csv(OUT / "stability_kinetics_link.csv")
    assert ((lk["n_variants"] >= 3) == lk["assessable_min_3"]).all()
    for (s, qn), g in lk.groupby(["calibration_set", "quantity"]):
        fit = xc.origin_fit(g["ddg_thermompnn"], g["ln_ratio_measured"])
        assert g["slope_through_origin"].iloc[0] == pytest.approx(fit["slope"], rel=1e-8)
    assert st.loc[st["hgnc_id"] != m22.HUBS["MYH3"], "MB_beta_central"].isna().all()


def test_validation_rules_are_the_preregistered_ones():
    assert (m22.V1_MIN_PAIRS, m22.V1_MIN_PER_CLASS, m22.V1S_MIN_VARIANTS, m22.V2_MIN_PER_CLASS) == (8, 3, 6, 5)
    v = json.loads((OUT / "validation_summary.json").read_text())
    pairs = pd.read_csv(OUT / "validation_pairs.csv")
    n = int(pairs["counts_as_V1_pair"].sum())
    assert v["V1"]["n_pairs"] == n == v["V1"]["n_scoliosis_reported"] + v["V1"]["n_explicitly_absent"]
    expect = n >= 8 and min(v["V1"]["n_scoliosis_reported"], v["V1"]["n_explicitly_absent"]) >= 3
    assert v["V1"]["assessable"] == expect and (v["V1"]["outcome"] == "not assessable") == (not expect)
    assert "NOT an unseen test" in v["V2"]["flag"] and "not 'no scoliosis'" in v["caveat"]
    assert v["V2"]["assessable"] == (min(v["V2"]["n_positions_vertebral_fusion"], v["V2"]["n_positions_distal_arthrogryposis"]) >= 5)
    stated = pairs[pairs["quote"].notna()]
    assert stated["quote_verified"].all()
    assert not pairs.loc[pairs["spine_label"].str.startswith("not stated"), "counts_as_V1_pair"].any()
    assert not pairs.loc[~pairs["pair_id"].str.startswith("V1_"), "counts_as_V1_pair"].any()


def test_predictions_table_is_regenerated_from_the_result_files():
    stored = pd.read_csv(OUT / "predictions.csv")
    fresh = m22.build_predictions()
    assert stored.equals(pd.read_csv(pd.io.common.StringIO(fresh.to_csv(index=False, float_format="%.10g"))))


# ------------------------------------------------------------------------------------------------
# Pre-registration, scope rules, reproducibility (X8)
# ------------------------------------------------------------------------------------------------
def test_design_section_is_the_preregistered_artifact_byte_for_byte():
    log = (REPO_ROOT / "CHANGELOG_m22.md").read_bytes()
    assert hashlib.sha256(log[:DESIGN_BYTES]).hexdigest() == DESIGN_SHA256
    assert hashlib.sha256(log[:ADDENDUM_BYTES]).hexdigest() == ADDENDUM_SHA256
    assert b"design_logged_utc: **2026-11-30T18:09:19Z**" in log[:DESIGN_BYTES]
    assert b"addendum_logged_utc: **2026-11-30T18:50:22Z**" in log[DESIGN_BYTES:ADDENDUM_BYTES]
    assert len(log) > ADDENDUM_BYTES and b"## 2." in log[ADDENDUM_BYTES:]


def test_runner_is_offline_and_respects_the_scope_rules():
    for name in ("m22.py", "xb_chain.py", "xbridge.py", "xb_sources.py"):
        src = (REPO_ROOT / "src" / "amc_sc" / name).read_text()
        assert "requests" not in src and "fetch(" not in src and "urlopen" not in src, name      # no download at run time
        assert "m8_" not in src and "specificity" not in src, name                               # rule R2: no cell-type specificity score
        assert "amc_only" not in src and "in_S" not in src, name                                 # AMC-only genes are not used as negatives


def test_X8_two_runs_are_byte_identical_and_files_are_current():
    rec = json.loads((PROCESSED / "m22_run_hashes.json").read_text())
    assert rec["run_1"] == rec["run_2"] and len(rec["run_1"]) == 13
    now = {f.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in sorted(OUT.iterdir()) if f.is_file()}
    assert now == rec["run_2"]


def test_light_stages_regenerate_their_files_byte_identically(tmp_path):
    before = {f.name: f.read_bytes() for f in OUT.iterdir() if f.is_file()}
    old = m22.OUT
    try:
        m22.OUT = tmp_path
        for name in ("chain_predictions.csv", "uncertainty_summary.csv", "uncertainty_by_link.csv"):
            (tmp_path / name).write_bytes(before[name])                # inputs of the later stages (expensive stages not re-run)
        m22.stage_sources()
        m22.stage_xbridge()
        m22.stage_stability()
        m22.stage_validation()
        m22.stage_summary()
    finally:
        m22.OUT = old
    for f in tmp_path.iterdir():
        assert f.read_bytes() == before[f.name], f.name
    assert {f.name for f in tmp_path.iterdir()} == set(before)
