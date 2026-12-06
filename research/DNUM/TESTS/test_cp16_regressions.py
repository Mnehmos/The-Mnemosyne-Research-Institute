"""Regression tests for CP16: E81 verification of Principal Research Checkpoint 01."""
import json, os
import numpy as np
import pytest
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
d = json.load(open(os.path.join(ROOT, "DATA", "E81_principal_PR01_verification.json")))


def test_constant_C_identities_and_restricted_bound():
    for v in d["A_constant_C"].values():
        assert v["Mp_over_Menv"] == pytest.approx(v["formula"], rel=1e-9)
        assert v["lnD_env"] == pytest.approx(v["lnD_formula"], rel=1e-9)
        assert v["DEC_ok"] and v["k_le_sqrtC"] and v["bound_ok"]
    sat = d["A_constant_C"]["C=0.941176|w=-0.500000"]
    assert sat["bound_rhs"] == pytest.approx(sat["Mp_over_Menv"], rel=1e-9)     # equality at DEC saturation


def test_signal_time_formula_and_example_label():
    B = d["B_example"]
    assert B["t_numeric_s"] == pytest.approx(B["t_formula_s"], rel=1e-9)
    assert B["t_formula_s"] == pytest.approx(1.89e-4, rel=0.01) and B["core_clock_time_s"] == pytest.approx(4.58e-9, rel=1e-3)
    assert B["envelope_clock_ratio"] == pytest.approx(1e4, rel=1e-9)              # not 10x as labelled


def test_tension_counterexample_cost_reappears_as_proper_mass():
    C = d["C_E74_proper_mass"]
    r = [C[f"w={w}"]["Mp_over_M"] for w in [0.0, -0.5, -0.9, -0.99, -0.995]]
    assert np.all(np.diff(r) > 0) and r[-1] > 100
    for v in C.values(): assert v["lnD"] <= v["I1"]


def test_I1_on_random_tension_profiles():
    D = d["D_random_tension_profiles"]
    assert D["n"] >= 150 and D["I1_violations"] == 0


def test_industry_numbers():
    E = d["E_industry"]
    assert E["radiator_m2"] == pytest.approx(4.354e23, rel=1e-3) and E["radius_AU"] == pytest.approx(1.24, abs=0.01)
    assert E["fuel_kg_per_yr"]["reversible cycle (0.632)"] == pytest.approx(1.11e17, rel=0.01)
    assert E["fuel_kg_per_yr"]["ISCO accretion a=0.998 (0.321)"] == pytest.approx(2.19e17, rel=0.01)


def test_restricted_bound_does_not_transfer_verbatim_to_nonconstant_C():
    C = d["C_E74_proper_mass"]
    assert C["w=-0.99"]["ratio_to_PR01_bound"] < 0.7 and C["w=-0.995"]["ratio_to_PR01_bound"] < 0.7
