"""Regression tests for CP26 (PRS12 VO09): E127b series, E128b DTR dichotomy, E137 N_survive / E134c, E130 Floquet."""
import json, os, sys
import pytest
import mpmath as mp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "EXPERIMENTS"))


def test_E127b_series_equals_quadrature_and_principal_C():
    from E127b_period_series import series, T_hat, coeff, C_PRINCIPAL
    mp.mp.dps = 50
    assert abs(coeff(1) / mp.pi - C_PRINCIPAL) < mp.mpf(10)**-45
    assert coeff(3) == 0 and coeff(6) == 0                          # b^(3/2), b^(5/2) vanish
    b = mp.mpf("1e-4")
    assert abs(series(b) - T_hat(b)) < mp.mpf(10)**-40               # independent: dual series vs factorised quadrature
    d = D("E127b_period_series.json")
    assert all(abs(float(mp.mpf(r["series_minus_quad"]))) < 1e-40 for r in d["series_vs_quadrature"])
    assert all(abs(r["rel_diff"]) < 1e-9 for r in d["physical_convention"]["vs_E120_scan"])
    pa = d["principal_table_by_convention"]["Pa(eps=b,T0=pi*a_max)"]
    assert all(abs(float(mp.mpf(r["diff_vs_principal"]))) < 3e-6 for r in pa)


def test_E128b_sign_dichotomy():
    d = D("E128b_inner_horizon.json"); v = d["verdict"]
    assert v["RN_control_inflates"] and v["B_inflates"] and v["A_no_inflation"] and v["H128e_holds"]
    assert all(abs(x["d_m_f_times_r_minus"] - 2.0) < 1e-6 for x in d["physical_sign"])    # r_- d_m f = 2 - 2 r_-/M > 0


def test_E137_and_E134c():
    d = D("E137_survival_number.json")
    assert d["N_survive"]["classical_RN_analogue"] == 0 and d["N_survive"]["effective_B"] == 0
    assert all(r["parent_time_to_1e20_amplification_s"] < 1e-37 for r in d["T3_timescales"])
    assert d["E134c"]["holds"]


def test_E130_floquet():
    d = D("E130_floquet.json")
    assert d["verdict"] == {"H23": True, "symplectic": True, "tolerance_check": True}
    assert d["scan"]["1e-06"]["unstable_n"] == [17] and d["scan"]["0.01"]["unstable_n"] == [4]
    assert d["kick_check"]["preregistered_pure_power_exponent_minus_1_6"] is False
