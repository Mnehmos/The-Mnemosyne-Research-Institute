"""Regression tests for CP25 (PRS11 VO08A): E127 period, E128 global matching, E129 cycle map / E134 threshold, E133."""
import json, os, sys
import numpy as np
import pytest
import mpmath as mp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "EXPERIMENTS"))


def test_E127_closed_form_period():
    from E127_analytic_periodicity import I_w, T_closed
    assert float(I_w(0)) == pytest.approx(np.pi / 2, rel=1e-15)
    assert float(I_w(1)) == pytest.approx(float(mp.quad(lambda x: x**2 / mp.sqrt(1 - x**4), [0, 1])), rel=1e-12)
    d = D("E127_analytic_periodicity.json")
    assert all(abs(c["rel_diff"]) < 1e-12 for c in d["compare_E120"])
    assert float(T_closed(1e9, 5.0)) / float(T_closed(10, 5.0)) == pytest.approx(1e8, rel=1e-12)   # exactly linear in M
    assert d["PRS11_check"]["rel_diff"] == pytest.approx(0.01135, abs=1e-4)
    bc = d["bounce_correction"]
    assert abs(bc["eps_half_coefficient_analytic"]) < 1e-20 and bc["fit_eps56_eps1"]["max_rel_resid"] < 0.05
    assert d["verdict"]["preregistered_eps_half_prediction_holds"] is False


def test_E128_shellfree_match_needs_effective_exterior_and_rn_structure():
    d = D("E128_global_matching.json")
    for r in d["rows"]:
        assert r["junction_max_rel_residual"] < 1e-50
        assert r["R_min_over_r_minus_minus_1"] < 0 and r["f_at_Rmin"] == pytest.approx(r["E2"], rel=1e-30)
        assert r["kappa_minus_over_kappa_plus"] > 1e30 and r["R0_over_r_plus"] > 1
    assert d["verdict"]["H128a"].startswith("REJECTED") and d["verdict"]["H128b"].startswith("SUPPORTED")


def test_E129_map_and_E134_threshold():
    d = D("E129_cycle_map.json")
    assert d["verdict"] == {"H129a": True, "H129b": True, "H134a": True}
    assert d["H129b"]["violations"] == 0 and d["H129b"]["trials"] == 2000
    for x in d["root_vs_ode"]:
        assert x["root"] == pytest.approx(x["ode"], rel=1e-7)
    assert d["dust_to_radiation_at_1e-6"]["0.1"] == pytest.approx(0.9, rel=1e-5)
    assert d["H134a_rho_Lambda_crit_kgm3_at_5Rs"]["1000000000.0"] / 5.9e-27 > 1e24


def test_E133_shear_and_spectrum():
    d = D("E133_multistage_contraction.json")
    A = d["A_shear"]
    assert A["ideal_N_star"] == pytest.approx(2.5336, abs=1e-3) and A["principal_value_N3"] == pytest.approx(0.0609, abs=1e-3)
    assert A["fitted_log_slope_in_ekpyrotic_phase"] == pytest.approx(-6.0, rel=0.1)
    B = d["B_spectrum"]
    assert B["B_holds"] and abs(B["index_drift"]) < 0.05 and B["ratio_spread"] < 0.10
    assert B["analytic_check_holds"] and B["analytic_superhubble_amplification"] == pytest.approx(2.2498149, rel=1e-6)
    from E133_multistage_contraction import amplification_analytic
    assert amplification_analytic(1e-6) == pytest.approx(1.0, abs=1e-5)       # stiff limit: no amplification
