"""Regression tests for CP19: E86 standalone proof verification and thin shells, E87 cavity-radius coefficient, E88 access/volume/
strength/stability, E89 optimizer audit, E90 observability, E91 relativistic computing, E92 bounce transfer."""
import json, os
import numpy as np
import pytest
import sympy as sp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
d86, d87, d88 = D("E86_CL127_standalone_verification.json"), D("E87_cavity_radius_coefficient.json"), D("E88_access_volume_strength_stability.json")
d89, d90, d91, d92 = D("E89_industrial_optimizer_audit.json"), D("E90_industrial_observability_attribution.json"), D("E91_relativistic_computing_nonequilibrium.json"), D("E92_bounce_perturbation_transfer.json")
c, G, MJ = 2.99792458e8, 6.67430e-11, 1.89813e27


def test_E86_einstein_and_dimensionless_system():
    assert d86["A_einstein"]["m_prime_ok"] and d86["A_einstein"]["nu_prime_ok"]
    for k in ["xprime_residual", "zprime_residual", "d_ln_N_over_sqrt1mx_ds_residual"]:
        assert d86["A_dimensionless"][k] == "0"


def test_E86_certificate_structure_and_case_split():
    B = d86["B_certificate"]
    assert B["u_slope_at_v_eq_u"] == "1"
    cs = B["case_split"]
    assert cs["covered"] and cs["B_minus_nonneg_for_s_ge"] == pytest.approx(0.296436, abs=1e-5)
    assert cs["disc_minus_nonneg_for_s_le"] == pytest.approx(0.370754, abs=1e-5)
    assert B["polynomials"]["beta_times_8s3"]["roots_in_0_1"] == []
    assert B["interval_reduced_checks"]["beta_times_8s3"]["min_lower_bound"] > 0.17
    assert B["interval_reduced_checks"]["disc_plus_factored"]["min_lower_bound"] >= 0


def test_closed_form_b_and_thin_layer_coefficient():
    x, nu = sp.symbols("x nu", real=True)
    b = -sp.sqrt(2) * (2 - x) / (4 * sp.sqrt(1 - x)) + x + 3 * sp.sqrt(2) * sp.sqrt(1 - x) - sp.log(1 - x) - 5 * sp.sqrt(2) / 2
    bp = 1 + 1 / (1 - x) - (3 * sp.sqrt(2) / 2) / sp.sqrt(1 - x) - (sp.sqrt(2) / 8) * x / (1 - x)**sp.Rational(3, 2)
    assert sp.simplify(sp.diff(b, x) - bp) == 0 and b.subs(x, 0) == 0
    k = sp.sqrt(2) / 4; z, u = sp.symbols("z u", real=True); S = sp.sqrt(1 - x)
    G = (-k * z / (2 * S**3) + bp) * (u - x) - k / S * (2 * nu * u - (u + z) * (x + z) / (2 * (1 - x))) - ((u + z) / (1 - x) - 2 * sp.sqrt(2) * u / S)
    coef = sp.simplify(sp.diff(sp.expand(G), u))
    assert sp.simplify(coef - (1 + sp.sqrt(2) * (1 - nu) / (2 * S))) == 0      # >= 1 for |nu| <= 1, independent of z


def test_E86_embedded_shells_and_sharp_family():
    sh = d86["D_thin_shells"]
    assert sh["n_layers"] == 400 and sh["min_margin"] > 0 and sh["min_margin_minus_dx"] > -1e-3
    rows = d86["E_sharp_stiff_family"]["rows"]
    rat = [r["ratio"] for r in rows]
    assert max(rat) < 1 and rat[-1] > 0.96 and all(np.diff(rat[4:]) > 0)


def test_E87_weak_field_limit():
    a = d87["A_weak_field_LP"]
    assert a["richardson_limit"] == pytest.approx(0.9044, abs=5e-4)
    assert 1 / (2 * np.sqrt(2)) < 0.5 < a["richardson_limit"]
    for r in d87["B_full_GR_search"]:
        if r.get("ratio_fine"):
            assert r["ratio_fine"] >= 1 / (2 * np.sqrt(2)) and r["dec_violation"] < 1e-3      # consistent with the theorem
    assert d87["C_failed_collocation"]["verdict"].startswith("artifact")


def test_E88_resource_access_and_volume():
    w = d88["A_PR04_widget"]
    assert w["binding"] == "latency" and w["D_latency_bound"] == pytest.approx(c / 2, rel=1e-9)
    assert w["lnD_mass_bound"] == pytest.approx(2 * np.sqrt(2) * G * 5 * MJ / c**2, rel=1e-9)
    assert d88["A_round_trip_D1e10_min"] == pytest.approx(1.112, rel=1e-3)
    v = d88["B_volume"]["rows"]
    assert v["water"]["V_min_m3"] == pytest.approx(1.0962e25, rel=1e-3)
    assert v["nuclear (2.3e17)"]["V_min_m3"] == pytest.approx(4.766e10, rel=1e-3)


def test_E88_stability_turning_point():
    st = d88["D_stability"]
    assert st["first_mass_max"]["ratio_CL127"] < 0.7 and st["n_extrema"] >= 3
    nodes = [q["zero_mode_nodes"] for q in st["pulsation_checks"] if "zero_mode_nodes" in q]
    assert nodes[0] == 0 and nodes[-1] >= 2


def test_E89_audit_corrections():
    s = d89["summary"]
    assert s["fusion"]["latency_s"]["p50"] > 100 and s["accretion"]["latency_s"]["p50"] > 100      # E85's 6.7 ns erratum
    assert d89["accretion_effective_efficiency"]["p50"] < 0.05                                      # radiatively inefficient regime
    assert d89["probabilities"]["spin_lt_fusion_acq"] > 0.99
    assert s["stellar"]["acquired_fuel_kg_yr"]["p50"] == 0.0 and s["stellar"]["natural_consumption_kg_yr"]["p50"] > 1e19


def test_E90_capture_requires_hot_radiators():
    rows = d90["A_physical_capture"]["rows"]
    big = [r for r in rows if r["captured_fraction"] > 0.1]
    assert big and all(r["radiator_T_K"] > 1e5 for r in big)
    far = [r for r in rows if r["r_over_rg"] >= 1e5]
    assert all(r["captured_fraction"] < 1e-8 for r in far)


def test_E91_tolman_ceilings_and_refrigeration_floor():
    assert d91["D_ambient_ceiling_300K"]["CMB (deep space)"]["D_max"] == pytest.approx(110.07, rel=1e-3)
    assert d91["D_ambient_ceiling_300K"]["black-hole industrial hub (600 K, E85/E89)"]["D_max"] < 1
    for r in d91["B_refrigeration"]["rows"]:
        assert r["energy_at_inf_per_bit_over_kTCMBln2"] >= 1.05 - 1e-9


def test_E92_bounce_transfer_unitarity_and_adiabatic_limit():
    rows = d92["bogoliubov"]
    assert all(abs(r["norm_check"] - 1) < 1e-6 for r in rows)
    assert rows[-1]["beta2"] < 1e-10 and max(r["beta2"] for r in rows) > 0.1
    assert d92["feature_inheritance"]["k0=10.0"]["distortion"] == pytest.approx(1.0, abs=1e-6)
    assert abs(d92["background"]["asymptotic_check"] + 1) < 1e-2   # a''/a erratum guard (first run gave -57.7)


def test_E87_full_GR_admissible_upper_bound():
    v = d87["verdict"]
    assert v["proved_lower"] == pytest.approx(1 / (2 * np.sqrt(2)))
    adm = [r for r in d87["B_full_GR_search"] if "ratio_fine" in r]
    assert adm and all(r["dec_violation"] < 1e-3 for r in adm)
    assert min(r["ratio_fine"] for r in adm) == pytest.approx(v["best_admissible_full_GR"])
    assert v["proved_lower"] < v["best_admissible_full_GR"] < v["weak_field_limit"]
    assert all(r["dec_violation"] > 0.05 for r in d87["C_failed_collocation"]["reintegrated"])


def test_E90_single_temperature_radiators_flagged_anomalous():
    rows = d90["C_attribution"]["rows"]
    assert all(r["attributable_as_anomalous"] for r in rows if r["T_ind"] in (300.0, 60.0, 20.0) and not r["arch"].startswith("spin"))
    assert all(r["attributable_as_anomalous"] for r in rows if r["T_ind"] in (60.0, 20.0))
    assert all(r["attributable_as_anomalous"] for r in rows if r["arch"].startswith("stellar"))
