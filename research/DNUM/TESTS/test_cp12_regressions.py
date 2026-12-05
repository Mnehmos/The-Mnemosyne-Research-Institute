"""Regression tests for CP12 (Directive 17 item 11): scales, dimensions, limits and identities for E52–E58.
Independent recomputation where cheap; otherwise checks of committed DATA against values quoted in CLAUDE-DNUM-CP12."""
import json, os
import numpy as np
import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
def data(name): return json.load(open(os.path.join(ROOT, "DATA", name)))
sig = 5.670374e-8


# ---- E52 layered cavities
def test_e52_single_shell_limit_reproduces_cp11():
    d = data("E52_layered_cavity_stability.json")
    assert abs(d["check_q0_eta1_at_2.3704"]) < 1e-6
    q0 = d["A_per_shell"]["q=0"]
    assert q0["causal_stable"]["j"] == pytest.approx(2.53, abs=0.01)
    assert q0["collisionless_stable"]["j"] == pytest.approx(1.372, abs=2e-3)


def test_e52_birkhoff_junction_identity():
    """static junction with Schwarzschild on both sides: sigma = (s_in - s_out)/(4 pi R); lapse ratio = s_in/s_out (flat-interior case = CP11)."""
    R, mo = 2.5, 1.0
    s_in, s_out = 1.0, np.sqrt(1 - 2 * mo / R)
    sigma = (s_in - s_out) / (4 * np.pi * R)
    m_s = 4 * np.pi * R * R * sigma
    assert mo == pytest.approx(m_s * (s_in + s_out) / 2, rel=1e-12)   # Israel mass identity M = m_s - m_s^2/(2R)
    assert s_in / s_out == pytest.approx(1 / np.sqrt(1 - 2 / R))


def test_e52_stack_constructive_example():
    b = data("E52_layered_cavity_stability.json")["B_stack"]
    assert b["D_core"] == pytest.approx(179.1, rel=1e-3)
    assert all(s["stable_at_eta_1"] for s in b["shells"]) and b["radii_increasing"]
    assert b["D_core"] == pytest.approx(np.prod([s["lapse_jump"] for s in b["shells"]]), rel=1e-9)
    assert b["outer_2M_over_R"] < 0.84


def test_e52_per_shell_monotone_in_q():
    A = data("E52_layered_cavity_stability.json")["A_per_shell"]
    qs = sorted(A, key=lambda k: float(k.split("=")[1]))
    for cls in ["DEC", "causal_stable", "collisionless_stable"]:
        js = [A[q][cls]["j"] for q in qs]
        assert all(x >= y - 1e-6 for x, y in zip(js, js[1:]))


# ---- E53 integrated infrastructure
def test_e53_units_and_synthesis_check():
    u = data("E53_integrated_infrastructure.json")["units_audit"]
    assert u["radiator"] == "meter ** 2" and u["fuel"] == "kilogram"
    assert u["synthesis_check_fusion_0p0071_Mearth"] == pytest.approx(828.1, rel=1e-3)


def test_e53_waste_heat_erratum_factor():
    r = data("E53_integrated_infrastructure.json")["matched_output"]["Pu=1e+26|star"]
    assert r["waste_heat_W"] == pytest.approx(1e26 / 0.48, rel=1e-9)
    assert r["radiator_area_m2"] / 2.18e23 == pytest.approx(1 / 0.48, rel=0.02)   # E49-B erratum


# ---- E54 cold waste heat
def test_e54_cmb_floor_and_area_scaling():
    d = data("E54_cold_waste_heat.json")
    b = d["B_area_mass"]["P=1e+26|T=300"]
    assert b["area_m2_selective"] == pytest.approx(1e26 / (sig * (300**4 - 2.7255**4)), rel=1e-9)
    assert d["B_area_mass"]["P=1e+26|T=3"]["area_m2_grey_local"] == float("inf") or d["B_area_mass"]["P=1e+26|T=3"]["area_m2_grey_local"] > 1e300
    T_eff = d["A_radiation_floor"]["local ISRF (1 eV/cm3)"]["T_eff_grey_K"]
    assert 3.5 < T_eff < 4.5


def test_e54_beta_offset_exact():
    D = data("E54_cold_waste_heat.json")["D_spectral_index_353_857"]
    for T in ["5", "10", "20", "30"]:
        assert D[f"T={T}|beta=1.5"] - D[f"T={T}|beta=0.0"] == pytest.approx(1.5, abs=1e-9)


# ---- E55 orbit control
def test_e55_schwarzschild_vertical_equals_orbital():
    for row in data("E55_nonlinear_orbit_control.json")["A_spectrum"]["a=0.0"]["rows"]:
        assert row["omega_theta2_tau"] == pytest.approx((row["D"] / row["r"]**1.5)**2, rel=1e-4)
        assert row["polar_stable"]


def test_e55_lyapunov_photon_limit_and_isco():
    A = data("E55_nonlinear_orbit_control.json")["A_spectrum"]
    assert A["a=0.0"]["rows"][0]["lambda_D_ratio"] == pytest.approx(1 / (3 * np.sqrt(3)), rel=0.03)
    assert A["a=0.0"]["D_isco"] == pytest.approx(np.sqrt(2), rel=1e-6)
    assert A["a=0.0"]["D_mb"] == pytest.approx(2.0, rel=1e-6)


def test_e55_recovery_needs_more_than_linear_estimate():
    for v in data("E55_nonlinear_orbit_control.json")["B_recovery"].values():
        assert 1.5 < v["ratio"] < 6


# ---- E56 information processing
def test_e56_echo_loss_and_lens_gain():
    d = data("E56_gravitational_information_processing.json")
    assert d["A_echo_delay"]["loss_dB_per_half_orbit"] == pytest.approx(20 * np.pi / np.log(10), rel=1e-12)
    assert d["A_echo_delay"]["comb_filter_max_rel_error"] < 1e-10
    s = d["C_lens_gain"]["Sun|lambda=1e-06m"]
    assert s["focal_distance_AU"] == pytest.approx(547.6, rel=2e-3)
    assert s["gain"] == pytest.approx(4 * np.pi**2 * 2953.8 / 1e-6, rel=1e-3)


# ---- E57 extraction
def test_e57_penrose_below_wald_and_first_law():
    A = data("E57_extraction_cycle.json")["A_penrose"]
    for k, rows in A.items():
        if not k.startswith("a="): continue
        for r in rows:
            if r.get("eta_max") is None: continue
            assert r["eta_max"] <= (np.sqrt(2) - 1) / 2 + 1e-9
            assert r["first_law"] >= -1e-9                       # captured photon obeys E - Omega_H L >= 0
            assert r["spin_to_infinity_fraction"] <= 1 + 1e-9
    assert max(r["eta_max"] for r in A["a=0.99999"] if r.get("eta_max")) > 0.2


def test_e57_reservoir_and_entropy_sink():
    d = data("E57_extraction_cycle.json")
    assert d["B_reservoir"]["a=1.0"]["rotational_fraction"] == pytest.approx(1 - 1 / np.sqrt(2), rel=1e-9)
    assert d["C_entropy_sink"]["a=0.998|l=1/Omega_H (threshold)"]["d_extractable_per_unit_heat"] == pytest.approx(1.0, abs=1e-3)
    assert d["C_entropy_sink"]["a=0.998|l=0 (isotropic)"]["d_extractable_per_unit_heat"] < -10


# ---- E58 anisotropic EC collapse
def test_e58_bounce_threshold():
    A = data("E58_anisotropic_ec_collapse.json")["A_toy_raychaudhuri"]
    for v in A.values():
        assert v["bounced"] == v["predicted_bounce"]
        if v["bounced"]: assert v["n_max"] == pytest.approx(v["n_bounce_pred"], rel=1e-4)
        assert v["constraint_drift"] < 1e-5


def test_e58_threshold_scaling_M_minus2():
    B = data("E58_anisotropic_ec_collapse.json")["B_physical_thresholds"]
    assert B["10 Msun"]["Sigma0_threshold"] / B["1e9 Msun"]["Sigma0_threshold"] == pytest.approx(1e16, rel=1e-9)
