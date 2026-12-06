"""Regression tests for CP14 (Directive 19): E67–E73. Weak/strong-field limits, prior-art formula, continuous profiles,
dimensional checks, capture normalisation, conservation and model-domain restrictions."""
import json, os
import numpy as np
import pytest
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
def data(name): return json.load(open(os.path.join(ROOT, "DATA", name)))
g = lambda x: x / (2 * (1 - x))
Gf = lambda x: -0.5 * np.log(1 - x)


def X_sharp(D, C):
    return 1 - D**-2.0 if D <= (1 - C) ** -0.5 else C * (D * np.sqrt(1 - C)) ** (2 * (1 - C) / C)


# ---- weak and strong field (E67)
@pytest.mark.parametrize("C", [0.8, 2 / 3, 1 / 3])
def test_weak_field_limit_and_continuity(C):
    assert X_sharp(1.0, C) == 0.0                                   # vacuum: no mass needed for D = 1
    Ds = (1 - C) ** -0.5
    assert X_sharp(Ds * (1 - 1e-12), C) == pytest.approx(X_sharp(Ds * (1 + 1e-12), C), rel=1e-9)
    assert X_sharp(Ds, C) == pytest.approx(C, rel=1e-12)


def test_E59_formula_overstates_only_below_switch():
    for row in data("E67_mass_redshift_generalised.json")["A_weak_field"]["C=0.8000"]["rows"]:
        assert row["E59_overstates"] == (row["D"] < (0.2) ** -0.5 - 1e-9)


def test_strong_field_exponent():
    C = 2 / 3
    assert np.log(X_sharp(1e6, C) / X_sharp(1e3, C)) / np.log(1e3) == pytest.approx(2 * (1 - C) / C, rel=1e-12)


def test_sharp_bound_random_profiles_and_equality():
    d = data("E67_mass_redshift_generalised.json")
    assert d["A_random_test"]["violations"] == 0 and d["A_random_test"]["n"] > 300
    for v in d["A_equality"].values(): assert v["lnD"] == pytest.approx(v["bound"], rel=1e-12)


def test_surface_layer_lowers_mass_constant_factor():
    B = data("E67_mass_redshift_generalised.json")["B_surface_layer"]
    for cls in ("DEC", "causal_stable"):
        r = [v["mass_ratio"] for v in B[cls]["rows"].values()]
        assert max(r) < 1 and np.ptp(r) < 1e-9 and B[cls]["later_shells_worse"]


def test_finite_density_converges_to_sharp():
    Cc = data("E67_mass_redshift_generalised.json")["C_finite_density"]
    for k, rows in Cc.items():
        for v in rows.values():
            assert v["ratio"] >= 1 - 1e-6
            if "1e+04" in k or "=10000" in k: assert v["ratio"] == pytest.approx(1, abs=1e-3)


def test_radial_pressure_identity_and_bound():
    d = data("E67_mass_redshift_generalised.json")
    assert d["D_identity_max_abs_err"] < 1e-8
    assert d["D_random_test"]["violations"] == 0


@pytest.mark.parametrize("w", [0.0, 1 / 3, 0.5, 1.0])
def test_self_similar_family(w):
    v = data("E67_mass_redshift_generalised.json")["D_self_similar"][f"w={w:.3f}"]
    assert v["alpha_DEC"] == pytest.approx((1 + w) / 2, rel=1e-12) and v["tov_check_max_rel_err"] < 1e-6
    if w > 0: assert v["isotropic_alpha"] == pytest.approx((1 + w) / (2 * w))


def test_dec_optimisation_no_large_gain():
    for v in data("E67_mass_redshift_generalised.json")["E_DEC_optimisation"].values():
        assert v["lnD_pr0"] <= v["bound_pr0_continuum_C08"] + 1e-6
        assert v["gain_from_p_r"] is None or v["gain_from_p_r"] < 0.5


# ---- finite-mass-ratio stability (E68)
def test_idrissov_eq33_matches_E52_everywhere():
    A = data("E68_idrissov_and_relativistic_membranes.json")["A_idrissov_eq33"]
    assert A["max_rel_diff"] < 1e-6 and len(A["grid"]) >= 30
    for v in A["causal_roots"].values(): assert v["agree_R_1em7"] and v["agree_j_1em5"]


def test_surface_stress_newtonian_limit_and_dec_point():
    B = data("E68_idrissov_and_relativistic_membranes.json")["B_surface_stress"]
    assert B["C=0.0100"]["p_over_sigma"] == pytest.approx(0.01 / 8, rel=0.02)
    assert B["C=0.9600"]["p_over_sigma"] == pytest.approx(1.0, abs=1e-9)


# ---- capture normalisation (E69)
def test_capture_coefficients():
    d = data("E69_capture_normalisation.json")
    assert d["A_b_crit"]["cross_section_over_pi"] == pytest.approx(27, rel=1e-8)
    assert d["B_etendue"]["G_mc_over_pi2"] == pytest.approx(108, rel=0.01)
    E = d["E_recomputed_caps"]
    assert E["4e6 Msun|schw_108pi"]["Pmax_W_at_300K"] / E["4e6 Msun|E61_27pi"]["Pmax_W_at_300K"] == pytest.approx(4, rel=1e-12)
    assert E["4e6 Msun|E61_27pi"]["Tmin_K_for_1e26W"] / E["4e6 Msun|schw_108pi"]["Tmin_K_for_1e26W"] == pytest.approx(np.sqrt(2), rel=1e-12)


def test_dimensional_cap_scaling():
    E = data("E69_capture_normalisation.json")["E_recomputed_caps"]
    assert E["1e10 Msun|schw_108pi"]["Pmax_W_at_300K"] / E["10 Msun|schw_108pi"]["Pmax_W_at_300K"] == pytest.approx(1e18, rel=1e-9)


def test_geometric_optics_valid():
    for v in data("E69_capture_normalisation.json")["D_M_omega_peak"].values():
        assert min(v.values()) > 1e4


# ---- energy and angular-momentum conservation (E70)
def test_spin_equilibrium_cycle_conserves_energy_and_area():
    D = data("E70_industrial_networks.json")["D_spin_replenishment"]
    for v in D.values():
        dm = v["rest_mass_accreted_per_unit_extracted"]
        assert 1 + v["accretion_luminosity"] + v["hole_mass_change"] == pytest.approx(dm, rel=1e-12)
        assert v["hole_mass_change"] > 0                         # J restored and M up => area did not decrease
        assert v["cycle_efficiency"] < 1


def test_penalty_positive_in_ledger():
    rows = data("E70_industrial_networks.json")["B_ledgers"]
    for v in rows.values():
        assert v["B_dump_in_producer"]["reservoir"] > v["A_colocated_space"]["reservoir"]


# ---- model-domain restrictions (E71–E73)
def test_blind_spot_local_and_band_restricted():
    d = data("E71_thermal_economics.json")
    B = d["B_energy_limited"]["MIR+FIR+submm"]
    assert B["T_opt_K"] == pytest.approx(28.6, abs=0.5) and B["T_global_argmin_K"] > 1000
    assert "hot_end_caveat" in d


def test_refrigeration_theorem():
    for v in data("E71_thermal_economics.json")["A_refrigeration"].values():
        assert v["heat_at_Tr_per_bit_over_kTr_ln2"] == pytest.approx(1, rel=1e-12)


def test_lens_window_audit():
    d = data("E72_lens_alignment_audit.json")
    for k, v in d["A_E64_reproduction"].items(): assert v["recomputed_1um"] == pytest.approx(v["E64_alignment_s"], rel=1e-9)
    for v in d["B_geometric_window"].values(): assert v["ratio_to_E64"] > 1e9


def test_bounce_classes():
    G = data("E73_bounce_mechanisms.json")["A_grid"]
    assert all(G[f"w=0.333|S={S}"]["classQ_bounce"] for S in ["0", "1e-13", "1e-07", "0.001", "1", "1000"])
    assert not G["w=0.333|S=0.001"]["EC_bounce"] and G["w=0.333|S=1e-07"]["EC_bounce"]
    assert G["w=0.000|S=1e-13"]["classQ_bounce"] and not G["w=0.000|S=1e-07"]["classQ_bounce"]
