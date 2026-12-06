"""Regression tests for CP13 (Directive 18): E59–E66. Identities, limits and validations."""
import json, os
import numpy as np
import pytest
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
def data(name): return json.load(open(os.path.join(ROOT, "DATA", name)))


# ---- E59 scaling law
def test_idrissov_threshold_reproduced():
    assert data("E59_cavity_scaling_law.json")["idrissov_check_R_crit_q0"] == pytest.approx(2.3703931, abs=5e-7)


@pytest.mark.parametrize("cls,C", [("DEC", 0.8), ("causal_stable", 2 / 3), ("collisionless", 1 / 3)])
def test_q_to_1_compactness_limits(cls, C):
    rows = [r for r in data("E59_cavity_scaling_law.json")["A_q_to_1"][cls] if r["C"] and r["q"] in (0.98, 0.995)]
    assert any(abs(r["C"] - C) < 0.008 for r in rows)


def test_continuum_saturates_bound_and_ramp_exceeds():
    Ct = data("E59_cavity_scaling_law.json")["C_continuum"]
    for k, v in Ct.items():
        if k.startswith("C="): assert v["M_over_Rc"] == pytest.approx(v["bound_M_over_Rc"], rel=1e-3)
    assert Ct["ramp profile (C_max = 2/3)"]["M_over_Rc"] > Ct["ramp profile (C_max = 2/3)"]["bound_M_over_Rc"]


def test_bound_theorem_random_profiles():
    """ln D = ∫ x/(2(1-x)) dln r for p_r = 0; any non-decreasing m with x <= C obeys M >= (C Rc/2)(D sqrt(1-C))^{2(1-C)/C}."""
    rng = np.random.default_rng(0)
    for _ in range(200):
        C = rng.uniform(0.2, 0.85); r = np.geomspace(1, 10**rng.uniform(1, 4), 4000)
        dm = rng.exponential(1, r.size) * (rng.uniform(size=r.size) < 0.3)
        m = np.cumsum(dm); m = np.minimum(m / m[-1] * C * r[-1] / 2 * rng.uniform(0.3, 1), C * r / 2)
        m = np.maximum.accumulate(m); x = np.minimum(2 * m / r, C)
        lnD = np.trapezoid(x / (2 * (1 - x)), np.log(r)) - 0.5 * np.log(1 - x[-1])
        M = m[-1]; bound = (C / 2) * (np.exp(lnD) * np.sqrt(1 - C)) ** (2 * (1 - C) / C)
        assert M >= bound * (1 - 1e-6)


def test_E52_masses_above_bound():
    for v in data("E59_cavity_scaling_law.json")["B_E52_vs_bound"].values():
        assert v["ratio_E52_over_bound"] >= 1.0


# ---- E60 non-radial shells
def test_e60_validations():
    V = data("E60_nonradial_shell_stability.json")["validation"]
    for k in ["l0_kappa=1.2", "l0_kappa=1.5", "l0_kappa=2.0"]:
        assert V[k]["coef"] == pytest.approx(V[k]["expected"], abs=1e-12)
    for k in ["l1_translation_N=1", "l1_translation_N=2", "l1_translation_N=3"]: assert V[k] < 1e-12


def test_e60_fluid_unstable_and_zoelly():
    d = data("E60_nonradial_shell_stability.json")
    for v in d["A_fluid_single"].values(): assert 2 in v["unstable_l"]
    for k, v in d["B_min_rigidity"].items():
        if k.startswith("mu|"): assert v is None
    for v in d["B_solid_shell"].values(): assert 1.0 < v["ratio_to_eps"] < 2.5   # Zoelly 1.65


# ---- E61 ledger
def test_e61_escaping_fuel_and_penalty_identity():
    d = data("E61_energy_ledger_reconciliation.json")
    assert d["A_E53_correction"]["fuel_escaping_Mearth"] == pytest.approx(40.3, abs=0.1)
    assert d["A_E53_correction"]["advantage_vs_fusion_escaping"] == pytest.approx(42.8, abs=0.2)
    e57 = data("E57_extraction_cycle.json")["C_entropy_sink"]["a=0.998|l=0 (isotropic)"]["d_extractable_per_unit_heat"]
    assert d["C_penalty"]["a=0.998"]["l0_isotropic_or_polar"] == pytest.approx(e57, rel=1e-3)
    assert d["C_penalty"]["a=0.998"]["photons_prograde_grazing"] > 0 > d["C_penalty"]["a=0.998"]["photons_equatorial_beam_mean"]


def test_e61_shadow_area_schwarzschild_limit():
    assert data("E61_energy_ledger_reconciliation.json")["C_penalty"]["a=0.5"]["capture_area_equatorial"] == pytest.approx(27 * np.pi, rel=0.03)


# ---- E62 / E63 / E64 / E65
def test_e62_lifetime_factor():
    for v in data("E62_specialised_networks.json")["Q1_reservoir_fraction_used_1Gyr"].values():
        assert v["lifetime_gain_from_separation"] == pytest.approx(11.534, rel=1e-3)


def test_e63_blind_spot_requires_submm():
    A = data("E63_thermal_blind_spots.json")["A_blind_spots"]
    assert 20 < A["P=1e+26|fplane=1|MIR+FIR+submm"]["T_blind"] < 40
    assert A["P=1e+26|fplane=1|MIR"]["T_blind"] < 6


def test_e64_lens_numbers():
    d = data("E64_lens_communication.json")
    assert d["A_zmin_AU"] == pytest.approx(547.6, rel=2e-3)
    assert d["A_sgl_gain"]["lambda=1e-06|z=650AU|rho_a=0.5"]["G_avg"] == pytest.approx(6.06e9, rel=0.01)


def test_e65_domains_and_placement():
    d = data("E65_orbit_domains_placement.json")
    assert d["A_domains"]["a=0.0"]["D_mb"] == pytest.approx(2.0, rel=1e-6)
    assert d["B_placement"]["a=0.0|isco"]["energy_to_dispose_mc2"] == pytest.approx(1 - np.sqrt(8 / 9), rel=1e-6)
    assert 1.0 < d["B_placement"]["a=0.998|isco"]["mass_ratio"] < 1.5


# ---- E66
def test_e66_spin_shear_asymptote():
    f = data("E66_shear_suppression.json")["A_fit"]
    assert f["exponent"] == pytest.approx(4.0, abs=0.02) and f["coefficient"] == pytest.approx(1.05, rel=0.05)


def test_e66_production_negligible():
    assert data("E66_shear_suppression.json")["C_particle_production"]["ratio"] < 1e-30
