"""Regression tests for central CP10/CP11 claims (Directive 16 item 11). Independent recomputation where cheap;
otherwise checks of the committed DATA files against the values quoted in the reports. Run: python3 -m pytest -q TESTS"""
import json, os, sys
import numpy as np
import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "IMPLEMENTATIONS"))
from dnum import kerr as K  # noqa: E402
G, c, Msun, hbar, mn = 6.67430e-11, 2.99792458e8, 1.98892e30, 1.054571817e-34, 1.67492750e-27
def data(name): return json.load(open(os.path.join(ROOT, "DATA", name)))
def r_mb(a): return 2 - a + 2 * np.sqrt(1 - a)


# ---- CL-61 bound-unstable orbits (with the CP11 clarification: sup D vs the tabulated value at 1.0005 r_mb)
@pytest.mark.parametrize("a,Dsup,Dtab", [(0.9, 5.805, 5.790), (0.998, 43.81, 43.0), (0.9999, 199.0, 185.0)])
def test_bound_unstable_D(a, Dsup, Dtab):
    assert K.circular_E_L(r_mb(a), a)[0] == pytest.approx(1.0, abs=1e-9)          # marginally bound
    assert 1 / K.clock_rate_circular(r_mb(a), a) == pytest.approx(Dsup, rel=2e-3)
    assert 1 / K.clock_rate_circular(1.0005 * r_mb(a), a) == pytest.approx(Dtab, rel=1.5e-2)


def test_proper_lyapunov_schwarzschild_closed_form():
    def Rpoly(r, E, L): return (E * r * r)**2 - (r * r - 2 * r) * (r * r + L * L)
    for r in [4.2, 5.0, 5.8]:
        E, L = K.circular_E_L(r, 0.0); h = 1e-4 * r
        R2 = (Rpoly(r + h, E, L) - 2 * Rpoly(r, E, L) + Rpoly(r - h, E, L)) / h**2
        assert np.sqrt(R2 / (2 * r**4)) == pytest.approx(np.sqrt((6 - r) / (r**3 * (r - 3))), rel=1e-6)


# ---- cavities (CL-66 family; CP11 E46)
def test_static_cavity_dec_limit():
    s = 0.2; R = 2 / (1 - s * s)
    assert R == pytest.approx(25 / 12)
    f = 1 - 2 / R; sig = (1 - np.sqrt(f)) / (4 * np.pi * R); p = ((1 / R) / np.sqrt(f) + np.sqrt(f) - 1) / (8 * np.pi * R)
    assert p / sig == pytest.approx(1.0, rel=1e-12)


def test_thin_shell_causal_stability_radius():
    d = data("E46_cavity_stability.json")["A_thin_shell_dynamics"]
    assert d["causal_stability_radius_R_over_M"] == pytest.approx(2.3704, abs=2e-3)
    assert d["D_max_stable_causal"] == pytest.approx(2.530, abs=5e-3)
    assert d["fd_convergence"]["h=0.001"] == pytest.approx(1.0, abs=1e-6)


def test_einstein_cluster_and_layering():
    d = data("E46_cavity_stability.json")
    assert d["B_einstein_cluster_shell"]["stability_radius"] == pytest.approx(4.2646, abs=2e-3)
    for K_, v in d["C_layered"].items():
        assert v["D_core"] == pytest.approx(5.0 ** int(K_.split("=")[1]), rel=1e-3)


# ---- photon ring (CL on optical memory) incl. the synthesis transcription slip 2.56 -> 2.58
def test_photon_ring_orbits_per_efold():
    d = data("E48_photon_ring_wave_optics.json")["kerr_ring"]
    assert d["a=0.0"]["lambda_T"] == pytest.approx(2 * np.pi, rel=1e-5)
    assert d["a=0.998"]["orbits_per_energy_efold"] == pytest.approx(2.577, abs=2e-3)
    assert d["a=0.9999"]["orbits_per_energy_efold"] == pytest.approx(11.31, abs=2e-2)


def test_leaver_qnm_validation():
    v = data("E48_photon_ring_wave_optics.json")["validation_s2_l2"]["computed"]
    assert v[0] == pytest.approx(0.37367, abs=2e-5) and v[1] == pytest.approx(-0.08896, abs=2e-5)


# ---- capture ceiling, 3000 K upper case (synthesis quoted the 300 K range only)
def test_capture_ceiling_3000K():
    rg = G * 1e9 * Msun / c**2
    assert 4 * 5.670374e-8 * 3000**4 * 27 * np.pi * rg**2 == pytest.approx(3.4e33, rel=1e-2)


# ---- first law photon by photon (E49) — fresh small sample
def test_first_law_each_captured_photon():
    a = 0.998; r = 1.4; rng = np.random.default_rng(9)
    n = K.isotropic_dirs(20000, rng)
    E, L, Q, sr, _ = K.local_to_constants(r, np.pi / 2, a, n, K.frame_velocity_circular(r, a))
    esc, _ = K.classify_escape(r, a, E, L, Q, sr)
    cap = ~esc
    assert (E[cap] < 0).any()                                   # negative-energy captures exist
    assert np.min(E[cap] - K.horizon_angular_velocity(a) * L[cap]) >= 0


def test_isotropic_emission_identity():
    d = data("E49_ledger_and_architectures.json")["A_ledger"]
    for v in d.values():
        assert v["isotropic"]["identity_err_E"] < 5e-3 and v["isotropic"]["e_cap"] > 0


# ---- Einstein-Cartan density (number vs mass density) and OS curvature identity
def test_cartan_density():
    nC = 4 * mn * c**4 / (np.pi * G * hbar**2)
    assert mn * nC == pytest.approx(3.887e58, rel=1e-3)
    assert data("E44_parent_child_cosmology.json")["A_cartan_density"]["neutron"]["rho_C_kg_m3"] == pytest.approx(mn * nC, rel=1e-9)


def test_os_curvature_identity():
    for row in data("E51_cosmology_alternatives.json")["A_curvature_inheritance"]["identity_checks"]:
        assert row["two_M_over_R0"] == pytest.approx(row["sin2"], rel=1e-12)


# ---- control-cost scaling (E47)
def test_lqg_scaling_order_unity():
    sims = data("E47_orbit_control.json")["lqg_dimensionless"]
    g = [s["g"] for s in sims if s["lambda_dt"] == 0.3 and s["Sw_hat"] == 0.0][0]
    assert 1.0 < g < 5.0
