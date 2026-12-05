"""Regression tests for CP15 (Directive 20): E74–E80. DEC mass–redshift (tension counterexample, p_r >= 0 bound and
periodic search), spin conservation and closed cycles, horizon area, thermal normalisation audit, full-band observability,
computation thermodynamics, heat transport, finite-distance lensing, shear inheritance."""
import json, os
import numpy as np
import pytest
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
def data(name): return json.load(open(os.path.join(ROOT, "DATA", name)))
E74 = lambda: data("E74_dec_mass_redshift.json")
E75 = lambda: data("E75_spin_equilibrium_audit.json")


# ---- E74 mass–redshift under DEC
def test_tension_family_obeys_dec_and_einstein():
    for k, v in E74()["A_tension_family"].items():
        assert v["TOV_DEC_excess"] < 0                                  # strictly inside DEC (0.1 % margin) at all sampled points
        assert v["lnD"] == pytest.approx(v["lnD_identity"], rel=1e-8, abs=1e-8)
        if v["einstein"]:
            assert v["einstein"]["max_rel_err"] < 1e-6 and v["einstein"]["max_DEC_excess"] < 0


def test_no_mass_redshift_law_with_tension():
    A = E74()["A_tension_family"]
    masses = [A[f"w={w}|S=1.0"]["twoM_over_Rc"] for w in [-0.9, -0.95, -0.98, -0.99, -0.995]]
    lnDs = [A[f"w={w}|S=1.0"]["lnD"] for w in [-0.9, -0.95, -0.98, -0.99, -0.995]]
    assert max(masses) < 13 and np.all(np.diff(lnDs) > 0) and lnDs[-1] > 400   # D unbounded at bounded mass


def test_weak_field_and_pr0_consistency():
    v = E74()["A_tension_family"]["w=0.0|S=1.0"]
    assert v["twoM_over_Rc"] > v["E67_pr0_C08_twoM_for_same_D"]         # w = 0 construction respects the E67 sharp bound


@pytest.mark.parametrize("w", [1.0, 0.0, -0.5, -0.9])
def test_stationary_alpha(w):
    v = E74()["B_stationary"][f"w={w}"]
    assert v["alpha_min"] == pytest.approx((1 + w) / 2) and v["h_max"] == pytest.approx(2 / (1 + w))


def test_pr_nonneg_rigorous_bound_and_periodic_optimum():
    d = E74()
    assert d["C_pr_nonneg_bound_test"]["violations"] == 0 and d["C_pr_nonneg_bound_test"]["n"] >= 200
    D = d["D_periodic_search"]
    assert D["best_rate_pr_nonneg"] == pytest.approx(2.0, abs=1e-6)     # alpha = 1/2 not beaten (numerical)
    assert all(t["rate"] > 5 for t in D["with_tension_control"])          # method control: tension beats 2


# ---- E75 spin equilibrium: dimensionless spin, mass growth, area, energy
def test_synthesis_constant_spin_values():
    s = E75()["A_synthesis_check"]["abs_diff"]
    assert s["accretion"] < 1e-6 and s["rev"] < 1e-6 and s["bz"] < 1e-6


def test_E70_did_not_conserve_dimensionless_spin():
    for v in E75()["B_E70_diagnosis"].values():
        assert v["dM_hole"] > 0 and v["da_star_per_unit_extracted"] < 0


def test_cycles_close_and_obey_first_law():
    for k, v in E75()["D_finite_cycles"].items():
        if "best" in k: continue
        assert v["a_final"] == pytest.approx(v["a1"], abs=1e-7)
        assert abs(v["energy_balance"]) < 1e-9                         # 1 + m_acc = M_final + L_rad + E_ext
        assert v["area_monotonic"] and v["OmegaF_le_OmegaH"]
        assert v["M_final"] > 1                                         # irreducible-mass growth: hole grows every cycle
        assert v["eta"] < 1


def test_cycle_bounds():
    d = E75()
    assert d["C_eta_of_a"]["rev"]["eta_max"] < 0.61 and d["D_best_cycle_grid"]["rev"]["eta"] < 0.64
    assert 0.40 < d["D_best_cycle_grid"]["isco"]["eta"] < 0.45


# ---- E76 thermal audit and full band
def test_thermal_audit_flags_only_known_errata():
    bad = [r for r in data("E76_thermal_audit_and_full_band.json")["A_audit"] if "ERRATUM" in r["status"]]
    assert sorted(r["item"].split()[0] for r in bad) == ["E61", "E62"]


def test_full_band_removes_hot_artefact():
    B = data("E76_thermal_audit_and_full_band.json")["B_full_band"]
    assert B["P=1e+26|E63 MIR+FIR+submm"]["T_global"] > 1000
    v = B["P=1e+26|+NIR+optical (Gaia G)"]
    assert v["T_global"] == pytest.approx(28, abs=1.5) and v["d_3000K_pc"] > 10 * v["d_global_pc"]


# ---- E77 computation thermodynamics
def test_landauer_floor_not_beaten_and_redshift_consistency():
    d = data("E77_computation_thermodynamics.json")
    for k, v in d["A_wall_cost"].items():
        if "L1_barrier" in k: assert not v["cooling_pays"]
    for v in d["C_redshift"].values(): assert v["consistent"]


# ---- E78 heat transport
def test_heat_transport_break_even():
    b = data("E78_heat_transport_modes.json")["break_even"]
    assert b["radiator_300K_kg_per_W"] == pytest.approx(1 / (5.670374e-8 * (300**4 - 3**4)), rel=1e-12)
    assert 2000 < b["carrier_1MJkg_max_round_trip_s"] < 2400


# ---- E79 finite-distance lensing
def test_finite_distance_lens_converges_to_weak_field():
    A = data("E79_lens_link_propagation.json")["A_finite_distance_exact"]
    assert A["r=1000M"]["rows"]["y=0.01"]["ratio"] == pytest.approx(1, abs=0.01)
    assert A["r=20M"]["rows"]["y=0.1"]["ratio"] < 0.9                   # strong field lowers gain at 10 r_s
    B = data("E79_lens_link_propagation.json")["B_wave_optics"]
    for w in ["w=1", "w=10", "w=100"]:
        assert B[w]["y=0.0"]["wave"] == pytest.approx(B[w]["on_axis_formula"], rel=1e-9)


# ---- E80 shear inheritance
def test_shear_inheritance_erased_above_bbn():
    d = data("E80_shear_inheritance.json")
    assert d["A_T_bounce_detectable_below_GeV"] < 1e-3
    assert not d["A_no_inflation"]["Tb=1.2e+19 GeV"]["detectable"]
