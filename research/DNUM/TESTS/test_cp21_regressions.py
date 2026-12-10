"""Regression tests for CP21 (Verification Order 06): E102 entropy-sink reconciliation, E103 horizon computing, E104 kappa
conjecture search, E105 collective stability, E106 networks, E107 host closure, E108 attribution, E109 inverse problem,
E110 degenerate inner horizons, E111 P02 calibration and sharpness."""
import json, os
import numpy as np
import pytest
import sympy as sp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))


def test_E102_widgets_and_reconciliation():
    d = D("E102_entropy_sink_reconciliation.json")
    A = d["A_PR06_widgets"]
    assert A["M_min_1e26_300K"] == pytest.approx(1.715e7, rel=1e-3)
    assert A["erasure_widget"]["Ndot"] == pytest.approx(4.38e42, rel=2e-3)
    assert A["deposited_mass"]["M_1Gyr_Mearth"] == pytest.approx(5.88, rel=2e-3)
    B = d["B_enclosures"]
    assert B["tolman_one_sided_at_limit"] == pytest.approx(125.0) and B["tolman_two_sided_at_limit"] == pytest.approx(142.0)
    for r in d["B_check_inward_hemisphere"]:
        assert r["direct"] == pytest.approx(r["closed"], rel=1e-12)
    k = {r["a"]: r for r in d["C_kerr"]["rows"]}
    assert k[0.0]["mean_shadow_area_over_pi"] == pytest.approx(27.0, rel=1e-6)
    assert 0.88 < k[0.998]["capacity_over_108pi"] < 0.90 and k[0.998]["mean_xi_captured"] < 0


def test_E103_optimum_temperature_and_no_baseline_win():
    d = D("E103_horizon_computing_lifecycle.json")
    assert all(r["P_best_horizon_beats_best_conventional"] == 0.0 for r in d["C_lifecycle"]["rows"])
    assert max(r["P_best_horizon_beats_best_conventional"] for r in d["C_lifecycle"]["rows_speculative_thin_longlived"]) < 0.05
    thr = d["D_optimal_temperature"]["sub_CMB_threshold_rho_eff_kg_m2"]
    assert 5e-5 < thr["fusion 0.7%"] < 2e-4


def test_E104_single_shell_and_search():
    d = D("E104_kappa_conjecture_hybrid.json")
    assert d["A_single_shell"]["claim_check"] == "0"
    assert d["B_sanity_single_shell"]["kappa"] == pytest.approx(4 / (5 * np.log(5)), rel=1e-12)
    assert d["verdict"]["best_found"] >= 1 / (2 * np.sqrt(2))       # never below the proved bound


def test_E105_collective_boundary():
    d = D("E105_collective_vs_test_particle.json")
    c = d["C_boundary"]["0.0"]
    assert 0.46 < c["x_crit"] < 0.48 and c["kappa"] > 0.77
    assert all(r["test_particle_stable"] for r in d["A_rows"])
    assert max(v["max_residual"] for v in d["A_summary"].values()) < 1e-10


def test_E106_ledgers_separate():
    d = D("E106_specialized_networks.json")
    L = d["ledgers"]
    assert set(L["C2_centralised_supermassive"]) >= {"acquired_fuel_kg", "natural_consumption_Mearth", "host_energy_J", "manufactured_Mearth"}
    assert d["comparisons"]["P_C2_escapes_less_than_C3"] > 0.9


def test_E107_closure():
    d = D("E107_host_evolution_closure.json")
    for r in d["rows"]:
        assert r["area_monotone"] and r["area_consistency"] < 1e-9
    r = [x for x in d["rows"] if x["name"].startswith("1e9 Msun, sink only (energy")][0]
    assert r["dM_Mearth"] == pytest.approx(1e26 * 1e9 * 3.15576e7 / 2.99792458e8**2 / 5.9722e24, rel=1e-9)   # CL-160-ERR: v1 gave 5.945


def test_E109_asymptotic_matching():
    d = D("E109_inheritance_inverse_problem.json")
    for n in ("S", "W", "R", "M", "X"):
        assert d["A_asymptotic"][n]["max_norm_dev"] < 1e-6
    assert d["A_asymptotic"]["comparison_E100_lowest_k"]["M"]["E109"] == pytest.approx(d["A_asymptotic"]["comparison_E100_lowest_k"]["M"]["E100"], rel=1e-3)
    f = d["B_fisher"]["S"]
    assert f["free_spectrum_only"]["rank"] < f["free_spectrum_only"]["n_params"]


def test_E110_degenerate_horizon():
    d = D("E110_degenerate_inner_horizons.json")
    assert d["B_scan"]["positive_core_and_density"] == 0
    assert 1.4 < d["C_blueshift"]["slope_inverse_f_numeric"] < 1.8


def test_E111_calibration_identities_and_sharpness():
    s = sp.symbols("s", positive=True); r2 = sp.sqrt(2)
    A = r2 / (8 * s**3); Bp = (1 - s**2) * (r2 - 4 * s) / (4 * s**3); Bm = (4 * s**3 + r2 * s**2 + 4 * s - r2) / (4 * s**3)
    C = (1 - s**2) * (-8 * s**3 + 11 * r2 * s**2 - 8 * s + r2) / (8 * s**3)
    assert sp.simplify(4 * A * C - Bp**2 - (1 - s**2) * (r2 * s - 1)**2 / (2 * s**4)) == 0
    assert sp.simplify(4 * A * C - Bm**2 - (1 - 7 * s**2 - 2 * s**4) / (2 * s**4)) == 0
    h = -8 * s**3 + 11 * r2 * s**2 - 8 * s + r2
    assert sp.simplify(h.subs(s, r2 / 4) - r2 / 8) == 0 and sp.simplify(sp.diff(h, s).subs(s, r2 / 4)) == 0
    d = D("E111_P02_calibration_and_sharpness.json")
    assert d["A_calibration"]["u_slope_at_v_eq_u"] == "1"
    for r in d["B_sharpness"]["rows"]:
        assert r["ratio_exact"] == pytest.approx(r["ratio_numeric"], abs=1e-12) and r["ratio_exact"] < 1
    assert d["B_sharpness"]["rows"][-1]["ratio_exact"] > 0.999
    assert d["B_sharpness"]["outer_shell"]["P_over_sigma"] == pytest.approx(-1.0, abs=1e-9)


def test_E104_evaluator_rejects_out_of_bounds():
    """Run 1 of E104 was invalidated by an unbounded Nelder-Mead polish: out-of-bounds parameters scored DEC-violating
    layouts as kappa < 0.354. The evaluator must reject them."""
    import sys
    sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "EXPERIMENTS"))
    import E104_kappa_conjecture_hybrid as E
    base = lambda x1, zf, S, t: [x1, zf, S] + [0.0] * (2 * E.K) + [t]
    lo, hi = E.inner_z_interval(0.2)
    assert E.evaluate(base(0.96, (0 - lo) / (hi - lo), 0.0, 0.0))[0] == pytest.approx(4 / (5 * np.log(5)), rel=1e-12)
    for p in (base(0.96, 1.5, 0.0, 0.0), base(0.96, 3.0, 0.0, 0.0), base(0.5, 0.5, -2.0, 1.0), base(1.2, 0.5, 0.0, 0.0)):
        assert E.evaluate(p)[0] == 10.0


def test_E112_shell_tower_theorem():
    a, b = sp.symbols("a b", positive=True)
    P = (1 + b**2) / (2 * b) - (1 + a**2) / (2 * a); sig = 2 * (a - b)
    assert sp.simplify(P - sig + (a - b) * (5 * a * b - 1) / (2 * a * b)) == 0      # DEC iff ab >= 1/5
    x = np.linspace(1 + 1e-9, 5, 20001); k0 = 4 / (5 * np.log(5))
    assert np.all(1.2 * (x - 1) / np.sqrt(5 * x) - k0 * np.log(x) >= -1e-12)        # saturated step at R >= 6/5
    d = D("E112_kappa_shell_towers.json")
    assert d["D_random"]["violations"] == 0 and d["D_random"]["min_kappa_minus_kappa0"] > -1e-12
    assert all(v["minus_kappa0"] > -1e-12 for v in d["E_guarded_optimum"].values())
