"""Regression tests for CP20 (Verification Order 05): E93 Israel junction certificate, E94 shell towers (kappa_DEC), E95 stability
classes, E96 strength-limited structures, E97 replacement-adjusted lifecycle, E98 host-mass entropy sinks, E99 horizon channels,
E100 transfer operators, E101 parent-child geometry."""
import json, os
import numpy as np
import pytest
import sympy as sp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))


def test_E93_israel_jump_identity_independent():
    # independent sympy rederivation: J - Delta x - (sqrt2/2)(s_hat - P_hat) == 0 identically
    a, c_, zm, zp = sp.symbols("a c zm zp", positive=True)       # a = q-, c = q+
    k = sp.sqrt(2) / 4
    b = lambda q: (1 - q**2) - 2 * sp.log(q) + 3 * sp.sqrt(2) * q - sp.sqrt(2) * (1 + q**2) / (4 * q) - 5 * sp.sqrt(2) / 2
    Phi = lambda q, z: -k * z / q + b(q)
    s_hat = 2 * (a - c_); P_hat = (1 + c_**2 + zp) / (2 * c_) - (1 + a**2 + zm) / (2 * a)
    J = Phi(c_, zp) - Phi(a, zm) - (2 * sp.log(a / c_) - 4 * sp.sqrt(2) * (a - c_))
    expr = sp.expand_log(J - ((a**2 - c_**2) + 2 * k * (s_hat - P_hat)), force=True)
    assert sp.simplify(expr) == 0
    d = D("E93_israel_junction_certificate.json")
    assert d["A_symbolic"]["J_minus_claim"] == "0" and d["A_symbolic"]["F_prime"] == "1"
    assert d["B_numerical"]["violations"] == 0


def test_E94_single_shell_kappa_and_towers():
    d = D("E94_kappa_shell_towers.json")
    assert d["A_single_shell"]["kappa_at_Dmax"] == pytest.approx(0.8 / np.log(5))
    v = d["verdict"]
    assert v["proved_lower"] < v["best_shell_or_tower"] <= 0.4971 < v["previous_best_smooth"]
    assert all(r["dec_max"] is None or r["dec_max"] <= 1e-9 for r in d["B_towers"])


def test_E95_turning_point_and_mode_count():
    d = D("E95_stability_restricted_classes.json")
    rows = {r["rho_c"]: r for r in d["A2_sturm_count"]["rows"]}
    assert rows[3.0]["unstable_modes"] == 0 and rows[3.05]["unstable_modes"] == 1 and rows[3.7]["unstable_modes"] == 1
    assert rows[1000001.0]["unstable_modes"] == 4
    A = {r["rho_c"]: r for r in d["A_stiff_zero_mode"]["rows"]}
    assert A[3.0]["dM"] > 0 > A[3.05]["dM"]          # turning point between 3.00 and 3.05 = E88's p_c 2.02 + 1


def test_E95_shell_causal_stability_and_cluster():
    d = D("E95_stability_restricted_classes.json")
    lim = d["B_thin_shell"]["causal_stable_DEC_limit"]
    assert 0.83 < lim["x"] < 0.86 and lim["kappa"] > 0.4971
    assert all(abs(r["V1_check"]) < 1e-10 for r in d["B_thin_shell"]["rows"])
    assert "3*C - 2" in d["C_einstein_cluster"]["V2_at_circular"]


def test_E96_PR05_envelope_and_transit():
    d = D("E96_strength_limited_structures.json")
    A = d["A_PR05_envelope"]
    assert A["Rout_exponent"] == "1/(2*epsilon)" and A["widget"]["C_max"] == pytest.approx(0.0384615, rel=1e-5)
    assert A["widget"]["wall_shell_ratio"] <= 0.01 / 2 + 1e-12
    assert all(r["holds"] for r in d["D_transit_family"]["rows"])


def test_E97_totals_and_durability():
    d = D("E97_replacement_adjusted_lifecycle.json")
    for lab in ("correlated", "independent"):
        s = d[lab]["summary_Mearth"]
        assert s["hybrid_spin"]["total"]["p50"] < s["fusion"]["total"]["p50"] < s["spin"]["total"]["p50"]
        assert s["fusion"]["P_durability_beats_conversion"] < 0.5 < s["hybrid_spin"]["P_durability_beats_conversion"]
        assert max(d[lab]["P_lowest_total"], key=d[lab]["P_lowest_total"].get) == "hybrid_spin"
    assert d["PR05_widget"]["net_Mearth"] == pytest.approx(83.72, rel=1e-3)


def test_E98_enclosure_bound_scaling():
    d = D("E98_host_mass_entropy_sinks.json")
    T = d["C_enclosure_bound"]["T_required_K"]
    assert T["1e+09"] / T["1e+11"] == pytest.approx(10.0, rel=1e-9)        # T ∝ M^-1/2
    assert 1.7e7 < d["D_thresholds_Msun_full_hiding"]["T=300"] < 1.9e7
    cap = {r["r_over_rg"]: r for r in d["B_capture_raytrace"]}
    assert cap[3]["static"] == pytest.approx(0.5, abs=5e-3) and cap[6]["static"] == pytest.approx(cap[6]["analytic_static"], abs=5e-3)
    assert cap[6]["orbiting"] < cap[6]["static"]


def test_E99_horizon_floor_and_depth():
    d = D("E99_horizon_channels_computing.json")
    r = [x for x in d["B_horizon_channel"]["rows"] if x["M_Msun"] == 1e9 and x["T_inf_K"] == 1.0][0]
    assert r["P_sink_max_W"] == pytest.approx(108 * np.pi * 5.670374419e-8 * (6.67430e-11 * 1e9 * 1.98892e30 / 2.99792458e8**2)**2, rel=1e-9)
    assert d["D_depth_limits"]["static_shell"][-1]["D_static_max"] == pytest.approx(np.sqrt(5))


def test_E100_symplectic_and_degeneracy():
    d = D("E100_transfer_operators_identifiability.json")
    for n, v in d["A_transfer"].items():
        assert v["max_det_dev"] < 1e-6 and v["max_norm_dev"] < 1e-5
    for k, v in d["B_degeneracy"]["rows"].items():
        assert v["max_spectrum_mismatch"] < 1e-8      # absolute; outputs reach ~3e7 in model M


def test_E101_nec_criterion_and_fmm():
    d = D("E101_parent_child_geometry.json")
    assert "Derivative(m(r), (r, 2))" in d["A_einstein"]["G_thth"]
    assert any("M**(1/3)*l**(2/3)" in s for s in d["B_FMM"]["r0_solutions"])
    row = [r for r in d["C_hayward"]["rows"] if r["l_m"] == 1.0 and r["M_Msun"] == 10.0][0]
    assert row["kappa_minus_per_m"] == pytest.approx(1.0, rel=1e-3)
