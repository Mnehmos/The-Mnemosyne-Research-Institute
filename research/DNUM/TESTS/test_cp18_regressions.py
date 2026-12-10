"""Regression tests for CP18: E83 proof of CL-127, E84 matched-throughput audit, E85 industrial network optimizer."""
import json, os
import numpy as np
import pytest
import sympy as sp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
d83 = json.load(open(os.path.join(ROOT, "DATA", "E83_CL127_proof_attempt.json")))
d84 = json.load(open(os.path.join(ROOT, "DATA", "E84_matched_throughput_audit.json")))
d85 = json.load(open(os.path.join(ROOT, "DATA", "E85_industrial_network_optimizer.json")))
c, G, MJ, Msun = 2.99792458e8, 6.67430e-11, 1.89813e27, 1.98892e30
K = np.sqrt(2) / 4


def bprime(x):
    s = np.sqrt(1 - x)
    return 1 + 1 / s**2 - (3 * np.sqrt(2) / 2) / s - (np.sqrt(2) / 8) * x / s**3


def margin(x, z, u, v):
    """dPhi/ds - L for Phi = -K z/sqrt(1-x) + b(x); must be >= 0 for every DEC state."""
    s = np.sqrt(1 - x)
    xp = u - x
    zp = 2 * v - (u + z) * (x + z) / (2 * (1 - x))
    dPhi = (-K * z / (2 * s**3) + bprime(x)) * xp - K / s * zp
    L = (u + z) / (1 - x) - 2 * np.sqrt(2) * u / s
    return dPhi - L


def test_structure_equations_symbolic():
    assert d83["A_structure"]["xprime_residual"] == "0" and d83["A_structure"]["zprime_residual"] == "0"


def test_certificate_discriminants_rederived_independently():
    x, t, s = sp.symbols("x t s", positive=True)
    k = sp.sqrt(2) / 4
    S = sp.sqrt(1 - x)
    bp = 1 + 1 / (1 - x) - (3 * sp.sqrt(2) / 2) / S - (sp.sqrt(2) / 8) * x / S**3
    for sign, target in [(+1, s**2 * (1 - s**2) * (sp.sqrt(2) * s - 1)**2 / (2 * s**6)),
                         (-1, s**2 * (1 - 7 * s**2 - 2 * s**4) / (2 * s**6))]:
        z, u = sign * t, t
        expr = (-k * z / (2 * S**3) + bp) * (u - x) - k / S * (2 * u - (u + z) * (x + z) / (2 * (1 - x))) \
            - ((u + z) / (1 - x) - 2 * sp.sqrt(2) * u / S)
        P = sp.Poly(sp.expand(expr), t)
        A, B, C = [P.coeff_monomial(t**i) for i in (2, 1, 0)]
        disc = sp.simplify((4 * A * C - B**2).subs(x, 1 - s**2))
        assert sp.simplify(disc - target) == 0
        assert sp.simplify(A.subs(x, 1 - s**2) - k / (2 * s**3)) == 0
    assert d83["D_affine_calibration"]["feasible_k"] == ["0.35"]


def test_certificate_margin_nonnegative_on_DEC_states_and_vacuum_condition():
    rng = np.random.default_rng(18)
    n = 400_000
    x = 1 - 10**rng.uniform(-6, 0, n)
    u = 10**rng.uniform(-4, 3, n)
    z = u * rng.uniform(-1, 1, n)
    v = u * rng.uniform(-1, 1, n)
    m = margin(x, z, u, v)
    assert m.min() >= -1e-9 * (1 + np.abs(u).max())
    xs = np.linspace(1e-6, 1 - 1e-9, 20001)
    assert bprime(xs).max() < 0                                   # vacuum (u = z = 0): -x b' >= 0
    assert margin(0.5, 0.5, 0.5, 0.5) == pytest.approx(0.0, abs=1e-12)   # stiff equality state
    assert bprime(0.5) == pytest.approx(-0.25, abs=1e-12)
    h = d83["H_checks"]
    assert h["violations"] == 0 and h["vacuum_thin_shells_max_J_minus_db"] <= 0


def test_targeted_layers_do_not_violate_and_HJB_artifact_recorded():
    for r in d83["F_tension_layer_exit"]:
        assert r["ratio"] < 1 and r["excess"] < 0
    assert d83["E_fast_layer"]["gain_threshold_x"] == pytest.approx(7 / 8)
    assert d83["G_HJB"]["control_test_coef7_xmax0p9"] == 0.0
    assert "artifact" in d83["verdict"]


def test_PR03_widget():
    M = c**2 * 1.0 * np.log(1e10) / (2 * np.sqrt(2) * G)
    assert M == pytest.approx(1.096e28, rel=1e-3)
    assert M / MJ == pytest.approx(5.776, rel=1e-3) and M / Msun == pytest.approx(0.005513, rel=1e-3)
    assert 2 * 1e10 * 1.0 / c / 3600 == pytest.approx(0.01853, rel=1e-3)


def test_E84_matched_throughput_does_not_survive_full_accounting():
    assert d84["material_limit"]["D_max_for_T_loc"]["300K"] == pytest.approx(300 / 2.7255, rel=1e-9)
    rows = [r for r in d84["aperture_comparison"]["rows"] if r["feasible"] and r["D"] > 1]
    assert all(r["mass_ratio_deep_over_sheet"] > 1e11 for r in rows)
    w = d84["PR03_widget_D1e3"]
    assert (w["hardware"], w["local_power"], w["escaping"], w["delay"]) == (1e3, 1e3, 1e-3, 1e3)


def test_E85_optimizer_ordering_and_no_deep_fuel_benefit():
    assert d85["n_designs"] == 5184 and d85["n_pareto"] > 0
    best = {k.split("/")[0]: min(v["best"]["fuel_kg_yr"] for kk, v in d85["summary"].items() if kk.startswith(k.split("/")[0]))
            for k in d85["summary"]}
    assert best["spin"] < best["accretion"] < best["stellar"] < best["fusion"]
    pt = d85["deep_computing"]["pareto_trades"]
    assert pt["max_fuel_saving"] < 1e-6 and pt["min_aperture_mass_kg"] > 1e39
