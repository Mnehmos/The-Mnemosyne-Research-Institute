"""Regression tests for CP32 (PRS19 / VO15): E193 E187 audit, E194 exact extremality, E195 exact survival atlas, E196
near-extremal evaporation, E197 spinor amplification, E198 geometric bounces, E199 vacuum transitions, E200 causal classes,
E201–E203 Hawking populations, E204 matrix. Registered failures are asserted as failures (kept)."""
import json, os, math, sys
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "EXPERIMENTS"))


def test_E193_identity_and_reclassification():
    d = D("E193_196_exact_extremality.json"); v = d["verdict"]
    assert v["E193a"] and v["E193b"] and v["E193d"] is False and v["posthoc_E193d_discrete"]
    # fresh: the identity for arbitrary dt
    hbar, c, G = 1.0546e-34, 2.998e8, 6.674e-11; mP = math.sqrt(hbar * c / G)
    for M, f, dt in ((1e3, 0.5, 1e-40), (1e-5, 0.3, 7.0)):
        L = f * M * c**2 / dt; Q = f * M * c**2 * dt / hbar
        assert abs(L / (c**5 / G) * Q / (f**2 * (M / mP)**2) - 1) < 1e-12
    assert 1 / 0.5 < 10          # max allowed M/m_P (= 2) below the E187 floor (10)


def test_E194_exact_extremality():
    d = D("E193_196_exact_extremality.json"); v = d["verdict"]
    assert all(v[k] for k in ("E194a", "E194b", "E194c", "E194d", "E194e"))
    import sympy as sp
    r, M, rho = sp.symbols("r M rho", positive=True)
    F = 1 - 2 * M / r + 3 * M**2 / (2 * sp.pi * rho * r**4)
    Mx = sp.sqrt(8 / (9 * sp.pi * rho))
    assert sp.simplify(F.subs({r: 3 * Mx / 2, M: Mx})) == 0 and sp.simplify(sp.diff(F, r).subs({r: 3 * Mx / 2, M: Mx})) == 0
    T = {round(math.log10(t["rho_over_rhoP"])): t for t in d["E194_M_ext_table"]}
    assert abs(T[-20]["M_ext_exact_kg"] / 115.8 - 1) < 1e-3 and abs(T[-20]["M_ext_exact_kg"] / T[-20]["M_ext_CP31_kg"] - math.sqrt(256 / 27)) < 1e-9


def test_E195_E196_semiclassical():
    d = D("E193_196_exact_extremality.json"); v = d["verdict"]
    assert v["E195a"] and v["E195b"] is False and v["posthoc_E195b_mp"] and v["E195c"] is False
    assert v["E196a"] and v["E196b"] and v["E196c"]
    w0 = d["E195_windows_exact"][0]
    assert w0["L_ok_M_max_kg"] > w0["M_ext_kg"] and w0["both_ok_M_max_over_mP"] <= 2     # window at rho_P is Planckian
    assert all(abs(ev["late_slope_eps_vs_t"] + 1) < 0.05 for ev in d["E196_evaporation"])


def test_E197_spinor():
    d = D("E197_spinor_amplification.json"); v = d["verdict"]
    assert v["E197a"] and v["E197c"] and v["E197e"] and v["E197f"] and v["E197b"] is False and v["posthoc_UV_rate_sqrt_x_minus_1"]
    from E197_spinor_amplification import growth
    assert abs(growth(1.5, [1e4], "scalar")[0] - math.sqrt(0.5)) < 1e-3          # UV-flat beyond the enthalpy zero
    assert growth(0.5, [100.0], "scalar")[0] < 1e-9
    A = {(a["channel"], round(a["gamma"], 3)): a["lnA_max"] for a in d["E197d_amplification"]}
    assert 0.5 < A[("scalar", 5.333)] < 0.6 and abs(A[("scalar", 0.1)] * math.sqrt(0.1) - A[("scalar", 30.0)] * math.sqrt(30)) < 1e-6


def test_E198_geometry():
    d = D("E198_geometric_bounces.json"); v = d["verdict"]
    assert v["E198a"] and v["E198b"] and v["E198c"] and v["E198e"] and v["E198f"] and v["E198d"] is False
    from scipy.integrate import quad
    assert abs(quad(lambda u: math.sqrt((1 - u * u) / (1 + u * u)), -1, 1)[0] - 1.4239) < 1e-3


def test_E199_transitions():
    d = D("E199_gravitating_vacuum_transitions.json"); v = d["verdict"]
    assert v["E199b"] and v["E199c"] and v["E199f"]
    assert v["E199a"] is False and v["E199d_bias"] is False and v["E199e"] is False                 # kept
    assert v["posthoc_P1_physical_within_2"] and v["posthoc_P2_bias_decreases"] is False
    for r in d["C_critical_speed"]:
        assert max(r["by_V"]["0.5"]) == 0 and np.mean(r["by_V"]["4.0"]) > 0.7 * np.mean(r["homogeneous"])


def test_E200_causal():
    d = D("E200_causal_inheritance.json"); v = d["verdict"]
    assert v["E200a"] and v["E200b"] and v["E200c"] is False
    assert d["E200d_counts"]["A"] == 0 and d["E200d_counts"]["C"] == 0
    assert all(r["cls"] in ("B", "D") for r in d["rows"] if r.get("branch") == "faster")


def test_E201_E204():
    d = D("E201_203_hawking_civilizations.json"); assert all(d["verdict"].values())
    E = {r["type"]: r for r in d["E201"]}
    assert E["III"]["M_over_mP"] > 1e5 and 8 < E["IV"]["M_over_mP"] < 9
    p = d["E202_principal"]; assert abs(p["M_tot_Msun"] - 56.45) < 0.1 and abs(p["tau_yr"] - 2665) < 2
    c2 = 2.998e8**2
    for r in d["E202_table"]:
        assert abs(r["M_tot_kg"] / (3 * r["P_W"] * r["tau_yr"] * 3.156e7 / c2) - 1) < 1e-9
    e = D("E204_publication_qualification.json"); assert all(e["verdict"].values())
    c = e["matrix"]["counts"]
    assert sum(c.values()) == len(e["matrix"]["rows"]) == 55 and c["potentially original theorem"] + c["potentially original extension"] == 9
    assert "%" not in json.dumps(e["matrix"])
