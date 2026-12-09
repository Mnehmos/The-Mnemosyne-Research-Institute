"""Regression tests for CP43 (PRS42 standing objective): Track A (E341–E343, post hoc E342c-PH, E343-PH/PH2) and
Track B (E344–E345). Registered failures are asserted as failures; post-hoc results are tested as post hoc."""
import json, os, math, sys
import pytest
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "EXPERIMENTS"))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
EX = lambda f: os.path.exists(os.path.join(ROOT, "DATA", f))


# ------------------------------------------------------------------ Track A
def test_E341_principal_numbers_reproduce():
    d = D("E341_prs42_audit.json")
    assert d["H43_A"] and all(abs(r["ratio"] - 1) < 0.01 for r in d["rows"])
    io = d["D4_check_Io_vs_local"]; assert abs(io["n_over_Omega"] / io["v_orb_over_v_cor"] - 1) < 1e-3


def test_E341_recompute():
    import E341_prs42_audit as A
    d = A.main(); assert d["H43_A"]


def test_tether_jacobi_identity_unit():
    """D1 holds for any instantaneous state: dC_J/dt from f2 equals −P_el."""
    import numpy as np, E342_tether_jacobi as T
    rng = np.random.default_rng(1)
    for _ in range(20):
        r = rng.uniform(1.5, 8) * T.RJ; ph = rng.uniform(0, 6.28); v = math.sqrt(T.MU / r) * rng.uniform(0.7, 1.3); g = rng.uniform(-0.3, 0.3)
        s = [r * math.cos(ph), r * math.sin(ph), v * (-math.sin(ph) + g * math.cos(ph)), v * (math.cos(ph) + g * math.sin(ph)), 0.0]
        P = T.f2(0, s, 1.0, 1.0)[4] * T.M / T.M
        ax, ay = T.f2(0, s, 1.0, 1.0)[2:4]
        dE = s[2] * ax + s[3] * ay + T.MU / r**3 * (s[0] * s[2] + s[1] * s[3])
        dL = s[0] * ay - s[1] * ax
        assert abs((dE - T.OM * dL) + P) <= 1e-9 * max(abs(P), 1e-6)


def test_E342_registered_verdicts():
    d = D("E342_tether_jacobi.json")
    assert d["E342a"] and d["E342a_rel"] < 1e-6
    assert d["E342b"] and abs(d["migration_km_day"] / 770 - 1) < 0.03
    c = d["E342c_detail"]
    assert d["E342c"] is False and d["H43_1"] is False                      # registered: F (ratio 1.000112 > 1.0001)
    assert c["q_monotone_5orbit"] and c["q_final_over_rs"] >= 0.95 and 1.0001 < c["ratio"] < 1.001
    assert c["dE_over_Eel"] < -0.4                                           # registered controller did not hold E


def test_E342c_posthoc_constant_energy_bound():
    p = D("E342_posthoc_two_sided.json")
    assert abs(p["dE_over_Eel"]) < 0.05 and p["q_final_over_rs"] >= 1.0 and abs(p["ratio_to_const_E_bound"] - 1) < 0.02
    assert p["identity_rel"] < 1e-6


def test_E343_registered():
    d = D("E343_io_sink.json")
    assert d["E343a"] and d["identity_rel_max"] < 1e-6 and d["E343b"] and d["H43_2"] and d["R_max"] <= 2
    reasons = [r["reason"] for r in d["runs"]]
    assert reasons.count("time") == 5 and reasons.count("Io_impact") >= 10


def test_E343_posthoc_trapped_D4():
    d = D("E343_posthoc_trapped.json")
    for t in d["trapped"]:
        assert abs(t["a_over_aIo_late_mean"] - 1) < 1e-3 and 10 < t["lam_rel_late_min_deg"] < t["lam_rel_late_max_deg"] < 40
        assert abs(t["D4_ratio"] - 1) < 0.01 and abs(t["P_el_late_W"] / 10427 - 1) < 0.01
    ae = d["analytic_equilibrium"]; assert abs(ae["theta_star_deg"] - 23.55) < 0.05


def test_E343_posthoc_thrust_scan_boundary():
    s = {r["acc"]: r for r in D("E343_posthoc_thrust_scan.json")["scan"]}
    assert all(s[a]["survived_2yr"] for a in (3e-5, 1e-4, 1.835e-4, 3e-4, 5e-4, 8e-4))
    assert not s[1e-3]["survived_2yr"] and not s[3e-3]["survived_2yr"] and s[3e-3]["impact"]


# ------------------------------------------------------------------ Track B
@pytest.mark.skipif(not EX("E344_friction_work.json"), reason="E344 not run")
def test_E344_bitwise_and_accounting():
    e = D("E344_friction_work.json")
    assert e["E344_0"] and e["n_bitwise"] == 160 and e["cons_rel_max"] < 2e-3
    for r in e["runs"]:
        assert abs(r["W_geo"] - (r["W_tot"] - r["W_V"])) <= 1e-9 * max(1.0, abs(r["W_tot"]))
        if r["arm"] == "CONST_A": assert r["W_H"] == 0.0
        if r["arm"] == "FRICTION_ONLY": assert abs(r["W_geo"] - r["W_H"]) <= 1e-6 * max(1.0, abs(r["W_H"]))


@pytest.mark.skipif(not EX("E345_timing_control.json"), reason="E345 not run")
def test_E345_gamma_rule_and_verdict_consistency():
    e = D("E344_friction_work.json"); f = D("E345_timing_control.json")
    fo = e["rows"]["FRICTION_ONLY"]; assert abs(f["gamma0"] + fo["W_H"]["mean"] / fo["K_int"]["mean"]) < 1e-15
    assert f["H43_3"] == bool(e["E344b"] and f["E345a"] and f["E345b"])


@pytest.mark.skipif(not os.path.isdir(os.path.join(ROOT, "DATA", "logs")), reason="logs are excluded from the archive")
def test_logs_kept():
    for n in ("E341_run1.log", "E342_run1.log", "E343_run1.log", "E342_posthoc.log", "E343_posthoc.log"):
        assert os.path.exists(os.path.join(ROOT, "DATA", "logs", n))


@pytest.mark.skipif(not EX("E345_timing_control.json"), reason="E345 not run")
def test_trackB_registered_verdicts():
    e = D("E344_friction_work.json"); f = D("E345_timing_control.json")
    assert e["E344a"] is False and e["E344b"] is False and f["E345a"] is False and f["E345b"] is False and f["H43_3"] is False
    r = e["rows"]
    assert r["FRICTION_ONLY"]["W_H"]["z"] > 50 and r["INVERTED"]["W_H"]["z"] < -40          # opposite-sign net work …
    assert r["FRICTION_ONLY"]["df_paired"]["mean"] < 0 and r["INVERTED"]["df_paired"]["mean"] < 0   # … same-sign effect
    assert f["const_minus_FO_paired"]["z"] > 3 and f["gamma0"] < 0
