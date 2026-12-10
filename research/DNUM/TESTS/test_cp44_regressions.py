"""Regression tests for CP44 (PRS43): Track A (E346–E350 + post-hoc E347 ablation/control) and Track B (E351).
Registered failures are asserted as failures; post-hoc results are tested as post hoc."""
import json, os, math, sys
import pytest
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "EXPERIMENTS"))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
EX = lambda f: os.path.exists(os.path.join(ROOT, "DATA", f))


def test_E346_prs43_numbers():
    d = D("E346_prs43_audit.json"); assert d["H44_A"] and all(abs(r["ratio"] - 1) < 0.01 for r in d["rows"])
    assert abs(d["time_average_fleet_kW"] - 511.07) < 0.1


def test_E346_recompute():
    import E346_prs43_audit as A
    assert A.main()["H44_A"]


def test_E347_registered_failure():
    d = D("E347_fuller_dynamics.json")
    assert d["E347a"] is False and d["E347b"] is False and d["H44_1"] is False
    a, b = d["runs"]; assert not b["survived_5yr"] and abs(a["lam_late_mean_deg"] - 23.55) > 3


def test_E347_ablation_identifies_eccentricity_growth():
    d = D("E347_posthoc_ablation.json"); R = {(r["level"], r["acc"]): r for r in d["runs"]}
    assert R[(0, 1.835e-4)]["survived"] and R[(1, 1.835e-4)]["survived"] and not R[(2, 1.835e-4)]["survived"]
    assert not R[(0, 5e-4)]["survived"]          # CR3BP passive equilibrium fails within 5 yr at 5e-4 (E-CP44-1)
    import numpy as np
    s = R[(0, 1.835e-4)]["series"]; t = np.array(s["t_day"]); x = np.abs(np.array(s["r_over_a"]) - 1)
    assert x[t > 1600].max() > 5 * x[(t > 100) & (t < 300)].max()      # slow growth even in CR3BP


def test_E348_oml_registered_and_closure():
    d = D("E348_bare_tether_oml.json")
    assert d["E348a"] and d["E348b"] and d["E348c"] and d["H44_2"] and d["energy_closure_max_rel"] < 1e-5
    assert d["E348a_maxI_10km"] < 10 and 3 <= d["E348b_best10"] <= 300 and 6 <= d["E348c_ratio_20_5"] <= 10


def test_E348_solver_unit():
    import E348_bare_tether_oml as M
    r = M.design((10e3, 0.05, 50e-6, "Io", 1.0))
    tot = r["P_load"] + r["P_ohm"] + r["P_hc"] + r["P_coll"]
    assert abs(r["P_mech_check"] - tot) / tot < 1e-5 and 0.3 < r["I_L"] < 1.0


def test_E349_moon_ranking():
    d = D("E349_moon_comparison.json"); assert d["E349a"] and d["E349b"] and d["H44_3"]
    m = d["rows"]; assert m["Io"]["usable_x1.0"] > 10 * m["Europa"]["usable_x1.0"] > 10 * m["Ganymede"]["usable_x1.0"]


def test_E350_fleet_bound_registered_failure():
    d = D("E350_fleet_bounds.json")
    assert d["E350a"] is False and d["E350b"] and d["E350c"] and d["H44_4"] is False and 0.1 < d["ratio_I"] < 1


@pytest.mark.skipif(not EX("E347_posthoc_control.json"), reason="control not run")
def test_E347_control_posthoc_recorded():
    d = D("E347_posthoc_control.json"); R = {(r["acc"], r["beta"]): r for r in d["runs"]}
    assert len(d["runs"]) == 16 and d["n_jobs"] == 19            # jobs 2–4 stopped unfinished (recorded)
    e = D("E347_fuller_dynamics.json")["runs"]                   # β = −3 is the unscheduled E347 model (E-CP44-3)
    assert abs(R[(1.835e-4, -3.0)]["Eel_MWh_per_t"] - e[0]["Eel_MWh_per_t"]) < 1e-6 and abs(R[(5e-4, -3.0)]["Eel_MWh_per_t"] - e[1]["Eel_MWh_per_t"]) < 1e-6
    for acc in (1.835e-4, 5e-4, 8e-4):                           # β = −1 confines all three over 5 yr (post hoc, one IC each)
        r = R[(acc, -1.0)]; assert not r["impact"] and r["t_end_day"] > 1826 and r["max_dr"] < 0.014 and 0 < r["lam_min"] and r["lam_max"] < 30
    assert R[(1.835e-4, 3.0)]["impact"] and R[(1.835e-4, 10.0)]["impact"]   # the predicted remedy direction (β > 0) fails


def test_E351_registered_verdicts():
    d = D("E351_phase_scan.json")
    assert d["E351a"] and d["E351b"] and d["E351b_Wmatch"] and d["E351c"] and d["E351d_scored"] and not d["E351d"] and d["E351e"] and d["H44_5"] is False
    assert abs(d["rows"]["CONST_M"]["W_H"]["mean"] / 725.2 - 1) < 0.1 and 0.0 < d["R_E"] < 0.375 and not (0.25 <= d["R_O"] <= 1.0)


def test_E348_posthoc_boundary():
    d = D("E348_posthoc_boundary.json"); assert d["registered"] is False
    assert 20 < d["best"]["10"]["P_per_kg"] < 30 and 25 < d["best"]["20"]["P_per_kg"] < 35   # thinner tape helps < 2.5x; E348b window still holds


@pytest.mark.skipif(not EX("E351_phase_scan.json"), reason="E351 not run")
def test_E351_consistency():
    d = D("E351_phase_scan.json")
    assert d["H44_5"] == bool(d["E351a"] and d["E351c"] and d["E351d"] and d["E351e"])
    assert abs(d["gamma_m"] + 725.2 / 3.8997e6) < 1e-12 and d["cons_rel_max"] < 2e-3


def test_E351_bitcheck():
    assert D("E351_0_check.json")["bitwise_equal"]
