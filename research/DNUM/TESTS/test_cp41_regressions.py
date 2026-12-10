"""Regression tests for CP41 (Verification Order 23 Revised): artificial gravitational engines (E306, E308–E314) and the
natural-cosmogenesis track (E302, E303 when present). Registered failures are asserted as failures."""
import json, os, math, sys
import numpy as np
import pytest
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "EXPERIMENTS"))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))


def test_E308_quadrupole_hulse_taylor_and_material_limit():
    d = D("E308_gw_engines.json")
    assert d["E308a"] and max(r["rel"] for r in d["E308a_rows"]) < 1e-8
    assert abs(d["E308b_Pdot"] / -2.40e-12 - 1) < 0.01
    assert d["E308c_max_current_W"] < 1e-20 and abs(d["E308e_slope"] - 5) < 0.25 and d["H41_4"]


def test_E309_isco_efficiency_and_penrose():
    d = D("E309_compact_extraction.json")
    assert d["E309a"] and abs(d["eta_a0"] - (1 - math.sqrt(8 / 9))) < 1e-10
    assert abs(d["rot_fraction"][-1]["frac"] - (1 - 1 / math.sqrt(2))) < 1e-12 and d["E309c"]
    assert abs(d["E309d_max"] - (math.sqrt(2) - 1) / 2) < 0.003 and d["H41_5"]


def test_E310_scaling_holds_but_accounting_threshold_registered_fail():
    d = D("E310_resonator.json")
    assert abs(d["slope_d"] + 6) < 0.3 and abs(d["slope_A"] - 2) < 0.1 and d["E310b"]
    assert d["E310a"] is False and d["H41_6"] is False and d["E310a_max_resid_rel"] < 1e-6
    assert abs(d["E310d"]["dLOD_ms_per_century"] / 2.3 - 1) < 0.3


def test_E310_coupling_formula_C4():
    G = 6.6743e-11; m, dd, A, w, Q = 1000.0, 5.0, 0.1, 1.0, 100.0
    dF = 2 * G * m * m * A / dd ** 3
    b = m * w / Q
    d = D("E310_resonator.json")
    assert abs(d["base"]["P_pred_C4"] / (dF ** 2 / (2 * b)) - 1) < 1e-9


def test_E311_shell_energy_identity_and_verdicts():
    from E311_controlled_radiation_shell import make_arm, run
    A = make_arm("i_free"); A["ncyc"] = 25
    r, _ = run(A)
    assert r["resid_rel"] < 1e-9 and r["W_load"] > 0
    d = D("E311_controlled_shell.json")
    assert d["E311a"] and d["E311b"] and d["E311c"] and d["E311d"] and d["H41_3"]
    assert d["heat_eta"] < d["heat_carnot"]
    assert d["E311e"]["P_per_kg_verdict_T2000_Sig1p6em3_R1"] < 1.0


def test_E306_constraint_closure_and_registered_failures():
    from E306_backreacting_frw_engine import run_sc
    r = run_sc(0.1, 0.1, 0)
    assert r["max_constraint"] < 1e-6 and abs(r["res_chi"]) < 1e-6 and abs(r["budget_phi_identity"]) < 1e-9
    d = D("E306_backreacting_frw.json")
    assert d["E306a"] and d["E306c"]
    assert d["E306b"] is False and d["E306e"] is False and d["E306d"] is False and d["H41_1"] is False
    ph = D("E306_posthoc_dust_control.json")
    assert all(row["rel"] < 0 for row in ph["rows"])                         # oscillation gives no surplus (post hoc)


def test_E312_gertsenshtein_and_erratum():
    from E312_gw_em_coupling import gertsenshtein, magnification
    assert abs(gertsenshtein(10, 10) / 8.26e-34 - 1) < 0.01
    assert abs(magnification(1.0) - 3 / math.sqrt(5)) < 1e-12
    d = D("E312_gw_em.json"); assert d["H41_7"] and d["erratum_E_CP41_1"]["factor"] > 1e3
    assert abs(d["lensing"]["solar_focal_distance_AU"] - 548) < 5


def test_E313_flyby_closure_and_patched_conic():
    d = D("E313_applications.json")
    assert d["E313a"] and d["patched_conic_within_5pct"] and d["H41_8"]
    assert all(f["closure_rel"] < 1e-10 and f["dE_probe"] > 0 for f in d["flybys"])


def test_E314_atlas_size_and_H41_0():
    d = D("E314_engine_atlas.json")
    assert d["n_architectures"] >= 14 and d["H41_0_stands"]
    assert all(len([f for f in d["fields"] if a.get(f)]) == 9 for a in d["atlas"])


@pytest.mark.skipif(not os.path.exists(os.path.join(ROOT, "DATA", "E302_dt_half.json")), reason="E302 not finished")
def test_E302_present_and_consistent():
    d = D("E302_dt_half.json")
    assert len(d["runs"]) == 64 and d["verdict"]["H41_9"] and d["paired_dt_half"]["mean"] < 0 and d["cons_rel_max"] < 1e-3


@pytest.mark.skipif(not os.path.exists(os.path.join(ROOT, "DATA", "E303_accepted_matched.json")), reason="E303 not finished")
def test_E303_present():
    d = D("E303_accepted_matched.json")
    assert d["verdict"]["H41_10"] is False and d["verdict"]["E303a"] is False      # registered prediction T failed
    assert all(not r["capped"] for r in d["runs"])
