"""Regression tests for CP40 (PRS32 / Verification Order 22): E293 census, E294 reversible kernel, E295 pinned wall, E296 GR radiation
shell, E297 re-registered cycles, E298 orbit basis, E299 work extraction, E300 radiative architectures, E301 integrated protection.
Registered failures are asserted as failures."""
import json, os, math, sys
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "EXPERIMENTS"))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))


def test_E293_census_quotients_and_P1():
    from E293_formation_kinetics import quotient_or, valid, census, p_single
    assert valid(*quotient_or(8, 0, 8), True)                                 # 8×8 torus is a ground state
    assert not valid(*quotient_or(4, 0, 4), True)                             # 4-cycles around the 4×4 torus are not faces: E_loc > 0
    w_or, w_kl, nv, kl = census(30)
    assert nv[13] == 2 and nv[18] == 13 and kl[24] == 1 and kl[30] == 3
    d = D("E293_formation.json"); assert d["census_crosscheck_maxrel"] < 1e-12
    P = [d["P1"][k]["P1"] for k in ("50", "64", "100", "144")]
    assert all(P[i + 1] < P[i] for i in range(3)) and P[1] < 0.5 and d["E293a_thermo_disfavoured_64"]


def test_E296_flat_limit_tolman_and_compactness():
    from E296_gr_radiation_shell import interior, roots_membrane
    sol = interior(1.0, 0.05); r = roots_membrane(sol, 1e-3, 0.05, n=400)
    assert abs(r[0] / 6e-3 - 1) < 2e-3                                       # Laplace limit p = 2σ/R, p = 1/3
    d = D("E296_gr_radiation_shell.json")
    assert d["E296a"] and d["E296c"] and d["E296f"] and d["E296g"] and d["E296i_pass"] and d["mp_pass"] and d["H40_4"]
    assert not d["E296b"]                                                     # registered failure: upper-branch rows unbracketed
    assert abs(d["box_turning_point"]["two_m_over_R"] - 0.4926) < 1e-3
    assert abs(d["E296g_dRdt_weak"] + 0.25) < 1e-3 and d["E296f_tolman_maxdev"] < 1e-10
    assert d["E296e_membrane"]["SEC"] is False


def test_E295_pinning_fails_in_registered_range():
    d = D("E295_pinned_wall.json"); assert d["E295a"] is False and d["H40_3"] is False
    assert d["E295bcd_status"].startswith("POST HOC")


def test_E299_energy_balance_and_language():
    d = D("E299_cycle_work.json")
    assert d["E299a"] and d["E299a_balance_max"] < 1e-6 and d["E299b_conformal_pass"] and d["E299b_adiabatic_pass"]
    assert "not autonomous" in d["language"]


def test_E300_constants_and_scales():
    from E300_radiative_architectures import p_rad
    assert abs(p_rad(1e5) / 25219.1 - 1) < 1e-4
    d = D("E300_radiative_architectures.json"); assert d["checks_pass"]
    a = d["A2_orbital"]["rows"]["1 TW|1000K"]["area_two_sided_m2"]; assert abs(a / 9.7975e6 - 1) < 1e-3
