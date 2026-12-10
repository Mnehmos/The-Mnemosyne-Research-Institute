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


def test_E294_reversible_kernel_detailed_balance_and_reducibility():
    d = D("E294_reversible_kernel.json")
    assert d["E294a"] and d["E294b"] and d["H40_2"] and d["E294c"]
    assert d["E294b_irreducible_capN"] and not d["E294b_irreducible_uncapped"]   # uncapped span constraint fragments the state space
    assert d["E294d"] is False                                                     # registered failure (uniform width/ω not > 0.3)
    for fam in d["exact"]:
        for r in fam["rows"]:
            if r["kernel"] == "sym":
                assert r["db_resid_vs_boltzmann"] < 1e-12 and r["boltzmann_stationarity_resid"] < 1e-12
        g = fam["gap_ratio"]; assert g["0.5"] < g["1.0"] < g["2.0"] < 1.0          # slowing, not prevention
    tor = d["torus"]
    assert all(t["final"]["mean_d_ratio"] < 0.4 for t in tor if t["kernel"] == "uniform")
    assert all(t["final"]["mean_d_ratio"] > 0.9 for t in tor if t["kernel"] == "sym" and t["xi"] == 0.5)
    assert all(e["accepted"] == 0 for e in d["energy"])                            # E294e persistence is frozen arrest


def test_E298_orbit_basis_exact_and_no_protection():
    d = D("E298_beyond_symmetric.json")
    assert d["E298a"] and d["E298b"] and d["H40_6"] and d["E298c_protection_any"] is False
    for f in d["families"]:
        assert f["detailed_balance_maxdev"] < 1e-12 and abs(f["slope"] - f["slope_target"]) < 1e-3


def test_E297_registered_failure_and_energy_accuracy():
    d = D("E297_cycles.json"); V = d["verdict"]
    assert V["E297a"] is False and V["E297b"] is True and V["E297c_all_runs"] and V["H40_5"] is False
    S = d["summary"]; assert all(S[a]["n"] == 32 for a in S)
    assert S["C200_19"]["vs_STATIC"]["significant"] and S["C200_19"]["vs_STATIC"]["mean"] < 0
    assert sum(S[a]["vs_STATIC"]["significant"] for a in ("C200_19", "C200_13", "C100_19", "C400_19")) == 1
    c = D("E297_convergence.json"); assert c["pass_"] and all(3.5 < r < 4.5 for r in c["ratio"].values())   # 2nd-order energy


def test_E301_no_integration_geometry_slows_annealing():
    d = D("E301_integrated.json"); assert d["integration"] is False and d["H40_9"] is False
    C = d["cells"]; assert sum(c["formed"] for c in C.values()) == 0 and all(c["largest"] == 1.0 for c in C.values())
    assert min(C[k]["mean_E_per_N"] for k in C if k.startswith("G1")) > 2 * max(C[k]["mean_E_per_N"] for k in C if k.startswith("G0"))
    assert all(r["E_per_N"] >= 0 for r in d["runs"]) and len(d["runs"]) == 48


def test_E293_sampling_kinetic_verdict_and_hysteresis():
    d = D("E293_formation.json"); assert d["E293_kinetic"] is False and d["H40_1"] is False
    pt = d["pt"]; assert all(r["reached_zero"] for r in pt if r["N"] == 30)
    assert not any(r["reached_zero"] for r in pt if r["N"] in (50, 64)) and min(r["E_best"] / r["N"] for r in pt if r["N"] == 50) < 0.3
    assert not any(r["formed"] for r in d["anneal"]) and abs(d["E293_melt_T"] - 1.909) < 0.01
    for h in d["hyst"]:
        assert all(r["E_per_N"] == 0 for r in h["rows"] if r["phase"] == "heat" and r["T"] < 1.6)
        assert [r for r in h["rows"] if r["phase"] == "cool"][-1]["E_per_N"] > 0.3
