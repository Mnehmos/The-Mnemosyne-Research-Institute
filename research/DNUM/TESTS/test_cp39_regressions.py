"""Regression tests for CP39 (PRS30 / Verification Order 21): graph canonicaliser, E283 torus bounds, E284 dynamical fragmentation,
E285 matter-geometry, E286–E287 locality, E288 independent recoil reversal, E289 radiation shells, E290–E291 cycles.
Registered failures are asserted as failures."""
import json, os, math, sys
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "EXPERIMENTS"))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))


def test_canonicaliser_class_counts_and_aut():
    from graph_tools_cp39 import canon, switch_children, prism, torus
    from collections import deque
    def classes(n, E):
        c0 = canon(n, E); reps = {c0: frozenset(E)}; q = deque([c0])
        while q:
            c = q.popleft()
            for ch in switch_children(reps[c]):
                cc = canon(n, ch)
                if cc not in reps: reps[cc] = ch; q.append(cc)
        return reps
    assert len(classes(*prism(4))) == 6 and len(classes(*prism(5))) == 21     # all cubic graphs on 8, 10 vertices (recalled)
    assert len(classes(*torus((3, 3)))) == 16                                 # all 4-regular graphs on 9 vertices (recalled)
    n, E = prism(4); assert canon(n, E, with_aut=True)[1] == 48                 # |Aut(Q3)| = 48
    n, E = torus((3, 3)); assert canon(n, E, with_aut=True)[1] == 72            # |Aut(K3 □ K3)| = 2·3!·3! = 72


def test_E283_bounds_and_construction():
    from E283_torus_bounds import slab_construction, min_cut_exhaustive
    assert min_cut_exhaustive((4, 4), [8])[2][8] == 8
    for dims in ((6, 6), (4, 4, 4)): assert slab_construction(dims)["ok"]
    d = D("E283_torus_bounds.json"); assert d["E283b"] and d["E283a"]
    assert d["E283a_exhaustive"]["3x3x3"]["min_bisection"]["13"] == 26
    ts = [r["t_star"] for r in d["E283d"] if len(r["dims"]) == 2]
    assert all(ts[i + 1] < ts[i] for i in range(len(ts) - 1))                 # protection time shrinks with N


def test_E284_quantum_and_markov():
    d = D("E284_dynamical_fragmentation.json")
    for r in d["runs"]:
        assert r["detailed_balance_max_logdev"] < 1e-12
        if r["k_bfs"] is not None: assert r["E284a"] and abs(r["short_slope"] - 2 * r["k_bfs"]) < 0.01
        else: assert r["n_disconnected_classes"] == 0                        # 4-regular on 9 vertices cannot disconnect
        assert not r["protection"]
    assert not d["E284a"]                                                     # registered aggregate includes the N/A 3x3 family
    m = D("E284_markov.json"); assert m["E284c"] and m["connected_runs"] == 12


def test_E285_matter_ed_and_verdict():
    from E285_matter_geometry import hcb_ed, Em
    for l, k in ((6, 3), (7, 2), (8, 4)):
        assert abs(hcb_ed(l, k, 0.0) - Em("HCB-P", l, k)) < 1e-10
        assert abs(hcb_ed(l, k, math.pi) - Em("HCB-pi", l, k)) < 1e-10
    d = D("E285_matter_geometry.json"); assert d["E285a"] and d["ED_check_maxdev"] < 1e-10 and not d["H39_2"]
    v = d["E285b_c"]; assert v["HCB-pi|0.1"]["P_conn_80"] > v["NONE|0.1"]["P_conn_80"] > v["HCB-P|0.1"]["P_conn_80"]
    assert all(not x["stabilised"] for x in v.values())


def test_E288_solver_and_verdicts():
    from E288_recoil_independent import relax_fine, R_of_omega
    x, p, res = relax_fine("three"); assert res < 1e-8
    R, T, a, b = R_of_omega(x, p, 2.0, "three"); assert abs(R - 1) < 1e-9
    R, T, a, b = R_of_omega(x, p, 3.0, "three"); assert abs(R + T - 1) < 1e-6
    d = D("E288_recoil_independent.json")
    assert (d["E288a"], d["E288b"], d["E288c"], d["E288d"]) == (False, False, True, True)
    assert d["n_reversed_above"] == 12 and d["n_ordinary_below"] == 9 and d["n_ordinary_control"] == 8
    for r in d["runs"]: assert abs(r["dP_window"] - r["dP_flux"]) < 0.02 * abs(r["dP_window"]) + 2e-3 or r["window_residual_energy"] > 1
    ph = D("E288_posthoc_convention.json"); assert ph["solvers_agree_2pct"]


def test_E289_shell():
    from E289_radiation_shell import roots, shell_run
    ac = 27 / 4 * math.pi / 8
    assert any(x["stable"] for x in roots(1.0, 2.0, 0.9 * ac)) and not roots(1.0, 2.0, 1.1 * ac)
    r = roots(1.0, 0.0, 10.0); assert len(r) == 1 and abs(r[0]["R"] - (10 / (8 * math.pi))**(1 / 3)) < 1e-9
    run = shell_run(1.0, 0.0, 10.0, 1.05 * r[0]["R"], tmax=20); assert run["dE_rel"] < 1e-8 and not run["escaped"]
    d = D("E289_radiation_shell.json"); assert d["E289a"] and d["E289b_flat_limit"] and not d["E289c"]["feasible"]
    assert d["E289d_nondecreasing"] and not d["E289d_any_halted"]


def test_E286_287_locality():
    from E286_287_locality import G, twisted_torus
    from graph_tools_cp39 import torus, e
    n, E = torus((6, 6)); assert G(n, E).total_E() == 0
    n, E = twisted_torus(7, 2); assert G(n, E).total_E() == 0
    n, E = torus((4, 4)); assert G(n, E).total_E() > 0
    n1, E1 = torus((5, 5)); EU = set(E1) | {e(a + 25, b + 25) for a, b in E1}; assert G(50, EU).total_E() == 0   # fragmented zero
    d = D("E286_287_locality.json")
    assert d["E287a_pass"] and not d["E287b_pass"] and d["E286b_incremental_check_maxdev"] == 0
    assert not d["E286b_pass"] and all(d["E286b"][str(s)]["min"] == 20 and d["E286b"][str(s)]["max"] == 20 for s in range(6, 13))
    assert d["E286a_uniform_pass"] and not d["E286a_exp_pass"] and d["E286a_posthoc_exp_ph_below1"]
    assert all(v == 4 for v in d["E287c_persist"].values())


def test_E290_291_cycles_and_E292():
    d = D("E290_291_cycles.json"); v = d["verdict"]
    assert not v["E290a_regulation"] and not v["E291a"]
    assert v["regulation"]["200"]["significant"] and all(v["regulation"][P]["diff"] < 0 for P in ("100", "200", "400"))
    assert d["summary"]["0"]["cons_rel_max"] > 0.01                          # STATIC control also misses 1 %: discretisation
    t = D("E292_trilemma.json"); assert t["H39_0_stands"] and not t["check_failures"]
