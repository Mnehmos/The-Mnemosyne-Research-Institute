"""Regression tests for CP36 (PRS23 / Collective Directive CP36): E243 ring formula and half-filling bound, E244 QGC11 reward
reconstruction, E245 finite geometric coupling, E246 wobble recoil, E247 REKINK, E248 3D critical radius, E249 junction,
E250 qualification. Registered failures asserted as failures."""
import json, os, math, sys
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "EXPERIMENTS"))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))


def Eb(l, m): return 0.0 if m in (0, l) else -2 * math.sin(math.pi * m / l) / math.sin(math.pi / l)


def test_E243_ring_formula_small_ed():
    import itertools
    for N, m in ((5, 2), (6, 3), (7, 3), (8, 4)):
        occ = list(itertools.combinations(range(N), m)); oi = {o: i for i, o in enumerate(occ)}; H = np.zeros((len(occ), len(occ)))
        for o in occ:
            so = set(o)
            for i in range(N):
                for a, b in ((i, (i + 1) % N), ((i + 1) % N, i)):
                    if a in so and b not in so: H[oi[tuple(sorted((so - {a}) | {b}))], oi[o]] -= 1
        assert abs(np.linalg.eigvalsh(H)[0] - Eb(N, m)) < 1e-12


def test_E243_bound_and_verdicts():
    v = D("E243_244_ring_theorem_qgc11_audit.json")["verdict"]
    assert v["E243a"] and v["E243b"] and v["E243c"] and v["E243d"] and v["E243e_squares_not_optimal_for_fermions"]
    worst = max(-Eb(l, m) - l / math.sqrt(2) for l in range(3, 400) for m in range(l + 1) if (l, m) != (4, 2))
    assert worst < -0.07 and abs(-Eb(4, 2) - 4 / math.sqrt(2)) < 1e-14
    for N, (c, s) in {8: (-5.226, -5.657), 100: (-63.672, -70.711)}.items():
        assert round(Eb(N, N // 2), 3) == c and round(-N / math.sqrt(2), 3) == s


def test_E244_reconstruction():
    d = D("E243_244_ring_theorem_qgc11_audit.json")["E244"]
    assert abs(d["beta"] - 10.0) < 0.01 and abs(d["eps_component"] + 0.2429) < 1e-3
    assert all(abs(x) < 1e-4 for x in d["deviations"].values())
    assert abs(d["predictions"]["m1_unbiased"] - 1 / 7) < 1e-12        # pure labeled counting (60:10)


def test_E245_finite_coupling():
    d = D("E245_finite_coupling_half_filling.json"); v = d["verdict"]
    assert v["E245a"] and v["E245c"] and v["E245b"] is False and v["E245b_N16"] is False
    t = d["tstar"]; assert t["8"] < t["12"] < t["16"] and t["12"] / t["8"] > 1.5
    import E245_finite_coupling_half_filling as E
    o, S, H = E.orbit_model(8, 4); assert len(o) == 19
    assert abs(E.orbit_ground(o, S, H, 1.0)["E0"] + 37.69862834773514) < 1e-9


def test_E246_wobble_recoil():
    d = D("E246_wobble_recoil.json"); v = d["verdict"]
    assert v["E246a"] is False and v["E246b"]                        # registered 0.5 threshold missed at A = 2 (η = +0.3); balance holds
    assert all(r["drift_toward_heavy"] > 0 for r in d["runs"])        # all 12 runs drift toward the heavy vacuum
    assert abs(d["omega_shape"] - 1.2187) < 1e-3


def test_E247_rekink_removes_selection():
    d = D("E247_rekink_ensemble.json"); v = d["verdict"]
    assert v["E247a"] and v["E247b"] and v["E247c_excitations_drive"] and not v["E247c_not_necessary"]
    assert d["delta_fL"] < 0.0 and d["failed_designs"]["ratio_0p5"][0] > 0.1


def test_E248_critical_radius():
    d = D("E248_critical_radius_3d.json"); v = d["verdict"]
    assert v["E248a"] and v["E248b"]
    for r in d["E248a"]: assert abs(r["R_num"] / r["R_thin"] - 1) < 1e-3


def test_E249_junction_closed_form():
    d = D("E249_israel_junction_backreaction.json"); v = d["verdict"]
    assert v["E249a"] and v["E249b"] and d["newton_agrees"]
    for r in d["table"]: assert abs(r["R_over_Rflat"] - 1 / (1 + 0.75 * r["g"])) < 1e-12


def test_E250_qualification():
    d = D("E250_qualification.json"); v = d["verdict"]
    assert v["E250a"] and v["E250b"] and d["potentially_original"] == 10
