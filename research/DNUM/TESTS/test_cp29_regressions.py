"""Regression tests for CP29 (PRS16 / VO12): E161 compactness audit, E162 defocusing budget, E163/E164 thick boundary and
Misner–Sharp monotonicity, E165 triggers, E166 dynamical horizons, E167 phase-transition engine, E168–E170 map.
Stored data are re-checked against closed forms or small fresh computations; registered FAILURES are asserted to stay recorded."""
import json, os, math, sys
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "EXPERIMENTS"))
G, c, hbar = 6.674e-11, 2.998e8, 1.0546e-34


def test_E161_planck_convention_and_Mcrit():
    d = D("E161_compactness_audit.json"); p = d["planck_convention"]
    rhoP = c**5 / (hbar * G**2)
    assert abs(p["rho_P"] / rhoP - 1) < 1e-3 and abs(p["rho_LQC"] / p["rho_P"] - 0.41) < 0.001     # 2.11355e96 = 0.41 rho_P
    assert abs(p["B_max_rho_P"] - 0.5 * math.log(12)) < 1e-3                                       # B_max(rho_P) = ln12 / 2
    assert abs(p["B_max_rho_LQC"] - 0.5 * math.log(12 / p["ratio"])) < 1e-6
    for rc, key in ((p["rho_P"], "M_crit_kg_rho_P"), (p["rho_LQC"], "M_crit_kg_rho_LQC")):
        rc_geo = rc * G / c**2                           # kg/m^3 -> 1/m^2
        Mgeo = math.sqrt(8 / (9 * math.pi * rc_geo))     # E156 closed form (F = 1 - x)
        assert abs(Mgeo * c**2 / G / p[key] - 1) < 1e-3
    v = d["verdict"]
    assert v["E161a"] and v["E161b"] and v["E161d"] and v["E161c"] is False and v["posthoc_E161c_plateau"] and v["posthoc_general_bound"]


def test_E161_generalised_criterion_fresh():
    from E161_compactness_audit import Phi, Mcrit_formula
    F = lambda x: 1 - x
    ph = Phi(F)
    assert abs(ph - 3 * 4**(-4 / 3)) < 1e-6            # max x^(1/3)(1-x) at x = 1/4
    assert abs(Mcrit_formula(F) - math.sqrt(8 / (9 * math.pi))) < 1e-6


def test_E162_lemma_E_and_Q():
    d = D("E162_defocusing_budget.json")
    assert d["lemma_E"]["all_satisfy"] and d["lemma_E"]["min_ratio"] >= 1.0
    assert d["lqc_ray"]["rel"] < 1e-9 and d["lqc_ray"]["Q"] > 1 and d["lqc_ray"]["R_prime_i"] < 0 < d["lqc_ray"]["R_prime_f"]
    assert d["Q_invariance"] < 1e-12
    for r in d["required_luminosity"]:
        assert r["over_planck_luminosity"] > 1e32
    # fresh Lemma E check: Vaidya ray, mass drop just below threshold must leave it trapped
    def run(m0, r0, dm, T=40.0, n=40000):
        r, v, dv = r0, 0.0, T / n
        for _ in range(n):
            m = m0 - dm * min(v / 5.0, 1.0)
            r += 0.5 * (1 - 2 * m / r) * dv; v += dv
            if r <= 1e-3: return False
            if r > 4 * m0: return True
        return False
    m0, r0 = 1.0, 1.9
    need = m0 - r0 / 2
    assert run(m0, r0, 0.7 * need) is False and run(m0, r0, 1.6) is True


def test_E163_E164_thick_boundary():
    d = D("E163_164_thick_boundary.json"); v = d["verdict"]
    assert v["E164a"] and v["E163a"] and v["E163b"] and v["E163c"] is False and v["posthoc_E163c"]
    assert all(x["ham_res_global"] < 1e-6 for x in d["posthoc_hamiltonian"])
    sols = [r for r in d["runs"] if r["outcome"] == "R-monotone solution"]
    assert len(sols) == 2 and all(r["Rw"] < 1.0 and r["DEC"] and r["deficit"] == 0 for r in sols)
    ph = d["posthoc_phantom_signed"]
    assert len(ph) == 12 and all(x["M"] < 0 and not x["DEC"] for x in ph)
    for x in ph:                                       # Corollary T inequality: deficit >= R_m/2 - M
        assert x["deficit"] >= x["R_m"] / 2 - x["M"] - 1e-6 * max(1, abs(x["M"]))


def test_E165_karlhede_and_homogeneity():
    import sympy as sp
    d = D("E165_compactness_triggers.json"); v = d["verdict"]
    assert v["E165a"] is False and v["posthoc_E165a_sign_corrected"] and v["E165b"] and v["E165c"]
    r, M = sp.symbols("r M", positive=True)
    X = sp.sympify(d["schwarzschild"]["X"], locals=dict(r=r, M=M))
    assert sp.simplify(X - 5 * sp.sqrt(3) / 4 * (r / M - 2)) == 0
    assert sp.simplify(X.subs(r, 2 * M)) == 0


def test_E166_compact_trapped_region():
    d = D("E166_dynamical_horizons.json"); v = d["verdict"]
    assert v["E166a"] and v["E166b"] and v["E166c"]
    assert abs(d["m_star"] - 3 * math.sqrt(3) / 4) < 1e-12
    assert all(x["all_escape"] for x in d["runs"]) and abs(d["slope"] / d["kappa_minus"] - 1) < 0.01
    from E166_dynamical_horizons import kappa_minus
    k, rr = kappa_minus(6.0)
    assert abs(k - d["kappa_minus"]) < 1e-6 and len(rr) == 2


def test_E167_engine_failures_preserved_and_identity():
    d = D("E167_phase_transition_engine.json"); v = d["verdict"]
    assert v["E167a"] is False and v["E167b"] and v["E167c"] is False and v["E167d"] is False
    assert v["posthoc_E167d_completed_transitions"] and v["posthoc_E167c_abs"] is False and v["n_sustained"] == 1
    errs = [b["identity_err_abs"] for r in d["runs"] for b in r.get("boundaries", [])]
    assert max(errs) < 3e-9                            # identity |H R_b| = sqrt(C - sin^2 chi_b) holds to 3e-9 in all runs
    for r in d["runs"]:
        for b in r.get("boundaries", []):
            if b.get("v_req") is not None:              # observed in every completed transition (4 trapped, 4 untrapped)
                assert (b["v_req"] > 1) == bool(b["trapped_before_bounce"])


def test_E170_map_no_complete_pathway():
    d = D("E168_170_literature_topology_map.json")
    assert d["E168"]["status"].startswith("BLOCKED")
    T = d["E170"]["table"]
    assert len(T) == 12 and all(len(r) == 10 for r in T) and d["E170"]["pathways_passing_all"] == []
    assert all(all(x in "DFUO" for x in r) for r in T)
    assert all("recalled" in t["status"] or "proved" in t["status"] for t in d["E169_theorems"])
