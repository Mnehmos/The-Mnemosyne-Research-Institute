"""Regression tests for CP31 (PRS18 / VO14): E181 enthalpy barrier, E182/E183 ECD matter, E184 full-history inheritance,
E185 parent shells, E186/E187 mass atlas, E188 vacuum transitions, E189/E190 civilization controls, E191 state audit,
E192 publication qualification. Registered failures are asserted as failures (kept)."""
import json, os, math, sys
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "EXPERIMENTS"))


def test_E181_enthalpy_barrier():
    d = D("E181_enthalpy_barrier.json"); v = d["verdict"]
    assert all(v[k] for k in ("E181a", "E181b", "E181c", "E181d", "E181e"))
    for c in d["crossings"]:
        assert c["diverges"] and c["sides"] == [-1.0, 1.0]          # c_s^2 -> -inf on the ordinary (h > 0) side
    # fresh: integral form keeps the sign for a bounded c_s^2
    lnn = np.linspace(0, 3, 3001); c2 = 4 * np.sin(5 * lnn)
    integ = np.concatenate([[0], np.cumsum(0.5 * (c2[1:] + c2[:-1]) * np.diff(lnn))])
    assert np.all(np.exp(integ) > 0)


def test_E182_E183():
    d = D("E182_183_einstein_cartan_dirac.json"); v = d["verdict"]
    assert all(v[k] for k in ("E182a", "E182b", "E182c", "E182d", "E182e", "E183a", "E183b"))
    from E182_183_einstein_cartan_dirac import toy_growth
    r = toy_growth(1.0, 1.0, math.sqrt(0.5), [1e-3, 0.6, 100.0])
    assert abs(r[0] / 1e-3 - 1) < 0.01 and 0.3 < r[1] < 0.4 and r[2] < 1e-9
    assert max(toy_growth(1.0, -1.0, math.sqrt(0.5), [1e-3, 0.6, 100.0])) < 1e-9     # opposite sign stable


def test_E184_full_history():
    d = D("E184_full_history_inheritance.json"); v = d["verdict"]
    assert v["E184a"] and v["E184b"] and v["E184c"] and v["E184e"] and v["E184d"] is False   # E184d failed as registered
    H = {h["label"].split(":")[0]: h for h in d["histories"]}
    assert abs(H["C"]["eta_after_bounce_total"] - (d["eta_after_bounce_at_30"] + math.pi)) < 1e-6        # closed radiation: pi
    assert abs(H["D"]["eta_after_bounce_total"] - (d["eta_after_bounce_at_30"] + 2 * math.pi)) < 0.01   # matter-dominated: ~2 pi
    assert not H["A"]["chi_reachable_from_bounce"]["0.8"] and H["F"]["chi_reachable_from_bounce"]["0.8"]


def test_E185_shells():
    d = D("E185_parent_shell_dynamics.json"); v = d["verdict"]
    assert v["E185a"] and v["E185b"] and v["E185c"] and v["E185d"]
    assert v["E185e"] is False and v["posthoc_E185e_analytic_dV"] is False and v["posthoc2_R_only_branch_conclusions"]
    Hi, Ho, k = 1.0, 1.5, 0.5     # asymptotic shell rate exceeds exterior H_o
    assert Hi**2 + ((Ho**2 - Hi**2 + k**2) / (2 * k))**2 - Ho**2 == (Ho**2 - Hi**2 - k**2)**2 / (4 * k**2)


def test_E186_E187():
    d = D("E186_187_mass_atlas.json"); v = d["verdict"]
    assert v["E186a"] and v["E186b"] is False and v["posthoc_E186b_exact_rhoP"] and v["E186c"] and v["E187a_no_controlled_window"]
    assert abs(d["reproduce_principal"]["here"] / 3.137e16 - 1) < 1e-3
    W = d["windows"]
    assert all(w["Mstar_over_Mext"] > 1 for w in W) and all(w["MQI_over_Mext"] < 1 for w in W[1:])


def test_E188_transitions():
    d = D("E188_vacuum_transitions.json"); v = d["verdict"]
    assert v["E188a_E172d"] and v["E188b"] and v["E188e"]
    assert v["E188c"] is False and v["E188d"] is False                 # registered runs invalid (NaN) — kept
    assert "posthoc_E188c_monotone" in v and "posthoc_E188d" in v
    assert d["A"]["rel_err"] < 1e-3 and d["C"]["max_rel_dev"] < 0.05


def test_E189_E190_E191():
    d = D("E189_190_civilization_succession.json"); assert all(d["verdict"].values())
    e = D("E191_unruh_state_audit.json"); v = e["verdict"]
    assert v["E191a"] and v["E191b"] and v["E191c"] and v["E191d"] and v["posthoc_crossovers_below_extremal"]
    assert "FUTURE" in e["erratum"]


def test_E192_publication():
    d = D("E192_publication_qualification.json"); v = d["verdict"]
    assert all(v.values())
    c = d["matrix"]["counts"]; rows = d["matrix"]["rows"]
    assert sum(c.values()) == len(rows) == 44 and c["potentially original theorem"] == 3 and c["potentially original extension"] == 6
    assert "%" not in json.dumps(d["matrix"])
    assert os.path.exists(os.path.join(ROOT, "MATH", "P02_standalone_statement.md"))
