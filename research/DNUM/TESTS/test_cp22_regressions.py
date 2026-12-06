"""Regression tests for Verification Order 07 (CP22): E107 v2 round-off erratum, E112b independent candidate checker,
E117 starved BZ hosts."""
import json, os, sys
import numpy as np
import pytest
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "EXPERIMENTS"))


def test_E107_v2_sink_deposit_exact():
    d = D("E107_host_evolution_closure.json"); v1 = D("E107_host_evolution_closure_v1_roundoff.json")
    exact = 1e26 * 1e9 * 3.15576e7 / 2.99792458e8**2
    sink = [r for r in d["rows"] if r["name"].startswith("1e9 Msun, sink only (energy")][0]
    assert sink["dM_kg"] == pytest.approx(exact, rel=1e-12)
    assert [r for r in v1["rows"] if r["name"].startswith("1e9 Msun, sink only (energy")][0]["dM_Mearth"] == pytest.approx(5.945, rel=1e-3)
    for r in d["rows"]:
        assert r["area_monotone"] and r["area_consistency"] < 1e-10
        if r["expected_dM_kg_first_order"] != 0 and r["eddington_ratio"] == 0:
            assert r["dM_kg"] == pytest.approx(r["expected_dM_kg_first_order"], rel=1e-10)


def test_E112b_checker_single_shell_and_rejections():
    import E112b_verify_E104_candidates as V
    import E104_kappa_conjecture_hybrid as E
    p = [24 / 25, 0.0, 0.0] + [0.0] * (2 * E.K) + [0.0]
    lo, hi = E.inner_z_interval(0.2); p[1] = (0 - lo) / (hi - lo)
    r = V.check(p, "free", E.evaluate(p)[0])
    assert r["kappa_independent"] == pytest.approx(V.K0, rel=1e-12) and not r["counterexample"]
    bad = list(p); bad[1] = 1.5                      # out-of-bounds inner shell (run-1 failure class)
    rb = V.check(bad, "free", 0.3)
    assert not rb["counterexample"] and rb["inner_shell"]["dec_margin"] < 0


def test_E117_rejection_tests():
    d = D("E117_starved_bz_hosts.json")
    assert not any(d["rejection_tests"].values())
    assert d["R1_flux_supply"]["margin_orders"] > 6
    w = 0.9 / (2 * (1 + np.sqrt(1 - 0.81)))
    r = [x for x in d["rows"] if x["a"] == 0.9 and x["k"] == 0.044 and x["phi_MAD"] == 40.0][0]
    assert r["eta_MAD"] == pytest.approx(0.044 / (4 * np.pi) * 1600 * w**2 * (1 + 1.38 * w**2 - 9.2 * w**4), rel=1e-12)


def test_E104_run3_tension_family_no_chatter():
    """Run 2 stalled: the hard clamp v <= 0 for z > 0 chattered across z = 0. Run 3 uses the Filippov sliding value."""
    import time
    import E104_kappa_conjecture_hybrid as E
    rng = np.random.default_rng(5); t = time.time(); E.UNRESOLVED[0] = 0
    for _ in range(40):
        E.evaluate([rng.uniform(a, b) for a, b in E.bounds()], "tension")
    assert time.time() - t < 30 and E.UNRESOLVED[0] == 0


def test_E112_kappa_conjecture_counterexample():
    """CL-166: a strict-interior DEC configuration with kappa < 4/(5 ln 5), checked at the metric level (E112c)."""
    import E104_kappa_conjecture_hybrid as E
    import E112b_verify_E104_candidates as V
    d = D("E112c_einstein_tensor_check.json")
    cert = [r for r in d["rows"] if str(r["seed"]).startswith("3-certificate")][0]
    k, det = E.evaluate(cert["params"], "free", rtol=1e-12, detail=True)
    assert k == pytest.approx(0.494524, abs=2e-6) and k < V.K0 - 2e-3
    r = V.check(cert["params"], "free", k, det["x_plus"])
    assert r["counterexample"] and r["inner_shell"]["dec_margin"] > 1e-3 and r["outer_shell"]["dec_margin"] > 1e-4
    assert min(r["envelope_pointwise"]["u_minus_absz"], r["envelope_pointwise"]["u_minus_absv"]) > 3e-4
    assert max(cert["agreement_rel"].values()) < 1e-5 and cert["kappa"] == pytest.approx(k, rel=1e-9)
    assert cert["dec_envelope"]["min_rho_minus_abs_pr"] > 0 and cert["dec_envelope"]["min_rho_minus_abs_pt"] > 0
    assert all(s["dec_margin_rel"] > 1e-3 for s in cert["shells"].values())
