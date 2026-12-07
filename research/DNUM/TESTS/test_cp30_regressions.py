"""Regression tests for CP30 (PRS17 / VO13): E171 causal-front correction, E172 distributed transitions, E173 well-posedness gate,
E174 defocusing audit, E175/E176 cosmological parents and inheritance, E177 phantom recheck, E178–E180 audits.
NOTE: TESTS/test_cp29_regressions.py::test_E167_* still checks the STORED CP29 data, including the relation "v_req > 1 iff trapped"
under the CP29 formula; that claim is WITHDRAWN by E171 (CL-201-ERR). The historical test is left unchanged by policy."""
import json, os, math, sys
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "EXPERIMENTS"))


def test_E171_corrected_speeds_and_withdrawal():
    d = D("E171_causal_front_correction.json"); v = d["verdict"]
    assert v["E171a"] and v["E171b"] and v["E171c"] and v["E171d_withdraw_CP29_claim"]
    got = {(c["label"], b["chi_b"]): b["v_req_corrected"] for c in d["cases"] for b in c["boundaries"]}
    for key, ref in ((("sustained expansion", 0.8), 0.911), (("sustained expansion", 1.3), 1.481),
                     (("recollapsing model", 0.8), 0.848), (("recollapsing model", 1.3), 1.378)):
        assert abs(got[key] / ref - 1) < 2e-3
    # window dependence: with 0.99v -> 0.01v every boundary is subluminal
    assert all(b["sensitivity"]["0.99->0.01"] < 1 for c in d["cases"] for b in c["boundaries"])


def test_E171_fresh_conformal_integral():
    from E171_causal_front_correction import collapse, dchi
    md, s, T, tb = collapse(0.3, 0.3**2 / 20, 5.0 / 0.09)
    q, eta = dchi(s, T[0.9], T[0.1])
    assert abs(0.8 / q - 0.9112) < 1e-3 and abs(q / eta - 1) < 1e-8


def test_E172_local_trigger_and_causality():
    d = D("E172_distributed_transitions.json"); v = d["verdict"]
    assert v["E172a"] and v["E172b"] is False and v["E172c"] is False and v["E172d"] is None      # registered failures kept
    assert v["posthoc_E172b_V_ge_3"] and v["posthoc_E172c_leak_decreases_with_dx"]
    leak = d["posthoc_causality_convergence"]
    assert leak[-1]["ratio"] < 1e-6
    assert d["principal_symbol"] == "-k_t**2 + k_x**2"


def test_E173_soundspeed_and_prop_H():
    d = D("E173_wellposedness_gate.json"); v = d["verdict"]
    assert all(v[k] for k in ("E173a", "E173b", "E173c", "E173d", "E173e"))
    assert d["e167_trajectory"]["frac_ok"] == 0.0
    # fresh: tied spin dust c_s^2 sign structure
    A, al = 1.0, 0.3
    for n in (0.1, 1.0, 1.6):
        cs2 = -2 * al * n / (A - 2 * al * n)
        assert (cs2 < 0) if n < A / (2 * al) else (cs2 > 1)
    assert abs(-2 * al * (A / al) / (A - 2 * al * (A / al)) - 2) < 1e-12


def test_E174_kinematic_bound_and_window():
    d = D("E174_defocusing_audit.json"); v = d["verdict"]
    assert v["E174a"] and v["E174b"] and v["E174c"] is False and v["posthoc_E174c_trapped_start"] and v["E174d"]
    r = d["lqc_ray"]; assert r["dm"] >= r["bound"] and abs(r["C_f"] - 1) < 1e-8
    cf = d["closed_frw_posthoc"]; assert cf["start"]["C"] > 1 and cf["untrapped_at"]["theta_minus"] > 0 and cf["theta_plus_negative_throughout"]
    for row in d["fraction_table"]:
        assert abs(row["min_fractional_loss"] - (1 - 1 / row["C_i"])) < 1e-15


def test_E175_E176():
    d = D("E175_176_cosmological_parent.json"); v = d["verdict"]
    assert v["E175a"] and v["E175c"] and v["posthoc_E175b_after_turnaround"] is False and v["posthoc2_E175b_after_central_crunch"]
    assert v["E176a"] and v["E176b"]
    # Lemma W_c closed form
    Hi, He, k, dM = 1.0, 0.5, 0.1, 1.0
    Rs = (2 * dM / (Hi**2 + k**2 - He**2))**(1 / 3)
    bo = lambda R: (2 * dM + (He**2 - Hi**2 - k**2) * R**3) / (2 * k * R**2)
    assert abs(bo(Rs)) < 1e-12 and bo(1.01 * Rs) < 0 < bo(0.99 * Rs)
    iso = {b["chi_b"]: b for b in d["e176_e167"]["boundaries"]}
    assert iso[0.8]["efolds_after_bounce_at_t_iso"] == 0.0 and iso[0.05]["efolds_after_bounce_at_t_iso"] > 0


def test_E177_phantom_constraints():
    d = D("E177_phantom_recheck.json")
    assert d["verdict"]["E177a"] and d["verdict"]["E177b"] and len(d["phantom"]) == 12
    assert all(r["M_recomputed"] < 0 for r in d["phantom"])


def test_E178_180_audits():
    d = D("E178_180_audits.json"); v = d["verdict"]
    assert v["E178a"] and v["E179a"] and v["E180a"]
    assert "WITHDRAWN" in d["E178"]["routes"]["d_CP29"]
    assert sum(d["E180"]["counts"].values()) == v["n_rows"] == len(d["E180"]["rows"])
    assert all(1 <= r["category"] <= 7 for r in d["E180"]["rows"])
    assert "%" not in json.dumps(d["E180"])
