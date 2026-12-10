"""Regression tests for CP24 (PRS09; VO07 E119/E120 part 1)."""
import json, os, sys
import numpy as np
import pytest
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "EXPERIMENTS"))


def test_E119_matter_bounce_spectrum_and_verdicts():
    d = D("E119_bounce_backreaction.json"); A = d["A_energy_backreaction"]
    assert A["M"]["low_k_slope"] == pytest.approx(-6.0, abs=0.05)               # scale-invariant matter bounce
    assert A["M"]["W_min_for_R_below_0p01"] < 10 and d["R1_verdict"]["M"] == "pass"
    assert d["R2_verdict"]["M"].startswith("flag") and d["B_shear"]["M"]["growth_over_E109_window"] == pytest.approx(2000**2, rel=1e-3)
    for n in "SW":                                                               # late-time takeover exactly t^(2/3)
        assert A[n]["late_time_power"] == pytest.approx(2 / 3, abs=1e-6) and d["R1_verdict"][n] == "fail"


def test_E119_amplification_isotropy_exclusion():
    D_ = D("E119_bounce_backreaction.json")["D_amplification_vs_isotropy"]
    p, nu2, sh = map(np.array, (D_["p"], D_["two_nu_in"], D_["shear_exponent"]))
    assert nu2[sh <= 1e-12].max() <= 1 and nu2[np.argmin(abs(p - 2 / 3))] == pytest.approx(3, abs=0.2)


def test_E120_bounce_returns_to_a0_and_ode_agrees():
    d = D("E120_effective_bounce_collapse.json")
    assert all(r["C1_bounce"] and not r["C2_growth"] for r in d["rows"])
    assert all(abs(r["a_max_after_bounce_over_a0"] - 1) < 1e-12 for r in d["rows"])
    chk = d["ode_cross_check"]["ode_check"]
    assert chk["a_min_ode_over_root"] == pytest.approx(1, abs=1e-8) and chk["t_bounce_ode_over_quad"] == pytest.approx(1, abs=1e-8)
    assert [c["next_a_max_over_a0"] for c in d["radiation_conversion"]] == pytest.approx([1.0, 0.99, 0.9, 0.5], abs=1e-9)
    assert d["verdict"]["overall"].startswith("REJECTED")


def test_E120_recompute_one_case():
    from E120_effective_bounce_collapse import run
    r = run(10.0, 5.0, 1e70)
    assert r["a_min_over_a0"] == pytest.approx(5.283263247901021e-19, rel=1e-9) and r["cycle_period_s"] == pytest.approx(0.00346, rel=1e-2)
