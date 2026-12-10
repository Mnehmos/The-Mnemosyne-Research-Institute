"""Regression tests for PRS08 / VO07A (CP23): E112d closed-form counterexample, E112e saturated optimum, E112f multilayer
certificates, E113b causality diagnostic."""
import json, os, sys
import numpy as np
import pytest
import mpmath as mp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "EXPERIMENTS"))
K0 = 4 / (5 * np.log(5))
mp.mp.dps = 60


def test_E112d_closed_form_verified():
    d = D("E112d_closed_form_counterexample.json")
    assert d["verdict"] == "VERIFIED" and all(d["D_checks"].values())
    assert max(d["B_einstein_tensor_max_residual"].values()) < 1e-30
    lo = mp.mpf(d["D_interval_PRS08"]["kappa"][0].strip("[]").split(",")[0])
    assert mp.mpf("0.49507228490689804581") < lo < mp.mpf("0.49507228490689804582")


def test_E112d_recompute_kappa_interval():
    import E112d_closed_form_counterexample as E   # re-running the module re-verifies everything
    c = E.certify("0.889", "0.44", "0.087", "0.99", "0.919")
    assert c["kappa"].b < mp.mpf("0.49507228490689804582") and c["kappa"].a > mp.mpf("0.49507228490689804581")
    assert c["inner_margin"].a > 0 and c["outer_margin"].a > 0


def test_E112e_saturated_optimum_is_minimum():
    d = D("E112e_saturated_limit.json")
    assert float(d["kappa_star"]) == pytest.approx(0.4942247149877585, abs=1e-15)
    assert all(float(e) > 0 for e in d["hessian_eigenvalues"])
    assert float(d["gap_to_E104"]) > 0          # the constant-x family does not reach E104's value


def test_E112ef_certificates_reproduce():
    from E112ef_constant_compactness_layers import decode, certify
    d = D("E112ef_constant_compactness_layers.json")
    r = [r for r in d["rows"] if r["n_layers"] == 3 and r["seed"] == 3][0]
    c = decode(np.array(r["params"]), 3)
    assert c["kappa"] == pytest.approx(0.49416791114527514, abs=1e-14)
    cert = certify(c); assert cert["all_margins_positive"] and cert["kappa"][1] < 0.4942016
    b = certify(decode(np.array(r["backed_off"]["params"]), 3))
    assert b["all_margins_positive"] and b["min_shell_margin"] > 1e-4 and b["kappa"][1] < K0 - 1e-3
    assert d["summary"]["E112f_verdict"]["3"] == "improves"


def test_E113b_flags_barotropic_acausality():
    d = D("E113b_profile_causality.json")
    assert all(r["flag_non_causal_barotropic"] for r in d["rows"])
    assert d["rows"][0]["cr2_min"] > 1.5 and d["rows"][0]["cr2_max"] == pytest.approx(3.98, abs=0.01)
