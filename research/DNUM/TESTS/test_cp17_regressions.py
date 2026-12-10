"""Regression tests for CP17: E82 verification of Principal Research Checkpoint 02."""
import json, os
import numpy as np
import pytest
from scipy.optimize import brentq
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
d = json.load(open(os.path.join(ROOT, "DATA", "E82_principal_PR02_verification.json")))
c, G = 2.99792458e8, 6.67430e-11


def shell(xm, xp):
    a, b = 1 - xm, 1 - xp
    return 2 * (np.sqrt(a) - np.sqrt(b)), (1 - xp / 2) / np.sqrt(b) - (1 - xm / 2) / np.sqrt(a)


def test_exact_identity_symbolic_and_numerical():
    assert d["A_symbolic"]["identity_residual"] == "0"
    assert d["A_identity_random"]["max"] < 1e-6
    for v in d["A_identity_families"].values():
        assert v["identity_rel_err"] < 1e-6


def test_single_DEC_shell_compactness_24_25_and_nested_shells_multiply_D_by_5():
    X = brentq(lambda X: shell(0.0, X)[0] - abs(shell(0.0, X)[1]), 0.5, 0.9999)
    assert X == pytest.approx(24 / 25, rel=1e-10)
    assert 1 / np.sqrt(1 - X) == pytest.approx(5.0, rel=1e-9)
    # two widely separated DEC shells: the identity adds the jumps, D = 25
    lnD = 2 * 0.5 * np.log(1 / (1 - X))
    assert np.exp(lnD) == pytest.approx(25.0, rel=1e-9)
    assert d["B_thin_shells"]["single_shell_DEC_Xmax"] == pytest.approx(0.96, rel=1e-8)


def test_thin_layer_converges_to_israel_jump():
    tl = d["B_thin_shells"]["thin_layer_limit"]
    assert abs(tl["X=0.9 eps=0.001"]["lnD_layer"] - tl["X=0.9 eps=0.001"]["lnD_Israel"]) < 1e-3


def test_PR02_widget_and_bounds_hold_everywhere():
    M = c**2 * 1.0 / (2 * G) * np.sqrt(1e-3) * np.log(1e10)
    assert M == pytest.approx(4.903e26, rel=1e-3)
    for k in ["C_PR02_Mp_bound", "D_W_bound", "D_2Wt_over_lnD"]:
        assert d[k]["violations"] == 0 and d[k]["min"] >= 1.0 - 1e-9


def test_W_ordering_W_ge_Mp_ge_M():
    for v in d["families"].values():
        assert v["W"] >= v["Mp"] * (1 - 1e-9) >= v["M"] * (1 - 1e-9)


def test_CL127_candidate_survives_but_is_not_proved():
    assert d["C_CL127_random_and_families"]["violations"] == 0
    assert d["C_CL127_adversarial"]["max_ratio"] <= 1.0 + 1e-6
    st = d["families"]["stiff x=1/2 plateau S=10.0"]["CL127_ratio"]
    assert 0.8 < st <= 1.0 + 1e-6                     # approached by the stiff steady state


def test_causal_table_and_signal_time_correction():
    for v in d["E_causal"]["roundtrip_table"].values():
        assert v["rel_diff"] < 3e-3
    assert d["F_signal_time"]["t_s"] == pytest.approx(1.536e-7, rel=1e-3)
    f = d["F_fuel"]
    assert f["escaping radiation (PR01) eta=0.304"] == pytest.approx(2.31e17, rel=2e-3)
    assert f["orbital binding (ISCO, a*=0.998) eta=0.321"] == pytest.approx(2.19e17, rel=2e-3)
