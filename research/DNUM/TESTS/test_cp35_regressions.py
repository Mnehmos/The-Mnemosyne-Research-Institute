"""Regression tests for CP35 (PRS22 / VO18, coupled cosmological ecology): E229 exact thermal pressure, E230 quantum thermal
pressure, E231 errata, E232 radiation-only removal, E233–E234 2D selection, E235–E237 gravity/expansion/initial conditions,
E238–E239 QGC fragmentation, E240 conservation, E241–E242 qualification. Registered failures asserted as failures."""
import json, os, math
import numpy as np
from scipy import integrate
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))


def test_E229_identity_and_numbers():
    d = D("E229_231_thermal_and_errata.json"); v = d["verdict"]
    assert v["E229a"] and v["E229b"] and v["E229c"] and v["E229d"]
    th = math.tanh(1.0)**3; mL = math.sqrt(2 * (1 - 0.3 * th)); mH = math.sqrt(2 * (1 + 0.3 * th))
    for R in (0.0, 0.3, 0.9):                       # identity holds for any reflection coefficient
        kL, kR = 1.3, 0.7
        FL = (kL**2 * (1 + R) - kR * kL * (1 - R)) / 2; FR = (kL * kR * (1 - R) - kR**2 * (1 + R)) / 2
        assert abs(FL / kL + FR / kR - (kL - kR)) < 1e-14
    full = integrate.quad(lambda k: math.log((k * k + mH**2) / (k * k + mL**2)) / (4 * math.pi), -np.inf, np.inf, epsabs=1e-13)[0]
    assert abs(full - 0.0939154002531) < 1e-10


def test_E230_registered_failures_and_posthoc():
    v = D("E229_231_thermal_and_errata.json")["verdict"]
    assert v["E230a"] is False and v["E230b"] is False and v["E230c"]       # tolerances too tight (log corrections); kept
    assert v["posthoc_P1"] and v["posthoc_P2"] and v["posthoc_first_run_P1"] is False


def test_E231_errata():
    d = D("E229_231_thermal_and_errata.json"); v = d["verdict"]
    assert v["E231a"] and v["E231b"] and v["E231c"] is False and v["posthoc_P3"] and v["E231d"]
    assert d["E231"]["F2_rN"] == "-6*H**2"
    assert d["E231d"]["log10_extinction_q"] < -100


def test_E232_selection_without_radiation():
    d = D("E232_radiation_only_removal.json"); v = d["verdict"]; S = d["summary"]
    assert v["E232a"] and v["E232b"] and v["E232c"] and v["E232d"] is False and v["E232d_falsified_H35_1"] and v["E232e"] is False
    assert S["SINK"]["fL400"][0] - S["SINK"]["fL30"][0] > 0.25
    assert v["posthoc_P1_robust_selection_without_radiation"] and v["posthoc_P3"] is False   # narrow sink perturbs walls (6 %)


def test_E233_234_2d():
    d = D("E233_234_2d_selection.json"); v = d["verdict"]
    assert set(v) >= {"E233a", "E233b", "E234a"}
    for r in d["planar"]: assert r["u_mean"] > 0          # drift toward the heavier vacuum in every case


def test_E235_237_240():
    d = D("E235_237_240_gravity_expansion.json"); v = d["verdict"]
    assert v["E235a"] and v["E236a"] and v["E236b"] and v["E240a"]
    assert d["E236"]["N_delta_example"]["value"] < 0.05


def test_E238_formula_and_N40():
    d = D("E238_239_qgc_fragmentation.json"); v = d["verdict"]
    assert v["E238a"] and v["E238b"] and v["E238c"] and v["E238d"] is False and v["posthoc_P1"]
    t = d["E238"]["table"]["40"]; assert abs(t["quantum_frag"] - 0.7005660003) < 1e-9 and abs(t["classical_frag"] - 0.6986507829) < 1e-9
    # labeled 2-regular count for N = 6 is 70
    assert d["E238"]["table"]["6"]["n_labeled"] == 70


def test_E239_matter_geometry():
    d = D("E238_239_qgc_fragmentation.json"); v = d["verdict"]
    assert v["E239a"] and v["E239b"] is False and v["posthoc_P2"] and v["E239c"] and v["E239d"]
    f63 = [r for r in d["E239"]["table"] if r["N"] == 6 and r["m"] == 3 and r["stats"] == "fermion"][0]
    assert f63["P_100"] < 0.01                            # statistics changes the selected geometry


def test_E241_242():
    d = D("E241_242_qualification.json"); v = d["verdict"]
    assert all(v.values())
    c = d["matrix"]["counts"]; assert c["potentially original extension"] + c["potentially original theorem"] == 9
