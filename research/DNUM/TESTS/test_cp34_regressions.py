"""Regression tests for CP34 (PRS21 / VO17, cosmological ecology): E219 E214-bias audit, E220 qOS ordering proof, E221 near-Nariai
access, E222 individual vs global, E223 degenerate selection, E224 wall scattering, E225 wall acceleration, E226–E227 QGC checks,
E228 matrix. Registered failures asserted as failures; post hocs and invalid runs asserted separately."""
import json, os, math, sys, hashlib
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
A = lambda: D("E219_222_principal_audits.json")


def test_E219_bias():
    d = A(); v = d["verdict"]; assert v["E219a"] and v["E219b"] and v["E219c"]
    # fresh: V(s) - V(-s) at s = 0.5 v with n arbitrary
    lam, v0, eta, s = 0.05, math.sqrt(20), 0.3, 0.5 * math.sqrt(20)
    Vf = lambda s, n: lam / 4 * (s * s - v0**2)**2 * (1 + eta * math.tanh(s / v0)**3) + n * s * s / 40
    assert abs(Vf(s, 3.0) - Vf(-s, 3.0) - eta * lam / 2 * (s * s - v0**2)**2 * math.tanh(s / v0)**3) < 1e-12


def test_E220_ordering():
    v = A()["verdict"]; assert v["E220a"] and v["E220b"] and v["E220c"]
    from scipy.optimize import brentq
    M = 1.0
    for rb in (0.05, 0.2, 0.5):
        Ac = 2 * M * rb**3; f = lambda r: 1 - 2 * M / r + Ac / r**4; rm = (2 * Ac / M)**(1 / 3)
        assert abs(f(rb) - 1) < 1e-12 and abs(rm / rb - 4**(1 / 3)) < 1e-12
        if f(rm) < 0:
            rminus = brentq(f, rb * (1 + 1e-12), rm); assert rb < rminus <= rm


def test_E221_near_nariai():
    d = A(); v = d["verdict"]
    assert v["E221a"] is False and v["posthoc_E221a"] and v["E221b"] and v["E221c"] and v["E221d"]
    for delta in (1e-3, 1e-6):     # fresh: F(r_N) = -delta exactly
        M = ((1 + delta) / 3)**1.5; rN = M**(1 / 3); assert abs(1 - 2 * M / rN - rN**2 + delta) < 1e-12


def test_E222_global():
    v = A()["verdict"]; assert v["E222a"] and v["E222b"]
    assert abs(A()["E222"]["gamma"] - 3 * math.sqrt(1e-2 / 3)) < 1e-6


def test_E223_selection():
    d = D("E223_degenerate_selection.json"); v = d["verdict"]
    assert all(v[k] for k in ("E223a", "E223b", "E223c", "E223d", "E223e", "posthoc_P1_pair_SE_all"))
    S = d["posthoc_pair_SE"]["summary"]
    assert S["DEG"]["fL400"][0] > 0.8 and abs(S["DAMP"]["fL400"][0] - S["DAMP"]["fL30"][0]) < 0.02


def test_E224_E225_radiation_pressure():
    d = D("E224_wall_scattering.json"); v = d["verdict"]; assert v["E224a"] and v["E224b"] and v["E224c"]
    assert d["step_run"]["note"].startswith("kink table underflow") and d["nan_run"]["E224a"] is False
    G = [r for r in d["rows"] if "F_R" in r]
    assert all(abs(r["R_L"] - r["R_R"]) < 1e-8 for r in G)          # reciprocity |r| = |r'|
    e = D("E225_wall_acceleration.json"); assert all(e["verdict"].values()) and e["invalid_first_run"]["verdicts"]["E225b"] is False
    assert all(0.9 < r["ratio"] < 1.1 for r in e["runs"] if r["side"] in ("L", "R"))


def test_E226_E227_qgc():
    d = D("E226_227_qgc_crosschecks.json"); v = d["verdict"]
    assert v["E226a"] and v["E226b"] is False and v["E226c"] and all(v[k] for k in ("E227a", "E227b", "E227c", "E227d", "E227e"))
    assert d["E226"]["seed11"]["diameter"] == 6 and d["E226"]["frac_single_ring"] == 0.53
    # handoff archive checksums
    base = os.path.join(ROOT, "QGC", "handoff_CP01-CP08")
    for line in open(os.path.join(base, "SHA256SUMS.txt")):
        h, f = line.split()
        assert hashlib.sha256(open(os.path.join(base, f), "rb").read()).hexdigest() == h


def test_E228_matrix():
    d = D("E228_publication_qualification.json"); assert all(d["verdict"].values())
    c = d["matrix"]["counts"]; assert c["potentially original extension"] + c["potentially original theorem"] == 9 and len(d["matrix"]["rows"]) == 79
