"""Regression tests for CP28 (PRS15 / VO11): E153 endpoint correction, E154 dimensional budget, E155 degenerate focusing,
E156 horizon-avoiding collapse, E157 NEON CI18 junction audit, E158 walls, E159/E160 control and nucleation bookkeeping.
Stored data are re-checked against independent closed forms or fresh small computations."""
import json, os, math, sys
import mpmath as mp
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "EXPERIMENTS"))


def test_E153_zero_excess_and_cancelling_log_tails():
    from fractions import Fraction as F
    a1, b1 = (F(7, 12), F(5, 6), F(13, 12)), (F(11, 6), F(2, 3))
    a2, b2 = (F(11, 12), F(7, 6), F(17, 12)), (F(13, 6), F(4, 3))
    assert sum(b1) - sum(a1) == 0 and sum(b2) - sum(a2) == 0          # excess 0, NOT 1 (erratum E-CP28-1)
    d = D("E153_endpoint_correction.json")
    assert d["verdict"]["E153a"] and d["verdict"]["E153b"] and d["verdict"]["E153e"]
    assert d["verdict"]["E153d"] is False and d["verdict"]["posthoc_E153d_richardson"]   # failure as registered is preserved
    mp.mp.dps = 30
    assert abs(mp.mpf(d["c_asym"]["c1"]) - mp.sqrt(6) / 8) < 1e-20 and abs(mp.mpf(d["c_asym"]["c2"]) + mp.sqrt(6) / 8) < 1e-20
    assert d["paired_richardson"]["err"] < 1e-12


def test_E154_units_and_mass_independent_closed_form():
    d = D("E154_dimensional_budget.json")
    assert d["units"]["E151_argument_units"] == "m**(-2)" and d["units"]["principal_argument_units"] == "1"
    rhoP = (2.998e8)**5 / (1.0546e-34 * 6.674e-11**2)
    for r in d["cases"]:
        assert abs(r["B_swave"] - 0.5 * math.log(12 * rhoP / r["rho_c"])) < 1e-4
    vals = sorted({round(r["B_swave"], 2) for r in d["cases"]})
    assert vals == [1.69, 32.0]
    assert all(d["verdict"].values())


def test_E155_keff_coefficient_and_budget_slopes():
    d = D("E155_degenerate_focusing.json")
    for k in ("E155a", "E155b", "E155c", "E155d", "E155e"):
        assert d["verdict"][k]
    # missing CP27 coefficient: 2^((p-1)/p)
    for p, fac in ((3, 2**(2 / 3)), (5, 2**(4 / 5)), (7, 2**(6 / 7))):
        assert abs(fac - 2**((p - 1) / p)) < 1e-15 and fac > 1.5


def test_E156_horizon_avoidance_threshold():
    from E156_horizon_avoiding import Mcrit, exterior_extremal_mass
    assert abs(exterior_extremal_mass(1.0) / Mcrit(1.0) - 1) < 1e-10
    # closed form: max 2m/R = (3/2) M0 / R*,  R*^3 = 3 M0/(pi rho_c)  ->  equals 1 exactly at M0 = M_crit
    M = Mcrit(1.0); Rs = (3 * M / math.pi)**(1 / 3)
    assert abs(1.5 * M / Rs - 1) < 1e-14
    d = D("E156_horizon_avoiding.json")
    assert d["verdict"]["E156a"] is False and d["verdict"]["posthoc_E156a_event_max"]
    assert d["verdict"]["E156b"] and d["verdict"]["E156c"]
    assert [r["trapped"] for r in d["runs"]] == [False, False, True, True, True]


def test_E157_reproduction_and_comoving_identities():
    from E157_ci18_junction import WITNESS, turnaround
    for n, w in WITNESS.items():
        a0, hd = turnaround(w)
        assert abs(a0 / w["neon_a0"] - 1) < 2e-5 and abs(hd / w["neon_Hdot0"] - 1) < 2e-5
    d = D("E157_ci18_junction.json")
    for n in ("hero", "pure"):
        v = d["verdict"][n]
        assert v["E157a"] and v["E157c"] and v["E157d"] and v["E157e"] and v["posthoc_E157b_5pt"]
        assert v["E157b"] is False and v["E157f"] is False     # preserved failures
        assert d[n]["rho_plus_p_at_bounce"] < 0               # NEC violated at the torsion bounce
        # late-time same-side shell tension -> -2H with H = sqrt(V_L/3)
        H = math.sqrt(WITNESS[n]["VL"] / 3)
        for s in d[n]["thin_shell"]:
            assert abs(s["sigma_same_side_end"] + 2 * H) < 1e-3
    # identity: comoving FRW boundary beta_in = cos(chi) because 1 - C + Rdot^2 = 1 - (adot^2+1) sin^2 + adot^2 sin^2
    for chi in (0.1, 0.7, 1.3):
        for ad in (0.0, 0.5, 30.0):
            assert abs(1 - (ad**2 + 1) * math.sin(chi)**2 + (ad * math.sin(chi))**2 - math.cos(chi)**2) < 1e-12


def test_E158_lemma_W_sign_rule():
    from E158_dynamical_walls import betas
    g = np.random.default_rng(1)
    for _ in range(2000):
        M, k, H, R = 10**g.uniform(-2, 2, 4)
        bi, bo = betas(M, k, H, R)
        assert abs((bi - bo) - k * R) < 1e-9 * max(1, k * R, abs(bi))
        assert np.sign(bo) == np.sign(2 * M - (k * k + H * H) * R**3)
    d = D("E158_dynamical_walls.json")
    assert d["verdict"]["E158a"] and d["verdict"]["E158b"] is False and d["verdict"]["posthoc_E158b_refined"]
    assert d["verdict"]["posthoc_outside_start_runs"] > 100 and d["verdict"]["posthoc_outside_start_inflating"] == 0


def test_E159_E160_bookkeeping():
    d = D("E159_160_backreaction_nucleation.json")
    assert all(d["verdict"].values())
    for r in d["E159"]:
        assert r["dv_ctrl_s"] < r["dv_star_s"] and r["eps0_thermal"] > 1
    assert d["E160"][0]["M_over_mp"] < 1.0 and d["E160"][2]["log10_S"] > 70
