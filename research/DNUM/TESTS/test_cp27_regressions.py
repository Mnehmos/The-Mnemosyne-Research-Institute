"""Regression tests for CP27 (PRS13 VO10): E144 Mellin proof, E145 contradiction resolution, E146 effective flux,
E147-E149 transient regions, E150/E151 ignition and timescales. Stored data are re-checked against independent closed forms."""
import json, os, math, sys
import mpmath as mp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
D = lambda f: json.load(open(os.path.join(ROOT, "DATA", f)))
sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "EXPERIMENTS"))


def test_E144_mellin_residues_and_branch_ratio():
    from E127b_period_series import coeff
    mp.mp.dps = 40
    M = lambda s: 2 * mp.sqrt(mp.pi) * mp.gamma(s) * mp.gamma(3 * s + mp.mpf(3) / 2) * mp.rgamma(4 * s + 2)
    # Gauss-multiplication form (independent of the stored data): M = (3 sqrt2/4) pi (27/256)^s R(s)
    R = lambda s: mp.gamma(s) * mp.gamma(s + mp.mpf(5) / 6) * mp.gamma(s + mp.mpf(7) / 6) / (mp.gamma(s + mp.mpf(3) / 4) * mp.gamma(s + 1) * mp.gamma(s + mp.mpf(5) / 4))
    for s in (mp.mpf("0.3"), mp.mpc(1, 2), mp.mpf("2.7")):
        assert abs(M(s) / (3 * mp.sqrt(2) / 4 * mp.pi * (mp.mpf(27) / 256)**s * R(s)) - 1) < mp.mpf(10)**-35
    # residue at s = -1/2 - n/3 equals the CP26 coefficient (closed form, no contour)
    for n in (1, 2, 4, 5, 7):
        res = 2 * mp.sqrt(mp.pi) * mp.gamma(-mp.mpf(1) / 2 - mp.mpf(n) / 3) * (-1)**n / (3 * mp.factorial(n)) * mp.rgamma(-mp.mpf(4 * n) / 3)
        assert abs(res - coeff(n)) < mp.mpf(10)**-35
    # parameter pairing => term ratio below z and increasing
    for a_, b_ in (((7 / 12, 5 / 6, 13 / 12), (2 / 3, 1, 11 / 6)), ((11 / 12, 7 / 6, 17 / 12), (1, 4 / 3, 13 / 6))):
        assert all(x < y for x, y in zip(a_, b_))
    d = D("E144_mellin_proof.json")
    assert all(d["verdict"][k] for k in ("M1", "M2", "M3", "M4", "M5", "M6"))
    assert abs(float(mp.mpf(d["M6"]["series_at_b_c"])) - 3 * math.sqrt(2) / 4 * math.pi) < 1e-10


def test_E145_overtaking_does_not_prevent_inflation():
    d = D("E145_qos_contradiction.json")
    for r in d["runs"]:
        assert r["final_abs_f2"] > 1e3                                          # every variant, both sides
        if r["p"] == 0:
            assert abs(r["late_rate_over_kappa"] - 1) < 0.01                   # rate kappa_- for steady influx
    A2 = [r for r in d["runs"] if r["kind"] == "A" and r["side"] == "II"]
    assert all(r["overtaken_at_v"] is not None and r["final_side"].startswith("III") for r in A2)
    assert abs(math.log(1.12 / 0.12) - 2.234) < 1e-3                           # principal's widget, independent arithmetic
    assert abs(d["principal_example"]["crossing_kappa_t"] - math.log(1.12 / 0.12)) < 1e-12
    assert not d["verdict"]["H145b"] and d["verdict"]["posthoc_E128b_agreement_at_storage_precision"]   # failure kept on record


def test_E146_effective_flux_negative_at_r_minus():
    mp.mp.dps = 50
    for M, beta in ((mp.mpf(1), mp.mpf("1e-9")), (mp.mpf(3), mp.mpf("1e-5"))):
        rm = (beta / (2 * M))**(mp.mpf(1) / 3)
        for _ in range(80):
            rm = (beta / (2 * M - rm))**(mp.mpf(1) / 3)
        rho_c = 3 * M**2 / (2 * mp.pi * beta)
        dmeff = 1 - 6 * M / (4 * mp.pi * rho_c * rm**3)                       # d/dM [M - 3M^2/(4 pi rho_c r^3)] at r_-
        assert abs(dmeff + (1 - rm / M)) < mp.mpf(10)**-40
    d = D("E146_dynamical_exterior.json")
    assert d["verdict"]["H146a"] and d["verdict"]["H146b"] and d["verdict"]["H146c"]


def test_E147_149_budget_and_extremal_growth():
    d = D("E147_149_transient_regions.json")
    for x in d["runs"]["ordinary"]:
        assert abs(x["max_lnq"] - x["B"]) <= 0.25 * x["B"] + 3
    pe = d["posthoc_plateau"]["inner_extremal"]
    inc = [b["max_lnq"] - a["max_lnq"] for a, b in zip(pe[1:], pe[2:])]      # per doubling of V
    assert max(inc) / min(inc) < 1.3                                         # power law (constant increment per doubling)
    assert not d["verdict"]["H147b"]                                         # pre-registered failure kept


def test_E150_E151():
    d = D("E150_151_ignition_timescales.json")
    assert d["E150"]["H150a"]
    for r in d["E151"]:
        assert r["B_max"] < 100
        assert math.log10(r["B_if_region_lasts_one_light_time"]) > 30
        assert r["semiclassical_lifetime_s"] < r["bounce_width_s"]
