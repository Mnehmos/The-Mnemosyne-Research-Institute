"""CLAUDE-DNUM regression tests (fast). Run from DNUM/:  python3 -m pytest -q TESTS"""
import os, sys
import numpy as np
import pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "IMPLEMENTATIONS"))
from dnum import kerr as K, transport as T  # noqa: E402


def test_isco_and_clock_exact():
    assert K.r_isco(0.0) == pytest.approx(6.0, abs=1e-12)
    assert K.r_isco(0.998) == pytest.approx(1.2369706551751847, abs=1e-12)
    assert K.clock_rate_circular(6.0, 0.0) == pytest.approx(np.sqrt(0.5), abs=1e-14)   # sqrt(1-3/r)
    assert K.clock_rate_circular(K.r_isco(0.998), 0.998) == pytest.approx(0.0926703083653, abs=1e-12)


def test_clock_equals_inverse_ut_from_metric():
    # independent: u^t from the BL metric with Omega, for random (r, a)
    rng = np.random.default_rng(0)
    for _ in range(20):
        a = rng.uniform(0, 0.99); r = rng.uniform(K.r_isco(a), 30)
        Om = K.omega_circular(r, a)
        gtt = -(1 - 2 / r); gtp = -2 * a / r; gpp = r * r + a * a + 2 * a * a / r
        ut = 1 / np.sqrt(-(gtt + 2 * gtp * Om + gpp * Om ** 2))
        assert K.clock_rate_circular(r, a) == pytest.approx(1 / ut, rel=1e-12)


def test_isco_is_marginally_stable_energy_minimum():
    a = 0.9; r = K.r_isco(a); h = 1e-4
    E = lambda x: K.circular_E_L(x, a)[0]
    assert (E(r + h) - E(r - h)) / (2 * h) == pytest.approx(0.0, abs=1e-6)


def test_schwarzschild_escape_cone_deterministic():
    m = 40000
    mu = -1 + (np.arange(m) + 0.5) * 2 / m
    n = np.stack([mu, 0 * mu, np.sqrt(1 - mu ** 2)], 1)
    for r in [2.5, 4.0, 10.0]:
        E, L, Q, sr, _ = K.local_to_constants(r, np.pi / 2, 0.0, n)
        esc, an = K.classify_escape(r, 0.0, E, L, Q, sr)
        s = 3 * np.sqrt(3) * np.sqrt(1 - 2 / r) / r
        psi = np.arcsin(s) if r < 3 else np.pi - np.arcsin(s)
        assert esc.mean() == pytest.approx((1 - np.cos(psi)) / 2, abs=3 / m)
        assert an.sum() == 0


def test_photon_null_and_constants_roundtrip():
    rng = np.random.default_rng(1)
    a = 0.998; r = 1.4; th = 1.2
    n = K.isotropic_dirs(1000, rng)
    beta = np.array([-0.3, 0.1, 0.4])
    E, L, Q, sr, sth = K.local_to_constants(r, th, a, n, beta)
    Ez, pz = K.constants_to_zamo(r, th, a, E, L, Q, sr, sth)
    e_back, p_back = K._boost(-beta, Ez, pz)
    assert np.allclose(e_back, 1.0, atol=1e-10)
    assert np.allclose(p_back, n, atol=1e-9)


def test_kerr_isco_escape_fraction_matches_literature():
    rng = np.random.default_rng(7)
    a = 0.998; r0 = K.r_isco(a)
    n = K.isotropic_dirs(200000, rng)
    E, L, Q, sr, _ = K.local_to_constants(r0, np.pi / 2, a, n, K.frame_velocity_circular(r0, a))
    esc, _ = K.classify_escape(r0, a, E, L, Q, sr)
    assert esc.mean() == pytest.approx(0.588, abs=0.004)      # CP01 58.80 %, Igata+ 2020 ~58.8 %


def test_certified_aperture_captures():
    rng = np.random.default_rng(3)
    a = 0.998; r0 = K.r_isco(a); d = np.radians(22)
    n = K.cone_dirs(50000, [-np.cos(d), 0, -np.sin(d)], np.radians(14), rng)
    E, L, Q, sr, _ = K.local_to_constants(r0, np.pi / 2, a, n, K.frame_velocity_circular(r0, a))
    esc, _ = K.classify_escape(r0, a, E, L, Q, sr)
    assert esc.sum() == 0 and E.min() > 0


def test_thomson_phase_function_moments():
    rng = np.random.default_rng(0)
    d = T.thomson_dirs(np.tile([0, 0, 1.0], (200000, 1)), rng)
    assert d[:, 2].mean() == pytest.approx(0.0, abs=0.005)
    assert (d[:, 2] ** 2).mean() == pytest.approx(0.4, abs=0.003)   # <mu^2> for (1+mu^2)


@pytest.mark.parametrize("theta", [0.1, 1.0, 8.43])
def test_mj_single_scatter_amplification_exact(theta):
    from scipy.integrate import quad
    rng = np.random.default_rng(5)
    k = K.isotropic_dirs(200000, rng)
    e, _ = T.scatter(k, None, rng, theta)
    f = lambda g, p: g ** p * g * np.sqrt(g * g - 1) * np.exp(-(g - 1) / theta)
    Z = quad(f, 1, np.inf, args=(0,), limit=400)[0]
    g2 = quad(f, 1, np.inf, args=(2,), limit=400)[0] / Z
    exact = 1 + 4 / 3 * (g2 - 1)
    assert e.mean() == pytest.approx(exact, rel=6 * e.std() / np.sqrt(e.size) / exact)


def test_schwarzschild_shadow_area():
    sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "EXPERIMENTS"))
    from E02_etendue_thermo import shadow_area_analytic
    assert shadow_area_analytic(0.0, 1.0) == pytest.approx(27 * np.pi)
    # small-spin limit continuity
    assert shadow_area_analytic(1e-3, 1.0) == pytest.approx(27 * np.pi, rel=1e-4)
