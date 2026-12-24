"""Regression tests for CLAUDE-GMI CP01 (fast subset of G01–G07)."""
import csv, collections, importlib.util, os
import numpy as np
import pytest
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
EXP = os.path.join(ROOT, 'CLAUDE', 'EXPERIMENTS')


def load(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(EXP, name + '.py'))
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m


@pytest.fixture(scope='module')
def lib():
    return load('G01_memory_certificate_lib')


def test_P18_bernstein_certificate_matches_source(lib):
    P18 = lib.P_seq(1, 18)[18]
    co = []
    for i in (0, 1):
        bc, _ = lib.bernstein(P18, sp.Rational(i, 2), sp.Rational(i + 1, 2)); co += bc
    assert len(co) == 36 and all(c < 0 for c in co)
    assert max(co) == sp.Rational(-3089443879540787, 423649116483973380)


def test_P16_not_certified(lib):
    # G01c: 18 is the smallest even index for the plain criterion at k = 1
    assert not lib.certify_negative(lib.P_seq(1, 16)[16])


def test_strengthened_certificate_k097(lib):
    Ps = lib.P_seq(sp.Rational(97, 100), 20)
    assert lib.certify_interval(Ps, sp.Integer(0), sp.Integer(1), 20, maxdepth=10, log=[])


def _g02():
    src = open(os.path.join(EXP, 'G02_memory_stationary.py')).read().split('# ---------- G02a closed form')[0]
    ns = {}; exec(src, ns); return ns


def test_memory_table_row2():
    ns = _g02(); s = ns['stationary'](0.05, 0.2)
    assert abs(ns['b'] + ns['a'] * s['r'] - 1.579399) < 1e-6
    assert abs(s['I'] - 0.352444) < 1e-6


def test_memory_rstar_information():
    ns = _g02(); assert abs(ns['Dfun'](2 / 9) - 0.024899) < 1e-6


def test_ring_examples_and_bound():
    def ring(a, b):
        n = len(a); A = np.zeros((n, n))
        for i in range(n):
            A[(i + 1) % n, i] += a[i]; A[i, (i + 1) % n] += b[i]
        return A
    rho = lambda A: max(np.linalg.eigvals(A).real)
    assert abs(rho(ring([1] * 3, [1] * 3)) - 2) < 1e-12
    assert abs(rho(ring([3] * 3, [1 / 3] * 3)) - 10 / 3) < 1e-12
    assert abs(rho(ring([5 / 3] * 3, [5 / 3] * 3)) - 10 / 3) < 1e-12
    rng = np.random.default_rng(0)
    for _ in range(200):
        n = int(rng.integers(3, 8)); a = rng.exponential(1, n); b = rng.exponential(1, n)
        assert rho(ring(a, b)) >= np.prod(a) ** (1 / n) + np.prod(b) ** (1 / n) - 1e-10


def test_turning_fifth_order_prediction():
    src = open(os.path.join(EXP, 'G04_turning.py')).read().split('# ---------- G04a')[0]
    ns = {}; exec(src, ns)
    A, V, t = ns['A_'], ns['V_'], ns['t']
    xA = ns['series']([(1, ns['BA'])], [A, 0], [0, V], 6)
    xB = ns['series']([(1, ns['BB'])], [A, 0], [0, V], 6)
    dq = sp.expand(xB[1] - xA[1])
    assert sp.simplify(dq.coeff(t, 5) + A ** 2 * V / 15) == 0
    assert all(dq.coeff(t, n) == 0 for n in range(5))


def test_static_kernel_dimension():
    for n, k in [(2, 1), (3, 6), (4, 20)]:
        d = n * (n + 1) // 2
        assert d * (d + 1) // 2 - sp.binomial(n + 3, 4) == k == n * n * (n * n - 1) // 12


def test_projection_fourth_order_reduction():
    t = sp.symbols('t'); a, b, g = sp.symbols('a b g', nonzero=True)
    x = sp.Function('x')(t); f = sp.Function('f')(t)
    y = (f - x.diff(t, 2) - a * x) / g
    red = sp.expand(-g * (y.diff(t, 2) + b * y + g * x))
    tgt = x.diff(t, 4) + (a + b) * x.diff(t, 2) + (a * b - g ** 2) * x - (f.diff(t, 2) + b * f)
    assert sp.simplify(red - tgt) == 0


def test_ledger_counts():
    rows = list(csv.DictReader(open(os.path.join(ROOT, 'PRINCIPAL', 'MASTER_LEDGER.csv'), encoding='utf-8', newline='')))
    assert len(rows) == 377
    c = collections.Counter(r['DD_evidence'] for r in rows)
    assert c['ledger row only (not re-derived in due diligence)'] == 334
    assert sum(r['DD_class'] == 'Candidate original' for r in rows) == 3


def test_point_control_brackets_crossover():
    src = open(os.path.join(EXP, 'G01f_posthoc_control.py')).read().split('out = {}')[0]
    ns = {}; exec(src, ns); Fr = ns['Fr']
    X0 = Fr(1348, 10000)
    assert not ns['witnesses_positive'](ns['P_seq'](Fr(9675, 10000), 120, X0), 120)
    assert ns['witnesses_positive'](ns['P_seq'](Fr(968, 1000), 120, X0), 120)
