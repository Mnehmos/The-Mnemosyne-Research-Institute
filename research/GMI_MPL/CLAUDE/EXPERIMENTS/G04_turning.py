"""G04 — Turning (RESEARCH 01): exact Taylor series of the FULL coupled equations.

x'' = -grad U(x) + 2 sum_j z_j . B_j(x, .),   z_j'' + w_j^2 z_j = B_j(x,x),   z(0)=z'(0)=0.
Exact rational/symbolic arithmetic (sympy).
"""
import json, sys, itertools
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp

t = sp.symbols('t')
A_, V_ = sp.symbols('A V', real=True)
OUT = {}


def BA(x, y):  # B_A(x,y) = (x.y, 0)
    return [x[0] * y[0] + x[1] * y[1], 0]


def BB(x, y):  # B_B(x,y) = (x0y0 - x1y1, x0y1 + x1y0)
    return [x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0]]


def gradU(x):  # U = |x|^2/2 + 5|x|^4
    r2 = x[0] ** 2 + x[1] ** 2
    return [x[0] + 20 * r2 * x[0], x[1] + 20 * r2 * x[1]]


def coeff(expr, n):
    return sp.expand(expr).coeff(t, n)


def series(blocks, a, v, order, U=gradU):
    """blocks: list of (omega, Bfun). Return x(t) polynomial (list of 2 exprs) to degree `order`."""
    X = [[a[0], v[0]], [a[1], v[1]]]
    Z = [[[0, 0], [0, 0]] for _ in blocks]
    for N in range(0, order - 1):
        xt = [sum(X[i][n] * t ** n for n in range(len(X[i]))) for i in range(2)]
        g = U(xt)
        fx = []
        for i in range(2):
            ei = [1 if q == i else 0 for q in range(2)]
            val = -g[i]
            for (om, B), Zb in zip(blocks, Z):
                zt = [sum(Zb[m][n] * t ** n for n in range(len(Zb[m]))) for m in range(2)]
                Bxw = B(xt, ei)
                val += 2 * (zt[0] * Bxw[0] + zt[1] * Bxw[1])
            fx.append(coeff(val, N))
        for i in range(2):
            X[i].append(sp.simplify(fx[i] / ((N + 2) * (N + 1))))
        for (om, B), Zb in zip(blocks, Z):
            Bxx = B(xt, xt)
            for m in range(2):
                rhs = coeff(Bxx[m], N) - om ** 2 * Zb[m][N]
                Zb[m].append(sp.expand(rhs / ((N + 2) * (N + 1))))
    return [sp.expand(sum(X[i][n] * t ** n for n in range(order + 1))) for i in range(2)]


# ---------- G04a ----------
a = [A_, 0]; v = [0, V_]
xA = series([(1, BA)], a, v, 7)
xB = series([(1, BB)], a, v, 7)
dq = sp.expand(xB[1] - xA[1]); dp = sp.expand(xB[0] - xA[0])
OUT['G04a'] = dict(dq_coeffs={n: str(sp.factor(coeff(dq, n))) for n in range(8)},
                   dp_coeffs={n: str(sp.factor(coeff(dp, n))) for n in range(8)},
                   t5_matches_minus_A2V_over_15=sp.simplify(coeff(dq, 5) + A_ ** 2 * V_ / 15) == 0,
                   zero_below_t5=all(sp.simplify(coeff(dq, n)) == 0 and sp.simplify(coeff(dp, n)) == 0 for n in range(5)))
print('G04a', OUT['G04a'], flush=True)


# ---------- G04b general launch, general B pairs ----------
def Gform(B):
    return lambda p, q, r, s: sum(x * y for x, y in zip(B(p, q), B(r, s)))


def curvR(B, om, a, v):
    G = Gform(B)
    return sp.Rational(4) / om ** 4 * (G(a, a, v, v) - G(a, v, a, v))


a1, a2, v1, v2 = sp.symbols('a1 a2 v1 v2', real=True)
ag, vg = [a1, a2], [v1, v2]
res_b = {}
for om in (1, 2):
    xA = series([(om, BA)], ag, vg, 6); xB = series([(om, BB)], ag, vg, 6)
    dx = [sp.expand(xB[i] - xA[i]) for i in range(2)]
    lhs = sp.expand(v1 * coeff(dx[0], 5) + v2 * coeff(dx[1], 5))
    rhs = sp.expand(om ** 4 * (curvR(BB, om, ag, vg) - curvR(BA, om, ag, vg)) / 180)
    res_b['omega=%d' % om] = dict(identity_holds=sp.simplify(lhs - rhs) == 0, lhs=str(sp.factor(lhs)),
                                  order4_zero=all(sp.simplify(coeff(dx[i], 4)) == 0 for i in range(2)))
e1, e2 = [1, 0], [0, 1]
res_b['curvature_A_unit_plane'] = str(curvR(BA, 1, e1, e2))
res_b['curvature_B_unit_plane'] = str(curvR(BB, 1, e1, e2))

# general (not statically matched) random rational maps: x4.w = 2D(aw,aa), x5.w = 6D(vw,aa)+4D(aw,av)
rng = np.random.default_rng(7)


def randB(m=2):
    T = [[[sp.Rational(int(rng.integers(-5, 6)), int(rng.integers(1, 4))) for _ in range(2)] for _ in range(2)] for _ in range(m)]
    for k in range(m):
        T[k][1][0] = T[k][0][1]
    return lambda x, y: [sum(T[k][i][j] * x[i] * y[j] for i in range(2) for j in range(2)) for k in range(m)]


gen_ok = []
for trial in range(4):
    B1, B2 = randB(), randB()
    aa = [sp.Rational(int(rng.integers(-3, 4)), 2), sp.Rational(int(rng.integers(-3, 4)), 3)]
    vv = [sp.Rational(int(rng.integers(-3, 4)), 2), sp.Rational(int(rng.integers(-3, 4)), 5)]
    x1 = series([(1, B1)], aa, vv, 5, U=lambda x: [0 * x[0], 0 * x[1]])
    x2 = series([(1, B2)], aa, vv, 5, U=lambda x: [0 * x[0], 0 * x[1]])
    G1, G2 = Gform(B1), Gform(B2)
    D = lambda p, q, r, s: G2(p, q, r, s) - G1(p, q, r, s)
    ok = True
    for i, w in enumerate((e1, e2)):
        d4 = 24 * coeff(x2[i] - x1[i], 4); d5 = 120 * coeff(x2[i] - x1[i], 5)
        ok &= sp.simplify(d4 - 2 * D(aa, w, aa, aa)) == 0
        ok &= sp.simplify(d5 - (6 * D(vv, w, aa, aa) + 4 * D(aa, w, aa, vv))) == 0
    # with a nonzero common potential the same must hold
    x1u = series([(1, B1)], aa, vv, 5); x2u = series([(1, B2)], aa, vv, 5)
    for i, w in enumerate((e1, e2)):
        ok &= sp.simplify(24 * coeff(x2u[i] - x1u[i], 4) - 2 * D(aa, w, aa, aa)) == 0
        ok &= sp.simplify(120 * coeff(x2u[i] - x1u[i], 5) - (6 * D(vv, w, aa, aa) + 4 * D(aa, w, aa, vv))) == 0
    gen_ok.append(bool(ok))
res_b['general_pairs_x4_x5_formula'] = gen_ok
OUT['G04b'] = res_b
print('G04b', res_b, flush=True)

# ---------- G04c two-frequency swap ----------
x_orig = series([(1, BA), (2, BB)], a, v, 8)
x_swap = series([(2, BA), (1, BB)], a, v, 8)
dq = sp.expand(x_swap[1] - x_orig[1]); dp = sp.expand(x_swap[0] - x_orig[0])
OUT['G04c'] = dict(dq_coeffs={n: str(sp.factor(coeff(dq, n))) for n in range(9)},
                   seventh_derivative=str(sp.factor(5040 * coeff(dq, 7))),
                   matches_minus48A2V=sp.simplify(5040 * coeff(dq, 7) + 48 * A_ ** 2 * V_) == 0,
                   zero_through_t6=all(sp.simplify(coeff(dq, n)) == 0 and sp.simplify(coeff(dp, n)) == 0 for n in range(7)))
print('G04c', OUT['G04c'], flush=True)


# ---------- G04d kernel dimension ----------
def kernel_dim(n):
    xs = sp.symbols('x0:%d' % n)
    pairs = list(itertools.combinations_with_replacement(range(n), 2))
    dsym = len(pairs)
    basis = list(itertools.combinations_with_replacement(range(dsym), 2))
    mono = {}
    cols = []
    for (I, J) in basis:
        (i1, i2), (j1, j2) = pairs[I], pairs[J]
        poly = sp.Poly(xs[i1] * xs[i2] * xs[j1] * xs[j2], *xs)
        cols.append(poly.terms()[0][0])
    monos = sorted(set(cols))
    idx = {m: k for k, m in enumerate(monos)}
    M = sp.zeros(len(monos), len(basis))
    for c, m in enumerate(cols):
        M[idx[m], c] = 1
    rank = M.rank()
    return dict(n=n, d=dsym, dom=len(basis), quartics=sp.binomial(n + 3, 4), rank=rank, onto=rank == sp.binomial(n + 3, 4),
                kernel=len(basis) - rank, formula=sp.Rational(n * n * (n * n - 1), 12))


kd = [kernel_dim(n) for n in range(1, 7)]
OUT['G04d'] = [{k: (int(v) if isinstance(v, (sp.Integer, int)) else bool(v) if isinstance(v, bool) else str(v)) for k, v in r.items()} for r in kd]
print('G04d', OUT['G04d'], flush=True)


# ---------- G04e numerical integration ----------
def rhs(tt, s, which):
    p, q, z1, z2, dp_, dq_, dz1, dz2 = s
    r2 = p * p + q * q
    if which == 'A':
        Fp = 2 * z1 * p; Fq = 2 * z1 * q; B1, B2 = r2, 0.0
    else:
        Fp = 2 * (z1 * p + z2 * q); Fq = 2 * (-z1 * q + z2 * p); B1, B2 = p * p - q * q, 2 * p * q
    return [dp_, dq_, dz1, dz2, -p - 20 * r2 * p + Fp, -q - 20 * r2 * q + Fq, B1 - z1, B2 - z2]


num = {}
for name, a0, v0 in [('radial_offaxis', (0.3, 0.2), (0.15, 0.1)), ('transverse', (0.3, 0.0), (0.0, 0.3))]:
    sols = {}
    for w in 'AB':
        sols[w] = solve_ivp(rhs, (0, 20), [*a0, 0, 0, *v0, 0, 0], args=(w,), method='DOP853', rtol=1e-12, atol=1e-14,
                            dense_output=True)
    ts = np.linspace(0, 20, 2001)
    diff = np.abs(sols['A'].sol(ts)[:2] - sols['B'].sol(ts)[:2]).max(axis=0)
    small = np.linspace(0.02, 0.1, 5)
    dqs = sols['B'].sol(small)[1] - sols['A'].sol(small)[1]
    num[name] = dict(max_diff_t_le_1=float(diff[ts <= 1].max()), max_diff_t_le_20=float(diff.max()),
                     small_t_ratio_to_minus_A2Vt5_over15=[float(x) for x in (dqs / (-(a0[0] ** 2) * v0[1] * small ** 5 / 15) if v0[1] else dqs)])
OUT['G04e'] = num
print('G04e', num, flush=True)

# ---------- G04f resource bound ----------
worst = 0.0
for trial in range(20000):
    m = int(rng.integers(1, 5)); n = 2
    T = rng.normal(size=(m, n, n)); T = (T + T.transpose(0, 2, 1)) / 2
    om = rng.uniform(0.2, 3)
    z = rng.normal(size=m); zd = rng.normal(size=m)
    w = rng.normal(size=n); w /= np.linalg.norm(w)
    Bww = np.einsum('kij,i,j->k', T, w, w)
    dK = -2 * z @ Bww
    Ez = 0.5 * (zd @ zd + om ** 2 * z @ z)
    bound = 2 * np.sqrt(2 * Ez * (Bww @ Bww)) / om
    worst = max(worst, abs(dK) / bound)
# equality at rest with z aligned
z = 0.7 * Bww / np.linalg.norm(Bww); Ez = 0.5 * om ** 2 * z @ z
eq = abs(-2 * z @ Bww) / (2 * np.sqrt(2 * Ez * (Bww @ Bww)) / om)
OUT['G04f'] = dict(trials=20000, max_ratio=worst, equality_case_ratio=eq)
print('G04f', OUT['G04f'], flush=True)
json.dump(OUT, open(sys.argv[1], 'w'), indent=1, default=str)
