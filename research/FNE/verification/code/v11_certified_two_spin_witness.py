#!/usr/bin/env python3
"""V11: an interval-certified two-electron witness close to the optimal two-spin ratio (cycle-1 C3/C4: sup ratio
2 x 0.96303 = 1.926 against the unit-SD Fragoso-Guo floor -1/(96 pi^3)).
Construction (same reduction and normalisation as v07 / VR-16):
  f(a) = sqrt(a) * p(a) on [eps, L] with p a polynomial with RATIONAL coefficients (found by a Galerkin Rayleigh
  quotient in floating point, then rounded -- the rounding is part of the definition of the state, so the float step
  needs no certification); h(b) = 1/sqrt(Lb) on [b0, b0+Lb], b0 >= m^2/(4 eps) (any mass m);
  two orthogonal good spins (Slater determinant);  <T_vv> = 2 A B/(4 pi^2),  ratio = -48 pi A B.
  A = int int f f' sqrt(aa')(a+a') e^{-(a-a')^2/2} / int f^2   enclosed by the v07 midpoint+remainder interval method;
  B = 2 int_0^Lb (1 - x/Lb) e^{-x^2/2} dx >= 2(sqrt(pi/2)(1 - 1e-80) - 1/Lb)   (rigorous for Lb >= 40)."""
import json, sys, numpy as np, mpmath as mp, sympy as sp
from scipy.linalg import eigh
from numpy.polynomial.legendre import leggauss
eps, L, d, Lb = sp.Rational(1, 200), sp.Integer(3), 7, 100
n = int(sys.argv[2]) if len(sys.argv) > 2 else 240
# --- float Galerkin
x, w = leggauss(300); a = (float(L) - float(eps)) / 2 * (x + 1) + float(eps); w = w * (float(L) - float(eps)) / 2
Phi = np.array([np.sqrt(a) * a**k for k in range(d + 1)])
K = (a[:, None] + a[None, :]) * np.sqrt(a[:, None] * a[None, :]) * np.exp(-(a[:, None] - a[None, :])**2 / 2)
lam, V = eigh((Phi * w) @ K @ (Phi * w).T, (Phi * w) @ Phi.T); c = V[:, 0] / V[0, 0]
coef = [sp.Rational(round(float(ci) * 10**10)) / 10**10 for ci in c]    # rational, 10 decimals, c0 = 1
# --- rigorous enclosure of A (midpoint rule + cellwise remainder, with exact centred Taylor ranges)
from fractions import Fraction as Fr
X = sp.symbols('X', real=True)
qpoly = [Fr(0)] + [Fr(int(sp.Rational(ci).p), int(sp.Rational(ci).q)) for ci in coef]   # q(a) = a * p(a)
def deriv(cs): return [k * cs[k] for k in range(1, len(cs))]
def shift(cs, c):        # coefficients of q(c + t) in t, exact (repeated synthetic division)
    cs = list(cs); m = len(cs); out = []
    for k in range(m):
        acc = Fr(0); rem = []
        for co in reversed(cs): acc = acc * c + co; rem.append(acc)
        out.append(rem[-1]); cs = list(reversed(rem[:-1]))
        if not cs: break
    return out + [Fr(0)] * (m - len(out))
iv = mp.iv; iv.dps = 30
fiv = lambda r: iv.mpf(r.numerator) / r.denominator
def range_on_cell(cs, c, r):  # enclosure of sum cs_k t^k for |t| <= r, about centre c
    b = shift(cs, c); val = fiv(b[0]); rad = Fr(0)
    for k in range(1, len(b)): rad += abs(b[k]) * r**k
    return val + iv.mpf([-1, 1]) * fiv(rad), fiv(b[0])
epsF, LF = Fr(1, 200), Fr(3); hF = (LF - epsF) / n; rF = hF / 2
q0, q1, q2 = qpoly, deriv(qpoly), deriv(deriv(qpoly))
Q0 = []; Q1 = []; Q2 = []; Qm = []; Xc = []; Xm = []
for i in range(n):
    c = epsF + hF * i + rF
    r0, m0 = range_on_cell(q0, c, rF); Q0.append(r0); Qm.append(m0)
    Q1.append(range_on_cell(q1, c, rF)[0]); Q2.append(range_on_cell(q2, c, rF)[0])
    Xc.append(fiv(c) + iv.mpf([-1, 1]) * fiv(rF)); Xm.append(fiv(c))
hiv = fiv(hF)
Ecell = {}; Emid = {}
for k in range(-(n - 1), n):
    z = hiv * k + iv.mpf([-1, 1]) * hiv; zm = hiv * k
    E = iv.exp(-z**2 / 2); Ecell[k] = (E, -z * E, (z**2 - 1) * E); Emid[k] = iv.exp(-zm**2 / 2)
tot = iv.mpf(0); rem = iv.mpf(0)
for i in range(n):
    for j in range(i, n):
        wgt = 1 if i == j else 2
        tot += wgt * Qm[i] * Qm[j] * (Xm[i] + Xm[j]) * Emid[i - j]
        E, E1, E2 = Ecell[i - j]; S = Xc[i] + Xc[j]
        # F = q(x)q(y)(x+y)E(x-y);  d/dx z = 1, d/dy z = -1
        Fxx = Q2[i] * Q0[j] * S * E + 2 * Q1[i] * Q0[j] * E + 2 * Q1[i] * Q0[j] * S * E1 + 2 * Q0[i] * Q0[j] * E1 + Q0[i] * Q0[j] * S * E2
        Fyy = Q0[i] * Q2[j] * S * E + 2 * Q0[i] * Q1[j] * E - 2 * Q0[i] * Q1[j] * S * E1 - 2 * Q0[i] * Q0[j] * E1 + Q0[i] * Q0[j] * S * E2
        rem += wgt * (Fxx + Fyy)
p2 = [Fr(0)] * (2 * len(qpoly))
for u_, cu in enumerate(qpoly):
    for v_, cv in enumerate(qpoly): p2[u_ + v_] += cu * cv           # q^2 = a^2 p^2 ; we need int a p^2 = int q^2 / a
Nf = sum(p2[k] * (LF**k - epsF**k) / k for k in range(2, len(p2)))   # int q^2/a da = sum p2[k] int a^(k-1) da, exact
Aenc = (tot * hiv**2 + rem * hiv**4 / 24) / fiv(Nf)
Blo = 2 * (iv.sqrt(iv.pi / 2) * (1 - iv.mpf('1e-80')) - iv.mpf(1) / Lb)
ratio = -48 * iv.pi * Aenc * Blo
mp.mp.dps = 25
fl = lambda t: mp.sqrt(t) * sum(mp.mpf(sp.Rational(coef[k]).p) / sp.Rational(coef[k]).q * t**k for k in range(d + 1))
nf = mp.quad(lambda t: fl(t)**2, [float(eps), 3])
Ahp = mp.quad(lambda s, t: fl(s) * fl(t) * mp.sqrt(s * t) * (s + t) * mp.exp(-(s - t)**2 / 2), mp.linspace(float(eps), 3, 7), mp.linspace(float(eps), 3, 7)) / nf
Bhp = 2 * (mp.sqrt(mp.pi / 2) * mp.erf(Lb / mp.sqrt(2)) - (1 - mp.exp(-Lb**2 / 2)) / Lb)
out = dict(eps=str(eps), L=str(L), degree=d, Lb=Lb, coefficients=[str(ci) for ci in coef], float_galerkin_lambda=float(lam[0]),
           A_quad=mp.nstr(Ahp, 12), B=mp.nstr(Bhp, 12), ratio_quad=mp.nstr(-48 * mp.pi * Ahp * Bhp, 10),
           n=n, A_enclosure=[mp.nstr(mp.mpf(Aenc.a), 10), mp.nstr(mp.mpf(Aenc.b), 10)],
           ratio_enclosure=[mp.nstr(mp.mpf(ratio.a), 8), mp.nstr(mp.mpf(ratio.b), 8)],
           certified_ratio_lower_bound=mp.nstr(mp.mpf(ratio.a), 6),
           mass_condition='any m >= 0 with b0 >= m^2/(4 eps) = 50 m^2')
print(json.dumps(out, indent=1)); json.dump(out, open(sys.argv[1], 'w'), indent=1)
