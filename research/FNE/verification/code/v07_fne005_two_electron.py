#!/usr/bin/env python3
"""V07: independent check of the FNE-005 (p.10) two-electron witness against the Fragoso-Guo (arXiv:2405.10228v2)
massless Gaussian bound, Eq. (50), converted to unit-SD normalized Gaussian densities in u and v.
Own derivation (VERIFICATION_RECORDS VR-16): with U = sqrt(a/E)[1 + (m beta + alpha_perp.p_perp)/(2a)] r, alpha_z r = -r,
U^dag A U' = sqrt(aa'/(EE')); d^3p = 2E da db dtheta; the one-particle T_vv kernel (Lemma 1 of PROOFS.md) on
theta-flat wavefunctions chi(a,b)/sqrt(2pi) of unit da db dtheta norm is
   (2pi)^-3 * 2pi * (a+a') sqrt(aa') exp(-(a-a')^2/2) exp(-(b-b')^2/2)  ->  expectation A*B/(4 pi^2).
Two orthogonal good spins r1, r2 (Slater determinant): 2AB/(4pi^2).  Bound: -1/(96 pi^3).
Checks: (1) U is a unit positive-energy eigenvector with A U = sqrt(a/E) r, numerically, for several (a,b,theta,m);
(2) Gaussian normalization conversion of Eq. (50); (3) A, B to 30 digits (mpmath); (4) rigorous interval enclosure of
A by cellwise interval arithmetic (mpmath.iv), and of B in closed form via erf; (5) the ratio -48 pi A B."""
import json, sys, numpy as np, mpmath as mp
out = {}
# ---- (1) Dirac spinor check (Dirac representation)
s = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
Z2, I2 = np.zeros((2, 2)), np.eye(2)
al = [np.block([[Z2, si], [si, Z2]]) for si in s]; beta = np.block([[I2, Z2], [Z2, -I2]])
w, V = np.linalg.eigh(al[2]); R = V[:, w < 0]                     # alpha_z = -1 eigenspace
Aproj = (np.eye(4) - al[2]) / 2
err = 0.0
for (a, b, th, m) in [(0.3, 2.0, 0.4, 0.0), (0.05, 7.0, 2.1, 1.0), (1.2, 0.9, -1.0, 0.5), (0.02, 40.0, 3.0, 1.7)]:
    pp2 = 4 * a * b - m * m
    if pp2 < 0: continue
    pp = np.sqrt(pp2); px, py, pz = pp * np.cos(th), pp * np.sin(th), b - a; E = a + b
    H = al[0] * px + al[1] * py + al[2] * pz + beta * m
    for k in range(2):
        r = R[:, k]
        U = np.sqrt(a / E) * (r + (m * beta + al[0] * px + al[1] * py) @ r / (2 * a))
        err = max(err, np.linalg.norm(H @ U - E * U), abs(np.vdot(U, U) - 1), np.linalg.norm(Aproj @ U - np.sqrt(a / E) * r))
        r2 = R[:, 1 - k]; U2 = np.sqrt(a / E) * (r2 + (m * beta + al[0] * px + al[1] * py) @ r2 / (2 * a))
        err = max(err, abs(np.vdot(U, U2)))
out['spinor_max_residual'] = float(err)
# ---- (2) normalization of Eq. (50): |ghat|^2 = sig exp(-sig^2 w^2) -> f = g^2 has mass 1/(2 sqrt(pi)), variance sig^2/2
mp.mp.dps = 30
sig = mp.sqrt(2)
g = lambda x: 1 / mp.sqrt(2 * mp.pi * sig) * mp.exp(-x**2 / (2 * sig**2))      # inverse FT of sqrt(sig) e^{-sig^2 w^2/2}
mass = mp.quad(lambda x: g(x)**2, [-mp.inf, mp.inf]); var = mp.quad(lambda x: x**2 * g(x)**2, [-mp.inf, mp.inf]) / mass
bound_paper = -1 / (96 * mp.pi**4 * sig**3 * sig)                               # Eq. (50) at sigma_+ = sigma_- = sqrt 2
bound_unit = bound_paper / mass**2                                               # rescale both f_+ and f_- to unit mass
out['f_mass_times_2sqrtpi'] = float(mass * 2 * mp.sqrt(mp.pi)); out['f_variance'] = float(var)
out['bound_unitSD'] = float(bound_unit); out['bound_unitSD_times_96pi3'] = float(bound_unit * 96 * mp.pi**3)
# ---- (3) A and B at high precision
p = lambda a: mp.sqrt(a) * (1 - mp.mpf(11) / 4 * a + mp.mpf(67) / 40 * a**2)   # f ∝ sqrt(a)(1 - 11a/4 + 67a^2/40) [FNE-005 p.10]
lo, hi = mp.mpf(1) / 100, mp.mpf(5) / 4
Nf = mp.quad(lambda a: p(a)**2, [lo, hi]); f = lambda a: p(a) / mp.sqrt(Nf)
Aval = mp.quad(lambda x, y: f(x) * f(y) * mp.sqrt(x * y) * (x + y) * mp.exp(-(x - y)**2 / 2), [lo, hi], [lo, hi])
Bval = 2 * mp.quad(lambda x: (1 - x / 20) * mp.exp(-x**2 / 2), [0, 20])
B_closed = 2 * (mp.sqrt(mp.pi / 2) * mp.erf(20 / mp.sqrt(2)) - (1 - mp.exp(-200)) / 20)
out['A'] = mp.nstr(Aval, 15); out['B'] = mp.nstr(Bval, 15); out['B_closed_form'] = mp.nstr(B_closed, 15)
out['two_spin_expectation'] = mp.nstr(2 * Aval * Bval / (4 * mp.pi**2), 12)
out['ratio_to_bound'] = mp.nstr(-48 * mp.pi * Aval * Bval, 12)
# ---- (4) rigorous enclosure of A = Num/Nf with F(x,y) = q(x)q(y)(x+y)exp(-(x-y)^2/2), q(x) = x(1-11x/4+67x^2/40)
# (f sqrt(a) = sqrt(a) * sqrt(a) * poly).  Nf = int a*poly^2 exactly (rational).  Num: 2-D midpoint rule on an n x n grid
# with rigorous remainder: on each cell, int F = h^2 F(mid) + (h^4/24) [F_xx(xi) + F_yy(eta)], xi, eta in the cell;
# F(mid) and the ranges of F_xx, F_yy are enclosed with interval arithmetic (mpmath.iv), so the total is a rigorous
# enclosure up to the correctness of mpmath's outward rounding.
import sympy as sp
X, Y = sp.symbols('X Y', real=True)
qs = lambda t: t * (1 - sp.Rational(11, 4) * t + sp.Rational(67, 40) * t**2)
Fs = qs(X) * qs(Y) * (X + Y) * sp.exp(-(X - Y)**2 / 2)
Nf_exact = sp.integrate(X * (1 - sp.Rational(11, 4) * X + sp.Rational(67, 40) * X**2)**2, (X, sp.Rational(1, 100), sp.Rational(5, 4)))
iv = mp.iv; iv.dps = 25
mods = [{'exp': iv.exp, 'mpf': iv.mpf}, 'mpmath']   # constants become rigorous intervals
F_iv = sp.lambdify((X, Y), Fs, modules=mods)
Fxx_iv = sp.lambdify((X, Y), sp.diff(Fs, X, 2), modules=mods)
Fyy_iv = sp.lambdify((X, Y), sp.diff(Fs, Y, 2), modules=mods)
def enclose(n):
    lo_r, hi_r = sp.Rational(1, 100), sp.Rational(5, 4)
    h_r = (hi_r - lo_r) / n
    h = iv.mpf(sp.Rational(h_r).p) / sp.Rational(h_r).q
    loI = iv.mpf(1) / 100
    cells = [loI + h * k for k in range(n + 1)]
    cint = [iv.mpf([cells[k].a, cells[k + 1].b]) for k in range(n)]
    mids = [loI + h * k + h / 2 for k in range(n)]
    tot = iv.mpf(0); rem = iv.mpf(0)
    for i in range(n):
        for j in range(n):
            tot += F_iv(mids[i], mids[j])
            rem += Fxx_iv(cint[i], cint[j]) + Fyy_iv(cint[i], cint[j])
    num = tot * h**2 + rem * h**4 / 24
    nf = iv.mpf(sp.Rational(Nf_exact).p) / sp.Rational(Nf_exact).q
    return num / nf
n = int(sys.argv[2]) if len(sys.argv) > 2 else 240
Aenc = enclose(n)
Benc_lo = 2 * (iv.sqrt(iv.pi / 2) * (1 - iv.mpf('1e-80')) - iv.mpf(1) / 20)   # B >= this: erf(20/sqrt2) > 1 - 1e-80 and (1-e^-200) <= 1
# (A < 0, so a LOWER bound on B gives a LOWER bound on the ratio -48 pi A B)
ratio_enc = -48 * iv.pi * Aenc * Benc_lo
out['A_enclosure_n'] = n; out['A_enclosure'] = [mp.nstr(mp.mpf(Aenc.a), 12), mp.nstr(mp.mpf(Aenc.b), 12)]
out['ratio_enclosure_rigorous'] = [mp.nstr(mp.mpf(ratio_enc.a), 8), mp.nstr(mp.mpf(ratio_enc.b), 8)]
out['certified_violation'] = bool(mp.mpf(ratio_enc.a) > 1)
print(json.dumps(out, indent=1)); json.dump(out, open(sys.argv[1], 'w'), indent=1)
