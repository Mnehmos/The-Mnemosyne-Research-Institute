#!/usr/bin/env python3
"""V08: checks of supporting formulas in FNE-005 (12 Dec 2026) and CII-04 (12 Dec 2026).
 (a) pair spin sum  sum_{r,l} |U_r(p)^dag (1 - alpha.n) V_l(q)|^2  vs  2 lam_p lam_q/(E_p E_q),  lam = E - n.p
 (b) pair phase-space reduction  int d3p d3q delta^4(P-p-q) (lam_p-lam_q)^2/4 * 2 lam_p lam_q/(E_p E_q)
       = (pi/4)(k.P)^4 b^3 (1/3 - b^2/5),  b = sqrt(1-4m^2/P^2)   [lab-frame numerical integration, random P, m]
 (c) C_w = 1/(240 pi^2) from (2/15)(2pi)^3 * pi/(4 (2pi)^6)   [exact]
 (d) optimal compact gate: FT of g*(t) = (8/(3pi))(1-t^2)_+^{3/2} is 8 J_2(x)/x^2 and I[g*] = int_0^inf x^3 |g*^|^2 = 16;
     comparison values of I for other normalized gates on [-1,1]
 (e) L(u) = 2 int_0^inf x^3 e^{-x^2} cos(ux) dx: zeros and maximum quoted in FNE-005 p.6
 (f) CII-04: b(n) = -(n_z/2) L_n P L_{-n}: |b|_HS^2 = n_z^2 (1-n_z^2)/8, int |b|^2 dOmega = pi/15,
     and the vacuum constant 1/(3840 pi^2)."""
import json, sys, numpy as np, mpmath as mp, sympy as sp
from scipy import integrate, special, optimize
out = {}
s = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
Z2, I2 = np.zeros((2, 2)), np.eye(2)
al = [np.block([[Z2, si], [si, Z2]]) for si in s]; beta = np.block([[I2, Z2], [Z2, -I2]]); I4 = np.eye(4)
H = lambda p, m: sum(al[i] * p[i] for i in range(3)) + beta * m
rng = np.random.default_rng(7)
# (a)
err = 0.0
for _ in range(50):
    m = rng.uniform(0, 2); p, q = rng.normal(size=3) * 2, rng.normal(size=3) * 2
    n = rng.normal(size=3); n /= np.linalg.norm(n)
    Ep, Eq = np.sqrt(p @ p + m * m), np.sqrt(q @ q + m * m)
    Pp = (I4 + H(p, m) / Ep) / 2; Pv = (I4 - H(-q, m) / Eq) / 2          # electron at p; negative-energy at -q
    Mk = I4 - sum(al[i] * n[i] for i in range(3))
    lhs = np.trace(Mk @ Pv @ Mk @ Pp).real
    lp, lq = Ep - n @ p, Eq - n @ q
    err = max(err, abs(lhs - 2 * lp * lq / (Ep * Eq)))
out['a_spin_sum_max_err'] = err
# (b)
def lab_integral(P0, K, m, n, N=120):
    # int d3p d3q delta(P0-Ep-Eq) delta3(K-p-q) g ; q = K - p ; integrate over directions of p, radial root
    xs, ws = np.polynomial.legendre.leggauss(N)
    tot = 0.0
    for c, wc in zip(xs, ws):
        for phi in np.linspace(0, 2 * np.pi, 2 * N, endpoint=False):
            d = np.array([np.sqrt(1 - c * c) * np.cos(phi), np.sqrt(1 - c * c) * np.sin(phi), c])
            f = lambda r: np.sqrt(r * r + m * m) + np.sqrt((K - r * d) @ (K - r * d) + m * m) - P0
            rmax = P0 + np.linalg.norm(K)
            rs = np.linspace(0, rmax, 400); vals = [f(r) for r in rs]
            for i in range(len(rs) - 1):
                if vals[i] * vals[i + 1] < 0:
                    r = optimize.brentq(f, rs[i], rs[i + 1], xtol=1e-14)
                    p = r * d; q = K - p
                    Ep, Eq = np.sqrt(p @ p + m * m), np.sqrt(q @ q + m * m)
                    dfdr = r / Ep - (d @ q) / Eq
                    lp, lq = Ep - n @ p, Eq - n @ q
                    g = (lp - lq)**2 / 4 * 2 * lp * lq / (Ep * Eq)
                    tot += wc * (2 * np.pi / (2 * N)) * r * r * g / abs(dfdr)
    return tot
rows = []
for (P0, K, m) in [(5.0, np.array([0.3, -0.7, 1.1]), 0.4), (3.0, np.array([0.0, 0.0, 0.0]), 0.0), (4.0, np.array([1.2, 0.5, -2.0]), 0.9)]:
    n = np.array([0.0, 0.0, 1.0])
    P2 = P0 * P0 - K @ K; b = np.sqrt(1 - 4 * m * m / P2); kP = P0 - n @ K
    num = lab_integral(P0, K, m, n); ana = np.pi / 4 * kP**4 * b**3 * (1 / 3 - b * b / 5)
    rows.append({'P0': P0, 'K': K.tolist(), 'm': m, 'numeric': num, 'formula': ana, 'rel_err': abs(num / ana - 1)})
out['b_phase_space'] = rows
# (c)
out['c_Cw'] = str(sp.nsimplify(sp.Rational(2, 15) * (2 * sp.pi)**3 * sp.pi / (4 * (2 * sp.pi)**6)))
# (d)
gs = lambda t: 8 / (3 * np.pi) * (1 - t * t)**1.5
ft_err = max(abs(integrate.quad(lambda t: gs(t) * np.cos(x * t), -1, 1, limit=200)[0] - 8 * special.jv(2, x) / x**2) for x in [0.3, 1.7, 5.0, 12.0])
out['d_ft_max_err'] = ft_err
mp.mp.dps = 20
Iexact = 64 * mp.quadosc(lambda x: mp.besselj(2, x)**2 / x, [0, mp.inf], period=mp.pi)   # closed form 64/(2*2) = 16
out['d_I_gstar_exact_form'] = mp.nstr(Iexact, 12)
def Igate(g):
    Z = integrate.quad(g, -1, 1)[0]
    ghat = lambda x: integrate.quad(lambda t: g(t) * np.cos(x * t), -1, 1, limit=400)[0] / Z
    # I = int_0^inf x^3 ghat^2: integrate to X=200 and report (tails decay at least like x^{-1-2k})
    return integrate.quad(lambda x: x**3 * ghat(x)**2, 0, 200, limit=2000)[0]
out['d_I_comparisons_to_x200'] = {
    'semicircle^3/2 (g*)': Igate(lambda t: (1 - t * t)**1.5),
    '(1-t^2)^2': Igate(lambda t: (1 - t * t)**2),
    'cos^2(pi t/2)^2': Igate(lambda t: np.cos(np.pi * t / 2)**4),
    '(1-t^2)^3': Igate(lambda t: (1 - t * t)**3)}
# (e)
L = lambda u: 2 * integrate.quad(lambda x: x**3 * np.exp(-x * x) * np.cos(u * x), 0, 12, limit=200)[0]
z1 = optimize.brentq(L, 0.8, 1.6); z2 = optimize.brentq(L, 3.0, 5.0)
# null stress along n is proportional to -L(u) (angular factor (1-3cos^2)/2 = -1 at theta=0); its positive peak = -min L
um = optimize.minimize_scalar(L, bounds=(1.3, 3.8), method='bounded', options={'xatol': 1e-10}).x
out['e_L0'] = L(0.0); out['e_zeros'] = [z1, z2]; out['e_argmin_L'] = um; out['e_peak_null_stress_minus_minL'] = -L(um)
out['e_magic_angle_deg'] = float(np.degrees(np.arccos(1 / np.sqrt(3))))
# (f)
P = (I4 - al[2]) / 2
errf = 0.0
for _ in range(40):
    n = rng.normal(size=3); n /= np.linalg.norm(n)
    Ln = (I4 + sum(al[i] * n[i] for i in range(3))) / 2; Lm = (I4 - sum(al[i] * n[i] for i in range(3))) / 2
    bm = -(n[2] / 2) * Ln @ P @ Lm
    errf = max(errf, abs(np.sum(abs(bm)**2) - n[2]**2 * (1 - n[2]**2) / 8))
    errf = max(errf, np.linalg.norm(Ln @ (I4 - P) @ Lm + Ln @ P @ Lm))
out['f_HS_and_sign_identity_max_err'] = errf
x = sp.symbols('x')
out['f_angular_integral'] = str(sp.simplify(2 * sp.pi * sp.integrate(x**2 * (1 - x**2) / 8, (x, -1, 1))))
# V = (2pi)^-6 ||w^||^2 (pi/15) int r^4 |G(2r)|^2 dr, ||w^||^2 = (2pi)^3 ||w||^2, r = omega/2
out['f_vacuum_constant'] = str(sp.simplify((2 * sp.pi)**-6 * (2 * sp.pi)**3 * sp.pi / 15 / 32))
print(json.dumps(out, indent=1, default=float)); json.dump(out, open(sys.argv[1], 'w'), indent=1, default=float)
