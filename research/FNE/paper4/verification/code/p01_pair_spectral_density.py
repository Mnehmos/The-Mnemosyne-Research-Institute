"""P4-01: independent check of the invariant pair spectral density of :T_vv:.

Conventions (shared FNE notation): v = t+z, d_v = (d_t+d_z)/2, A = (1-alpha_z)/2,
T_vv = Re psi^dag A i d_v psi, psi = int d^3k (2pi)^{-3/2} sum_s [b u e^{-ikx} + d^dag v e^{ikx}],
fhat(P) = int f e^{i(P0 t - P.x)}.

Claim checked:
  <0| T(f)^2 |0> = int d^4P/(2pi)^4 |fhat(P)|^2 rho(P),
  rho(P) = theta(P0) theta(P^2-4m^2) (l.P)^4 beta^3 (1/3 - beta^2/5) / (16 pi),
  l.P = (P0 - Pz)/2,  beta = sqrt(1 - 4m^2/P^2).

Route: explicit 4x4 Dirac matrices, spinors from projectors, pair amplitude
  <p s, q s'| T_vv(0) |0> = (1/2)(a_p - a_q) u_s(p)^dag A v_s'(q),
then a direct lab-frame integral over the 2-body phase space (no Lorentz-invariance assumption),
compared with the closed form at boosted, off-axis P and several masses.
"""
import json, sys
import numpy as np
from scipy import integrate, optimize
import sympy as sp

rng = np.random.default_rng(20261213)

# Dirac representation
I2 = np.eye(2); Z2 = np.zeros((2, 2))
sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.array([[1, 0], [0, -1]], complex)
beta_m = np.block([[I2, Z2], [Z2, -I2]]).astype(complex)
alpha = [np.block([[Z2, s], [s, Z2]]) for s in (sx, sy, sz)]
A = (np.eye(4) - alpha[2]) / 2


def Hd(k, m):
    return sum(alpha[i] * k[i] for i in range(3)) + beta_m * m


def spinors(k, m, kind):
    E = np.sqrt(k @ k + m * m)
    if kind == 'u':   # H(k) u = +E u
        w, V = np.linalg.eigh(Hd(k, m)); return V[:, w > 0]
    else:             # H(-k) v = -E v
        w, V = np.linalg.eigh(Hd(-k, m)); return V[:, w < 0]


def lf_a(k, m):
    E = np.sqrt(k @ k + m * m); return (E - k[2]) / 2, E


# 1. spin-summed |u^dag A v|^2 against 2 a_p a_q/(E_p E_q)
maxrel = 0.0
for _ in range(400):
    m = rng.uniform(0, 3) * (rng.random() > 0.2)
    p = rng.normal(size=3) * rng.uniform(0.1, 5); q = rng.normal(size=3) * rng.uniform(0.1, 5)
    U = spinors(p, m, 'u'); Vv = spinors(q, m, 'v')
    s = np.sum(np.abs(U.conj().T @ A @ Vv) ** 2)
    ap, Ep = lf_a(p, m); aq, Eq = lf_a(q, m)
    pred = 2 * ap * aq / (Ep * Eq)
    maxrel = max(maxrel, abs(s - pred) / max(pred, 1e-300))
spin_sum_check = maxrel


# 2. lab-frame phase-space integral
def rho_closed(P, m):
    s = P[0] ** 2 - P[1:] @ P[1:]
    if P[0] <= 0 or s <= 4 * m * m: return 0.0
    b = np.sqrt(1 - 4 * m * m / s); lP = (P[0] - P[3]) / 2
    return lP ** 4 * b ** 3 * (1 / 3 - b ** 2 / 5) / (16 * np.pi)


def rho_lab(P, m):
    """rho(P) = (2pi)^4 (2pi)^-6 int d^3p d^3q delta^4(P-p-q) |M|^2 spin-summed,
    |M|^2 = (1/4)(a_p-a_q)^2 * 2 a_p a_q/(E_p E_q)  (spin sum checked above, but here we use
    the explicit spinor trace again to keep the route independent)."""
    P0 = P[0]; Pv = np.array(P[1:], float)

    def integrand(ct, ph):
        st = np.sqrt(1 - ct * ct); n = np.array([st * np.cos(ph), st * np.sin(ph), ct])
        # solve E(r n) + E(Pv - r n) = P0 for r >= 0
        g = lambda r: np.sqrt(r * r + m * m) + np.sqrt((Pv - r * n) @ (Pv - r * n) + m * m) - P0
        rmax = P0 + np.linalg.norm(Pv) + 1
        if g(0.0) > 0:  # no root along this ray (g increasing eventually)
            # g may be non-monotone; scan
            rs = np.linspace(0, rmax, 400); gs = [g(r) for r in rs]
            roots = [optimize.brentq(g, rs[i], rs[i + 1]) for i in range(len(rs) - 1) if gs[i] * gs[i + 1] < 0]
        else:
            rs = np.linspace(0, rmax, 400); gs = [g(r) for r in rs]
            roots = [optimize.brentq(g, rs[i], rs[i + 1]) for i in range(len(rs) - 1) if gs[i] * gs[i + 1] < 0]
        tot = 0.0
        for r in roots:
            p = r * n; q = Pv - p
            Ep = np.sqrt(r * r + m * m); Eq = np.sqrt(q @ q + m * m)
            dg = r / Ep + (-(q @ n)) / Eq  # d/dr of g
            U = spinors(p, m, 'u'); Vv = spinors(q, m, 'v')
            tr = np.sum(np.abs(U.conj().T @ A @ Vv) ** 2)
            ap = (Ep - p[2]) / 2; aq = (Eq - q[2]) / 2
            tot += r * r / abs(dg) * 0.25 * (ap - aq) ** 2 * tr
        return tot

    # Gauss-Legendre in cos(theta) x trapezoid in phi
    nct, nph = 48, 48
    xs, ws = np.polynomial.legendre.leggauss(nct)
    phs = np.linspace(0, 2 * np.pi, nph, endpoint=False)
    val = 0.0
    for x, w in zip(xs, ws):
        for ph in phs:
            val += w * (2 * np.pi / nph) * integrand(x, ph)
    return val * (2 * np.pi) ** 4 / (2 * np.pi) ** 6


cases = []
for (P, m) in [((3.0, 0.0, 0.0, 0.0), 0.0), ((3.0, 0.4, -0.7, 1.1), 0.0), ((5.0, 1.0, 2.0, -1.5), 0.0),
               ((3.0, 0.0, 0.0, 0.0), 1.0), ((4.0, 0.5, -0.3, 1.2), 1.0), ((6.0, 1.5, 0.5, -2.0), 1.3),
               ((2.2, 0.1, 0.2, 0.3), 1.0)]:
    P = np.array(P); lab = rho_lab(P, m); cl = rho_closed(P, m)
    cases.append(dict(P=P.tolist(), m=m, rho_lab=lab, rho_closed=cl, rel=abs(lab - cl) / cl))
    print(cases[-1], flush=True)

# 3. symbolic: angular integral and large-s expansion
b, c, x = sp.symbols('beta c x', positive=True)
ang = sp.integrate(c ** 2 * (1 - b ** 2 * c ** 2), (c, -1, 1)) * 2 * sp.pi  # dOmega
h = b ** 3 * sp.Rational(1, 3) - b ** 5 / 5
ser = sp.series((sp.sqrt(1 - x)) ** 3 * (sp.Rational(1, 3) - (1 - x) / 5), x, 0, 4)
thr = sp.series(((sp.sqrt(x)) ** 3 * (sp.Rational(1, 3) - x / 5)), x, 0, 3)  # x = beta^2 near threshold
out = dict(spin_sum_max_rel_err=spin_sum_check, cases=cases,
           angular_integral=str(sp.simplify(ang)), expansion_in_x_eq_4m2_over_s=str(ser),
           massless_value='(2/15)/(16 pi) = 1/(120 pi)',
           cft_check='massless: <T_ll(x)T_ll(0)> = 8/pi^4 (l.x)^4/(x^2)^6 => C_T = 2/pi^4 (Osborn-Petkou free Dirac value, RECALLED)',
           note='rho = (l.P)^4 h(beta)/(16 pi), h = beta^3/3 - beta^5/5; h(1)=2/15; h = 2/15 - x^2/4 + O(x^3), x=4m^2/s')
print(out['angular_integral'], out['expansion_in_x_eq_4m2_over_s'])
json.dump(out, open(sys.argv[1], 'w'), indent=1)
