#!/usr/bin/env python3
"""FNE E06: (1) the 3D (u,v,x) asymptotic trace density from the band formula;
(2) the 4D particle-sector constant  int tau(x) dx  (tau = 4D density as a function of x = L^2 b0, sigma = 1);
(3) a direct (non-frozen) 2D Nystrom computation in (a, b) per angular channel, validating the frozen-b method in 4D.

(1)  t3(inf) = 2 (2pi)^-3 * int dxi Tr[ (k_xi)^- ],
     k_xi(a,a') = (aa')^{1/4} (a+a') e^{-(a-a')^2/2} on L^2((xi^2, amax), da). This is independent of L.
(2)  N4(L) = 2 spins * (1/L^2) * int_0^inf tau(x) dx, with tau(x) = t4d(b0 = x, L = 1).
(3)  Channel-n kernel on L^2(da db), exact P = 2 sqrt(ab) (m = 0):
     (a+a') sqrt(aa') e^{-(a-a')^2/2} e^{-(b-b')^2/2} e^{-L^2 (P-P')^2/2} ive(n, L^2 P P') / (4 pi^2)
"""
import json, sys
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import ive
from e02_averaging_dimension import t4d

def t3_inf(amax=8.0, na=80, nxi=60):
    xs, ws = leggauss(nxi)
    xi = np.sqrt(amax) * (xs + 1) / 2; wxi = ws * np.sqrt(amax) / 2   # xi in (0, sqrt(amax)); even in xi -> factor 2
    tot = 0.0
    for x0, wx in zip(xi, wxi):
        lo = x0 ** 2
        xa, wa = leggauss(na); a = lo + (amax - lo) * (xa + 1) / 2; wa = wa * (amax - lo) / 2
        K = (a[:, None] * a[None, :]) ** 0.25 * (a[:, None] + a[None, :]) * np.exp(-(a[:, None] - a[None, :]) ** 2 / 2)
        ev = np.linalg.eigvalsh(np.sqrt(wa)[:, None] * K * np.sqrt(wa)[None, :])
        tot += 2 * wx * (-ev[ev < 0].sum())
    return 2 * (2 * np.pi) ** -3 * tot

def tau_integral():
    xs = np.concatenate([np.linspace(0.002, 0.2, 25), np.linspace(0.25, 3, 40), np.linspace(3.25, 12, 36)])
    taus = np.array([t4d(x, 1.0, amax=7.0, na=70)[0] for x in xs])
    # include [0, 0.002] with tau(0) = t2d
    integral = np.trapezoid(taus, xs) + 0.002 * taus[0]
    return integral, xs.tolist(), taus.tolist()

def direct_4d(L, bmax, na=28, nb=None, amax=6.0):
    nb = nb or int(5 * bmax)
    xa, wa = leggauss(na); a = amax * (xa + 1) / 2; wa = wa * amax / 2
    xb, wb = leggauss(nb); b = bmax * (xb + 1) / 2; wb = wb * bmax / 2
    A_, B_ = [x.ravel() for x in np.meshgrid(a, b, indexing='ij')]
    W_ = (wa[:, None] * wb[None, :]).ravel()
    P = 2 * np.sqrt(A_ * B_)
    base = (A_[:, None] + A_[None, :]) * np.sqrt(A_[:, None] * A_[None, :]) * np.exp(-(A_[:, None] - A_[None, :]) ** 2 / 2) \
        * np.exp(-(B_[:, None] - B_[None, :]) ** 2 / 2) * np.exp(-L ** 2 * (P[:, None] - P[None, :]) ** 2 / 2) / (4 * np.pi ** 2)
    sw = np.sqrt(W_)
    base = sw[:, None] * base * sw[None, :]
    z = L ** 2 * P[:, None] * P[None, :]
    nmax = int(20 + 8 * L * P.max())
    tot = 0.0
    for n in range(nmax + 1):
        ev = np.linalg.eigvalsh(base * ive(n, z))
        tot += (1 if n == 0 else 2) * (-ev[ev < 0].sum())
    return tot

if __name__ == '__main__':
    out = {}
    out['t3_inf_band_formula'] = t3_inf(); print('t3inf', out['t3_inf_band_formula'], flush=True)
    out['t3_inf_band_formula_check'] = t3_inf(amax=10.0, na=100, nxi=80); print(out['t3_inf_band_formula_check'], flush=True)
    I, xs, taus = tau_integral()
    out['tau_integral'] = I; out['tau_x'] = xs; out['tau'] = taus
    out['N4_particle_sector_both_spins_times_L2'] = 2 * I
    print('tau integral', I, flush=True)
    val = []
    for L, bmax in [(1.0, 10.0), (0.7, 18.0)]:
        d = direct_4d(L, bmax)
        # frozen prediction for the same b-range: (1/L^2) int_0^{L^2 bmax} tau
        xs_ = np.linspace(0.0, L * L * bmax, 200)[1:]
        fr = np.trapezoid([t4d(x, 1.0)[0] for x in xs_], xs_) / L ** 2
        val.append({'L': L, 'bmax': bmax, 'direct_negtrace_one_spin': d, 'frozen_prediction': fr})
        print(val[-1], flush=True)
    out['frozen_validation'] = val
    json.dump(out, open(sys.argv[1], 'w'), indent=1, default=float)
