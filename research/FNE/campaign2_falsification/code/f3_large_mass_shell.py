#!/usr/bin/env python3
"""F3: attack on a proposed exp[-c (m sigma)^4] large-mass suppression of the 4D-smeared free-Dirac T_vv bound.

Trial subspace: one-particle states on a thin momentum shell |p| in [P, P+delta], with P = kappa*m, axially symmetric
(m_z = 0), and a fixed good spinor w in range(A) (normalized spin projection: A U(p) = sqrt(a/E) w).
Smearing: 4D Gaussian, unit SD in t, x, y, z (sigma = 1). On the shell f_t(E-E') -> 1 and the spatial Gaussian
exp(-sigma^2 |p-p'|^2/2) -> exp(-z (1 - cos gamma)) with z = sigma^2 P^2. Leading order in delta:
  Q = (2pi)^-3 P^2 delta (1/(2E)) [a^{3/2} K a^{1/2} + a^{1/2} K a^{3/2}],  a = (E - P cos theta)/2,
where K is diagonal in spherical harmonics (Funk-Hecke): k_l = 4 pi e^{-z} i_l(z) = 4 pi sqrt(pi/(2z)) ive(l+1/2, z).
The arithmetic mean of null frequencies (a+a')/2 couples neighbouring l through cos theta.
Method: exact Legendre-basis matrices of multiplication by a^{1/2}, a^{3/2} (Gauss-Legendre quadrature); Ritz values on
sliding windows of l (a compression, so each value is an attainable expectation, i.e. an upper bound on the infimum).
Reported: Lam(m) = min Ritz value / delta (per unit shell width).
"""
import json, sys
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import ive

def legendre_normed(lmax, x):
    P = np.zeros((lmax + 1, len(x))); P[0] = 1
    if lmax >= 1: P[1] = x
    for l in range(1, lmax):
        P[l + 1] = ((2 * l + 1) * x * P[l] - l * P[l - 1]) / (l + 1)
    return P * np.sqrt((2 * np.arange(lmax + 1) + 1) / 2)[:, None]

def shell_min(mass, kappa, W=10, lmax=None):
    P = kappa * mass; E = np.sqrt(mass ** 2 + P ** 2); z = P ** 2
    lmax = lmax or int(4 * z + 40)
    x, w = leggauss(lmax + 60)
    Pl = legendre_normed(lmax, x)
    a = (E - P * x) / 2
    G1 = (Pl * (w * np.sqrt(a))) @ Pl.T
    G3 = (Pl * (w * a ** 1.5)) @ Pl.T
    l = np.arange(lmax + 1)
    k = 4 * np.pi * np.sqrt(np.pi / (2 * z)) * ive(l + 0.5, z)
    pref = (2 * np.pi) ** -3 * P ** 2 / (2 * E)
    best = (0.0, None)
    for l0 in range(0, lmax + 1 - W):
        s = slice(l0, l0 + W)
        # block of Q restricted to l in [l0, l0+W): (G3 K G1 + G1 K G3)_block with K summed over ALL l (exact action)
        B = G3[s] @ (k[:, None] * G1[:, s]) + G1[s] @ (k[:, None] * G3[:, s])
        B = pref * (B + B.T) / 2
        ev = np.linalg.eigvalsh(B)
        if ev[0] < best[0]:
            best = (ev[0], l0)
    return {'mass': mass, 'kappa': kappa, 'z': z, 'E': E, 'Lam_min_per_delta': best[0], 'l_window_start': best[1],
            'l_over_z': (best[1] / z if best[1] is not None else None), 'lmax': lmax, 'W': W, 'k0': k[0]}

if __name__ == '__main__':
    out = {'rows': []}
    for kappa in [0.5, 1.0, 2.0]:
        for mass in [1, 1.5, 2, 2.5, 3, 3.5, 4, 5, 6]:
            if (kappa * mass) ** 2 > 160: continue
            r = shell_min(mass, kappa)
            out['rows'].append(r); print(r, flush=True)
    # window-size convergence at one point
    out['window_check'] = [shell_min(3.0, 1.0, W=W) for W in (6, 10, 16, 24)]
    print(out['window_check'], flush=True)
    json.dump(out, open(sys.argv[1], 'w'), indent=1, default=float)
