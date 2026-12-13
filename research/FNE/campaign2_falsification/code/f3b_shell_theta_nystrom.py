#!/usr/bin/env python3
"""F3b: thin-shell trial subspace (see f3), computed by Nystrom quadrature in x = cos(theta) per azimuthal channel m_z.
Kernel on L^2(dOmega) restricted to e^{i m_z phi}:
  Q(x,x') = (2pi)^-3 P^2 delta (a+a') sqrt(aa') / (2E) * K_mz(x,x'),
  K_mz(x,x') = 2pi exp(-z(1 - x x' - s s')) ive(m_z, z s s'),   s = sqrt(1-x^2), z = sigma^2 P^2.
Double precision; reported only where |lambda_min| > 1e-11 * lambda_max (well-conditioned regime).
f3 (l-basis sliding windows) FAILED (rounding-dominated, window-dependent) and is kept as f3_FAILED_lbasis_windows.json.
"""
import json, sys
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import ive

def lam(mass, kappa, mz=0, n=None):
    P = kappa * mass; E = np.sqrt(mass ** 2 + P ** 2); z = P ** 2
    n = n or int(60 + 12 * np.sqrt(z) + 2 * z)
    x, w = leggauss(n); s = np.sqrt(1 - x * x)
    a = (E - P * x) / 2
    K = 2 * np.pi * np.exp(-z * (1 - np.outer(x, x) - np.outer(s, s))) * ive(mz, z * np.outer(s, s))
    Q = (2 * np.pi) ** -3 * P ** 2 * (a[:, None] + a[None, :]) * np.sqrt(np.outer(a, a)) / (2 * E) * K
    M = np.sqrt(w)[:, None] * Q * np.sqrt(w)[None, :]
    ev = np.linalg.eigvalsh(M)
    return ev[0], ev[-1], n

if __name__ == '__main__':
    out = {'rows': [], 'convergence': []}
    for kappa in [0.5, 1.0, 2.0]:
        for mass in [0.5, 1, 1.5, 2, 2.5, 3, 3.5, 4, 5, 6, 8]:
            best = None
            for mz in range(0, 4):
                lmin, lmax, n = lam(mass, kappa, mz)
                rec = {'mass': mass, 'kappa': kappa, 'mz': mz, 'z': (kappa * mass) ** 2, 'lam_min_per_delta': lmin,
                       'lam_max_per_delta': lmax, 'rel': lmin / lmax, 'n': n,
                       'resolved': bool(lmin < -1e-11 * lmax)}
                out['rows'].append(rec)
                if best is None or lmin < best['lam_min_per_delta']: best = rec
            print(best, flush=True)
    for n in [80, 120, 200, 320]:
        out['convergence'].append({'n': n, 'lam_min': lam(2.0, 1.0, 0, n)[0], 'lam_min_m3k2': lam(3.0, 2.0, 0, n)[0]})
    print(out['convergence'])
    json.dump(out, open(sys.argv[1], 'w'), indent=1, default=float)
