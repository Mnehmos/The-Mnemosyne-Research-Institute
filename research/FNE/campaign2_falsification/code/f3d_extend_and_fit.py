#!/usr/bin/env python3
"""F3d: extends f3c (corrected kernel) to larger m and the m_z = 1, 2 azimuthal channels, then fits
log|lambda_min| against mass. Kernel per channel: 2pi exp(-z(1-xx')) I_{m_z}(z s s')."""
import json, sys, time, numpy as np
import mpmath as mp
from f3c_shell_mp import gl
mp.mp.dps = 120

def lam(mass, kappa, n, mz=0):
    mass = mp.mpf(mass); P = mp.mpf(kappa) * mass; E = mp.sqrt(mass ** 2 + P ** 2); z = P ** 2
    x, w = gl(n); s = [mp.sqrt(1 - xi ** 2) for xi in x]; a = [(E - P * xi) / 2 for xi in x]
    M = mp.matrix(n, n)
    for i in range(n):
        for j in range(i, n):
            K = 2 * mp.pi * mp.exp(-z * (1 - x[i] * x[j])) * mp.besseli(mz, z * s[i] * s[j])
            M[i, j] = M[j, i] = mp.sqrt(w[i] * w[j]) * (2 * mp.pi) ** -3 * P ** 2 * (a[i] + a[j]) * mp.sqrt(a[i] * a[j]) / (2 * E) * K
    ev = mp.eigsy(M, eigvals_only=True)
    return float(mp.log10(-min(ev))) if min(ev) < 0 else None, float(max(ev))

if __name__ == '__main__':
    runs = [(5.0, 2.0, 150, 0), (5.0, 2.0, 190, 0), (6.0, 2.0, 180, 0), (6.0, 2.0, 220, 0),
            (5.0, 1.0, 170, 0), (6.0, 1.0, 160, 0), (6.0, 1.0, 200, 0),
            (2.0, 2.0, 70, 1), (2.0, 2.0, 70, 2), (3.0, 2.0, 100, 1), (4.0, 2.0, 130, 1), (3.0, 1.0, 90, 1)]
    out = []
    for mass, kappa, n, mz in runs:
        t0 = time.time(); l10, lmax = lam(mass, kappa, n, mz)
        r = dict(mass=mass, kappa=kappa, n=n, mz=mz, log10_neg_lam_min=l10, lam_max=lmax, sec=round(time.time() - t0, 1))
        out.append(r); print(r, flush=True); json.dump(out, open(sys.argv[1], 'w'), indent=1)
