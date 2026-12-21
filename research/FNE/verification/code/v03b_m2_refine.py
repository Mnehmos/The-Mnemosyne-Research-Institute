#!/usr/bin/env python3
"""V03b: grid refinement of the m = 2 (and m = 1.5, 2.5) isotropic-4D particle-sector minimum (single spin, m_z = 0),
plus location of the minimizing eigenvector (mean P, mean cos theta)."""
import json, sys, numpy as np
from scipy.linalg import eigh
from v03_iso4d_particle import grid
from scipy.special import ive

def run(m, mz, nP, nx, Pmax):
    P, x, W = grid(nP, nx, Pmax, m); s = np.sqrt(1 - x ** 2); E = np.sqrt(P ** 2 + m ** 2); a = (E - P * x) / 2
    pref = np.sqrt(a / E); Pss = np.outer(P * s, P * s)
    A = (np.add.outer(a, a) / 2) * np.outer(pref, pref) * np.exp(-np.subtract.outer(E, E) ** 2 / 2) \
        * 2 * np.pi * np.exp(-np.add.outer(P ** 2, P ** 2) / 2 + np.outer(P * x, P * x) + Pss) * ive(mz, Pss) * (2 * np.pi) ** -3
    sw = np.sqrt(W); ev, V = eigh(sw[:, None] * A * sw[None, :], subset_by_index=[0, 0])
    v2 = V[:, 0] ** 2
    return float(ev[0]), float(v2 @ P), float(v2 @ x)

if __name__ == '__main__':
    out = []
    for m, nP, nx, Pmax in [(2.0, 80, 56, 16), (2.0, 100, 64, 18), (2.0, 120, 72, 20), (2.0, 140, 80, 20),
                            (1.5, 100, 64, 18), (1.5, 120, 72, 20), (2.5, 120, 72, 20), (2.5, 140, 80, 22)]:
        lam, Pm, xm = run(m, 0, nP, nx, Pmax)
        r = dict(m=m, nP=nP, nx=nx, Pmax=Pmax, lam_min=lam, mean_P=Pm, mean_cos=xm); out.append(r); print(r, flush=True)
        json.dump(out, open(sys.argv[1], 'w'), indent=1)
