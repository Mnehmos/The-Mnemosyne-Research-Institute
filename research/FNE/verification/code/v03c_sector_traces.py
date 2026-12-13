#!/usr/bin/env python3
"""V03c: particle-sector negative trace Tr(Q^-) of one spin copy, summed over azimuthal channels
(m_z = 0 once, m_z != 0 twice), isotropic 4D Gaussian sigma = 1, masses 0, 0.5, 1, 1.5, 2.
By exact spin decoupling (V02 Lemma 1) and C-invariance of T_vv the particle + antiparticle, both-spin,
no-pair-mixing infimum is 4 * Tr(Q^-_single) -- reported as 'pa4'.
Eigenvalues above -1e-14 * lam_max are dropped as unresolved (reported separately)."""
import json, sys, numpy as np
from scipy.linalg import eigh
from scipy.special import ive
from v03_iso4d_particle import grid

def evs(m, mz, nP, nx, Pmax):
    P, x, W = grid(nP, nx, Pmax, m); s = np.sqrt(1 - x ** 2); E = np.sqrt(P ** 2 + m ** 2); a = (E - P * x) / 2
    pref = np.sqrt(a / E); Pss = np.outer(P * s, P * s)
    A = (np.add.outer(a, a) / 2) * np.outer(pref, pref) * np.exp(-np.subtract.outer(E, E) ** 2 / 2) \
        * 2 * np.pi * np.exp(-np.add.outer(P ** 2, P ** 2) / 2 + np.outer(P * x, P * x) + Pss) * ive(mz, Pss) * (2 * np.pi) ** -3
    sw = np.sqrt(W); return eigh(sw[:, None] * A * sw[None, :], eigvals_only=True)

if __name__ == '__main__':
    out = []
    for m in (0.0, 0.5, 1.0, 1.5, 2.0):
        for (nP, nx, Pmax) in ((60, 40, 14), (90, 56, 18)):
            tot = 0.0; chans = []
            for mz in range(0, 16):
                ev = evs(m, mz, nP, nx, Pmax); thr = -1e-14 * ev[-1]
                t = float(ev[ev < thr].sum()); tot += t * (1 if mz == 0 else 2); chans.append([mz, t, float(ev[0])])
                if mz > 2 and abs(t) < 1e-4 * abs(tot): break
            r = dict(m=m, nP=nP, nx=nx, Pmax=Pmax, single_copy_trace=tot, pa4=4 * tot, lam_min=chans[0][2], channels=chans)
            out.append(r); print({k: v for k, v in r.items() if k != 'channels'}, flush=True)
            json.dump(out, open(sys.argv[1], 'w'), indent=1)
