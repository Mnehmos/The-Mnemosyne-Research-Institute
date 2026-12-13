#!/usr/bin/env python3
"""V03: particle-sector (single spin) one-particle T_vv(f) spectrum for ISOTROPIC 4D Gaussian sampling,
|f^(w,K)| = exp(-(w^2+K^2)/2) (sigma = 1), mass m, azimuthal channel m_z.  Independent implementation.
Kernel on L^2(d^3p) (one spin copy after exact spin decoupling, V02 Lemma 1):
  Q(p,p') = (2pi)^-3 (a+a')/2 sqrt(a a'/(E E')) exp(-(E-E')^2/2) exp(-|p-p'|^2/2),  a = (E - p_z)/2.
Channel m_z, spherical (P, x = cos theta):
  Q_mz = (2pi)^-3 (a+a')/2 sqrt(aa'/(EE')) e^{-(E-E')^2/2} * 2pi e^{-(P^2+P'^2)/2 + P P' (x x' + s s')} ive(m_z, P P' s s')
Nystrom on measure P^2 dP dx, symmetric weights."""
import json, sys, time, numpy as np
from scipy.special import ive
from scipy.linalg import eigh

def grid(nP, nx, Pmax, m):
    # P: Gauss-Legendre on [0, Pmax] split at 3
    u, w = np.polynomial.legendre.leggauss(nP // 2)
    P = np.concatenate([1.5 * (u + 1), 3 + (Pmax - 3) / 2 * (u + 1)]); wP = np.concatenate([1.5 * w, (Pmax - 3) / 2 * w])
    x, wx = np.polynomial.legendre.leggauss(nx)
    PP, XX = np.meshgrid(P, x, indexing='ij'); W = np.outer(wP * P ** 2, wx).ravel()
    return PP.ravel(), XX.ravel(), W

def spectrum(m, mz, nP, nx, Pmax):
    P, x, W = grid(nP, nx, Pmax, m); s = np.sqrt(1 - x ** 2); E = np.sqrt(P ** 2 + m ** 2); a = (E - P * x) / 2
    pref = np.sqrt(a / E)
    A = (np.add.outer(a, a) / 2) * np.outer(pref, pref) * np.exp(-np.subtract.outer(E, E) ** 2 / 2)
    Pss = np.outer(P * s, P * s)
    A *= 2 * np.pi * np.exp(-np.add.outer(P ** 2, P ** 2) / 2 + np.outer(P * x, P * x) + Pss) * ive(mz, Pss)
    A *= (2 * np.pi) ** -3
    sw = np.sqrt(W); M = sw[:, None] * A * sw[None, :]
    ev = eigh(M, eigvals_only=True)
    return ev

if __name__ == '__main__':
    out = []
    runs = [(0.0, 0, 40, 24, 10), (0.0, 0, 60, 32, 12), (0.0, 0, 80, 40, 14), (0.0, 1, 60, 32, 12), (0.0, 2, 60, 32, 12),
            (1.0, 0, 60, 32, 12), (1.0, 0, 80, 40, 14), (2.0, 0, 60, 40, 14), (2.0, 0, 80, 56, 16), (2.0, 1, 80, 56, 16)]
    for m, mz, nP, nx, Pmax in runs:
        t0 = time.time(); ev = spectrum(m, mz, nP, nx, Pmax)
        neg = ev[ev < 0]
        r = dict(m=m, mz=mz, nP=nP, nx=nx, Pmax=Pmax, lam_min=float(ev[0]), lam_max=float(ev[-1]),
                 lowest5=[float(v) for v in ev[:5]], tr_neg_resolved=float(neg[neg < -1e-14 * ev[-1]].sum()), sec=round(time.time() - t0, 1))
        out.append(r); print(r, flush=True); json.dump(out, open(sys.argv[1], 'w'), indent=1)
