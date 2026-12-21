#!/usr/bin/env python3
"""V03d: independent full-Fock (BdG) infimum of T_vv(f), isotropic 4D Gaussian (sigma = 1), mass m, INCLUDING pair creation.
Per spin copy (Lemma 1) and azimuthal channel m_z, one-particle space h+ (+) h- on the (P, x) grid:
  M = [[Q+, B], [B^T, -Q-]],   Q- = Q+ (C-invariance of T_vv, PROOFS Cor 1a),
  B(P,x;Q,x') = (2pi)^-3 ((a_p - a_q)/2) sqrt(a_p a_q/(E_p E_q)) e^{-(E_p+E_q)^2/2}
                * 2pi e^{-(P^2+Q^2)/2 - P Q x x'} I_{m_z}(P Q s s')      [|p+q|^2 with p.q = PQ(xx' + ss' cos dphi)]
  (the (-1)^{m_z} channel sign and spinor phases are spectrum-neutral: conjugation by diag(1,-1)).
Ground energy (Lemma 2, finite dimension):  E0 = -Tr(P+ M^- P+) - Tr(P- M^+ P-)   (no divergent sea subtraction).
Also reports the particle+antiparticle-only value 2 * (-Tr Q+^-) for the same grid, so pair_extra = E0 - that."""
import json, sys, time, numpy as np
from scipy.linalg import eigh
from scipy.special import ive
from v03_iso4d_particle import grid

def blocks(m, mz, nP, nx, Pmax):
    P, x, W = grid(nP, nx, Pmax, m); s = np.sqrt(1 - x ** 2); E = np.sqrt(P ** 2 + m ** 2); a = (E - P * x) / 2
    r = np.sqrt(a / E); Pss = np.outer(P * s, P * s); c3 = (2 * np.pi) ** -3 * 2 * np.pi
    Q = c3 * (np.add.outer(a, a) / 2) * np.outer(r, r) * np.exp(-np.subtract.outer(E, E) ** 2 / 2) \
        * np.exp(-np.add.outer(P ** 2, P ** 2) / 2 + np.outer(P * x, P * x) + Pss) * ive(mz, Pss)
    B = c3 * (np.subtract.outer(a, a) / 2) * np.outer(r, r) * np.exp(-np.add.outer(E, E) ** 2 / 2) \
        * np.exp(-np.add.outer(P ** 2, P ** 2) / 2 - np.outer(P * x, P * x) + Pss) * ive(mz, Pss)
    sw = np.sqrt(W)
    return sw[:, None] * Q * sw[None, :], sw[:, None] * B * sw[None, :]

def channel(m, mz, nP, nx, Pmax):
    Q, B = blocks(m, mz, nP, nx, Pmax); n = Q.shape[0]
    M = np.block([[Q, B], [B.T, -Q]])
    lam, V = eigh(M)
    wp = (V[:n] ** 2).sum(0); wm = 1 - wp
    E0 = -(np.where(lam < 0, -lam, 0) * wp).sum() - (np.where(lam > 0, lam, 0) * wm).sum()
    lq = eigh(Q, eigvals_only=True); thr = -1e-14 * lq[-1]
    pa = 2 * lq[lq < thr].sum()                                     # particle + antiparticle, no pair mixing
    return float(E0), float(pa), float(np.abs(B).max())

if __name__ == '__main__':
    out = []
    for m in [float(v) for v in sys.argv[2].split(',')]:
        for (nP, nx, Pmax) in [(48, 32, 12), (64, 40, 14)]:
            t0 = time.time(); tot = tot_pa = 0.0; ch = []
            for mz in range(0, 14):
                E0, pa, bmax = channel(m, mz, nP, nx, Pmax); mult = 1 if mz == 0 else 2
                tot += mult * E0; tot_pa += mult * pa; ch.append([mz, E0, pa])
                if mz > 2 and abs(E0) < 1e-4 * abs(tot): break
            r = dict(m=m, nP=nP, nx=nx, Pmax=Pmax, E0_both_spins=2 * tot, pa_both_spins=2 * tot_pa,
                     pair_extra=2 * (tot - tot_pa), pair_fraction=(tot - tot_pa) / tot, channels=ch, sec=round(time.time() - t0))
            out.append(r); print({k: v for k, v in r.items() if k != 'channels'}, flush=True)
            json.dump(out, open(sys.argv[1], 'w'), indent=1)
