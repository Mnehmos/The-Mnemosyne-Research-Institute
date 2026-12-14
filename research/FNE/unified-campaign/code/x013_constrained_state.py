"""X013 (S003): convergence of the momentum-priced infimum E0(mu) at fixed x_perp (L=0, channel 0, one Dirac field, unit widths),
and the particle number N, momentum P and energy S of the optimal (quasi-free) state gamma = 1(M + mu b < 0).
Also the particle-only threshold: smallest mu at which the particle block A + mu b has a negative eigenvalue.
Usage: python3 x013_constrained_state.py OUT.json"""
import sys, json, time
import numpy as np
from numpy.polynomial.legendre import leggauss
C3 = (2*np.pi)**-3
def grid(Amax, Bmax, na, nb):
    xa, wa = leggauss(na); xb, wb = leggauss(nb)
    a = 0.5*Amax*(xa+1); wa = 0.5*Amax*wa; b = 0.5*Bmax*(xb+1); wb = 0.5*Bmax*wb
    A, B = np.meshgrid(a, b, indexing='ij'); WA, WB = np.meshgrid(wa, wb, indexing='ij')
    a1, b1, w1 = A.ravel(), B.ravel(), (WA*WB).ravel()
    return np.concatenate([a1, -a1]), np.concatenate([b1, -b1]), np.concatenate([w1, w1])
def build(aa, bb, ww):   # same matrix as x001.channel_matrix(n=0, L=0), built with fewer temporaries
    meas = np.sqrt(2*np.abs(aa)*ww)
    M = np.subtract.outer(aa, aa); M *= M; M *= -0.5
    D = np.subtract.outer(bb, bb); D *= D; M -= 0.5*D; del D
    np.exp(M, out=M)
    M *= np.add.outer(aa, aa); M *= 0.5*2*np.pi*C3
    M *= meas[:, None]; M *= meas[None, :]
    return M
def state(mu, Amax, Bmax, na, nb):
    t0 = time.time()
    aa, bb, ww = grid(Amax, Bmax, na, nb); pos = aa > 0
    M = build(aa, bb, ww)
    Mp = M + np.diag(mu*bb)
    lam, V = np.linalg.eigh(Mp); del Mp
    occ = lam < 0
    Vo = V[:, occ]; del V
    G = Vo@Vo.T; del Vo                          # gamma, projector on negative eigenspace
    Q = G - np.diag((~pos).astype(float))        # gamma - P_-
    S = float(np.sum(M*Q))                       # Tr(M Q)  (both symmetric)
    P = float(np.sum(bb*np.diag(Q)))             # Tr(b Q): normal-ordered momentum, >= 0
    Np = float(np.trace(G[np.ix_(pos, pos)]))    # particles
    Na = float(np.sum(~pos) - np.trace(G[np.ix_(~pos, ~pos)]))   # antiparticles (holes)
    E0 = S + mu*P
    return dict(mu=mu, Amax=Amax, Bmax=Bmax, na=na, nb=nb, E0=2*E0, S=2*S, P=2*P, N=2*(Np+Na), Npart=2*Np, Nanti=2*Na,
                sec=round(time.time()-t0, 1))   # factor 2 = spins
def particle_min(mu, Amax, Bmax, na, nb):
    aa, bb, ww = grid(Amax, Bmax, na, nb); pos = aa > 0
    a, b, w = aa[pos], bb[pos], ww[pos]
    A = build(a, b, w) + np.diag(mu*b)
    lam = np.linalg.eigvalsh(A)
    return dict(mu=mu, Bmax=Bmax, nb=nb, lam_min=float(lam[0]), part=2*float(lam[lam < 0].sum()))
if __name__ == '__main__':
    out = dict(conv=[], particle=[])
    # particle-only threshold first (cheap)
    for mu in [1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5]:
        for (Bmax, nb) in [(4.0, 60), (16.0, 120)]:
            r = particle_min(mu, 8.0, Bmax, 24, nb); out['particle'].append(r); print('part', r, flush=True)
    for (mu, Bmax, nb, na) in [(1.0, 14.0, 59, 24), (1.0, 14.0, 100, 16), (1.0, 28.0, 120, 16),
                               (0.25, 56.0, 200, 16), (0.25, 56.0, 300, 16), (0.25, 30.0, 200, 16),
                               (0.125, 112.0, 300, 16), (0.125, 60.0, 300, 16)]:
        r = state(mu, 8.0, Bmax, na, nb); out['conv'].append(r); print(r, flush=True)
        json.dump(out, open(sys.argv[1], 'w'), indent=1)
