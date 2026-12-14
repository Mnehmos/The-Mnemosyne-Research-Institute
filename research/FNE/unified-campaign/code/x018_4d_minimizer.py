"""X018 (S004): properties of the exact 4D minimizer gamma = 1(M<0) (Gaussian v, u, transverse width L=1, massless, both spins):
per angular channel n (multiplicity 2 for n>0), S = Tr(MQ) (= E0), particle number N, P_v = Tr(aQ), P_u = Tr(bQ) (signed a, b, so both
charges count positively), on two momentum grids, to see whether N and the energy E = P_u + P_v converge.
Usage: python3 x018_4d_minimizer.py OUT.json"""
import sys, json, time
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import x001_full_fock_4d as X
def channel(n, Amax, Bmax, na, nb, L=1.0):
    aa, bb, ww = X.grid(Amax, Bmax, na, nb); pos = aa > 0
    M = X.channel_matrix(aa, bb, ww, n, L, 1.0, 1.0)
    lam, V = np.linalg.eigh(M); Vo = V[:, lam < 0]
    gd = np.sum(Vo*Vo, 1); vac = (~pos).astype(float); qd = gd - vac
    S = float(np.sum(lam[lam < 0]) - np.trace(M[np.ix_(~pos, ~pos)]))
    N = float(np.sum(gd[pos]) + np.sum(1-gd[~pos]))
    return dict(n=n, S=S, N=N, Pv=float(np.sum(aa*qd)), Pu=float(np.sum(bb*qd)))
out = []
for (Amax, Bmax, na, nb) in [(8.0, 20.0, 24, 48), (12.0, 40.0, 32, 90)]:
    t0 = time.time(); tot = dict(S=0.0, N=0.0, Pv=0.0, Pu=0.0); rows = []
    for n in range(0, 13):
        r = channel(n, Amax, Bmax, na, nb); rows.append(r); m = 2*(1 if n == 0 else 2)
        for k in tot: tot[k] += m*r[k]
    res = dict(Amax=Amax, Bmax=Bmax, na=na, nb=nb, total=tot, channels=rows, sec=round(time.time()-t0, 1))
    out.append(res); print(res['total'], res['sec'], flush=True); json.dump(out, open(sys.argv[1], 'w'), indent=1)
