"""X003: second discretization (quadratic map clustering nodes at a,b->0) and scans in L, su for the full-Fock
4D infimum (S001). Uses channel_matrix/traces from x001 (same physics, different quadrature).
Usage: python3 x003_scan.py OUT.json
"""
import sys, json, time
import numpy as np
from numpy.polynomial.legendre import leggauss
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import x001_full_fock_4d as X
from scipy.special import ive

def grid_sq(Amax, Bmax, na, nb):
    xa, wa = leggauss(na); xb, wb = leggauss(nb)
    s = 0.5*(xa+1); t = 0.5*(xb+1)
    a = Amax*s*s; wa = Amax*2*s*0.5*wa
    b = Bmax*t*t; wb = Bmax*2*t*0.5*wb
    A, B = np.meshgrid(a, b, indexing='ij'); WA, WB = np.meshgrid(wa, wb, indexing='ij')
    a1, b1, w1 = A.ravel(), B.ravel(), (WA*WB).ravel()
    return np.concatenate([a1, -a1]), np.concatenate([b1, -b1]), np.concatenate([w1, w1])

def total(L, su, Amax, Bmax, na, nb, nmax, gridf):
    aa, bb, ww = gridf(Amax, Bmax, na, nb); pos = aa > 0
    tot = dict(full=0.0, part=0.0, anti=0.0, pair_vac=0.0); last = None
    for n in range(nmax+1):
        tr = X.traces(X.channel_matrix(aa, bb, ww, n, L, 1.0, su), pos)
        for k in tot: tot[k] += 2*(1 if n == 0 else 2)*tr[k]
        last = tr['full']
    tot['last_channel_full'] = last
    return tot

if __name__ == '__main__':
    res = dict(discretization_check=[], L_scan=[], su_scan=[])
    t0 = time.time()
    for g, name in [(X.grid, 'linear'), (grid_sq, 'quadratic')]:
        for (Amax, Bmax, na, nb) in [(8, 16, 32, 48), (10, 24, 40, 72)]:
            r = total(1.0, 1.0, Amax, Bmax, na, nb, 10, g); r.update(grid=name, Amax=Amax, Bmax=Bmax, na=na, nb=nb)
            res['discretization_check'].append(r); print(r, f"{time.time()-t0:.0f}s", flush=True)
    for L in [0.5, 0.7, 1.0, 1.5, 2.0, 3.0]:
        Bmax = max(12.0, 14.0/L**2); nb = int(min(110, max(40, 3.2*Bmax)))
        nmax = int(max(8, 12/L))
        r = total(L, 1.0, 8.0, Bmax, 32, nb, nmax, grid_sq); r.update(L=L, Bmax=Bmax, nb=nb, nmax=nmax)
        res['L_scan'].append(r); print(r, f"{time.time()-t0:.0f}s", flush=True)
    for su in [0.25, 0.5, 2.0, 4.0]:
        Bmax = 16.0; nb = int(min(120, max(48, 4*Bmax*su)))
        r = total(1.0, su, 8.0, Bmax, 32, nb, 10, grid_sq); r.update(su=su, Bmax=Bmax, nb=nb)
        res['su_scan'].append(r); print(r, f"{time.time()-t0:.0f}s", flush=True)
    json.dump(res, open(sys.argv[1], 'w'), indent=1)
