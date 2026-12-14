"""X027 (S009): 2D Dirac test bed for window regularity and mass suppression.
One-particle grid: composite Gauss-Legendre panels in a on (0, Lam], both sheets (a, b) and (-a, -b), b = m^2/(4a).
M_ij = (1/2pi) (a_i + a_j)/2 F(a_i - a_j) G(b_i - b_j) sqrt(w_i w_j),  F(k) = G(k) = (1 + k^2/(2 nu))^(-nu)  (nu = inf: exp(-k^2/2)).
E0 = full-Fock infimum (x001.traces). FH functional I[f] = int f'^2/(4f) dv for the variance-gamma density (scipy quad).
Usage: python3 x027_2d.py MODE OUT.json"""
import sys, json, time
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import kv, gammaln
from scipy.integrate import quad
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import x001_full_fock_4d as X
def win(k, nu):
    return np.exp(-k*k/2) if nu == np.inf else (1 + k*k/(2*nu))**(-nu)
def grid(Lam, q=6, fine=(0, 1e-4, 1e-3, 1e-2, 0.03, 0.1, 0.25, 0.5)):
    edges = list(fine) + list(np.arange(1.0, Lam + 1e-9, 1.0)); x, w = leggauss(q); A = []; W = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        A.append(lo + (hi-lo)*(x+1)/2); W.append((hi-lo)*w/2)
    a = np.concatenate(A); w = np.concatenate(W); return a, w
def E0(nu, Lam, m=0.0, q=6, want_state=False):
    a1, w1 = grid(Lam, q); aa = np.concatenate([a1, -a1]); ww = np.concatenate([w1, w1])
    bb = (m*m/4)/aa if m > 0 else 0*aa; pos = aa > 0
    M = (1/(2*np.pi))*0.5*np.add.outer(aa, aa)*win(np.subtract.outer(aa, aa), nu)*win(np.subtract.outer(bb, bb), nu)*np.sqrt(np.outer(ww, ww))
    t = X.traces(M, pos); return dict(nu=nu, Lam=Lam, m=m, n=len(a1), full=t['full'], part=t['part'], anti=t['anti'])
def dens(v, nu):
    if nu == np.inf: return np.exp(-v*v/2)/np.sqrt(2*np.pi)
    al = np.sqrt(2*nu); x = al*abs(v) + 1e-300; s = nu - 0.5
    return float(np.exp(np.log(al) + s*np.log(x) + np.log(kv(s, x)) - 0.5*np.log(np.pi) - gammaln(nu) - s*np.log(2)))
def FH(nu):
    if nu == np.inf: return 0.25   # Gaussian SD 1: int v^2 f/4 = 1/4
    h = 1e-6
    def integrand(v):
        f = dens(v, nu); fp = (dens(v+h, nu) - dens(v-h, nu))/(2*h); return fp*fp/(4*f)
    val = 2*(quad(integrand, 1e-7, 1, limit=400)[0] + quad(integrand, 1, 60, limit=400)[0]); return val
if __name__ == '__main__':
    mode, out = sys.argv[1], sys.argv[2]; res = []
    if mode == 'calib':
        for nu in [np.inf, 4.0, 2.0, 1.25, 1.0]:
            I = FH(nu); rows = [E0(nu, L) for L in (25, 50, 100, 200)]
            r = dict(nu=str(nu), FH_I=I, FH_bound=-I/(12*np.pi), rows=rows, kappa=[x['full']/(-I/(12*np.pi)) for x in rows])
            res.append(r); print(json.dumps(r), flush=True); json.dump(res, open(out, 'w'), indent=1)
    elif mode == 'diverge':
        for nu in [0.6, 0.75, 0.9]:
            rows = [E0(nu, L) for L in (25, 50, 100, 200, 400)]; r = dict(nu=nu, rows=rows)
            res.append(r); print(json.dumps(r), flush=True); json.dump(res, open(out, 'w'), indent=1)
    elif mode == 'mass':
        for nu in [np.inf, 4.0, 2.0, 1.25]:
            rows = [E0(nu, 200, m) for m in (0.0, 0.5, 1, 2, 4, 8, 16)]; r = dict(nu=str(nu), rows=rows)
            res.append(r); print(json.dumps(r), flush=True); json.dump(res, open(out, 'w'), indent=1)
