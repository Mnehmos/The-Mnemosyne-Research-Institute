"""X024b (S006): checks of the X024 minimax. Env XG = grid 'Amax,Bmax,na,nb', XL = transverse width L.
mode conv: V and state at m2 in {0.25, 0.2675, 0.285}, mu = 1e-3.  mode iso: m2 scan (11 pts + golden) at mu = 1e-3 for given L,
to test whether an isotropic sampling (L = 1/sqrt2) puts the worst weighting at m2 = 1/3 as symmetry demands.
Usage: XG=... XL=... python3 x024b_checks.py MODE OUT.json"""
import os, sys, json
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import x001_full_fock_4d as X
from x022_full_tensor import kern, C3
g = os.environ.get('XG', '8,20,20,40').split(','); G = (float(g[0]), float(g[1]), int(g[2]), int(g[3])); L = float(os.environ.get('XL', '1'))
aa, bb, ww = X.grid(*G); pos = aa > 0; ee = aa + bb; vac = np.diag((~pos).astype(float))
mv = np.sqrt(2*np.abs(aa)*ww); mu_ = np.sign(aa)*np.sqrt(2*np.abs(bb)*ww)
Sa = np.add.outer(aa, aa)/2; Sb = np.add.outer(bb, bb)/2
Kc = {m: kern(aa, bb, m, L) for m in range(14)}
gg_a = {n: C3*Sa*Kc[n]*np.outer(mv, mv) for n in range(14)}; gg_b = {n: C3*Sb*Kc[n]*np.outer(mv, mv) for n in range(14)}
bb_b = {m: C3*Sb*Kc[m]*np.outer(mu_, mu_) for m in range(14)}; bb_a = {m: C3*Sa*Kc[m]*np.outer(mu_, mu_) for m in range(14)}
sectors = [(0, 1, 2)] + [(n, n-1, 2) for n in range(1, 13)] + [(n, n+1, 2) for n in range(1, 13)]
def V(m1, m2, mu, want=False):
    A, B, Cc = 1+2*m1+m2, 1-2*m1+m2, 4*(1-m2); tot = 0.0; c = dict(vv=0.0, uu=0.0, uv=0.0, E=0.0)
    for (n, m, mult) in sectors:
        T0 = A*gg_a[n] + B*bb_b[m] + Cc*0.5*(gg_b[n] + bb_a[m]); lam, Vv = np.linalg.eigh(T0 + np.diag(mu*ee))
        Vo = Vv[:, lam < 0]; Q = Vo@Vo.T - vac; tot += mult*float(np.sum(T0*Q))
        if want:
            c['vv'] += mult*float(np.sum(gg_a[n]*Q)); c['uu'] += mult*float(np.sum(bb_b[m]*Q))
            c['uv'] += mult*float(np.sum(0.5*(gg_b[n] + bb_a[m])*Q)); c['E'] += mult*float(np.sum(ee*np.diag(Q)))
    return (tot, c) if want else tot
def tkk(c):
    th = np.linspace(-1, 1, 2001); T = (1+th)**2*c['vv'] + (1-th)**2*c['uu'] + 4*(1-th**2)*c['uv']
    return float(T.max()), float(th[T.argmax()]), float(T.min())
mode, out = sys.argv[1], sys.argv[2]; res = dict(grid=G, L=L, mode=mode, rows=[])
if mode == 'conv':
    for m2 in (0.25, 0.2675, 0.285):
        v, c = V(0.0, m2, 1e-3, True); res['rows'].append(dict(m2=m2, V=v, state=c, Tkk=tkk(c))); print(res['rows'][-1], flush=True)
else:
    rows = [dict(m2=float(x), V=V(0.0, float(x), 1e-3)) for x in np.linspace(0, 1, 11)]; best = max(rows, key=lambda r: r['V'])
    lo, hi = max(0, best['m2']-0.1), min(1, best['m2']+0.1)
    for _ in range(14):
        x1 = hi - 0.618*(hi-lo); x2 = lo + 0.618*(hi-lo)
        if V(0.0, x1, 1e-3) > V(0.0, x2, 1e-3): hi = x2
        else: lo = x1
    m2s = 0.5*(lo+hi); v, c = V(0.0, m2s, 1e-3, True)
    res.update(coarse=rows, m2_star=m2s, V_star=v, state=c, Tkk=tkk(c), m1_005=V(0.05, m2s, 1e-3), E0_4Svv=V(1.0, 1.0, 1e-3))
    print({k: res[k] for k in ('L', 'm2_star', 'V_star', 'state', 'Tkk', 'm1_005', 'E0_4Svv')}, flush=True)
json.dump(res, open(out, 'w'), indent=1)
