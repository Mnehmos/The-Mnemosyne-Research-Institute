"""X024 (S006): minimax for negativity in every null direction. Sector (n, h) of the 4D Gaussian problem (L=1, massless):
T_nu = A M_vv(K_n) + B M_uu(K_m) + C M_uv(K_n, K_m), m = |n - h|, A = 1+2m1+m2, B = 1-2m1+m2, C = 4(1-m2).
V(m1, m2; mu) = sum over sectors of E0(T_nu + mu H). Minimax value = max over (m1, m2) with m1^2 <= m2 <= 1.
Usage: python3 x024_omni.py OUT.json"""
import sys, json, time
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import x001_full_fock_4d as X
from x022_full_tensor import kern, C3
G = (8.0, 20.0, 20, 40)
aa, bb, ww = X.grid(*G); pos = aa > 0; ee = aa + bb; vac = np.diag((~pos).astype(float))
mv = np.sqrt(2*np.abs(aa)*ww); mu_ = np.sign(aa)*np.sqrt(2*np.abs(bb)*ww)
Sa = np.add.outer(aa, aa)/2; Sb = np.add.outer(bb, bb)/2
Kc = {m: kern(aa, bb, m) for m in range(0, 14)}
gg_a = {n: C3*Sa*Kc[n]*np.outer(mv, mv) for n in range(14)}; gg_b = {n: C3*Sb*Kc[n]*np.outer(mv, mv) for n in range(14)}
bb_b = {m: C3*Sb*Kc[m]*np.outer(mu_, mu_) for m in range(14)}; bb_a = {m: C3*Sa*Kc[m]*np.outer(mu_, mu_) for m in range(14)}
sectors = [(0, 1, 2)] + [(n, n-1, 2) for n in range(1, 13)] + [(n, n+1, 2) for n in range(1, 13)]   # (n, m, multiplicity)
def ops(n, m, A, B, Cc):
    return A*gg_a[n] + B*bb_b[m] + Cc*0.5*(gg_b[n] + bb_a[m])
def V(m1, m2, mu, want_state=False):
    A, B, Cc = 1+2*m1+m2, 1-2*m1+m2, 4*(1-m2); tot = 0.0; comp = dict(vv=0.0, uu=0.0, uv=0.0, E=0.0)
    for (n, m, mult) in sectors:
        T = ops(n, m, A, B, Cc) + np.diag(mu*ee)
        lam, Vv = np.linalg.eigh(T); Vo = Vv[:, lam < 0]; Q = Vo@Vo.T - vac
        tot += mult*float(np.sum((T - np.diag(mu*ee))*Q))
        if want_state:
            comp['vv'] += mult*float(np.sum(gg_a[n]*Q)); comp['uu'] += mult*float(np.sum(bb_b[m]*Q))
            comp['uv'] += mult*float(np.sum(0.5*(gg_b[n] + bb_a[m])*Q)); comp['E'] += mult*float(np.sum(ee*np.diag(Q)))
    return (tot, comp) if want_state else tot
def Tkk_map(c):
    vv, uu, uv = c['vv'], c['uu'], c['uv']; th = np.linspace(-1, 1, 2001)
    T = (1+th)**2*vv + (1-th)**2*uu + 4*(1-th**2)*uv
    return float(T.max()), float(th[T.argmax()]), float(T.min())
if __name__ == '__main__':
    out = dict(grid=G, scans=[])
    for mu in [0.0, 1e-3, 1e-4]:
        t0 = time.time(); rows = []
        for m2 in np.linspace(0, 1, 11):
            rows.append(dict(m1=0.0, m2=float(m2), V=V(0.0, float(m2), mu)))
        best = max(rows, key=lambda r: r['V'])
        # refine on m2 (golden section) and test m1 != 0
        lo, hi = max(0, best['m2']-0.1), min(1, best['m2']+0.1)
        for _ in range(18):
            x1 = hi - 0.618*(hi-lo); x2 = lo + 0.618*(hi-lo)
            if V(0.0, x1, mu) > V(0.0, x2, mu): hi = x2
            else: lo = x1
        m2s = 0.5*(lo+hi); vs, comp = V(0.0, m2s, mu, True)
        m1test = [dict(m1=d, m2=m2s, V=V(d, m2s, mu)) for d in (0.05, 0.15) if d*d <= m2s]
        e0v = V(1.0, 1.0, mu)   # pure +z direction: 4 S_vv
        res = dict(mu=mu, coarse=rows, m2_star=m2s, V_star=vs, state=comp, Tkk_max_at_state=Tkk_map(comp), m1_tests=m1test,
                   E0_4Svv=e0v, ratio=vs/e0v, sec=round(time.time()-t0, 1))
        out['scans'].append(res); print({k: v for k, v in res.items() if k != 'coarse'}, flush=True)
        json.dump(out, open(sys.argv[1], 'w'), indent=1)
