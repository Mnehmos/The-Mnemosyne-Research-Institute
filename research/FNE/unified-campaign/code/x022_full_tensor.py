"""X022 (S005): v-u block of the smeared stress tensor in the K019 states (4D Gaussian, L=1, massless, both helicities).
Overlaps (X021): good-good 2 sqrt|aa'| with transverse channel kernel K_n; bad-bad sgn(a)sgn(a') 2 sqrt|bb'| with K_{n-h}.
  M_vv = C3 (a+a')/2 K_n mv mv',  M_uu = C3 (b+b')/2 K_m mu mu',  M_uv = [C3 (b+b')/2 K_n mv mv' + C3 (a+a')/2 K_m mu mu']/2,
  mv = sqrt(2|a| w), mu = sgn(a) sqrt(2|b| w), m = n -+ 1 by helicity. Channel n state Q_n is shared by both helicities and by -n.
S_tt = S_vv + S_uu + 2 S_uv (smeared energy density), S_zz = S_vv + S_uu - 2 S_uv.
Usage: python3 x022_full_tensor.py OUT.json"""
import sys, json, time
import numpy as np
from scipy.special import ive
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import x001_full_fock_4d as X
C3 = (2*np.pi)**-3
def kern(aa, bb, m, L=1.0):
    r = np.sqrt(4*aa*bb); da = np.subtract.outer(aa, aa); db = np.subtract.outer(bb, bb)
    return 2*np.pi*np.exp(-da*da/2 - db*db/2 - L*L*np.subtract.outer(r, r)**2/2)*ive(abs(m), L*L*np.outer(r, r))
def blocks(aa, bb, ww, n):
    mv = np.sqrt(2*np.abs(aa)*ww); mu = np.sign(aa)*np.sqrt(2*np.abs(bb)*ww)
    Kn = kern(aa, bb, n); Sa = np.add.outer(aa, aa)/2; Sb = np.add.outer(bb, bb)/2
    Mvv = C3*Sa*Kn*np.outer(mv, mv); Muv_g = C3*Sb*Kn*np.outer(mv, mv)
    ms = [abs(n-1), n+1] if n > 0 else [1]
    out = []
    for m in ms:
        Km = kern(aa, bb, m)
        out.append((C3*Sb*Km*np.outer(mu, mu), 0.5*(Muv_g + C3*Sa*Km*np.outer(mu, mu))))
    return Mvv, out
def run(mu_, g, nmax=12):
    aa, bb, ww = X.grid(*g); pos = aa > 0; ee = aa + bb; vac = np.diag((~pos).astype(float))
    tot = dict(vv=0.0, uu=0.0, uv=0.0, E=0.0)
    for n in range(nmax+1):
        Mvv, uu_uv = blocks(aa, bb, ww, n)
        lam, V = np.linalg.eigh(Mvv + np.diag(mu_*ee)) if mu_ is not None else (None, None)
        Vo = V[:, lam < 0]; Q = Vo@Vo.T - vac
        mult_v = 2*(1 if n == 0 else 2)               # helicity x (+-n)
        tot['vv'] += mult_v*float(np.sum(Mvv*Q)); tot['E'] += mult_v*float(np.sum(ee*np.diag(Q)))
        # S_uu, S_uv: n=0 -> both helicities use K_1 (factor 2); n>0 -> 2 x [K_{n-1} + K_{n+1}]
        for (Muu, Muv) in uu_uv:
            tot['uu'] += 2*float(np.sum(Muu*Q)); tot['uv'] += 2*float(np.sum(Muv*Q))
        # Muv's good-good half is helicity independent; the formula above counts it once per (h, +-n) pair as required
    tot['tt'] = tot['vv'] + tot['uu'] + 2*tot['uv']; tot['zz'] = tot['vv'] + tot['uu'] - 2*tot['uv']
    return tot
def e0_check(g, nmax=12):
    aa, bb, ww = X.grid(*g); pos = aa > 0; vac = np.diag((~pos).astype(float))
    ev, eu = 0.0, 0.0
    for n in range(nmax+1):
        Mvv, uu_uv = blocks(aa, bb, ww, n)
        def e0(M):
            lam, V = np.linalg.eigh(M); Vo = V[:, lam < 0]; return float(np.sum(M*(Vo@Vo.T - vac)))
        ev += 2*(1 if n == 0 else 2)*e0(Mvv)
        for (Muu, _) in uu_uv: eu += 2*e0(Muu)
    return dict(E0_vv=ev, E0_uu=eu)
if __name__ == '__main__':
    out = dict(sym_check=None, states=[])
    t0 = time.time(); out['sym_check'] = e0_check((12.0, 12.0, 24, 24)); print('sym', out['sym_check'], round(time.time()-t0, 1), flush=True)
    for mu_ in [1e-1, 1e-3, 1e-4, 1e-5]:
        for g in [(8.0, 20.0, 20, 40), (12.0, 30.0, 28, 64)]:
            t0 = time.time(); r = run(mu_, g); r.update(mu=mu_, grid=g, sec=round(time.time()-t0, 1))
            out['states'].append(r); print(r, flush=True); json.dump(out, open(sys.argv[1], 'w'), indent=1)
