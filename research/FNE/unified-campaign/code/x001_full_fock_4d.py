"""X001: full-Fock infimum of Gaussian 4D-smeared free massless Dirac T_vv (FNE campaign S001).

Uniform light-front reduction (H1.4): one-particle space L^2(da d^2p_perp) x C^2 over a in R minus {0}; a<0 are
negative-frequency modes (vacuum fills them). b = p_perp^2/(4a) (m = 0), same sign as a.
M(k,k') = (2pi)^-3 (a+a')/2 F(a-a') G(b-b') H(p_perp - p_perp'),
F = exp(-sv^2 x^2/2), G = exp(-su^2 x^2/2), H = exp(-L^2 |x|^2/2)  (unit-normalized Gaussian densities, SDs sv, su, L).
Angular channel n: H -> 2pi exp(-L^2 (r^2+r'^2)/2) I_n(L^2 r r'); measure d^2p = r dr dphi, r dr = 2|a| db at fixed a.
Infimum over all quasi-free (hence all, for a quadratic form) states, normal-ordered w.r.t. vacuum P_-:
E0 = -Tr(P+ M^- P+) - Tr(P- M^+ P-).   Particle-only: -Tr((P+ M P+)^-).  Antiparticle-only: -Tr((P- M P-)^+).
Spin: identity on C^2 -> factor 2. Channels +-n equal.
Usage: python3 x001_full_fock_4d.py OUT.json [L] [Amax] [Bmax] [na] [nb] [nmax]
"""
import sys, json, time
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import ive

def grid(Amax, Bmax, na, nb):
    xa, wa = leggauss(na); xb, wb = leggauss(nb)
    a = 0.5*Amax*(xa+1); wa = 0.5*Amax*wa
    b = 0.5*Bmax*(xb+1); wb = 0.5*Bmax*wb
    A, B = np.meshgrid(a, b, indexing='ij'); WA, WB = np.meshgrid(wa, wb, indexing='ij')
    a1, b1, w1 = A.ravel(), B.ravel(), (WA*WB).ravel()
    # both sheets: (a,b) and (-a,-b)
    aa = np.concatenate([a1, -a1]); bb = np.concatenate([b1, -b1]); ww = np.concatenate([w1, w1])
    return aa, bb, ww

def channel_matrix(aa, bb, ww, n, L, sv=1.0, su=1.0):
    r = np.sqrt(4*aa*bb)
    da = aa[:, None]-aa[None, :]; db = bb[:, None]-bb[None, :]
    z = L*L*np.outer(r, r)
    expo = -sv*sv*da*da/2 - su*su*db*db/2 - L*L*(r[:, None]-r[None, :])**2/2
    K = 2*np.pi*np.exp(expo)*ive(n, z)
    meas = np.sqrt(2*np.abs(aa)*ww)
    M = (2*np.pi)**-3*0.5*(aa[:, None]+aa[None, :])*K*np.outer(meas, meas)
    return M

def traces(M, pos):
    lam, V = np.linalg.eigh(M)
    wp = (V[pos, :]**2).sum(0); wm = 1-wp
    t_pp = np.sum(np.where(lam < 0, -lam, 0)*wp)       # Tr(P+ M^- P+)
    t_mm = np.sum(np.where(lam > 0, lam, 0)*wm)        # Tr(P- M^+ P-)
    lp = np.linalg.eigvalsh(M[np.ix_(pos, pos)]); lm = np.linalg.eigvalsh(M[np.ix_(~pos, ~pos)])
    return dict(full=-(t_pp+t_mm), part=float(lp[lp < 0].sum()), anti=float(-lm[lm > 0].sum()),
                pair_vac=float((M[np.ix_(pos, ~pos)]**2).sum()))

def run(L=1.0, Amax=8.0, Bmax=20.0, na=40, nb=80, nmax=12):
    aa, bb, ww = grid(Amax, Bmax, na, nb); pos = aa > 0
    out = dict(L=L, Amax=Amax, Bmax=Bmax, na=na, nb=nb, nmax=nmax, channels=[])
    tot = dict(full=0.0, part=0.0, anti=0.0, pair_vac=0.0)
    for n in range(0, nmax+1):
        t0 = time.time(); M = channel_matrix(aa, bb, ww, n, L); tr = traces(M, pos)
        mult = 1 if n == 0 else 2
        for k in tot: tot[k] += 2*mult*tr[k]          # 2 = spin
        out['channels'].append(dict(n=n, **{k: float(v) for k, v in tr.items()}, sec=time.time()-t0))
        print(n, {k: f"{v:.6e}" for k, v in tr.items()}, f"{time.time()-t0:.1f}s", flush=True)
    out['total_both_spins'] = tot
    out['ratio_full_over_part'] = tot['full']/tot['part']
    return out

if __name__ == '__main__':
    args = [float(x) for x in sys.argv[2:]]
    keys = ['L', 'Amax', 'Bmax', 'na', 'nb', 'nmax']
    kw = {k: (int(v) if k in ('na', 'nb', 'nmax') else v) for k, v in zip(keys, args)}
    res = run(**kw); print(json.dumps(res['total_both_spins']), res['ratio_full_over_part'])
    json.dump(res, open(sys.argv[1], 'w'), indent=1)
