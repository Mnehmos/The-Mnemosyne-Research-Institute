"""X026 (S008): mass dependence of Gaussian 4D-smeared free Dirac T_vv (L=1, sv=su=1). Good component is mass-free, so the K001 kernel
holds with b = b' + m^2/(4a), r = sqrt(4 a b'), measure unchanged. For each m: unrestricted infimum (full / particle / antiparticle),
vacuum noise, and energy-priced optimal states (S, E, N, sigma, SNR) as in X019. Channels 0..12, both spins (mult 2 for n=0, 4 else).
Usage: python3 x026_mass.py OUT.json [grid]"""
import sys, json, time
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import x001_full_fock_4d as X
from scipy.special import ive
G = tuple(float(x) if i < 2 else int(x) for i, x in enumerate((sys.argv[2] if len(sys.argv) > 2 else '8,20,20,40').split(',')))
def grid(m):
    aa, bp, ww = X.grid(*G)                     # bp = b' (signed like a)
    bb = bp + np.sign(aa)*m*m/(4*np.abs(aa)); return aa, bb, bp, ww
def chan(aa, bb, bp, ww, n):
    r = np.sqrt(4*aa*bp); da = np.subtract.outer(aa, aa); db = np.subtract.outer(bb, bb)
    K = 2*np.pi*np.exp(-da*da/2 - db*db/2 - np.subtract.outer(r, r)**2/2)*ive(n, np.outer(r, r))
    meas = np.sqrt(2*np.abs(aa)*ww); return (2*np.pi)**-3*0.5*np.add.outer(aa, aa)*K*np.outer(meas, meas)
def run(m, mus):
    aa, bb, bp, ww = grid(m); pos = aa > 0; ee = aa + bb; t0 = time.time()
    inf = dict(full=0.0, part=0.0, anti=0.0); var0 = 0.0; pr = {mu: dict(S=0.0, E=0.0, N=0.0, varE=0.0) for mu in mus}
    for n in range(13):
        M = chan(aa, bb, bp, ww, n); mult = 2*(1 if n == 0 else 2); tr = X.traces(M, pos)
        for k in inf: inf[k] += mult*tr[k]
        var0 += mult*float(np.sum(M[np.ix_(pos, ~pos)]**2))
        for mu in mus:
            lam, V = np.linalg.eigh(M + np.diag(mu*ee)); Vo = V[:, lam < 0]; gd = np.sum(Vo*Vo, 1); qd = gd - (~pos)
            S = float(np.sum(lam[lam < 0]) - mu*np.sum(ee*gd) - np.trace(M[np.ix_(~pos, ~pos)])); W = Vo.T@(ee[:, None]*Vo)
            r = dict(S=S, E=float(np.sum(ee*qd)), N=float(np.sum(gd[pos]) + np.sum(1-gd[~pos])), varE=float(np.sum(ee*ee*gd) - np.sum(W*W)))
            for k in r: pr[mu][k] += mult*r[k]
    rows = []
    for mu in mus:
        p = pr[mu]; sig = mu*np.sqrt(max(p['varE'], 0)); rows.append(dict(mu=mu, **p, sigma=sig, snr=abs(p['S'])/sig if sig > 0 else None))
    return dict(m=m, grid=G, inf=inf, sigma0=float(np.sqrt(var0)), pareto=rows, sec=round(time.time()-t0, 1))
if __name__ == '__main__':
    out = []; mus = [1e-1, 1e-2, 1e-3, 1e-4]
    for m in ([float(x) for x in sys.argv[3].split(",")] if len(sys.argv) > 3 else [0.0, 0.5, 1.0, 2.0, 3.0, 4.0]):
        r = run(m, mus); out.append(r); print(json.dumps(r), flush=True); json.dump(out, open(sys.argv[1], 'w'), indent=1)
