"""X020 (S004): continue X019 to larger energy budgets (mu 1e-4, 1e-5) on three grids, and the 4D vacuum noise
sigma_0^2 = Tr(M P_- M P_+) (both spins, channels 0..12).
Usage: python3 x020_4d_snr_small_mu.py OUT.json"""
import sys, json, time
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import x001_full_fock_4d as X
import x019_4d_pareto as P
out = dict(vacuum=[], scan=[])
for g in [(8.0, 20.0, 20, 40), (12.0, 30.0, 28, 64)]:
    v = 0.0
    for n in range(13):
        aa, bb, ww = X.grid(*g); pos = aa > 0; M = X.channel_matrix(aa, bb, ww, n, 1.0, 1.0, 1.0)
        v += 2*(1 if n == 0 else 2)*float(np.sum(M[np.ix_(pos, ~pos)]**2))
    out['vacuum'].append(dict(grid=g, var=v, sigma0=float(np.sqrt(v)))); print(out['vacuum'][-1], flush=True)
for mu in [1e-4, 1e-5]:
    for g in [(8.0, 20.0, 20, 40), (12.0, 30.0, 28, 64), (16.0, 60.0, 32, 100)]:
        t0 = time.time(); tot = dict(S=0.0, E=0.0, N=0.0, varE=0.0)
        for n in range(13):
            r = P.channel(n, mu, g); m = 2*(1 if n == 0 else 2)
            for k in tot: tot[k] += m*r[k]
        sig = mu*np.sqrt(tot['varE'])
        res = dict(mu=mu, grid=g, **tot, sigma=float(sig), snr=float(abs(tot['S'])/sig), sec=round(time.time()-t0, 1))
        out['scan'].append(res); print(res, flush=True); json.dump(out, open(sys.argv[1], 'w'), indent=1)
