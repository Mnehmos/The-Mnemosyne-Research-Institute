"""X019 (S004): 4D (L=1, massless, both spins) energy-priced optimal states gamma = 1(M + mu E < 0), E = a + b per mode
(signed, so both charges cost energy). Exact: Var(S) = mu^2 Var(E_total) (eigenstate of dGamma(M + mu E)). Reports
S, E, N, sigma(S), SNR per mu on two grids.
Usage: python3 x019_4d_pareto.py OUT.json"""
import sys, json, time
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import x001_full_fock_4d as X
def channel(n, mu, grid_args, L=1.0):
    aa, bb, ww = X.grid(*grid_args); pos = aa > 0; ee = aa + bb
    M = X.channel_matrix(aa, bb, ww, n, L, 1.0, 1.0)
    lam, V = np.linalg.eigh(M + np.diag(mu*ee)); Vo = V[:, lam < 0]
    gd = np.sum(Vo*Vo, 1); qd = gd - (~pos)
    S = float(np.sum(lam[lam < 0]) - mu*np.sum(ee*gd) - np.trace(M[np.ix_(~pos, ~pos)]))   # Tr(M g) = Tr(h g) - mu Tr(E g)
    W = Vo.T@(ee[:, None]*Vo)
    return dict(S=S, E=float(np.sum(ee*qd)), N=float(np.sum(gd[pos]) + np.sum(1-gd[~pos])),
                varE=float(np.sum(ee*ee*gd) - np.sum(W*W)))
if __name__ == "__main__":
  out = []
  for mu in [1.0, 0.1, 0.01, 0.001]:
      for g in [(8.0, 20.0, 20, 40), (12.0, 30.0, 28, 64)]:
          t0 = time.time(); tot = dict(S=0.0, E=0.0, N=0.0, varE=0.0)
          for n in range(0, 13):
              r = channel(n, mu, g); m = 2*(1 if n == 0 else 2)
              for k in tot: tot[k] += m*r[k]
          sig = mu*np.sqrt(tot['varE'])
          res = dict(mu=mu, grid=g, **tot, sigma=float(sig), snr=float(abs(tot['S'])/sig) if sig > 0 else None, sec=round(time.time()-t0, 1))
          out.append(res); print(res, flush=True); json.dump(out, open(sys.argv[1], 'w'), indent=1)
