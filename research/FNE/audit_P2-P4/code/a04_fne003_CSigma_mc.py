#!/usr/bin/env python3
"""A-04: independent Monte-Carlo evaluation of the FNE-003 constant C_Sigma (m = 0, Sigma = I in X = (u, v-u, -x, -y),
equal split Sigma0 = Sigma1 = I/2), from the formula displayed in FNE-003 Sec. 2:
   C = 2/(2pi)^3 Int d^3p (2a/E^3) E_{X~N(0,Sigma0), Z~N(0,V)} [ s_-(X, P+Z) ],   V = Sigma1^{-1}/4 = I/2,
   s(X,xi) = xi_e[F(xi_a,xi_q) + D_aa/4 + sum_j D_jj/16 - V_aa - sum_j V_jj/4] - (D_ea/2 + 2V_ea) xi_a
             - sum_j (D_ej/8 + V_ej/2) xi_j,      F(a,q) = a^2 + (|q|^2+m^2)/4,
   D(X) = Sigma0^{-1} - (Sigma0^{-1}X)(Sigma0^{-1}X)^T = 2I - 4 X X^T.
P = (E, a, q) with a = (E - p_z)/2. Transverse rotation invariance (X, Z isotropic) lets q = (|q|, 0).
Purpose: reproduce FNE-003's reported estimate 0.08413 (+- 0.00037) with independent code; NUMERICAL only.
"""
import json, sys
import numpy as np
from numpy.polynomial.legendre import leggauss

def run(nsamp, seed, npr=90, nmu=48, pmax=80.0):
    rng = np.random.default_rng(seed)
    X = rng.normal(scale=np.sqrt(0.5), size=(nsamp, 4)); Z = rng.normal(scale=np.sqrt(0.5), size=(nsamp, 4))
    D = 2 * np.eye(4)[None] - 4 * X[:, :, None] * X[:, None, :]
    Daa, Dj = D[:, 1, 1], D[:, 2, 2] + D[:, 3, 3]
    Dea, De1, De2 = D[:, 0, 1], D[:, 0, 2], D[:, 0, 3]
    const = Daa / 4 + Dj / 16 - 0.5 - 2 * 0.5 / 4
    # radial grid: Gauss-Legendre on t in [0,1], |p| = pmax * t^2 / (1 - t + 1e-300)... use piecewise GL
    edges = np.concatenate([[0, 0.5, 1, 2, 4, 8, 16, 32], [pmax]])
    xr, wr = leggauss(npr // (len(edges) - 1))
    P, WP = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        P.append(lo + (hi - lo) * (xr + 1) / 2); WP.append(wr * (hi - lo) / 2)
    P = np.concatenate(P); WP = np.concatenate(WP)
    mu, wmu = leggauss(nmu)
    tot = 0.0; prof = []
    for p, wp in zip(P, WP):
        acc = 0.0
        for c, wc in zip(mu, wmu):
            E = p; a = (E - p * c) / 2; q = p * np.sqrt(max(0.0, 1 - c * c))
            xe = E + Z[:, 0]; xa = a + Z[:, 1]; x1 = q + Z[:, 2]; x2 = Z[:, 3]
            s = xe * (xa ** 2 + (x1 ** 2 + x2 ** 2) / 4 + const) - (Dea / 2) * xa - (De1 / 8) * x1 - (De2 / 8) * x2
            sm = np.mean(np.maximum(-s, 0.0))
            acc += wc * (2 * a / E ** 3) * sm
        contrib = 2 / (2 * np.pi) ** 3 * 2 * np.pi * p * p * acc * wp
        tot += contrib; prof.append((float(p), float(contrib / wp)))
    return tot, prof

out = {'reported_FNE003': 0.08413, 'reported_sd': 0.00037}
vals = []
for seed in range(4):
    v, prof = run(40000, seed)
    vals.append(v); print('seed', seed, v, flush=True)
out['C_Sigma_seeds'] = vals; out['mean'] = float(np.mean(vals)); out['sd_between_seeds'] = float(np.std(vals, ddof=1))
v2, prof2 = run(40000, 0, pmax=160.0); out['pmax160_seed0'] = v2
out['radial_density_tail'] = prof[-6:]
print(json.dumps(out, indent=1)); json.dump(out, open(sys.argv[1], 'w'), indent=1)
