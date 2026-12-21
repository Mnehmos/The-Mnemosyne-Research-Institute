#!/usr/bin/env python3
"""A-03: independent recomputation of the Paper III spectral constants (unit-SD Gaussians, m = 0).
M(a,a') = (a+a') sqrt(aa') e^{-(a-a')^2/2}/(4 pi^2) on L^2(R+, da);  S = 4 pi ||f_u||_2^2 sum_k lambda_k^2,
||f_u||_2^2 = 1/(2 sqrt(pi)); pair: Btilde = (2pi)^-2 (a1-a2) sqrt(a1a2) e^{-(a1+a2)^2/2} (x) e^{-(b1+b2)^2/2};
J_u = sum over 2 copies ||Btilde (b1+b2)^{-1/2}||_HS^2.
Two independent quadratures (Gauss-Legendre and midpoint) at two resolutions each."""
import json, sys
import numpy as np
from numpy.polynomial.legendre import leggauss

def nodes(kind, n, A):
    if kind == 'gl':
        x, w = leggauss(n); return A * (x + 1) / 2, w * A / 2
    h = A / n; return (np.arange(n) + 0.5) * h, np.full(n, h)

out = {}
for kind, n, A in [('gl', 120, 12.0), ('gl', 200, 16.0), ('mid', 1500, 14.0), ('mid', 3000, 16.0)]:
    a, w = nodes(kind, n, A); sw = np.sqrt(w)
    M = (a[:, None] + a[None, :]) * np.sqrt(np.outer(a, a)) * np.exp(-(a[:, None] - a[None, :]) ** 2 / 2) / (4 * np.pi ** 2)
    ev = np.linalg.eigvalsh(sw[:, None] * M * sw[None, :])
    neg = ev[ev < 0]
    S = 4 * np.pi / (2 * np.sqrt(np.pi)) * np.sum(neg ** 2)
    Pa = (a[:, None] - a[None, :]) * np.sqrt(np.outer(a, a)) * np.exp(-(a[:, None] + a[None, :]) ** 2 / 2)
    tn_a = np.sum(np.abs(np.linalg.eigvalsh(sw[:, None] * Pa * sw[None, :] * 1j)))  # antisymmetric real -> i*A Hermitian
    Gb = np.exp(-(a[:, None] + a[None, :]) ** 2 / 2)
    tn_b = np.sum(np.abs(np.linalg.eigvalsh(sw[:, None] * Gb * sw[None, :])))
    hs_a2 = np.sum(w[:, None] * w[None, :] * Pa ** 2)
    hs_bw2 = np.sum(w[:, None] * w[None, :] * Gb ** 2 / (a[:, None] + a[None, :]))
    out[f'{kind}_{n}_{A}'] = {
        'lambda_1': float(ev[0]), 'lambda_2': float(ev[1]), 'n_negative_above_1e-14': int(np.sum(ev < -1e-14)),
        'sum_lambda2': float(np.sum(neg ** 2)), 'lambda1_sq_share': float(ev[0] ** 2 / np.sum(neg ** 2)),
        'sum_abs_lambda': float(np.sum(-neg)),
        'S_tot': float(S), '2sqrtS': float(2 * np.sqrt(S)), '2sqrt3S': float(2 * np.sqrt(3 * S)),
        'one_particle_inf': float(ev[0] * np.sqrt(2 * np.pi)),
        'trace_norm_a_part': float(tn_a), 'trace_norm_b_part': float(tn_b),
        'C_B': float(2 * tn_a * tn_b / (2 * np.pi) ** 2),
        'J_u': float(2 * hs_a2 * hs_bw2 / (2 * np.pi) ** 4), '2sqrtJu': float(2 * np.sqrt(2 * hs_a2 * hs_bw2 / (2 * np.pi) ** 4)),
        'mode_cutoff_slope_4sum_abs': float(4 * np.sum(-neg)),
    }
out['J_u_b_part_exact'] = 'Int_0^inf |G(beta)|^2 d beta = sqrt(pi)/2 = %.10f' % (np.sqrt(np.pi) / 2)
print(json.dumps(out, indent=1))
json.dump(out, open(sys.argv[1], 'w'), indent=1)
