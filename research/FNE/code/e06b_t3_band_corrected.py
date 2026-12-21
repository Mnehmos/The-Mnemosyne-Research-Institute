#!/usr/bin/env python3
"""FNE E06b: corrected 3D (u,v,x) asymptotic trace density (band formula).

ERRATUM to e06 part (1): e06 used p_y ~ 2 sqrt(a b0), i.e. the factor (aa')^{1/4}. The correct Jacobian keeps
p_y = 2 sqrt(b0) sqrt(a - xi^2), which gives
  t3(inf) = 2 (2pi)^-3 int dxi Tr[ k_xi^- ],  k_xi = sqrt(aa') (a+a') e^{-(a-a')^2/2} / ((a - xi^2)(a' - xi^2))^{1/4}
on L^2((xi^2, inf), da). With a = xi^2 + s^2 the kernel on L^2(ds) is 2 sqrt(aa') (a+a') e^{-(a-a')^2/2}, which is smooth.
The e06 value (7.408e-5) is kept in the record as an erroneous intermediate.
"""
import json, sys
import numpy as np
from numpy.polynomial.legendre import leggauss

def t3_inf(amax=8.0, ns=70, nxi=60):
    xs, ws = leggauss(nxi)
    xi = np.sqrt(amax) * (xs + 1) / 2; wxi = ws * np.sqrt(amax) / 2
    tot = 0.0
    for x0, wx in zip(xi, wxi):
        smax = np.sqrt(amax - x0 ** 2)
        if smax <= 0:
            continue
        xq, wq = leggauss(ns); s = smax * (xq + 1) / 2; w = wq * smax / 2
        a = x0 ** 2 + s ** 2
        K = 2 * np.sqrt(a[:, None] * a[None, :]) * (a[:, None] + a[None, :]) * np.exp(-(a[:, None] - a[None, :]) ** 2 / 2)
        ev = np.linalg.eigvalsh(np.sqrt(w)[:, None] * K * np.sqrt(w)[None, :])
        tot += 2 * wx * (-ev[ev < 0].sum())          # factor 2: xi and -xi
    return 2 * (2 * np.pi) ** -3 * tot

if __name__ == '__main__':
    out = {}
    for amax, ns, nxi in [(6, 50, 40), (8, 70, 60), (10, 90, 80), (12, 110, 100)]:
        v = t3_inf(amax, ns, nxi); out[f'amax={amax},ns={ns},nxi={nxi}'] = v; print(amax, ns, nxi, v, flush=True)
    out['e06_erroneous_value'] = 7.408470281273221e-05
    out['t2d_reference'] = 1.2915399677440167e-4
    json.dump(out, open(sys.argv[1], 'w'), indent=1)
