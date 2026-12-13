#!/usr/bin/env python3
"""P3-04: adversarial search for a violation of H-LT1: Tr(D - Pi W Pi)^- <= int W^2/(4 pi), W >= 0 (mu = 1 by scaling).
W = sum of Gaussian bumps with random centres, widths and heights; Nelder-Mead / random restarts maximise the ratio."""
import json, sys
import numpy as np
from scipy.optimize import minimize
rng = np.random.default_rng(1)
db = 0.05
def ratio(params, nb):
    c = params[0::3]; w = np.abs(params[1::3]) + 0.05; h = np.abs(params[2::3])
    Bmax = max(20.0, 3*np.sum(h)+10); b = np.arange(db/2, Bmax, db); X = b[:,None]-b[None,:]
    What = sum(hh*ww*np.sqrt(2*np.pi)*np.exp(-ww**2*X**2/2)*np.exp(1j*X*cc) for cc,ww,hh in zip(c,w,h))  # FT of h exp(-(u-c)^2/(2w^2))
    H = np.diag(b) - What.real*db/(2*np.pi) - 1j*What.imag*db/(2*np.pi)
    ev = np.linalg.eigvalsh(H)
    # int W^2
    I2 = 0.0
    for i in range(len(c)):
        for j in range(len(c)):
            s2 = w[i]**2 + w[j]**2
            I2 += h[i]*h[j]*np.sqrt(2*np.pi*w[i]**2*w[j]**2/s2)*np.exp(-(c[i]-c[j])**2/(2*s2))
    return -ev[ev<0].sum()/(I2/(4*np.pi))
best = []
for trial in range(12):
    nb = rng.integers(1, 4)
    p0 = np.ravel([[rng.uniform(-3,3), rng.uniform(0.2,2), rng.uniform(0.3,6)] for _ in range(nb)])
    r = minimize(lambda p: -ratio(p, nb), p0, method='Nelder-Mead', options={'maxiter': 150, 'xatol':1e-3,'fatol':1e-5})
    best.append({'nbumps': int(nb), 'ratio': float(-r.fun), 'params': r.x.tolist()}); print(best[-1]['nbumps'], best[-1]['ratio'], flush=True)
json.dump({'db': db, 'runs': best, 'max_ratio': max(b['ratio'] for b in best)}, open(sys.argv[1],'w'), indent=1)
