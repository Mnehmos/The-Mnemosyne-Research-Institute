#!/usr/bin/env python3
"""F2: T_vv (v = t+z) with one smearing direction omitted: missing z [(t,x,y) smeared] vs missing y [(t,x,z), i.e. (u,v,x)].

Missing z: the two reflected p_z sheets at equal (E, p_perp). For a common (E, p_perp) packet with smearing factor k,
the 2x2 form is (2pi)^-3 k (E/(4c)) [[(1-c)^2, sqrt(1-c^2)], [sqrt(1-c^2), (1+c)^2]], c = |p_z|/E, so
  lambda_-(c) = -(2pi)^-3 k E g(c),  g(c) = [sqrt(1+3c^2) - 1 - c^2]/(4c).
g is maximal near c = 1/2. Prediction: single-particle infimum -> -infinity linearly in E.
Checked by full position-space quadrature (4-spinors on a (t,x,y) grid), independent of the reduction.
Missing y: the single-particle form is an x-average of fixed-point (u,v) forms, so its single-particle infimum is
>= the 2D infimum -3.23533e-4 (sigma = 1). But the sum of negative modes diverges (FNE C9).
"""
import json, sys, os
import numpy as np
from scipy.optimize import minimize_scalar
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '../../code'))
from e04_timelike_and_txy import txy

def g(c): return (np.sqrt(1 + 3 * c * c) - 1 - c * c) / (4 * c)

if __name__ == '__main__':
    out = {}
    r = minimize_scalar(lambda c: -g(c), bounds=(0.01, 0.99), method='bounded')
    out['g_max'] = {'c_star': r.x, 'g': g(r.x)}
    sE = sp = 0.6
    kfac = (np.sqrt(2 * np.pi) * np.sqrt(4 * sE ** 2 / (1 + 4 * sE ** 2))) ** 3   # Gaussian packet expectation of K (3 dims)
    rows = []
    for c in [0.3, 0.4, 0.5, 0.6, 0.8]:
        for E0 in [48.0, 96.0]:
            M, ev = txy(E0, frac=np.sqrt(1 - c * c), sE=sE, sp=sp)
            pred = -(2 * np.pi) ** -3 * kfac * E0 * g(c)
            rows.append({'c': c, 'E0': E0, 'lambda_min': ev[0], 'lambda_over_E0': ev[0] / E0,
                         'reduced_prediction_over_E0': pred / E0, 'ratio': ev[0] / pred})
            print(rows[-1], flush=True)
    out['missing_z_two_sheets'] = rows
    rows = []
    for E0 in [48.0, 96.0, 192.0]:
        M, ev = txy(E0, frac=np.sqrt(0.75), sE=sE, sp=sp)
        rows.append({'c': 0.5, 'E0': E0, 'lambda_min': ev[0], 'lambda_over_E0': ev[0] / E0}); print(rows[-1], flush=True)
    out['missing_z_c0.5_energy_scaling'] = rows
    out['missing_y_single_particle_lower_bound'] = -1.290714e-4 * np.sqrt(2 * np.pi)
    json.dump(out, open(sys.argv[1], 'w'), indent=1, default=float)
