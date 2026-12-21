#!/usr/bin/env python3
"""F3e: fits log10|lambda_min| (thin shell, m_z = 0, largest-n converged values from f3c/f3d) against mass.
Models: (Q) A + B log m + C m^2 ; (QQ) A + B log m + C m^2 + D m^4 ; (Qrt) A + B log m + D m^4."""
import json, numpy as np
c = json.load(open('../results/f3c_shell_mp.json')); d = json.load(open('../results/f3d_extend.json'))
pts = {}
for r in c:
    pts[(r['kappa'], r['mass'])] = (r['n'], np.log10(-float(r['lam_min_per_delta'])))
for r in d:
    if r['mz'] == 0 and (pts.get((r['kappa'], r['mass']), (0,))[0] < r['n']):
        pts[(r['kappa'], r['mass'])] = (r['n'], r['log10_neg_lam_min'])
out = {}
for kappa in (1.0, 2.0):
    m = np.array(sorted(mm for (kk, mm) in pts if kk == kappa)); y = np.array([pts[(kappa, mm)][1] for mm in m])
    res = {'mass': m.tolist(), 'log10_neg_lam': y.tolist()}
    for name, cols in [('Q', [np.ones_like(m), np.log10(m), m ** 2]), ('QQ', [np.ones_like(m), np.log10(m), m ** 2, m ** 4]),
                       ('Qrt', [np.ones_like(m), np.log10(m), m ** 4])]:
        X = np.stack(cols, 1); coef, *_ = np.linalg.lstsq(X, y, rcond=None); rms = float(np.sqrt(np.mean((X @ coef - y) ** 2)))
        res[name] = {'coef': coef.tolist(), 'rms_dex': rms}
    # local quadratic coefficient from successive points: d(log10|lam|)/d(m^2)
    res['local_slope_per_m2'] = [float((y[i + 1] - y[i]) / (m[i + 1] ** 2 - m[i] ** 2)) for i in range(len(m) - 1)]
    out[str(kappa)] = res; print(kappa, json.dumps(res, indent=0))
json.dump(out, open('../results/f3e_fit.json', 'w'), indent=1)
