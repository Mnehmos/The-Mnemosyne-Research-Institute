#!/usr/bin/env python3
"""A-01: independent re-check of the massive single-electron counterexample (Paper I, W3+).

Claim being checked:
  certified single-electron ratio r1 >= 1.8625642/2 = 0.93128 (two-spin v11 enclosure, spins decouple)
  violates the threshold-corrected bound (domain uv >= m^2/4) for m >= 0.967/sigma
  and the printed bound (domain uv >= m^2) for m >= 0.484/sigma.

Independent route:
  B(m) = -(C^2/(4 pi^4)) Int Int_{uv>=mm} (uv-mm)^3/(6 v^2) e^{-2u^2-2v^2} du dv,  C = 2 sqrt(2 pi)
  (paper Eq. 46 with |g^|^2 = 2 sqrt(2 pi) e^{-2k^2}, unit-SD Gaussian; mm = m^2 printed, m^2/4 corrected).
  (1) B(0) = -1/(96 pi^3) is re-derived exactly with mpmath.
  (2) Analytic majorant: (uv-mm)^3/v^2 <= u^3 v 1{uv>=mm}; U=2u^2~Gamma(2), V=2v^2~Gamma(1) under the
      massless weight, uv>=mm <=> UV>=4mm^2, and UV>=c => U+V>=2 sqrt(c). Hence
      B(m)/B(0) <= P(Gamma(3) >= 4 mm) = e^{-x}(1+x+x^2/2), x = 4 mm.
  (3) The majorant is compared with the exact ratio on a grid (must dominate).
  (4) Thresholds: tail(x) = r1 solved with mpmath; the exact-ratio thresholds also reported (NUMERICAL).
  The exact-ratio grid uses scipy double precision (NUMERICAL); B(0) and the tail root are mpmath (30 digits).
"""
import json, sys
from mpmath import mp, mpf, quad, exp, sqrt, pi, findroot, inf

mp.dps = 30
C = 2 * sqrt(2 * pi)

import numpy as _np
from scipy.integrate import quad as _q
_DEN = (1/48) * (1/4)   # Int u^3/6 e^{-2u^2} = (1/6)(1/8) = 1/48 ; Int v e^{-2v^2} = 1/4 (exact)
def ratio_exact(mm):
    mm = float(mm)
    if mm == 0:
        return mpf(1)
    inner = lambda u: _q(lambda v: (u*v-mm)**3/(6*v*v)*_np.exp(-2*v*v), mm/u, _np.inf, epsabs=0, epsrel=1e-12, limit=400)[0]
    num = _q(lambda u: _np.exp(-2*u*u)*inner(u), 0, _np.inf, epsabs=0, epsrel=1e-11, limit=400)[0]
    return mpf(num / _DEN)

def tail(x):
    return exp(-x) * (1 + x + x*x/2)

out = {}
B0 = -C*C/(4*pi**4) * quad(lambda u: u**3/6*exp(-2*u*u), [0, inf]) * quad(lambda v: v*exp(-2*v*v), [0, inf])
out['B0'] = str(B0); out['minus_1_over_96pi3'] = str(-1/(96*pi**3)); out['B0_matches'] = bool(abs(B0 + 1/(96*pi**3)) < mpf(10)**-25)

grid = []
ok = True
for m in ['0.05', '0.1', '0.2', '0.3', '0.484', '0.6', '0.8', '0.967', '1.2', '1.6', '2.0']:
    m = mpf(m)
    for label, mm in (('printed', m*m), ('corrected', m*m/4)):
        r = ratio_exact(mm); t = tail(4*mm)
        ok &= bool(r <= t)
        grid.append({'m': float(m), 'domain': label, 'exact_ratio': float(r), 'tail_majorant': float(t)})
out['grid'] = grid; out['majorant_dominates_on_grid'] = ok

r1 = mpf('1.8625642') / 2
out['r1_certified'] = str(r1)
x = findroot(lambda x: tail(x) - r1, 0.9)
out['x_root'] = str(x)
out['threshold_corrected_tail'] = float(sqrt(x))       # 4*m^2/4 = m^2 = x
out['threshold_printed_tail'] = float(sqrt(x/4))       # 4*m^2 = x
# exact-ratio thresholds (NUMERICAL), at r1 and at the cycle-1 infimum 0.96303
for tag, r in (('r1', r1), ('C3_infimum', mpf('0.963026'))):
    from scipy.optimize import brentq
    mc = brentq(lambda m: float(ratio_exact(m*m/4) - r), 0.02, 1.5, xtol=1e-10)
    mp_ = brentq(lambda m: float(ratio_exact(m*m) - r), 0.005, 0.8, xtol=1e-10)
    out['exact_threshold_corrected_' + tag] = float(mc)
    out['exact_threshold_printed_' + tag] = float(mp_)
print(json.dumps(out, indent=1))
json.dump(out, open(sys.argv[1], 'w'), indent=1)
