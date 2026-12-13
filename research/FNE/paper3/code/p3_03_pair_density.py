#!/usr/bin/env python3
"""P3-03: check int d3p d3q delta4(P-p-q) ((a_p-a_q)/2)^2 * 2 a_p a_q/(E_p E_q) = (pi/30) a_P^4, m = 0, for boosted P.
Rest-frame (two-body) formula boosted: compute in the CM frame with invariant measure, evaluate integrand in lab."""
import json, sys
import numpy as np
from numpy.polynomial.legendre import leggauss
def integral(P):
    P0, Pv = P[0], np.array(P[1:]); W = np.sqrt(P0**2 - Pv@Pv); beta = Pv/P0; g = P0/W
    x, wx = leggauss(80); ph = np.linspace(0, 2*np.pi, 160, endpoint=False)
    tot = 0.0
    for c, wc in zip(x, wx):
        s = np.sqrt(1-c*c)
        for f in ph:
            n = np.array([s*np.cos(f), s*np.sin(f), c]); pc = W/2*n
            def boost(E, p):
                bp = beta@p; b2 = beta@beta
                Ep = g*(E + bp); pp = p + ((g-1)*bp/b2 if b2 > 0 else 0)*beta + g*E*beta
                return Ep, pp
            Ep, pp = boost(W/2, pc); Eq, qq = boost(W/2, -pc)
            ap, aq = (Ep-pp[2])/2, (Eq-qq[2])/2
            # invariant measure in the CM frame: int d3p/E_p d3q/E_q delta4 = (1/2) dOmega
            tot += wc*(2*np.pi/160)*(1/2)*((ap-aq)/2)**2*2*ap*aq
    return tot
out = []
for P in [(2.,0,0,0), (3.,0.5,-0.7,1.1), (5.,0,0,-4.), (4.,1.,2.,0.5)]:
    v = integral(P); aP = (P[0]-P[3])/2
    out.append({'P': P, 'value': v, 'pi_over_30_aP4': np.pi/30*aP**4, 'ratio': v/(np.pi/30*aP**4)}); print(out[-1])
json.dump(out, open(sys.argv[1],'w'), indent=1, default=float)
