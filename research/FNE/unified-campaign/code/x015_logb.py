"""X015 (S003): is the particle-only momentum-priced threshold real? Massless particle block A + mu b at L=0 on a
logarithmic b-grid reaching b ~ 1e-80 (Gauss-Legendre in t = ln b, measure db = b dt). A Hardy-type test function
f = 1/b on [eps,1] predicts a negative eigenvalue for every mu once ln(1/eps) > mu/|lambda_min|.
Usage: python3 x015_logb.py OUT.json"""
import sys, json
import numpy as np
from numpy.polynomial.legendre import leggauss
C = 1/(4*np.pi**2)
def run(mu, tmin, tmax=np.log(20.0), nt=500, Amax=8.0, na=24):
    xa, wa = leggauss(na); a = 0.5*Amax*(xa+1); wa = 0.5*Amax*wa
    xt, wt = leggauss(nt); t = tmin+0.5*(tmax-tmin)*(xt+1); wt = 0.5*(tmax-tmin)*wt; b = np.exp(t); wb = b*wt
    Ka = C*np.add.outer(a, a)*np.sqrt(np.outer(a, a))*np.exp(-np.subtract.outer(a, a)**2/2)*np.sqrt(np.outer(wa, wa))
    la, Va = np.linalg.eigh(Ka); lam = la[0]          # most negative a-mode (others ~1e-7 and below)
    Gb = np.exp(-np.subtract.outer(b, b)**2/2)*np.sqrt(np.outer(wb, wb))
    H = lam*Gb + mu*np.diag(b)
    ev, V = np.linalg.eigh(H)
    k = np.argmin(ev); f2 = V[:, k]**2
    return dict(mu=mu, tmin=float(tmin), lam_a=float(lam), ev_min=float(ev[0]),
                b_median=float(np.exp(np.sum(f2*t))), pred_lnb=float(-mu/abs(lam)))
res = []
for mu in [3e-3, 1e-2]:
    for tmin in [-30*np.log(10), -60*np.log(10), -80*np.log(10)]:
        r = run(mu, tmin); res.append(r); print(r, flush=True)
json.dump(res, open(sys.argv[1], 'w'), indent=1)
