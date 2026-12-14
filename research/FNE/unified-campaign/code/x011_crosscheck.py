"""X011: independent float check of the X010 explicit state (N=10, tau=5): direct 2D Gauss-Legendre in (a, a')
on a sqrt-map, no closed-form reduction. Usage: python3 x011_crosscheck.py OUT.json"""
import sys, json
import numpy as np
from numpy.polynomial.legendre import leggauss
r = json.load(open(sys.argv[1].replace('x011_crosscheck', 'x010_two_fermion_hp')))['runs'][-1]
c = np.array([float(x) for x in r['coeffs']]); tau = float(r['tau'])
out = []
for Amax, n in [(20, 400), (30, 800), (40, 1200)]:
    x, w = leggauss(n); s = 0.5*(x+1); a = Amax*s*s; wa = Amax*s*w
    psi = sum(c[k]*a**(k+1) for k in range(len(c)))*np.exp(-tau*a)
    G = np.exp(-(a[:, None]-a[None, :])**2/2)
    num = (wa*psi) @ ((a[:, None]+a[None, :])*G) @ (wa*psi)
    den = np.sum(wa*psi**2/a)
    out.append(dict(Amax=Amax, n=n, rq=num/den)); print(out[-1])
out = dict(runs=out, x010_rq=r['rq_tanh_sinh'], rel_diff=abs(out[-1]['rq']/float(r['rq_tanh_sinh'])-1))
print(out['rel_diff'])
json.dump(out, open(sys.argv[1], 'w'), indent=1)
