"""X004: independent re-derivation of the minimal (two-fermion) counterexample constant (PR108 C3/C4).
q_a(a,a') = (a+a') sqrt(a a') exp(-(a-a')^2/2) / (4 pi^2) on L^2(0,inf); its lowest eigenvalue times sqrt(2 pi)
(top of the spectrum of the b-Gaussian convolution) is the one-particle infimum at fixed x_perp, m=0, unit SDs.
Compare with the paper's normalized massless bound 1/(96 pi^3).  Method: Nystrom on (0, Amax), Gauss-Legendre on a
sqrt-map, increasing n and Amax (PR108 used a different grid).
"""
import sys, json
import numpy as np
from numpy.polynomial.legendre import leggauss
res = []
for Amax in [10, 16, 24]:
    for n in [80, 160, 240]:
        x, w = leggauss(n); s = 0.5*(x+1); a = Amax*s*s; wa = Amax*s*w
        K = (a[:, None]+a[None, :])*np.sqrt(np.outer(a, a))*np.exp(-(a[:, None]-a[None, :])**2/2)/(4*np.pi**2)
        Ms = np.sqrt(np.outer(wa, wa))*K
        lam = np.linalg.eigvalsh(Ms)
        res.append(dict(Amax=Amax, n=n, lam_min=float(lam[0]), lam_2=float(lam[1])))
        print(res[-1])
lam = res[-1]['lam_min']; inf1 = lam*np.sqrt(2*np.pi); bound = 1/(96*np.pi**3)
out = dict(runs=res, lam_min=lam, one_particle_inf=inf1, paper_bound=-bound, ratio=inf1/(-bound),
           two_particle_inf=2*inf1, two_particle_over_bound=2*inf1/(-bound))
print({k: v for k, v in out.items() if k != 'runs'})
json.dump(out, open(sys.argv[1], 'w'), indent=1)
