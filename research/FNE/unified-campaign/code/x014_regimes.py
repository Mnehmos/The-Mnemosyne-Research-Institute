"""X014 (S003): the two ends of the momentum-priced bound at fixed x_perp (L=0, one Dirac field, unit widths).
(1) particle-only threshold mu_c: smallest mu with A + mu b >= 0 (so S_occ >= -mu_c P_u for particle-only states);
(2) a-kernel spectrum lambda_j of C(a+a')sqrt(aa')exp(-(a-a')^2/2) and the semiclassical large-P particle constant
    kappa_part = sqrt(pi) * sum_j lambda_j^2 (both spins), checked against direct particle-block traces at small mu;
(3) large-mu (small-P) limit: kappa(mu) -> (C_p/2)^2 with C_p = 2 C pi^(1/4)/sqrt(30), from 2nd-order pair perturbation.
Usage: python3 x014_regimes.py OUT.json"""
import sys, json
import numpy as np
from numpy.polynomial.legendre import leggauss
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import x013_constrained_state as X
C = 1/(4*np.pi**2); Cp = 2*C*np.pi**0.25/np.sqrt(30)
out = {}
def lmin(mu, Bmax, nb, na=24, Amax=8.0):
    return X.particle_min(mu, Amax, Bmax, na, nb)['lam_min']
lo, hi = 1e-3, 3e-3
for _ in range(30):
    mid = np.sqrt(lo*hi)
    if lmin(mid, 6.0, 80) < 0: lo = mid
    else: hi = mid
mu_c = np.sqrt(lo*hi)
out['mu_c'] = dict(value=mu_c, check_finer=[lmin(mu_c*0.98, 6.0, 120, 32, 10.0), lmin(mu_c*1.02, 6.0, 120, 32, 10.0)])
print('mu_c', out['mu_c'], flush=True)
lam_all = {}
for (Amax, na) in [(10.0, 200), (12.0, 300)]:
    x, w = leggauss(na); a = 0.5*Amax*(x+1); w = 0.5*Amax*w
    K = C*np.add.outer(a, a)*np.sqrt(np.outer(a, a))*np.exp(-np.subtract.outer(a, a)**2/2)*np.sqrt(np.outer(w, w))
    lam = np.linalg.eigvalsh(K); neg = lam[lam < -1e-14]
    lam_all[na] = dict(neg=[float(v) for v in neg], sum_sq=float(np.sum(neg**2)))
out['a_kernel'] = lam_all; print(lam_all, flush=True)
ss = lam_all[300]['sum_sq']; out['kappa_part_semiclassical'] = float(np.sqrt(np.pi)*ss*2)
out['Csharp_largeP'] = float(2*np.sqrt(out['kappa_part_semiclassical']))
print('kappa_part', out['kappa_part_semiclassical'], 'C_largeP', out['Csharp_largeP'], flush=True)
rows = []
for mu in [1e-4, 5e-5]:
    for (Bmax, nb) in [(20.0, 160), (40.0, 260)]:
        r = X.particle_min(mu, 8.0, Bmax, 24, nb); r['kappa'] = -mu*r['part']; rows.append(r); print(r, flush=True)
out['particle_small_mu'] = rows
big = []
for mu in [4.0, 8.0, 16.0]:
    Bmax = max(14.0/mu, 3.0); nb = 40
    r = X.state(mu, 8.0, Bmax, 24, nb); r['kappa'] = -mu*r['E0']; r['kappa_inf'] = (Cp/2)**2; big.append(r); print(r, flush=True)
out['large_mu'] = big
json.dump(out, open(sys.argv[1], 'w'), indent=1)
