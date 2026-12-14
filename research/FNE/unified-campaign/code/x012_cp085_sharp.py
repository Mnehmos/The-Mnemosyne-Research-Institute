"""X012 (S003): exact energy-constrained infimum at fixed x_perp (L=0, only angular channel 0), one Dirac field (2 spins),
unit Gaussian widths in v and u. E0(mu) = Tr[(M+mu b)(1(M+mu b<0) - P_-)] = inf over all states of <S_v> + mu <P_u>,
with b the signed light-front momentum (normal-ordered P_u = Tr(b Q) counts particles and antiparticles).
Also: particle-only (block diagonal, no pair terms) version, and a check of the CP085 operator inequality q >= -C Q.
Usage: python3 x012_cp085_sharp.py OUT.json"""
import sys, json
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import x001_full_fock_4d as X
res = dict(scan=[], ineq=None)
def E0_of(mu, Amax, Bmax, na, nb):
    aa, bb, ww = X.grid(Amax, Bmax, na, nb); pos = aa > 0
    M = X.channel_matrix(aa, bb, ww, 0, 0.0, 1.0, 1.0) + np.diag(mu*bb)
    ev = np.linalg.eigvalsh(M)
    # E0 = -Tr(P+ M^- P+) - Tr(P- M^+ P-) = sum of negative eigenvalues - Tr(P- M P-) ; use eigvec form for both blocks
    w, U = np.linalg.eigh(M)
    Mm = (U*np.maximum(-w, 0))@U.T; Mp = (U*np.maximum(w, 0))@U.T
    full = -np.trace(Mm[np.ix_(pos, pos)]) - np.trace(Mp[np.ix_(~pos, ~pos)])
    A = M[np.ix_(pos, pos)]; Cm = M[np.ix_(~pos, ~pos)]
    part = np.sum(np.minimum(np.linalg.eigvalsh(A), 0)) - np.sum(np.maximum(np.linalg.eigvalsh(Cm), 0))
    return 2*full, 2*part   # two spins
for mu in [2.0, 1.0, 0.5, 0.25, 0.125]:
    rows = []
    for (Amax, na, fac) in [(8.0, 24, 2.5), (10.0, 32, 3.5)]:
        Bmax = 14.0/mu; nb = int(min(200, fac*Bmax + 10))
        full, part = E0_of(mu, Amax, Bmax, na, nb)
        rows.append(dict(Amax=Amax, na=na, Bmax=Bmax, nb=nb, full=full, part=part))
    r = dict(mu=mu, runs=rows, kappa_full=-rows[-1]['full']*mu, kappa_part=-rows[-1]['part']*mu)
    res['scan'].append(r); print(r, flush=True)
# CP085 operator inequality on the a-line: q(a,a') + C Q(a,a') >= 0, C = 1/(4 pi^2), L_v = 1
from numpy.polynomial.legendre import leggauss
x, w = leggauss(200); s = 0.5*(x+1); a = 12*s*s; wa = 12*s*w
h = lambda y: (2/np.pi)**0.25*np.exp(-y**2)
xs, ws = leggauss(200); ss = 6*(xs+1)/2; wss = 6*ws/2
Q = 2*np.sqrt(np.outer(a, a))*np.einsum('k,ik,jk->ij', wss*ss, h(a[:, None]+ss[None, :]), h(a[:, None]+ss[None, :]))
q = (a[:, None]+a[None, :])*np.sqrt(np.outer(a, a))*np.exp(-(a[:, None]-a[None, :])**2/2)
Sq = np.sqrt(np.outer(wa, wa))
lam = np.linalg.eigvalsh(Sq*(q + Q))   # common factor C dropped
res['ineq'] = dict(min_eig_q_plus_Q=float(lam[0]), max_eig=float(lam[-1]), trace_Q=float(np.sum(wa*np.diag(Q))),
                   trace_Q_closed=float(np.sqrt(2/np.pi)/24))
print(res['ineq'])
json.dump(res, open(sys.argv[1], 'w'), indent=1)
