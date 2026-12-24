"""G03f (POST HOC extension, not pre-registered): exact mean extinction time of the finite-N count
process (Maintenance p.4) by solving the backward linear system on the finite state space, versus the
source bound N/(d q^N). Two-species cross production a=b=3, d=1 (rho=3 > d) and a sub-threshold case."""
import json, sys
import numpy as np
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import spsolve

def exact_tau(A, d, N):
    states = [(i, j) for i in range(N + 1) for j in range(N + 1 - i) if i + j > 0]
    ix = {s: k for k, s in enumerate(states)}
    M = lil_matrix((len(states), len(states))); rhs = np.ones(len(states))
    for (i, j), k in ix.items():
        n = np.array([i, j]); nS = N - i - j
        birth = (A @ n) * nS / N; loss = d * n
        out = birth.sum() + loss.sum()
        M[k, k] = out
        for typ in range(2):
            if birth[typ] > 0:
                s2 = (i + (typ == 0), j + (typ == 1)); M[k, ix[s2]] -= birth[typ]
            if loss[typ] > 0:
                s2 = (i - (typ == 0), j - (typ == 1))
                if s2 != (0, 0): M[k, ix[s2]] -= loss[typ]
    Mc = M.tocsr(); tau = spsolve(Mc, rhs)
    res = np.abs(Mc @ tau - rhs).max()
    return tau[ix[(N // 2, N - N // 2)]], res

out = []
for A, d, label in [(np.array([[0, 3.0], [3.0, 0]]), 1.0, 'rho=3>d=1'), (np.array([[0, 0.8], [0.8, 0]]), 1.0, 'rho=0.8<d=1')]:
    C = A.sum(axis=0).max(); q = d / (d + C)
    for N in (6, 10, 20, 40, 60, 80, 120):
        t, res = exact_tau(A, d, N)
        out.append(dict(case=label, N=N, exact_tau=t, residual=float(res), reliable=bool(res < 1e-3), bound=N / (d * q ** N), log_ratio=float(np.log(N / (d * q ** N) / t))))
        print(out[-1], flush=True)
up = [o for o in out if o['case'].startswith('rho=3')]
up = [o for o in up if o['reliable'] and o['N'] >= 20]
Ns = np.array([o['N'] for o in up]); lt = np.log([o['exact_tau'] for o in up])
slope = np.polyfit(Ns, lt, 1)[0]
R0 = 3.0; V_sis = np.log(R0) - 1 + 1 / R0  # recalled SIS quasi-stationary WKB exponent (comparison only)
json.dump(dict(rows=out, growth_rate_per_site_above_threshold=slope, fit_N=[int(n) for n in Ns], recalled_SIS_exponent=V_sis, bound_growth_rate=float(np.log(4.0))), open(sys.argv[1], 'w'), indent=1)
print('fitted d log tau/dN =', slope, 'on N', Ns, ' bound log(1/q)=', np.log(4.0), ' recalled SIS V=', V_sis)
