"""X016 (S004): variance of the smeared null stress S_v in the K012 optimal quasi-free states and in the vacuum, at fixed x_perp
(L=0, one massless Dirac field, unit widths). For a pure quasi-free state with projector gamma, Var dGamma(M) = Tr(M gamma M (1-gamma)).
Both spins are independent copies: mean x2, variance x2.
Usage: python3 x016_fluct.py OUT.json"""
import sys, json, time
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import x013_constrained_state as X
def run(mu, Amax, Bmax, na, nb):
    t0 = time.time()
    aa, bb, ww = X.grid(Amax, Bmax, na, nb); pos = aa > 0
    M = X.build(aa, bb, ww)
    lam, V = np.linalg.eigh(M + np.diag(mu*bb)) if mu is not None else (None, None)
    if mu is None:
        G = np.diag((~pos).astype(float))
    else:
        Vo = V[:, lam < 0]; G = Vo@Vo.T; del V, Vo
    Q = G - np.diag((~pos).astype(float))
    S = float(np.sum(M*Q)); P = float(np.sum(bb*np.diag(Q)))
    MG = M@G
    var = float(np.trace(M@M@G) - np.sum(MG*MG.T))        # Tr(M G M) - Tr(M G M G)
    return dict(mu=mu, Bmax=Bmax, nb=nb, na=na, S=2*S, P=2*P, var=2*var, sigma=float(np.sqrt(2*var)),
                snr=abs(2*S)/float(np.sqrt(2*var)), sec=round(time.time()-t0, 1))
out = []
for (mu, Bmax, nb) in [(None, 14.0, 60), (None, 28.0, 100), (16.0, 3.0, 40), (4.0, 3.5, 40), (1.0, 14.0, 60), (1.0, 14.0, 100), (0.25, 30.0, 160)]:
    r = run(mu, 8.0, Bmax, 20, nb); out.append(r); print(r, flush=True)
    json.dump(out, open(sys.argv[1], 'w'), indent=1)
