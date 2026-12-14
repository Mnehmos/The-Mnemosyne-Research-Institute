"""X017 (S004): Pareto-optimal states gamma = 1(M + mu b < 0) are eigenstates of dGamma(M + mu b), so
Var(S_v) = mu^2 Var(P_u) and corr(S_v, P_u) = -1 exactly. Check the identity against X016's direct variance, then push the
signal-to-noise ratio |<S>|/sigma(S) to small mu with the cheap form Var(P) = Tr(b g b) - Tr(b g b g).
Usage: python3 x017_snr.py OUT.json"""
import sys, json, time
import numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import x013_constrained_state as X
def run(mu, Bmax, nb, na=20, Amax=8.0):
    t0 = time.time(); aa, bb, ww = X.grid(Amax, Bmax, na, nb); pos = aa > 0
    M = X.build(aa, bb, ww); M[np.diag_indices_from(M)] += mu*bb
    lam, V = np.linalg.eigh(M); del M
    Vo = V[:, lam < 0]; del V
    # Q = gamma - P_- ; S = Tr((M+mu b)Q) - mu P ; Tr(h gamma) = sum of negative eigenvalues; Tr(h P_-) = diag sum on neg sheet
    M = X.build(aa, bb, ww)
    trMg = float(np.einsum('ik,ij,jk->', Vo, M, Vo)); trMvac = float(np.trace(M[np.ix_(~pos, ~pos)])); del M
    gdiag = np.sum(Vo*Vo, 1)
    P = float(np.sum(bb*gdiag) - np.sum(bb[~pos]))
    S = trMg - trMvac
    W = Vo.T@(bb[:, None]*Vo)                      # b in the occupied basis
    varP = float(np.sum(bb*bb*gdiag) - np.sum(W*W))  # Tr(b g b) - Tr(b g b g)
    sig = abs(mu)*np.sqrt(2*varP)
    return dict(mu=mu, Bmax=Bmax, nb=nb, S=2*S, P=2*P, varP=2*varP, sigma=float(sig), snr=float(abs(2*S)/sig), sec=round(time.time()-t0, 1))
out = []
for (mu, Bmax, nb) in [(1.0, 14.0, 100), (0.25, 30.0, 160), (0.125, 60.0, 200), (0.0625, 120.0, 240), (0.03125, 240.0, 240)]:
    r = run(mu, Bmax, nb); out.append(r); print(r, flush=True); json.dump(out, open(sys.argv[1], 'w'), indent=1)
