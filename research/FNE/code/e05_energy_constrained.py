#!/usr/bin/env python3
"""FNE E05: the largest negative null energy at fixed momentum budget, for double-null Gaussian
smearing at a fixed transverse point (m = 0, sigma_u = sigma_v = 1), over quasi-free states of
particles (Slater states and mixtures, 0 <= rho <= 1, two spins).

Q = q_a (x) G exactly (light-front reduction, m = 0). B = 1 (x) b is the P_u momentum.
For a multiplier mu > 0:  inf_rho Tr rho (Q + mu B) = -Tr (Q + mu B)^-,  and
  Q + mu B = sum_k |k><k| (x) (lambda_k G + mu b).
 (i)  Exact numerics: the b-operator lambda G + mu b on a b-grid for each negative lambda_k.
 (ii) Semiclassical: Tr(lambda G + mu b)^- = lambda^2 ||G||_2^2 / (2 mu) with ||G||_2^2 = int e^{-b^2} db = sqrt(pi),
      so NNE_max(P) = 2 sqrt(S P), S = (sqrt(pi)/2) * 2 * sum_k lambda_k^2 (factor 2 for spin).
 (iii) The same with the total free energy E = P_u + P_v: semiclassical in (b, kappa); the a-operator
      G^(kappa) q_a + mu a for each kappa.
Comparison: CP085's claimed bound |S_v| <= C* sqrt(N P_u / L_u) / L_v^3 with C* = 0.0229800022507 (N = 1 field).
"""
import json, sys
import numpy as np
from numpy.polynomial.legendre import leggauss

def qa(amax=10.0, na=100):
    x, w = leggauss(na); a = amax * (x + 1) / 2; w = w * amax / 2
    K = (a[:, None] + a[None, :]) * np.sqrt(a[:, None] * a[None, :]) * np.exp(-(a[:, None] - a[None, :]) ** 2 / 2) / (4 * np.pi ** 2)
    M = np.sqrt(w)[:, None] * K * np.sqrt(w)[None, :]
    return a, w, M

def exact_b(lams, mu, bmax=None, db=0.2):
    """Exact Tr of the negative part of lambda G + mu b on L^2(0, bmax), for each lambda < 0 (spin factor 2)."""
    tot_neg = 0.0; tot_P = 0.0; tot_S = 0.0
    for lam in lams:
        L = abs(lam)
        bm = bmax if bmax else 4 * L * np.sqrt(2 * np.pi) / mu + 8
        b = np.arange(db / 2, bm, db)
        G = np.exp(-(b[:, None] - b[None, :]) ** 2 / 2) * db
        H = -L * G + mu * np.diag(b)
        ev, V = np.linalg.eigh(H)
        neg = ev < 0
        Vn = V[:, neg]
        P = np.sum((Vn ** 2) * b[:, None])
        S = -L * np.sum(Vn * (G @ Vn))
        tot_neg += -ev[neg].sum(); tot_P += P; tot_S += S
    return 2 * tot_S, 2 * tot_P

if __name__ == '__main__':
    out = {}
    a, w, M = qa()
    lam_all = np.linalg.eigvalsh(M)
    lams = lam_all[lam_all < 0]
    out['negative_eigs_qa'] = lams.tolist()
    S = (np.sqrt(np.pi) / 2) * 2 * np.sum(lams ** 2)
    out['S'] = S; out['semiclassical_coefficient_2sqrtS'] = 2 * np.sqrt(S)
    out['CP085_Cstar'] = 0.0229800022507
    out['ratio_Cstar_over_attained'] = 0.0229800022507 / (2 * np.sqrt(S))
    curve = []
    big = lams[lams < -1e-3 * abs(lams.min())]
    for mu in [3e-4, 1e-4, 3e-5, 1e-5, 3e-6]:
        nne, P = exact_b(big, mu)
        curve.append({'mu': mu, 'NNE': nne, 'P_u': P, 'NNE_over_sqrtP': nne / np.sqrt(P), 'semiclassical_pred': -2 * np.sqrt(S * P)})
        print(curve[-1], flush=True)
    out['exact_curve_Pu'] = curve
    # (iii) total energy constraint, semiclassical in (b, kappa)
    amat = np.diag(a)  # a-operator in the Nystrom basis (diagonal)
    kap = np.linspace(-8, 8, 801); dk = kap[1] - kap[0]
    res = []
    for mu in [1e-4, 1e-5, 1e-6]:
        trneg = 0.0
        for k in kap:
            Gh = np.sqrt(2 * np.pi) * np.exp(-k * k / 2)
            ev = np.linalg.eigvalsh(Gh * M + mu * amat)
            e = ev[ev < 0]
            trneg += np.sum(e ** 2) / (2 * mu) * dk / (2 * np.pi)
        trneg *= 2  # spin
        # F(mu) = inf Tr rho (Q + mu E) = -trneg ;  NNE(E) >= sup_mu [-trneg(mu) - mu E]; record S_E = mu * trneg
        res.append({'mu': mu, 'mu_times_trneg': mu * trneg})
        print(res[-1], flush=True)
    out['energy_constrained_semiclassical'] = res
    out['note'] = ('If mu*trneg(mu) -> S_E (constant) as mu -> 0, then NNE_max(E) ~ 2 sqrt(S_E E) at large E; '
                   'P_v adds only O(1) per orbital, so S_E -> S.')
    json.dump(out, open(sys.argv[1], 'w'), indent=1, default=float)
