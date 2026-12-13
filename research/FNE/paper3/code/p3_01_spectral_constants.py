#!/usr/bin/env python3
"""Paper III, P3-01: spectral constants of the 2D (fixed transverse point) double-null problem, m = 0,
unit-SD Gaussian f_v, f_u.  One spin copy, one charge:  T1 = M (x) G on L^2(R+,da) (x) L^2(R+,db),
M(a,a') = (a+a') sqrt(aa') F(a-a') / (4 pi^2),  F(x) = exp(-x^2/2),  G(b,b') = exp(-(b-b')^2/2) = 2 pi Pi f_u Pi.
Pair kernel (one copy):  B~ = (2pi)^-2 (a1-a2) sqrt(a1 a2) F(a1+a2) G(b1+b2).
Outputs: negative eigenvalues of M (convergence in quadrature), sum lambda^2, sum |lambda|,
 S_part = sqrt(pi) sum lambda^2 (2 spins, particles), S_tot = 2 S_part (particles+antiparticles),
 one-particle constant lambda_1 sqrt(2 pi), pair trace norms.  Writes JSON to argv[1]."""
import json, sys
import numpy as np
from numpy.polynomial.legendre import leggauss

def nodes(L, n):
    x, w = leggauss(n); return L*(x+1)/2, w*L/2

def M_eigs(amax, na):
    a, w = nodes(amax, na)
    K = (a[:,None]+a[None,:])*np.sqrt(a[:,None]*a[None,:])*np.exp(-(a[:,None]-a[None,:])**2/2)/(4*np.pi**2)
    ev = np.linalg.eigvalsh(np.sqrt(w)[:,None]*K*np.sqrt(w)[None,:])
    return ev

def tracenorm(kern, L, n):
    x, w = nodes(L, n)
    A = np.sqrt(w)[:,None]*kern(x[:,None], x[None,:])*np.sqrt(w)[None,:]
    s = np.linalg.svd(A, compute_uv=False)
    return s.sum(), (s**2).sum()

out = {'conv': []}
for amax, na in [(10,100),(12,160),(14,220),(16,300)]:
    ev = M_eigs(amax, na); neg = ev[ev < 0]
    big = neg[neg < -1e-13]
    out['conv'].append({'amax':amax,'na':na,'lam':sorted(big.tolist())[:4],
        'sum_lam2': float((neg**2).sum()), 'sum_abs_lam_sig': float(-big.sum()), 'lam_max': float(ev.max())})
    print(out['conv'][-1], flush=True)
lam = np.array(out['conv'][-1]['lam']); s2 = out['conv'][-1]['sum_lam2']; s1 = out['conv'][-1]['sum_abs_lam_sig']
S_part = np.sqrt(np.pi)*s2; S_tot = 2*S_part
out.update({
 'lambda1': lam[0],
 'one_particle_const_lambda1_sqrt2pi': lam[0]*np.sqrt(2*np.pi),
 'S_part': S_part, 'S_tot': S_tot,
 'coef_charge_restricted_2sqrtS_part': 2*np.sqrt(S_part),
 'coef_unrestricted_2sqrtS_tot': 2*np.sqrt(S_tot),
 'rigorous_coef_Rumin_2sqrt3S_tot': 2*np.sqrt(3*S_tot),
 'mode_cutoff_slope_4sum_abs_lam': 4*s1,
 'FG_bound_unit': 1/(96*np.pi**3),
 'CP085_Cstar': 0.0229800022507,
})
# pair trace norm
tn_a = [tracenorm(lambda x,y: (x-y)*np.sqrt(x*y)*np.exp(-(x+y)**2/2), L, n) for L,n in [(10,120),(14,200)]]
tn_b = [tracenorm(lambda x,y: np.exp(-(x+y)**2/2), L, n) for L,n in [(10,120),(14,200)]]
Bt1 = tn_a[-1][0]*tn_b[-1][0]/(4*np.pi**2)
out.update({'pair_a_tracenorm': [t[0] for t in tn_a], 'pair_b_tracenorm': [t[0] for t in tn_b],
            'pair_a_hs2': [t[1] for t in tn_a], 'pair_b_hs2': [t[1] for t in tn_b],
            'pair_tracenorm_one_copy': Bt1, 'C_B_two_spins': 2*Bt1})
for k in ['lambda1','one_particle_const_lambda1_sqrt2pi','S_part','S_tot','coef_charge_restricted_2sqrtS_part',
          'coef_unrestricted_2sqrtS_tot','rigorous_coef_Rumin_2sqrt3S_tot','mode_cutoff_slope_4sum_abs_lam','C_B_two_spins']:
    print(k, out[k])
json.dump(out, open(sys.argv[1],'w'), indent=1, default=float)
