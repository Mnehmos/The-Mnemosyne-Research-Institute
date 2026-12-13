#!/usr/bin/env python3
"""V12 validation. (V1) T_vv channel blocks of v12 vs v03d/v10 ground values (same grid). (V2) vacuum variance of T_00
from v12 (in-model) vs an independent lab-frame integral:
  Var_vac(T00) = (2pi)^-6 int d^4P |fhat(P)|^2 I00(P),  I00(P) = int d3p d3q delta^4(P-p-q) ((E_p-E_q)/2)^2 Tr[Pi+(p) Pi-(-q)]
with Pi+(p) = (1 + alpha.p^)/2, Pi-(-q) = (1 + alpha.q^)/2 (negative-energy projector at momentum -q, massless):
  Tr = 1 + p^.q^.   Isotropic Gaussian -> 2-D integral over (omega, |K|)."""
import json, sys, numpy as np
from scipy import integrate, optimize
from scipy.linalg import eigh
sys.path.insert(0, '.')
from v12_joint_tensor_noise import channel_matrices
from v03d_full_bdg import channel as v03d_channel
out = {}
# (V1)
nP, nx, Pmax = 40, 24, 10
v1 = []
for mz in [0, 1, 2]:  # after the d_v = (d_t+d_z)/2 fix (first run showed an exact factor 2)
    ch = channel_matrices(mz, +1, nP, nx, Pmax); n = ch['n']
    lam, V = eigh(ch['Tvv']); wp = (np.abs(V[:n]) ** 2).sum(0)
    E0 = -(np.where(lam < 0, -lam, 0) * wp).sum() - (np.where(lam > 0, lam, 0) * (1 - wp)).sum()
    E0ref = v03d_channel(0.0, mz, nP, nx, Pmax)[0]
    v1.append(dict(mz=mz, E0_v12=float(E0), E0_v03d=E0ref, rel=abs(E0 / E0ref - 1)))
out['V1_Tvv_vs_v03d'] = v1
# (V2) in-model vacuum variance of T00 summed over channels
tot = 0.0
for mz in range(-10, 11):
    ch = channel_matrices(mz, +1, nP, nx, Pmax); n = ch['n']
    B = ch['T00'][:n, n:]; tot += 2 * float((np.abs(B) ** 2).sum())
out['V2_model_var_T00'] = tot
def I00(om, K):
    # lab frame, K along z (isotropic)
    if om <= K: return 0.0
    xs, ws = np.polynomial.legendre.leggauss(48); tot = 0.0
    Kv = np.array([0, 0, K])
    for c, wc in zip(xs, ws):
        d = np.array([np.sqrt(1 - c * c), 0, c])
        r = (om * om - K * K) / (2 * (om - K * c))          # massless: |p| + |K - p| = om
        p = r * d; q = Kv - p; Ep, Eq = r, np.linalg.norm(q)
        dfdr = 1 - (d @ q) / Eq
        tr = 1 + (p @ q) / (Ep * Eq)
        tot += wc * 2 * np.pi * r * r / abs(dfdr) * ((Ep - Eq) / 2) ** 2 * tr
    return tot
val = integrate.dblquad(lambda K, om: 4 * np.pi * K * K * np.exp(-(om * om + K * K)) * I00(om, K), 0, 12, 0, lambda om: om, epsabs=1e-14, epsrel=1e-7)[0]
out['V2_labframe_var_T00'] = val / (2 * np.pi) ** 6
out['V2_ratio'] = out['V2_model_var_T00'] / out['V2_labframe_var_T00']
print(json.dumps(out, indent=1)); json.dump(out, open(sys.argv[1], 'w'), indent=1)
