#!/usr/bin/env python3
"""V12: joint mean/covariance of smeared T_vv, T_uu and T_00 for the massless free Dirac field, isotropic 4-D Gaussian
sampling (sigma = 1 in t,x,y,z), in a discretized full one-particle space (positive AND negative energy solutions,
Dirac-sea picture), azimuthal channels m_z and spin labels s.

Construction (no hand-derived channel phases):
 * solutions w(k) e^{-i(eps t - k.x)} with eps = +|k| (U_s) or -|k| (W_s);  U_s ∝ (1 + alpha.k^) r_s,
   W_s ∝ (1 - alpha.k^) r_s, r_s the fixed unit spinor with alpha_z r = -r, Sigma_z r = s r (s = +-1).
 * one-particle matrix of a smeared Re psi^dag Gamma i d psi form:   (2pi)^-3 fhat(eps-eps', k-k') g(k,k') w^dag Gamma w'
       T_00 : Gamma = 1,              g = (eps + eps')/2
       T_vv : Gamma = (1 - alpha_z)/2, g = ((eps - k_z)/2 + (eps' - k'_z)/2)/2  (v = t + z, d_v = (d_t + d_z)/2;
              T_vv = T(k,k)/4 for k = (1,0,0,1), the normalization of v03d, CII-04 and arXiv:2405.10228)
       T_uu : Gamma = (1 + alpha_z)/2, g = ((eps + k_z)/2 + (eps' + k'_z)/2)/2
 * rotation covariance: w(phi) = e^{i s phi/2} S(phi) w(0), S = exp(-i Sigma_z phi/2) commuting with Gamma, so the
   spinor overlap at azimuth difference D = phi - phi' is EXACTLY  O0 + O1 e^{-i s D}  (O0: Sigma_z = s components,
   O1: Sigma_z = -s components). With fhat's angular factor exp(P P' sin sin' cos D), the channel-m_z element is
   2pi [O0 I_mz(z) + O1 I_{mz+s}(z)] (up to the common sign convention of the azimuthal transform), z = P P' s s'.
 * quasi-free states: projector G on the discretized space; vacuum G0 = negative-energy solutions.
   mean_A = Tr(G A) - Tr(G0 A);  Cov(A,B) = Re Tr(G A (1-G) B).
Validation: (V1) T_vv blocks reproduce v03d ground values per channel; (V2) vacuum variance of T_00 against an
independent lab-frame two-body phase-space integral (spin trace), see v12_check.
NUMERICAL ONLY (finite grid; variances are in-model)."""
import json, sys, time, numpy as np
from scipy.linalg import eigh
from scipy.special import ive
from v03_iso4d_particle import grid

s_ = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
Z2, I2 = np.zeros((2, 2)), np.eye(2)
al = [np.block([[Z2, si], [si, Z2]]) for si in s_]; I4 = np.eye(4)
SigZ = np.block([[s_[2], Z2], [Z2, s_[2]]])
Gam = {'T00': I4, 'Tvv': (I4 - al[2]) / 2, 'Tuu': (I4 + al[2]) / 2}

def ref_spinor(s):
    # common eigenvector of alpha_z (-1) and Sigma_z (s)
    M = al[2] + 3 * SigZ * (-s)        # alpha_z=-1 & Sigma_z=s  <=> eigenvalue -1 + (-3) = -4 is the unique minimum
    w, V = np.linalg.eigh(M); r = V[:, 0]
    assert abs(w[0] + 4) < 1e-12
    return r

def solutions(P, x, s, sign):
    r = ref_spinor(s); sn = np.sqrt(1 - x ** 2)
    W = []
    for Pi, xi, si in zip(P, x, sn):
        kh = np.array([si, 0.0, xi])                  # azimuth 0
        w = (I4 + sign * (al[0] * kh[0] + al[2] * kh[2])) @ r / 2
        W.append(w / np.linalg.norm(w))
    return np.array(W)                                 # (n,4)

def channel_matrices(mz, s, nP, nx, Pmax):
    P, x, Wt = grid(nP, nx, Pmax, 0.0); n = len(P); sn = np.sqrt(1 - x ** 2); sw = np.sqrt(Wt)
    sol = {+1: solutions(P, x, s, +1), -1: solutions(P, x, s, -1)}
    eps = {+1: P, -1: -P}; kz = P * x
    proj_s = np.diag((np.diag(SigZ) == s).astype(float)); proj_m = np.eye(4) - proj_s
    z = np.outer(P * sn, P * sn)
    ang0 = ive(mz, z); ang1 = ive(mz + s, z)                       # scaled by e^{-z}; compensated below
    base = np.exp(-np.add.outer(P ** 2, P ** 2) / 2 + np.outer(P * x, P * x) + z)   # e^{-|k|^2/2 - |k'|^2/2 + kk'xx'} e^{z}
    c = (2 * np.pi) ** -3 * 2 * np.pi
    out = {}
    for name, G in Gam.items():
        blocks = {}
        for a_ in (+1, -1):
            for b_ in (+1, -1):
                wa, wb = sol[a_], sol[b_]
                O0 = wa.conj() @ G @ proj_s @ wb.T; O1 = wa.conj() @ G @ proj_m @ wb.T
                if name == 'T00': g = np.add.outer(eps[a_], eps[b_]) / 2
                elif name == 'Tvv': g = ((eps[a_] - kz)[:, None] / 2 + (eps[b_] - kz)[None, :] / 2) / 2     # i d_v = (i d_t + i d_z)/2 -> (eps - k_z)/2
                else: g = ((eps[a_] + kz)[:, None] / 2 + (eps[b_] + kz)[None, :] / 2) / 2                  # i d_u -> (eps + k_z)/2
                ft = np.exp(-np.subtract.outer(eps[a_], eps[b_]) ** 2 / 2) * base
                K = c * g * ft * (O0 * ang0 + O1 * ang1)
                blocks[(a_, b_)] = sw[:, None] * K * sw[None, :]
        M = np.block([[blocks[(1, 1)], blocks[(1, -1)]], [blocks[(-1, 1)], blocks[(-1, -1)]]])
        out[name] = (M + M.conj().T) / 2
        out[name + '_herm_err'] = float(np.abs(M - M.conj().T).max())
    out['E'] = np.concatenate([P, -P]); out['n'] = n
    return out

def qf_stats(occ, ops, n):
    """occ: orthonormal columns spanning the filled one-particle subspace (Dirac-sea picture)."""
    res = {}; R = {}; PR = {}
    for a in ops:
        R[a] = ops[a] @ occ; PR[a] = R[a] - occ @ (occ.conj().T @ R[a])
        res['mean_' + a] = float(np.real(np.vdot(occ, R[a])) - np.real(np.trace(ops[a][n:, n:])))
    names = list(ops)
    for i, a in enumerate(names):
        for b in names[i:]:
            res['cov_%s_%s' % (a, b)] = float(np.real(np.vdot(R[a], PR[b])))       # Re Tr(G A (1-G) B)
    return res

if __name__ == '__main__':
    nP, nx, Pmax = [int(v) for v in sys.argv[2].split(',')] if len(sys.argv) > 2 else (40, 24, 10)
    MZ = int(sys.argv[3]) if len(sys.argv) > 3 else 6
    cs = [float(v) for v in sys.argv[4].split(',')] if len(sys.argv) > 4 else [0.0, 0.01, 0.03, 0.1, 0.3, 1.0]; deltas = [1e-5, 1e-4]
    names = ['Tvv', 'Tuu', 'T00']
    agg = {}; valid = []; t0 = time.time()
    def add(key, st, mult):
        a = agg.setdefault(key, {})
        for k, v in st.items(): a[k] = a.get(k, 0.0) + mult * v
    for s in (+1,):                                   # s = -1 is the mirror of (s=+1, -m_z): multiplicity 2
        for mz in range(-MZ, MZ + 1):
            ch = channel_matrices(mz, s, nP, nx, Pmax); n = ch['n']; mult = 2
            occ0 = np.vstack([np.zeros((n, n)), np.eye(n)])
            ops = {k: ch[k] for k in names}
            add('vacuum', qf_stats(occ0, ops, n), mult)
            for c in cs:
                for dl in deltas:
                    X = ops['Tvv'] + c * ops['T00'] + dl * np.diag(ch['E'])
                    lv, V = eigh(X); occ = V[:, lv < 0]
                    st = qf_stats(occ, ops, n)
                    dg = (np.abs(occ) ** 2).sum(1); st['H'] = float((dg[:n] * ch['E'][:n]).sum() + ((1 - dg[n:]) * ch['E'][:n]).sum())
                    add(('c', c, dl), st, mult)
            valid.append(dict(mz=mz, herm_err=max(ch[k + '_herm_err'] for k in names)))
            print('mz', mz, 'done', round(time.time() - t0), 's', flush=True)
    def summary(a):
        r = {k: a[k] for k in a if k.startswith('mean') or k == 'H'}
        for x_ in names: r['sd_' + x_] = float(np.sqrt(max(a['cov_%s_%s' % (x_, x_)], 0)))
        r['corr_vv_00'] = a['cov_Tvv_T00'] / np.sqrt(a['cov_Tvv_Tvv'] * a['cov_T00_T00']) if a['cov_Tvv_Tvv'] > 0 else None
        r['corr_vv_uu'] = a['cov_Tvv_Tuu'] / np.sqrt(a['cov_Tvv_Tvv'] * a['cov_Tuu_Tuu']) if a['cov_Tvv_Tvv'] > 0 else None
        r['SNR_vv'] = -r['mean_Tvv'] / r['sd_Tvv'] if r['sd_Tvv'] > 0 else float('inf')
        return r
    vac = summary(agg['vacuum'])
    rows = []
    for key, a in agg.items():
        if key == 'vacuum': continue
        r = summary(a); r['c'], r['delta'] = key[1], key[2]
        r['sd00_over_vac'] = r['sd_T00'] / vac['sd_T00']; r['sd00_over_absmean_vv'] = r['sd_T00'] / abs(r['mean_Tvv'])
        rows.append(r)
    out = dict(window='isotropic 4-D Gaussian sigma=1, m=0', grid=[nP, nx, Pmax], MZ=MZ, vacuum=vac, scan=rows, validation=valid,
               sec=round(time.time() - t0))
    json.dump(out, open(sys.argv[1], 'w'), indent=1)
    print(json.dumps(vac, indent=1))
    for r in rows: print({k: (round(v, 6) if isinstance(v, float) else v) for k, v in r.items()})
