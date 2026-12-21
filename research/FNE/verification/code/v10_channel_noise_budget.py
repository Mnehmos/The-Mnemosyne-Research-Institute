#!/usr/bin/env python3
"""V10: channel-resolved noise budget for T_vv(f), isotropic 4-D Gaussian sampling (sigma = 1 in t,x,y,z), m = 0,
in the discretized full-Fock model of v03d (per spin copy, per azimuthal channel m_z; T_vv is exactly block-diagonal
in m_z by rotation symmetry about the null axis, and in the two spin copies by Lemma 1).

For every channel:
  V_vac  = ||B||_F^2                       vacuum variance (pair-creation noise) of this channel
  E0     = BdG ground value (v03d)        mean of T_vv in the channel's quasi-free ground state (an EIGENSTATE of the
                                           channel's discretized T_vv: variance zero inside the model)
  H0     = <H> of that ground state        free energy cost  (H = dGamma(E) on electrons and positrons)
  N0     = <N_e + N_p>                     mean excitation number
Global consequences reported:
  (i)  SNR if channels m_z <= J are put in their ground state and all others left in vacuum, J = 0, 1, ...
       (the situation of a channel-truncated optimisation, cf. the principal's 13 Dec consistency estimate)
  (ii) number-conserving Slater states: orbitals = eigenvectors of the particle kernel Q (electrons and/or
       positrons); mean = sum of their eigenvalues; variance = ||(1-g_e) B (1-g_p)||_F^2 (Pauli blocking of pair
       noise; number part has zero leakage on eigen-orbitals inside the grid). A greedy search over orbital sets gives
       an ACHIEVABLE value (lower bound on the best Slater SNR in this discretized model), not an optimum.
NUMERICAL ONLY: finite grid; inside-model variance zero does not certify a continuum eigenstate."""
import json, sys, time, numpy as np
from scipy.linalg import eigh
from v03d_full_bdg import blocks
from v03_iso4d_particle import grid

def channel_data(m, mz, nP, nx, Pmax):
    Q, B = blocks(m, mz, nP, nx, Pmax); n = Q.shape[0]
    P, x, W = grid(nP, nx, Pmax, m); E = np.sqrt(P ** 2 + m ** 2)
    M = np.block([[Q, B], [B.T, -Q]]); lam, V = eigh(M)
    occ = V[:, lam < 0]; G = occ @ occ.T                         # filled one-particle projector (Dirac-sea picture)
    Ne = np.trace(G[:n, :n]); Np = n - np.trace(G[n:, n:])
    H0 = (np.diag(G[:n, :n]) * E).sum() + ((1 - np.diag(G[n:, n:])) * E).sum()
    wp = (V[:n] ** 2).sum(0)
    E0 = -(np.where(lam < 0, -lam, 0) * wp).sum() - (np.where(lam > 0, lam, 0) * (1 - wp)).sum()
    # check: E0 equals Tr(G M) - Tr(G0 M) with G0 = sea
    E0_check = np.trace(G @ M) - np.trace(M[n:, n:])
    lq, U = eigh(Q)
    return dict(Q=Q, B=B, E=E, lq=lq, U=U, Vvac=float((B ** 2).sum()), E0=float(E0), E0_check=float(E0_check),
                H0=float(H0), N0=float(Ne + Np))

if __name__ == '__main__':
    m = 0.0; nP, nx, Pmax = (48, 32, 12) if len(sys.argv) < 3 else map(int, sys.argv[2].split(','))
    t0 = time.time(); ch = []
    for mz in range(0, 20):
        d = channel_data(m, mz, nP, nx, Pmax); d['mz'] = mz; d['mult'] = 2 * (1 if mz == 0 else 2)  # spin x (+-mz)
        ch.append(d)
        if mz > 4 and d['Vvac'] < 1e-8 * ch[0]['Vvac'] and abs(d['E0']) < 1e-8 * abs(ch[0]['E0']): break
    tab = [{k: (d[k] if k in ('mz', 'mult') else float(d[k])) for k in ('mz', 'mult', 'Vvac', 'E0', 'E0_check', 'H0', 'N0')} for d in ch]
    Vtot = sum(d['mult'] * d['Vvac'] for d in ch); Etot = sum(d['mult'] * d['E0'] for d in ch)
    Htot = sum(d['mult'] * d['H0'] for d in ch); Ntot = sum(d['mult'] * d['N0'] for d in ch)
    trunc = []
    for J in range(len(ch)):
        mean = sum(d['mult'] * d['E0'] for d in ch if d['mz'] <= J)
        var = sum(d['mult'] * d['Vvac'] for d in ch if d['mz'] > J)
        H = sum(d['mult'] * d['H0'] for d in ch if d['mz'] <= J)
        trunc.append(dict(J=J, mean=mean, sd_rest=float(np.sqrt(var)), SNR=(-mean / np.sqrt(var)) if var > 0 else float('inf'), H=H))
    # (ii) Slater (number-conserving) greedy search over eigen-orbitals of Q (electrons and positrons), applied
    # symmetrically to every equivalent copy (2 spins x +-m_z). With C = U^T B U (eigenbasis of Q on both sides):
    #   ||(1-g_e) B (1-g_p)||_F^2 = ||B||^2 - sum_{i in e} R_i - sum_{j in p} Cc_j + sum_{i in e, j in p} C_ij^2.
    for d in ch:
        d['C'] = d['U'].T @ d['B'] @ d['U']; d['R'] = (d['C'] ** 2).sum(1); d['Cc'] = (d['C'] ** 2).sum(0)
    # incremental greedy: state = (mean, var) and per-channel selected index lists
    cand = set()
    for ci, d in enumerate(ch):
        for i in np.where(d['lq'] < 0)[0]: cand.add((ci, 'e', int(i))); cand.add((ci, 'p', int(i)))
        for i in np.argsort(-d['R'])[:60]: cand.add((ci, 'e', int(i)))
        for i in np.argsort(-d['Cc'])[:60]: cand.add((ci, 'p', int(i)))
    cand = sorted(cand)
    selE = {ci: [] for ci in range(len(ch))}; selP = {ci: [] for ci in range(len(ch))}
    mean, var = 0.0, Vtot; best = 0.0; history = []; chosen = set()
    def delta(o):
        ci, sp_, i = o; d = ch[ci]; mu = d['mult']
        if sp_ == 'e': dv = -d['R'][i] + (d['C'][i, selP[ci]] ** 2).sum()
        else:          dv = -d['Cc'][i] + (d['C'][selE[ci], i] ** 2).sum()
        return mu * d['lq'][i], mu * dv
    while len(chosen) < 600:
        bestc = None
        for o in cand:
            if o in chosen: continue
            dm, dv = delta(o); m2, v2 = mean + dm, var + dv
            if v2 <= 0: continue
            r = -m2 / np.sqrt(v2)
            if r > best + 1e-12: best, bestc, bm, bv = r, o, m2, v2
        if bestc is None: break
        chosen.add(bestc); (selE if bestc[1] == 'e' else selP)[bestc[0]].append(bestc[2]); mean, var = bm, bv
        history.append(dict(n_orbitals_per_copy=len(chosen), added=[int(bestc[0]), bestc[1], int(bestc[2])],
                            lq=float(ch[bestc[0]]['lq'][bestc[2]]), mean=mean, sd=float(np.sqrt(var)), SNR=best))
    # energy of the final Slater selection: sum over chosen orbitals of <u|E|u> (electrons and positrons alike)
    Hsl = 0.0
    for ci, d in enumerate(ch):
        for i in selE[ci] + selP[ci]: Hsl += d['mult'] * float((d['U'][:, i] ** 2 * d['E']).sum())
    if history: history[-1]['H'] = Hsl
    out = dict(m=m, grid=[nP, nx, Pmax], channels=tab, totals=dict(Vvac=Vtot, sd_vac=float(np.sqrt(Vtot)), E0=Etot,
               H0=Htot, N0=Ntot, SNR_vacuum_noise_reference=-Etot / np.sqrt(Vtot)),
               truncation=trunc, slater_greedy=history, sec=round(time.time() - t0))
    print(json.dumps({k: v for k, v in out.items() if k != 'slater_greedy'}, indent=1))
    print('slater greedy final:', history[-1] if history else None, 'steps', len(history))
    json.dump(out, open(sys.argv[1], 'w'), indent=1)
