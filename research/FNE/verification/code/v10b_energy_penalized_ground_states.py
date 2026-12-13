#!/usr/bin/env python3
"""V10b: corrects v10. In v10 the 'ground state' filled every numerically-zero eigenvector of the discretized operator
(arbitrary sign of ~1e-30 eigenvalues), giving meaningless energies (~1.7e3 per channel). Here the degeneracy is broken
physically: for each delta > 0 take the quasi-free ground state G(delta) of  X = T_vv(f) + delta * H  (H = free
Hamiltonian; one-particle operator diag(E, -E) in the electron (+) Dirac-sea picture). As delta -> 0+ this selects the
minimum-energy ground state of T_vv; finite delta gives the energy-penalised optimum (a trade-off curve).
For each delta (all channels m_z <= 8, both spins, +-m_z):
   mean_T = Tr(G M) - Tr(G0 M),  Var_T = ||(1-G) M G||_F^2  (exact in the discretized model),  <H>,  <N>.
Isotropic 4-D Gaussian sigma = 1, m = 0, grid (48, 32, 12) as v03d.  NUMERICAL ONLY.
Part B: number-conserving Slater states (electrons and positrons, orbitals = eigenvectors of Q with
lambda < -1e-9 |lambda_min| or among the 60 strongest pair-noise blockers), greedy SNR path with <H> recorded."""
import json, sys, time, numpy as np
from scipy.linalg import eigh
from v03d_full_bdg import blocks
from v03_iso4d_particle import grid
m = 0.0; nP, nx, Pmax = 48, 32, 12; MZ = 8
deltas = [0.0, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5, 1e-4]
P, x, W = grid(nP, nx, Pmax, m); E = np.sqrt(P ** 2 + m ** 2)
res = {dl: dict(mean=0.0, var=0.0, H=0.0, N=0.0) for dl in deltas}
chans = []; t0 = time.time()
for mz in range(0, MZ + 1):
    Q, B = blocks(m, mz, nP, nx, Pmax); n = Q.shape[0]; mult = 2 * (1 if mz == 0 else 2)
    M = np.block([[Q, B], [B.T, -Q]]); Hd = np.concatenate([E, -E])
    trM0 = np.trace(M[n:, n:])
    for dl in deltas:
        X = M + dl * np.diag(Hd)
        lam, V = eigh(X)
        if dl == 0.0: occ = V[:, lam < 0]                      # the naive (v10) choice, for comparison
        else: occ = V[:, lam < 0]
        G = occ @ occ.T
        mean = np.trace(G @ M) - trM0
        R = M @ occ; var = float((R ** 2).sum() - ((occ.T @ R) ** 2).sum())     # ||(1-G) M G||_F^2
        dg = np.diag(G); H = float((dg[:n] * E).sum() + ((1 - dg[n:]) * E).sum())
        N = float(dg[:n].sum() + (1 - dg[n:]).sum())
        r = res[dl]; r['mean'] += mult * mean; r['var'] += mult * var; r['H'] += mult * H; r['N'] += mult * N
    lq, U = eigh(Q); Cm = U.T @ B @ U
    chans.append(dict(mz=mz, mult=mult, lq=lq, U=U, C=Cm, R=(Cm ** 2).sum(1), Cc=(Cm ** 2).sum(0), Vvac=float((B ** 2).sum()),
                      Eorb=(U ** 2 * E[:, None]).sum(0)))
    print('channel', mz, 'done', round(time.time() - t0), 's', flush=True)
Vtot = sum(c['mult'] * c['Vvac'] for c in chans)
partA = [dict(delta=dl, mean=r['mean'], sd=float(np.sqrt(max(r['var'], 0))), SNR=(-r['mean'] / np.sqrt(r['var']) if r['var'] > 0 else float('inf')),
              H=r['H'], N=r['N']) for dl, r in res.items()]
# Part B
lmin = min(c['lq'].min() for c in chans); tol = 1e-9 * abs(lmin)
cand = set()
for ci, c in enumerate(chans):
    for i in np.where(c['lq'] < -tol)[0]: cand.add((ci, 'e', int(i))); cand.add((ci, 'p', int(i)))
    for i in np.argsort(-c['R'])[:60]: cand.add((ci, 'e', int(i)))
    for i in np.argsort(-c['Cc'])[:60]: cand.add((ci, 'p', int(i)))
cand = sorted(cand)
def run_greedy(species):
    selE = {ci: [] for ci in range(len(chans))}; selP = {ci: [] for ci in range(len(chans))}
    mean, var, H = 0.0, Vtot, 0.0; best = 0.0; path = []; chosen = set()
    while len(chosen) < 400:
        bestc = None
        for o in cand:
            if o in chosen or o[1] not in species: continue
            ci, sp_, i = o; c = chans[ci]; mu = c['mult']
            dv = (-c['R'][i] + (c['C'][i, selP[ci]] ** 2).sum()) if sp_ == 'e' else (-c['Cc'][i] + (c['C'][selE[ci], i] ** 2).sum())
            m2, v2 = mean + mu * c['lq'][i], var + mu * dv
            if v2 <= 0: continue
            r = -m2 / np.sqrt(v2)
            if r > best + 1e-12: best, bestc, bm, bv = r, o, m2, v2
        if bestc is None: break
        ci, sp_, i = bestc; chosen.add(bestc); (selE if sp_ == 'e' else selP)[ci].append(i)
        mean, var = bm, bv; H += chans[ci]['mult'] * chans[ci]['Eorb'][i]
        path.append(dict(k=len(chosen), mean=mean, sd=float(np.sqrt(var)), SNR=best, H=H))
    return path
pe = run_greedy({'e'}); pep = run_greedy({'e', 'p'})
pick = lambda path: [path[i] for i in sorted(set([0, 1, 3, 7, 15, 31, 63, 127, 255, len(path) - 1])) if i < len(path)]
out = dict(window='isotropic 4-D Gaussian sigma=1 (t,x,y,z), m=0', grid=[nP, nx, Pmax], channels_mz_max=MZ,
           vacuum_sd=float(np.sqrt(Vtot)), partA_energy_penalized=partA,
           partB_slater_electrons_only=pick(pe), partB_slater_electrons_and_positrons=pick(pep), sec=round(time.time() - t0))
print(json.dumps(out, indent=1)); json.dump(out, open(sys.argv[1], 'w'), indent=1)
