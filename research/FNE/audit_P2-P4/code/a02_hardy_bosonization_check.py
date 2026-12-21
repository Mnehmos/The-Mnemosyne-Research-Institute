#!/usr/bin/env python3
"""A-02: checks for the proposed proof of H-LT1 (sharp Hardy-space kinetic inequality Tr(D gamma) >= pi Int rho^2).

Proof route (see AUDIT_PAPER3.md): on the Fock space over H^2(R), dGamma(D) = Int_0^inf j_k^* j_k dk with
j_k = Int c^*(b) c(b+k) db; then <dGamma(D)> = Int ||j_k Psi||^2 >= Int |<j_k>|^2 = pi Int rho^2.

Checks:
 (1) Discrete identity on the one-sided lattice b = 0,1,...,L-1:
       H = sum_b b n_b  ==  sum_{n>=1} j_n^* j_n + N(N-1)/2     (exact, all Fock states with support in low modes)
     where j_n = sum_b c_b^* c_{b+n}. Verified as matrices on the full truncated Fock space (Jordan-Wigner).
     The N(N-1)/2 'zero-mode' term carries weight (2 pi/L) and vanishes in the infinite-volume limit.
 (2) Continuum kernel: the two-body remainder X of Int j_k^* j_k vanishes identically. Checked on random quadruples
     (x,y,z,w) with x+y = z+w: [1{x>z} - 1{x>w} - 1{y>z} + 1{y>w}] = 0 off ties.
 (3) Continuum inequality on random finite-rank 0 <= gamma <= 1 on H^2 (b-grid), and the rank-one equality case
     psi^(b) ~ e^{-b}.
"""
import json, sys, itertools
import numpy as np
from scipy.sparse import identity, kron, csr_matrix

out = {}
# (1) exact discrete identity
def ops(L):
    sz = csr_matrix(np.diag([1., -1.])); a = csr_matrix(np.array([[0., 1.], [0., 0.]]))  # annihilator on |1> -> |0>
    I = identity(2, format='csr')
    cs = []
    for j in range(L):
        m = identity(1, format='csr')
        for k in range(L):
            m = kron(m, sz if k < j else (a if k == j else I), format='csr')
        cs.append(m)
    return cs
maxerr = {}
for L in (6, 8, 10):
    c = ops(L); cd = [x.T.conj().tocsr() for x in c]
    n = [cd[b] @ c[b] for b in range(L)]
    N = sum(n); H = sum(b * n[b] for b in range(L))
    S = 0 * H
    for k in range(1, L):
        j = sum(cd[b] @ c[b + k] for b in range(L - k))
        S = S + j.T.conj() @ j
    R = H - S - (N @ N - N) / 2
    maxerr[L] = float(abs(R).max()) if R.nnz else 0.0
out['discrete_identity_max_abs_residual'] = maxerr

# (2) kernel sign identity
rng = np.random.default_rng(1)
bad = 0
for _ in range(200000):
    x, y, z = rng.random(3) * 10; w = x + y - z
    if w < 0: continue
    v = int(x > z) - int(x > w) - int(y > z) + int(y > w)
    bad += (v != 0)
out['kernel_nonzero_count_random'] = int(bad)

# (3) continuum inequality: b-grid on [0, B], u-density via Fourier
def check(gam_hat, db, bgrid):
    # gamma kernel in b: gam_hat (n x n), Hermitian, 0<=.<=1 (as operator on L^2(db))
    T = float(np.real(np.trace(np.diag(bgrid) @ gam_hat)) * 1.0)
    # rho^(k) = Int gam_hat(b+k, b) db  for k = m*db ; Int rho^2 = (1/pi) Int_0^inf |rho^(k)|^2 dk (+ k=0 handled by symmetry)
    n = len(bgrid); r = np.array([np.sum(np.diag(gam_hat, -m)) for m in range(n)])  # gam_hat[b+k, b]
    # discrete operator gamma_op = gam_hat * db (kernel times measure); trace etc. consistent:
    I = (np.abs(r[0]) ** 2 * 0.5 + np.sum(np.abs(r[1:]) ** 2)) * db / np.pi
    return T, I
res = []
B, n = 40.0, 800; bgrid = (np.arange(n) + 0.5) * B / n; db = B / n
for trial in range(12):
    rank = rng.integers(1, 8)
    V = (rng.normal(size=(n, rank)) + 1j * rng.normal(size=(n, rank))) * np.exp(-bgrid / rng.uniform(1, 6))[:, None]
    V *= np.exp(1j * np.outer(bgrid, rng.normal(size=rank) * 3))
    Q, _ = np.linalg.qr(V)                     # orthonormal in C^n
    occ = rng.uniform(0.2, 1.0, size=rank)
    G = (Q * occ) @ Q.conj().T                 # 0 <= G <= 1 on C^n
    gam_hat = G / db                           # kernel w.r.t. db
    T = float(np.real(np.sum(bgrid * np.diag(G))))          # Tr(D gamma) = sum b_i G_ii
    r = np.array([np.sum(np.diag(G, -m)) for m in range(n)])  # Int gam_hat(b+k,b) db
    I = (0.5 * abs(r[0]) ** 2 + np.sum(np.abs(r[1:]) ** 2)) * db / np.pi   # Int rho^2
    res.append({'rank': int(rank), 'Tr_Dgamma': T, 'pi_int_rho2': float(np.pi * I), 'ratio': float(np.pi * I / T)})
out['random_gamma'] = res
out['max_ratio_random'] = max(r['ratio'] for r in res)
# rank-one equality case psi^ = sqrt(2) e^{-b}
B2, n2 = 60.0, 6000; bg = (np.arange(n2) + 0.5) * B2 / n2; d2 = B2 / n2
psi = np.sqrt(2) * np.exp(-bg) * np.sqrt(d2)
G1 = np.outer(psi, psi)
T1 = float(np.sum(bg * np.diag(G1))); r1 = np.array([np.sum(np.diag(G1, -m)) for m in range(n2)])
I1 = (0.5 * r1[0] ** 2 + np.sum(r1[1:] ** 2)) * d2 / np.pi
out['rank_one_exponential'] = {'Tr_Dgamma': T1, 'pi_int_rho2': float(np.pi * I1), 'ratio': float(np.pi * I1 / T1)}
print(json.dumps(out, indent=1))
json.dump(out, open(sys.argv[1], 'w'), indent=1)
