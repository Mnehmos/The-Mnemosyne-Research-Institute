"""P4-02: finite-dimensional check of the pair-term lemma (Lemma P4.3).

Fermionic Fock space with particle modes b_i (energy e_i) and antiparticle modes d_j (energy e'_j).
Phi = sum_ij B_ij b_i^dag d_j^dag,  H = sum e_i b^dag b + sum e'_j d^dag d.
Claim:  |<psi|(Phi + Phi^dag)|psi>| <= 4 sqrt(I <psi|H|psi>) for normalized psi,  I = sum |B_ij|^2/(e_i+e'_j).
And: sup over psi with <H> = E of -<psi|(Phi+Phi^dag)|psi> >= 2 sqrt(E I) (1 - O(E)) via psi = Omega - t chi,
chi = (H)^-1 Phi Omega (the Cauchy-Schwarz optimiser).
Also checks: the bound holds with the sharper constant 2*sqrt(2) when e_i, e'_j are equal (no split needed)? -> just reported.
"""
import json, sys
import numpy as np

rng = np.random.default_rng(7)

def jw_ops(n):
    """annihilators for n fermionic modes via Jordan-Wigner, dimension 2^n"""
    a = np.array([[0, 1], [0, 0]], complex); z = np.diag([1, -1]).astype(complex); I = np.eye(2)
    ops = []
    for k in range(n):
        mats = [z] * k + [a] + [I] * (n - k - 1)
        M = mats[0]
        for m in mats[1:]: M = np.kron(M, m)
        ops.append(M)
    return ops

nb, nd = 3, 3
ops = jw_ops(nb + nd); b = ops[:nb]; d = ops[nb:]
dim = 2 ** (nb + nd)
vac = np.zeros(dim, complex); vac[0] = 1.0  # all-unoccupied state is |0...0> = index 0 with a=[[0,1],[0,0]] acting on basis (|0>,|1>)? check
# with a = [[0,1],[0,0]], a|e1> = |e0>, so occupied = e1, empty = e0 = index 0. Good.
worst = 0.0; worst_ratio_vs_2rt2 = 0.0; trials = []
for trial in range(300):
    e = rng.uniform(0.1, 5, nb); ep = rng.uniform(0.1, 5, nd)
    B = rng.normal(size=(nb, nd)) + 1j * rng.normal(size=(nb, nd))
    B *= rng.uniform(0.1, 3)
    Phi = sum(B[i, j] * b[i].conj().T @ d[j].conj().T for i in range(nb) for j in range(nd))
    H = sum(e[i] * b[i].conj().T @ b[i] for i in range(nb)) + sum(ep[j] * d[j].conj().T @ d[j] for j in range(nd))
    I = np.sum(np.abs(B) ** 2 / (e[:, None] + ep[None, :]))
    X = Phi + Phi.conj().T
    for k in range(20):
        psi = rng.normal(size=dim) + 1j * rng.normal(size=dim)
        if k % 2: psi = vac + 0.05 * rng.uniform() * psi   # near-vacuum states (the dangerous regime)
        psi /= np.linalg.norm(psi)
        lhs = abs(np.vdot(psi, X @ psi)); EH = np.vdot(psi, H @ psi).real
        worst = max(worst, lhs / (4 * np.sqrt(I * EH)))
        worst_ratio_vs_2rt2 = max(worst_ratio_vs_2rt2, lhs / (2 * np.sqrt(2) * np.sqrt(I * EH)))
    # optimiser: chi = H^-1 Phi Omega
    chi = np.linalg.pinv(H) @ (Phi @ vac)
    for E in [1e-4, 1e-3, 1e-2]:
        cHc = np.vdot(chi, H @ chi).real  # = I
        t = np.sqrt(E / cHc)
        psi = vac - t * chi; psi /= np.linalg.norm(psi)
        val = np.vdot(psi, X @ psi).real; EH = np.vdot(psi, H @ psi).real
        trials.append(dict(E=E, EH=EH, val=val, pred=-2 * np.sqrt(EH * I), ratio=val / (-2 * np.sqrt(EH * I))))
out = dict(max_lhs_over_2sqrtIE=2*worst, sharp_constant_claim='|<Phi+Phi^dag>| <= 2 sqrt(I <H>) (Lemma P4.3, Gram-matrix proof); optimiser attains ratio -> 1',
           max_lhs_over_4sqrtIE=worst, max_lhs_over_2sqrt2_sqrtIE=worst_ratio_vs_2rt2,
           optimiser_ratio_min=min(t['ratio'] for t in trials), optimiser_ratio_max=max(t['ratio'] for t in trials),
           n_states=300 * 20)
print(out)
json.dump(out, open(sys.argv[1], 'w'), indent=1)
