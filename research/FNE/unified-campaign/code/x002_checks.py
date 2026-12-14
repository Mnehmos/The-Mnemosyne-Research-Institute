"""X002: checks for S001.
(a) quasi-free infimum formula E0 = -Tr(P+ M^- P+) - Tr(P- M^+ P-) vs brute-force Fock diagonalization of
    :c^dag M c: normal-ordered w.r.t. the 'Dirac sea' (modes in P- filled), random M, 6 modes.
(b) explicit 4-spinor pair overlap: sum_{s,s'} |u_s(p)^dag A v_s'(q)|^2 = 2 a_p a_q/(E_p E_q) (massless and massive),
    and particle overlap sum |u_s(p)^dag A u_s'(p')|^2 = 2 a a'/(E E')  (A=(1-alpha_z)/2).
"""
import json, sys, itertools
import numpy as np
rng = np.random.default_rng(1)
out = {}
# (a)
n = 6; npos = 3
def fock_ops(n):
    I = np.eye(2); Z = np.diag([1., -1.]); a = np.array([[0, 1], [0, 0.]])
    ops = []
    for k in range(n):
        m = np.array([[1.]])
        for j in range(n):
            m = np.kron(m, Z if j < k else (a if j == k else I))
        ops.append(m)
    return ops
c = fock_ops(n)
errs = []
for trial in range(5):
    X = rng.normal(size=(n, n)); M = (X+X.T)/2
    H = sum(M[i, j]*c[i].T @ c[j] for i in range(n) for j in range(n))
    # vacuum = modes npos..n-1 filled; normal ordering subtracts vacuum expectation
    vac_occ = np.array([0]*npos+[1]*(n-npos))
    Evac = sum(M[i, i]*vac_occ[i] for i in range(n))
    Emin_fock = np.linalg.eigvalsh(H).min()-Evac
    lam, V = np.linalg.eigh(M); pos = np.arange(n) < npos
    wp = (V[pos]**2).sum(0)
    E0 = -(np.sum(np.where(lam < 0, -lam, 0)*wp)+np.sum(np.where(lam > 0, lam, 0)*(1-wp)))
    errs.append(abs(E0-Emin_fock))
out['fock_formula_max_abs_err'] = max(errs)
# (b)
ax = np.array([[0, 1], [1, 0]]); ay = np.array([[0, -1j], [1j, 0]]); az = np.diag([1., -1]); I2 = np.eye(2)
def alpha(s): return np.block([[np.zeros((2, 2)), s], [s, np.zeros((2, 2))]])
AX, AY, AZ = alpha(ax), alpha(ay), alpha(az); BETA = np.block([[I2, 0*I2], [0*I2, -I2]])
A = (np.eye(4)-AZ)/2
def h(p, m): return AX*p[0]+AY*p[1]+AZ*p[2]+BETA*m
def eig_space(p, m, sign):
    w, V = np.linalg.eigh(h(p, m)); return V[:, (w > 0) if sign > 0 else (w < 0)]
rel = []
for m in [0.0, 0.7]:
    for t in range(20):
        p = rng.normal(size=3)*2; q = rng.normal(size=3)*2
        Ep = np.sqrt(p@p+m*m); Eq = np.sqrt(q@q+m*m)
        ap = (Ep-p[2])/2; aq = (Eq-q[2])/2
        U = eig_space(p, m, +1)
        Vq = eig_space(-q, m, -1)   # negative-energy solution with phase e^{+i q x}: spinor of h(-q) eigenvalue -E_q
        s_pair = np.sum(np.abs(U.conj().T @ A @ Vq)**2)
        rel.append(abs(s_pair/(2*ap*aq/(Ep*Eq))-1))
        p2 = rng.normal(size=3)*2; E2 = np.sqrt(p2@p2+m*m); a2 = (E2-p2[2])/2
        s_part = np.sum(np.abs(U.conj().T @ A @ eig_space(p2, m, +1))**2)
        rel.append(abs(s_part/(2*ap*a2/(Ep*E2))-1))
out['spinor_overlap_max_rel_err'] = max(rel)
print(out); json.dump(out, open(sys.argv[1], 'w'), indent=1)
