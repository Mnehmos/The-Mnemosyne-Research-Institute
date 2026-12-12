#!/usr/bin/env python3
"""FNE E04: one-particle unboundedness of free-Dirac T_vv for two smearing geometries that omit a direction.

 (A) Timelike worldline: Gaussian average in t at fixed x = 0 (sigma_t = 1).
     Reduced (theta-flat, m = 0) form: (a+a') sqrt(aa') e^{-(E-E')^2/2} / (4 pi^2) on L^2(da dE), with E = a+b.
     Predicted: lambda_min grows like E0^3 at energy E0 (no a-smearing, so it is a rank-2 indefinite kernel per energy shell).
     Independent check: position-space Dirac 4-spinor evaluation along the worldline.
 (B) Smearing in (t, x, y) at fixed z = 0 (all Gaussian, SD 1): a standing wave of two branches with the same (E, p_perp)
     and opposite p_z. Predicted: a negative 2x2 eigenvalue linear in E0.
     Computed fully in position space: 4-spinors on a (t, x, y) grid, Cartesian momentum quadrature.
"""
import json, sys
import numpy as np
from numpy.polynomial.legendre import leggauss

SIG = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
Z2 = np.zeros((2, 2)); I2 = np.eye(2)
ALPHA = np.array([np.block([[Z2, s], [s, Z2]]) for s in SIG])
BETA = np.block([[I2, Z2], [Z2, -I2]]).astype(complex)
A = (np.eye(4) - ALPHA[2]) / 2
ev4, evec4 = np.linalg.eigh(A); W = evec4[:, np.argmax(ev4)]

def spinors(p, m=0.0):
    E = np.sqrt(m * m + (p * p).sum(-1))
    H = m * BETA[None] + np.einsum('nj,jkl->nkl', p, ALPHA)
    U = ((np.eye(4)[None] + H / E[:, None, None]) / 2) @ W
    return U / np.linalg.norm(U, axis=1)[:, None], E

# ---------------- (A) timelike worldline ----------------
def reduced_timelike(E0, s=1.5, nE=24, na=28):
    xe, we = leggauss(nE); E = E0 + 3.5 * s * xe; wE = we * 3.5 * s
    nodes = []
    for i in range(nE):
        xa, wa = leggauss(na); a = E[i] * (xa + 1) / 2; wa = wa * E[i] / 2
        for j in range(na):
            nodes.append((a[j], E[i], wa[j] * wE[i]))
    nd = np.array(nodes); a, Ee, w = nd[:, 0], nd[:, 1], nd[:, 2]
    K = (a[:, None] + a[None, :]) * np.sqrt(a[:, None] * a[None, :]) * np.exp(-(Ee[:, None] - Ee[None, :]) ** 2 / 2) / (4 * np.pi ** 2)
    M = np.sqrt(w)[:, None] * K * np.sqrt(w)[None, :]
    ev, V = np.linalg.eigh(M)
    psi = V[:, 0] / np.sqrt(w)
    return ev[0], a, Ee, w, psi

def position_timelike(a, Ee, w, psi, nt=8, ng=801, Lg=8.0):
    th = 2 * np.pi * np.arange(nt) / nt; wt = 2 * np.pi / nt
    A_ = np.repeat(a, nt); E_ = np.repeat(Ee, nt); T_ = np.tile(th, len(a)); W_ = np.repeat(w, nt) * wt
    PS = np.repeat(psi, nt) / np.sqrt(2 * np.pi)
    b = E_ - A_; rho = np.sqrt(np.clip(4 * A_ * b, 0, None))
    p = np.stack([rho * np.cos(T_), rho * np.sin(T_), b - A_], -1)
    U, E = spinors(p)
    J = 2 * E                                  # d^3p = 2E da db dtheta and da db = da dE
    phi = PS / np.sqrt(J)
    norm = np.sum(W_ * J * phi ** 2)
    coef = (W_ * J * phi)[:, None] * U / (2 * np.pi) ** 1.5
    AU = coef @ A.T
    a_op = (E - p[:, 2]) / 2
    t = np.linspace(-Lg, Lg, ng); gw = np.exp(-t ** 2 / 2) / np.sqrt(2 * np.pi) * (t[1] - t[0])
    Et = np.exp(-1j * np.outer(t, E))         # at x = 0, the phase is e^{-iEt}
    X = Et @ AU; Y = Et @ (AU * a_op[:, None])
    T = np.real(np.sum(X.conj() * Y, axis=1))
    return float(np.sum(gw * T) / norm), float(norm)

# ---------------- (B) (t, x, y) smearing at z = 0 ----------------
def txy(E0, frac=0.6, sE=0.6, sp=0.6, n1=10, n2=8, ng=41, Lg=4.5):
    P0 = frac * E0
    xe, we = leggauss(n1); E = E0 + 3.2 * sE * xe; wE = we * 3.2 * sE
    xp, wp = leggauss(n2); px = P0 + 3.2 * sp * xp; wpx = wp * 3.2 * sp
    py = 3.2 * sp * xp; wpy = wp * 3.2 * sp
    EE, PX, PY = [x.ravel() for x in np.meshgrid(E, px, py, indexing='ij')]
    WW = (wE[:, None, None] * wpx[None, :, None] * wpy[None, None, :]).ravel()
    amp = np.exp(-(EE - E0) ** 2 / (4 * sE ** 2) - ((PX - P0) ** 2 + PY ** 2) / (4 * sp ** 2))
    g = np.linspace(-Lg, Lg, ng); dg = g[1] - g[0]
    gw = np.exp(-g ** 2 / 2) / np.sqrt(2 * np.pi) * dg
    fields = []
    for sgn in (+1, -1):
        pz = sgn * np.sqrt(EE ** 2 - PX ** 2 - PY ** 2)
        p = np.stack([PX, PY, pz], -1)
        U, Ec = spinors(p)
        jac = EE / np.abs(pz)                  # dp_z = (E/|p_z|) dE at fixed p_perp
        phi = amp / np.sqrt(jac)               # Cartesian amplitude (unnormalized)
        norm = np.sum(WW * jac * phi ** 2)
        phi = phi / np.sqrt(norm)
        coef = (WW * jac * phi)[:, None] * U / (2 * np.pi) ** 1.5
        AU = coef @ A.T; a_op = (Ec - pz) / 2
        # field on the (t, x, y) grid at z = 0: phase e^{-i(E t - px x - py y)}
        Et = np.exp(-1j * np.outer(g, Ec)); Ex = np.exp(1j * np.outer(g, PX)); Ey = np.exp(1j * np.outer(g, PY))
        F = np.einsum('tn,xn,yn,nk->txyk', Et, Ex, Ey, AU, optimize=True)
        Fa = np.einsum('tn,xn,yn,nk->txyk', Et, Ex, Ey, AU * a_op[:, None], optimize=True)
        fields.append((F, Fa))
    wgt = np.einsum('t,x,y->txy', gw, gw, gw)
    M = np.zeros((2, 2))
    for i in range(2):
        for j in range(2):
            # symmetrized bilinear Re[chi_i^dag A i d_v chi_j] -> (1/2)(<i|j> + <j|i>^*)
            val = np.einsum('txy,txyk,txyk->', wgt, fields[i][0].conj(), fields[j][1])
            val2 = np.einsum('txy,txyk,txyk->', wgt, fields[i][1].conj(), fields[j][0])
            M[i, j] = np.real(val + val2) / 2
    ev = np.linalg.eigvalsh(M)
    return M.tolist(), ev.tolist()

if __name__ == '__main__':
    out = {'A_timelike': [], 'B_txy': []}
    for E0 in [8.0, 16.0, 32.0, 64.0]:
        lam, a, Ee, w, psi = reduced_timelike(E0)
        rec = {'E0': E0, 'reduced_lambda_min': lam, 'lambda_over_E0cubed': lam / E0 ** 3}
        if E0 <= 32:
            rec['position_space'], rec['norm'] = position_timelike(a, Ee, w, psi)
        out['A_timelike'].append(rec); print(rec, flush=True)
    for E0 in [12.0, 24.0, 48.0]:
        M, ev = txy(E0)
        rec = {'E0': E0, 'M': M, 'eig': ev, 'min_over_E0': ev[0] / E0}
        out['B_txy'].append(rec); print(rec, flush=True)
    json.dump(out, open(sys.argv[1], 'w'), indent=1)
