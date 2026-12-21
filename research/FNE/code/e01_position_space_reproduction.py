#!/usr/bin/env python3
"""FNE E01: independent position-space reproduction of the CP084 one-particle value.

Method (deliberately different from CP084's audit.py, which works in momentum space):
  1. Build the one-particle positive-frequency wavefunction chi(u,v) on the line
     x_perp = 0 as an explicit 4-spinor, using the projector Lambda_+(p) = (1 + H(p)/E)/2
     applied to a fixed vector w in range(A). The spinor and the Cartesian norm are
     computed numerically. The Jacobian is a finite-difference determinant of the map
     (a,b,theta) -> p, not the analytic 2(a+b).
  2. Evaluate the classical bilinear T_vv(u,v) = Re[chi^dag A (i d_v chi)] on a (u,v) grid.
     For a one-particle state the expectation of the vacuum-normal-ordered bilinear equals
     this bilinear of the one-particle wavefunction.
  3. Smear with unit-SD normalized Gaussians in u and v by direct grid quadrature.

Conventions: v = t+z, u = t-z, a = (E-p_z)/2, b = (E+p_z)/2, so p.x = a v + b u at x_perp = 0.
The plane waves carry (2 pi)^(-3/2) and the wavefunction phi is normalized in d^3p.
"""
import json, sys
import numpy as np
from numpy.polynomial.legendre import leggauss

SIG = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
Z2 = np.zeros((2, 2)); I2 = np.eye(2)
ALPHA = [np.block([[Z2, s], [s, Z2]]) for s in SIG]
BETA = np.block([[I2, Z2], [Z2, -I2]]).astype(complex)
A = (np.eye(4) - ALPHA[2]) / 2

def rule(lo, hi, n):
    x, w = leggauss(n)
    return lo + (x + 1) * (hi - lo) / 2, w * (hi - lo) / 2

def pmap(a, b, th, m):
    rho = np.sqrt(4 * a * b - m * m)
    return np.stack([rho * np.cos(th), rho * np.sin(th), b - a], -1)

def jac_fd(a, b, th, m, h=1e-6):
    # numerical |det d p / d(a,b,theta)|
    cols = []
    for k in range(3):
        d = [0, 0, 0]; d[k] = h
        cols.append((pmap(a + d[0], b + d[1], th + d[2], m) - pmap(a - d[0], b - d[1], th - d[2], m)) / (2 * h))
    M = np.stack(cols, -1)
    return np.abs(np.linalg.det(M))

def build(m, b0, coeffs, bins=((.099, .101), (.299, .301)), na=8, nb=16, nt=16):
    # range(A) vector: eigenvector of A with eigenvalue 1
    ev, evec = np.linalg.eigh(A)
    w = evec[:, np.argmax(ev)]
    nodes = []
    for (lo, hi), c in zip(bins, coeffs):
        a, wa = rule(lo, hi, na); b, wb = rule(b0, b0 + 1, nb)
        th = 2 * np.pi * np.arange(nt) / nt; wt = np.full(nt, 2 * np.pi / nt)
        a, b, th = [x.ravel() for x in np.meshgrid(a, b, th, indexing='ij')]
        wq = (wa[:, None, None] * wb[None, :, None] * wt[None, None, :]).ravel()
        p = pmap(a, b, th, m)
        E = np.sqrt(m * m + (p * p).sum(-1))
        H = m * BETA[None] + np.einsum('nj,jkl->nkl', p, np.array(ALPHA))
        Lp = (np.eye(4)[None] + H / E[:, None, None]) / 2
        U = Lp @ w
        U = U / np.linalg.norm(U, axis=1)[:, None]
        assert np.allclose((H @ U[:, :, None])[:, :, 0], E[:, None] * U, atol=1e-9)
        J = jac_fd(a, b, th, m)
        # wavefunction density in (a,b,theta) chosen flat; phi(p) = c * f / sqrt(J), with f normalized
        f = 1 / np.sqrt((hi - lo) * 1.0 * 2 * np.pi)
        amp = c * f / np.sqrt(J)
        nodes.append((a, b, wq * J, amp, U))
    a = np.concatenate([n[0] for n in nodes]); b = np.concatenate([n[1] for n in nodes])
    wJ = np.concatenate([n[2] for n in nodes]); amp = np.concatenate([n[3] for n in nodes])
    U = np.concatenate([n[4] for n in nodes])
    norm = np.sum(wJ * amp ** 2)  # Cartesian d^3p norm, by quadrature with numerical Jacobian
    return a, b, wJ, amp, U, norm

def smeared_Tvv(m, b0, coeffs, nu=401, Lgrid=9.0):
    a, b, wJ, amp, U, norm = build(m, b0, coeffs)
    g = np.linspace(-Lgrid, Lgrid, nu); dg = g[1] - g[0]
    gw = np.exp(-g ** 2 / 2) / np.sqrt(2 * np.pi) * dg
    # chi(u,v) = (2pi)^-3/2 sum wJ amp U e^{-i(a v + b u)} ; chi_v = sum ... (a) ...
    coef = (wJ * amp)[:, None] * U / (2 * np.pi) ** 1.5           # (n,4)
    Ev = np.exp(-1j * np.outer(g, a)); Eu = np.exp(-1j * np.outer(g, b))  # (nu,n)
    AU = coef @ A.T
    # chi^dag A (i d_v chi) = sum_{n,n'} conj(coef_n) A coef_n' a_n' e^{i(a_n-a_n')v + i(b_n-b_n')u}
    # smear: integrate v and u against Gaussian weights
    # build the full sum via matrices on the grid (2D quadrature, not the analytic Fourier transform)
    T = np.empty((nu, nu))
    AUa = AU * a[:, None]
    for iu in range(nu):
        chiA = Ev @ (Eu[iu][:, None] * AU)      # A chi on the v grid at this u
        dchi = Ev @ (Eu[iu][:, None] * AUa)     # i d_v (A chi)
        T[iu] = np.real(np.sum(chiA.conj() * dchi, axis=1))
    val = np.einsum('u,v,uv->', gw, gw, T)
    return val / norm, norm

if __name__ == '__main__':
    out = {}
    c = np.array([3., -1.]) / np.sqrt(10)
    for m, b0 in [(0.0, 2.0), (0.0, 7.0), (1.0, 4.0), (4.0, 50.0)]:
        val, norm = smeared_Tvv(m, b0, c)
        out[f'm={m},b0={b0}'] = {'trial_Tvv': val, 'norm_before_division': norm}
        print(m, b0, val, norm, flush=True)
    out['cp084_reported_trial'] = -2.222353804e-7
    json.dump(out, open(sys.argv[1] if len(sys.argv) > 1 else '/dev/stdout', 'w'), indent=1)
