#!/usr/bin/env python3
"""FNE E03: optimized one-particle orbital and a two-particle (spin-pair) Slater counterexample
to the Gaussian fermionic DSNEC (Fragoso & Guo, arXiv:2405.10228v2, Eqs. 46 and 50), at a fixed
transverse point. Unit-SD normalized Gaussian densities in u and v.

Steps
 1. Reduced light-front form (m = 0, exactly separable): q_a(a,a') = (a+a') sqrt(aa') e^{-(a-a')^2/2}/(4 pi^2)
    on L^2(da). The b-part is the Gaussian convolution G on L^2(db), whose spectrum is [0, sqrt(2 pi)].
    So inf over one-particle states = lambda_min(q_a) * sqrt(2 pi) (an infimum, not attained).
 2. An explicit FINITE orbital: the a-eigenvector of lambda_min times a Gaussian b-packet (SD s, centre b0),
    theta-flat. The spin pair consists of the two orthogonal good-component spinors w1, w2 in range(A).
 3. Independent check: the position-space Dirac 4-spinor evaluation (method of E01) for each spin orbital.
 4. The paper's bound for the same smearing, as printed (threshold m^2) and threshold-corrected (m^2/4),
    by direct numerical integration of Eq. 46 with |g^(k)|^2 = 2 sqrt(2 pi) e^{-2k^2}.
"""
import json, sys
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import quad, dblquad
from scipy.optimize import brentq

SIG = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
Z2 = np.zeros((2, 2)); I2 = np.eye(2)
ALPHA = np.array([np.block([[Z2, s], [s, Z2]]) for s in SIG])
BETA = np.block([[I2, Z2], [Z2, -I2]]).astype(complex)
A = (np.eye(4) - ALPHA[2]) / 2

def a_eigen(amax=8.0, na=64):
    x, w = leggauss(na); a = amax * (x + 1) / 2; w = w * amax / 2
    K = (a[:, None] + a[None, :]) * np.sqrt(a[:, None] * a[None, :]) * np.exp(-(a[:, None] - a[None, :]) ** 2 / 2) / (4 * np.pi ** 2)
    M = np.sqrt(w)[:, None] * K * np.sqrt(w)[None, :]
    ev, V = np.linalg.eigh(M)
    psi = V[:, 0] / np.sqrt(w)            # values of the normalized eigenfunction at the nodes
    return a, w, psi, ev[0], ev

def G_expect(s):
    return np.sqrt(2 * np.pi) * np.sqrt(4 * s * s / (1 + 4 * s * s))

def position_space(a, wa, psi_a, b0, s, m, w, nb=128, nt=4, nu=361, Lg=7.0):
    """<T_vv> for one particle with good spinor w, by 4-spinor wavefunction on the line x_perp = 0."""
    xb, vb = leggauss(nb); half = 4.5 * s
    b = b0 + half * xb; wb = vb * half
    psi_b = (2 * np.pi * s * s) ** -0.25 * np.exp(-(b - b0) ** 2 / (4 * s * s))
    th = 2 * np.pi * np.arange(nt) / nt; wt = np.full(nt, 2 * np.pi / nt)
    A_, B_, T_ = [x.ravel() for x in np.meshgrid(a, b, th, indexing='ij')]
    W_ = (wa[:, None, None] * wb[None, :, None] * wt[None, None, :]).ravel()
    PA = (psi_a[:, None, None] * psi_b[None, :, None] * np.ones(nt)[None, None, :]).ravel() / np.sqrt(2 * np.pi)
    ok = 4 * A_ * B_ >= m * m
    A_, B_, T_, W_, PA = A_[ok], B_[ok], T_[ok], W_[ok], PA[ok]
    rho = np.sqrt(4 * A_ * B_ - m * m)
    p = np.stack([rho * np.cos(T_), rho * np.sin(T_), B_ - A_], -1)
    E = np.sqrt(m * m + (p * p).sum(-1))
    H = m * BETA[None] + np.einsum('nj,jkl->nkl', p, ALPHA)
    U = ((np.eye(4)[None] + H / E[:, None, None]) / 2) @ w
    U = U / np.linalg.norm(U, axis=1)[:, None]
    J = 2 * (A_ + B_)                       # |d^3p / d(a,b,theta)|, checked numerically in E01
    phi = PA / np.sqrt(J)                   # Cartesian amplitude, normalized in d^3p
    norm = np.sum(W_ * J * np.abs(phi) ** 2)
    coef = (W_ * J * phi)[:, None] * U / (2 * np.pi) ** 1.5
    AU = coef @ A.T; AUa = AU * A_[:, None]
    g = np.linspace(-Lg, Lg, nu); dg = g[1] - g[0]
    gw = np.exp(-g ** 2 / 2) / np.sqrt(2 * np.pi) * dg
    Ev = np.exp(-1j * np.outer(g, A_)); Eu = np.exp(-1j * np.outer(g, B_))
    val = 0.0
    for iu in range(nu):
        X = Ev @ (Eu[iu][:, None] * AU); Y = Ev @ (Eu[iu][:, None] * AUa)
        val += gw[iu] * np.sum(gw * np.real(np.sum(X.conj() * Y, axis=1)))
    return val / norm, norm

def paper_bound(m, threshold_factor=1.0):
    """Eq. 46 with |g^|^2 = 2 sqrt(2pi) e^{-2k^2}; threshold_factor=1 printed, 1/4 corrected."""
    C = 2 * np.sqrt(2 * np.pi); mm = m * m * threshold_factor
    def inner(u):
        if mm == 0:
            return quad(lambda v: v * u ** 3 / 6 * np.exp(-2 * v * v), 0, np.inf)[0]
        return quad(lambda v: (u * v - mm) ** 3 / (6 * v * v) * np.exp(-2 * v * v), mm / u, np.inf, limit=200)[0]
    val = quad(lambda u: inner(u) * np.exp(-2 * u * u), 0, np.inf, limit=200)[0]
    return -C * C * val / (4 * np.pi ** 4)

if __name__ == '__main__':
    out = {}
    a, wa, psi, lam, ev = a_eigen()
    out['lambda_min_a'] = lam
    out['one_particle_infimum_m0'] = lam * np.sqrt(2 * np.pi)
    out['paper_massless_bound'] = -1 / (96 * np.pi ** 3)
    out['paper_eq46_numeric_m0'] = paper_bound(0.0)
    s, b0 = 3.0, 40.0
    out['finite_orbital'] = {'s_b': s, 'b0': b0, 'reduced_prediction_one_particle': lam * G_expect(s)}
    ev4, evec4 = np.linalg.eigh(A); W = evec4[:, ev4 > 0.5]
    res = []
    for m in [0.0, 0.5]:
        vals = [position_space(a, wa, psi, b0, s, m, W[:, k]) for k in range(2)]
        res.append({'m': m, 'spin1': vals[0][0], 'spin2': vals[1][0], 'norm1': vals[0][1], 'norm2': vals[1][1],
                    'two_particle_total': vals[0][0] + vals[1][0]})
        print(res[-1], flush=True)
    out['position_space'] = res
    # mass thresholds where the paper bound's magnitude drops below the one-particle infimum
    target = -lam * np.sqrt(2 * np.pi)
    out['bound_table'] = []
    for m in [0, 0.05, 0.1, 0.2, 0.3, 0.5, 1.0]:
        out['bound_table'].append({'m': m, 'printed': paper_bound(m), 'corrected': paper_bound(m, 0.25)})
    f1 = lambda m: -paper_bound(m) - target
    f2 = lambda m: -paper_bound(m, 0.25) - target
    out['mass_threshold_single_particle_printed'] = brentq(f1, 1e-4, 1.0)
    out['mass_threshold_single_particle_corrected'] = brentq(f2, 1e-4, 2.0)
    print(json.dumps(out, indent=1, default=float))
    json.dump(out, open(sys.argv[1], 'w'), indent=1, default=float)
