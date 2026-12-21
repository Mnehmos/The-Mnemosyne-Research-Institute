#!/usr/bin/env python3
"""FNE E02: negative-part trace density of the smeared one-particle T_vv form,
as a function of the averaging dimension (2D: u,v; 3D: u,v,x; 4D: u,v,x,y).

Exact reduction (derived in FNE-01 report, Sec. 2): in light-front variables (a, p_perp), with
the good-component amplitude Phi(a, p_perp) normalized in L^2(da d^2p_perp), the one-particle form is
   Q[Phi] = (2pi)^-3 Re < a Phi, K Phi >,
   K(a,p;a',p') = F(a-a') G(b-b') H(p-p'),   b = (|p|^2 + m^2)/(4a),
where F, G, H are the Fourier transforms (value 1 at 0) of the normalized v-, u- and transverse
smearing profiles. Spinor and Jacobian factors cancel identically. The negative part of Q is
what a Slater state can fill: inf over quasi-free states with no antiparticles = -Tr(Q^-).

Frozen-b ('local density') approximation: for b0 >> 1 the u-kernel G(b-b') is short-range in b, while
P = 2 sqrt(a b) varies slowly. So Q ~ G (x) q_{b0}, and d Tr(Q^-)/db = G(0) Tr(q_{b0}^-) = Tr(q_{b0}^-).
The per-unit-b density t(b0) is computed below. A direct 2D Nystrom check of this approximation is
in e03.

Units: sigma_v = sigma_u = 1 (Gaussian SD in v and u); transverse Gaussian SD = L; m = 0 unless stated.
Gaussian F(k) = exp(-k^2/2).
"""
import json, sys
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import ive

FOURPI2 = 4 * np.pi ** 2

def agrid(amax, na):
    x, w = leggauss(na)
    return amax * (x + 1) / 2, w * amax / 2

def negtrace(M):
    ev = np.linalg.eigvalsh(M)
    return -ev[ev < 0].sum(), ev.min(), int((ev < 0).sum())

def t2d(amax=6.0, na=60, sv=1.0):
    """2D smearing (fixed x_perp): q(a,a') = (a+a') sqrt(aa') F(a-a') / (4 pi^2)."""
    a, w = agrid(amax, na)
    K = (a[:, None] + a[None, :]) * np.sqrt(a[:, None] * a[None, :]) * np.exp(-sv ** 2 * (a[:, None] - a[None, :]) ** 2 / 2) / FOURPI2
    M = np.sqrt(w)[:, None] * K * np.sqrt(w)[None, :]
    return negtrace(M)

def t4d(b0, L, amax=6.0, na=60, m=0.0, nmax=None):
    """4D smearing: angular channels n; channel kernel
       (a+a')sqrt(aa') F(a-a') exp(-L^2 (P-P')^2/2) ive(n, L^2 P P') / (4 pi^2), with P = sqrt(4 a b0 - m^2).
       Channels +-n are degenerate (multiplicity 2 for n >= 1)."""
    a, w = agrid(amax, na)
    P = np.sqrt(np.clip(4 * a * b0 - m * m, 0, None))
    base = (a[:, None] + a[None, :]) * np.sqrt(a[:, None] * a[None, :]) * np.exp(-(a[:, None] - a[None, :]) ** 2 / 2) / FOURPI2
    base = base * np.exp(-L ** 2 * (P[:, None] - P[None, :]) ** 2 / 2)
    z = L ** 2 * P[:, None] * P[None, :]
    if nmax is None:
        nmax = int(20 + 8 * L * P.max())   # ive(n, z) is negligible for n >> sqrt(z) = L P
    sw = np.sqrt(w)
    tot = 0.0; per = []
    for n in range(nmax + 1):
        M = sw[:, None] * base * ive(n, z) * sw[None, :]
        tn, _, _ = negtrace(M)
        mult = 1 if n == 0 else 2
        tot += mult * tn; per.append(tn)
    return tot, per

def t3d(b0, L, amax=6.0, na=40, Xm_fac=8.0, nth_min=24, m=0.0):
    """3D smearing (u, v, x; y fixed). Nystrom in (a, theta), theta restricted to the window
    |P cos theta| <= Xm = Xm_fac / L (a compression, so the result is a LOWER bound on the negativity).
    Only the theta -> -theta even sector couples. Kernel on L^2(da dtheta):
      (2pi)^-3 * 2 sqrt(aa') * (a+a')/2 * F(a-a') * exp(-L^2 (P cos th - P' cos th')^2 / 2),
    times 2 for the even sector on theta in [0, pi]."""
    a, w = agrid(amax, na)
    P = np.sqrt(np.clip(4 * a * b0 - m * m, 0, None))
    Xm = Xm_fac / L
    nodes = []
    for i in range(na):
        c = P[i]
        if c <= Xm:
            th1 = 0.0
        else:
            th1 = np.arccos(Xm / c)
        span = np.pi - 2 * th1
        nth = int(max(nth_min, np.ceil(4 * L * 2 * min(c, Xm)) + 8))
        x, v = leggauss(nth)
        th = th1 + span * (x + 1) / 2; vt = v * span / 2
        for j in range(nth):
            nodes.append((a[i], P[i] * np.cos(th[j]), w[i] * vt[j]))
    nodes = np.array(nodes)
    A_, X_, W_ = nodes[:, 0], nodes[:, 1], nodes[:, 2]
    K = 2 * (2 * np.pi) ** -3 * np.sqrt(A_[:, None] * A_[None, :]) * (A_[:, None] + A_[None, :]) \
        * np.exp(-(A_[:, None] - A_[None, :]) ** 2 / 2) * np.exp(-L ** 2 * (X_[:, None] - X_[None, :]) ** 2 / 2)
    sw = np.sqrt(W_)
    M = sw[:, None] * K * sw[None, :]
    return negtrace(M) + (len(A_),)

if __name__ == '__main__':
    out = {'units': 'sigma_u = sigma_v = 1, m = 0; t = d Tr(Q^-)/db in units of the T_vv expectation per unit b'}
    # 2D convergence
    out['t2d'] = []
    for amax, na in [(4, 40), (6, 60), (8, 80), (10, 100), (12, 120)]:
        r = t2d(amax, na)
        out['t2d'].append({'amax': amax, 'na': na, 'negtrace': r[0], 'min_ev': r[1], 'n_neg': r[2]})
        print('2D', amax, na, r, flush=True)
    # 4D
    out['t4d'] = []
    for L in [0.05, 0.1, 0.2, 0.5, 1.0]:
        for b0 in [1, 3, 10, 30, 100, 300, 1000, 3000, 1e4, 3e4, 1e5]:
            tot, per = t4d(b0, L)
            out['t4d'].append({'L': L, 'b0': b0, 't': tot, 'n_channels': len(per)})
            print('4D', L, b0, tot, len(per), flush=True)
    # 3D
    out['t3d'] = []
    for L in [0.1, 0.2, 0.5]:
        for b0 in [1, 3, 10, 30, 100, 300, 1000, 3000]:
            r = t3d(b0, L)
            out['t3d'].append({'L': L, 'b0': b0, 't': r[0], 'min_ev': r[1], 'n_neg': r[2], 'nodes': r[3]})
            print('3D', L, b0, r, flush=True)
    json.dump(out, open(sys.argv[1], 'w'), indent=1)
