#!/usr/bin/env python3
"""F1: pair sector of T_vv(f), massless Dirac field, normalized time sampling
   theta(t) t^(alpha-1) e^(-t)/Gamma(alpha)   ->  |f_t^(omega)|^2 = (1+omega^2)^(-alpha),   alpha = 9/4,
   and Gaussian spatial sampling with |g^(K)|^2 = exp(-sigma^2 K^2), sigma = 1.
Pair amplitude (b^dag_p d^dag_q, spins summed), derived in LEDGER.md section 1:
   |B(p,q)|^2 = (2pi)^-6 (a_p - a_q)^2/4 * 2 a_p a_q/(E_p E_q) * (1+omega^2)^-alpha * exp(-|p+q|^2),
   a = (E - k_z)/2, omega = E_p + E_q.
Outputs, as functions of a cutoff Lambda on omega:
   N2(Lambda)  = int |B|^2              (vacuum norm ||T(f) Omega||^2, pair part)
   IW(Lambda)  = int |B|^2 / omega      (energy-weighted pair integral)
   rho(omega)  = d N2/d omega, compared with the asymptote (2pi)^-6 pi^(5/2) omega^4 (1+omega^2)^-alpha / 480
   (first version used /120: a dropped factor 1/4 from ((a_p-a_q)/2)^2 ~ k_z^2/4; its output is kept as *_SUPERSEDED_*).
   Tail extrapolation: IW(inf) = IW(L) + 2 C L^(-1/2), C = (2pi)^-6 pi^(5/2)/480 (from the asymptote)."""
import json, sys, numpy as np
alpha = 2.25

def run(nP=10, nr=400, nt=24, nf=24, kmax=4e4):
    xh, wh = np.polynomial.hermite.hermgauss(nP)            # weight exp(-x^2) per component -> exp(-|P|^2)
    PX, PY, PZ = np.meshgrid(xh, xh, xh, indexing='ij'); WP = np.einsum('i,j,k->ijk', wh, wh, wh).ravel()
    P = np.stack([PX.ravel(), PY.ravel(), PZ.ravel()], 1)
    u, wu = np.polynomial.legendre.leggauss(nr)                 # radial in log k from 1e-3 to kmax
    lk = np.log(1e-3) + (u + 1) / 2 * (np.log(kmax) - np.log(1e-3)); k = np.exp(lk); wk = wu / 2 * (np.log(kmax) - np.log(1e-3)) * k ** 3
    c, wc = np.polynomial.legendre.leggauss(nt); ph = (np.arange(nf) + 0.5) * 2 * np.pi / nf; wph = 2 * np.pi / nf
    s = np.sqrt(1 - c ** 2)
    dirs = np.stack([np.outer(s, np.cos(ph)).ravel(), np.outer(s, np.sin(ph)).ravel(), np.repeat(c, nf)], 1)
    wd = np.repeat(wc, nf) * wph
    edges = np.logspace(-1, np.log10(2 * kmax), 41); hist = np.zeros(40); IWh = np.zeros(40)
    for ip in range(len(P)):
        for ir in range(nr):
            kv = k[ir] * dirs; p = kv + P[ip] / 2; q = -kv + P[ip] / 2
            Ep = np.linalg.norm(p, axis=1); Eq = np.linalg.norm(q, axis=1)
            ap = (Ep - p[:, 2]) / 2; aq = (Eq - q[:, 2]) / 2; om = Ep + Eq
            val = (2 * np.pi) ** -6 * (ap - aq) ** 2 / 4 * 2 * ap * aq / (Ep * Eq) * (1 + om ** 2) ** -alpha
            w = WP[ip] * wk[ir] * wd * val
            # Jacobian: d^3p d^3q = d^3P d^3k  (k = (p-q)/2 has unit Jacobian with P = p+q up to factor 1: |det| = 1)
            idx = np.clip(np.searchsorted(edges, om) - 1, 0, 39)
            np.add.at(hist, idx, w); np.add.at(IWh, idx, w / om)
    return edges, hist, IWh

if __name__ == '__main__':
    out = {}
    for tag, kw in [('base', dict(nP=10, nr=300, nt=20, nf=20)), ('fine', dict(nP=12, nr=450, nt=28, nf=28))]:
        edges, hist, IWh = run(**kw)
        mid = np.sqrt(edges[1:] * edges[:-1]); rho = hist / np.diff(edges)
        asym = (2 * np.pi) ** -6 * np.pi ** 2.5 * mid ** 4 * (1 + mid ** 2) ** -alpha / 480
        cum = np.cumsum(hist); cumW = np.cumsum(IWh)
        sel = [i for i in range(40) if mid[i] > 0.3 and mid[i] < 3e4]
        out[tag] = {'params': kw,
                    'rows': [{'omega': float(mid[i]), 'rho': float(rho[i]), 'rho_over_asym': float(rho[i] / asym[i]),
                              'Lambda': float(edges[i + 1]), 'N2_cum': float(cum[i]), 'IW_cum': float(cumW[i]),
                              'IW_extrap': float(cumW[i] + 2 * (2 * np.pi) ** -6 * np.pi ** 2.5 / 480 * edges[i + 1] ** -0.5)} for i in sel]}
        L = np.array([r['Lambda'] for r in out[tag]['rows']]); N = np.array([r['N2_cum'] for r in out[tag]['rows']])
        big = L > 100; out[tag]['N2_loglog_slope_Lambda_gt_100'] = float(np.polyfit(np.log(L[big]), np.log(N[big]), 1)[0])
        print(tag, out[tag]['N2_loglog_slope_Lambda_gt_100']); [print(r) for r in out[tag]['rows']]
        json.dump(out, open(sys.argv[1], 'w'), indent=1)
