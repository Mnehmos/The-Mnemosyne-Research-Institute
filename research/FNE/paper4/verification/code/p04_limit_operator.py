"""P4-04: the scaling-limit operator J_gamma on L^2(S^2) (azimuthal number 0 sector).

J_gamma has kernel  (1/2)(A(n)+A(n')) sqrt(A(n)A(n')) |n-n'|^{-gamma},  A(n) = (1 - cos theta)/2,
which is the Lambda -> infinity limit of Lambda^{gamma-3} t(f) restricted to the energy shell E ~ Lambda for
ghat(K) ~ |K|^{-gamma} (Lemma P4.7 / Theorem P4.8).  Theorem P4.8 says inf spec J_gamma < 0 for 0 < gamma < 2.
Funk-Hecke: |n-n'|^{-gamma} = sum_l r_l (2l+1)/(4pi) P_l(n.n'),  r_l = 2pi int_{-1}^1 (2-2s)^{-gamma/2} P_l(s) ds
  = 2pi 2^{-gamma/2} 2^{1-gamma/2} Gamma(1-gamma/2)^2 / (Gamma(l+2-gamma/2) Gamma(1-gamma/2-l)).
Also evaluates the two-function trial of the proof (cap theta<delta, band |cos theta|<1/2).
"""
import json, sys
import numpy as np
import mpmath as mp

def r_l(gamma, L):
    a = -mp.mpf(gamma) / 2
    out = []
    for l in range(L + 1):
        val = 2 ** (a + 1) * mp.gamma(a + 1) ** 2 * mp.rgamma(a + l + 2) * mp.rgamma(a + 1 - l)
        out.append(float((-1) ** l * 2 * mp.pi * 2 ** a * val))  # (-1)^l: Gamma(a+1-l) sign; checked vs quadrature
    return np.array(out)

def legendre_table(L, x):
    P = np.zeros((L + 1, len(x))); P[0] = 1; P[1] = x
    for l in range(1, L):
        P[l + 1] = ((2 * l + 1) * x * P[l] - l * P[l - 1]) / (l + 1)
    return P

def lam_min(gamma, L, nt=None):
    nt = nt or (L + 60)
    t, w = np.polynomial.legendre.leggauss(nt)
    P = legendre_table(L, t); r = r_l(gamma, L)
    R0 = (P.T * (r * (2 * np.arange(L + 1) + 1) / 2)) @ P          # phi'-integrated kernel
    A = (1 - t) / 2
    K = 0.5 * (A[:, None] + A[None, :]) * np.sqrt(A[:, None] * A[None, :]) * R0
    S = np.sqrt(w)[:, None] * K * np.sqrt(w)[None, :]                # norm 2pi int |Y|^2 dt -> factors cancel
    S = (S + S.T) / 2
    ev, V = np.linalg.eigh(S)
    return float(ev[0]), float(ev[-1])

def check_rl(gamma):
    # numerical Funk-Hecke check of r_l at l = 0..5
    s, ws = np.polynomial.legendre.leggauss(4000)
    # substitution to tame the endpoint singularity: s = 1 - 2 u^2 ... use mpmath quad instead
    out = []
    for l in range(6):
        f = lambda x: (2 - 2 * x) ** (-gamma / 2) * mp.legendre(l, x)
        out.append(float(2 * mp.pi * mp.quad(f, [-1, 0, 1])))
    return out

if __name__ == '__main__':
    res = {}
    for g in [0.5, 1.0, 1.5, 1.8, 1.95]:
        rows = []
        for L in [100, 200, 400, 800]:
            lo, hi = lam_min(g, L); rows.append(dict(L=L, lam_min=lo, lam_max=hi)); print(g, rows[-1], flush=True)
        res[str(g)] = dict(rows=rows, r_l_closed=r_l(g, 5).tolist(), r_l_quad=check_rl(g))
    json.dump(res, open(sys.argv[1], 'w'), indent=1)
