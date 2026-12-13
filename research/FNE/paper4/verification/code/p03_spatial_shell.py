"""P4-03: one-particle relative bound  t(f) >= -C h  for product sampling f = f_t(t) g(x), massless, one copy.

Kernel (shared notation; Corollary 1a of the archive, re-derived in P4 notes):
  Q(k,k') = (2pi)^-3 ((a+a')/2) sqrt(a a'/(E E')) fhat_t(E-E') ghat(k-k'),  a = (E-k_z)/2.
We compute  r(Lambda) = min spec of h^-1/2 t h^-1/2  restricted to the shell E in [Lambda-W, Lambda+W]
and to azimuthal number 0 (a subspace, so r is an UPPER bound for the true infimum ratio).
If r(Lambda) -> -infinity then t is not bounded below by -C h, so the fixed-mean-energy infimum is -infinity.

Discretization: Gauss-Legendre in E (nr nodes) x Gauss-Legendre in t = cos(theta) (nt nodes);
ghat(|k-k'|) expanded by the addition theorem, g_l(r,r') = 2pi int_{-1}^{1} ghat(sqrt(r^2+r'^2-2rr's)) P_l(s) ds,
computed in the variable K = |k-k'| (ds = -K dK/(r r')).
fhat_t: unit-SD Gaussian, fhat_t(w) = exp(-w^2/2).
"""
import json, sys, time
import numpy as np
from scipy.special import eval_legendre

def legendre_table(L, x):
    P = np.zeros((L + 1,) + np.shape(x)); P[0] = 1
    if L >= 1: P[1] = x
    for l in range(1, L):
        P[l + 1] = ((2 * l + 1) * x * P[l] - l * P[l - 1]) / (l + 1)
    return P

_GL = {}
def _lg(n):
    if n not in _GL: _GL[n] = np.polynomial.legendre.leggauss(n)
    return _GL[n]

def gl_coeffs(ghat, r1, r2, L, nK=1500):
    lo, hi = abs(r1 - r2), r1 + r2
    # split: fine near lo (ghat peaks at small K), coarse beyond
    mid = min(hi, lo + 12.0)
    x, w = _lg(nK)
    K1 = lo + (x + 1) / 2 * (mid - lo); w1 = w / 2 * (mid - lo)
    Ks, ws = [K1], [w1]
    if hi > mid:
        x2, w2 = _lg(nK)
        # log-spaced map for the tail
        u = np.log(mid) + (x2 + 1) / 2 * (np.log(hi) - np.log(mid)); K2 = np.exp(u); wk2 = w2 / 2 * (np.log(hi) - np.log(mid)) * K2
        Ks.append(K2); ws.append(wk2)
    K = np.concatenate(Ks); wK = np.concatenate(ws)
    s = np.clip((r1 * r1 + r2 * r2 - K * K) / (2 * r1 * r2), -1, 1)
    P = legendre_table(L, s)
    return 2 * np.pi / (r1 * r2) * (P * (ghat(K) * K * wK)).sum(axis=1)

def ratio(ghat, Lam, W=4.0, nr=10, nt=None, L=None):
    if L is None: L = int(5 * Lam) + 20
    if nt is None: nt = L + 40
    xr, wr = np.polynomial.legendre.leggauss(nr); r = Lam + W * xr; wr = W * wr
    t, wt = np.polynomial.legendre.leggauss(nt)
    Pt = legendre_table(L, t)                                     # (L+1, nt)
    N = nr * nt
    G = np.zeros((N, N))
    for i in range(nr):
        for j in range(i, nr):
            g = gl_coeffs(ghat, r[i], r[j], L)                   # (L+1,)
            # angular kernel after phi-integration: sum_l (2l+1)/(4pi) g_l 2pi P_l(t) P_l(t')
            Kang = (Pt.T * ((2 * np.arange(L + 1) + 1) / 2 * g)) @ Pt   # (nt, nt)
            G[i * nt:(i + 1) * nt, j * nt:(j + 1) * nt] = Kang
            G[j * nt:(j + 1) * nt, i * nt:(i + 1) * nt] = Kang.T
    R = np.repeat(r, nt); T = np.tile(t, nr)
    Wq = np.repeat(r * r * wr, nt) * np.tile(wt, nr) * 2 * np.pi   # measure r^2 dr dt dphi (phi-independent fn)
    E = R; a = R * (1 - T) / 2; sq = np.sqrt(a / E)
    ft = np.exp(-0.5 * (R[:, None] - R[None, :]) ** 2)
    Q = (2 * np.pi) ** -3 * 0.5 * (a[:, None] + a[None, :]) * sq[:, None] * sq[None, :] * ft * G
    # G above is the phi'-integrated kernel; the phi-average for the bra is implicit (azimuth-0 functions)
    M = np.sqrt(Wq)[:, None] * Q * np.sqrt(Wq)[None, :] / (2 * np.pi)   # divide: bra phi-integral normalised below
    # normalisation: for psi(r,t) phi-independent, ||psi||^2 = sum Wq |psi|^2 ; <psi,t psi> = sum_x Wq_x psi_x (sum_y Q_xy^phi-int psi_y r'^2..)
    # handled by using Wq (with 2pi) for the bra and Wq/(2pi) for the ket integral measure  -> symmetric form above
    Hs = 1 / np.sqrt(E)
    S = Hs[:, None] * M * Hs[None, :]
    S = (S + S.T) / 2
    w = np.linalg.eigvalsh(S)
    return float(w[0]), float(w[-1]), N

ghats = {
    'bessel_g1.0': lambda K: (1 + K * K) ** -0.5,
    'bessel_g1.5': lambda K: (1 + K * K) ** -0.75,
    'bessel_g1.8': lambda K: (1 + K * K) ** -0.9,
    'yukawa_g2.0': lambda K: (1 + K * K) ** -1.0,
    'bessel_g2.5': lambda K: (1 + K * K) ** -1.25,
    'bessel_g3.0': lambda K: (1 + K * K) ** -1.5,
    'ball_R1': lambda K: np.where(K < 1e-4, 1 - K * K / 10, 3 * (np.sin(K) - K * np.cos(K)) / np.maximum(K, 1e-4) ** 3),
    'gauss': lambda K: np.exp(-K * K / 2),
}

if __name__ == '__main__':
    Lams = [float(x) for x in sys.argv[2].split(',')] if len(sys.argv) > 2 else [4, 8, 16, 32]
    names = sys.argv[3].split(',') if len(sys.argv) > 3 else list(ghats)
    out = {}
    for nm in names:
        out[nm] = []
        for Lam in Lams:
            t0 = time.time(); lo, hi, N = ratio(ghats[nm], Lam)
            out[nm].append(dict(Lambda=Lam, ratio_min=lo, ratio_max=hi, N=N, sec=round(time.time() - t0, 1)))
            print(nm, out[nm][-1], flush=True)
    json.dump(out, open(sys.argv[1], 'w'), indent=1)
