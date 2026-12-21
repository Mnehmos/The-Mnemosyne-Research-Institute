#!/usr/bin/env python3
"""F3c (corrected; the first version, kept as f3c_INVALID_shell_mp.py, dropped a factor exp(+z s s')):
F3c: extended-precision (mpmath) version of f3b (m_z = 0) to follow the thin-shell negativity beyond the
double-precision floor. Same kernel and quadrature as f3b (m_z = 0 channel); dps = 90."""
import json, sys, time
import mpmath as mp
mp.mp.dps = 90

def lam_mp(mass, kappa, n):
    P = mp.mpf(kappa) * mass; E = mp.sqrt(mass ** 2 + P ** 2); z = P ** 2
    x, w = zip(*[(xi, wi) for xi, wi in zip(*gl(n))])
    s = [mp.sqrt(1 - xi ** 2) for xi in x]; a = [(E - P * xi) / 2 for xi in x]
    M = mp.matrix(n, n)
    for i in range(n):
        for j in range(i, n):
            arg = z * s[i] * s[j]
            K = 2 * mp.pi * mp.exp(-z * (1 - x[i] * x[j])) * mp.besseli(0, arg)   # = f3b kernel at m_z = 0
            q = (2 * mp.pi) ** -3 * P ** 2 * (a[i] + a[j]) * mp.sqrt(a[i] * a[j]) / (2 * E) * K
            M[i, j] = M[j, i] = mp.sqrt(w[i] * w[j]) * q
    ev = mp.eigsy(M, eigvals_only=True)
    return min(ev), max(ev)

def gl(n):
    xs, ws = [], []
    for k in range(1, n + 1):
        x0 = mp.cos(mp.pi * (k - mp.mpf(1) / 4) / (n + mp.mpf(1) / 2))
        for _ in range(100):
            p0, p1 = mp.mpf(1), x0
            for l in range(2, n + 1):
                p0, p1 = p1, ((2 * l - 1) * x0 * p1 - (l - 1) * p0) / l
            dp = n * (x0 * p1 - p0) / (x0 ** 2 - 1)
            dx = p1 / dp; x0 -= dx
            if abs(dx) < mp.mpf(10) ** (-55): break
        xs.append(x0); ws.append(2 / ((1 - x0 ** 2) * dp ** 2))
    return xs, ws

if __name__ == '__main__':
    out = []
    runs = [(1.0, 2.0, 60), (1.5, 2.0, 60), (2.0, 2.0, 70), (2.0, 2.0, 100), (2.5, 2.0, 90), (3.0, 2.0, 100), (3.0, 2.0, 140),
            (3.5, 2.0, 120), (4.0, 2.0, 130), (4.0, 2.0, 170), (1.0, 1.0, 60), (2.0, 1.0, 70), (3.0, 1.0, 90), (4.0, 1.0, 110), (4.0, 1.0, 150), (5.0, 1.0, 130)]
    for mass, kappa, n in runs:
        t0 = time.time()
        lmin, lmax = lam_mp(mp.mpf(mass), kappa, n)
        r = {'mass': mass, 'kappa': kappa, 'n': n, 'lam_min_per_delta': mp.nstr(lmin, 15), 'lam_max_per_delta': mp.nstr(lmax, 15), 'sec': round(time.time() - t0, 1)}
        out.append(r); print(r, flush=True)
        json.dump(out, open(sys.argv[1], 'w'), indent=1)
