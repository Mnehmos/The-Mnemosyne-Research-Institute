"""
CLAUDE-DNUM E03 — Newtonian stability of a ring of N equal masses m around a central mass M
(Maxwell ring), testing the historical boundary m/M ~ 2.299/N^3 (CP01) used by NEON-CP01 Sec. 3.2.

  E03-A  Linear stability: exact analytic Jacobian of the full (N+1)-body problem in the
         co-rotating frame; eigenvalues of the 4(N+1) first-order system; bisection for mu_crit(N).
  E03-B  Nonlinear check: direct N-body integration (DOP853) just below / above mu_crit for N=12,
         and CP01's 12 x 10 Msun around 4e6 Msun case for 40 orbits; energy and angular momentum drift.

Units G = M = 1, ring radius 1.  Run: python3 E03_ring_stability.py
Output: DATA/E03_ring_stability.json
"""
import json, os, sys, time, platform
import numpy as np
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))


def equilibrium(N, mu):
    th = 2 * np.pi * np.arange(N) / N
    X = np.vstack([[0.0, 0.0], np.stack([np.cos(th), np.sin(th)], 1)])
    m = np.concatenate([[1.0], np.full(N, mu)])
    # radial acceleration on ring body 0 towards centre
    d = X - X[1]
    r = np.linalg.norm(d, axis=1); r[1] = np.inf
    acc = np.sum(m[:, None] * d / r[:, None] ** 3, axis=0)
    w2 = -acc[0]          # body 1 at (1,0): a_x = -w^2
    return X, m, w2


def jacobian(X, m):
    n = X.shape[0]
    H = np.zeros((2 * n, 2 * n))
    I = np.eye(2)
    for i in range(n):
        for j in range(n):
            if i == j:
                continue
            d = X[j] - X[i]; r = np.linalg.norm(d)
            T = m[j] * (I / r ** 3 - 3 * np.outer(d, d) / r ** 5)
            H[2 * i:2 * i + 2, 2 * j:2 * j + 2] += T
            H[2 * i:2 * i + 2, 2 * i:2 * i + 2] -= T
    return H


def max_growth(N, mu):
    X, m, w2 = equilibrium(N, mu)
    w = np.sqrt(w2)
    n = X.shape[0]
    H = jacobian(X, m) + w2 * np.eye(2 * n)
    Cor = np.zeros((2 * n, 2 * n))
    for i in range(n):
        Cor[2 * i, 2 * i + 1] = 2 * w
        Cor[2 * i + 1, 2 * i] = -2 * w
    Z = np.zeros((2 * n, 2 * n))
    Msys = np.block([[Z, np.eye(2 * n)], [H, Cor]])
    ev = np.linalg.eigvals(Msys)
    return float(np.max(ev.real)) / w        # growth rate per unit orbital angular frequency


def mu_crit(N, tol=1e-6):
    thr = 1e-6
    lo, hi = 1e-14, 1e-1
    if max_growth(N, lo) > thr:
        return None
    for _ in range(200):
        mid = np.sqrt(lo * hi)
        if max_growth(N, mid) > thr:
            hi = mid
        else:
            lo = mid
        if hi / lo < 1 + tol:
            break
    return float(np.sqrt(lo * hi))


def nbody(N, mu, n_orbits, eps_pert=1e-6, seed=0, rtol=1e-11):
    X, m, w2 = equilibrium(N, mu)
    w = np.sqrt(w2)
    rng = np.random.default_rng(seed)
    V = np.zeros_like(X)
    V[1:, 0] = -w * X[1:, 1]; V[1:, 1] = w * X[1:, 0]
    X = X + eps_pert * rng.normal(size=X.shape) * np.r_[0, np.ones(N)][:, None]
    # remove COM drift
    P = np.sum(m[:, None] * V, 0); V -= P / m.sum()
    Xc = np.sum(m[:, None] * X, 0) / m.sum(); X -= Xc
    n = N + 1

    def rhs(t, y):
        x = y[:2 * n].reshape(n, 2); v = y[2 * n:]
        d = x[None, :, :] - x[:, None, :]
        r3 = np.linalg.norm(d, axis=2) ** 3; np.fill_diagonal(r3, np.inf)
        a = np.sum(m[None, :, None] * d / r3[:, :, None], axis=1)
        return np.concatenate([v, a.ravel()])

    def energy(y):
        x = y[:2 * n].reshape(n, 2); v = y[2 * n:].reshape(n, 2)
        K_ = 0.5 * np.sum(m * np.sum(v * v, 1))
        U = 0.0
        for i in range(n):
            for j in range(i + 1, n):
                U -= m[i] * m[j] / np.linalg.norm(x[i] - x[j])
        Lz = np.sum(m * (x[:, 0] * v[:, 1] - x[:, 1] * v[:, 0]))
        return K_ + U, Lz

    y0 = np.concatenate([X.ravel(), V.ravel()])
    T = 2 * np.pi / w * n_orbits
    ts = np.linspace(0, T, 400)
    sol = solve_ivp(rhs, [0, T], y0, method="DOP853", rtol=rtol, atol=1e-14, t_eval=ts)
    E0, L0 = energy(y0); E1, L1 = energy(sol.y[:, -1])
    # ring distortion: max deviation of ring radii and angular spacing relative to the central mass
    dev = []
    for k in range(sol.y.shape[1]):
        x = sol.y[:2 * n, k].reshape(n, 2)
        rr = np.linalg.norm(x[1:] - x[0], axis=1)
        dev.append(float(np.max(np.abs(rr - 1))))
    return dict(N=N, mu=mu, orbits=n_orbits, eps_pert=eps_pert, success=bool(sol.success),
                rel_energy_drift=float(abs((E1 - E0) / E0)), rel_Lz_drift=float(abs((L1 - L0) / L0)),
                max_radial_deviation=float(np.max(dev)), final_radial_deviation=float(dev[-1]),
                deviation_series=dev[::20])


if __name__ == "__main__":
    t0 = time.time()
    OUT = dict(experiment="E03", python=platform.python_version(), numpy=np.__version__)
    rows = []
    for N in [6, 7, 8, 9, 10, 12, 16, 20, 30, 50, 75, 100, 150, 200]:
        mc = mu_crit(N)
        rows.append(dict(N=N, mu_crit=mc, mu_crit_N3=None if mc is None else mc * N ** 3))
        print(rows[-1], flush=True)
    OUT["E03-A"] = rows
    mc12 = [r for r in rows if r["N"] == 12][0]["mu_crit"]
    runs = []
    runs.append(nbody(12, 0.5 * mc12, 40))
    runs.append(nbody(12, 2.0 * mc12, 40))
    runs.append(nbody(12, 10.0 / 4e6, 40))     # CP01: 12 x 10 Msun around 4e6 Msun
    runs.append(nbody(12, 20.0 * mc12, 40))
    for r in runs:
        print({k: v for k, v in r.items() if k != "deviation_series"}, flush=True)
    OUT["E03-B"] = runs
    OUT["wall_s"] = time.time() - t0
    json.dump(OUT, open(os.path.join(ROOT, "DATA", "E03_ring_stability.json"), "w"), indent=1)
