"""
CLAUDE-DNUM E18 — Can spectral hardness measure plunging-region velocity? (Directive 06 item 6)

Flat-space single scattering with exact angle-dependent Lorentz transforms (machinery of E14).
Grid: electron temperature Theta_e x bulk inflow gamma, inward-Lambertian seeds (returning-radiation-like).
  E18-A  X_out(Theta, gamma): test separability X_out = A(Theta) F(gamma) and the Theta/gamma degeneracy.
  E18-B  Spectral-shape test: for pairs (Theta, gamma) with equal mean escaping gain, compare the energy-weighted
         distribution of log10(gain) (width, skew) — does shape break the degeneracy?
Output: DATA/E18_compton_degeneracy.json
"""
import json, os, platform, sys
import numpy as np
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from E14_double_doppler import iso, boost, thomson_dir


def sample_mj(theta, n, rng):
    """Maxwell-Juttner momenta by inverse CDF on a fine grid (E14's rejection sampler stalls for Theta << 1)."""
    gmax = 1 + 60 * theta
    g = 1 + np.concatenate([np.geomspace(1e-9, 1e-3, 2000) * theta, np.linspace(1e-3 * theta, gmax - 1, 200000)])
    pdf = g * np.sqrt(g * g - 1) * np.exp(-(g - 1) / theta)
    cdf = np.concatenate([[0], np.cumsum(0.5 * (pdf[1:] + pdf[:-1]) * np.diff(g))]); cdf /= cdf[-1]
    gs = np.interp(rng.random(n), cdf, g)
    return np.sqrt(gs * gs - 1)

ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))


def scatter(gamma, theta, n=400_000, seed=3):
    rng = np.random.default_rng(seed)
    beta = np.sqrt(1 - 1 / gamma ** 2)
    vb = np.tile([0, 0, -beta], (n, 1))
    mu = -np.sqrt(rng.random(n)); ph = 2 * np.pi * rng.random(n); s = np.sqrt(1 - mu * mu)
    n0 = np.stack([s * np.cos(ph), s * np.sin(ph), mu], 1)
    w = 1 - np.sum(vb * n0, 1)
    ef, nf = boost(np.ones(n), n0, vb)
    p = sample_mj(theta, n, rng); ge = np.sqrt(1 + p * p); be = p / ge
    ve = iso(n, rng) * be[:, None]
    w = w * (1 - np.sum(ve * nf, 1))
    ee, ne = boost(ef, nf, ve)
    no = thomson_dir(ne, rng)
    ef2, nf2 = boost(ee, no, -ve)
    el, nl = boost(ef2, nf2, -vb)
    out = nl[:, 2] > 0
    return el[out], w[out]


def stats(e, w):
    W = np.sum(w * e)                              # energy-weighted
    x = np.log10(e)
    m = np.sum(w * e * x) / W
    sd = np.sqrt(np.sum(w * e * (x - m) ** 2) / W)
    sk = np.sum(w * e * (x - m) ** 3) / W / sd ** 3
    q = lambda f: float(np.interp(f, np.cumsum((w * e)[np.argsort(x)]) / W, np.sort(x)))
    return dict(X_out=float(np.sum(w * e) / np.sum(w)), logE_mean_ew=float(m), logE_sd_ew=float(sd), logE_skew_ew=float(sk),
                q10=q(0.1), q50=q(0.5), q90=q(0.9))


thetas = [0.25, 0.5, 1.0, 2.0, 4.0, 8.43]
gammas = [1.0, 1.5, 2.0, 4.0, 8.905352640242407]
grid = {}
for th in thetas:
    for g in gammas:
        e, w = scatter(g, th)
        grid[f"{th}|{g:.4f}"] = dict(theta=th, gamma=g, **stats(e, w))
        print(grid[f"{th}|{g:.4f}"], flush=True)
# separability: F(gamma) = X(theta, gamma)/X(theta, 1) should be theta-independent
F = {f"{g:.4f}": {str(th): grid[f"{th}|{g:.4f}"]["X_out"] / grid[f"{th}|1.0000"]["X_out"] for th in thetas} for g in gammas}
# degeneracy pairs: (8.43, 8.905) vs static gas with the same mean gain; also (4, 4) vs static
pairs = {}
Xs = lambda th: scatter(1.0, th, n=200_000, seed=9)
for th_m, g_m in [(8.43, 8.905352640242407), (4.0, 4.0), (8.43, 2.0)]:
    target = grid[f"{th_m}|{g_m:.4f}"]["X_out"]
    th_s = brentq(lambda t: (lambda ew: np.sum(ew[0] * ew[1]) / np.sum(ew[1]))(Xs(t)) - target, 0.05, th_m, xtol=1e-3)
    e, w = scatter(1.0, th_s)
    pairs[f"moving Theta={th_m}, gamma={g_m:.3f}"] = dict(moving=grid[f"{th_m}|{g_m:.4f}"], static_theta_equiv=th_s,
                                                           static=stats(e, w))
    print(pairs[f"moving Theta={th_m}, gamma={g_m:.3f}"], flush=True)
out = dict(experiment="E18", python=platform.python_version(), numpy=np.__version__, grid=grid, F_gamma=F, degeneracy_pairs=pairs)
json.dump(out, open(os.path.join(ROOT, "DATA", "E18_compton_degeneracy.json"), "w"), indent=1)
print(json.dumps(F, indent=1))
