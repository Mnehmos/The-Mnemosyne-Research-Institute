"""
CLAUDE-DNUM E14 — Monte Carlo test of NEON CP03 H11 "double-Doppler (4 gamma^2)^-1 filter".

Flat space, local (ZAMO-like) lab frame. A slab of thermal electrons (Maxwell-Juttner, Theta_e) flows
INWARD (-z) with bulk Lorentz factor gamma.  Seed photons (energy 1 in the lab) are single-scattered
(Thomson in the electron rest frame; seed energies are << m_e c^2 / gamma_e^2 for 300 K photons).
Scattering rate weights: (1 - beta_bulk . n) for the bulk flux factor and (1 - beta_e . n') for the electron.
Reported per illumination pattern and gamma:
  X_out  = mean lab energy of scattered photons moving outward (mu > 0)          (NEON's conditional gain)
  f_out  = fraction of scattered photons moving outward
  P_out  = outward scattered power per unit seed power x optical depth (tau measured in the fluid frame)
NEON prediction (mu0 = -1):  X_out = A / (4 gamma^2),  A = 1 + (4/3)<gamma_e^2 beta_e^2>.
Output: DATA/E14_double_doppler.json
"""
import json, os, platform
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def sample_mj(theta, n, rng):
    out = np.empty(0)
    while out.size < n:
        p = rng.gamma(3.0, theta, 2 * n)
        acc = rng.random(2 * n) < np.exp(-(np.sqrt(1 + p * p) - p) / theta)
        out = np.concatenate([out, p[acc]])
    return out[:n]


def iso(n, rng):
    mu = 2 * rng.random(n) - 1
    ph = 2 * np.pi * rng.random(n)
    s = np.sqrt(1 - mu * mu)
    return np.stack([s * np.cos(ph), s * np.sin(ph), mu], 1)


def boost(eps, nv, v):
    """photon (eps, unit n) seen from a frame moving with 3-velocity v (rows)."""
    b = np.linalg.norm(v, axis=1)
    g = 1 / np.sqrt(1 - b * b)
    vh = np.where(b[:, None] > 0, v / np.maximum(b, 1e-300)[:, None], 0)
    k = eps[:, None] * nv
    kv = np.sum(k * vh, 1)
    e2 = g * (eps - np.sum(v * k, 1))
    k2 = k + ((g - 1) * kv - g * eps * b)[:, None] * vh
    return e2, k2 / e2[:, None]


def thomson_dir(nin, rng):
    """sample outgoing direction with dsigma/dOmega ~ 1 + cos^2 about nin."""
    n = nin.shape[0]
    mu = np.empty(n); fill = np.zeros(n, bool)
    while not fill.all():
        m = 2 * rng.random(n) - 1
        acc = (rng.random(n) * 2 < 1 + m * m) & ~fill
        mu[acc] = m[acc]; fill |= acc
    ph = 2 * np.pi * rng.random(n)
    # orthonormal basis around nin
    t = np.where(np.abs(nin[:, 2:3]) < 0.9, np.array([[0, 0, 1.0]]), np.array([[1.0, 0, 0]]))
    e1 = np.cross(nin, t); e1 /= np.linalg.norm(e1, axis=1)[:, None]
    e2 = np.cross(nin, e1)
    s = np.sqrt(1 - mu * mu)
    return mu[:, None] * nin + (s * np.cos(ph))[:, None] * e1 + (s * np.sin(ph))[:, None] * e2


def run(gamma, theta, illum, n=1_000_000, seed=1):
    rng = np.random.default_rng(seed)
    beta = np.sqrt(1 - 1 / gamma ** 2)
    vb = np.tile([0, 0, -beta], (n, 1))                # bulk flows inward (-z)
    if illum == "inward_beam":
        n0 = np.tile([0, 0, -1.0], (n, 1))
    elif illum == "inward_lambertian":
        mu = -np.sqrt(rng.random(n)); ph = 2 * np.pi * rng.random(n); s = np.sqrt(1 - mu * mu)
        n0 = np.stack([s * np.cos(ph), s * np.sin(ph), mu], 1)
    else:                                              # isotropic seed field
        n0 = iso(n, rng)
    e0 = np.ones(n)
    w = 1 - np.sum(vb * n0, 1)                         # bulk flux factor (lab rate per fluid-frame density)
    ef, nf = boost(e0, n0, vb)                         # into fluid frame
    p = sample_mj(theta, n, rng) if theta > 0 else np.zeros(n)
    ge = np.sqrt(1 + p * p); be = p / ge
    ve = iso(n, rng) * be[:, None]
    w = w * (1 - np.sum(ve * nf, 1))                   # electron flux factor
    ee, ne = boost(ef, nf, ve)                         # into electron frame
    no = thomson_dir(ne, rng)
    ef2, nf2 = boost(ee, no, -ve)                      # back to fluid frame
    el, nl = boost(ef2, nf2, -vb)                      # back to lab
    out = nl[:, 2] > 0
    W = w.sum()
    A = 1 + 4 / 3 * np.mean((ge * be) ** 2 * (1 - 0 * be)) if theta > 0 else 1.0
    return dict(gamma=gamma, theta=theta, illum=illum, n=n,
                X_out=float(np.sum(w[out] * el[out]) / np.sum(w[out])),
                X_all=float(np.sum(w * el) / W), f_out=float(np.sum(w[out]) / W),
                P_out_per_seed=float(np.sum(w[out] * el[out]) / n),
                A_compton_unweighted=float(A),
                neon_pred=float(A / (4 * gamma ** 2)) if gamma > 1 else float(A),
                exact_axis_pred=float(A * (gamma * (1 - beta)) ** 2))


if __name__ == "__main__":
    res = []
    for th in [8.43]:
        for illum in ["inward_beam", "inward_lambertian", "isotropic"]:
            for g in [1.0, 2.0, 4.0, 8.905352640242407]:
                r = run(g, th, illum)
                res.append(r); print(json.dumps(r), flush=True)
    # held/rain ratio predicted by the flat-space kinematics alone, gamma = 8.905 (ISCO)
    get = lambda il, g: [r for r in res if r["illum"] == il and abs(r["gamma"] - g) < 1e-6][0]
    ratios = {il: get(il, 1.0)["X_out"] / get(il, 8.905352640242407)["X_out"] for il in ["inward_beam", "inward_lambertian", "isotropic"]}
    out = dict(experiment="E14", python=platform.python_version(), numpy=np.__version__, runs=res,
               held_over_rain_X_out=ratios,
               cp02_E10_mean_X=dict(held=1296.961249060727, rain=4.840681756175309, ratio=1296.961249060727 / 4.840681756175309),
               cp02_E10_peak_ratio=44.668359215096345 / 0.22387211385683412)
    json.dump(out, open(os.path.join(ROOT, "DATA", "E14_double_doppler.json"), "w"), indent=1)
    print(json.dumps({k: out[k] for k in ["held_over_rain_X_out", "cp02_E10_mean_X", "cp02_E10_peak_ratio"]}, indent=1))
