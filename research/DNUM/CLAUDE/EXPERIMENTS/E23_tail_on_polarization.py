"""
CLAUDE-DNUM E23 — NEON CP05 V05-B: the "Tail-On Escape" mechanism and joint spectro-polarimetric velocity test.

Flat-space single Thomson scattering with exact Lorentz transforms (E14/E18 machinery), bulk inflow -z at Lorentz factor gamma,
Maxwell-Juttner electrons (inverse-CDF sampler from E18).  Escape = lab direction with n_z > 0.

E23-A  Two-component law  X_out ~ c0(seed) + c1(seed) <gamma_e^2 beta_e^2> / gamma^2  over Theta_e in [0.1, 16], gamma in
       {1, 1.5, 2, 3, 4, 6, 8.905}, seeds: inward beam, inward Lambertian, isotropic.  Fit on gamma >= 2; report residuals.
E23-B  Escape selection of electrons: energy-weighted distribution of the electron direction cosine mu_e (fluid frame, +z outward)
       among escaping photons.  NEON: escaping photons come from electrons with mu_e ~ +1.
E23-C  Linear polarization: unpolarized seeds; Thomson scattering in the electron rest frame gives degree sin^2/(1+cos^2) with the
       E-vector perpendicular to the scattering plane.  The polarization 4-vector is carried through both boosts (gauge-fixed:
       f -> f - (f^0/k^0) k).  Stokes Q is referred to the local meridian (projection of +z) for each escape direction and binned
       in mu_obs; positive Q = E-vector in the meridional plane.
       Moving vs equal-mean static pairs from E18 (Theta 8.43/gamma 8.905 vs 0.42; 4/4 vs 0.53; 8.43/2 vs 3.1).
Caveats: flat space, single scattering, monochromatic unpolarized seeds, no returning radiation, no magnetic field.
Output: DATA/E23_tail_on_polarization.json
"""
import json, os, sys, platform, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
from E14_double_doppler import iso, boost, thomson_dir


def sample_mj(theta, n, rng):
    """Maxwell-Juttner momenta by inverse CDF (copied from E18, which has no __main__ guard)."""
    gmax = 1 + 60 * theta
    g = 1 + np.concatenate([np.geomspace(1e-9, 1e-3, 2000) * theta, np.linspace(1e-3 * theta, gmax - 1, 200000)])
    pdf = g * np.sqrt(g * g - 1) * np.exp(-(g - 1) / theta)
    cdf = np.concatenate([[0], np.cumsum(0.5 * (pdf[1:] + pdf[:-1]) * np.diff(g))]); cdf /= cdf[-1]
    gs = np.interp(rng.random(n), cdf, g)
    return np.sqrt(gs * gs - 1)


def boost4(t, x, v):
    """generic 4-vector (t, x) seen from a frame moving with 3-velocity v (same convention as E14.boost)."""
    b = np.linalg.norm(v, axis=1); g = 1 / np.sqrt(1 - b * b)
    vh = np.where(b[:, None] > 0, v / np.maximum(b, 1e-300)[:, None], 0)
    xv = np.sum(x * vh, 1)
    t2 = g * (t - np.sum(v * x, 1))
    x2 = x + ((g - 1) * xv - g * t * b)[:, None] * vh
    return t2, x2


def carry_pol(f, eps, n, v):
    """transform polarization vector f (perp to n) of photon (eps, n) into frame moving with v; return new unit f perp to new n."""
    e2, n2 = boost(eps, n, v)
    f0, fx = boost4(np.zeros(len(f)), f, v)
    fx = fx - (f0 / e2)[:, None] * (n2 * e2[:, None])
    fx = fx - np.sum(fx * n2, 1)[:, None] * n2
    fx /= np.linalg.norm(fx, axis=1)[:, None]
    return e2, n2, fx


def scatter(gamma, theta, illum, n, seed, pol=False):
    rng = np.random.default_rng(seed)
    beta = np.sqrt(1 - 1 / gamma ** 2)
    vb = np.tile([0, 0, -beta], (n, 1))
    if illum == "beam":
        n0 = np.tile([0, 0, -1.0], (n, 1))
    elif illum == "lambertian":
        mu = -np.sqrt(rng.random(n)); ph = 2 * np.pi * rng.random(n); s = np.sqrt(1 - mu * mu)
        n0 = np.stack([s * np.cos(ph), s * np.sin(ph), mu], 1)
    else:
        n0 = iso(n, rng)
    w = 1 - np.sum(vb * n0, 1)
    ef, nf = boost(np.ones(n), n0, vb)
    p = sample_mj(theta, n, rng); ge = np.sqrt(1 + p * p); be = p / ge
    ue = iso(n, rng); ve = ue * be[:, None]
    w = w * (1 - np.sum(ve * nf, 1))
    ee, ne = boost(ef, nf, ve)
    no = thomson_dir(ne, rng)
    res = dict(mu_e=ue[:, 2], p2=p * p)
    if pol:
        cs = np.sum(ne * no, 1)
        deg = (1 - cs * cs) / (1 + cs * cs)
        f = np.cross(ne, no); nf_ = np.linalg.norm(f, axis=1)
        bad = nf_ < 1e-12
        f[bad] = np.cross(no[bad], np.array([1.0, 0, 0])); f /= np.linalg.norm(f, axis=1)[:, None]
        ef2, nf2, f = carry_pol(f, ee, no, -ve)
        el, nl, f = carry_pol(f, ef2, nf2, -vb)
        z = np.array([0, 0, 1.0])
        e1 = z - nl[:, 2:3] * nl; e1n = np.linalg.norm(e1, axis=1); e1 /= np.maximum(e1n, 1e-300)[:, None]
        e2 = np.cross(nl, e1)
        chi = np.arctan2(np.sum(f * e2, 1), np.sum(f * e1, 1))
        res.update(deg=deg, cos2chi=np.cos(2 * chi), sin2chi=np.sin(2 * chi))
    else:
        ef2, nf2 = boost(ee, no, -ve)
        el, nl = boost(ef2, nf2, -vb)
    res.update(el=el, nl=nl, w=w, out=nl[:, 2] > 0)
    return res


def X_out(r):
    o = r["out"]; return float(np.sum(r["w"][o] * r["el"][o]) / np.sum(r["w"][o]))


if __name__ == "__main__":
    t0 = time.time()
    out = dict(experiment="E23", python=platform.python_version(), numpy=np.__version__)
    # ---------------- A: two-component law
    thetas = [0.1, 0.25, 0.5, 1.0, 2.0, 4.0, 8.43, 16.0]
    gammas = [1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.905352640242407]
    grid = {}
    for il in ["beam", "lambertian", "isotropic"]:
        for th in thetas:
            for g in gammas:
                r = scatter(g, th, il, 300_000, seed=23)
                grid[f"{il}|{th}|{g:.4f}"] = dict(illum=il, theta=th, gamma=g, X_out=X_out(r), g2b2=float(np.mean(r["p2"])))
        print("A", il, round(time.time() - t0), flush=True)
    fits = {}
    for il in ["beam", "lambertian", "isotropic"]:
        rows = [v for v in grid.values() if v["illum"] == il and v["gamma"] >= 2]
        Xm = np.array([[1.0, v["g2b2"] / v["gamma"] ** 2] for v in rows]); y = np.array([v["X_out"] for v in rows])
        # fit in relative (log-like) sense: weight 1/y
        c, *_ = np.linalg.lstsq(Xm / y[:, None], np.ones_like(y), rcond=None)
        pred = Xm @ c
        rel = pred / y - 1
        allrows = [v for v in grid.values() if v["illum"] == il]
        pred_all = np.array([c[0] + c[1] * v["g2b2"] / v["gamma"] ** 2 for v in allrows])
        y_all = np.array([v["X_out"] for v in allrows])
        fits[il] = dict(c0=float(c[0]), c1=float(c[1]), rel_resid_rms_gamma_ge2=float(np.sqrt(np.mean(rel ** 2))),
                        rel_resid_max_gamma_ge2=float(np.max(np.abs(rel))),
                        worst_case=[dict(theta=v["theta"], gamma=v["gamma"], X=v["X_out"], pred=float(p))
                                    for v, p in sorted(zip(rows, pred), key=lambda t: -abs(t[1] / t[0]["X_out"] - 1))[:4]],
                        rel_resid_rms_including_gamma1_1p5=float(np.sqrt(np.mean((pred_all / y_all - 1) ** 2))))
        # per-theta separate fits: does a theta-independent (c0, c1) exist?
        per = {}
        for th in thetas:
            rr = [v for v in rows if v["theta"] == th]
            Xt = np.array([[1.0, v["g2b2"] / v["gamma"] ** 2] for v in rr]); yt = np.array([v["X_out"] for v in rr])
            ct, *_ = np.linalg.lstsq(Xt / yt[:, None], np.ones_like(yt), rcond=None)
            per[str(th)] = dict(c0=float(ct[0]), c1=float(ct[1]))
        fits[il]["per_theta"] = per
        print("fit", il, fits[il]["c0"], fits[il]["c1"], fits[il]["rel_resid_rms_gamma_ge2"], flush=True)
    out["A"] = dict(grid=grid, fits=fits)

    # ---------------- B: electron selection
    B = {}
    for th, g in [(8.43, 8.905352640242407), (8.43, 2.0), (1.0, 8.905352640242407), (0.25, 8.905352640242407), (8.43, 1.0)]:
        for il in ["beam", "lambertian", "isotropic"]:
            r = scatter(g, th, il, 600_000, seed=5)
            o = r["out"]; ww = r["w"][o] * r["el"][o]; mu = r["mu_e"][o]
            h, edges = np.histogram(mu, bins=20, range=(-1, 1), weights=ww)
            B[f"{il}|{th}|{g:.3f}"] = dict(mean_mu_e_energy_weighted=float(np.sum(ww * mu) / ww.sum()),
                                           frac_energy_mu_e_gt_0p9=float(ww[mu > 0.9].sum() / ww.sum()),
                                           frac_energy_mu_e_gt_0=float(ww[mu > 0].sum() / ww.sum()),
                                           frac_photons_mu_e_gt_0p9=float(np.sum(r["w"][o][mu > 0.9]) / np.sum(r["w"][o])),
                                           hist=(h / h.sum()).tolist())
        print("B", th, g, {k: round(v["frac_energy_mu_e_gt_0p9"], 3) for k, v in B.items() if f"|{th}|{g:.3f}" in k}, flush=True)
    out["B"] = B

    # ---------------- C: polarization
    bins = np.linspace(0, 1, 11)
    C = {}
    cases = [("moving 8.43/8.905", 8.43, 8.905352640242407), ("static 0.42", 0.42, 1.0),
             ("moving 4/4", 4.0, 4.0), ("static 0.53", 0.53, 1.0),
             ("moving 8.43/2", 8.43, 2.0), ("static 3.1", 3.1, 1.0)]
    for il in ["lambertian", "beam"]:
        for lab, th, g in cases:
            Q = np.zeros(10); U = np.zeros(10); I = np.zeros(10); Is = 0.0; Qs = 0.0
            for s in range(4):
                r = scatter(g, th, il, 500_000, seed=100 + s, pol=True)
                o = r["out"]; ww = (r["w"] * r["el"])[o]; mo = r["nl"][o, 2]
                k = np.clip(np.digitize(mo, bins) - 1, 0, 9)
                I += np.bincount(k, ww, 10); Q += np.bincount(k, ww * r["deg"][o] * r["cos2chi"][o], 10)
                U += np.bincount(k, ww * r["deg"][o] * r["sin2chi"][o], 10)
            C[f"{il}|{lab}"] = dict(theta=th, gamma=g, mu_obs_bin_lo=bins[:-1].tolist(), Q_over_I=(Q / I).tolist(),
                                    U_over_I=(U / I).tolist(), I_frac=(I / I.sum()).tolist(),
                                    Q_over_I_all=float(Q.sum() / I.sum()),
                                    Q_over_I_mu_lt_0p5=float(Q[:5].sum() / I[:5].sum()))
            print("C", il, lab, [round(x, 3) for x in (Q / I)], flush=True)
    out["C"] = C
    out["runtime_s"] = time.time() - t0
    json.dump(out, open(os.path.join(ROOT, "DATA", "E23_tail_on_polarization.json"), "w"), indent=1)
