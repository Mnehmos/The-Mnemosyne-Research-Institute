"""
CLAUDE-DNUM E01 — Vacuum relativistic radiation transport (Kerr / Schwarzschild).

Sub-experiments (IDs used in SHARED/EXPERIMENT_REGISTRY.md):
  E01-A  exact geometry table (ISCO, clock rates, horizons, photon orbits, reservoir)
  E01-B  Schwarzschild analytic escape-cone controls (deterministic quadrature)
  E01-C  Kerr ISCO isotropic / inward-Lambertian escape and power fractions, seeds + convergence
  E01-D  root-classifier vs direct Mino-time geodesic integration (independent method)
  E01-E  polar blind zone: sampled and optimized supremum of mu_+ over escaping inward rays
  E01-F  asymptotic inclination distribution of escaping inward rays (direct integration)
  E01-G  certified 14 deg / 22 deg-retrograde aperture: dense sampling + radial-potential margin
  E01-H  best inscribed capture cap psi_max(r) and best planar captured projected solid angle

Run:  python3 E01_vacuum_transport.py  [--quick]
Outputs: DATA/E01_vacuum_transport.json, FIGURES/E01_*.png
"""
import json, sys, time, os, platform
import numpy as np
from scipy.optimize import minimize
from scipy.spatial import cKDTree

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "CLAUDE", "IMPLEMENTATIONS"))
from dnum import kerr as K
from dnum.geodesic import integrate_ray

QUICK = "--quick" in sys.argv
OUT = {"experiment": "E01", "quick": QUICK, "python": platform.python_version(),
       "numpy": np.__version__, "started": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
A = 0.998


def log(*x):
    print(*x, flush=True)


# ---------------------------------------------------------------- E01-A
def e01a():
    rows = []
    for a in [0.0, 0.5, 0.9, 0.998, 0.999999]:
        rp, rm = K.horizons(a)
        ri = K.r_isco(a)
        E, L = K.circular_E_L(ri, a)
        rows.append(dict(a=a, r_plus=rp, r_minus=rm, r_isco=ri, r_isco_retro=K.r_isco(a, False),
                         r_ph_pro=K.r_photon_circular(a), r_ph_retro=K.r_photon_circular(a, False),
                         clock_isco=K.clock_rate_circular(ri, a), E_isco=E, L_isco=L,
                         binding_efficiency=1 - E, Omega_isco=K.omega_circular(ri, a),
                         rotational_fraction=1 - K.irreducible_mass(a),
                         Omega_H=K.horizon_angular_velocity(a)))
    # extra historical arithmetic
    rg_sgr = 1476.625 * 4e6
    clock_1e4_r = 3.0 / (1 - 1e-8)   # Schwarzschild clock sqrt(1-3/r) = 1e-4
    hist = dict(
        sgrA_rotational_energy_J=(1 - K.irreducible_mass(0.998)) * 4e6 * 1.98847e30 * 2.99792458e8 ** 2,
        schw_clock_1em4_height_above_photon_orbit_m=(clock_1e4_r - 3.0) * rg_sgr,
        schw_photon_orbit_lyapunov_efold_distant_s=3 * np.sqrt(3) * rg_sgr / 2.99792458e8,
        clock_isco_0998_proper_days_per_distant_year=K.clock_rate_circular(K.r_isco(0.998), 0.998) * 365.25,
    )
    return dict(table=rows, historical_arithmetic=hist)


# ---------------------------------------------------------------- E01-B
def e01b():
    out = []
    m = 200000
    mu = -1 + (np.arange(m) + 0.5) * 2 / m
    n = np.stack([mu, 0 * mu, np.sqrt(1 - mu ** 2)], 1)
    for r in [2.1, 2.5, 3.0, 4.0, 6.0, 10.0, 20.0]:
        E, L, Q, sr, _ = K.local_to_constants(r, np.pi / 2, 0.0, n)
        esc, an = K.classify_escape(r, 0.0, E, L, Q, sr)
        s = 3 * np.sqrt(3) * np.sqrt(1 - 2 / r) / r
        psi = np.arcsin(min(s, 1.0))
        if r > 3:
            psi = np.pi - psi
        f = (1 - np.cos(psi)) / 2
        out.append(dict(r=r, numeric=float(esc.mean()), analytic=float(f),
                        abs_err=float(abs(esc.mean() - f)), grid_resolution=1.0 / m,
                        anomalous=int(an.sum())))
    return out


# ---------------------------------------------------------------- E01-C
def fractions(a, n_dirs, rng, mode):
    r0 = K.r_isco(a)
    beta = K.frame_velocity_circular(r0, a)
    if mode == "isotropic":
        n = K.isotropic_dirs(n_dirs, rng)
    else:  # inward Lambertian about -r
        n = K.lambert_hemisphere(n_dirs, [-1.0, 0.0, 0.0], rng)
    E, L, Q, sr, sth = K.local_to_constants(r0, np.pi / 2, a, n, beta)
    esc, an = K.classify_escape(r0, a, E, L, Q, sr)
    G = K.clock_rate_circular(r0, a)
    w = E * esc
    return dict(a=a, mode=mode, N=n_dirs, escape_fraction=float(esc.mean()),
                escape_se=float(esc.std() / np.sqrt(n_dirs)),
                power_fraction_per_distant_s=float(G * w.mean()),
                power_se=float(G * w.std() / np.sqrt(n_dirs)),
                mean_escaping_shift=float(E[esc].mean()),
                min_E=float(E.min()), negative_E_fraction=float((E <= 0).mean()),
                anomalous=int(an.sum()))


def e01c():
    res = []
    Ns = [2 ** 16, 2 ** 18, 2 ** 20] if QUICK else [2 ** 16, 2 ** 18, 2 ** 20, 2 ** 22]
    for seed in [101, 202]:
        for N in Ns:
            for mode in ["isotropic", "inward_lambert"]:
                res.append(dict(seed=seed, **fractions(A, N, np.random.default_rng(seed), mode)))
                log("E01-C", seed, N, mode, res[-1]["escape_fraction"], res[-1]["power_fraction_per_distant_s"])
    for mode in ["isotropic", "inward_lambert"]:
        res.append(dict(seed=303, **fractions(0.999999, Ns[-1], np.random.default_rng(303), mode)))
        log("E01-C a=0.999999", mode, res[-1]["escape_fraction"], res[-1]["power_fraction_per_distant_s"])
    return res


# ---------------------------------------------------------------- E01-D
def e01d():
    rng = np.random.default_rng(404)
    nr = 300 if QUICK else 2000
    r0 = K.r_isco(A)
    beta = K.frame_velocity_circular(r0, A)
    n = K.isotropic_dirs(nr, rng)
    E, L, Q, sr, sth = K.local_to_constants(r0, np.pi / 2, A, n, beta)
    esc, _ = K.classify_escape(r0, A, E, L, Q, sr)
    agree = 0; unresolved = 0; disagree = []; maxres = 0.0; checked = 0
    for i in range(nr):
        if E[i] <= 0:
            agree += int(not esc[i]); checked += 1
            continue
        lam, eta = L[i] / E[i], Q[i] / E[i] ** 2
        # at the equator p_theta sign: use local direction sign
        r = integrate_ray(r0, np.pi / 2, A, lam, eta, sr[i], sth[i] if sth[i] != 0 else 1.0)
        checked += 1
        maxres = max(maxres, r["residual"])
        if r["fate"] == "unresolved":
            unresolved += 1
        elif (r["fate"] == "escape") == bool(esc[i]):
            agree += 1
        else:
            disagree.append(dict(i=i, lam=lam, eta=eta, sr=float(sr[i]), root=bool(esc[i]), ode=r["fate"]))
    return dict(N=nr, checked=checked, agree=agree, unresolved=unresolved,
                disagreements=disagree[:20], n_disagree=len(disagree), max_first_integral_residual=maxres)


# ---------------------------------------------------------------- E01-E
def sup_mu_plus(a, r0, equatorial_launch):
    """Supremum of mu_+ over rays with an outer radial turning point r_t in (r_+, r0]
    that subsequently escape (= inward rays from r<=r0 that escape)."""
    rp, _ = K.horizons(a)

    def eta_of(rt, lam):
        D = rt * rt - 2 * rt + a * a
        return (rt * rt + a * a - a * lam) ** 2 / D - (lam - a) ** 2

    def feasible(rt, lam):
        eta = eta_of(rt, lam)
        if equatorial_launch and eta < 0:
            return False, eta
        P = rt * rt + a * a - a * lam
        if P <= 0:
            return False, eta
        K_ = eta + (lam - a) ** 2
        dR = 4 * rt * P - (2 * rt - 2) * K_
        if dR <= 0:
            return False, eta
        b = eta + lam * lam - a * a
        if b * b + 4 * a * a * eta < 0:
            return False, eta
        mp = K.mu_plus(a, np.array([lam]), np.array([eta]))[0]
        if eta < 0:
            mm2 = (-b - np.sqrt(b * b + 4 * a * a * eta)) / (2 * a * a)
            if mm2 < 0 or mp ** 2 < mm2:
                return False, eta
        roots = np.roots(K.radial_poly(a, np.array([lam]), np.array([eta]))[0])
        real = roots[np.abs(roots.imag) < 1e-9 * (1 + np.abs(roots.real))].real
        if np.any(real > rt * (1 + 1e-9)):
            return False, eta
        return True, eta

    best = (-1, None)
    rts = np.linspace(rp + 1e-4, r0, 120 if QUICK else 400)
    lams = np.linspace(-8, 4, 600 if QUICK else 2400)
    for rt in rts:
        for lam in lams:
            ok, eta = feasible(rt, lam)
            if ok:
                mp = K.mu_plus(a, np.array([lam]), np.array([eta]))[0]
                if mp > best[0]:
                    best = (mp, (rt, lam, eta))
    # local refinement (penalized)
    def f(x):
        rt, lam = x
        if not (rp < rt <= r0):
            return 1.0
        ok, eta = feasible(rt, lam)
        if not ok:
            return 1.0
        return -K.mu_plus(a, np.array([lam]), np.array([eta]))[0]
    x0 = best[1][:2]
    r = minimize(f, x0, method="Nelder-Mead", options=dict(xatol=1e-12, fatol=1e-14, maxiter=4000))
    mp = max(best[0], -r.fun)
    xb = r.x if -r.fun >= best[0] else x0
    return dict(r0=r0, sup_mu_plus=float(mp), cap_half_angle_deg=float(np.degrees(np.arccos(mp))),
                excluded_sky_fraction=float(1 - mp), argmax_rt=float(xb[0]), argmax_lambda=float(xb[1]),
                argmax_eta=float(eta_of(*xb)), equatorial_launch=equatorial_launch)


def e01e():
    r0 = K.r_isco(A)
    out = dict(optimized=[], sampled=None)
    for rr in [r0, r0 + 0.08]:
        for eq in [True, False]:
            out["optimized"].append(sup_mu_plus(A, rr, eq))
            log("E01-E", out["optimized"][-1])
    # sampled: inward isotropic from the ISCO emitter frame
    rng = np.random.default_rng(505)
    N = 2 ** 20 if QUICK else 2 ** 22
    beta = K.frame_velocity_circular(r0, A)
    n = K.isotropic_dirs(N, rng)
    n = n[n[:, 0] < 0]
    E, L, Q, sr, sth = K.local_to_constants(r0, np.pi / 2, A, n, beta)
    esc, _ = K.classify_escape(r0, A, E, L, Q, sr)
    mp = K.mu_plus(A, L[esc] / E[esc], Q[esc] / E[esc] ** 2)
    out["sampled"] = dict(N_inward=int(n.shape[0]), N_escape=int(esc.sum()), max_mu_plus=float(mp.max()),
                          cap_half_angle_deg=float(np.degrees(np.arccos(mp.max()))))
    return out


# ---------------------------------------------------------------- E01-F
def e01f():
    rng = np.random.default_rng(606)
    r0 = K.r_isco(A)
    beta = K.frame_velocity_circular(r0, A)
    N = 1500 if QUICK else 6000
    n = K.isotropic_dirs(4 * N, rng)
    n = n[n[:, 0] < 0][:N]
    E, L, Q, sr, sth = K.local_to_constants(r0, np.pi / 2, A, n, beta)
    esc, _ = K.classify_escape(r0, A, E, L, Q, sr)
    th_inf, Ew = [], []
    unres = 0; mism = 0
    for i in np.nonzero(esc)[0]:
        r = integrate_ray(r0, np.pi / 2, A, L[i] / E[i], Q[i] / E[i] ** 2, sr[i], sth[i] if sth[i] != 0 else 1.0,
                          r_out=1e4)
        if r["fate"] != "escape":
            unres += 1; mism += r["fate"] == "capture"
            continue
        th_inf.append(r["th_final"]); Ew.append(E[i])
    th_inf = np.array(th_inf)
    cosi = np.cos(th_inf)
    hist, edges = np.histogram(cosi, bins=12, range=(-1, 1), weights=np.array(Ew))
    return dict(N_inward=int(N), N_escape=int(esc.sum()), integrated=int(th_inf.size), unresolved=unres,
                capture_mismatch=int(mism), max_abs_cos_inc=float(np.abs(cosi).max()),
                min_polar_angle_deg=float(np.degrees(np.arccos(np.abs(cosi).max()))),
                hist_edges=edges.tolist(), hist_killing_weighted=hist.tolist(), cos_inc=cosi.tolist())


# ---------------------------------------------------------------- E01-G
def e01g():
    r0 = K.r_isco(A)
    rp, _ = K.horizons(A)
    beta = K.frame_velocity_circular(r0, A)
    d = np.radians(22.0)
    axis = np.array([-np.cos(d), 0.0, -np.sin(d)])
    rng = np.random.default_rng(707)
    N = 2 ** 18 if QUICK else 2 ** 21
    n = K.cone_dirs(N, axis, np.radians(14.0), rng)
    # explicit dense boundary ring
    t1 = np.cross(axis, [0, 1, 0]); t1 /= np.linalg.norm(t1); t2 = np.cross(axis, t1)
    ph = np.linspace(0, 2 * np.pi, 20000, endpoint=False)
    psi = np.radians(14.0)
    ring = np.cos(psi) * axis + np.sin(psi) * (np.cos(ph)[:, None] * t1 + np.sin(ph)[:, None] * t2)
    n = np.vstack([n, ring])
    E, L, Q, sr, sth = K.local_to_constants(r0, np.pi / 2, A, n, beta)
    esc, an = K.classify_escape(r0, A, E, L, Q, sr)
    # radial-potential margin: min over r in (r_+, r0] of R(r)/P(r)^2 for each ray (ingoing => no turn)
    rg = np.linspace(rp, r0, 801)
    lam, eta = L / E, Q / E ** 2
    margin = np.full(lam.shape, np.inf)
    for r in rg:
        P = r * r + A * A - A * lam
        margin = np.minimum(margin, K.R_of_r(r, A, lam, eta) / P ** 2)
    # widen the cone until first escape (capture certificate margin in angle)
    widen = []
    for hd in np.arange(14.0, 40.01, 0.5):
        m = K.cone_dirs(2 ** 16, axis, np.radians(hd), np.random.default_rng(int(hd * 10)))
        Ee, Ll, Qq, s_r, _ = K.local_to_constants(r0, np.pi / 2, A, m, beta)
        ee, _ = K.classify_escape(r0, A, Ee, Ll, Qq, s_r)
        widen.append(dict(half_angle_deg=float(hd), escape_fraction=float(ee.mean())))
    first = next((w["half_angle_deg"] for w in widen if w["escape_fraction"] > 0), None)
    return dict(N=int(n.shape[0]), escapes=int(esc.sum()), all_ingoing=bool(np.all(sr < 0)),
                min_E=float(E.min()), min_radial_margin=float(margin.min()),
                anomalous=int(an.sum()), sampling_upper95=float(3.0 / n.shape[0]),
                first_escaping_half_angle_deg=first, widen=widen)


# ---------------------------------------------------------------- E01-H
def fib_sphere(n):
    i = np.arange(n) + 0.5
    z = 1 - 2 * i / n
    ph = np.pi * (1 + 5 ** 0.5) * i
    s = np.sqrt(1 - z * z)
    return np.stack([z, s * np.cos(ph), s * np.sin(ph)], 1)   # (r, theta, phi) components


def capture_geometry(r, a, frame, nsky):
    sky = fib_sphere(nsky)
    beta = K.frame_velocity_circular(r, a) if frame == "circular" else np.zeros(3)
    E, L, Q, sr, sth = K.local_to_constants(r, np.pi / 2, a, sky, beta)
    esc, _ = K.classify_escape(r, a, E, L, Q, sr)
    cap = ~esc
    # past fate of the SAME geodesic: identical (E, L, Q), radial direction reversed.
    # (Reversing the local direction is NOT time reversal in Kerr: it flips frame dragging.)
    # back_esc => the ray came from past null infinity; otherwise from the past (white-hole)
    # horizon or E <= 0 (ergoregion-confined).
    back_esc, _ = K.classify_escape(r, a, E, L, Q, -sr)
    tree = cKDTree(sky[esc])
    dist, _ = tree.query(sky[cap])
    j = np.argmax(dist)
    psi_max = 2 * np.arcsin(dist[j] / 2)
    # best planar normal: maximise projected captured solid angle
    w = 4 * np.pi / nsky
    normals = fib_sphere(3000)
    proj = np.clip(normals @ sky.T, 0, None)
    Pi = proj @ (cap * w)
    Pi_inf = proj @ ((cap & back_esc) * w)
    k = np.argmax(Pi)
    return dict(r=float(r), frame=frame, captured_fraction=float(cap.mean()),
                captured_infinity_connected_fraction=float((cap & back_esc).mean()),
                psi_max_deg=float(np.degrees(psi_max)), psi_center=sky[cap][j].tolist(),
                Pi_best_sr=float(Pi[k]), Pi_best_infinity_connected_sr=float(Pi_inf[k]),
                best_normal=normals[k].tolist(), pi_sin2_psimax=float(np.pi * np.sin(psi_max) ** 2),
                angular_resolution_deg=float(np.degrees(np.sqrt(4 * np.pi / nsky))))


def e01h():
    nsky = 60000 if QUICK else 250000
    out = []
    r0 = K.r_isco(A)
    for r in [r0, 1.5, 2.0, 3.0, 4.0, 6.0, 10.0, 20.0]:
        for fr in ["circular", "zamo"]:
            out.append(capture_geometry(r, A, fr, nsky))
            log("E01-H", out[-1]["r"], fr, out[-1]["psi_max_deg"], out[-1]["Pi_best_sr"])
    for r in [3.0, 6.0, 10.0, 20.0]:
        out.append(capture_geometry(r, 0.0, "zamo", nsky)); out[-1]["a"] = 0.0
    return out


if __name__ == "__main__":
    t0 = time.time()
    OUT["E01-A"] = e01a(); log("A done")
    OUT["E01-B"] = e01b(); log("B done")
    OUT["E01-C"] = e01c(); log("C done", time.time() - t0)
    OUT["E01-D"] = e01d(); log("D done", OUT["E01-D"]["agree"], OUT["E01-D"]["checked"], time.time() - t0)
    OUT["E01-E"] = e01e(); log("E done", time.time() - t0)
    OUT["E01-F"] = e01f(); log("F done", time.time() - t0)
    OUT["E01-G"] = e01g(); log("G done", OUT["E01-G"]["escapes"], time.time() - t0)
    OUT["E01-H"] = e01h(); log("H done", time.time() - t0)
    OUT["wall_s"] = time.time() - t0
    os.makedirs(os.path.join(ROOT, "DATA"), exist_ok=True)
    fn = os.path.join(ROOT, "DATA", "E01_vacuum_transport" + ("_quick" if QUICK else "") + ".json")
    json.dump(OUT, open(fn, "w"), indent=1)
    log("wrote", fn)
