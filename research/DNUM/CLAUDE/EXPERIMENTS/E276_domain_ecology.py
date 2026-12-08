"""
CLAUDE-DNUM E276 — higher-dimensional environmental ecology (CP38; registered in CLAUDE/VALIDATION/CP38_preregistration.md, commit
587b012, before this run). DNUM degenerate potential (E232, b = v, η = +0.3: light vacuum s = −v, heavy s = +v).
 E276a radial reduction s_tt = s_rr + (d−1)/r s_r − V'(s), d = 2, 3: heavy (H) domain of radius R0 ∈ {15, 25, 40} in a light (L) bath,
       incoming radial wave from the L side (ω = 2.0, A ∈ {0, 0.05, 0.1}, phase 0 or π/2) launched at r = R0 + 60.
       Registered: collapse time t_c increases with R0; for A > 0, t_c(A) < t_c(0) (radiation from L shortens H-domain life).
 E276b 2D lattice, thermal Langevin bath (γ = 0.05) T ∈ {0, 0.05, 0.1}, H disc R0 = 25 in L, 16 runs per T, H area at t = 300 and
       collapse-time distribution (REPORTED, Wilson CI on survival). Added arm (labelled): L disc in H, 8 runs per T.
POST-HOC (labelled, added after the registered radial runs showed identical t_c for every A): in the registered geometry the packet
(launched at R0 + 60, v_g ≈ 0.75) reaches R0 only after the R0 = 15, 25 domains have collapsed, and t_c was sampled every 5 time
units. Variant `--posthoc`: launch at R0 + 20 (w = 15 envelope), sample every 0.25; stored separately (DATA/E276_posthoc_radial.json).
Output: DATA/E276_domain_ecology.json
"""
import json, os, math, sys, time
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(__file__))
from E188_vacuum_transitions import LAM, VEV
from E232_radiation_only_removal import dV_deg, kink_profile, ETA0
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
ETA = ETA0


def radial(args):
    d, R0, A, ph = args[:4]; off = args[4] if len(args) > 4 else 60.0; every = args[5] if len(args) > 5 else 200
    dr = 0.1; Rmax = R0 + 260; r = (np.arange(int(Rmax / dr)) + 0.5) * dr; dt = 0.025
    s = kink_profile(R0 - r, ETA)                       # +v inside (heavy), −v outside (light)
    om = 2.0; mL2 = float((dV_deg(np.array([-VEV + 1e-5]), VEV**2, ETA)[0] - dV_deg(np.array([-VEV - 1e-5]), VEV**2, ETA)[0]) / 2e-5)
    k = math.sqrt(om * om - mL2); r0 = R0 + off; w = 15.0
    env = A * np.exp(-(r - r0)**2 / (2 * w * w)) * (r0 / r)**((d - 1) / 2)
    s = s + env * np.cos(k * (r - r0) + ph); v = -om * env * np.sin(k * (r - r0) + ph)   # incoming (toward r = 0)
    damp = np.where(r > Rmax - 60, 0.05 * ((r - (Rmax - 60)) / 60)**2, 0.0)
    def acc(s):
        sp = np.empty(s.size + 2); sp[1:-1] = s; sp[0] = s[0]; sp[-1] = s[-1]            # reflecting at r = 0 (s_r(0) = 0)
        srr = (sp[2:] - 2 * sp[1:-1] + sp[:-2]) / dr**2; sr = (sp[2:] - sp[:-2]) / (2 * dr)
        return srr + (d - 1) / r * sr - dV_deg(s, VEV**2, ETA)
    a = acc(s); t = 0.0; tc = None; traj = []
    while t < 600:
        v += 0.5 * dt * a; s += dt * v; t += dt; a = acc(s); v += 0.5 * dt * a; v *= (1 - damp * dt)
        if int(round(t / dt)) % every == 0:
            i = np.nonzero(s < 0)[0]; Rw = float(r[i[0]]) if i.size else float(Rmax); traj.append((round(t, 2), Rw))
            if tc is None and (s[0] < 0 and Rw < 1.0): tc = t; break
    return dict(d=d, R0=R0, A=A, phase=ph, offset=off, t_c=tc, traj=traj[::5])


def lattice2d(args):
    T, seed, kind = args
    n, dx = 200, 0.35; dt = 0.25 * dx; gam = 0.05; R0 = 25.0
    rng = np.random.default_rng(seed); c = (np.arange(n) - n / 2 + 0.5) * dx; X, Y = np.meshgrid(c, c, indexing="ij"); Rr = np.sqrt(X * X + Y * Y)
    s = kink_profile(R0 - Rr, ETA) if kind == "H_in_L" else kink_profile(Rr - R0, ETA); v = np.zeros_like(s)
    inner = s > 0 if kind == "H_in_L" else s < 0; A0 = float(inner.sum())
    def acc(s):
        return (np.roll(s, 1, 0) + np.roll(s, -1, 0) + np.roll(s, 1, 1) + np.roll(s, -1, 1) - 4 * s) / dx**2 - dV_deg(s, VEV**2, ETA)
    a = acc(s); t = 0.0; tc = None; areas = []; amp = math.sqrt(2 * gam * T / (dx * dx * dt)) if T > 0 else 0.0
    while t < 300:
        f = amp * rng.normal(size=s.shape) if T > 0 else 0.0
        v += 0.5 * dt * (a - gam * v + f); s += dt * v; t += dt; a = acc(s); v += 0.5 * dt * (a - gam * v + f)
        if int(round(t / dt)) % 50 == 0:
            sm = (s + np.roll(s, 1, 0) + np.roll(s, -1, 0) + np.roll(s, 1, 1) + np.roll(s, -1, 1)) / 5
            # domain area: connected-ish proxy = sign-defined cells within R0 + 10 of the centre
            ins = (sm > 0) if kind == "H_in_L" else (sm < 0); area = float(np.sum(ins & (Rr < R0 + 10))) / A0; areas.append((round(t, 1), area))
            if tc is None and area < 0.01: tc = t
    return dict(T=T, seed=seed, kind=kind, t_c=tc, area_300=areas[-1][1], areas=areas[::4])


def wilson(k, n, z=1.96):
    p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d; h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (max(0.0, c - h), min(1.0, c + h))


if __name__ == "__main__" and "--posthoc" in sys.argv:
    jobs = [(d, R0, A, ph, 20.0, 10) for d in (2, 3) for R0 in (15, 25, 40) for A in (0.0, 0.05, 0.1) for ph in (0.0, math.pi / 2) if not (A == 0 and ph != 0)]
    with Pool(int(os.environ.get("NPROC", "2"))) as p:
        RP = p.map(radial, jobs, chunksize=1)
    pairs = [(r["d"], r["R0"], r["A"], round(r["phase"], 3), r["t_c"], next(q["t_c"] for q in RP if q["d"] == r["d"] and q["R0"] == r["R0"] and q["A"] == 0)) for r in RP if r["A"] > 0]
    for x in pairs: print(x, flush=True)
    json.dump(dict(experiment="E276-posthoc", runs=RP, pairs=pairs, shorter=sum(1 for x in pairs if x[4] < x[5]), longer=sum(1 for x in pairs if x[4] > x[5]), n=len(pairs)),
              open(os.path.join(ROOT, "DATA", "E276_posthoc_radial.json"), "w"), indent=1)
    sys.exit(0)

if __name__ == "__main__":
    t0 = time.time(); out = dict(experiment="E276")
    jobsA = [(d, R0, A, ph) for d in (2, 3) for R0 in (15, 25, 40) for A in (0.0, 0.05, 0.1) for ph in (0.0, math.pi / 2) if not (A == 0 and ph != 0)]
    jobsB = [(T, 7600 + i, "H_in_L") for T in (0.0, 0.05, 0.1) for i in range(16 if T > 0 else 2)] + \
            [(T, 7700 + i, "L_in_H") for T in (0.0, 0.05, 0.1) for i in range(8 if T > 0 else 2)]
    with Pool(int(os.environ.get("NPROC", "2"))) as p:
        RA = p.map(radial, jobsA, chunksize=1); print("radial done", flush=True)
        for r in RA: print("A", r["d"], r["R0"], r["A"], round(r["phase"], 3), r["t_c"], flush=True)
        RB = p.map(lattice2d, jobsB, chunksize=1)
    out["radial"] = RA; out["lattice"] = RB
    okR0 = all((lambda tcs: all(tcs[i] is not None and tcs[i + 1] is not None and tcs[i + 1] > tcs[i] for i in range(len(tcs) - 1)))(
        [next(r["t_c"] for r in RA if r["d"] == d and r["R0"] == R0 and r["A"] == 0) for R0 in (15, 25, 40)]) for d in (2, 3))
    shorter = [(r["d"], r["R0"], r["A"], r["phase"], r["t_c"], next(q["t_c"] for q in RA if q["d"] == r["d"] and q["R0"] == r["R0"] and q["A"] == 0))
               for r in RA if r["A"] > 0]
    okA = all(a[4] is not None and a[5] is not None and a[4] < a[5] for a in shorter)
    out["E276a_R0_monotone"] = bool(okR0); out["E276a_radiation_shortens"] = bool(okA); out["E276a_pairs"] = shorter
    summ = {}
    for kind in ("H_in_L", "L_in_H"):
        for T in (0.0, 0.05, 0.1):
            R = [r for r in RB if r["kind"] == kind and r["T"] == T]; k = sum(1 for r in R if r["t_c"] is None)
            tcs = [r["t_c"] for r in R if r["t_c"] is not None]
            summ[f"{kind}|{T}"] = dict(n=len(R), survive=k, survive_ci=wilson(k, len(R)), t_c_mean=float(np.mean(tcs)) if tcs else None,
                                       t_c_sd=float(np.std(tcs, ddof=1)) if len(tcs) > 1 else None, area300_mean=float(np.mean([r["area_300"] for r in R])))
            print(kind, T, summ[f"{kind}|{T}"], flush=True)
    out["lattice_summary"] = summ; out["wall_s"] = time.time() - t0
    print(out["E276a_R0_monotone"], out["E276a_radiation_shortens"], flush=True)
    json.dump(out, open(os.path.join(ROOT, "DATA", "E276_domain_ecology.json"), "w"), indent=1)
