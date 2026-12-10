"""
CLAUDE-DNUM E274 — wall-mode intervention repair (CP38; registered in CLAUDE/VALIDATION/CP38_preregistration.md, commit 587b012,
before this run). E256 model, seeds 5000–5007 x sign ±, unchanged sink. New intervention arms (E256 projection machinery reused):
  Emp   E256 arm E (keep only the zero-mode component) followed by a zero-mode velocity correction that restores the window momentum
        −∫ c v s_x measured before the intervention (repairs the E256a 2.44 % calibration failure, which was a momentum loss).
  Tr    translation removal: v → v − c(v_boost + zero-mode component of δv); shape mode and continuum retained.
  F8, E8  sham and arm E with isolation ISO = 8 instead of 16 (collision-proximate walls also treated).
 E274a calibration (isolated u = 0.1 wall, t = 200, E256 protocol): |Δu/u| < 2 % for Emp; REPORTED for Tr (should stop the wall).
 E274b additivity |(F−E) − [(F−C)+(F−D)]| < 2 SE using the E256 per-seed Δf (post-hoc consistent with E256 data, no new runs needed).
 E274c REPORTED Δf, energy and momentum removed for Emp, Tr, F8, E8.
Output: DATA/E274_wall_mode_repair.json
"""
import json, os, math, sys, time
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(__file__))
import E256_wall_mode_isolation as M
from E188_vacuum_transitions import lap, count_kinks, VEV
from E232_radiation_only_removal import sink, dV_deg, TAU, TC, ETA0, at, kink_profile
from E247_rekink_ensemble import profile_table
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
W_R, W_T, DT_R = M.W_R, M.W_T, M.DT_R


def intervene(s, v, eta, b, dx, x, mode, iso):
    xs, ps = profile_table(eta, b); prof = lambda z: np.interp(z, xs, ps, left=-b, right=b)
    zm, psm, _ = M.modes(eta, b)
    i = np.nonzero(np.sign(s[1:]) * np.sign(s[:-1]) < 0)[0]
    if i.size == 0: return s, v, 0
    x0 = x[i] - s[i] * dx / (s[i + 1] - s[i]); rising = s[i + 1] > s[i]
    gaps = np.diff(x0); near = np.full(x0.size, 1e9); near[:-1] = np.minimum(near[:-1], gaps); near[1:] = np.minimum(near[1:], gaps)
    sx = np.gradient(s, dx); hw = int((W_R + W_T) / dx) + 2; n = 0
    for k in range(x0.size):
        if near[k] <= iso: continue
        c0 = i[k]; lo, hi = max(c0 - hw, 0), min(c0 + hw + 2, s.size); xx = x[lo:hi]; d = np.abs(xx - x0[k]); core = d < W_R
        u = -float(np.sum(v[lo:hi][core] * sx[lo:hi][core]) / np.sum(sx[lo:hi][core]**2)); u = max(min(u, 0.95), -0.95)
        g = 1 / math.sqrt(1 - u * u); dirn = 1.0 if rising[k] else -1.0; hh = 1e-3
        sid = prof(dirn * g * (xx - x0[k])); sidx = (prof(dirn * g * (xx - x0[k] + hh)) - prof(dirn * g * (xx - x0[k] - hh))) / (2 * hh)
        vid = -u * sidx
        c = np.where(d < W_R, 1.0, np.where(d < W_R + W_T, np.cos(0.5 * math.pi * (d - W_R) / W_T)**2, 0.0))
        ds = s[lo:hi] - sid; dv = v[lo:hi] - vid
        p0 = sidx / math.sqrt(np.sum(sidx**2) * dx); pS = np.interp(dirn * (xx - x0[k]), zm, psm, left=0, right=0)
        B = np.vstack([p0, pS]).T; w8 = d < W_R + W_T
        cs = np.linalg.lstsq(B[w8], ds[w8], rcond=None)[0]; cv = np.linalg.lstsq(B[w8], dv[w8], rcond=None)[0]
        Pw0 = -float(np.sum(c * v[lo:hi] * sx[lo:hi]) * dx)
        if mode in ("E", "Emp", "E8"): ns, nv = cs[0] * p0, cv[0] * p0
        elif mode in ("F", "F8"): ns, nv = ds, dv
        elif mode == "Tr": ns, nv = ds, dv - cv[0] * p0; vid = 0 * vid
        else: raise ValueError(mode)
        if mode in ("F", "F8"):
            s[lo:hi] = (1 - c) * s[lo:hi] + c * (sid + ns); v[lo:hi] = (1 - c) * v[lo:hi] + c * (vid + nv)
        else:
            s[lo:hi] = s[lo:hi] - c * (ds - ns); v[lo:hi] = v[lo:hi] - c * (dv - nv) - (c * (-u * sidx) if mode == "Tr" else 0)
        if mode == "Emp":                       # restore window momentum with a zero-mode velocity component
            sxn = np.gradient(s, dx)[lo:hi]; Pw1 = -float(np.sum(c * v[lo:hi] * sxn) * dx)
            den = -float(np.sum(c * c * p0 * sxn) * dx)
            if abs(den) > 1e-12: v[lo:hi] = v[lo:hi] + c * p0 * (Pw0 - Pw1) / den
        n += 1
    return s, v, n


def run(args):
    mode, seed, sgn = args
    iso = 8.0 if mode.endswith("8") else 16.0
    Lx, dx, cfl = 2000.0, 0.1, 0.25
    rng = np.random.default_rng(seed); x = np.arange(-Lx / 2, Lx / 2 + dx / 2, dx); dt = cfl * dx
    s = 1e-6 * rng.normal(size=x.size); v = 1e-6 * rng.normal(size=x.size)
    b2f = lambda t: VEV**2 * (1 - math.exp(min(max(-(t - TC) / TAU, -30.0), 4.0)))
    eta = sgn * ETA0; acc = lambda s, t: lap(s, dx) - dV_deg(s, b2f(t), eta)
    t = 0.0; a = acc(s, t); tf = None; rec = []; nxt = None; nsink = None; nrek = None
    dE_int = dP_int = 0.0; nint = 0
    while True:
        v += 0.5 * dt * a; s += dt * v; t += dt; a = acc(s, t); v += 0.5 * dt * a
        if tf is None and t > TC and np.mean(s * s) >= b2f(t) / 2:
            tf = t; nxt = tf
        if tf is not None:
            if t >= tf + 30 and (nsink is None or t >= nsink):
                b = math.sqrt(b2f(t))
                if nrek is None or t >= nrek:
                    E0, P0 = M.energy_momentum(s, v, eta, b * b, dx)
                    s, v, nn = intervene(s, v, eta, b, dx, x, mode, iso); nint += nn
                    E1, P1 = M.energy_momentum(s, v, eta, b * b, dx); dE_int += E0 - E1; dP_int += P0 - P1
                    nrek = (nrek or t) + DT_R
                s, v, _ = sink(s, v, b, dx)
                a = acc(s, t); nsink = (nsink or t) + 0.5
            if t >= nxt:
                light = float(np.mean(s < 0)) if sgn > 0 else float(np.mean(s > 0))
                rec.append((round(t - tf, 3), count_kinks(s, dx), light, dE_int, dP_int * sgn)); nxt += 10.0
            if t >= tf + 400.5: break
    return dict(mode=mode, seed=seed, sgn=sgn, rec=rec, n_interventions=nint)


def calibration():
    Lx, dx, dt = 400.0, 0.1, 0.025; x = np.arange(-Lx / 2, Lx / 2 + dx / 2, dx); eta = ETA0; h = 1e-3; out = {}
    acc = lambda s: lap(s, dx) - dV_deg(s, VEV**2, eta)
    def wallpos(s):
        i = np.nonzero(np.sign(s[1:]) != np.sign(s[:-1]))[0]; j = i[np.argmin(np.abs(x[i]))]; return x[j] - s[j] * dx / (s[j + 1] - s[j])
    for mode in ("E", "Emp", "Tr", "F"):
        u = 0.1; g = 1 / math.sqrt(1 - u * u)
        s = kink_profile(g * x, eta); v = -u * g * (kink_profile(g * x + h, eta) - kink_profile(g * x - h, eta)) / (2 * h)
        a = acc(s); t = 0.0; ns = 0.5; nr = DT_R; pos = []
        while t < 200:
            v += 0.5 * dt * a; s += dt * v; t += dt; a = acc(s); v += 0.5 * dt * a
            if t >= nr - 1e-9: s, v, _ = intervene(s, v, eta, VEV, dx, x, mode, 16.0); a = acc(s); nr += DT_R
            if t >= ns - 1e-9: s, v, _ = sink(s, v, VEV, dx); a = acc(s); ns += 0.5
            if abs(t - round(t)) < dt / 2: pos.append((round(t), wallpos(s)))
        pos = np.array(pos); um = np.polyfit(pos[20:, 0], pos[20:, 1], 1)[0]
        out[mode] = dict(u_measured=float(um), rel=float(abs(um - u) / u))
        print("cal", mode, out[mode], flush=True)
    return out


if __name__ == "__main__":
    t0 = time.time(); cal = calibration()
    if "--calibrate-only" in sys.argv: sys.exit(0)
    jobs = [(m, 5000 + sd, sg) for m in ("Emp", "Tr", "F8", "E8") for sd in range(8) for sg in (+1, -1)]
    with Pool(int(os.environ.get("NPROC", "2"))) as p:
        runs = p.map(run, jobs, chunksize=1)
    e256 = json.load(open(os.path.join(ROOT, "DATA", "E256_wall_mode_isolation.json")))
    def perseed(R):
        return {sd: np.mean([at(r["rec"], 400)[2] - at(r["rec"], 30)[2] for r in R if r["seed"] == sd]) for sd in sorted({r["seed"] for r in R})}
    def stat(R, k):
        pm = np.array([np.mean([at(r["rec"], 400)[k] for r in R if r["seed"] == sd]) for sd in sorted({r["seed"] for r in R})]); return float(pm.mean()), float(pm.std(ddof=1) / math.sqrt(pm.size))
    old = {m: perseed([r for r in e256["runs"] if r["mode"] == m]) for m in ("F", "C", "D", "E")}
    seeds = sorted(old["F"]); add = np.array([(old["F"][s] - old["E"][s]) - ((old["F"][s] - old["C"][s]) + (old["F"][s] - old["D"][s])) for s in seeds])
    S = {}
    for m in ("Emp", "Tr", "F8", "E8"):
        R = [r for r in runs if r["mode"] == m]; ps = np.array(list(perseed(R).values()))
        S[m] = dict(delta=(float(ps.mean()), float(ps.std(ddof=1) / math.sqrt(ps.size))), E_removed=stat(R, 3), P_removed_signed=stat(R, 4),
                    kinks400=stat(R, 1), interventions=float(np.mean([r["n_interventions"] for r in R])))
        print(m, S[m], flush=True)
    v = dict(E274a=bool(cal["Emp"]["rel"] < 0.02), E274b=bool(abs(add.mean()) < 2 * add.std(ddof=1) / math.sqrt(add.size)), E274c_reported=True)
    out = dict(experiment="E274", calibration=cal, additivity=dict(per_seed=add.tolist(), mean=float(add.mean()), se=float(add.std(ddof=1) / math.sqrt(add.size))),
               e256_reference={m: (float(np.mean(list(old[m].values()))),) for m in old}, summary=S, runs=runs, verdict=v, wall_s=time.time() - t0)
    print(json.dumps(v), json.dumps(out["additivity"]), flush=True)
    json.dump(out, open(os.path.join(ROOT, "DATA", "E274_wall_mode_repair.json"), "w"), indent=1)
