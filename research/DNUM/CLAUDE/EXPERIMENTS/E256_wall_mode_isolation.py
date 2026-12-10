"""
CLAUDE-DNUM E256 — independent wall-excitation isolation (CP37; registered in CLAUDE/VALIDATION/CP37_preregistration.md, commit
c64bde0, before this run). Extends E247 (REKINK). Model/seeds identical to E232/E247.
Every DT_R = 2.0 (E247-calibrated) for each wall isolated by > 16: ideal boosted kink K_u at the measured zero crossing and
ratio-estimated velocity (E247); δs = s − K_u, δv = v − K̇_u in |x − x_w| < 8 (weight c: 1 inside 6, cos² taper to 8).
Least-squares projection of δs and δv (over |x − x_w| < 8) onto span{ψ0 ∝ K', ψ_s} (ψ_s = lattice shape mode of the static kink at
the current b, mirrored for antikinks). Interventions (all with the E232 bulk sink unless stated):
  C  remove continuum: δ → (ψ0, ψ_s components)          D  remove shape mode: δ → δ − (ψ_s component)
  E  remove both: δ → ψ0 component                          F  sham: s → K_u + δ (decompose/recompose, nothing removed)
  D0 shape-mode removal WITHOUT bulk sink.  A = E232 RICH, B = E232 SINK (reused; E232b reproducibility).
 E256a calibration: isolated u = 0.1 wall, t = 200: |Δu/u| < 2 % for C, D, E, F; excited wall (A = 1): D, E leave < 5 % of the
       shape-mode amplitude after one application; F changes s, v by < 1e-10.
 E256b |Δf_F − Δf_B| < 2 SE + 0.05.   E256c shape mode necessary iff Δf_D < 0.10; sufficient iff Δf_C > 0.20.
 E256d REPORTED: energy and momentum removed per intervention class; D0.
Output: DATA/E256_wall_mode_isolation.json
"""
import json, os, math, sys
import numpy as np
from multiprocessing import Pool
from scipy.linalg import eigh_tridiagonal
sys.path.insert(0, os.path.dirname(__file__))
from E188_vacuum_transitions import lap, count_kinks, LAM, VEV
from E232_radiation_only_removal import sink, dV_deg, TAU, TC, ETA0, at, kink_profile
from E247_rekink_ensemble import profile_table
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
W_R, W_T, ISO, DT_R = 6.0, 2.0, 16.0, 2.0
_cache = {}


def modes(eta, b):
    key = (round(eta, 3), round(b, 2))
    if key in _cache: return _cache[key]
    xs, ps = profile_table(eta, b); z = np.arange(-20, 20 + 0.05, 0.1); K = np.interp(z, xs, ps, left=-b, right=b); h = 1e-4
    Vpp = (dV_deg(K + h, b * b, eta) - dV_deg(K - h, b * b, eta)) / (2 * h)
    w, U = eigh_tridiagonal(2 / 0.01 + Vpp, -np.ones(z.size - 1) / 0.01, select="i", select_range=(0, 1))
    psi = U[:, 1] / math.sqrt(np.sum(U[:, 1]**2) * 0.1)
    _cache[key] = (z, psi, float(w[1])); return _cache[key]


def energy_momentum(s, v, eta, b2, dx):
    sx = np.gradient(s, dx); th = np.tanh(s / VEV)
    E = float(np.sum(0.5 * v * v + 0.5 * sx * sx + (LAM / 4) * (s * s - b2)**2 * (1 + eta * th**3)) * dx)
    return E, float(-np.sum(v * sx) * dx)


def intervene(s, v, eta, b, dx, x, mode):
    xs, ps = profile_table(eta, b); prof = lambda z: np.interp(z, xs, ps, left=-b, right=b)
    zm, psm, _ = modes(eta, b)
    i = np.nonzero(np.sign(s[1:]) * np.sign(s[:-1]) < 0)[0]
    if i.size == 0: return s, v, 0, []
    x0 = x[i] - s[i] * dx / (s[i + 1] - s[i]); rising = s[i + 1] > s[i]
    gaps = np.diff(x0); near = np.full(x0.size, 1e9); near[:-1] = np.minimum(near[:-1], gaps); near[1:] = np.minimum(near[1:], gaps)
    sx = np.gradient(s, dx); hw = int((W_R + W_T) / dx) + 2; n = 0; amps = []
    for k in range(x0.size):
        if near[k] <= ISO: continue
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
        amps.append(float(math.hypot(cs[1], cv[1] / 1.2187)))
        if mode == "C": ns, nv = cs[0] * p0 + cs[1] * pS, cv[0] * p0 + cv[1] * pS
        elif mode in ("D", "D0"): ns, nv = ds - cs[1] * pS, dv - cv[1] * pS
        elif mode == "E": ns, nv = cs[0] * p0, cv[0] * p0
        elif mode == "F": ns, nv = ds, dv
        else: raise ValueError(mode)
        if mode == "F":
            s[lo:hi] = (1 - c) * s[lo:hi] + c * (sid + ns); v[lo:hi] = (1 - c) * v[lo:hi] + c * (vid + nv)
        else:
            s[lo:hi] = s[lo:hi] - c * (ds - ns); v[lo:hi] = v[lo:hi] - c * (dv - nv)
        n += 1
    return s, v, n, amps


def run(args):
    mode, seed, sgn = args
    Lx, dx, cfl = 2000.0, 0.1, 0.25
    rng = np.random.default_rng(seed); x = np.arange(-Lx / 2, Lx / 2 + dx / 2, dx); dt = cfl * dx
    s = 1e-6 * rng.normal(size=x.size); v = 1e-6 * rng.normal(size=x.size)
    b2f = lambda t: VEV**2 * (1 - math.exp(min(max(-(t - TC) / TAU, -30.0), 4.0)))
    eta = sgn * ETA0; acc = lambda s, t: lap(s, dx) - dV_deg(s, b2f(t), eta)
    t = 0.0; a = acc(s, t); tf = None; rec = []; nxt = None; nsink = None; nrek = None
    dE_int = dP_int = dE_sink = dP_sink = 0.0; nint = 0; amp_hist = []
    while True:
        v += 0.5 * dt * a; s += dt * v; t += dt; a = acc(s, t); v += 0.5 * dt * a
        if tf is None and t > TC and np.mean(s * s) >= b2f(t) / 2:
            tf = t; nxt = tf
        if tf is not None:
            if t >= tf + 30 and (nsink is None or t >= nsink):
                b = math.sqrt(b2f(t))
                if nrek is None or t >= nrek:
                    E0, P0 = energy_momentum(s, v, eta, b * b, dx)
                    s, v, nn, amps = intervene(s, v, eta, b, dx, x, mode); nint += nn; amp_hist += amps
                    E1, P1 = energy_momentum(s, v, eta, b * b, dx); dE_int += E0 - E1; dP_int += P0 - P1
                    nrek = (nrek or t) + DT_R
                if mode != "D0":
                    E0, P0 = energy_momentum(s, v, eta, b * b, dx); s, v, _ = sink(s, v, b, dx)
                    E1, P1 = energy_momentum(s, v, eta, b * b, dx); dE_sink += E0 - E1; dP_sink += P0 - P1
                a = acc(s, t); nsink = (nsink or t) + 0.5
            if t >= nxt:
                light = float(np.mean(s < 0)) if sgn > 0 else float(np.mean(s > 0))
                rec.append((round(t - tf, 3), count_kinks(s, dx), light, dE_int, dP_int * sgn, dE_sink, dP_sink * sgn,
                            float(np.mean(amp_hist)) if amp_hist else 0.0)); amp_hist = []; nxt += 10.0
            if t >= tf + 400.5: break
    return dict(mode=mode, seed=seed, sgn=sgn, rec=rec, n_interventions=nint)


def calibration():
    Lx, dx, dt = 400.0, 0.1, 0.025; x = np.arange(-Lx / 2, Lx / 2 + dx / 2, dx); eta = ETA0; h = 1e-3; out = {}
    acc = lambda s: lap(s, dx) - dV_deg(s, VEV**2, eta)
    def wallpos(s):
        i = np.nonzero(np.sign(s[1:]) != np.sign(s[:-1]))[0]; j = i[np.argmin(np.abs(x[i]))]; return x[j] - s[j] * dx / (s[j + 1] - s[j])
    for mode in ("C", "D", "E", "F"):
        u = 0.1; g = 1 / math.sqrt(1 - u * u)
        s = kink_profile(g * x, eta); v = -u * g * (kink_profile(g * x + h, eta) - kink_profile(g * x - h, eta)) / (2 * h)
        a = acc(s); t = 0.0; ns = 0.5; nr = DT_R; pos = []
        while t < 200:
            v += 0.5 * dt * a; s += dt * v; t += dt; a = acc(s); v += 0.5 * dt * a
            if t >= nr - 1e-9: s, v, _, _ = intervene(s, v, eta, VEV, dx, x, mode); a = acc(s); nr += DT_R
            if t >= ns - 1e-9: s, v, _ = sink(s, v, VEV, dx); a = acc(s); ns += 0.5
            if abs(t - round(t)) < dt / 2: pos.append((round(t), wallpos(s)))
        pos = np.array(pos); um = np.polyfit(pos[20:, 0], pos[20:, 1], 1)[0]
        out[mode] = dict(u_measured=float(um), rel=float(abs(um - u) / u))
    # shape-mode removal efficiency and sham exactness on an excited static wall
    z, psi, w2 = modes(eta, VEV); s0 = kink_profile(x, eta) + 1.0 * np.interp(x, z, psi / np.max(np.abs(psi)), left=0, right=0)
    v0 = np.zeros_like(x)
    _, _, _, a_before = intervene(s0.copy(), v0.copy(), eta, VEV, dx, x, "F")
    for mode in ("D", "E"):
        s1, v1, _, _ = intervene(s0.copy(), v0.copy(), eta, VEV, dx, x, mode); _, _, _, a_after = intervene(s1.copy(), v1.copy(), eta, VEV, dx, x, "F")
        out[mode]["shape_residual_fraction"] = float(a_after[0] / a_before[0])
    sF, vF, _, _ = intervene(s0.copy(), v0.copy(), eta, VEV, dx, x, "F")
    out["F"]["max_change"] = float(max(np.max(np.abs(sF - s0)), np.max(np.abs(vF - v0))))
    out["omega_shape"] = math.sqrt(w2)
    return out


if __name__ == "__main__":
    cal = calibration(); print("cal", json.dumps(cal), flush=True)
    ok_cal = all(cal[m]["rel"] < 0.02 for m in "CDEF") and cal["D"]["shape_residual_fraction"] < 0.05 and cal["E"]["shape_residual_fraction"] < 0.05 and cal["F"]["max_change"] < 1e-10
    if "--calibrate-only" in sys.argv: sys.exit(0)
    jobs = [(m, 5000 + sd, sg) for m in ("F", "D", "C", "E", "D0") for sd in range(8) for sg in (+1, -1)]
    with Pool(4) as p:
        runs = p.map(run, jobs, chunksize=1)
    e232 = json.load(open(os.path.join(ROOT, "DATA", "E232_radiation_only_removal.json")))
    def stat(R, k, dtt):
        pm = np.array([np.mean([at(r["rec"], dtt)[k] for r in R if r["seed"] == sd]) for sd in sorted({r["seed"] for r in R})])
        return float(pm.mean()), float(pm.std(ddof=1) / math.sqrt(len(pm)))
    def dstat(R):
        pm = np.array([np.mean([at(r["rec"], 400)[2] - at(r["rec"], 30)[2] for r in R if r["seed"] == sd]) for sd in sorted({r["seed"] for r in R})])
        return float(pm.mean()), float(pm.std(ddof=1) / math.sqrt(len(pm)))
    S = {}
    for m in ("F", "D", "C", "E", "D0"):
        R = [r for r in runs if r["mode"] == m]
        S[m] = dict(delta=dstat(R), fL30=stat(R, 2, 30), fL400=stat(R, 2, 400), kinks30=stat(R, 1, 30), kinks400=stat(R, 1, 400),
                    E_removed_int=stat(R, 3, 400), P_removed_int_signed=stat(R, 4, 400), E_removed_sink=stat(R, 5, 400),
                    P_removed_sink_signed=stat(R, 6, 400), traj=[(z[0], float(np.mean([at(r["rec"], z[0])[2] for r in R]))) for z in R[0]["rec"]])
        print(m, S[m]["delta"], S[m]["kinks400"], flush=True)
    RB = [r for r in e232["runs"] if r["variant"] == "SINK"]; RA = [r for r in e232["runs"] if r["variant"] == "RICH"]
    S["B_E232"] = dict(delta=dstat(RB)); S["A_E232"] = dict(delta=dstat(RA))
    dB = S["B_E232"]["delta"]; dF = S["F"]["delta"]
    v = dict(E256a=bool(ok_cal), E256b=bool(abs(dF[0] - dB[0]) < 2 * math.hypot(dF[1], dB[1]) + 0.05),
             E256c_shape_necessary=bool(S["D"]["delta"][0] < 0.10), E256c_shape_sufficient=bool(S["C"]["delta"][0] > 0.20),
             E256c_E_removes=bool(S["E"]["delta"][0] < 0.10), E256d_reported=True)
    out = dict(experiment="E256", calibration=cal, summary=S, runs=runs, verdict=v)
    print(json.dumps(v), flush=True)
    json.dump(out, open(os.path.join(ROOT, "DATA", "E256_wall_mode_isolation.json"), "w"), indent=1)
