"""
CLAUDE-DNUM E232 — radiation-only removal (VO18 P1; resolves OQ-142 / tests H34-1 = H35-1).
Problem with E223 DAMP: uniform damping g s_t also damps wall translation, so the frozen composition could come from arrested
coarsening rather than missing radiation.
Design: a BULK SINK. Every Δt_s = 0.5, with walls located as sign changes of the Gaussian-smoothed field (count_kinks smoothing,
2.0), set in the bulk of each domain  s -> s_vac + χ (s - s_vac),  π -> χ π,  with s_vac = sign(s)·b(t) (exact minimum of DEG),
χ = 1 within w = 6 of a wall, cos² taper to 0 over [6, 10], 0 beyond. Fields near walls (core, bound modes, wall momentum) are
untouched; radiation that propagates into a domain interior is removed. Starts at t_f' + 30 (as DAMP).
Model and seeds IDENTICAL to E223 DEG (seeds 5000–5007, ±eta, L = 2000, dx = 0.1, tau_Q = 32).
Variants: RICH (= E223 DEG, rerun), SINK, DAMP (= E223 DAMP, rerun).
PRE-REGISTERED (written before any E232 run):
 E232a  calibration, final potential (b = v): an isolated kink boosted to u = 0.1 keeps u within 2 % over t = 200 with the sink
        active, while a radiation packet (A = 0.3, ω² = 2 m_H², σ = 10) launched 60 away loses > 99 % of its energy once in the bulk.
 E232b  RICH reproduces E223 DEG f_L(t_f'+400) to 1e-9 (same code path, same seeds) — reproducibility.
 E232c  SINK still coarsens: kinks(t_f'+400) < 0.8 kinks(t_f'+30) (otherwise the test is confounded like DAMP).
 E232d  DECISIVE (H35-1): radiation drives selection ⇒ SINK freezes: |f_L(400) - f_L(30)| < 2 SE + 0.05. H35-1 is FALSIFIED for
        this model if instead f_L(400) - f_L(30) > 0.10 with coarsening (E232c T).
 E232e  Direction under SINK (prediction from tail forces: kink–antikink attraction across a domain ∝ e^{-m d}, stronger for the
        LIGHTER mass, so radiation-free coarsening should erase LIGHT domains first): f_L(400) < f_L(30).
 E232f  REPORTED: trajectories, kink counts, energy removed by the sink, DAMP rerun.
SE: over the 8 pair means (E223 post hoc convention).
Output: DATA/E232_radiation_only_removal.json
"""
import json, os, math, sys
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(__file__))
from E188_vacuum_transitions import lap, count_kinks, LAM, VEV
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
TAU, TC, ETA0 = 32.0, 20.0, 0.3
W_IN, W_TAP = 6.0, 4.0


def chi_field(s, dx, smooth=2.0):
    k = int(round(3 * smooth / dx)); g = np.exp(-0.5 * (np.arange(-k, k + 1) * dx / smooth)**2); g /= g.sum()
    ss = np.convolve(np.pad(s, k, mode="edge"), g, mode="same")[k:-k]
    sg = np.sign(ss); idx = np.nonzero(sg[1:] * sg[:-1] < 0)[0]
    n = s.size
    if idx.size == 0:
        d = np.full(n, 1e9)
    else:
        pos = idx + 0.5; xi = np.arange(n); j = np.searchsorted(pos, xi)
        dl = np.where(j > 0, xi - pos[np.maximum(j - 1, 0)], 1e9); dr = np.where(j < pos.size, pos[np.minimum(j, pos.size - 1)] - xi, 1e9)
        d = np.minimum(np.abs(dl), np.abs(dr)) * dx
    chi = np.where(d < W_IN, 1.0, np.where(d < W_IN + W_TAP, np.cos(0.5 * math.pi * (d - W_IN) / W_TAP)**2, 0.0))
    return chi, np.where(ss >= 0, 1.0, -1.0)


def sink(s, v, b, dx):
    chi, sg = chi_field(s, dx); sv = sg * b
    e0 = float(np.sum(0.5 * v * v) * dx)
    s_new = sv + chi * (s - sv); v_new = chi * v
    return s_new, v_new, e0 - float(np.sum(0.5 * v_new * v_new) * dx)


def dV_deg(s, b2, eta):
    th = np.tanh(s / VEV); q = s * s - b2
    return LAM * s * q * (1 + eta * th**3) + (LAM / 4) * q * q * eta * 3 * th**2 * (1 - th * th) / VEV


def run(args):
    variant, seed, sgn = args
    Lx, dx, cfl = 2000.0, 0.1, 0.25
    rng = np.random.default_rng(seed); x = np.arange(-Lx / 2, Lx / 2 + dx / 2, dx); dt = cfl * dx
    s = 1e-6 * rng.normal(size=x.size); v = 1e-6 * rng.normal(size=x.size)
    b2f = lambda t: VEV**2 * (1 - math.exp(min(max(-(t - TC) / TAU, -30.0), 4.0)))
    eta = sgn * ETA0; g = 0.0
    acc = lambda s, t: lap(s, dx) - dV_deg(s, b2f(t), eta)
    t = 0.0; a = acc(s, t); tf = None; rec = []; nxt = None; nsink = None; removed = 0.0
    while True:
        v += 0.5 * dt * a; v *= (1 - 0.5 * g * dt); s += dt * v; t += dt; a = acc(s, t); v += 0.5 * dt * a; v *= (1 - 0.5 * g * dt)
        if tf is None and t > TC and np.mean(s * s) >= b2f(t) / 2:
            tf = t; nxt = tf
        if tf is not None:
            if variant == "DAMP" and g == 0.0 and t >= tf + 30: g = 0.5
            if variant == "SINK" and t >= tf + 30 and (nsink is None or t >= nsink):
                s, v, de = sink(s, v, math.sqrt(b2f(t)), dx); removed += de; a = acc(s, t); nsink = (nsink or t) + 0.5
            if t >= nxt:
                light = float(np.mean(s < 0)) if sgn > 0 else float(np.mean(s > 0))
                rec.append((round(t - tf, 3), count_kinks(s, dx), light, float(np.mean(s > 0)), removed)); nxt += 10.0
            if t >= tf + 400.5: break
    return dict(variant=variant, seed=seed, sgn=sgn, tf_minus_tc=tf - TC, rec=rec)


def kink_profile(x, eta, b=VEV):
    y = np.linspace(-30, 30, 600001); th = np.tanh(y)
    dxdy = 1 / (b * math.sqrt(LAM / 2) * np.sqrt(1 + eta * np.tanh(b * th / VEV)**3))
    xs = np.concatenate([[0], np.cumsum(0.5 * (dxdy[1:] + dxdy[:-1]) * np.diff(y))]); xs -= np.interp(0.0, y, xs)
    return np.interp(x, xs, b * th)


def calibration():
    Lx, dx = 400.0, 0.1; dt = 0.025; x = np.arange(-Lx / 2, Lx / 2 + dx / 2, dx); eta = ETA0
    u = 0.1; gam = 1 / math.sqrt(1 - u * u)
    s = kink_profile(gam * x, eta); h = 1e-3
    v = -u * gam * (kink_profile(gam * x + h, eta) - kink_profile(gam * x - h, eta)) / (2 * h)
    # radiation packet on the heavy side (s > 0 for eta > 0), moving away from the wall into the bulk
    mH2 = 2 * LAM * VEV**2 * (1 + eta * math.tanh(1)**3); w = math.sqrt(2 * mH2); k = math.sqrt(w * w - mH2); x0 = 60.0
    env = 0.3 * np.exp(-((x - x0) / 10)**2 / 2); s = s + env * np.cos(k * (x - x0)); v = v + env * w * np.sin(k * (x - x0))
    acc = lambda s: lap(s, dx) - dV_deg(s, VEV**2, eta)
    def rad_energy(s, v):
        m = np.abs(x - 60.0 - 0 * x) < 1e9; reg = x > 30
        sx = np.gradient(s, dx)
        e = 0.5 * v * v + 0.5 * sx * sx + (LAM / 4) * (s * s - VEV**2)**2 * (1 + eta * np.tanh(s / VEV)**3)
        return float(np.sum(e[reg]) * dx)
    E0 = rad_energy(s, v); a = acc(s); t = 0.0; ns = 0.0; pos = []
    def wallpos(s):
        i = np.nonzero(np.sign(s[1:]) != np.sign(s[:-1]))[0]; j = i[np.argmin(np.abs(x[i]))]
        return x[j] - s[j] * dx / (s[j + 1] - s[j])
    while t < 200:
        v += 0.5 * dt * a; s += dt * v; t += dt; a = acc(s); v += 0.5 * dt * a
        if t >= ns:
            s, v, _ = sink(s, v, VEV, dx); a = acc(s); ns += 0.5
        if abs(t - round(t)) < dt / 2: pos.append((round(t), wallpos(s)))
    pos = np.array(pos); um = np.polyfit(pos[20:, 0], pos[20:, 1], 1)[0]
    # packet energy: bulk energy far from the wall at the end (wall at ~ +20; packet initially at 60 moving right)
    reg = np.abs(x - pos[-1, 1]) > 15
    sx = np.gradient(s, dx); e = 0.5 * v * v + 0.5 * sx * sx + (LAM / 4) * (s * s - VEV**2)**2 * (1 + eta * np.tanh(s / VEV)**3)
    Ebulk_end = float(np.sum(e[reg]) * dx)
    # reference without sink: packet energy stays (computed analytically ≈ initial packet energy)
    Epk = float(np.sum((0.5 * (env * w)**2)) * dx)   # time-averaged ~ total packet energy (kinetic+gradient+mass)/... reference scale
    return dict(u_set=u, u_measured=float(um), rel=float(abs(um - u) / u), E_bulk_end=Ebulk_end, E_packet_ref=Epk,
                removed_fraction=float(1 - Ebulk_end / Epk))


def at(rec, dtt): return min(rec, key=lambda z: abs(z[0] - dtt))


if __name__ == "__main__":
    cal = calibration(); print("cal", cal, flush=True)
    jobs = [(vn, 5000 + sd, sg) for vn in ("SINK", "RICH", "DAMP") for sd in range(8) for sg in (+1, -1)]
    with Pool(4) as p:
        runs = p.map(run, jobs, chunksize=1)
    out = dict(experiment="E232", calibration=cal, runs=runs, summary={})
    for vn in ("SINK", "RICH", "DAMP"):
        R = [r for r in runs if r["variant"] == vn]
        def st(k, dtt):
            pm = np.array([np.mean([at(r["rec"], dtt)[k] for r in R if r["seed"] == sd]) for sd in sorted({r["seed"] for r in R})])
            return float(pm.mean()), float(pm.std(ddof=1) / math.sqrt(len(pm)))
        times = [z[0] for z in R[0]["rec"]]
        out["summary"][vn] = dict(fL30=st(2, 30), fL400=st(2, 400), kinks30=st(1, 30), kinks400=st(1, 400), removed400=st(4, 400),
                                  traj=[(tt, st(2, tt)[0], st(1, tt)[0]) for tt in times])
        print(vn, out["summary"][vn]["fL30"], out["summary"][vn]["fL400"], out["summary"][vn]["kinks30"], out["summary"][vn]["kinks400"], flush=True)
    S = out["summary"]; e223 = json.load(open(os.path.join(ROOT, "DATA", "E223_degenerate_selection.json")))["summary"]
    d = S["SINK"]["fL400"][0] - S["SINK"]["fL30"][0]
    v = dict(E232a=bool(cal["rel"] < 0.02 and cal["removed_fraction"] > 0.99),
             E232b=bool(abs(S["RICH"]["fL400"][0] - e223["DEG"]["fL400"][0]) < 1e-9),
             E232c=bool(S["SINK"]["kinks400"][0] < 0.8 * S["SINK"]["kinks30"][0]),
             E232d=bool(abs(d) < 2 * S["SINK"]["fL400"][1] + 0.05),
             E232d_falsified_H35_1=bool(d > 0.10 and S["SINK"]["kinks400"][0] < 0.8 * S["SINK"]["kinks30"][0]),
             E232e=bool(d < 0), E232f_reported=True)
    out["verdict"] = v; print(json.dumps(v))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E232_radiation_only_removal.json"), "w"), indent=1)
