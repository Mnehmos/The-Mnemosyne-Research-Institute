"""
CLAUDE-DNUM E233–E234 — environmental selection in two spatial dimensions; curvature vs pressure (VO18 P1; H35-2, H35-3).
Model: 2+1 classical field, V = (lam/4)(s² - v²)²(1 + eta tanh³(s/v)), lam = 0.05, v² = 20 (E188 units); exactly degenerate vacua;
s > 0 heavier for eta > 0. Lattice dx = 0.5, periodic, dt = 0.1. Langevin bath (thermal radiation on both sides):
  s_tt = ∇²s - V'(s) - γ s_t + √(2γT) ξ/dx  (γ = 0.1; ξ white per site).
Thermodynamic inputs computed (not fitted) BEFORE the runs:
  ΔP_lat(η, T) = (T/2) ∫_BZ d²k/(2π)² ln[(m_H² + ω_lat²)/(m_L² + ω_lat²)]  (classical lattice free-energy difference per area;
      log-UV dependent: 0.084 T at dx = 0.5 vs 0.116 T at dx = 0.25 for η = 0.3 — the CLASSICAL 2D pressure is cutoff dependent),
  σ_lat(η) = energy of the relaxed 1D lattice kink (dx = 0.5).
Predictions: planar wall drift u = ΔP/(γσ) toward the heavier vacuum; disc of LIGHT vacuum grows iff R > R_c = σ/ΔP (2D curvature
pressure σ/R); disc of HEAVY vacuum always shrinks.
PRE-REGISTERED:
 E233a  planar walls (kink + antikink, periodic; Lx = 128, Ly = 32), η ∈ {0.3, 0.6}, T ∈ {1, 2.5}, 4 seeds x ±η (mirrored):
        light-area growth gives u toward heavy with |u_meas/u_pred - 1| < 0.3 for every (η, T).
 E233b  2D quench (E223 DEG protocol, τ_Q = 32, 512² at dx = 0.5, Neumann-free periodic box, no bath), η = 0.3, 4 seeds x ±η:
        lighter fraction at t_f' + 300 > 0.5 + 2 SE (pair SE); SYM (η = 0) |f(s>0) - 0.5| < 2 SE + 0.03.
 E234a  critical radius (η = 0.6, T = 2.5, 512² at dx = 0.5): light disc with R = 2R_c grows (area(400) > area(0)) in every seed;
        light disc with R = 0.5 R_c shrinks; heavy disc with R = 2R_c shrinks. (H35-2 'curvature prevents macroscopic selection' is
        FALSIFIED in this model if the 2R_c light disc grows.)
 E234b  REPORTED: light disc R = R_c (marginal), radii vs time; 3D analytic atlas (quantum free-field ΔP from E230 with σ = M_k):
        R_c(T) = 2σ/ΔP(T); fate table (expand / shrink) for heavy and light domains vs R, T, Δm.
Output: DATA/E233_234_2d_selection.json
"""
import json, os, math, sys
import numpy as np
from multiprocessing import Pool
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
LAM, VEV = 0.05, math.sqrt(20.0); DX, DT, GAM = 0.5, 0.1, 0.1
th1 = math.tanh(1.0)**3
def masses(eta): return 2 * LAM * VEV**2 * (1 - eta * th1), 2 * LAM * VEV**2 * (1 + eta * th1)
def dV(s, eta, b2=VEV**2):
    th = np.tanh(s / VEV); q = s * s - b2
    return LAM * s * q * (1 + eta * th**3) + (LAM / 4) * q * q * eta * 3 * th**2 * (1 - th * th) / VEV
def lap2(s): return (np.roll(s, 1, 0) + np.roll(s, -1, 0) + np.roll(s, 1, 1) + np.roll(s, -1, 1) - 4 * s) / DX**2
def dP_over_T(eta, n=512):
    mL2, mH2 = masses(eta); k = 2 * np.pi * np.fft.fftfreq(n, d=DX); KX, KY = np.meshgrid(k, k)
    l = (4 / DX**2) * (np.sin(KX * DX / 2)**2 + np.sin(KY * DX / 2)**2)
    return float(0.5 * np.mean(np.log((mH2 + l) / (mL2 + l))) / DX**2)
def sigma_lat(eta):
    x = np.arange(-60, 60, DX); s = VEV * np.tanh(x * math.sqrt(LAM / 2) * VEV)
    for _ in range(40000):
        l = np.zeros_like(s); l[1:-1] = (s[2:] - 2 * s[1:-1] + s[:-2]) / DX**2
        g = l - dV(s, eta); g[0] = g[-1] = 0; s += 0.1 * DX**2 * g
    V = LAM / 4 * (s * s - VEV**2)**2 * (1 + eta * np.tanh(s / VEV)**3)
    return float(np.sum(0.5 * (np.diff(s) / DX)**2) * DX + np.sum(V) * DX)


def langevin(s, eta, T, tmax, rng, rec_every, meas):
    v = np.zeros_like(s); a = lap2(s) - dV(s, eta); amp = math.sqrt(2 * GAM * T * DT) / DX; t = 0.0; out = [(0.0, meas(s))]
    nxt = rec_every
    while t < tmax - 1e-9:
        v += 0.5 * DT * a; s += DT * v; a = lap2(s) - dV(s, eta)
        v += 0.5 * DT * a; v = v * math.exp(-GAM * DT) + math.sqrt(1 - math.exp(-2 * GAM * DT)) * math.sqrt(T) * rng.normal(size=s.shape) / DX
        t += DT
        if t >= nxt - 1e-9: out.append((round(t, 3), meas(s))); nxt += rec_every
    return out
# NOTE (written before runs): velocity update uses the exact Ornstein–Uhlenbeck step (variance T/dx² per site = equipartition),
# equivalent to γ, T above; 'amp' kept unused for transparency.


def planar(args):
    eta, T, seed = args; rng = np.random.default_rng(seed)
    nx, ny = int(128 / DX), int(32 / DX); x = (np.arange(nx) - nx / 2) * DX
    kink = lambda xx: VEV * np.tanh(xx * math.sqrt(LAM / 2) * VEV)
    prof = -kink(x + 32) * kink(x - 32) / VEV          # heavy (s>0 for eta>0) in |x| < 32, light outside
    s = np.tile(prof[:, None], (1, ny)).astype(float)
    heavy = (lambda s: float(np.mean(s > 0))) if eta > 0 else (lambda s: float(np.mean(s < 0)))
    if eta < 0: s = -s
    rec = langevin(s, eta, T, 300.0, rng, 10.0, heavy)
    tt = np.array([r[0] for r in rec]); f = np.array([r[1] for r in rec]); sel = tt >= 50
    slope = np.polyfit(tt[sel], f[sel], 1)[0]           # d(heavy fraction)/dt
    return dict(eta=eta, T=T, seed=seed, rec=rec, u=float(-slope * 128 / 2))


def disc(args):
    kind, Rf, seed, Rc, eta, T = args; rng = np.random.default_rng(seed)
    n = 512; x = (np.arange(n) - n / 2) * DX; X, Y = np.meshgrid(x, x, indexing="ij"); r = np.sqrt(X * X + Y * Y)
    R = Rf * Rc; inside = VEV * np.tanh((R - r) * math.sqrt(LAM / 2) * VEV)    # + inside
    s = inside if kind == "heavy" else -inside        # eta > 0: s > 0 heavy; light disc = s < 0 inside
    meas = (lambda s: float(np.sum(s > 0)) * DX * DX) if kind == "heavy" else (lambda s: float(np.sum(s < 0)) * DX * DX)
    rec = langevin(s, eta, T, 400.0, rng, 20.0, meas)
    return dict(kind=kind, Rf=Rf, R0=R, seed=seed, rec=rec, A0=rec[0][1], A400=rec[-1][1],
                R_eff=[(t, math.sqrt(max(A, 0) / math.pi)) for t, A in rec])


def quench(args):
    eta, seed = args; rng = np.random.default_rng(seed); n = 512
    s = 1e-6 * rng.normal(size=(n, n)); v = 1e-6 * rng.normal(size=(n, n))
    TAU, TC = 32.0, 20.0
    b2f = lambda t: VEV**2 * (1 - math.exp(min(max(-(t - TC) / TAU, -30.0), 4.0)))
    t = 0.0; a = lap2(s) - dV(s, eta, b2f(t)); tf = None; rec = []
    dt = 0.1
    while True:
        v += 0.5 * dt * a; s += dt * v; t += dt; a = lap2(s) - dV(s, eta, b2f(t)); v += 0.5 * dt * a
        if tf is None and t > TC and np.mean(s * s) >= b2f(t) / 2: tf = t; nxt = tf
        if tf is not None and t >= nxt - 1e-9:
            light = float(np.mean(s < 0)) if eta >= 0 else float(np.mean(s > 0))
            rec.append((round(t - tf, 2), light, float(np.mean(s > 0)))); nxt += 20.0
            if t >= tf + 300 - 1e-9: break
    return dict(eta=eta, seed=seed, rec=rec)


if __name__ == "__main__":
    pre = {}
    for eta in (0.3, 0.6):
        pre[eta] = dict(dP_over_T=dP_over_T(eta), sigma=sigma_lat(eta))
    print("pre", pre, flush=True)
    out = dict(experiment="E233_234", dx=DX, dt=DT, gamma=GAM, pre={str(k): v for k, v in pre.items()})
    with Pool(4) as p:
        P = p.map(planar, [(sg * eta, T, 100 + sd) for eta in (0.3, 0.6) for T in (1.0, 2.5) for sd in range(4) for sg in (1, -1)], chunksize=1)
        eta, T = 0.6, 2.5; Rc = pre[0.6]["sigma"] / (pre[0.6]["dP_over_T"] * T)
        D = p.map(disc, [(k, Rf, 200 + sd, Rc, eta, T) for (k, Rf) in (("light", 2.0), ("light", 0.5), ("heavy", 2.0), ("light", 1.0)) for sd in range(3)], chunksize=1)
        Q = p.map(quench, [(sg * e, 300 + sd) for e in (0.3, 0.0) for sd in range(4) for sg in ((1, -1) if e else (1,))], chunksize=1)
    pl = []
    for eta in (0.3, 0.6):
        for T in (1.0, 2.5):
            us = [r["u"] for r in P if abs(abs(r["eta"]) - eta) < 1e-9 and r["T"] == T]
            up = pre[eta]["dP_over_T"] * T / (GAM * pre[eta]["sigma"])
            pl.append(dict(eta=eta, T=T, u_mean=float(np.mean(us)), u_se=float(np.std(us, ddof=1) / math.sqrt(len(us))), u_pred=up, ratio=float(np.mean(us) / up)))
    out["planar"] = pl; out["planar_runs"] = P
    out["Rc"] = Rc; out["discs"] = D
    qs = {}
    for e in (0.3, 0.0):
        R = [r for r in Q if abs(abs(r["eta"]) - e) < 1e-9]
        if e:
            pm = [np.mean([r["rec"][-1][1] for r in R if r["seed"] == sd]) for sd in range(300, 304)]
        else:
            pm = [r["rec"][-1][2] for r in R]
        qs[str(e)] = dict(mean=float(np.mean(pm)), se=float(np.std(pm, ddof=1) / math.sqrt(len(pm))),
                          traj=[(z[0], float(np.mean([r["rec"][i][1] for r in R]))) for i, z in enumerate(R[0]["rec"]) if all(len(r["rec"]) > i for r in R)])
    out["quench"] = qs; out["quench_runs"] = Q
    v = {}
    v["E233a"] = bool(all(abs(r["ratio"] - 1) < 0.3 for r in pl))
    v["E233b"] = bool(qs["0.3"]["mean"] > 0.5 + 2 * qs["0.3"]["se"] and abs(qs["0.0"]["mean"] - 0.5) < 2 * qs["0.0"]["se"] + 0.03)
    g = lambda k, Rf: [d for d in D if d["kind"] == k and d["Rf"] == Rf]
    v["E234a"] = bool(all(d["A400"] > d["A0"] for d in g("light", 2.0)) and all(d["A400"] < d["A0"] for d in g("light", 0.5))
                      and all(d["A400"] < d["A0"] for d in g("heavy", 2.0)))
    v["E234a_H35_2_falsified_here"] = bool(all(d["A400"] > d["A0"] for d in g("light", 2.0)))
    v["E234b_reported"] = True
    out["verdict"] = v; print(json.dumps(pl), Rc, json.dumps({k: (x["mean"], x["se"]) for k, x in qs.items()}), json.dumps(v), flush=True)
    for d in D: print(d["kind"], d["Rf"], d["A0"], d["A400"])
    json.dump(out, open(os.path.join(ROOT, "DATA", "E233_234_2d_selection.json"), "w"), indent=1)
