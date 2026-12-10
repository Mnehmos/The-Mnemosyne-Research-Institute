"""
CLAUDE-DNUM E248 — critical domain size in three dimensions (CP36; registered in CLAUDE/VALIDATION/CP36_preregistration.md,
commit b753256, before this run). Model: E233 2+1/3+1 field, V = (λ/4)(s² − v²)²(1 + η tanh³(s/v)), λ = 0.05, v² = 20, η = 0.3.
 E248a  explicit tilt V_ε = V + ε (s/v)/2 (light vacuum s < 0 becomes the true vacuum); ΔV = V_ε(heavy) − V_ε(light) and the
        degenerate-wall tension σ computed exactly; the critical bubble is the static radial saddle s'' + (d−1)/r s' = V_ε'(s),
        s'(0) = 0, s(∞) = heavy vacuum. R_num = radius of the s = midpoint crossing. Solver (fixed before any registered value
        was evaluated, after solve_bvp failed to converge in pilot calls): Coleman-type shooting, core started from the
        regular linearised solution s − s_L = A f(r)/f(r1) (f = sinh(m r)/r in 3D, I0(m r) in 2D) at r1 = max(R_thin − 12, 1e-3),
        bisection on log A until overshoot/undershoot bracket < 1e-13.
        T if |R_num/((d−1)σ/ΔV) − 1| < 0.10 for d = 2 and 3 with R_c ≥ 15.
        (Implementation note, before running: the registered text said 'gradient-flow bisection'; the static saddle is the same
        object and is computed directly with a BVP because gradient flow near R_c ~ 30–60 needs ~10⁶ steps. E248b tests the
        dynamics.)
 E248b  full 3D lattice (96³, dx = 0.5, periodic), stronger tilt with R_num ≈ 8–10 from the same BVP at that tilt: overdamped
        flow s_t = ∇²s − V_ε'; light ball at 1.4 R_num grows, at 0.7 R_num shrinks.
 E248c  thermal 3D slab: planar heavy slab |x| < 32 in a 128 × 16 × 16 box (dx = 0.5), Langevin γ = 0.1 (exact OU step), η = 0.6,
        T = 2.5, 4 seeds × ±η; u_meas from the heavy-volume slope on records with heavy fraction in (0.1, 0.9) (the E233 post hoc
        rule, adopted here in advance); T if |u_meas/u_pred − 1| < 0.3, u_pred = ΔP_lat,3D/(γσ_lat).
 E248d  REPORTED: 3D thermal R_c = 2σ/ΔP for the E233/E248c parameters and the E230 quantum-field atlas values.
Output: DATA/E248_critical_radius_3d.json
"""
import json, os, math, sys
import numpy as np
from multiprocessing import Pool
from scipy.integrate import solve_bvp
from scipy.optimize import minimize_scalar
sys.path.insert(0, os.path.dirname(__file__))
from E233_234_2d_selection import masses, dV, sigma_lat
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
LAM, VEV, ETA = 0.05, math.sqrt(20.0), 0.3


def Vfun(s, eta=ETA): return (LAM / 4) * (s * s - VEV**2)**2 * (1 + eta * np.tanh(s / VEV)**3)
def Veps(s, eps, eta=ETA): return Vfun(s, eta) + eps * s / (2 * VEV)
def dVeps(s, eps, eta=ETA): return dV(s, eta) + eps / (2 * VEV)


def vacua(eps, eta=ETA):
    sl = minimize_scalar(lambda s: Veps(s, eps, eta), bounds=(-2 * VEV, -0.3 * VEV), method="bounded", options=dict(xatol=1e-12)).x
    sh = minimize_scalar(lambda s: Veps(s, eps, eta), bounds=(0.3 * VEV, 2 * VEV), method="bounded", options=dict(xatol=1e-12)).x
    return sl, sh, float(Veps(sh, eps, eta) - Veps(sl, eps, eta))


def sigma_cont(eta=ETA):
    s = np.linspace(-VEV, VEV, 200001); return float(np.trapezoid(np.sqrt(2 * Vfun(s, eta)), s))


def critical_bubble(d, eps, eta=ETA, Rguess=None, rmax=None):
    from scipy.integrate import solve_ivp
    from scipy.special import i0, i1
    sl, sh, dVv = vacua(eps, eta); sig = sigma_cont(eta); R0 = Rguess or (d - 1) * sig / dVv
    h = 1e-4; m = math.sqrt((dVeps(sl + h, eps, eta) - dVeps(sl - h, eps, eta)) / (2 * h))
    for _ in range(5): sl = sl - float(dVeps(sl, eps, eta)) / m**2          # Newton polish of the light vacuum
    r1 = max(R0 - 12.0, 1e-3); rmax = rmax or R0 + 40.0; mid = 0.5 * (sl + sh)
    if d == 3: f, fp = (lambda r: math.sinh(m * r) / r), (lambda r: (m * math.cosh(m * r) * r - math.sinh(m * r)) / r**2)
    else: f, fp = (lambda r: i0(m * r)), (lambda r: m * i1(m * r))
    rhs = lambda r, y: [y[1], dVeps(y[0], eps, eta) - (d - 1) / r * y[1]]
    over = lambda r, y: y[0] - sh; over.terminal = True; over.direction = 1
    turn = lambda r, y: y[1] if y[0] - sl > 1e-6 else 1.0; turn.terminal = True; turn.direction = -1
    def shoot(lA):
        A = math.exp(lA); y0 = [sl + A, A * fp(r1) / f(r1)]
        sol = solve_ivp(rhs, (r1, rmax), y0, events=(over, turn), rtol=1e-11, atol=1e-13, dense_output=True, max_step=0.05)
        return (-1 if sol.t_events[1].size else 1), sol      # turn-back = undershoot (A too large); else too late/overshoot
    lo, hi = -60.0, math.log(sh - sl)
    while hi - lo > 1e-13:
        md = 0.5 * (lo + hi); sg, _ = shoot(md)
        if sg > 0: lo = md
        else: hi = md
    sg, sol = shoot(lo); rr = np.linspace(r1, sol.t[-1], 400001); ss = sol.sol(rr)[0]
    i = np.nonzero((ss[1:] - mid) * (ss[:-1] - mid) < 0)[0]
    Rn = float(rr[i[0]] - (ss[i[0]] - mid) * (rr[1] - rr[0]) / (ss[i[0] + 1] - ss[i[0]])) if i.size else float("nan")
    return dict(d=d, eps=eps, dV=dVv, sigma=sig, R_thin=(d - 1) * sig / dVv, R_num=Rn, success=bool(i.size > 0 and sol.t[-1] > Rn + 5),
                logA=lo, light_vac=float(sl), heavy_vac=float(sh), m_light=m)


def lap3(s, dx):
    return (np.roll(s, 1, 0) + np.roll(s, -1, 0) + np.roll(s, 1, 1) + np.roll(s, -1, 1) + np.roll(s, 1, 2) + np.roll(s, -1, 2) - 6 * s) / dx**2


def ball3d(args):
    Rf, Rnum, eps = args; n, dx = 96, 0.5; x = (np.arange(n) - n / 2) * dx
    X, Y, Z = np.meshgrid(x, x, x, indexing="ij"); r = np.sqrt(X**2 + Y**2 + Z**2)
    sl, sh, _ = vacua(eps); R = Rf * Rnum; k = math.sqrt(LAM / 2) * VEV
    s = 0.5 * (sl + sh) + 0.5 * (sh - sl) * np.tanh(k * (r - R)); dt = 0.03; vol = []
    for it in range(int(150 / dt)):
        s += dt * (lap3(s, dx) - dVeps(s, eps))
        if it % int(10 / dt) == 0: vol.append((round(it * dt, 2), float(np.sum(s < 0.5 * (sl + sh)) * dx**3)))
    vol.append((150.0, float(np.sum(s < 0.5 * (sl + sh)) * dx**3)))
    return dict(Rf=Rf, R0=R, vol=vol, grows=bool(vol[-1][1] > vol[0][1]))


def dP_over_T_3d(eta, dx=0.5, n=128):
    mL2, mH2 = masses(eta); k = 2 * np.pi * np.fft.fftfreq(n, d=dx); KX, KY, KZ = np.meshgrid(k, k, k, indexing="ij")
    l = (4 / dx**2) * (np.sin(KX * dx / 2)**2 + np.sin(KY * dx / 2)**2 + np.sin(KZ * dx / 2)**2)
    return float(0.5 * np.mean(np.log((mH2 + l) / (mL2 + l))) / dx**3)


def slab(args):
    eta, T, seed = args; rng = np.random.default_rng(seed); dx, dt, gam = 0.5, 0.1, 0.1
    nx, ny = int(128 / dx), int(16 / dx); x = (np.arange(nx) - nx / 2) * dx
    kink = lambda xx: VEV * np.tanh(xx * math.sqrt(LAM / 2) * VEV)
    prof = -kink(x + 32) * kink(x - 32) / VEV
    s = np.ascontiguousarray(np.broadcast_to(prof[:, None, None], (nx, ny, ny))).astype(float)
    if eta < 0: s = -s
    heavy = (lambda s: float(np.mean(s > 0))) if eta > 0 else (lambda s: float(np.mean(s < 0)))
    v = np.zeros_like(s); a = lap3(s, dx) - dV(s, eta); t = 0.0; rec = [(0.0, heavy(s))]; c1 = math.exp(-gam * dt)
    c2 = math.sqrt(1 - c1 * c1) * math.sqrt(T) / dx**1.5
    while t < 300 - 1e-9:
        v += 0.5 * dt * a; s += dt * v; a = lap3(s, dx) - dV(s, eta); v += 0.5 * dt * a
        v = v * c1 + c2 * rng.standard_normal(size=s.shape); t += dt
        if abs(t / 5 - round(t / 5)) < 1e-6: rec.append((round(t, 2), heavy(s)))
    tt = np.array([q[0] for q in rec]); f = np.array([q[1] for q in rec]); sel = (f > 0.1) & (f < 0.9) & (tt >= 20)
    slope = np.polyfit(tt[sel], f[sel], 1)[0] if sel.sum() >= 4 else float("nan")
    return dict(eta=eta, T=T, seed=seed, rec=rec, u=float(-slope * 128 / 2), n_fit=int(sel.sum()))


if __name__ == "__main__":
    out = dict(experiment="E248"); v = {}
    sig = sigma_cont(ETA)
    # E248a: choose eps so that R_thin(3D) ~ 40 and ~ 60; same eps for d = 2
    rows = []
    for target3 in (40.0, 60.0):
        eps = minimize_scalar(lambda e: (2 * sig / vacua(e)[2] - target3)**2, bounds=(1e-3, 3.0), method="bounded").x
        for d in (2, 3):
            rows.append(critical_bubble(d, eps)); print(rows[-1], flush=True)
    v["E248a"] = bool(all(r["success"] and r["R_thin"] >= 15 and abs(r["R_num"] / r["R_thin"] - 1) < 0.10 for r in rows))
    out["E248a"] = rows
    # E248b: stronger tilt, R_num ~ 9 in 3D
    eps_b = minimize_scalar(lambda e: (critical_bubble(3, e)["R_num"] - 9.0)**2 if True else 0, bounds=(0.5, 6.0), method="bounded",
                            options=dict(xatol=1e-3)).x
    cb = critical_bubble(3, eps_b); print("E248b bubble", cb, flush=True)
    with Pool(2) as p:
        balls = p.map(ball3d, [(1.4, cb["R_num"], eps_b), (0.7, cb["R_num"], eps_b)])
    v["E248b"] = bool(balls[0]["grows"] and not balls[1]["grows"])
    out["E248b"] = dict(bubble=cb, balls=balls); print("balls", [(b["Rf"], b["vol"][0][1], b["vol"][-1][1]) for b in balls], flush=True)
    # E248c thermal slab
    eta_c, T_c = 0.6, 2.5; sl = sigma_lat(eta_c); dpt = dP_over_T_3d(eta_c); upred = dpt * T_c / (0.1 * sl)
    with Pool(4) as p:
        runs = p.map(slab, [(sg * eta_c, T_c, 7000 + k) for k in range(4) for sg in (1, -1)])
    us = np.array([r["u"] for r in runs]); um = float(np.nanmean(us)); se = float(np.nanstd(us, ddof=1) / math.sqrt(np.sum(~np.isnan(us))))
    v["E248c"] = bool(abs(um / upred - 1) < 0.3)
    out["E248c"] = dict(sigma_lat=sl, dP_over_T_3d=dpt, u_pred=upred, u_meas=um, se=se, ratio=um / upred, runs=runs)
    print("E248c", sl, dpt, upred, um, se, flush=True)
    # E248d
    out["E248d"] = dict(Rc_3d_thermal_lattice=2 * sl / (dpt * T_c), Rc_2d_E234=44.6,
                        note="3D thermal R_c = 2σ/ΔP_lat,3D at η = 0.6, T = 2.5, dx = 0.5 (classical lattice pressure; cutoff dependent)")
    out["verdict"] = v; print(json.dumps(v))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E248_critical_radius_3d.json"), "w"), indent=1, default=float)
