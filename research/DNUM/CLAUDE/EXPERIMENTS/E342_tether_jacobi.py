"""CLAUDE-DNUM E342–E343 — electrodynamic tether in a corotating dipole magnetosphere (CP43 Track A; registered in
CLAUDE/VALIDATION/CP43_preregistration.md before any run).
E342: planar two-body + tether. Jacobi identity d(E − ΩL)/dt = −P_el (D1); migration; constant-energy limit (D3).
E343: circular restricted 3-body (Jupiter + Io, Jupiter-centred with indirect term) + tether; Io as an L sink (D4).
Force model: radial tether, B = B0 (R_J/r)^3 ẑ, F_θ = −I L B tanh(rel/1 m/s), rel = v_θ − Ω r; P_el = −F_θ·rel = F·(v_p − v).
Usage: python3 E342_tether_jacobi.py {E342|E343}
"""
import json, os, math, sys, time
import numpy as np
from scipy.integrate import solve_ivp
from multiprocessing import Pool
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
MU = 1.26687e17; OM = 2 * math.pi / (9.925 * 3600); RJ = 7.1492e7; A_IO = 4.217e8; B_IO = 1.835e-6
B0 = B_IO * (A_IO / RJ) ** 3; LT, I0, M = 1.0e4, 10.0, 1000.0
MU_IO = 5.959e12; R_IO = 1.8216e6; N_IO = math.sqrt((MU + MU_IO) / A_IO**3)
RS = (MU / OM**2) ** (1 / 3); DAY = 86400.0; EPS = 1.0


def tether(x, y, vx, vy, kin=1.0, kout=1.0):
    r = math.hypot(x, y); vth = (x * vy - y * vx) / r; rel = vth - OM * r
    k = kin if rel > 0 else kout
    Ft = -k * I0 * LT * B0 * (RJ / r) ** 3 * math.tanh(rel / EPS)
    return Ft, -Ft * rel, r          # F_θ, P_el


def CJ(s):
    x, y, vx, vy = s[:4]; return 0.5 * (vx * vx + vy * vy) - MU / math.hypot(x, y) - OM * (x * vy - y * vx)


def E2(s):
    x, y, vx, vy = s[:4]; return 0.5 * (vx * vx + vy * vy) - MU / math.hypot(x, y)


def Lz(s): return s[0] * s[3] - s[1] * s[2]


def f2(t, s, kin, kout):
    x, y, vx, vy = s[:4]; Ft, P, r = tether(x, y, vx, vy, kin, kout); g = -MU / r**3
    ax = g * x + Ft / M * (-y / r); ay = g * y + Ft / M * (x / r)
    return [vx, vy, ax, ay, P / M]                     # last state: generated energy per unit mass


def circ(r, ph=0.0):
    v = math.sqrt(MU / r); return [r * math.cos(ph), r * math.sin(ph), -v * math.sin(ph), v * math.cos(ph), 0.0]


def e342ab():
    s0 = circ(A_IO); sol = solve_ivp(f2, (0, 30 * DAY), s0, args=(1.0, 1.0), method="DOP853", rtol=1e-11, atol=1e-6, dense_output=True)
    s1 = sol.y[:, -1]; Eel = s1[4]; dCJ = CJ(s1) - CJ(s0)
    a0 = -MU / (2 * E2(s0)); a1d = -MU / (2 * E2(sol.sol(DAY)))
    rate = (a1d - a0) / 1e3                               # km/day
    return dict(E342a_rel=abs(dCJ + Eel) / Eel, E342a=bool(abs(dCJ + Eel) / Eel < 1e-6), Eel_J_per_kg_30d=Eel,
                mean_P_el_kW=Eel * M / (30 * DAY) / 1e3, migration_km_day=rate, E342b=bool(abs(rate / 770 - 1) < 0.03),
                a_30d_RJ=-MU / (2 * E2(s1)) / RJ)


def Lq(a, q): e = 1 - q / a; return math.sqrt(MU * a * (1 - e * e))


def e342c():
    a, q = 4 * RJ, 1.6 * RJ; e = 1 - q / a; vp = math.sqrt(MU * (1 + e) / q)
    s = np.array([q, 0.0, 0.0, vp, 0.0]); s0 = s.copy(); t = 0.0; kout = 1.0; g = 0.5; hist = []
    peri = lambda t, s, *a: s[0] * s[2] + s[1] * s[3]; peri.direction = 1    # r·v crosses 0 upward = periapsis
    while t < 400 * DAY:
        Eb, Gb = E2(s), s[4]
        sol = solve_ivp(f2, (t, t + 400 * DAY), s, args=(1.0, kout), method="DOP853", rtol=1e-11, atol=1e-6, events=peri,
                        max_step=3600.0)
        # first periapsis event after leaving the current one
        te = [x for x, y in zip(sol.t_events[0], sol.y_events[0]) if x > t + 3600]
        if not te: break
        k = list(sol.t_events[0]).index(te[0]); t = te[0]; s = sol.y_events[0][k]
        dE, dG = E2(s) - Eb, s[4] - Gb
        r_min = math.hypot(s[0], s[1])
        af = -MU / (2 * E2(s)) if E2(s) < 0 else float("nan")
        hist.append(dict(t_day=t / DAY, q_RJ=r_min / RJ, a_RJ=af / RJ, kout=kout, dE=dE, Egen=dG))
        if dG > 0: kout = min(1.0, max(0.0, kout * (1 - g * dE / dG)))
        if r_min >= RS: break
    Eel = s[4] - s0[4]; dEtot = E2(s) - E2(s0); af = -MU / (2 * E2(s))
    denom = OM * (Lq(af, RS) - Lz(s0)) - dEtot
    qs = [h["q_RJ"] for h in hist]
    mono = all(qs[i + 5] >= qs[i] for i in range(0, max(len(qs) - 5, 0), 5)) if len(qs) > 6 else None
    ratio = Eel / denom
    return dict(n_orbits=len(hist), t_end_day=t / DAY, q_final_over_rs=qs[-1] * RJ / RS if qs else None, q_monotone_5orbit=mono,
                Eel_J_per_kg=Eel, dE_total_J_per_kg=dEtot, dE_over_Eel=dEtot / Eel, L_headroom_bound_J_per_kg=denom, ratio=ratio,
                identity_rel=abs((CJ(s) - CJ(s0)) + Eel) / Eel, kout_final=kout,
                E342c=bool(qs and qs[-1] * RJ / RS >= 0.95 and 0.9 <= ratio <= 1.0001), hist=hist[:: max(1, len(hist) // 200)])


# ---------------- E343 ----------------
def io_pos(t): ph = N_IO * t; return A_IO * math.cos(ph), A_IO * math.sin(ph)


def f3(t, s):
    x, y, vx, vy = s[:4]; Ft, P, r = tether(x, y, vx, vy); g = -MU / r**3
    xi, yi = io_pos(t); dx, dy = x - xi, y - yi; d3 = (dx * dx + dy * dy) ** 1.5
    fx = -MU_IO * dx / d3 - MU_IO * xi / A_IO**3; fy = -MU_IO * dy / d3 - MU_IO * yi / A_IO**3   # direct + indirect
    tau = x * fy - y * fx
    ax = g * x + fx + Ft / M * (-y / r); ay = g * y + fy + Ft / M * (x / r)
    return [vx, vy, ax, ay, P / M, fx * vx + fy * vy - OM * tau, -tau]


def one3(args):
    i, r0, ph = args
    v = math.sqrt(MU / r0); s0 = [r0 * math.cos(ph), r0 * math.sin(ph), -v * math.sin(ph), v * math.cos(ph), 0.0, 0.0, 0.0]
    def out(t, s): return math.hypot(s[0], s[1]) - 7.5 * RJ
    def inn(t, s): return math.hypot(s[0], s[1]) - 4.5 * RJ
    def hit(t, s): xi, yi = io_pos(t); return math.hypot(s[0] - xi, s[1] - yi) - R_IO
    for e in (out, inn, hit): e.terminal = True
    sol = solve_ivp(f3, (0, 5 * 365.25 * DAY), s0, method="DOP853", rtol=1e-11, atol=1e-6, events=(out, inn, hit), max_step=6 * 3600.0)
    s = sol.y[:, -1]; Eel, Wio, dLio = s[4], s[5], s[6]
    phi = lambda r: -MU / r - 0.5 * OM**2 * r * r
    Bud = CJ(s0) - min(phi(r) for r in np.linspace(4.5 * RJ, 7.5 * RJ, 3001))
    ident = abs((CJ(s) - CJ(s0)) - (-Eel + Wio)) / Eel
    reason = "out" if sol.t_events[0].size else "in" if sol.t_events[1].size else "Io_impact" if sol.t_events[2].size else "time"
    return dict(i=i, r0_over_aIo=r0 / A_IO, phase=ph, t_exit_day=sol.t[-1] / DAY, reason=reason, Eel_J_per_kg=Eel, budget_J_per_kg=Bud,
                R=Eel / Bud, identity_rel=ident, dL_to_Io_per_kg=dLio, W_io_term=Wio, nfev=int(sol.nfev))


if __name__ == "__main__":
    what = sys.argv[1]; t0 = time.time()
    if what == "E342":
        ab = e342ab(); c = e342c()
        out = dict(experiment="E342", r_sync_RJ=RS / RJ, B0_T=B0, **ab, E342c_detail=c, E342c=c["E342c"],
                   H43_1=bool(ab["E342a"] and ab["E342b"] and c["E342c"]), wall_s=time.time() - t0)
        json.dump(out, open(os.path.join(ROOT, "DATA", "E342_tether_jacobi.json"), "w"), indent=1)
        print(json.dumps({k: v for k, v in out.items() if k != "E342c_detail"}, indent=1))
        print(json.dumps({k: v for k, v in c.items() if k != "hist"}, indent=1))
    if what == "E343":
        rng = np.random.default_rng(4343)
        jobs = [(i, A_IO * rng.uniform(0.97, 1.03), rng.uniform(0, 2 * math.pi)) for i in range(32)]
        with Pool(4) as p: runs = p.map(one3, jobs, chunksize=1)
        idmax = max(r["identity_rel"] for r in runs); Rmax = max(r["R"] for r in runs)
        out = dict(experiment="E343", runs=runs, identity_rel_max=idmax, E343a=bool(idmax < 1e-6), R_max=Rmax, R_median=float(np.median([r["R"] for r in runs])),
                   E343b=bool(Rmax <= 2), H43_2=bool(idmax < 1e-6 and Rmax <= 2), wall_s=time.time() - t0)
        json.dump(out, open(os.path.join(ROOT, "DATA", "E343_io_sink.json"), "w"), indent=1)
        print(json.dumps({k: v for k, v in out.items() if k != "runs"}, indent=1))
        for r in runs: print(r["i"], round(r["r0_over_aIo"], 4), round(r["t_exit_day"], 1), r["reason"], round(r["R"], 4), f"{r['identity_rel']:.2e}")
