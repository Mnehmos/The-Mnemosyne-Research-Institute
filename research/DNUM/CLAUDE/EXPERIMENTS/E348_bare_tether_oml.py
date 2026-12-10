"""CLAUDE-DNUM E348–E350 — self-consistent bare electrodynamic tether (OML collection) at the Jovian co-orbital points,
moon comparison and fleet bounds (CP44 Track A; registered in CLAUDE/VALIDATION/CP44_preregistration.md before any run).

Bare-tether model (Sanmartín-type, recalled): aluminium tape, width w, thickness h, length L; x from the anodic end.
  dI/dx  = (e N_e p/π) √(2 e ΔV/m_e)   for ΔV > 0  (OML electron collection, p = 2(w + h)); ions neglected (≤ √(m_e/m_i))
  dΔV/dx = I/(σ A_c) − E_m,            E_m = v_rel B
  boundary: I(0) = 0; ΔV(L) + Z I(L) + V_HC = 0 (load Z and hollow-cathode drop V_HC at the cathodic end).
Shooting on ΔV(0) ∈ (0, E_m L]. Outputs: load power, ohmic loss, force F = B ∫ I dx, tape mass, thermal equilibrium.
Usage: python3 E348_bare_tether_oml.py {E348|E349|E350}
"""
import json, os, math, sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize_scalar
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(__file__))
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
E, ME, EPS0, KB_EV = 1.602176634e-19, 9.1093837e-31, 8.8541878128e-12, 1.0
SIG = 1 / 2.82e-8; RHO = 2700.0; VHC = 20.0; SB = 5.670374e-8
MU_J = 1.26687e17; OM = 2 * math.pi / (9.925 * 3600); RJ = 7.1492e7; B0 = 1.835e-6 * (4.217e8 / RJ) ** 3
# recalled moon/plasma parameters (uncertain by factors of several for N_e, T_e)
MOONS = dict(Io=dict(a=4.217e8, mu=5.959e12, R=1.8216e6, Ne=2000.0, Te=5.0),
             Europa=dict(a=6.711e8, mu=3.203e12, R=1.5608e6, Ne=150.0, Te=20.0),
             Ganymede=dict(a=1.0704e9, mu=9.888e12, R=2.6341e6, Ne=5.0, Te=50.0),
             Callisto=dict(a=1.8827e9, mu=7.179e12, R=2.4103e6, Ne=0.3, Te=100.0))


def env(moon, dens=1.0):
    m = MOONS[moon]; a = m["a"]; B = B0 * (RJ / a) ** 3; vrel = OM * a - math.sqrt(MU_J / a); N = m["Ne"] * 1e6 * dens
    lamD = math.sqrt(EPS0 * m["Te"] / (N * E))
    return dict(B=B, vrel=vrel, Em=vrel * B, N=N, lamD=lamD, n=math.sqrt(MU_J / a**3), frac=1 - math.sqrt(MU_J / a**3) / OM)


def profile(dVA, L, w, h, Em, N):
    A = w * h; p = 2 * (w + h); c = E * N * p / math.pi
    def rhs(x, y):
        I, dV = y; return [c * math.sqrt(2 * E * dV / ME) if dV > 0 else 0.0, I / (SIG * A) - Em]
    sol = solve_ivp(rhs, (0, L), [0.0, dVA], method="RK45", rtol=1e-9, atol=[1e-12, 1e-9], dense_output=True, max_step=L / 400)
    return sol


def solve(L, w, h, Z, Em, N):
    """Return dict for a given load Z, or None if no solution."""
    def resid(dVA):
        s = profile(dVA, L, w, h, Em, N); I, dV = s.y[:, -1]; return dV + Z * I + VHC
    lo, hi = 1e-6, Em * L
    if resid(hi) < 0 or resid(lo) > 0: return None
    dVA = brentq(resid, lo, hi, xtol=1e-8, rtol=1e-10)
    s = profile(dVA, L, w, h, Em, N); xs = np.linspace(0, L, 2001); I = s.sol(xs)[0]
    dV = s.sol(xs)[1]; dIdx = np.where(dV > 0, E * N * 2 * (w + h) / math.pi * np.sqrt(2 * E * np.clip(dV, 0, None) / ME), 0.0)
    IL = float(I[-1]); intI = float(np.trapezoid(I, xs)); ohm = float(np.trapezoid(I * I, xs) / (SIG * w * h))
    coll = float(np.trapezoid(np.clip(dV, 0, None) * dIdx, xs))            # electron impact heating ∫ΔV dI
    qmax = float(np.max(I * I / (SIG * w * h) + np.clip(dV, 0, None) * dIdx))
    return dict(dVA=dVA, I_L=IL, P_load=Z * IL * IL, P_ohm=ohm, P_hc=VHC * IL, P_coll=coll, intI=intI, I_max=float(I.max()), q_max=qmax)


def best_Z(L, w, h, Em, N):
    f = lambda lz: -(solve(L, w, h, 10**lz, Em, N) or dict(P_load=0.0))["P_load"]
    r = minimize_scalar(f, bounds=(-1, 5), method="bounded", options=dict(xatol=1e-3))
    Z = 10**r.x; s = solve(L, w, h, Z, Em, N); s["Z"] = Z; return s


def design(args):
    L, w, h, moon, dens = args
    ev = env(moon, dens); s = best_Z(L, w, h, ev["Em"], ev["N"]); m = RHO * w * h * L
    F = ev["B"] * s["intI"]
    q = s["q_max"]                                              # max local ohmic + electron-impact heating [W/m]
    T = ((q + 0.9 * 50.3 * w) / (2 * w * 0.3 * SB)) ** 0.25     # α_sun 0.9, ε 0.3 both faces, sunlit (recalled α, ε)
    return dict(L=L, w=w, h=h, moon=moon, dens=dens, m_tether=m, F=F, acc_per_tether_mass=F / m, P_load=s["P_load"], P_per_kg=s["P_load"] / m,
                I_L=s["I_L"], Z=s["Z"], P_ohm=s["P_ohm"], P_hc=s["P_hc"], P_coll=s["P_coll"], dVA=s["dVA"], T_eq_K=T, Em=ev["Em"], lamD=ev["lamD"],
                P_mech_check=F * ev["vrel"])            # F·v_rel = P_load + P_ohm + P_hc + P_coll (energy closure)


def grid(L, moon, dens, nw=9, nh=6):
    ev = env(moon, dens); ws = np.geomspace(0.01, ev["lamD"], nw) if ev["lamD"] > 0.01 else np.array([ev["lamD"]]); hs = np.geomspace(10e-6, 200e-6, nh)
    return [(L, float(w), float(h), moon, dens) for w in ws for h in hs]


def D(n): return os.path.join(ROOT, "DATA", n)


if __name__ == "__main__":
    what = sys.argv[1]; t0 = __import__("time").time()
    if what == "E348":
        jobs = []
        for L in (5e3, 10e3, 20e3, 50e3):
            for dens in (0.5, 1.0, 2.0): jobs += grid(L, "Io", dens)
        fixed = [(L, 0.05, 50e-6, "Io", 1.0) for L in (5e3, 10e3, 20e3)]
        with Pool(3) as p: res = p.map(design, jobs + fixed)
        R, Fx = res[:len(jobs)], res[len(jobs):]
        best = {f"{int(L/1e3)}km_x{d}": max((r for r in R if r["L"] == L and r["dens"] == d), key=lambda r: r["P_per_kg"]) for L in (5e3, 10e3, 20e3, 50e3) for d in (0.5, 1.0, 2.0)}
        close = max(abs(r["P_mech_check"] - (r["P_load"] + r["P_ohm"] + r["P_hc"] + r["P_coll"])) / r["P_mech_check"] for r in R if r["P_load"] > 0)
        Imax10 = max(r["I_L"] for r in R if r["L"] == 10e3 and r["m_tether"] <= 730 and r["dens"] == 1.0)
        b10 = best["10km_x1.0"]["P_per_kg"]
        sc = Fx[2]["I_L"] / Fx[0]["I_L"]
        out = dict(experiment="E348", env_Io=env("Io"), designs=R, fixed_geometry=Fx, best=best, energy_closure_max_rel=close,
                   E348a_maxI_10km=Imax10, E348a=bool(Imax10 < 10), E348b_best10=b10, E348b=bool(3 <= b10 <= 300),
                   E348c_ratio_20_5=sc, E348c=bool(0.75 * 8 <= sc <= 1.25 * 8), wall_s=__import__("time").time() - t0)
        out["H44_2"] = bool(out["E348a"] and out["E348b"] and out["E348c"])
        json.dump(out, open(D("E348_bare_tether_oml.json"), "w"), indent=1)
        print(json.dumps({k: v for k, v in out.items() if k not in ("designs", "best")}, indent=1, default=float))
        for k, v in best.items(): print(k, {kk: round(v[kk], 4) if isinstance(v[kk], float) else v[kk] for kk in ("w", "h", "m_tether", "I_L", "P_load", "P_per_kg", "acc_per_tether_mass", "T_eq_K", "P_ohm")})


# ---------------- E349: co-orbital stability ceiling per moon (CR3BP + tether, 2-yr survival from θ*) ----------------
def theta_star_m(acc, a, mu):
    f = lambda th: mu / a**2 * math.sin(th) * (1 - 1 / (8 * math.sin(th / 2) ** 3)) + acc
    return brentq(f, 1e-4, math.pi / 3 - 1e-9)


def survive(args):
    moon, acc = args
    m = MOONS[moon]; a, mu, Rm = m["a"], m["mu"], m["R"]; n = math.sqrt((MU_J + mu) / a**3)
    Bm = B0 * (RJ / a) ** 3; ILB = acc * 1000.0                  # per tonne: I L B_m = F
    def frc(x, y, vx, vy):
        r = math.hypot(x, y); vth = (x * vy - y * vx) / r; rel = vth - OM * r
        return -ILB * (a / r) ** 3 * math.tanh(rel / 1.0), r
    def f(t, s):
        x, y, vx, vy = s; Ft, r = frc(x, y, vx, vy); g = -MU_J / r**3
        xm, ym = a * math.cos(n * t), a * math.sin(n * t); dx, dy = x - xm, y - ym; d3 = (dx * dx + dy * dy) ** 1.5
        ax = g * x - mu * dx / d3 - mu * xm / a**3 + Ft / 1000.0 * (-y / r); ay = g * y - mu * dy / d3 - mu * ym / a**3 + Ft / 1000.0 * (x / r)
        return [vx, vy, ax, ay]
    th = theta_star_m(acc, a, mu); v = n * a
    s0 = [a * math.cos(th), a * math.sin(th), -v * math.sin(th), v * math.cos(th)]
    def hit(t, s): return math.hypot(s[0] - a * math.cos(n * t), s[1] - a * math.sin(n * t)) - Rm
    hit.terminal = True; Tend = 2 * 365.25 * 86400
    sol = solve_ivp(f, (0, Tend), s0, method="DOP853", rtol=1e-11, atol=1e-6, max_step=(2 * math.pi / n) / 200, dense_output=True, events=hit)
    tt = np.linspace(0, sol.t[-1], 4001); Y = sol.sol(tt); r = np.hypot(Y[0], Y[1])
    lam = np.degrees((np.arctan2(Y[1], Y[0]) - n * tt + np.pi) % (2 * np.pi) - np.pi)
    ok = bool(sol.t[-1] >= Tend * 0.999 and np.max(np.abs(r / a - 1)) < 0.01 and lam.min() > 0 and lam.max() < 60)
    return dict(moon=moon, acc=acc, theta_deg=math.degrees(th), survived=ok, lam_min=float(lam.min()), lam_max=float(lam.max()))


def run_E349():
    t0 = __import__("time").time()
    jobs = []
    for mo in MOONS:
        for d in (0.5, 1.0, 2.0): jobs += grid(20e3, mo, d)
    st = [(mo, float(x * 30 * MOONS[mo]["mu"] / MOONS[mo]["a"] ** 2)) for mo in MOONS for x in np.geomspace(0.05, 5, 12)]
    with Pool(3) as p:
        D_ = p.map(design, jobs); S = p.map(survive, st)
    rows = {}
    for mo in MOONS:
        ev = env(mo); ss = sorted([x for x in S if x["moon"] == mo], key=lambda x: x["acc"]); ceil = 0.0
        for x in ss:
            if x["survived"]: ceil = x["acc"]
            else: break
        r = dict(env=ev, stability_scan=ss, acc_ceiling=ceil, P_per_kg_stability=ceil * ev["vrel"] * ev["frac"] / ev["frac"] if ceil else 0.0)
        r["P_per_kg_stability"] = ceil * ev["vrel"]          # ideal electrical W/kg = F (v_p − v)/m
        for d in (0.5, 1.0, 2.0):
            b = max((x for x in D_ if x["moon"] == mo and x["dens"] == d), key=lambda x: x["P_per_kg"])
            r[f"best_OML_x{d}"] = b; r[f"usable_x{d}"] = float(min(b["P_per_kg"], r["P_per_kg_stability"]))
        rows[mo] = r
    rank = {d: sorted(MOONS, key=lambda mo: -rows[mo][f"usable_x{d}"]) for d in (0.5, 1.0, 2.0)}
    out = dict(experiment="E349", rows=rows, ranking=rank, E349a=bool(all(rank[d][0] == "Io" for d in rank)),
               E349b=bool(rank[1.0][-1] == "Callisto"), wall_s=__import__("time").time() - t0)
    out["H44_3"] = bool(out["E349a"] and out["E349b"])
    json.dump(out, open(D("E349_moon_comparison.json"), "w"), indent=1, default=float)
    for mo in MOONS: print(mo, {k: rows[mo][k] for k in ("acc_ceiling", "P_per_kg_stability", "usable_x0.5", "usable_x1.0", "usable_x2.0")}, round(rows[mo]["best_OML_x1.0"]["P_per_kg"], 4))
    print(json.dumps({k: v for k, v in out.items() if k != "rows"}, indent=1))


# ---------------- E350: fleet and environment bounds ----------------
def run_E350():
    b = json.load(open(D("E348_bare_tether_oml.json")))["best"]["20km_x1.0"]
    P_craft = b["P_load"]; I_craft = b["I_L"]; N = 1e9 / P_craft
    ev = env("Io"); frac = ev["frac"]
    I_fleet = N * I_craft; I_iofluxtube = 3e6                          # recalled
    P_io = 1e9 / frac * (1 - frac)                                     # power into Io's orbit (D4): n/Ω of spin power
    P_tidal = 1e14                                                     # recalled Io tidal dissipation
    C_J = 0.254 * 1.898e27 * RJ ** 2                                   # recalled moment-of-inertia factor 0.254
    P_spin = 1e9 / frac; dOm = P_spin * 1e6 * 3.156e7 / (C_J * OM)   # spin-down over 1e6 yr
    out = dict(experiment="E350", per_craft=dict(P_load_W=P_craft, I_A=I_craft, m_tether=b["m_tether"]), N_for_1GW=N, I_fleet_A=I_fleet,
               ratio_I=I_fleet / I_iofluxtube, P_to_Io_W=P_io, ratio_P_tidal=P_io / P_tidal, dOmega_over_Omega_1Myr=dOm / OM,
               E350a=bool(I_fleet <= 0.1 * I_iofluxtube), E350b=bool(P_io <= 1e-3 * P_tidal), E350c=bool(dOm / OM < 1e-6),
               alfven=dict(VA=ev["B"] / math.sqrt(4e-7 * math.pi * ev["N"] * 20 * 1.6605e-27), SigmaA=1 / (4e-7 * math.pi * ev["B"] / math.sqrt(4e-7 * math.pi * ev["N"] * 20 * 1.6605e-27))))
    out["H44_4"] = bool(out["E350a"] and out["E350b"] and out["E350c"])
    json.dump(out, open(D("E350_fleet_bounds.json"), "w"), indent=1); print(json.dumps(out, indent=1))


if __name__ == "__main__" and sys.argv[1] == "E349": run_E349()
if __name__ == "__main__" and sys.argv[1] == "E350": run_E350()
