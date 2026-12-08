"""
CLAUDE-DNUM E289 — radiation pressure on (gravitating) walls: radiation-supported light bubbles (CP39; registered in
CLAUDE/VALIDATION/CP39_preregistration.md, commit 79be6cc, before this run). NOT a full self-consistent Einstein–radiation–shell solution.
Shell (tension σ) separating a light interior from a heavy exterior (vacuum-energy difference ε ≥ 0) with interior radiation
(p = ρ/3), adiabatic E_r = a/R.
 E289a flat, exact relativistic shell: conserved E = 4πσR²γ − (4π/3)εR³ + a/R; EOM R̈ = [(ε + p)/σ − 2γ/R]/γ³, p = a/(4πR⁴)
       (derived: d(4πσR²γ)/dt = (ε + p) 4πR² Ṙ). Static U(R) = 4πσR² − (4π/3)εR³ + a/R: ε = 0 → stable R_eq = (a/8πσ)^{1/3} for all a;
       ε > 0 → two roots iff a < a_c = (27/4)π σ⁴/ε³ (smaller root stable, larger unstable; barrier). Units σ = 1, ε = 2 (R_flat = 1),
       and ε = 0. Registered: |ΔE/E| < 1e-8 and bounded oscillation from rest at 1.05 R_eq for a ∈ {0.25, 0.5, 0.9} a_c (ε = 2)
       and a ∈ {1, 10, 100} (ε = 0); a = 1.1 a_c reported (no static solution: expected runaway expansion).
 E289b first order in G (Newtonian, test-level): U_G = U − G[M_s²/(2R) + M_s E_r/R + (3/5)E_r²/R], M_s = 4πσR², E_r = a/R
       (radiation energy used as gravitating mass; active mass ρ + 3p = 2ρ would double the last two terms — both reported).
       Vacuum-energy (ε) gravity is NOT included (not representable at Newtonian order). g = 8πGσ²/ε ∈ {0, 0.01, 0.1}:
       shift of R_eq and of a_c; flat-limit check g = 0 ≡ E289a.
 E289c DNUM feasibility: in-band (m_L < ω < m_H) radiation is linearly confined in the light interior; best case p/ρ = k_max²/(3ω²),
       k_max² = m_H² − m_L², ω → m_H. Required ρ = 2σ/R / (p/ρ), amplitude A_req = sqrt(2ρ)/ω; feasible iff A_req < 0.3 VEV at some
       R ∈ {10, 25, 50, 100} (σ = DNUM tension 18.85). Extrapolated R at which A_req = 0.3 VEV reported.
 E289d 3D radial field test (E232 degenerate potential, η = 0.3): L bubble R0 = 25 in H bath, seeded with the lowest interior
       radial mode A sin(kr)/(kr), k = π/R0 (in band), A ∈ {0, 0.1, 0.2, 0.4}; registered t_c non-decreasing in A; reported whether
       radius > R0/2 at t = 1500.
Output: DATA/E289_radiation_shell.json
"""
import json, os, math, sys, time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
sys.path.insert(0, os.path.dirname(__file__))
from E188_vacuum_transitions import LAM, VEV
from E232_radiation_only_removal import dV_deg, kink_profile, ETA0
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
mL, mH = 1.31717633936, 1.50500713986


def Uprime(R, s, eps, a, G=0.0, act=1.0):
    # d/dR of U_G
    Ms = 4 * math.pi * s * R * R; dMs = 8 * math.pi * s * R; Er = a / R; dEr = -a / R**2
    dU = 8 * math.pi * s * R - 4 * math.pi * eps * R * R - a / R**2
    gterm = (2 * Ms * dMs / (2 * R) - Ms**2 / (2 * R * R)) + act * (dMs * Er / R + Ms * dEr / R - Ms * Er / R**2) \
        + act * (3 / 5) * (2 * Er * dEr / R - Er * Er / R**2)
    return dU - G * gterm


def roots(s, eps, a, G=0.0, act=1.0):
    Rs = np.logspace(-4, 3, 20000); f = np.array([Uprime(R, s, eps, a, G, act) for R in Rs]); out = []
    for i in np.nonzero(np.sign(f[:-1]) != np.sign(f[1:]))[0]:
        R = brentq(Uprime, Rs[i], Rs[i + 1], args=(s, eps, a, G, act), xtol=1e-14)
        h = 1e-6 * R; stab = (Uprime(R + h, s, eps, a, G, act) - Uprime(R - h, s, eps, a, G, act)) > 0
        out.append(dict(R=R, stable=bool(stab)))
    return out


def shell_run(s, eps, a, R_start, tmax=200.0):
    def rhs(t, y):
        R, Rd = y; g = 1 / math.sqrt(1 - Rd * Rd); p = a / (4 * math.pi * R**4)
        return [Rd, ((eps + p) / s - 2 * g / R) / g**3]
    def E(y):
        R, Rd = y; g = 1 / math.sqrt(1 - Rd * Rd); return 4 * math.pi * s * R * R * g - 4 * math.pi / 3 * eps * R**3 + a / R
    stop = lambda t, y: y[0] - 50 * R_start; stop.terminal = True
    sol = solve_ivp(rhs, (0, tmax), [R_start, 0.0], rtol=1e-12, atol=1e-14, events=stop, dense_output=False, max_step=0.05)
    Es = np.array([E(sol.y[:, i]) for i in range(sol.y.shape[1])])
    return dict(R_start=R_start, Rmin=float(sol.y[0].min()), Rmax=float(sol.y[0].max()), t_end=float(sol.t[-1]),
                escaped=bool(sol.status == 1), dE_rel=float(np.max(np.abs(Es - Es[0])) / abs(Es[0])))


def radial_bubble(A, R0=25.0, tmax=1500.0):
    d = 3; dr = 0.1; Rmax = R0 + 200; r = (np.arange(int(Rmax / dr)) + 0.5) * dr; dt = 0.025
    s = kink_profile(r - R0, ETA0)                     # −v inside (light), +v outside (heavy)
    k = math.pi / R0; win = 0.5 * (1 - np.tanh((r - (R0 - 4)) / 1.5))
    s = s + A * np.sin(k * r) / (k * r) * win; v = np.zeros_like(s)
    damp = np.where(r > Rmax - 60, 0.05 * ((r - (Rmax - 60)) / 60)**2, 0.0)
    def acc(s):
        sp = np.empty(s.size + 2); sp[1:-1] = s; sp[0] = s[0]; sp[-1] = s[-1]
        srr = (sp[2:] - 2 * sp[1:-1] + sp[:-2]) / dr**2; sr = (sp[2:] - sp[:-2]) / (2 * dr)
        return srr + (d - 1) / r * sr - dV_deg(s, VEV**2, ETA0)
    a = acc(s); t = 0.0; tc = None; traj = []; step = 0
    while t < tmax:
        v += 0.5 * dt * a; s += dt * v; t += dt; a = acc(s); v += 0.5 * dt * a; v *= (1 - damp * dt); step += 1
        if step % 40 == 0:
            i = np.nonzero(s > 0)[0]; Rw = float(r[i[0]]) if i.size else float(Rmax); traj.append((round(t, 2), Rw))
            if tc is None and Rw < 1.0: tc = t; break
    return dict(A=A, t_c=tc, R_final=traj[-1][1], survived_half=bool(tc is None and traj[-1][1] > R0 / 2), traj=traj[::10])


if __name__ == "__main__":
    t0 = time.time(); out = dict(experiment="E289")
    s, eps = 1.0, 2.0; ac = 27 / 4 * math.pi * s**4 / eps**3; out["a_c_closed_form"] = ac
    # numeric a_c check: max_R R²(8πσR − 4πεR²)
    Rg = np.linspace(1e-3, 2, 200001); out["a_c_numeric"] = float(np.max(Rg**2 * (8 * math.pi * s * Rg - 4 * math.pi * eps * Rg**2)))
    runs = []
    for eps_, alist in ((2.0, [0.25 * ac, 0.5 * ac, 0.9 * ac, 1.1 * ac]), (0.0, [1.0, 10.0, 100.0])):
        for a in alist:
            rr = roots(s, eps_, a); st = [x for x in rr if x["stable"]]
            if st:
                Req = st[0]["R"]; run = shell_run(s, eps_, a, 1.05 * Req)
                Rbar = [x["R"] for x in rr if not x["stable"]]
                run["bounded"] = bool(not run["escaped"] and run["Rmax"] < (Rbar[0] if Rbar else 1e9) and run["Rmin"] > 0)
            else:
                Req = None; run = shell_run(s, eps_, a, 0.5); run["bounded"] = False
            runs.append(dict(eps=eps_, a=a, a_over_ac=a / ac if eps_ > 0 else None, roots=rr, R_eq=Req,
                             R_eq_closed=(a / (8 * math.pi * s))**(1 / 3) if eps_ == 0 else None, **run))
            print("E289a", eps_, round(a, 4), rr, {k: run[k] for k in ("Rmin", "Rmax", "dE_rel", "bounded", "escaped")}, flush=True)
    out["E289a_runs"] = runs
    reg = [r for r in runs if not (r["eps"] > 0 and r["a_over_ac"] > 1)]
    out["E289a"] = bool(all(r["dE_rel"] < 1e-8 and r["bounded"] for r in reg) and abs(out["a_c_numeric"] - ac) / ac < 1e-6)
    # E289b
    gb = []
    for g in (0.0, 0.01, 0.1):
        G = g * eps / (8 * math.pi * s * s)
        for act in (1.0, 2.0):
            a = 0.5 * ac; rr = roots(s, eps, a, G, act)
            # a_c(G): largest a with a stable root (bisection)
            lo, hi = 0.0, 3 * ac
            for _ in range(80):
                mid = (lo + hi) / 2
                if any(x["stable"] for x in roots(s, eps, mid, G, act)): lo = mid
                else: hi = mid
            gb.append(dict(g=g, G=G, active_mass_factor=act, roots_at_half_ac=rr, a_c=lo, a_c_shift_rel=(lo - ac) / ac))
            print("E289b", g, act, rr, lo / ac, flush=True)
    out["E289b"] = gb
    out["E289b_flat_limit"] = bool(all(abs(x["a_c"] - ac) / ac < 1e-6 for x in gb if x["g"] == 0))
    # E289c
    sig = 18.85; kmax2 = mH**2 - mL**2; pr = kmax2 / (3 * mH**2); rows = []
    for R in (10, 25, 50, 100):
        rho = 2 * sig / R / pr; A = math.sqrt(2 * rho) / mH; rows.append(dict(R=R, rho_req=rho, A_req=A, A_over_VEV=A / VEV))
    Rfeas = 2 * sig / pr / (((0.3 * VEV) * mH)**2 / 2)
    out["E289c"] = dict(p_over_rho_best=pr, k_max=math.sqrt(kmax2), rows=rows, feasible=bool(any(r["A_req"] < 0.3 * VEV for r in rows)),
                        R_where_A_req_eq_0p3VEV=Rfeas)
    print("E289c", out["E289c"], flush=True)
    from multiprocessing import Pool
    with Pool(4) as p: rd = p.map(radial_bubble, [0.0, 0.1, 0.2, 0.4])
    out["E289d"] = rd
    tcs = [r["t_c"] if r["t_c"] is not None else math.inf for r in rd]
    out["E289d_nondecreasing"] = bool(all(tcs[i + 1] >= tcs[i] for i in range(3)))
    out["E289d_any_halted"] = bool(any(r["survived_half"] for r in rd))
    print("E289d", tcs, out["E289d_nondecreasing"], out["E289d_any_halted"], flush=True)
    out["wall_s"] = time.time() - t0
    json.dump(out, open(os.path.join(ROOT, "DATA", "E289_radiation_shell.json"), "w"), indent=1)
