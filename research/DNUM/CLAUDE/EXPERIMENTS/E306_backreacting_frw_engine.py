#!/usr/bin/env python3
"""E306 — self-consistent back-reacting gravitational work cycle (extends E299). CP41, VO23 §2.

Pre-registered: CLAUDE/VALIDATION/CP41_preregistration.md (E306, H41-1); model C8 of CP41_analytic_constraints.md.
Labels: self-consistent (Friedmann second-order equation with every component sourcing a); artificial standard
(initial conditions imposed); gravitational channel (φ couples to χ only through a(t)).

Units 8πG = 1, m_φ = 1. Flat FRW.
  φ'' + 3Hφ' + φ = 0
  χ_k'' + 3Hχ_k' + (k/a)²χ_k + γχ_k' = 0,  ρ_χk = ½χ̇² + ½(k/a)²χ²,  p_χk = ½χ̇² − (1/6)(k/a)²χ²
  ρ_L' = −4Hρ_L + γΣχ̇²  (load = radiation fluid fed by the damping)
  ä/a = −(ρ + 3p)/6     (constraint H² = ρ/3 NOT imposed; checked, E306a)
Controls: (i) prescribed a(t) of the φ-only solution (E299-style, no back-reaction);
          (ii) φ replaced by a radiation fluid of the same initial ρ (smooth background).
Output: DATA/E306_backreacting_frw.json
"""
import json, time, math, sys
import numpy as np
from scipy.integrate import solve_ivp
from multiprocessing import Pool

OUT = "../../DATA/E306_backreacting_frw.json"
NK = 24
K = np.linspace(0.25, 3.0, NK)
AMP = 1e-3
TEND = 200.0
PHI0 = [0.05, 0.1, 0.2, 0.4]
GAM = [0.0, 0.03, 0.1]
SEEDS = [0, 1, 2, 3]
RTOL, ATOL = 1e-11, 1e-17


def seed_modes(seed):
    th = np.random.default_rng(1000 + seed).uniform(0, 2 * np.pi, NK)
    return AMP * np.cos(th), -AMP * K * np.sin(th)


def rho_p_chi(a, x, xd):
    w2 = (K / a) ** 2 * x * x
    return np.sum(0.5 * xd * xd + 0.5 * w2), np.sum(0.5 * xd * xd - w2 / 6.0)


# state (self-consistent): a, adot, phi, phid, x[NK], xd[NK], A3L(=a³ρ_L), Iphi, Ichi, IL, D, A4L
def rhs_sc(t, y, gam, smooth, rho_r0):
    a, ad, ph, phd = y[0], y[1], y[2], y[3]
    x, xd = y[4:4 + NK], y[4 + NK:4 + 2 * NK]
    A3L = y[4 + 2 * NK]
    H = ad / a
    rL = A3L / a ** 3
    if smooth:
        rphi, pphi = rho_r0 / a ** 4, rho_r0 / a ** 4 / 3.0
        phdd = 0.0
    else:
        rphi, pphi = 0.5 * phd * phd + 0.5 * ph * ph, 0.5 * phd * phd - 0.5 * ph * ph
        phdd = -3 * H * phd - ph
    rc, pc = rho_p_chi(a, x, xd)
    rho = rphi + rc + rL
    p = pphi + pc + rL / 3.0
    add = -a * (rho + 3 * p) / 6.0
    xdd = -3 * H * xd - (K / a) ** 2 * x - gam * xd
    diss = gam * np.sum(xd * xd)
    a3 = a ** 3
    dy = np.empty_like(y)
    dy[0], dy[1], dy[2], dy[3] = ad, add, phd, phdd
    dy[4:4 + NK] = xd
    dy[4 + NK:4 + 2 * NK] = xdd
    dy[4 + 2 * NK] = -3 * H * a3 * (rL / 3.0) + a3 * diss        # d(a³ρ_L)
    dy[5 + 2 * NK] = -3 * H * a3 * pphi                           # ∫ for a³ρ_φ
    dy[6 + 2 * NK] = -3 * H * a3 * pc - a3 * diss                 # ∫ for a³ρ_χ
    dy[7 + 2 * NK] = 0.0
    dy[8 + 2 * NK] = a3 * diss                                    # D: comoving load delivery
    dy[9 + 2 * NK] = a ** 4 * diss                                # a⁴ρ_L (radiation comoving)
    return dy


def run_sc(phi0, gam, seed, smooth=False):
    x0, xd0 = seed_modes(seed)
    rc0, _ = rho_p_chi(1.0, x0, xd0)
    rphi0 = 0.5 * phi0 ** 2
    H0 = math.sqrt((rphi0 + rc0) / 3.0)
    y0 = np.zeros(10 + 2 * NK)
    y0[0], y0[1], y0[2], y0[3] = 1.0, H0, (0.0 if smooth else phi0), 0.0
    y0[4:4 + NK], y0[4 + NK:4 + 2 * NK] = x0, xd0
    sol = solve_ivp(rhs_sc, (0, TEND), y0, method="DOP853", rtol=RTOL, atol=ATOL,
                    args=(gam, smooth, rphi0), dense_output=False, t_eval=np.linspace(0, TEND, 2001))
    assert sol.success, sol.message
    Y = sol.y
    a, ad = Y[0], Y[1]
    H = ad / a
    cons = []
    rphi_t = []
    for j in range(Y.shape[1]):
        rc, _ = rho_p_chi(a[j], Y[4:4 + NK, j], Y[4 + NK:4 + 2 * NK, j])
        rphi = rphi0 / a[j] ** 4 if smooth else 0.5 * Y[3, j] ** 2 + 0.5 * Y[2, j] ** 2
        rL = Y[4 + 2 * NK, j] / a[j] ** 3
        r = rphi + rc + rL
        cons.append(abs(H[j] ** 2 - r / 3.0) / (r / 3.0))
        rphi_t.append(rphi)
    rphi_t = np.array(rphi_t)
    aT = a[-1]
    rcT, _ = rho_p_chi(aT, Y[4:4 + NK, -1], Y[4 + NK:4 + 2 * NK, -1])
    A3phi = aT ** 3 * rphi_t[-1]
    res_phi = (A3phi - rphi0 - Y[5 + 2 * NK, -1]) / rphi0 if not smooth else 0.0
    res_chi = (aT ** 3 * rcT - rc0 - Y[6 + 2 * NK, -1]) / rc0
    D = Y[8 + 2 * NK, -1]
    res_L = (Y[4 + 2 * NK, -1] - (Y[9 + 2 * NK, -1] / aT)) / max(D, 1e-300) if D > 0 else 0.0  # a³ρ_L two ways
    # transfer fraction per φ oscillation: comoving load delivery / (N_osc · mean comoving φ energy)
    Nosc = TEND / (2 * math.pi)
    mean_A3phi = np.trapezoid(a ** 3 * rphi_t, sol.t) / TEND
    return dict(phi0=phi0, gam=gam, seed=seed, smooth=smooth, H0_over_m=H0, a_end=float(aT),
                max_constraint=float(max(cons)), res_phi=float(res_phi), res_chi=float(res_chi), res_L=float(res_L),
                D=float(D), A3phi_end=float(A3phi), A3chi_end=float(aT ** 3 * rcT), rc0=float(rc0),
                transfer_per_osc=float(D / (Nosc * mean_A3phi)),
                budget_phi_identity=float(A3phi - rphi0 - Y[5 + 2 * NK, -1]))


def run_prescribed(phi0, gam, seed):
    """Control (i): χ and load in the a(t) of the φ-only solution (no back-reaction)."""
    H0 = phi0 / math.sqrt(6.0)

    def bg(t, y):
        a, ad, ph, phd = y
        H = ad / a
        rho = 0.5 * phd ** 2 + 0.5 * ph ** 2
        p = 0.5 * phd ** 2 - 0.5 * ph ** 2
        return [ad, -a * (rho + 3 * p) / 6.0, phd, -3 * H * phd - ph]
    b = solve_ivp(bg, (0, TEND), [1.0, H0, phi0, 0.0], method="DOP853", rtol=RTOL, atol=ATOL, dense_output=True)
    x0, xd0 = seed_modes(seed)

    def f(t, y):
        a, ad = b.sol(t)[:2]
        H = ad / a
        x, xd = y[:NK], y[NK:2 * NK]
        diss = gam * np.sum(xd * xd)
        return np.concatenate([xd, -3 * H * xd - (K / a) ** 2 * x - gam * xd, [a ** 3 * diss]])
    s = solve_ivp(f, (0, TEND), np.concatenate([x0, xd0, [0.0]]), method="DOP853", rtol=RTOL, atol=ATOL)
    assert s.success
    return dict(phi0=phi0, gam=gam, seed=seed, D=float(s.y[-1, -1]))


def job(args):
    kind, phi0, gam, seed = args
    if kind == "sc":
        return ("sc", run_sc(phi0, gam, seed))
    if kind == "smooth":
        return ("smooth", run_sc(phi0, gam, seed, smooth=True))
    return ("pres", run_prescribed(phi0, gam, seed))


def main():
    t0 = time.time()
    jobs = [(k, p, g, s) for p in PHI0 for g in GAM for s in SEEDS for k in ("sc", "smooth", "pres")]
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    with Pool(nproc) as pool:
        res = pool.map(job, jobs, chunksize=1)
    R = {"sc": [], "smooth": [], "pres": []}
    for k, r in res:
        R[k].append(r)

    def get(kind, p, g):
        return sorted([r for r in R[kind] if r["phi0"] == p and r["gam"] == g], key=lambda r: r["seed"])
    E306a = max(r["max_constraint"] for r in R["sc"] + R["smooth"])
    resid = max(max(abs(r["res_phi"]), abs(r["res_chi"]), abs(r["res_L"])) for r in R["sc"])
    # registered E306b part 2: D ≤ −Δ(a³ρ_φ + ∫p_φ d(a³)). The right side is identically 0 (φ obeys its own
    # covariant conservation; it is coupled to χ only through a), so the inequality holds only if D = 0.
    budget = max(abs(r["budget_phi_identity"]) / (0.5 * r["phi0"] ** 2) for r in R["sc"])
    ineq = all(r["D"] <= -r["budget_phi_identity"] + 1e-6 * 0.5 * r["phi0"] ** 2 for r in R["sc"])
    E306b = bool(resid < 1e-6 and ineq)
    rows = []
    E306c_ok = True
    E306e_ok = True
    for p in PHI0:
        for g in GAM[1:]:
            sc = np.array([r["D"] for r in get("sc", p, g)])
            pr = np.array([r["D"] for r in get("pres", p, g)])
            sm = np.array([r["D"] for r in get("smooth", p, g)])
            reld = float(np.max(np.abs(sc - pr) / pr))
            dif = sc - sm
            se = dif.std(ddof=1) / math.sqrt(len(dif))
            z = float(dif.mean() / se) if se > 0 else float("inf")
            tr = float(np.mean([r["transfer_per_osc"] for r in get("sc", p, g)]))
            rows.append(dict(phi0=p, gam=g, H0_over_m=get("sc", p, g)[0]["H0_over_m"], D_sc=sc.mean(), D_pres=pr.mean(),
                             D_smooth=sm.mean(), rel_sc_vs_pres=reld, z_osc_vs_smooth=z, transfer_per_osc=tr,
                             a_end=get("sc", p, g)[0]["a_end"]))
            if p <= 0.1 and reld >= 0.01:
                E306c_ok = False
            if not (z > 10):
                E306e_ok = False
    slopes = {}
    for g in GAM[1:]:
        xs = np.log([r["H0_over_m"] for r in rows if r["gam"] == g])
        ys = np.log([r["transfer_per_osc"] for r in rows if r["gam"] == g])
        slopes[str(g)] = float(np.polyfit(xs, ys, 1)[0])
    E306d = all(abs(s - 2) <= 0.7 for s in slopes.values())
    out = dict(experiment="E306", NK=NK, K=K.tolist(), AMP=AMP, TEND=TEND, rtol=RTOL, atol=ATOL,
               E306a_max_constraint=E306a, E306a=bool(E306a < 1e-6),
               E306b_max_component_residual=resid, E306b_budget_identity_max=budget, E306b_inequality=ineq, E306b=E306b,
               E306c=E306c_ok, E306d_slopes=slopes, E306d=E306d, E306e=E306e_ok, rows=rows,
               H41_1=bool(E306a < 1e-6 and E306b and E306e_ok), runs=R, wall_s=time.time() - t0)
    json.dump(out, open(OUT, "w"), indent=1, default=float)
    print(json.dumps({k: v for k, v in out.items() if k != "runs"}, indent=1, default=float))


if __name__ == "__main__":
    main()
