"""CLAUDE-DNUM E347-PH — POST HOC (not registered). The registered E347 runs failed (H44-1 F). This ablation switches the
added physics on one piece at a time to find the cause: (0) CR3BP baseline, (1) + J2/J4, (2) + Io eccentricity,
(3) + Europa, (4) + Ganymede (= E347). Same integrator, 5 yr, thrust/mass 1.835e-4 and 5e-4 m/s². Also reports the
time series of r/a and lead angle (decimated) for the full model."""
import json, os, math, sys
import numpy as np
from scipy.integrate import solve_ivp
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(__file__))
import E342_tether_jacobi as T
import E347_fuller_dynamics as F
from E343_posthoc_trapped import theta_star


def make(level):
    j = level >= 1; ecc = 0.0041 if level >= 2 else 0.0; useE = level >= 3; useG = level >= 4
    nI, kI = F.nk(F.A_IO) if j else (T.N_IO, T.N_IO)
    nE = F.nk(F.MOONS["E"][0])[0]; nG = F.nk(F.MOONS["G"][0])[0]
    def io(t):
        M = kI * t; r = F.A_IO * (1 - ecc * math.cos(M)); lam = nI * t + 2 * ecc * (nI / kI) * math.sin(M); return r * math.cos(lam), r * math.sin(lam), lam
    def f(t, s):
        x, y, vx, vy = s[:4]; r = math.hypot(x, y); q = F.R / r
        g = -F.MU / r**3 * ((1 + 1.5 * F.J2 * q**2 - 1.875 * F.J4 * q**4) if j else 1.0)
        Ft, P, _ = T.tether(x, y, vx, vy); ax = g * x + Ft / T.M * (-y / r); ay = g * y + Ft / T.M * (x / r)
        bodies = [(*io(t)[:2], T.MU_IO)]
        if useE: bodies.append((F.MOONS["E"][0] * math.cos(nE * t), F.MOONS["E"][0] * math.sin(nE * t), F.MOONS["E"][1]))
        if useG: bodies.append((F.MOONS["G"][0] * math.cos(math.pi / 2 + nG * t), F.MOONS["G"][0] * math.sin(math.pi / 2 + nG * t), F.MOONS["G"][1]))
        for (mx, my, mu) in bodies:
            dx, dy = x - mx, y - my; d3 = (dx * dx + dy * dy) ** 1.5; rm3 = (mx * mx + my * my) ** 1.5
            ax += -mu * dx / d3 - mu * mx / rm3; ay += -mu * dy / d3 - mu * my / rm3
        return [vx, vy, ax, ay, P / T.M]
    return f, io, nI


def go(args):
    level, acc = args
    T.I0 = acc * T.M / (T.LT * T.B_IO); f, io, nI = make(level)
    th = math.radians(theta_star(acc)); lam0 = io(0)[2] + th; r0 = F.A_IO; v = nI * r0
    s0 = [r0 * math.cos(lam0), r0 * math.sin(lam0), -v * math.sin(lam0), v * math.cos(lam0), 0.0]
    def hit(t, s): xi, yi, _ = io(t); return math.hypot(s[0] - xi, s[1] - yi) - T.R_IO
    hit.terminal = True; Tend = 5 * 365.25 * T.DAY
    sol = solve_ivp(f, (0, Tend), s0, method="DOP853", rtol=1e-11, atol=1e-6, max_step=3 * 3600.0, dense_output=True, events=hit)
    tt = np.linspace(0, sol.t[-1], 4001); Y = sol.sol(tt); r = np.hypot(Y[0], Y[1])
    lio = np.array([io(t)[2] for t in tt]); lam = np.degrees((np.arctan2(Y[1], Y[0]) - lio + np.pi) % (2 * np.pi) - np.pi)
    ok = bool(sol.t[-1] >= Tend * 0.999 and np.max(np.abs(r / F.A_IO - 1)) < 0.01 and lam.min() > 0 and lam.max() < 60)
    i_dr = int(np.argmax(np.abs(r / F.A_IO - 1)))
    return dict(level=level, acc=acc, survived=ok, lam_min=float(lam.min()), lam_max=float(lam.max()), max_dr=float(np.max(np.abs(r / F.A_IO - 1))),
                t_of_max_dr_day=float(tt[i_dr] / T.DAY), series=dict(t_day=(tt[::20] / T.DAY).tolist(), r_over_a=(r[::20] / F.A_IO).tolist(), lam_deg=lam[::20].tolist()))


if __name__ == "__main__":
    jobs = [(lv, a) for a in (1.835e-4, 5e-4) for lv in range(5)]
    with Pool(4) as p: res = p.map(go, jobs)
    json.dump(dict(experiment="E347-PH (post hoc ablation)", levels=["CR3BP", "+J2J4", "+Io ecc", "+Europa", "+Ganymede"], runs=res),
              open(os.path.join(T.ROOT, "DATA", "E347_posthoc_ablation.json"), "w"), indent=1)
    for r in res: print(r["level"], r["acc"], r["survived"], round(r["lam_min"], 1), round(r["lam_max"], 1), round(r["max_dr"], 4), round(r["t_of_max_dr_day"], 1))
