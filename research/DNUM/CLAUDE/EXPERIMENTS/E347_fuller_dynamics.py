"""CLAUDE-DNUM E347 — tether co-orbital equilibrium in a fuller dynamical model (CP44 Track A; registered in
CLAUDE/VALIDATION/CP44_preregistration.md before any run).
Planar, Jupiter-centred. Jupiter J2, J4 (equatorial radial force) on the craft. Io on a prescribed precessing epicycle
(a, e = 0.0041) with J2/J4-corrected n and κ; Europa and Ganymede circular with corrected mean motions, Laplace-phased
(λ_I − 3λ_E + 2λ_G = 180°); direct + indirect terms for all three moons; tether force as E342 (current scaled to the
requested thrust/mass at Io's field). Recalled constants: J2 = 0.014696, J4 = −5.87e-4.
"""
import json, os, math, sys
import numpy as np
from scipy.integrate import solve_ivp
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(__file__))
import E342_tether_jacobi as T
from E343_posthoc_trapped import theta_star
J2, J4 = 0.014696, -5.87e-4; R = T.RJ; MU = T.MU


def nk(a):
    x = R / a; n2 = MU / a**3 * (1 + 1.5 * J2 * x**2 - 1.875 * J4 * x**4); k2 = MU / a**3 * (1 - 1.5 * J2 * x**2 + 5.625 * J4 * x**4)
    return math.sqrt(n2), math.sqrt(k2)


A_IO, E_IO = T.A_IO, 0.0041; N_I, K_I = nk(A_IO)
MOONS = dict(E=(6.711e8, 3.203e12), G=(1.0704e9, 9.888e12))
N_E = nk(MOONS["E"][0])[0]; N_G = nk(MOONS["G"][0])[0]
L0 = dict(I=0.0, E=0.0, G=math.pi / 2)            # λ_I − 3λ_E + 2λ_G = 180°


def io_pos(t):
    M = K_I * t; r = A_IO * (1 - E_IO * math.cos(M)); lam = L0["I"] + N_I * t + 2 * E_IO * (N_I / K_I) * math.sin(M)
    return r * math.cos(lam), r * math.sin(lam), lam


def moon_pos(m, t):
    a = MOONS[m][0]; lam = L0[m] + (N_E if m == "E" else N_G) * t; return a * math.cos(lam), a * math.sin(lam)


def f(t, s):
    x, y, vx, vy = s[:4]; r = math.hypot(x, y); q = R / r
    g = -MU / r**3 * (1 + 1.5 * J2 * q**2 - 1.875 * J4 * q**4)
    Ft, P, _ = T.tether(x, y, vx, vy)
    ax = g * x + Ft / T.M * (-y / r); ay = g * y + Ft / T.M * (x / r)
    xi, yi, _ = io_pos(t)
    for (mx, my, mu) in ((xi, yi, T.MU_IO), (*moon_pos("E", t), MOONS["E"][1]), (*moon_pos("G", t), MOONS["G"][1])):
        dx, dy = x - mx, y - my; d3 = (dx * dx + dy * dy) ** 1.5; rm3 = (mx * mx + my * my) ** 1.5
        ax += -mu * dx / d3 - mu * mx / rm3; ay += -mu * dy / d3 - mu * my / rm3
    return [vx, vy, ax, ay, P / T.M]


def go(acc):
    T.I0 = acc * T.M / (T.LT * T.B_IO)
    th = math.radians(theta_star(acc)); xi, yi, li = io_pos(0.0); lam = li + th; r0 = A_IO; v = N_I * r0
    s0 = [r0 * math.cos(lam), r0 * math.sin(lam), -v * math.sin(lam), v * math.cos(lam), 0.0]
    def hit(t, s): xi, yi, _ = io_pos(t); return math.hypot(s[0] - xi, s[1] - yi) - T.R_IO
    hit.terminal = True; Tend = 5 * 365.25 * T.DAY
    sol = solve_ivp(f, (0, Tend), s0, method="DOP853", rtol=1e-11, atol=1e-6, max_step=3 * 3600.0, dense_output=True, events=hit)
    tt = np.linspace(0, sol.t[-1], 20001); Y = sol.sol(tt); r = np.hypot(Y[0], Y[1])
    lio = np.array([io_pos(t)[2] for t in tt]); lam = (np.arctan2(Y[1], Y[0]) - lio + np.pi) % (2 * np.pi) - np.pi
    late = tt > 0.6 * tt[-1]
    survived = bool(sol.t[-1] >= Tend * 0.999 and np.max(np.abs(r / A_IO - 1)) < 0.01 and np.degrees(lam).min() > 0 and np.degrees(lam).max() < 60)
    Pel = np.polyfit(tt[late], Y[4][late], 1)[0] * T.M
    return dict(acc=acc, theta_star_CR3BP_deg=math.degrees(th), survived_5yr=survived, t_end_day=sol.t[-1] / T.DAY, impact=bool(sol.t_events[0].size),
                lam_min_deg=float(np.degrees(lam.min())), lam_max_deg=float(np.degrees(lam.max())), lam_late_mean_deg=float(np.degrees(lam[late].mean())),
                max_dr_over_a=float(np.max(np.abs(r / A_IO - 1))), P_el_late_kW=float(Pel / 1e3), Eel_MWh_per_t=float(Y[4][-1] * T.M / 3.6e9))


if __name__ == "__main__":
    with Pool(2) as p: res = p.map(go, [1.835e-4, 5e-4])
    a, b = res
    out = dict(experiment="E347", J2=J2, J4=J4, n_Io=N_I, kappa_Io=K_I, n_Io_CR3BP=T.N_IO, runs=res,
               E347a=bool(a["survived_5yr"] and b["survived_5yr"]), E347b=bool(abs(a["lam_late_mean_deg"] - 23.55) < 3))
    out["H44_1"] = bool(out["E347a"] and out["E347b"])
    json.dump(out, open(os.path.join(T.ROOT, "DATA", "E347_fuller_dynamics.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))
