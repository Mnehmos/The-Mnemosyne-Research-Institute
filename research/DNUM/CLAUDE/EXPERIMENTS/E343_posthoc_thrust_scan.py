"""CLAUDE-DNUM E343-PH2 — POST HOC (not registered). Stability of the tether co-orbital equilibrium versus thrust-to-mass.
Start on a circular orbit at r = a_Io, leading Io by the analytic θ*(acc), co-moving with Io's mean motion; tether current
scaled to give tangential acceleration acc at Io's B. Integrate 2 yr (CR3BP + tether, same model as E343); report whether the
craft stays in 1:1 (|Δa|/a_Io < 1 %), the libration range, and the late-time power.
"""
import json, os, math, sys
import numpy as np
from scipy.integrate import solve_ivp
sys.path.insert(0, os.path.dirname(__file__))
import E342_tether_jacobi as T
from E343_posthoc_trapped import theta_star


def go(acc):
    T.I0 = acc * T.M / (T.LT * T.B_IO)               # current giving tangential acceleration acc at Io's field
    th = math.radians(theta_star(acc)); r0 = T.A_IO; v = T.N_IO * r0
    s0 = [r0 * math.cos(th), r0 * math.sin(th), -v * math.sin(th), v * math.cos(th), 0, 0, 0]
    def hit(t, s): xi, yi = T.io_pos(t); return math.hypot(s[0] - xi, s[1] - yi) - T.R_IO
    hit.terminal = True; Tend = 2 * 365.25 * T.DAY
    sol = solve_ivp(T.f3, (0, Tend), s0, method="DOP853", rtol=1e-11, atol=1e-6, max_step=3 * 3600.0, dense_output=True, events=hit)
    tt = np.linspace(0, sol.t[-1], 8001); Y = sol.sol(tt); r = np.hypot(Y[0], Y[1])
    E = 0.5 * (Y[2]**2 + Y[3]**2) - T.MU / r; a = -T.MU / (2 * E)
    lam = (np.arctan2(Y[1], Y[0]) - T.N_IO * tt + np.pi) % (2 * np.pi) - np.pi
    d = np.hypot(Y[0] - T.A_IO * np.cos(T.N_IO * tt), Y[1] - T.A_IO * np.sin(T.N_IO * tt))
    late = tt > 0.5 * tt[-1]
    Pel = np.polyfit(tt[late], Y[4][late], 1)[0] * T.M
    stay = bool(sol.t[-1] >= Tend * 0.999 and np.max(np.abs(a / T.A_IO - 1)) < 0.01)
    return dict(acc=acc, I_A=T.I0, theta_star_deg=math.degrees(th), survived_2yr=stay, t_end_day=sol.t[-1] / T.DAY, impact=bool(sol.t_events[0].size),
                lam_min_deg=float(np.degrees(lam.min())), lam_max_deg=float(np.degrees(lam.max())), min_dist_Io_km=float(d.min() / 1e3),
                max_da_over_a=float(np.max(np.abs(a / T.A_IO - 1))), P_el_late_kW=float(Pel / 1e3))


if __name__ == "__main__":
    accs = [3e-5, 1e-4, 1.835e-4, 3e-4, 1e-3, 3e-3, 1e-2]
    res = []
    for a in accs:
        r = go(a); res.append(r); print(json.dumps(r), flush=True)
    json.dump(dict(experiment="E343-PH2 (post hoc)", scan=res), open(os.path.join(T.ROOT, "DATA", "E343_posthoc_thrust_scan.json"), "w"), indent=1)
