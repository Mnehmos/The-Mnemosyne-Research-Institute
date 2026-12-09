"""CLAUDE-DNUM E342c-PH — POST HOC (not registered). The registered E342c controller (thrust-arc current only) saturated
at κ_out = 1 because braking near periapsis dominated, so orbital energy was not held (ΔE = −0.50 E_el). This post-hoc
run uses a two-sided per-orbit controller (reduce κ_in if ΔE < 0, κ_out if ΔE > 0) to test D3 at (nearly) constant E.
"""
import json, os, math, sys
import numpy as np
from scipy.integrate import solve_ivp
sys.path.insert(0, os.path.dirname(__file__))
from E342_tether_jacobi import f2, E2, CJ, Lz, Lq, MU, RJ, RS, OM, DAY, ROOT


def run(a=4 * RJ, q=1.6 * RJ, g=0.5):
    e = 1 - q / a; vp = math.sqrt(MU * (1 + e) / q)
    s = np.array([q, 0.0, 0.0, vp, 0.0]); s0 = s.copy(); t = 0.0; kin = kout = 1.0; hist = []
    peri = lambda t, s, *a: s[0] * s[2] + s[1] * s[3]; peri.direction = 1
    while t < 2000 * DAY:
        Eb, Gb = E2(s), s[4]
        sol = solve_ivp(f2, (t, t + 400 * DAY), s, args=(kin, kout), method="DOP853", rtol=1e-11, atol=1e-6, events=peri, max_step=3600.0)
        te = [i for i, x in enumerate(sol.t_events[0]) if x > t + 3600]
        if not te: break
        k = te[0]; t = sol.t_events[0][k]; s = sol.y_events[0][k]
        dE, dG = E2(s) - Eb, s[4] - Gb; rq = math.hypot(s[0], s[1])
        hist.append(dict(t_day=t / DAY, q_RJ=rq / RJ, a_RJ=-MU / (2 * E2(s)) / RJ, kin=kin, kout=kout, dE=dE, Egen=dG))
        if dG > 0:
            if dE < 0: kin = min(1.0, max(0.0, kin * (1 + g * dE / dG))); kout = min(1.0, kout * 1.05)
            else: kout = min(1.0, max(0.0, kout * (1 - g * dE / dG))); kin = min(1.0, kin * 1.05)
        if rq >= RS: break
    Eel = s[4]; dE = E2(s) - E2(s0); af = -MU / (2 * E2(s))
    return dict(n_orbits=len(hist), t_end_day=t / DAY, q_final_over_rs=hist[-1]["q_RJ"] * RJ / RS, a0_RJ=a / RJ, a_final_RJ=af / RJ,
                Eel_J_per_kg=Eel, dE_over_Eel=dE / Eel, bound_const_E_J_per_kg=OM * (Lq(a, RS) - Lz(s0)),
                ratio_to_const_E_bound=Eel / (OM * (Lq(a, RS) - Lz(s0))), identity_rel=abs(CJ(s) - CJ(s0) + Eel) / Eel,
                hist=hist[:: max(1, len(hist) // 100)])


if __name__ == "__main__":
    r = run(); json.dump(dict(experiment="E342c-PH (post hoc)", **r), open(os.path.join(ROOT, "DATA", "E342_posthoc_two_sided.json"), "w"), indent=1)
    print(json.dumps({k: v for k, v in r.items() if k != "hist"}, indent=1))
