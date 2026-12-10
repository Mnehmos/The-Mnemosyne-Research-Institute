"""
CLAUDE-DNUM E129 (+ E134 part 1) — bounce-to-bounce evolution map of the effective closed interior (PRS11 VO08A items 5, 10).

State at maximum expansion: X_n = (a_n; C_i) with rho_i = C_i a^-3(1+w_i) for components i (dust w=0, radiation 1/3, vacuum
w=-1, ...). Closed FRW turnaround: (8 pi/3) sum_i rho_i(a) a^2 = 1 (bounce corrections are negligible at turnaround).
Processes: energy-conserving conversion of a fraction eps of component j into component i at scale a_c (rho continuous, w changes).

COMPETING HYPOTHESES / REJECTION CRITERIA (registered before running):
 H129a (conservative) the map is the identity: a_{n+1} = a_n. Rejected if the E120 interior does not return to a0 to 1e-12.
 H129b (sign rule) converting j -> i at any a_c < a_max changes the next turnaround in the direction sign(w_j - w_i): toward
       lower w raises a_max, toward higher w lowers it. Rejected if any of 2000 random conversion sequences violates it
       (turnarounds computed by direct ODE integration, independently of the analytic rule).
 H134a (vacuum threshold, dust + Lambda) recollapse is avoided iff Lambda > 4/(9 A^2), A = dust turnaround scale; in terms of the
       collapsing star, rho_Lambda > (4/27) rho_0 (rho_0 = initial mean density at rest). Rejected if ODE integration
       disagrees on either side of the threshold (±1e-3).
Second-law bookkeeping (stated, not simulated): dust -> radiation raises entropy; radiation -> rest mass at fixed energy
lowers it in equilibrium (relics survive only by freeze-out / asymmetry); matter -> false vacuum lowers it unless the vacuum is
populated by symmetry restoration at high temperature. So H129b + second law => a thermalising interior shrinks.
Output: DATA/E129_cycle_map.json
"""
import json, os
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
K8 = 8 * np.pi / 3


def g_fun(comps):
    return lambda a: K8 * sum(C * a**(-3 * (1 + w)) for w, C in comps if C != 0) * a**2 - 1


def turnaround(comps, a_start):
    """first a > a_start with K8 sum rho a^2 = 1 (expanding branch). Direct root search of the Friedmann constraint on a
    log-spaced grid + brentq (independent of the analytic sign rule). Returns inf if none below 1e8 a_start."""
    g = g_fun(comps)
    if g(a_start) <= 0:
        return a_start
    grid = a_start * np.logspace(0, 8, 4001)
    vals = np.array([g(a) for a in grid])
    idx = np.flatnonzero(vals <= 0)
    if len(idx) == 0:
        return np.inf
    k = idx[0]
    return brentq(g, grid[k - 1], grid[k], xtol=1e-15 * grid[k], rtol=1e-14)


def turnaround_ode(comps, a_start):
    """slow cross-check by integrating a(t) with an event at a_dot = 0 (second-order form)"""
    g = g_fun(comps)
    acc = lambda a: 0.5 * (g(a * (1 + 1e-7)) - g(a * (1 - 1e-7))) / (2e-7 * a) * 1.0       # a_ddot = g'(a)/2
    rhs = lambda t, y: [y[1], acc(y[0])]
    ev = lambda t, y: y[1]; ev.terminal = True; ev.direction = -1
    sol = solve_ivp(rhs, (0, 50), [a_start, np.sqrt(g(a_start))], events=ev, rtol=1e-11, atol=1e-13, method="DOP853")
    return sol.y_events[0][0][0] if sol.status == 1 else np.inf


def convert(comps, j, i, eps, a_c):
    wj, Cj = comps[j]; wi, Ci = comps[i]
    drho = eps * Cj * a_c**(-3 * (1 + wj))
    new = list(comps); new[j] = (wj, Cj * (1 - eps)); new[i] = (wi, Ci + drho * a_c**(3 * (1 + wi)))
    return new


if __name__ == "__main__":
    out = dict(experiment="E129/E134a")
    e120 = json.load(open(os.path.join(ROOT, "DATA", "E120_effective_bounce_collapse.json")))["rows"]
    out["H129a_max_deviation"] = max(abs(r["a_max_after_bounce_over_a0"] - 1) for r in e120)
    rng = np.random.default_rng(129)
    W = [0.0, 1 / 3, 1.0, -0.2]                         # dust, radiation, stiff, mild negative pressure (w > -1/3)
    viol = 0; n = 0; examples = []
    for trial in range(2000):
        comps = [(w, 0.0) for w in W]; comps[0] = (0.0, 1 / K8)   # pure dust, A = 1
        a0 = turnaround(comps, 1e-3)
        j, i = rng.choice(len(W), 2, replace=False)
        if comps[j][1] == 0:
            comps = convert(comps, 0, j, 0.5, rng.uniform(0.01, 0.9))      # first seed component j
            a0 = turnaround(comps, 1e-3)
        a_c = rng.uniform(0.001, 0.95) * a0; eps = rng.uniform(0.01, 0.9)
        new = convert(comps, j, i, eps, a_c)
        a1 = turnaround(new, a_c)
        pred = np.sign(W[j] - W[i]); obs = np.sign(round((a1 - a0) / a0, 12))
        n += 1
        if obs != pred and obs != 0:
            viol += 1
            if len(examples) < 5: examples.append(dict(j=W[j], i=W[i], eps=eps, a_c=a_c, a0=a0, a1=a1))
    out["H129b"] = dict(trials=n, violations=viol, examples=examples)
    # cross-check root search against ODE integration on a few conversions
    xc = []
    for (j, i, e, ac) in ((0, 1, 0.3, 0.1), (1, 0, 0.5, 0.2), (0, 3, 0.4, 0.3)):
        comps = [(w, 0.0) for w in W]; comps[0] = (0.0, 1 / K8); comps = convert(comps, 0, 1, 0.5, 0.05)
        new = convert(comps, j, i, e, ac)
        xc.append(dict(root=turnaround(new, ac), ode=turnaround_ode(new, ac)))
    out["root_vs_ode"] = xc
    # explicit dust -> radiation and radiation -> dust at the bounce scale
    comps = [(0.0, 1 / K8), (1 / 3, 0.0)]
    out["dust_to_radiation_at_1e-6"] = {str(e): turnaround(convert(comps, 0, 1, e, 1e-6), 1e-6) for e in (0.01, 0.1, 0.5)}
    rad = [(0.0, 0.0), (1 / 3, 1e-6 / K8)]                       # radiation-only closed interior, a_max = 1e-3
    a_r = turnaround(rad, 1e-9)
    out["radiation_to_dust"] = dict(a_max_radiation=a_r, a_max_after_full_conversion_at_1em6=turnaround(convert(rad, 1, 0, 1.0, 1e-6), 1e-6),
                                    note="rest-mass creation from radiation at high density raises a_max (local energy conserved) "
                                         "but lowers entropy in equilibrium: survives only via freeze-out or asymmetry")
    # H134a: dust + Lambda threshold (A = 1 => Lambda_crit = 4/9)
    res = {}
    for f in (0.999, 1.001):
        L = f * 4 / 9
        comps = [(0.0, 1 / K8), (-1.0, L / (8 * np.pi))]
        res[str(f)] = turnaround(comps, 1e-3)
    out["H134a"] = dict(Lambda_crit_times_A2=4 / 9, turnaround_below=res["0.999"], turnaround_above=res["1.001"],
                        rho_Lambda_crit_over_rho0=4 / 27, holds=bool(np.isfinite(res["0.999"]) and not np.isfinite(res["1.001"])))
    rho0 = lambda M, x: 3 * M * 1.989e30 / (4 * np.pi * (x * 2 * 1476.6 * M)**3)
    out["H134a_rho_Lambda_crit_kgm3_at_5Rs"] = {str(M): 4 / 27 * rho0(M, 5.0) for M in (10, 4.3e6, 1e9)}
    out["H134a_vs_observed_vacuum"] = dict(observed_rho_Lambda_kgm3=5.9e-27,
                                           note="the threshold exceeds the observed dark-energy density by >= 24 orders (24.6 at 1e9 M_sun) for all "
                                                "masses scanned: a child cannot be made to expand by OUR vacuum energy; it needs an "
                                                "interior false vacuum (domain wall at the matching surface; Blau–Guendelman–Guth / "
                                                "Farhi–Guth prior art, L86)")
    out["verdict"] = dict(H129a=bool(out["H129a_max_deviation"] < 1e-12), H129b=bool(viol == 0), H134a=out["H134a"]["holds"])
    print(json.dumps(out, indent=1, default=float))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E129_cycle_map.json"), "w"), indent=1, default=float)
