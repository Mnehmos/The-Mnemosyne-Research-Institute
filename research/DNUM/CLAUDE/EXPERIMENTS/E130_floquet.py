"""
CLAUDE-DNUM E130 — one-cycle evolution operator and Floquet multipliers of perturbations in the periodic effective interior
(PRS12 / VO09 item 5).

Background (conformal time eta, A = 1): (a')^2 = a - a^2 - b/a^2,  a'' = 1/2 - a + b/a^3   (b = eps = rho/rho_c scale, E127b).
Perturbation: massless minimally coupled TEST scalar on the closed S^3 slices (as E109/E133), chi = a phi:
   chi'' + (n^2 - 1 - a''/a) chi = 0,   n = 1, 2, ...   (Hill equation with period eta_T).
Monodromy M_n over one full cycle (turnaround -> bounce -> turnaround). Wronskian conservation => det M_n = 1 (symplectic,
conservative, no dissipation introduced); multipliers lambda, 1/lambda; |tr M| > 2 exponentially unstable (parametric resonance),
|tr M| < 2 stable (phase rotation only), |tr M| = 2 marginal.

COMPETING HYPOTHESES / REJECTION CRITERIA (registered before running):
 H23  (principal) the periodic interior has identifiable resonance bands: some n with |tr M_n| > 2 separated by stable n.
 H23' (null) no instability bands: all |tr M_n| <= 2 (pure phase rotation).
 Checks: |det M - 1| < 1e-8; agreement of tr M between two integrator tolerances to 1e-6; classical-limit sanity: the kick
 int a''/a d eta across the bounce scales as b^(-1/6).
Output: DATA/E130_floquet.json
"""
import json, os
import numpy as np
from scipy.integrate import solve_ivp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


def a_max(b):
    from scipy.optimize import brentq
    return brentq(lambda a: a**3 - a**4 - b, 0.75, 1.0)


def monodromy(b, n, rtol=1e-11):
    am = a_max(b)
    def rhs(eta, y):
        a, ap = y[0], y[1]; app = 0.5 - a + b / a**3
        w2 = n * n - 1 - app / a
        return [ap, app, y[3], -w2 * y[2], y[5], -w2 * y[4]]
    ev = lambda eta, y: y[1]; ev.terminal = False; ev.direction = -1        # turnaround: a' crosses 0 downward
    eta_guess = 4 * np.pi
    sol = solve_ivp(rhs, (0, eta_guess), [am, 0, 1, 0, 0, 1], method="DOP853", rtol=rtol, atol=1e-14, events=ev, dense_output=False)
    # first downward crossing after leaving the start (skip eta ~ 0)
    te = [t for t in sol.t_events[0] if t > 1e-3]
    if not te:
        raise RuntimeError("no full cycle")
    T = te[0]
    s2 = solve_ivp(rhs, (0, T), [am, 0, 1, 0, 0, 1], method="DOP853", rtol=rtol, atol=1e-14)
    y = s2.y[:, -1]
    M = np.array([[y[2], y[4]], [y[3], y[5]]])
    return T, M, abs(y[0] - am) / am


def kick(b):
    """int a''/a d eta over one cycle (dominated by the bounce)"""
    am = a_max(b)
    rhs = lambda eta, y: [y[1], 0.5 - y[0] + b / y[0]**3, (0.5 - y[0] + b / y[0]**3) / y[0]]
    ev = lambda eta, y: y[1]; ev.direction = -1
    sol = solve_ivp(rhs, (0, 4 * np.pi), [am, 0, 0], method="DOP853", rtol=1e-11, atol=1e-14, events=ev)
    te = [t for t in sol.t_events[0] if t > 1e-3][0]
    s2 = solve_ivp(rhs, (0, te), [am, 0, 0], method="DOP853", rtol=1e-11, atol=1e-14)
    return float(s2.y[2, -1])


if __name__ == "__main__":
    out = dict(experiment="E130")
    res = {}
    for b in (1e-2, 1e-3, 1e-4, 1e-6):
        rows = []
        for n in list(range(1, 41)) + [60, 80, 120, 160]:
            T, M, back = monodromy(b, n)
            tr = float(np.trace(M)); det = float(np.linalg.det(M))
            lam = abs(tr) / 2 + np.sqrt(max(tr * tr / 4 - 1, 0))
            rows.append(dict(n=n, trace=tr, det_minus_1=det - 1, ln_multiplier=float(np.log(lam)) if lam > 1 else 0.0,
                             status="unstable" if abs(tr) > 2 + 1e-9 else ("marginal" if abs(abs(tr) - 2) <= 1e-9 else "stable"),
                             background_closure=back))
        unst = [r["n"] for r in rows if r["status"] == "unstable"]
        T, M2, _ = monodromy(b, 7, rtol=1e-9); T, M1, _ = monodromy(b, 7)
        res[str(b)] = dict(eta_period=T, kick_int_app_over_a=kick(b), unstable_n=unst, rows=rows,
                           max_det_dev=max(abs(r["det_minus_1"]) for r in rows),
                           tol_check_n7=float(abs(np.trace(M1) - np.trace(M2))),
                           max_ln_multiplier=max(r["ln_multiplier"] for r in rows))
        print(b, "eta_T %.4f" % T, "kick %.3f" % res[str(b)]["kick_int_app_over_a"], "unstable n:", unst[:25], "...",
              "max ln|lam| %.3f" % res[str(b)]["max_ln_multiplier"], "det dev %.1e" % res[str(b)]["max_det_dev"], flush=True)
    out["scan"] = res
    ks = [(float(b), v["kick_int_app_over_a"]) for b, v in res.items()]
    lb = np.log([k[0] for k in ks]); lk = np.log([abs(k[1]) for k in ks])
    out["kick_scaling_exponent"] = float(np.polyfit(lb, lk, 1)[0])
    has_bands = any(0 < len(v["unstable_n"]) < len(v["rows"]) for v in res.values())
    out["verdict"] = dict(H23=bool(has_bands), symplectic=bool(all(v["max_det_dev"] < 1e-8 for v in res.values())),
                          tolerance_check=bool(all(v["tol_check_n7"] < 1e-6 for v in res.values())))
    print(json.dumps(out["verdict"]), out["kick_scaling_exponent"])
    json.dump(out, open(os.path.join(ROOT, "DATA", "E130_floquet.json"), "w"), indent=1)
