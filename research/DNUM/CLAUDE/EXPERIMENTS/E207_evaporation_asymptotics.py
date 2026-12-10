"""
CLAUDE-DNUM E207 — general near-extremal evaporation asymptotics (VO16 E207).

eps = M/M_ext - 1, kappa_± ∝ eps^{1/2} (E194c, exact quartic). Luminosity law P = C kappa_+^q (horizon area fixed at A_ext to
leading order). Mass-gap ODE M_ext d eps/dt = -C kappa_+^q; accumulated inner-horizon blueshift N(t) = ∫ kappa_- dt.
WHAT E196 ACTUALLY TESTED: 'area' law sigma_SB A_+ T^4 and 'geo' law u(T) pi b_c^2 — both q = 4 (2 photon-like dof, no
greybody factor). Nothing else was tested in CP32.
PRE-REGISTERED:
 E207a  sympy: d eps/dt = -c eps^{q/2}: q > 2 => eps ~ ((q-2) c t/2)^{-2/(q-2)}; q = 2 => eps = eps0 e^{-c t};
        q < 2 => eps reaches 0 at finite t_* = 2 eps0^{1-q/2}/((2-q) c).
 E207b  N = ∫ eps^{1/2} dt diverges as t -> inf iff q >= 3 (log at q = 3); for q < 3 it converges (q < 2: finite at t_*).
 E207c  numerics with the EXACT quartic kappa_±(mu) (mpmath roots) and P = A_+ kappa_+^q: late-time slopes of ln eps vs ln t
        equal -2/(q-2) within 3 % for q in {4, 6, 8}; q = 2 decays exponentially (ln eps linear in t, R^2 > 0.999);
        N(t) converges for q in {2, 2.5} (relative growth over the last decade of t below 1e-3) and diverges for q in {3, 4}.
 E207d  REPORTED: for q < 3 the converged N_inf compared with the s-wave budget B(eps) (E195), which grows ~ (1/2) ln(1/eps):
        in such models B eventually exceeds N (the E196 'evaporation never outruns the instability' conclusion is q-dependent).
 E207e  greybody assignment (recalled, not derived; Page 1976, Das–Gibbons–Mathur 1997, Starobinsky–Churilov, Iliesiu–Turiaci
        2020 — unread): 4-D low-frequency absorption sigma(omega) -> A for spin 0 (q = 4); finite for spin 1/2 (q = 4);
        ∝ (omega M)^2 for spin 1 (q = 6); ∝ (omega M)^4 for spin 2 (q = 8); massive species e^{-m/T} (faster than any power).
        1+1 (s-wave CFT / reduced-dimensional) emission P ∝ T^2 (q = 2) — NOT a 4-D greybody result. So every 4-D species
        listed has q >= 4 (blueshift diverges); only reduced-dimensional laws give convergence.
Output: DATA/E207_evaporation_asymptotics.json
"""
import json, os, math
import numpy as np
import sympy as sp
import mpmath as mp
import sys

sys.path.insert(0, os.path.dirname(__file__))
import E193_196_exact_extremality as X

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
mp.mp.dps = 40


def e207a_b():
    t, c, e0, q = sp.symbols("t c epsilon0 q", positive=True)
    res = {}
    for qq in (sp.Rational(5, 2), 3, 4, 6, 8):
        sol = (e0**(1 - qq / 2) + (qq / 2 - 1) * c * t)**(-1 / (qq / 2 - 1))
        ok = sp.simplify(sp.diff(sol, t) + c * sol**(qq / 2)) == 0 and sp.simplify(sol.subs(t, 0) - e0) == 0
        Nt = sp.integrate(sp.sqrt(sol), (t, 0, sp.oo))
        res[str(qq)] = dict(solution_ok=bool(ok), late_exponent=str(-1 / (qq / 2 - 1)), N_infinite=bool(Nt == sp.oo), N=str(Nt))
    sol2 = e0 * sp.exp(-c * t)
    res["2"] = dict(solution_ok=bool(sp.simplify(sp.diff(sol2, t) + c * sol2) == 0),
                    N=str(sp.simplify(sp.integrate(sp.sqrt(sol2), (t, 0, sp.oo)))), N_infinite=False)
    q1 = sp.Rational(3, 2)
    sol1 = (e0**(1 - q1 / 2) - (1 - q1 / 2) * c * t)**(1 / (1 - q1 / 2))
    tstar = sp.solve(sp.Eq(e0**(1 - q1 / 2) - (1 - q1 / 2) * c * t, 0), t)[0]
    res["3/2"] = dict(solution_ok=bool(sp.simplify(sp.diff(sol1, t) + c * sol1**q1) == 0), t_star=str(tstar),
                      t_star_matches=bool(sp.simplify(tstar - 2 * e0**(1 - q1 / 2) / ((2 - q1) * c)) == 0))
    return res


def kap(eps):
    mu = 1 + mp.mpf(eps)
    b = mp.mpf(27) / (16 * mu**2)
    rs = sorted([mp.re(z) for z in mp.polyroots([1, -2, 0, 0, b], maxsteps=500, extraprec=300) if abs(mp.im(z)) < mp.mpf(10)**-30 and mp.re(z) > 0])
    xm, xp = rs[0], rs[-1]
    # units M_ext = 1 (geometric): M = mu, kappa = |2x - 3|/(x^2 M)
    return abs(2 * xm - 3) / (xm**2 * mu), abs(2 * xp - 3) / (xp**2 * mu), 4 * mp.pi * (xp * mu)**2


def track(q, eps0=1.0, eps_min=1e-14, n=500):
    eps = np.geomspace(eps0, eps_min, n)
    K = [kap(e) for e in eps]
    km = np.array([float(k[0]) for k in K]); kp = np.array([float(k[1]) for k in K]); A = np.array([float(k[2]) for k in K])
    P = A * kp**q
    dt = -np.diff(eps) / (0.5 * (P[1:] + P[:-1]))       # M_ext = 1
    t = np.concatenate([[0], np.cumsum(dt)])
    N = np.concatenate([[0], np.cumsum(0.5 * (km[1:] + km[:-1]) * dt)])
    return eps, t, N


if __name__ == "__main__":
    out = dict(experiment="E207")
    out["E207ab_symbolic"] = e207a_b(); print(out["E207ab_symbolic"], flush=True)
    num = {}
    for q in (2.0, 2.5, 3.0, 4.0, 6.0, 8.0):
        eps, t, N = track(q)
        late = slice(350, 500)
        if q > 2:
            slope = float(np.polyfit(np.log(t[late]), np.log(eps[late]), 1)[0])
            exp_lin_R2 = None
        else:
            slope = None
            pf = np.polyfit(t[late], np.log(eps[late]), 1); pred = np.polyval(pf, t[late])
            exp_lin_R2 = float(1 - np.sum((np.log(eps[late]) - pred)**2) / np.sum((np.log(eps[late]) - np.log(eps[late]).mean())**2))
        # convergence of N: relative growth over the last decade of t
        i10 = np.searchsorted(t, t[-1] / 10)
        relgrowth = float((N[-1] - N[i10]) / N[-1])
        num[str(q)] = dict(q=q, late_slope=slope, predicted=(-2 / (q - 2) if q > 2 else None), exp_R2=exp_lin_R2,
                           t_end=float(t[-1]), N_end=float(N[-1]), N_rel_growth_last_decade=relgrowth,
                           eps=eps[::25].tolist(), t=t[::25].tolist(), N=N[::25].tolist())
        print(q, slope, exp_lin_R2, t[-1], N[-1], relgrowth, flush=True)
    out["E207c_numeric"] = num
    # E207d: budget vs converged N for q < 3 at rho_c = rho_P and 1e-20 rho_P (N in units where M_ext = 1 -> dimensionless e-folds
    # since kappa*t is dimensionless). B(eps) from E195 (exact).
    comp = []
    for rf in (1.0, 1e-20):
        for e in (1e-2, 1e-4, 1e-6, 1e-8, 1e-10, 1e-12):
            B = X.budget(1 + e, rf * X.rhoP)["B_exact"]
            comp.append(dict(rho_over_rhoP=rf, eps=e, B=B, N_inf_q2=num["2.0"]["N_end"], N_inf_q2p5=num["2.5"]["N_end"]))
    out["E207d_budget_vs_N"] = comp
    out["E207e_greybody"] = {"spin 0": 4, "spin 1/2": 4, "spin 1": 6, "spin 2": 8, "massive": "faster than any power",
                             "1+1 / s-wave CFT (reduced-dimensional)": 2,
                             "E196 implemented": "q = 4 only (area sigma_SB A T^4; geometric-optics u(T) pi b_c^2)",
                             "source status": "recalled, unread; low-frequency greybody limits are standard results but not derived here"}
    s = out["E207ab_symbolic"]
    v = dict(E207a=bool(all(s[k]["solution_ok"] for k in s) and s["3/2"]["t_star_matches"]),
             E207b=bool(s["3"]["N_infinite"] and s["4"]["N_infinite"] and s["6"]["N_infinite"] and not s["5/2"]["N_infinite"] and not s["2"]["N_infinite"]),
             E207c=bool(all(abs(num[str(q)]["late_slope"] / (-2 / (q - 2)) - 1) < 0.03 for q in (4.0, 6.0, 8.0))
                        and num["2.0"]["exp_R2"] > 0.999
                        and num["2.0"]["N_rel_growth_last_decade"] < 1e-3 and num["2.5"]["N_rel_growth_last_decade"] < 1e-3
                        and num["3.0"]["N_rel_growth_last_decade"] > 1e-2 and num["4.0"]["N_rel_growth_last_decade"] > 1e-2),
             E207d_reported=True, E207e_recalled=True)
    out["verdict"] = v; print(json.dumps(v))
    json.dump(out, open(os.path.join(ROOT, "DATA", "E207_evaporation_asymptotics.json"), "w"), indent=1, default=float)
