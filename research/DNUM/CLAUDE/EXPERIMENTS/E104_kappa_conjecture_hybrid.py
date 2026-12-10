"""
CLAUDE-DNUM E104 — PR06.1 conjecture kappa_DEC = 4/(5 ln 5): verification of the single-shell derivation and a
search for admissible counterexamples among hybrid configurations (Verification Order 06 item 1).

Geometrized units, cavity radius R_c = 1, s = ln r, x = 2m/r, z = 8 pi r^2 p_r, u = 8 pi r^2 rho, v = 8 pi r^2 p_t.
Configuration (all DEC-admissible BY CONSTRUCTION, no penalty and no re-integration failure mode):
  flat cavity (r < 1) | inner thin shell at r = 1 (x: 0 -> x1, z: 0 -> z1) | smooth envelope on s in [0, S] with
  u = |z| + w, w = exp(spline) >= 0, v = u tanh(spline)  (=> u >= |z|, u >= |v|)  | outer thin shell at r = e^S
  (x: x_e -> x_+, z: z_e -> 0) | Schwarzschild vacuum.
Shells: Israel conditions 8 pi R sigma = 2(q- - q+), 8 pi R P = (2 - x+ + z+)/(2 q+) - (2 - x- + z-)/(2 q-), q = sqrt(1-x);
surface DEC |P| <= sigma imposed exactly (z1 is mapped into its feasible interval analytically; x_+ by a feasibility scan).
Lapse N is continuous across shells; ln D = -ln q_+(outer) + Int_env (x+z)/(2(1-x)) ds.
Proper mass: shells R(q- - q+); envelope dM_p/ds = (u/2) e^s / sqrt(1-x).
A  sympy: d kappa_shell/dD = (ln D - D + 1)/(D^2 ln^2 D) < 0; DEC shell limit D <= 5 (q >= 1/5); kappa_min = 4/(5 ln 5).
B  Analytic inner-shell feasible interval z1 in [(3q+1)(q-1), 6q - 5q^2 - 1].
C  Differential evolution over (x1, z1, S, 6+6 spline knots, x_+) from several seeds; families: free, tension-only envelope
   (z <= 0), pressure-only (z >= 0), stiff-marginal (u = |z| = |v|, w = 0+). Best candidates re-integrated at rtol 1e-12.
Unsuccessful searches are NOT proof (VO06 item 1).
FAILED METHOD (run 1, 2026-12-06, aborted after 56 min): the Nelder-Mead polish was unbounded and evaluate() did not check
bounds; out-of-bounds parameters encode DEC-violating inner shells (zf > 1: kappa 0.33-0.42) or an "outer" shell inside the
cavity (S < 0: kappa 0.29), i.e. spurious counterexamples, some below the proved bound 0.354. Fixed: evaluate() rejects
out-of-bounds input and the polish is bounded. Regression test: test_E104_evaluator_rejects_out_of_bounds.
FAILED METHOD (run 2, 2026-12-06, stopped after 3 h 02 min): the free, pressure and stiff jobs finished, but both tension jobs
were still evaluating their INITIAL population after 160-183 min. Cause: the hard clamp v <= 0 for z > 0 makes the envelope
ODE chatter across z = 0 (a sliding mode); RK45 crawls. pool.map held all results in memory, so the 7 finished jobs were lost.
Run 3 fixes: (i) tension uses the Filippov sliding value v = min(u tanh V, (u+z)(x+z)/(4(1-x))) for z >= 0 (continuous
limit of the clamp, DEC preserved since the min lies in [-u, u]); (ii) per-evaluation RHS budget (2e5 calls) -> rejected and
tallied as unresolved, never a candidate; (iii) results written per job to DATA/E104_partial_run3.jsonl.
Output: DATA/E104_kappa_conjecture_hybrid.json
"""
import json, os, sys, platform, time
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import differential_evolution, minimize
from multiprocessing import Pool
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
K = 6
RHS_BUDGET = 200000
UNRESOLVED = [0]


class _Budget(Exception):
    pass


KAPPA_SHELL = 4 / (5 * np.log(5))


def inner_z_interval(q):
    return (3 * q + 1) * (q - 1), 6 * q - 5 * q**2 - 1


def outer_shell(xe, ze, t):
    """Choose q+ in (0, qe] by fraction t among DEC-feasible values (scan). Returns (q+, feasible)."""
    qe = np.sqrt(1 - xe)
    qs = np.linspace(qe, 1e-4, 4000)
    P = (1 + qs**2) / (2 * qs) - (1 + qe**2 + ze) / (2 * qe)
    sig = 2 * (qe - qs)
    ok = np.abs(P) <= sig + 1e-13
    if not ok.any():
        return None
    idx = np.flatnonzero(ok)
    return qs[idx[min(int(t * len(idx)), len(idx) - 1)]]


def build(p, family):
    x1, zf, S = p[0], p[1], p[2]
    lw, th, t_out = p[3:3 + K], p[3 + K:3 + 2 * K], p[3 + 2 * K]
    q1 = np.sqrt(1 - x1)
    zlo, zhi = inner_z_interval(q1)
    if family == "tension":
        zhi = min(zhi, 0.0)
    if family == "pressure":
        zlo = max(zlo, 0.0)
    if zlo > zhi:
        return None
    z1 = zlo + zf * (zhi - zlo)
    return x1, z1, S, lw, th, t_out


def in_bounds(p):
    return all(lo <= float(v) <= hi for v, (lo, hi) in zip(p, bounds()))


def evaluate(p, family="free", rtol=1e-8, detail=False):
    if not in_bounds(p):          # fix (run 1 bug): out-of-bounds parameters encode DEC-violating or unphysical layouts
        return 10.0, None
    b = build(p, family)
    if b is None:
        return 10.0, None
    x1, z1, S, lw, th, t_out = b
    q1 = np.sqrt(1 - x1)
    Mp = 1 - q1
    if S > 1e-6:
        ss = np.linspace(0, S, K)
        Wf = CubicSpline(ss, lw); Vf = CubicSpline(ss, th)
        cnt = [0]

        def rhs(s, y):
            x, z, lnN, M = y
            w = 1e-9 if family == "stiff" else np.exp(np.clip(Wf(s), -30, 5))
            u = abs(z) + w
            v = u * np.tanh(Vf(s))
            one = 1 - x
            if family == "tension" and z >= 0:
                # Filippov sliding value on z = 0 (run 3 fix): the run-2 hard clamp v <= 0 for z > 0 chattered across z = 0.
                # v_s makes dz/ds = 0; min(u tanh V, v_s) lies in [-u, u] and equals the convex combination of the two sides.
                v = min(v, (u + z) * (x + z) / (4 * one))
            if family == "pressure" and z < 0:
                v = max(v, 0.0)
            cnt[0] += 1
            if cnt[0] > RHS_BUDGET:
                raise _Budget()
            return [u - x, 2 * v - (u + z) * (x + z) / (2 * one), (x + z) / (2 * one), 0.5 * u * np.exp(s) / np.sqrt(one)]
        # SEARCH RESTRICTION (PRS08 wording): x >= 0.9995 terminates the evaluation as UNRESOLVED, not inadmissible;
        # the band 0.9995 <= x < 1 was never explored by runs 1-3.
        hit = lambda s, y: 0.9995 - y[0]; hit.terminal = True
        try:
            sol = solve_ivp(rhs, (0, S), [x1, z1, 0.0, 0.0], rtol=rtol, atol=1e-12, events=hit, max_step=S / 200)
        except _Budget:
            UNRESOLVED[0] += 1
            return 10.0, None      # unresolved evaluation: rejected (never counted as a candidate), tallied per job
        if sol.status != 0:
            return 10.0, None
        xe, ze, lnNenv, Menv = sol.y[:, -1]
    else:
        xe, ze, lnNenv, Menv = x1, z1, 0.0, 0.0
    qp = outer_shell(xe, ze, t_out)
    if qp is None:
        return 10.0, None
    qe = np.sqrt(1 - xe)
    R = np.exp(S)
    Mp_tot = Mp + Menv + R * (qe - qp)
    lnD = -np.log(qp) + lnNenv
    if lnD <= 1e-6:
        return 10.0, None
    kap = Mp_tot / lnD
    if not detail:
        return kap, None
    return kap, dict(x1=x1, z1=z1, S=S, x_env_end=xe, z_env_end=ze, x_plus=1 - qp**2, lnD=lnD, D=float(np.exp(lnD)), Mp=Mp_tot,
                     Mp_inner_shell=Mp, Mp_envelope=Menv, Mp_outer_shell=R * (qe - qp), kappa=kap,
                     weighted_ratio=None)


def bounds():
    return [(0.0, 0.999), (0.0, 1.0), (0.0, 3.0)] + [(-12, 3)] * K + [(-4, 4)] * K + [(0.0, 1.0)]


def run(args):
    family, seed = args
    f = lambda p: evaluate(p, family)[0]
    t0 = time.time(); UNRESOLVED[0] = 0
    r = differential_evolution(f, bounds(), seed=seed, popsize=12, maxiter=150, tol=1e-10, polish=False, workers=1,
                               init="sobol", mutation=(0.5, 1.0), recombination=0.8)
    r2 = minimize(f, r.x, method="Nelder-Mead", bounds=bounds(), options=dict(maxiter=1500, xatol=1e-9, fatol=1e-12))
    best = r2.x if r2.fun < r.fun else r.x
    kap_fine, det = evaluate(best, family, rtol=1e-12, detail=True)
    return dict(family=family, seed=seed, kappa_search=float(min(r.fun, r2.fun)), kappa_fine=float(kap_fine), detail=det,
                params=[float(v) for v in best], seconds=time.time() - t0, unresolved_evaluations=UNRESOLVED[0])


if __name__ == "__main__":
    out = dict(experiment="E104", python=platform.python_version())
    D = sp.symbols("D", positive=True)
    kap = (1 - 1 / D) / sp.log(D)
    dk = sp.simplify(sp.diff(kap, D))
    out["A_single_shell"] = dict(dkappa_dD=str(sp.factor(dk)),
                                 claim_check=str(sp.simplify(dk - (sp.log(D) - D + 1) / (D**2 * sp.log(D)**2))),
                                 sign="ln D < D - 1 for D > 1 => dkappa/dD < 0",
                                 kappa_min=str(sp.nsimplify(kap.subs(D, 5))), kappa_min_value=float(kap.subs(D, 5)),
                                 PR06_widget=dict(x=0.8438, D=1 / np.sqrt(1 - 0.8438), kappa=float((1 - np.sqrt(1 - 0.8438)) / -np.log(np.sqrt(1 - 0.8438))),
                                                  P_over_sigma=float(((1 + (1 - 0.8438)) / (2 * np.sqrt(1 - 0.8438)) - 1) / (2 * (1 - np.sqrt(1 - 0.8438)))),
                                                  Mp_1m_MJup=float(2.99792458e8**2 / 6.67430e-11 * (1 - np.sqrt(1 - 0.8438)) / 1.89813e27)))
    q = sp.symbols("q", positive=True)
    out["B_inner_shell_interval"] = dict(z1_min=str(sp.factor(3 * q**2 - 2 * q - 1)), z1_max="6q - 5q^2 - 1",
                                         single_shell_feasible="z1 = 0 feasible iff 1/5 <= q <= 1")
    # sanity: the evaluator reproduces the single shell exactly
    p0 = [24 / 25, 0.0, 0.0] + [0.0] * (2 * K) + [0.0]
    zlo, zhi = inner_z_interval(0.2); p0[1] = (0 - zlo) / (zhi - zlo)
    out["B_sanity_single_shell"] = dict(kappa=evaluate(p0)[0], expected=KAPPA_SHELL)
    print(out["A_single_shell"], out["B_sanity_single_shell"], flush=True)
    jobs = [("free", 1), ("free", 2), ("free", 3), ("tension", 1), ("tension", 2), ("pressure", 1), ("pressure", 2), ("stiff", 1), ("stiff", 2)]
    part = os.path.join(ROOT, "DATA", "E104_partial_run3.jsonl")
    res = []
    with Pool(4) as pool, open(part, "w") as fp:          # run 3: results saved as each job finishes
        for r in pool.imap_unordered(run, jobs):
            res.append(r); fp.write(json.dumps(r, default=float) + "\n"); fp.flush()
            print("done", r["family"], r["seed"], r["kappa_fine"], round(r["seconds"]), r["unresolved_evaluations"], flush=True)
    res.sort(key=lambda r: jobs.index((r["family"], r["seed"])))
    for r in res:
        print(r["family"], r["seed"], r["kappa_fine"], flush=True)
    best = min(res, key=lambda r: r["kappa_fine"])
    out["C_search"] = res
    out["verdict"] = dict(kappa_shell=KAPPA_SHELL, best_found=best["kappa_fine"], best_family=best["family"],
                          counterexample=bool(best["kappa_fine"] < KAPPA_SHELL - 1e-6),
                          note="A search that does not beat the shell is not a proof of the conjecture.")
    json.dump(out, open(os.path.join(ROOT, "DATA", "E104_kappa_conjecture_hybrid.json"), "w"), indent=1, default=float)
    print(out["verdict"])
