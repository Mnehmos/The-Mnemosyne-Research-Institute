"""
CLAUDE-DNUM E112 — kappa_DEC = 4/(5 ln 5) for towers of vacuum-separated DEC thin shells (proof check; MATH/kappa_DEC_shell_towers_proof.md).

A  sympy: shell DEC between vacua  P - sigma = -(a-b)(5ab-1)/(2ab),  P + sigma = (a-b)(3ab+1)/(2ab)  =>  DEC iff ab >= 1/5.
B  sympy: concavity of F in b_i (second derivative -kappa0/b^2 - 2K <= 0); single-shell endpoints F(1/5) = F(1) = 0.
C  Saturated step: T(x, R) = R (x-1)/sqrt(5x) - kappa0 ln x >= 0 for R >= 6/5 on x in (1, 5) (grid) and the log-mean inequality
   (x-1)/ln x >= sqrt(x) (grid); R_2 >= 6/5.
D  Random towers n = 1..8 (gaps and shell parameters sampled; admissibility enforced inside the evaluator): no violation.
E  Guarded local optimisation for n = 2..5 (bounded gaps, strict b < a): optimum equals kappa0.
   FAILED METHOD recorded: the unguarded optimiser reported 0.4848 for n = 2 (round-off at R ~ 1.8e14 gives negative shell mass).
Output: DATA/E112_kappa_shell_towers.json
"""
import json, os, platform
import numpy as np
import sympy as sp
from scipy.optimize import minimize
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
K0 = 4 / (5 * np.log(5))
out = dict(experiment="E112", python=platform.python_version())
a, b, K, x = sp.symbols("a b K x", positive=True)
P = (1 + b**2) / (2 * b) - (1 + a**2) / (2 * a); sig = 2 * (a - b)
out["A_shell_DEC"] = dict(P_minus_sigma=str(sp.factor(sp.together(P - sig))), P_plus_sigma=str(sp.factor(sp.together(P + sig))),
                          check_minus=str(sp.simplify(P - sig + (a - b) * (5 * a * b - 1) / (2 * a * b))),
                          check_plus=str(sp.simplify(P + sig - (a - b) * (3 * a * b + 1) / (2 * a * b))))
k0 = sp.Rational(4, 5) / sp.log(5)
Fb = k0 * sp.log(b) - sp.Symbol("R", positive=True) * b + K * (1 - b**2)
F1 = 1 - b + k0 * sp.log(b)
out["B_concavity"] = dict(d2F_db2=str(sp.simplify(sp.diff(Fb, b, 2))), single_shell_F_at_1_5=str(sp.simplify(F1.subs(b, sp.Rational(1, 5)))),
                          single_shell_F_at_1=str(F1.subs(b, 1)))
xs = np.linspace(1 + 1e-9, 5, 400001)
out["C_saturated"] = dict(R2_min=float((24 / 25) / (4 / 5)), threshold_sqrt5_kappa0=float(np.sqrt(5) * K0),
                          min_T_at_R_6_5=float((1.2 * (xs - 1) / np.sqrt(5 * xs) - K0 * np.log(xs)).min()),
                          min_logmean_minus_geomean=float(((xs - 1) / np.log(xs) - np.sqrt(xs)).min()))


def tower(R_ratios, svals):
    R = 1.0; aa = 1.0; m = 0.0; Mp = 0.0; lnD = 0.0
    for i, s in enumerate(svals):
        if i > 0:
            R *= R_ratios[i - 1]; aa = np.sqrt(1 - 2 * m / R)
        if aa * aa <= 0.2:
            return None
        lo = 1 / (5 * aa); bb = lo + s * (aa - lo)
        if not (bb < aa) or aa * bb < 0.2 - 1e-14:
            return None
        Mp += R * (aa - bb); lnD += np.log(aa / bb); m = R * (1 - bb * bb) / 2
    return Mp, lnD


rng = np.random.default_rng(112); N = viol = 0; worst = np.inf
for _ in range(200000):
    n = int(rng.integers(1, 9))
    r = tower(np.exp(rng.uniform(0, 3, n)**2 / 3), rng.uniform(size=n)**rng.choice([0.2, 1, 5]))
    if r is None or r[1] < 1e-12:
        continue
    N += 1; worst = min(worst, r[0] / r[1] - K0); viol += (r[0] - K0 * r[1]) < -1e-12
out["D_random"] = dict(towers=N, violations=int(viol), min_kappa_minus_kappa0=float(worst))
opt = {}
for n in (2, 3, 4, 5):
    def f(p):
        g = np.abs(p[n:]);
        if np.any(g > 8):
            return 10.0
        r = tower(np.exp(g), 1 / (1 + np.exp(-np.clip(p[:n], -30, 30))))
        return 10.0 if r is None or r[1] < 1e-12 else r[0] / r[1]
    best = min((minimize(f, rng.normal(0, 2, 2 * n - 1), method="Nelder-Mead",
                         options=dict(maxiter=6000, xatol=1e-12, fatol=1e-15)) for _ in range(150)), key=lambda r: r.fun)
    opt[str(n)] = dict(kappa=float(best.fun), minus_kappa0=float(best.fun - K0))
out["E_guarded_optimum"] = opt
out["E_failed_method"] = ("unguarded optimiser (unbounded gaps, no b < a check) returned 0.48477 for n = 2: second shell at R ~ 1.8e14, "
                          "q- rounds to 1 and q+ above it, R(q- - q+) ~ -0.02 (negative proper mass). Not a counterexample.")
out["verdict"] = ("Theorem: every finite tower of vacuum-separated DEC thin shells around a flat cavity has M_p >= (4/(5 ln 5)) R_c ln D, "
                  "with equality only for the single saturated shell. Hybrid configurations with continuous envelopes remain open (E104).")
print(json.dumps(out, indent=1, default=float))
json.dump(out, open(os.path.join(ROOT, "DATA", "E112_kappa_shell_towers.json"), "w"), indent=1, default=float)
