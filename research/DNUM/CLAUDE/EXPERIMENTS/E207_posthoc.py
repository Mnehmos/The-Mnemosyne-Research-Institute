"""
CLAUDE-DNUM E207 POST HOC (labelled; the registered E207a and E207c failures are kept).
 P1 (E207a): the registered sympy check built the exponent as -1/(qq/2 - 1) with qq a Python int, producing a FLOAT exponent
     (e.g. -0.6666…) that sympy cannot simplify to zero; the q = 3/2 check likewise used a float 1/(1 - q1/2) inside powers.
     Code defect, not a mathematical failure. Re-run with exact Rational exponents.
 P2 (E207c): the registered convergence criterion ('relative growth of N over the last decade of t < 1e-3') is
     mis-specified for q = 2, where eps decays exponentially and the whole approach happens within one decade of t.
     Convergence is measured instead in eps: |N(eps = 1e-10) - N(eps = 1e-14)| / N(1e-14) < 1e-3, for q = 2 and 2.5,
     and > 1e-2 for q = 3 and 4 (divergent cases), using the same exact-geometry tracks.
"""
import json, os, sys
import numpy as np
import sympy as sp
sys.path.insert(0, os.path.dirname(__file__))
from E207_evaporation_asymptotics import track
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
P = os.path.join(ROOT, "DATA", "E207_evaporation_asymptotics.json")
d = json.load(open(P))
t, c, e0 = sp.symbols("t c epsilon0", positive=True)
p1 = {}
for qq in (sp.Rational(5, 2), sp.Integer(3), sp.Integer(4), sp.Integer(6), sp.Integer(8)):
    k = qq / 2 - 1
    sol = (e0**(-k) + k * c * t)**(-1 / k)
    p1[str(qq)] = bool(sp.simplify(sp.diff(sol, t) + c * sol**(qq / 2)) == 0 and sp.simplify(sol.subs(t, 0) - e0) == 0)
q1 = sp.Rational(3, 2); k1 = 1 - q1 / 2
sol1 = (e0**k1 - k1 * c * t)**(1 / k1)
res1 = sp.diff(sol1, t) + c * sol1**(q1 / 2)   # base e0^k1 - k1 c t > 0 for t < t*: check numerically there (sympy cannot
# simplify ((.)^4)^(3/4) without that sign). The registered check (and the first post-hoc run) used sol1**q1: wrong ODE; disclosed.
p1["3/2"] = bool(max(abs(float(res1.subs({e0: a, c: b, t: f * 4 * a**0.25 / b}))) for a, b, f in ((1.0, 1.0, 0.3), (0.2, 3.0, 0.9), (5.0, 0.5, 0.5))) < 1e-12)
p2 = {}
for q in (2.0, 2.5, 3.0, 4.0):
    eps, tt, N = track(q)
    i10 = int(np.argmin(abs(np.log(eps) - np.log(1e-10))))
    p2[str(q)] = dict(N_1e10=float(N[i10]), N_1e14=float(N[-1]), rel=float((N[-1] - N[i10]) / N[-1]))
    print(q, p2[str(q)], flush=True)
d["posthoc"] = dict(P1_rational_symbolic=p1, P2_convergence_in_eps=p2)
v = d["verdict"]
v["E207a_note"] = "FAILED as registered: float exponents in the sympy check, and for q = 3/2 the residual used eps^q instead of eps^{q/2} (two code defects; the first post-hoc run repeated the second, disclosed)"
v["E207c_note"] = ("FAILED as registered: slopes all within 3 % (q = 4, 6, 8: -1.00001, -0.50000, -0.33333; q = 2.5: -4.02) and q = 2 "
                   "exponential (R^2 = 1 - 5e-12), but the last-decade-of-t convergence criterion is mis-specified for q = 2")
v["posthoc_P1"] = bool(all(p1.values()))
v["posthoc_P2"] = bool(p2["2.0"]["rel"] < 1e-3 and p2["2.5"]["rel"] < 1e-3 and p2["3.0"]["rel"] > 1e-2 and p2["4.0"]["rel"] > 1e-2)
json.dump(d, open(P, "w"), indent=1, default=float)
print(p1, json.dumps(v))
