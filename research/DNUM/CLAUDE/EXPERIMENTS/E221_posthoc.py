"""E221 POST HOC (labelled). Registered E221a FAILED: at delta = 1e-2 the split half-width 50 sqrt(delta) r_N = 5 r_N exceeded r_N,
so the first quadrature sub-interval was (0, negative) — a code defect, not a disagreement. Fix: half-width min(50 sqrt(delta), 0.5) r_N;
cross-check by an independent substitution r = r_N (1 + u), adaptive quad on (-1, inf) with the peak at u = 0 as a breakpoint.
P1: all four rows within 0.1 % of the principal's table by BOTH methods."""
import json, os, math
from scipy import integrate
import numpy as np
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
def T1(d):
    M = ((1 + d) / 3)**1.5; rN = M**(1 / 3); g = lambda r: 1 / (2 * M / r + r * r - 1); w = min(50 * math.sqrt(d), 0.5) * rN
    return sum(integrate.quad(g, a, b, limit=500, epsrel=1e-12)[0] for a, b in [(0, rN - w), (rN - w, rN + w), (rN + w, 10 * rN)]) + integrate.quad(g, 10 * rN, np.inf, limit=500)[0]
def T2(d):
    M = ((1 + d) / 3)**1.5; rN = M**(1 / 3); g = lambda u: rN / (2 * M / (rN * (1 + u)) + (rN * (1 + u))**2 - 1)
    return integrate.quad(g, -1, 0, limit=800, epsrel=1e-12)[0] + integrate.quad(g, 0, 9, limit=800, epsrel=1e-12)[0] + integrate.quad(g, 9, np.inf, limit=800)[0]
ref = {1e-2: 17.86, 1e-3: 57.06, 1e-4: 181.07, 1e-5: 573.26}
rows = {str(d): dict(T_split=T1(d), T_sub=T2(d), principal=r) for d, r in ref.items()}
P1 = all(abs(x["T_split"] / x["principal"] - 1) < 1e-3 and abs(x["T_sub"] / x["principal"] - 1) < 1e-3 for x in rows.values())
out = dict(experiment="E221_posthoc", rows=rows, verdict=dict(P1=bool(P1))); print(json.dumps(out, indent=1))
d = json.load(open(os.path.join(ROOT, "DATA", "E219_222_principal_audits.json"))); d["E221_posthoc"] = out
d["verdict"]["posthoc_E221a"] = bool(P1)
d["verdict"]["E221a_note"] = "FAILED as registered: quadrature split exceeded r_N at delta = 1e-2 (code defect; 16.96 vs 17.86); other rows matched to 1e-4"
json.dump(d, open(os.path.join(ROOT, "DATA", "E219_222_principal_audits.json"), "w"), indent=1, default=float)
