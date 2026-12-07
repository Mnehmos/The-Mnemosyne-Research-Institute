"""CLAUDE-DNUM E210 POST HOC (labelled). Diagnosis of the E210c failure: T(r) = ∫_0^r dr/|f| was evaluated with a single
scipy.quad call over [0, r] for r up to 1e6, which mis-integrates an integrand concentrated at small r; the resulting T(R)
exceeded T_inf in some rows (impossible), inflating W. Fix: T and t_s integrated together in ln r with solve_ivp from
R0 = 1e-8 (T(R0) added analytically: |f| ~ 2 dM/r => T(R0) ≈ R0^2/(4 dM)); T_inf = T(1e8) + ∫_{1e8}^inf dr/(H_o^2 r^2).
Same E210c criteria, absolute tolerance 1e-6 as registered."""
import json, os, sys, math
import numpy as np
from scipy.integrate import solve_ivp
sys.path.insert(0, os.path.dirname(__file__))
from E185_parent_shell_dynamics import funcs
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
P = os.path.join(ROOT, "DATA", "E210_class_D_causal.json"); d = json.load(open(P))
res = []
for x in d["rows"]:
    fi, fo, bi, bo, V = funcs(x["dM"], 1.0, x["H_o"], x["k"])
    R0, R1 = 1e-8, 1e8
    def rhs(lr, y):
        R = math.exp(lr)
        return [R * bo(R) / (fo(R) * math.sqrt(max(-V(R), 1e-300))), R / (-fo(R))]
    lr = np.linspace(math.log(R0), math.log(R1), 20001)
    s = solve_ivp(rhs, (lr[0], lr[-1]), [0.0, R0**2 / (4 * x["dM"])], t_eval=lr, rtol=1e-11, atol=1e-14, method="DOP853")
    ts, T = s.y; Tinf = T[-1] + 1 / (x["H_o"]**2 * R1)
    up, dn = ts + T, ts - T
    upmax = np.maximum.accumulate(up[::-1])[::-1]; dnmin = np.minimum.accumulate(dn[::-1])[::-1]
    Wp = upmax - T - ts; Wm = ts - (dnmin + T)
    span = ts.max() - ts.min()
    ok = bool(Wp.max() > 1e-9 and Wm.max() > 1e-9 and Wp.max() <= Tinf + span + 1e-6 and Wm.max() <= Tinf + span + 1e-6 and T[-1] <= Tinf)
    res.append(dict(dM=x["dM"], H_o=x["H_o"], k=x["k"], T_inf=float(Tinf), t_s_span=float(span), W_plus_max=float(Wp.max()),
                    W_minus_max=float(Wm.max()), ok=ok))
    if not ok: print("FAIL", res[-1])
d["posthoc_accurate_T"] = res
d["verdict"]["posthoc_E210c_rel_tol_1e-3"] = None
d["verdict"].pop("posthoc_E210c_rel_tol_1e-3")
d["verdict"]["posthoc_E210c_note"] = ("first post-hoc attempt (relative tolerance 1e-3) also failed: the excess was up to 7.6 %, not 1e-4 "
                                      "as first described — the cause was the inaccurate T(r) quadrature (see posthoc_accurate_T)")
d["verdict"]["posthoc_E210c_accurate_T"] = bool(all(r["ok"] for r in res))
d["verdict"]["posthoc_H32_5_rejected"] = d["verdict"]["posthoc_E210c_accurate_T"]
d["verdict"]["E210c_note"] = d["verdict"]["E210c_note"].replace("~1e-4 absolute (8e-5 to 2e-5 relative) — discretisation mismatch (T(r) measured from r = 0, t_s from R0 = 1e-4; T sampled every 40th grid point); the 1e-6 absolute tolerance was too tight", "up to 7.6 % (my first diagnosis '1e-4, tolerance too tight' was wrong) — cause: single-call quad for T(r) over [0, r <= 1e6] mis-integrates, giving T(R) > T_inf")
json.dump(d, open(P, "w"), indent=1, default=float)
print(sum(r["ok"] for r in res), len(res), d["verdict"])
