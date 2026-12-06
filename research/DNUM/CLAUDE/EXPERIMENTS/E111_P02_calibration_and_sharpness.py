"""
CLAUDE-DNUM E111 — material for the P02 manuscript (Verification Order 06 item 10): explicit calibration coefficients and an
ANALYTIC sharpness construction for ln D <= 2 sqrt2 Int dM_p/r.

A  Symbolic: Gdot = Phi_x (u - x) + Phi_z zdot - L with Phi = -k z/sigma + b(x), k = sqrt2/4, sigma = sqrt(1-x).
   dGdot/dv, the u-slope at v = u, and the quadratic A t^2 + B_pm t + C at u = |z| = t, z = pm t, in sigma; discriminants.
B  Sharpness family (exact, DEC everywhere): flat cavity r < r1 | DEC shell at r1 (x: 0 -> 1/2, z: 0 -> 1/2) | self-similar stiff
   envelope x = z = u = v = 1/2 (rho = p_r = p_t = 1/(16 pi r^2): isotropic p = rho, sound speed c) for S e-folds |
   DEC shell at r2 = e^S r1 (x: 1/2 -> 1 - q+^2, z: 1/2 -> 0) | Schwarzschild.
   ln D = S - ln q+ (lapse continuous across shells); 2 sqrt2 K_p = 2 sqrt2 (1 - 1/sqrt2) + S + 2 sqrt2 (1/sqrt2 - q+)
        = S + 2 sqrt2 (1 - q+).
   ratio(S) = (S - ln q+)/(S + 2 sqrt2 (1 - q+)) -> 1;   deficit g(q+)/(S + 2 sqrt2(1 - q+)), g = 2 sqrt2 (1 - q+) + ln q+ > 0.
   Outer shell DEC: q+ in [q_lo, 1/sqrt3], q_lo root of 5 q^2 - 4 sqrt2 q + 1; g concave => optimum at an endpoint.
   Independent numerical check: integrate (2.1) through the envelope and evaluate ln D, K_p directly.
Output: DATA/E111_P02_calibration_and_sharpness.json
"""
import json, os, platform
import numpy as np
import sympy as sp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E111", python=platform.python_version())
x, z, u, v, t, s = sp.symbols("x z u v t sigma", real=True)
k = sp.sqrt(2) / 4
b = x - sp.log(1 - x) + 3 * sp.sqrt(2) * sp.sqrt(1 - x) - sp.sqrt(2) * (2 - x) / (4 * sp.sqrt(1 - x)) - 5 * sp.sqrt(2) / 2
Phi = -k * z / sp.sqrt(1 - x) + b
zdot = 2 * v - (u + z) * (x + z) / (2 * (1 - x))
Lg = (u + z) / (1 - x) - 2 * sp.sqrt(2) * u / sp.sqrt(1 - x)
Gd = sp.diff(Phi, x) * (u - x) + sp.diff(Phi, z) * zdot - Lg
sub = {x: 1 - s**2}
dGdv = sp.simplify(sp.diff(Gd, v).subs(sub))
slope_u = sp.simplify(sp.diff(Gd.subs(v, u), u).subs(sub))
res = {}
for sign, lab in ((1, "+"), (-1, "-")):
    q = sp.expand(sp.simplify(Gd.subs({v: u}).subs({u: t, z: sign * t}).subs(sub)))
    P = sp.Poly(sp.simplify(q * 8 * s**3), t)
    A_, B_, C_ = [sp.simplify(c / (8 * s**3)) for c in P.all_coeffs()]
    disc = sp.factor(sp.simplify(4 * A_ * C_ - B_**2))
    res[lab] = dict(A=str(A_), B=str(sp.factor(B_)), C=str(sp.factor(C_)), disc_4AC_minus_B2=str(disc))
out["A_calibration"] = dict(dGdot_dv=str(dGdv), u_slope_at_v_eq_u=str(slope_u), quadratics=res, b_at_0=str(sp.simplify(b.subs(x, 0))))
print(out["A_calibration"])
# ---------------- B: sharpness family
qq = sp.symbols("q", positive=True)
q_lo = min(float(r) for r in sp.solve(5 * qq**2 - 4 * sp.sqrt(2) * qq + 1, qq))
q_hi = 1 / np.sqrt(3)
def shell(qm, zm, qp, zp=0.0):          # R = 1 units: 8 pi R sigma and 8 pi R P
    sig = 2 * (qm - qp); P = (1 + qp**2 + zp) / (2 * qp) - (1 + qm**2 + zm) / (2 * qm)
    return sig, P
inner = shell(1.0, 0.0, 1 / np.sqrt(2), 0.5)
g = lambda q: 2 * np.sqrt(2) * (1 - q) + np.log(q)
cands = {"q_lo": q_lo, "q_hi=1/sqrt3": q_hi}
best = min(cands.items(), key=lambda kv: g(kv[1]))
outer = shell(1 / np.sqrt(2), 0.5, best[1])
rows = []
for S in (1.0, 3.0, 10.0, 30.0, 100.0, 1000.0):
    qp = best[1]
    ratio = (S - np.log(qp)) / (S + 2 * np.sqrt(2) * (1 - qp))
    # numerical integration of the envelope (exact constant state; checks the identities)
    from scipy.integrate import solve_ivp
    def rhs(ss, y):
        X, Z, lnN, K = y; U = V = 0.5
        return [U - X, 2 * V - (U + Z) * (X + Z) / (2 * (1 - X)), (X + Z) / (2 * (1 - X)), 0.5 * U / np.sqrt(1 - X)]
    sol = solve_ivp(rhs, (0, S), [0.5, 0.5, 0.0, 0.0], rtol=1e-12, atol=1e-14)
    lnD_num = -np.log(qp) + sol.y[2, -1]
    Kp_num = (1 - 1 / np.sqrt(2)) + sol.y[3, -1] + (1 / np.sqrt(2) - qp)
    rows.append(dict(S=S, ratio_exact=ratio, ratio_numeric=lnD_num / (2 * np.sqrt(2) * Kp_num), deficit=1 - ratio,
                     envelope_drift=float(max(abs(sol.y[0, -1] - 0.5), abs(sol.y[1, -1] - 0.5)))))
out["B_sharpness"] = dict(inner_shell=dict(sigma8piR=inner[0], P8piR=inner[1], P_over_sigma=inner[1] / inner[0]),
                          outer_shell=dict(q_plus=best[1], choice=best[0], sigma8piR=outer[0], P8piR=outer[1], P_over_sigma=outer[1] / outer[0]),
                          q_feasible=[q_lo, q_hi], g_endpoints={kk: g(vv) for kk, vv in cands.items()},
                          ratio_formula="(S - ln q+)/(S + 2 sqrt2 (1 - q+)) = 1 - g/(S + 2 sqrt2 (1 - q+))", rows=rows,
                          matter="isotropic stiff fluid p = rho (causal, DEC marginal) between two DEC thin shells")
print(out["B_sharpness"])
json.dump(out, open(os.path.join(ROOT, "DATA", "E111_P02_calibration_and_sharpness.json"), "w"), indent=1, default=float)
