"""
CLAUDE-DNUM E59 — Directive 18 item 3: the cavity mass–redshift scaling law, derived as a BOUND.

Setting (G = c = 1). Static, spherically symmetric matter with ZERO radial pressure (thin-shell stacks in their continuum
limit, Einstein clusters, any p_r = 0 anisotropic fluid), flat core of radius R_c, compactness x(r) = 2m(r)/r <= C everywhere
(C set by the matter model). TOV with p_r = 0 gives  d ln(alpha)/d ln r = g(x) = x / (2(1 - x)),  so
   ln D = ∫ g(x) d ln r = ∫ g(x) d ln m − ∫ g(x) d ln x .
The second integral is exact, ∫ g/x dx = G(x) = −½ ln(1 − x), and vanishes between x = 0 (core) and x = 0 (infinity).
With d ln m >= 0 (rho >= 0) and g increasing:
   ln D <= G(C) + g(C) ln(M / m1),   m1 = C R_c / 2   (mass at which the core boundary reaches x = C)
   =>  M >= (C R_c / 2) · [ D sqrt(1 − C) ]^{2(1−C)/C}            (THEOREM for p_r = 0, x <= C)
Equality: constant compactness x = C outside the core (rho = C/(8 pi r^2)), with hydrostatic tangential pressure
p_t / rho = C / (4(1 − C)). Matter limits on C in the continuum: DEC p_t <= rho → C <= 4/5; tangential particle speed < c
(Einstein-cluster orbits timelike, 2p_t/rho < 1) → C < 2/3; stable circular geodesics (r >= 6m) → C <= 1/3. Exponents
2(1−C)/C = 1/2, 1, 4 — the synthesis's proposed law, with the coefficient and the sqrt(1−C) factor now fixed.
Checks: (A) q → 1 limits of the three E52 per-shell classes (DEC, causal radially stable thin shells, collisionless);
(B) E52 discrete masses against the bound; (C) direct numerical integration of the constant-C continuum; (D) comparison with
isotropic singular solutions p = w rho (C = 4w/(1+6w+w²), M ∝ D^{(1+w)/(2w)}) and literature bounds (recalled, flagged).
Output: DATA/E59_cavity_scaling_law.json
"""
import json, os, platform
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
G_, c_, Msun = 6.67430e-11, 2.99792458e8, 1.98892e30
out = dict(experiment="E59", python=platform.python_version())

# --- thin-shell machinery (identical to E52)
def static(R, mi, mo):
    si, so = np.sqrt(1 - 2 * mi / R), np.sqrt(1 - 2 * mo / R)
    sig = (si - so) / (4 * np.pi * R); p = ((mo / R) / so + so - (mi / R) / si - si) / (8 * np.pi * R)
    return sig, p, si, so
def V(R, R0, mi, mo, eta):
    sig0, p0, _, _ = static(R0, mi, mo); B = (p0 - eta * sig0) / (1 + eta)
    sig = -B + (sig0 + B) * (R0 / R) ** (2 * (1 + eta)); ms = 4 * np.pi * sig * R * R
    return 1 - 2 * mi / R - ((mo - mi) / ms + ms / (2 * R)) ** 2
def vpp(R0, mi, mo, eta, h=None):
    h = h or 1e-4 * R0 * (1 - mi / mo + 1e-3)
    f = [V(R0 + k * h, R0, mi, mo, eta) for k in (-2, -1, 0, 1, 2)]
    return (-f[0] + 16 * f[1] - 30 * f[2] + 16 * f[3] - f[4]) / (12 * h * h)
def Vcl(R, Nmu, l, mi, mo):
    ms = Nmu * np.sqrt(1 + l * l / (R * R)); return 1 - 2 * mi / R - ((mo - mi) / ms + ms / (2 * R)) ** 2
def cl_vpp(R0, mi, mo):
    sig0, p0, _, _ = static(R0, mi, mo); v2 = 2 * p0 / sig0
    if not (0 < v2 < 1): return -1.0
    l = R0 * np.sqrt(v2 / (1 - v2)); Nmu = 4 * np.pi * sig0 * R0**2 / np.sqrt(1 + l * l / R0**2)
    h = 1e-4 * R0 * (1 - mi / mo + 1e-3)
    f = [Vcl(R0 + k * h, Nmu, l, mi, mo) for k in (-2, -1, 0, 1, 2)]
    return (-f[0] + 16 * f[1] - 30 * f[2] + 16 * f[3] - f[4]) / (12 * h * h)

out["idrissov_check_R_crit_q0"] = brentq(lambda x: vpp(x, 0.0, 1.0, 1.0, 1e-4 * x), 2.2, 2.6, xtol=1e-12)

# ---- A: q -> 1 limits. Per class the boundary x_min(q) = smallest R/m_out admissible; C(q) = 2/x_min.
def xmin(q, cls):
    lo = 2 * 1.0 + 1e-9
    def ok(x):
        sig, p, si, so = static(x, q, 1.0)
        if sig <= 0: return False
        if cls == "DEC": return abs(p) <= sig
        if cls == "causal_stable": return abs(p) <= sig and vpp(x, q, 1.0, 1.0) > 0
        if cls == "collisionless": return cl_vpp(x, q, 1.0) > 0
    xs = np.linspace(lo, 12, 4000); good = [x for x in xs if ok(x)]
    if not good: return None
    x0 = good[0]; i = np.searchsorted(xs, x0)
    if i == 0: return x0
    return brentq(lambda x: 1.0 if ok(x) else -1.0, xs[i - 1], x0, xtol=1e-10) if True else x0
A = {}
for cls in ["DEC", "causal_stable", "collisionless"]:
    rows = []
    for q in [0.0, 0.5, 0.9, 0.98, 0.995, 0.999]:
        x = xmin(q, cls)
        if x is None: rows.append(dict(q=q, C=None)); continue
        sig, p, si, so = static(x, q, 1.0); C = 2 / x
        j = si / so; expo = np.log(1 / q) / np.log(j) if 0 < q < 1 else None
        rows.append(dict(q=q, x_min=x, C=C, p_over_sigma=p / sig, continuum_pt_over_rho=C / (4 * (1 - C)),
                         lapse_jump=j, exponent_ln1q_over_lnj=expo, continuum_exponent=2 * (1 - C) / C))
    A[cls] = rows
    print(cls, [(r["q"], round(r["C"], 5) if r["C"] else None, round(r["exponent_ln1q_over_lnj"], 4) if r.get("exponent_ln1q_over_lnj") else None) for r in rows])
A["predicted_C_limits"] = {"DEC": 0.8, "null tangential (Einstein cluster v=c)": 2 / 3, "stable circular geodesics": 1 / 3}
out["A_q_to_1"] = A

# ---- B: E52 masses vs the bound M_min = (C R_c/2)(D sqrt(1-C))^{2(1-C)/C}, R_c = 1 m
e52 = json.load(open(os.path.join(ROOT, "DATA", "E52_layered_cavity_stability.json")))["C_mass_for_1m_core"]
def Mbound_kg(C, D, Rc=1.0): return (C * Rc / 2) * (D * np.sqrt(1 - C)) ** (2 * (1 - C) / C) * c_**2 / G_
Bt = {}
for cls, key in [("DEC", "DEC"), ("causal_stable", "causal_stable"), ("collisionless", "collisionless_stable")]:
    Clim = [r for r in A[cls] if r["C"]][-1]["C"]
    for D in [10, 100, 1000]:
        mb = Mbound_kg(Clim, D); me = e52[f"{key}|D={D}"]["M_total_kg"]
        Bt[f"{cls}|D={D}"] = dict(C_used=Clim, M_bound_Msun=mb / Msun, M_E52_Msun=me / Msun, ratio_E52_over_bound=me / mb)
        print(cls, D, f"bound {mb/Msun:.4g}  E52 {me/Msun:.4g}  ratio {me/mb:.3f}")
out["B_E52_vs_bound"] = Bt

# ---- C: continuum integration (constant-C anisotropic p_r = 0 fluid) and a non-constant profile
def integrate(Cfun, Rc, Rout):
    # y = [m, ln alpha]; r from Rc to Rout, then vacuum to infinity analytically
    rs = np.geomspace(Rc, Rout, 20001); m = np.array([Cfun(r) * r / 2 for r in rs])
    x = 2 * m / rs; g = x / (2 * (1 - x))
    lnD_in = np.trapezoid(g, np.log(rs))
    lnD = lnD_in - 0.5 * np.log(1 - x[-1])   # + exterior vacuum; the core-boundary shell adds no lapse jump (alpha continuous)
    return np.exp(lnD), m[-1]
Ct = {}
for C in [0.8, 2 / 3, 1 / 3]:
    for ratio in [10, 1e3, 1e6]:
        D, M = integrate(lambda r: C, 1.0, ratio)
        Ct[f"C={C:.4f}|Rout/Rc={ratio:g}"] = dict(D=D, M_over_Rc=M, bound_M_over_Rc=(C / 2) * (D * np.sqrt(1 - C)) ** (2 * (1 - C) / C))
# a profile that violates constant C (ramps) must lie above the bound
D, M = integrate(lambda r: (2 / 3) * (0.5 + 0.5 * np.tanh(np.log(r))), 1.0, 1e4)
Ct["ramp profile (C_max = 2/3)"] = dict(D=D, M_over_Rc=M, bound_M_over_Rc=(1 / 3) * (D * np.sqrt(1 / 3)) ** 1.0)
out["C_continuum"] = Ct
for k, v in Ct.items(): print(k, {q: round(w, 5) for q, w in v.items()})

# ---- D: isotropic singular solutions p = w rho (regular only with a supporting core shell)
Dd = {}
for w in [1 / 3, 0.5, 1.0]:
    C = 4 * w / (1 + 6 * w + w * w)
    Dd[f"w={w:.3f}"] = dict(C=C, alpha_exponent=2 * w / (1 + w), mass_exponent=(1 + w) / (2 * w),
                           anisotropic_same_C_exponent=2 * (1 - C) / C)
out["D_isotropic_comparison"] = Dd
out["D_literature_flags"] = {
    "Buchdahl 1959": "isotropic, rho non-increasing: 2M/R < 8/9 (established); central redshift diverges only as central pressure diverges",
    "Andreasson 2008 (recalled)": "anisotropic with p_r + 2 p_t <= rho (and p_r >= 0): 2M/R <= 8/9; our p_r = 0 continuum at C = 2/3 saturates p_r + 2p_t = rho",
    "Einstein clusters (Einstein 1939; Bohmer & Harko 2007, recalled)": "p_r = 0 configurations; timelike orbits need 2m/r < 2/3; stability r > 6m in the shell limit",
}
out["D_note"] = ("Isotropic singular stiff fluid (w = 1): C = 1/2, M ∝ D^1 — the same exponent as the p_r = 0 null limit (C = 2/3) "
                 "with a different coefficient. The theorem above is proved only for p_r = 0; radial pressure adds "
                 "4 pi r^3 p_r to the lapse source and needs its own bound.")
json.dump(out, open(os.path.join(ROOT, "DATA", "E59_cavity_scaling_law.json"), "w"), indent=1, default=float)
print("Rcrit", out["idrissov_check_R_crit_q0"]); print(Dd)
