"""
CLAUDE-DNUM E96 — strength-limited gravitational structures (Verification Order 05 item 3; PR05.2; OQ-88).

A  PR05.2 constant-compactness, zero-radial-pressure envelope (Einstein-cluster form): x = C, z = 0 on R_c < r < R_out.
   From (2.1): u = C, v = C^2/(4(1-C)) => p_t/rho = C/(4(1-C)); strength p_t <= eps rho => C <= 4eps/(1+4eps);
   d ln D/ds = C/(2(1-C)) => D_env = (R_out/R_c)^{C/(2(1-C))} => R_out/R_c >= D_env^{1/(2 eps)} at the bound.
   Boundary contributions: x jumps 0 -> C at R_c, so the family needs a surface layer on the cavity wall (Israel, E93):
   P/sigma = (1-q)/(4q), q = sqrt(1-C) -> (sqrt(1+4eps) - 1)/4 <= eps/2 (within the strength limit), adding ln D_shell = 1/2 ln(1+4 eps).
   The outer edge joins Schwarzschild continuously (x = C, z = 0). Total D = D_env sqrt(1+4eps).
B  General strength-limited matter (|p_r|, |p_t| <= eps rho, surface layers included): with x <= x_max(eps),
   ln D <= (1+eps)/(2(1-x_max)) int u ds and int_0^L u ds = x(L) - x(0) + int x ds <= x_max (1 + L), L = ln(R_out/R_c), so
   R_out/R_c >= exp(-1) D^{2(1 - x_max)/((1+eps) x_max)}.  x_max(eps) >= 4eps/(1+4eps) (light shell / cluster);
   numerically x_max ≈ 8 eps (E88 C). Exponent ~ 1/(4 eps) vs PR05's 1/(2 eps) for the restricted family.
C  Matched comparison with natural compact objects (orders of magnitude; eps = allowable stress / rho c^2).
D  Envelope transit inside the family: light time at infinity across the envelope
   t = R_c D_env (rho^{1-alpha} - 1)/((1-alpha)(1-C)) / c with rho = R_out/R_c, alpha = C/(2(1-C));
   for alpha <= 1 (C <= 2/3), (rho^{1-a}-1)/(1-a) >= ln rho gives t >= (2/C) D_env ln D_env R_c/c; for alpha > 1 the inequality reverses and
   t = D_env R_c (1 - rho^{1-alpha})/((alpha-1)(1-C) c). Both scale as D R_c/c (family result; supports OQ-88).
Output: DATA/E96_strength_limited_structures.json
"""
import json, os, platform
import numpy as np
import sympy as sp
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E96", python=platform.python_version())
c, G = 2.99792458e8, 6.67430e-11

# ---------------- A
C, e, s = sp.symbols("C epsilon s", positive=True)
u, z, x = C, 0, C
v = sp.solve(sp.Eq(2 * sp.Symbol("v") - (u + z) * (x + z) / (2 * (1 - x)), 0), sp.Symbol("v"))[0]
pt = sp.simplify(v / u)
Cmax = sp.solve(sp.Eq(pt, e), C)[0]
alpha = sp.simplify((u + z) / (2 * (1 - x)))
expo = sp.simplify(1 / alpha.subs(C, Cmax))
q = sp.sqrt(1 - Cmax)
shell_ratio = sp.simplify(((1 + q**2) / (2 * q) - 1) / (2 * (1 - q)))
out["A_PR05_envelope"] = dict(pt_over_rho=str(pt), C_max=str(sp.simplify(Cmax)), dlnD_ds=str(alpha), Rout_exponent=str(expo),
    wall_shell_P_over_sigma=str(sp.simplify(shell_ratio)), wall_shell_lnD=str(sp.simplify(-sp.log(q))),
    widget=dict(eps=0.01, C_max=float(Cmax.subs(e, 0.01)), D_env=10, log10_Rout_over_Rc=float(sp.log(10, 10) / (2 * 0.01)),
                wall_shell_ratio=float(shell_ratio.subs(e, 0.01)), D_total=float(10 * sp.sqrt(1.04))),
    assumptions=["static, spherical", "p_r = 0 throughout the envelope (tangential support only; Einstein-cluster form)",
                 "constant compactness C (one-parameter family, not an optimum)", "flat cavity; a DEC/strength-compatible surface layer on the wall",
                 "stability, supports and assembly excluded (orbit stability of the cluster form needs C < 2/3, E95 C)"])
# ---------------- B
def x_max_numeric(eps):  # E88 C table, interpolated in log-log
    E = np.array([1e-3, 0.01, 0.03, 0.1, 0.3, 1.0]); X = np.array([0.00799, 0.0739, 0.199, 0.417, 0.545, 0.860])
    return float(np.exp(np.interp(np.log(eps), np.log(E), np.log(X))))
rowsB = []
for eps in [1e-12, 1e-9, 1e-6, 1e-3, 0.01, 0.1, 0.3, 1.0]:
    xa = 4 * eps / (1 + 4 * eps); xn = x_max_numeric(eps) if eps >= 1e-3 else 8 * eps
    for D in [1.001, 2.0, 10.0]:
        g_rest = 1 / (2 * eps)                                          # PR05 family exponent (log10 ratio = log10 D / (2 eps))
        g_gen = 2 * (1 - xn) / ((1 + eps) * xn)
        rowsB.append(dict(eps=eps, D=D, x_max_family=xa, x_max_numeric=xn,
                          log10_ratio_PR05_family=float(np.log10(D) * g_rest + 0.5 * np.log10(1 + 4 * eps) * 0),
                          log10_ratio_general_lower=float(max(0.0, np.log10(D) * g_gen - 1 / np.log(10)))))
out["B_general_inequality"] = dict(statement="R_out/R_c >= e^-1 D^{2(1-x_max)/((1+eps) x_max)}, x_max = sup 2m/r",
                                   check_family="x_max = C = 4eps/(1+4eps) gives exponent 1/(2eps(1+eps)) — consistent with PR05 up to (1+eps) and e^-1",
                                   rows=rowsB, caveat="x_max(eps) is numerical for eps >= 1e-3 (E88) and the small-eps law 8 eps is an extrapolation")
# ---------------- C: natural vs artificial
mats = {"structural steel (yield 1 GPa)": 1e9 / (7.9e3 * c**2), "carbon nanotube fibre (100 GPa)": 1e11 / (1.3e3 * c**2),
        "Earth core (360 GPa, rho 1.3e4)": 3.6e11 / (1.3e4 * c**2), "white dwarf (degenerate, ~1e-4)": 1e-4,
        "neutron star (~0.2)": 0.2}
nat = {"Earth (centre)": 7e-10 * 1.5, "Sun (centre)": 1.4e-5, "white dwarf 0.6 M_sun": 2e-4 * 1.5, "neutron star 1.4 M_sun": 0.6}
rowsC = []
for name, eps in mats.items():
    xn = x_max_numeric(eps) if eps >= 1e-3 else 8 * eps
    per_efold = (1 + eps) * xn / (2 * (1 - xn))
    rowsC.append(dict(material=name, eps=eps, max_lnD_per_efold_of_radius=per_efold,
                      efolds_for_D2=float(np.log(2) / per_efold - 1), efolds_for_D10=float(np.log(10) / per_efold - 1)))
Rc = 1.0
Mp_D2 = c**2 * Rc * np.log(2) / (2 * np.sqrt(2) * G)
out["C_natural_vs_artificial"] = dict(rows=rowsC, natural_lnD_central=nat,
    matched_requirement=dict(R_c_m=1.0, D=2, M_p_min_kg=Mp_D2, M_p_min_Mearth=Mp_D2 / 5.9722e24,
        note="ordinary materials (eps <= 1e-9) need ~1e8-1e9 e-folds of radius for D = 2: impossible; only degenerate/nuclear matter "
             "(eps >= 1e-4) gives order-unity ln D, and such matter exists only inside self-gravitating natural objects of stellar mass"))
# ---------------- D: transit within the family
rowsD = []
for Cv in [0.01, 0.0385, 0.2, 0.5, 2 / 3, 0.75, 0.8]:
    a_ = Cv / (2 * (1 - Cv))
    for Denv in [2.0, 10.0, 1e3]:
        import mpmath as mp
        lnrho = mp.log(Denv) / a_
        f = mp.expm1((1 - a_) * lnrho) / (1 - a_) if abs(1 - a_) > 1e-12 else lnrho
        t_over = f / (1 - Cv)                            # t c / (D_env R_c)
        bnd = 2 * mp.log(Denv) / Cv if a_ <= 1 else (1 - Denv**(-(a_ - 1) / a_)) / ((a_ - 1) * (1 - Cv))
        rowsD.append(dict(C=Cv, D_env=Denv, log10_t_over_DRc=float(mp.log10(t_over)), log10_bound=float(mp.log10(bnd)),
                          holds=bool(t_over >= bnd * (1 - 1e-12))))
out["D_transit_family"] = dict(rows=rowsD, statement="within the constant-compactness family: t_transit >= (2/C) D_env ln D_env R_c/c for C <= 2/3 "
    "(alpha <= 1); for 2/3 < C <= 4/5 the transit equals D_env R_c (1 - D_env^{-(alpha-1)/alpha})/((alpha-1)(1-C) c), still proportional to D R_c/c. "
    "Family result only; OQ-88 remains open in general.")
json.dump(out, open(os.path.join(ROOT, "DATA", "E96_strength_limited_structures.json"), "w"), indent=1, default=float)
print(json.dumps(out["A_PR05_envelope"], indent=0)); print(rowsC); print([r["holds"] for r in rowsD])
