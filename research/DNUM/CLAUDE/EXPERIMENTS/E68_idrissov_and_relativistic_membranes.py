"""
CLAUDE-DNUM E68 — Directive 19 items 3–4.

A  Idrissov 2026 eq. 33 (as relayed by the synthesis; text not read here): beta_crit^2 = (x^2+y^2+u-3u^3)/(4u^2(1+3u)),
   x = sqrt(1-2m/R), y = sqrt(1-2M/R), u = xy. Compared point-by-point with E52's independent potential-curvature root
   eta_crit(R; m, M) over a grid of (q = m/M, R/M); causal roots beta = 1 and lapse jumps x/y compared with the synthesis table.
B  Relativistic surface stress of a static thin shell (Israel junction): p/sigma as a function of compactness, with the
   Newtonian limit p/sigma -> C/8 (C = 2M/R, flat interior).
C  Local (short-wavelength) relativistic membrane dispersion. For T^ab = sigma u^a u^b + p h^ab the transverse equation
   is sigma xi_tt + p Lap xi + kappa_b Lap^2 xi = 0 (proper time and length on the shell), so omega^2 = (kappa_b k^4 - p k^2)/sigma:
   a compressed (p > 0) fluid membrane is unstable at every short wavelength — the local form of the relayed
   Pitre–Schneider–Poisson / Yang–Bonga–Pan instability. Requirement kappa_b k^2 >= p down to the global scale k ~ sqrt(l(l+1))/R
   (E60's Newtonian global coefficient 0.05 P R^2 used as the low-l anchor).
D  Elastic realisability. Plate theory: kappa_b = E h^3/(12(1-nu^2)), sigma = rho3 h, membrane force p -> in-plane strain
   eps = p(1-nu)/(E h). Causality: longitudinal speed c_L^2 = E(1-nu)/((1+nu)(1-2nu) rho3) <= 1. Minimum h/R and strain vs C.
Output: DATA/E68_idrissov_and_relativistic_membranes.json
"""
import json, os, platform
import numpy as np
from scipy.optimize import brentq

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E68", python=platform.python_version())

def beta2_idrissov(R, m, M):
    x, y = np.sqrt(1 - 2 * m / R), np.sqrt(1 - 2 * M / R); u = x * y
    return (x * x + y * y + u - 3 * u**3) / (4 * u * u * (1 + 3 * u))
# E52 machinery (copied verbatim in logic)
def static(R, mi, mo):
    si, so = np.sqrt(1 - 2 * mi / R), np.sqrt(1 - 2 * mo / R)
    return (si - so) / (4 * np.pi * R), ((mo / R) / so + so - (mi / R) / si - si) / (8 * np.pi * R), si, so
def V(R, R0, mi, mo, eta):
    sig0, p0, _, _ = static(R0, mi, mo); B = (p0 - eta * sig0) / (1 + eta)
    sig = -B + (sig0 + B) * (R0 / R) ** (2 * (1 + eta)); ms = 4 * np.pi * sig * R * R
    return 1 - 2 * mi / R - ((mo - mi) / ms + ms / (2 * R)) ** 2
def vpp(R0, mi, mo, eta):
    h = 1e-4 * R0; a = [V(R0 + k * h, R0, mi, mo, eta) for k in (-2, -1, 0, 1, 2)]
    return (-a[0] + 16 * a[1] - 30 * a[2] + 16 * a[3] - a[4]) / (12 * h * h)
def eta_crit_E52(R0, mi, mo):
    f = lambda e: vpp(R0, mi, mo, e)
    if f(5.0) <= 0: return np.inf
    if f(-0.9) > 0: return -0.9
    return brentq(f, -0.9, 5.0, xtol=1e-12)

A = dict(grid=[])
maxrel = 0.0
for q in [0.0, 0.1, 0.3, 0.5, 0.7, 0.9]:
    for Rm in [2.2, 2.5, 3.0, 4.0, 6.0, 10.0]:
        if Rm <= 2 * 1.0 or (q > 0 and Rm <= 2 * q): continue
        b2 = beta2_idrissov(Rm, q, 1.0); e = eta_crit_E52(Rm, q, 1.0)
        if np.isfinite(e) and e > -0.9:
            rel = abs(b2 - e) / abs(b2); maxrel = max(maxrel, rel)
            A["grid"].append(dict(q=q, R_over_M=Rm, beta2_eq33=b2, eta_crit_E52=e, rel_diff=rel))
A["max_rel_diff"] = maxrel
roots = {}
syn = {0.0: (2.37039315, 2.52976), 0.1: (2.39023975, 2.36908), 0.5: (2.52310275, 1.70636), 0.9: (2.86116689, 1.11006),
       0.99: (2.98510767, 1.01010), 0.9999: (2.99985001, 1.00010)}
for q, (Rs, js) in syn.items():
    lo = max(2.0, 2 * q) + 1e-9
    Rc = brentq(lambda R: beta2_idrissov(R, q, 1.0) - 1.0, lo + 1e-6, 3.0 - 1e-12 if q < 0.99999 else 3.0)
    j = np.sqrt(1 - 2 * q / Rc) / np.sqrt(1 - 2 / Rc)
    Rc52 = brentq(lambda R: vpp(R, q, 1.0, 1.0), lo + 1e-3, 2.9999) if q < 0.99 else None
    roots[f"q={q}"] = dict(R_crit_eq33=Rc, R_crit_synthesis=Rs, R_crit_E52_curvature=Rc52, lapse_jump=j, jump_synthesis=js,
                           agree_R_1em7=bool(abs(Rc - Rs) < 1e-7), agree_j_1em5=bool(abs(j - js) < 1e-5))
A["causal_roots"] = roots
A["limit_q_to_1"] = "R_crit -> 3M (photon sphere) and jump -> 1 as q -> 1: an inner mass approaching the total leaves no lapse jump."
out["A_idrissov_eq33"] = A

# ---------------- B relativistic surface stress (flat interior)
B = {}
for C in [0.01, 0.1, 0.3, 0.5, 2 / 3, 0.8, 0.8437418920093757, 0.96]:
    R = 2.0 / C; sig, p, _, _ = static(R, 0.0, 1.0)
    B[f"C={C:.4f}"] = dict(p_over_sigma=p / sig, newtonian_C_over_8=C / 8)
out["B_surface_stress"] = B

# ---------------- C/D local dispersion and elastic realisability
nu = 0.3; cL_fac = (1 + nu) * (1 - 2 * nu) / (1 - nu)     # E/rho3 = cL^2 * cL_fac
kb_coeff = 0.05                                          # E60 large-kappa global requirement kappa_b >= 0.05 p R^2
D = {}
for C in [0.01, 0.1, 1 / 3, 2 / 3, 0.8437418920093757]:
    R = 2.0 / C; sig, p, _, _ = static(R, 0.0, 1.0); ps = p / sig
    rows = {}
    for cL in [1.0, 0.3, 0.1]:
        E_over_rho = cL**2 * cL_fac
        h_over_R = np.sqrt(12 * (1 - nu**2) * kb_coeff * ps / E_over_rho)           # kappa_b >= 0.05 p R^2
        strain = ps * (1 - nu) / E_over_rho
        rows[f"cL={cL:g}c"] = dict(h_over_R_min=h_over_R, prestrain=strain, thin_shell_valid=bool(h_over_R < 0.1),
                                   linear_elastic_valid=bool(strain < 0.01))
    D[f"C={C:.4f}"] = dict(p_over_sigma=ps, rows=rows)
out["C_local_dispersion"] = ("omega^2 = (kappa_b k^4 - p k^2)/sigma in proper units on the shell; fluid (kappa_b = 0) unstable for all k "
                             "when p > 0; shear modulus does not enter transverse modes at linear order; flexural group speed "
                             "2k sqrt(kappa_b/sigma) exceeds c for k h > ~sqrt(3) c/c_L, where plate theory fails anyway.")
out["D_elastic_requirements"] = D
out["D_note"] = ("Global relativistic l >= 2 perturbation with elasticity NOT computed; the 0.05 p R^2 anchor is Newtonian (E60). "
                 "Conclusion is an estimate: at C >= 1/3 a stabilising elastic layer must be thick (h/R > 0.1) and strained beyond "
                 "the linear regime even at c_L = c.")
json.dump(out, open(os.path.join(ROOT, "DATA", "E68_idrissov_and_relativistic_membranes.json"), "w"), indent=1, default=float)
print("max rel diff eq33 vs E52", maxrel, len(A["grid"]))
for k, v in roots.items(): print(k, v)
for k, v in B.items(): print(k, v)
for k, v in D.items(): print(k, round(v["p_over_sigma"], 4), {a: (round(b["h_over_R_min"], 4), round(b["prestrain"], 4)) for a, b in v["rows"].items()})
