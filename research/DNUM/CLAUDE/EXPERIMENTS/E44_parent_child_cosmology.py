"""
CLAUDE-DNUM E44 — Directive 15 item 10: explicit parent–child spacetime models (independent of the astrophysical track).

Model M1 (GR, Oppenheimer–Snyder): a dust ball collapsing from rest = a portion chi <= chi0 of a closed (k = +1) dust FRW
  matched (Darmois–Israel) to Schwarzschild. Junction: M = (a_m/2) sin^3 chi0 (G = c = 1), a_m = maximum scale factor.
  Interior rest mass M_rest = (3/4) a_m (chi0 - sin chi0 cos chi0) ... computed by integration; M_rest >= M (binding).
  In GR the child recollapses; nothing is inherited beyond what crossed the horizon.
Model M2 (Einstein–Cartan spin-fluid bounce, after Poplawski): the spin–torsion term adds -alpha n^2 to the energy density,
  alpha = kappa (hbar c)^2 / 32, kappa = 8 pi G / c^4. For nonrelativistic fermions of mass m the effective density
  rho (1 - rho/rho_C) vanishes at rho_C = m n_C, n_C = m c^2 / alpha = 4 m c^4 / (pi G hbar^2) (derived here from the
  stated alpha; not taken from the papers). The child bounces at rho_C and re-expands; without particle production it
  inherits exactly the parent's baryon number and the junction mass M.
Constraints and predictions computed:
  A  rho_C, n_C for neutron, electron and neutrino-mass fermions; ratio to nuclear and Planck densities.
  B  Baryon inheritance: parent mass needed to give a child our universe's baryon number (~1e80, assumption) without
     particle production; comparison with the observable universe's mass and the Hubble-radius coincidence.
  C  Spin inheritance: a rotating parent gives the child a vorticity. omega/H grows as a in radiation and falls as a^(-1/2)
     in dust (omega ∝ a^(3w-2)); evolve from the bounce (radiation density = rho_C) to today; required suppression to meet
     the vector-shear bound (sigma_V/H)_0 < 4.7e-11 (Saadeh et al. 2016, used as a proxy).
  D  Curvature: collapse from rest needs k = +1; for a dust child Omega_k = -1/(a_m/a - 1). Compare Planck+BAO
     Omega_K = 0.0007 +/- 0.0019 (lit).
Output: DATA/E44_parent_child_cosmology.json
"""
import json, os, platform
import numpy as np
from scipy.integrate import quad

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
G, c, hbar, Msun, mn, me = 6.67430e-11, 2.99792458e8, 1.054571817e-34, 1.98892e30, 1.67492750e-27, 9.1093837e-31
out = dict(experiment="E44", python=platform.python_version())
kappa = 8 * np.pi * G / c**4; alpha = kappa * (hbar * c)**2 / 32
rho_planck = c**5 / (hbar * G**2)

# ---------------- A
A = {}
for name, m in [("neutron", mn), ("electron", me), ("neutrino 0.1 eV", 0.1 * 1.602e-19 / c**2)]:
    nC = m * c**2 / alpha
    A[name] = dict(n_C_m3=nC, rho_C_kg_m3=m * nC, rho_C_over_nuclear=m * nC / 2.3e17, rho_C_over_planck=m * nC / rho_planck)
A["closed_form_check_neutron"] = 4 * mn * c**4 / (np.pi * G * hbar**2)
out["A_cartan_density"] = A

# ---------------- B OS junction and baryon inheritance
def rest_over_M(chi0):
    # M_rest = rho0 * proper volume ; rho0 a_m^3 = 3 a_m /(8 pi) ... with a_m = 2M/sin^3 chi0 (G = c = 1):
    # proper volume at scale a: 4 pi a^3 int_0^chi0 sin^2 chi d chi ; rho a^3 = 3 a_m / (8 pi)
    vol = 4 * np.pi * quad(lambda x: np.sin(x)**2, 0, chi0)[0]
    return (3 / (8 * np.pi)) * vol / (0.5 * np.sin(chi0)**3)     # (rho a^3) * vol / M, with a_m = 2M / sin^3
B = {}
for chi0 in [0.1, 0.5, 1.0, np.pi / 2]:
    B[f"chi0={chi0:.3f}"] = dict(M_rest_over_M=rest_over_M(chi0), a_m_over_Rs=1 / np.sin(chi0)**3)
NB = 1e80
Mneed = NB * mn
H0 = 67.4e3 / 3.0857e22; rho_c = 3 * H0**2 / (8 * np.pi * G); R_H = c / H0
B["parent_mass_for_1e80_baryons_kg"] = Mneed
B["parent_mass_Msun"] = Mneed / Msun
B["largest_known_BH_Msun_order"] = 1e11
B["shortfall_orders"] = np.log10(Mneed / Msun / 1e11)
B["observable_universe_mass_kg (rho_c * 4/3 pi R_H^3)"] = rho_c * 4 / 3 * np.pi * R_H**3
B["schwarzschild_radius_of_that_mass_over_R_H"] = 2 * G * (rho_c * 4 / 3 * np.pi * R_H**3) / c**2 / R_H
out["B_inheritance"] = B

# ---------------- C spin inheritance
rho_r0 = 4.2e-5 / 0.674**2 * rho_c            # Omega_r h^2 = 4.2e-5 (lit)
a_eq = 1 / 3400.0
Cc = {}
for name in ["neutron", "electron"]:
    rhoC = A[name]["rho_C_kg_m3"]
    a_b = (rho_r0 / rhoC)**0.25
    growth = (a_eq / a_b) * (1.0 / a_eq)**(-0.5)
    Cc[name] = dict(a_bounce=a_b, growth_of_omega_over_H_to_today=growth,
                    required_initial_omega_over_H=4.7e-11 / growth,
                    efolds_of_inflation_to_suppress_O1=np.log(growth / 4.7e-11))
out["C_spin_inheritance"] = Cc
out["C_note"] = ("omega/H ∝ a (radiation), ∝ a^(-1/2) (dust); Lambda era neglected (it lowers omega/H further by < a factor "
                 "of a few). Any O(1e-27) or larger inherited omega/H at the bounce violates the bound unless inflation-like "
                 "expansion or dissipation intervenes.")

# ---------------- D curvature
Dd = {}
for x in [1e-4, 1e-3, 0.01, 0.1]:          # a / a_m today
    Dd[f"a/a_m={x:g}"] = dict(Omega_k=-1 / (1 / x - 1))
Dd["planck_bao_lit"] = dict(Omega_K=0.0007, sigma=0.0019)
Dd["a/a_m_max_allowed_3sigma"] = 1 / (1 + 1 / (3 * 0.0019 - 0.0007))
out["D_curvature"] = Dd

json.dump(out, open(os.path.join(ROOT, "DATA", "E44_parent_child_cosmology.json"), "w"), indent=1, default=float)
print(json.dumps(out, indent=1, default=float)[:3500])
