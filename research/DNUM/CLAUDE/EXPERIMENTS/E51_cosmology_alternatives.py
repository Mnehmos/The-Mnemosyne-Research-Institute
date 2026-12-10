"""
CLAUDE-DNUM E51 — Directive 16 item 9: alternatives to the E44 parent-child model and distinguishable predictions.

A  Curvature inheritance (derived here; geometric, no dynamics assumed beyond comoving matter):
   An Oppenheimer-Snyder parent that starts collapsing from rest at radius R0 is the cap chi <= chi0 of a closed FRW with
   sin^2 chi0 = 2GM/(R0 c^2) (from M = (a_m/2) sin^3 chi0 and R0 = a_m sin chi0). Today the cap has proper radius
   R_ball = a0 sin chi0 and Omega_k = -(R_H/a0)^2, so  |Omega_k| = sin^2 chi0 (R_H / R_ball)^2
                                                              = (2GM/(R0 c^2)) (M_obs / M_child)^(2/3)
   for uniform density today (M_child = rest mass of the cap today, M_obs = mass inside R_H). Without particle production
   M_child = M_rest(chi0) ~ M. With production M_child = A M (A = amplification). Planck+BAO: |Omega_k| <~ 0.005 (3 sigma, closed).
B  Rotation obstruction (replaces the E44 scaling argument by two criteria, one Newtonian, one exact Kerr):
   EC bounce radius R_b = (3M / (4 pi rho_C))^(1/3). (i) Newtonian centrifugal radius of the equator of a uniform rotating
   sphere 6.25 a*^2 r_g -> bounce first only if a* < 0.4 sqrt(R_b/r_g). (ii) Kerr inner horizon r_- = r_g (1 - sqrt(1-a*^2))
   ~ a*^2 r_g / 2 -> matter meets the inner (Cauchy) horizon, where mass inflation acts (Poisson & Israel 1989/1990), before
   the torsion bounce unless a* < sqrt(2 R_b / r_g). Neither is a consistent rotating EC collapse model; both are necessary
   conditions for the non-rotating E44 picture to apply.
C  Production amplification needed (with production, inheritance of baryon number is replaced by a free parameter A).
D  Distinguishing-prediction table: LCDM+inflation, E44 EC bounce without production (M2), EC bounce with production (M3),
   Smolin cosmological natural selection (CNS, with the neutron-star-mass test, literature).
Output: DATA/E51_cosmology_alternatives.json
"""
import json, os, platform
import numpy as np
from scipy.integrate import quad

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
G, c, hbar, Msun, mn = 6.67430e-11, 2.99792458e8, 1.054571817e-34, 1.98892e30, 1.67492750e-27
out = dict(experiment="E51", python=platform.python_version())
H0 = 67.4e3 / 3.0857e22; R_H = c / H0; rho_c = 3 * H0**2 / (8 * np.pi * G); M_obs = rho_c * 4 / 3 * np.pi * R_H**3
n_C = 4 * mn * c**4 / (np.pi * G * hbar**2)          # critical NUMBER density (m^-3)
rho_C = mn * n_C                                    # mass density 4 m^2 c^4 / (pi G hbar^2), as E44
OK = 0.005
out["inputs"] = dict(R_H_m=R_H, M_obs_kg=M_obs, M_obs_Msun=M_obs / Msun, rho_C_neutron=rho_C, Omega_k_limit=OK)

def rest_over_M(chi0):
    vol = 4 * np.pi * quad(lambda x: np.sin(x)**2, 0, chi0)[0]
    return (3 / (8 * np.pi)) * vol / (0.5 * np.sin(chi0)**3)
# A: check sin^2 chi0 = 2M/R0 from the junction, and tabulate
A = dict(identity_checks=[])
for chi0 in [0.05, 0.3, 1.0]:
    am = 1.0; M = am / 2 * np.sin(chi0)**3; R0 = am * np.sin(chi0)
    A["identity_checks"].append(dict(chi0=chi0, two_M_over_R0=2 * M / R0, sin2=np.sin(chi0)**2))
rows = []
for label, M, R0 in [("10 Msun core from 3000 km", 10 * Msun, 3e6), ("1e6 Msun SMS from 1e12 m", 1e6 * Msun, 1e12),
                     ("parent = M_obs from 10 R_s", M_obs, 10 * 2 * G * M_obs / c**2),
                     ("parent = M_obs from 1000 R_s", M_obs, 1000 * 2 * G * M_obs / c**2)]:
    s2 = 2 * G * M / (R0 * c**2)
    chi0 = np.arcsin(np.sqrt(min(s2, 1)))
    Mrest = M * rest_over_M(chi0)
    Ok_noprod = s2 * (M_obs / Mrest)**(2 / 3) if Mrest >= M_obs else np.nan   # ball must contain the observable universe
    A_needed = max(M_obs / Mrest, (s2 / OK)**1.5 * M_obs / Mrest)
    rows.append(dict(case=label, sin2chi0=s2, M_rest_over_M=Mrest / M, contains_observable_universe=bool(Mrest >= M_obs),
                     Omega_k_no_production=Ok_noprod, production_amplification_needed=A_needed))
A["cases"] = rows
A["min_R0_over_Rs_for_M_equal_Mobs"] = 1 / OK
out["A_curvature_inheritance"] = A

# B: rotation obstruction
Bt = []
for label, M in [("10 Msun", 10 * Msun), ("1e6 Msun", 1e6 * Msun), ("4e9 Msun", 4e9 * Msun), ("M_obs", M_obs)]:
    rg = G * M / c**2; Rb = (3 * M / (4 * np.pi * rho_C))**(1 / 3)
    Bt.append(dict(parent=label, R_b_m=Rb, r_g_m=rg, a_max_newtonian=0.4 * np.sqrt(Rb / rg),
                   a_max_kerr_inner_horizon=np.sqrt(2 * Rb / rg)))
out["B_rotation_obstruction"] = Bt
out["B_note"] = ("Observed stellar-mass and supermassive holes have a* ~ 0.1-0.99; both criteria require a* < 1e-6 for "
                 "stellar and far smaller for heavier parents. The E44 59-63 e-fold vorticity-dilution requirement is "
                 "therefore not the binding constraint: realistic parents reach inner-horizon physics first.")
# C/D
out["D_predictions"] = {
    "LCDM+inflation": dict(Omega_k="|Omega_k| ~ 1e-5 (either sign)", vorticity="none (decaying)", constants="no prediction",
                           tensor="r from inflaton potential"),
    "M2 EC bounce, no production (E44)": dict(Omega_k="negative, = -(2GM/R0c^2)(M_obs/M)^(2/3); requires M >= M_obs ~ 9e22 Msun "
                                          "and R0 >= 200 R_s for |Omega_k| < 0.005", vorticity="inherited; needs a* < "
                                          "sqrt(2R_b/r_g)", baryon_number="inherited exactly", status="requires an "
                                          "astrophysically implausible parent"),
    "M3 EC bounce with production": dict(Omega_k="negative, suppressed by A^(-2/3)", vorticity="as M2 (production does not "
                                     "remove the inner-horizon obstruction)", baryon_number="not inherited; free",
                                     status="viable only with A >= 1e22 for stellar parents; predictive content shifts to "
                                     "the production law (Poplawski-type models claim inflation-like expansion)"),
    "CNS (Smolin)": dict(test="neutron-star maximum mass: a ~2 Msun or heavier neutron star was stated as falsifying (1997/2008 "
                         "framing; original ~1.6 Msun); PSR J0740+6620 ~2.08 Msun (literature, abstract/encyclopedia level).",
                         status="in tension under its own stated criterion; whether this falsifies depends on which "
                         "threshold is held (not settled by our search)"),
}
json.dump(out, open(os.path.join(ROOT, "DATA", "E51_cosmology_alternatives.json"), "w"), indent=1, default=float)
print(out["inputs"]); print(A["identity_checks"])
for r in rows: print({k: (f"{v:.3g}" if isinstance(v, float) else v) for k, v in r.items()})
for r in Bt: print({k: (f"{v:.3g}" if isinstance(v, float) else v) for k, v in r.items()})
