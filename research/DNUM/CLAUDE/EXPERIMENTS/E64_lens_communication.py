"""
CLAUDE-DNUM E64 — Directive 18 item 7: gravitational-lens communication vs conventional arrays.

A  Solar gravitational lens (SGL): peak gain G = 4π² r_s/λ; focal line from z_min = R⊙²/(2 r_s) = 548 AU; PSF ∝ J0²(k√(2r_s/z) ρ)
   (Turyshev & Toth form, recalled) → spot radius ρ0 = 2.405 λ/(2π) √(z/(2 r_s)); aperture-averaged gain for an aperture of
   radius ρa ≫ ρ0 (asymptotic J0² envelope): G_avg = 4 √(2 r_s z)/ρa — independent of λ.
B  Matched mass: conventional receive area with the same collected power = G_avg π ρa²; mass at μ = 0.1–10 kg m⁻². SGL cost:
   spacecraft mass + kinetic energy to reach 650 AU in 25–50 yr.
C  Plasma: coronal refraction (power-law density, Allen–Baumbach-type coefficients, recalled) vs gravitational deflection
   at impact parameter b; wavelength above which plasma deflection exceeds half the gravitational one at the limb.
D  Pointing and motion: spot size vs required station keeping; transverse drift of the focal line from target proper motion
   and solar reflex motion.
E  Black-hole lenses between orbiting nodes: alignment duty fraction ~ spot size / orbital circumference; transient links only.
Output: DATA/E64_lens_communication.json
"""
import json, os, platform
import numpy as np
from scipy.special import gamma as Gam
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
out = dict(experiment="E64", python=platform.python_version())
G, c, Msun, AU, Rsun, yr, ly = 6.674e-11, 2.998e8, 1.989e30, 1.496e11, 6.957e8, 3.156e7, 9.461e15
rs = 2 * G * Msun / c**2; re = 2.8179403262e-15
A = {}
for lam in [1e-6, 1e-3, 1e-2]:
    for zAU in [650.0, 1000.0]:
        z = zAU * AU; k = 2 * np.pi / lam
        rho0 = 2.405 / k * np.sqrt(z / (2 * rs))
        for rhoa in [0.5, 5.0]:
            Gp = 4 * np.pi**2 * rs / lam; Gavg = min(Gp, 4 * np.sqrt(2 * rs * z) / rhoa)
            A[f"lambda={lam:g}|z={zAU:g}AU|rho_a={rhoa}"] = dict(G_peak=Gp, rho0_m=rho0, G_avg=Gavg,
                equivalent_area_m2=Gavg * np.pi * rhoa**2)
out["A_sgl_gain"] = A
out["A_zmin_AU"] = Rsun**2 / (2 * rs) / AU
Bm = {}
for key in ["lambda=1e-06|z=650AU|rho_a=0.5", "lambda=1e-06|z=650AU|rho_a=5.0"]:
    Aeq = A[key]["equivalent_area_m2"]
    for mu in [0.1, 1.0, 10.0]:
        for t_yr in [25, 50]:
            v = 650 * AU / (t_yr * yr); m_sc = 1e3 * (1 if "0.5" in key else 100)
            Bm[f"{key}|mu={mu}|t={t_yr}yr"] = dict(array_mass_kg=mu * Aeq, sgl_spacecraft_kg=m_sc, cruise_v_km_s=v / 1e3,
                sgl_kinetic_J=0.5 * m_sc * v**2, mass_advantage=mu * Aeq / m_sc)
out["B_matched_mass"] = Bm
# C plasma deflection vs gravity at the limb
def theta_pl(lam, b, terms=((2.99e14, 16), (1.55e12, 6), (3.44e11, 2))):
    th = 0.0
    for N, kk in terms:
        th += (re * lam**2 / (2 * np.pi)) * N * Rsun**kk * (kk - 1) * b**(-kk) * np.sqrt(np.pi) * Gam((kk - 1) / 2) / Gam(kk / 2) * b
    return th / b * 1.0
Cc = {}
for lam in [1e-6, 1e-3, 1e-2, 3e-2, 0.1, 1.0]:
    for bR in [1.0, 2.0]:
        b = bR * Rsun; tg = 2 * rs / b
        tp = (re * lam**2 / (2 * np.pi)) * sum(N * Rsun**kk * (kk - 1) * b**(-kk) * np.sqrt(np.pi) * Gam((kk - 1) / 2) / Gam(kk / 2)
                                              for N, kk in ((2.99e14, 16), (1.55e12, 6), (3.44e11, 2)))
        Cc[f"lambda={lam:g}|b={bR}Rsun"] = dict(theta_grav=tg, theta_plasma=tp, ratio=tp / tg)
out["C_plasma"] = Cc
D = {}
for vt_kms, dly in [(20, 4.2), (50, 100)]:
    v_lat = vt_kms * 1e3 * (650 * AU) / (dly * ly)
    D[f"vt={vt_kms}km/s|d={dly}ly"] = dict(focal_line_drift_m_s=v_lat)
D["solar_reflex"] = dict(amplitude_m=7.4e8, velocity_m_s=12.5, accel_m_s2=(2 * np.pi / (11.86 * yr))**2 * 7.4e8,
                         dv_per_year_m_s=(2 * np.pi / (11.86 * yr))**2 * 7.4e8 * yr, note="Jupiter-dominated barycentric motion (recalled amplitude)")
out["D_pointing"] = D
E = {}
for M in [10, 4e6]:
    rsM = 2 * G * M * Msun / c**2
    for zr in [10, 100]:
        z = zr * rsM; rho0 = 2.405 * 1e-6 / (2 * np.pi) * np.sqrt(z / (2 * rsM))
        E[f"M={M:g}|z={zr}rs"] = dict(spot_m=rho0, duty_fraction_per_orbit=rho0 / (2 * np.pi * z),
                                     orbital_period_s=2 * np.pi * np.sqrt(z**3 / (G * M * Msun)),
                                     alignment_s=rho0 / (2 * np.pi * z) * 2 * np.pi * np.sqrt(z**3 / (G * M * Msun)))
out["E_bh_internode"] = E
out["verdict"] = ("SGL: aperture-averaged gain ~6e9 for a 1 m aperture at 650 AU (λ-independent once the aperture exceeds the "
                  "spot) — equivalent to ~5e9 m² of conventional collecting area; mass advantage ~1e6–1e7 at 1 kg/m² for ONE "
                  "fixed target direction; 5 cm optical spot (station keeping to cm, focal-line drift 5–50 m/s from target proper "
                  "motion plus ~6.6 m/s/yr solar reflex); coronal refraction exceeds half the gravitational bending at the limb "
                  "for λ ≳ 2 mm (at 2 R⊙ for λ ≳ 10 cm). Orbiting nodes around holes: an optical alignment lasts ~1e-14–1e-13 s "
                  "per orbit — not a link architecture.")
json.dump(out, open(os.path.join(ROOT, "DATA", "E64_lens_communication.json"), "w"), indent=1, default=float)
for k, v in A.items(): print(k, {q: f"{w:.3g}" for q, w in v.items()})
for k, v in Cc.items(): print(k, f"{v['ratio']:.3g}")
print(D); print({k: {q: f"{w:.3g}" for q, w in v.items()} for k, v in E.items()})
