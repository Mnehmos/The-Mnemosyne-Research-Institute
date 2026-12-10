#!/usr/bin/env python3
"""E312 — coupled gravitational–electromagnetic systems. CP41, VO23 §2 (coupled gravity–EM).

Pre-registered: CP41_preregistration.md (E312, H41-7). All formulas *recalled* unless marked *derived*.
Labels: linearised/test-field estimates; artificial standard; gravitational channel.
Output: DATA/E312_gw_em.json
"""
import json, math

G, c, mu0 = 6.6743e-11, 299792458.0, 1.25663706212e-6
Msun, AU = 1.98847e30, 1.495978707e11


def gertsenshtein(B, L):
    """GW→EM conversion probability in a transverse field B over length L (P ≪ 1, no plasma): (4πG/c⁴)(B²/μ0)L²."""
    return 4 * math.pi * G * (B * B / mu0) * L * L / c ** 4


def magnification(u):
    return (u * u + 2) / (u * math.sqrt(u * u + 4))


def main():
    cases = {"lab_10T_10m": (10.0, 10.0), "lab_45T_1km": (45.0, 1e3), "pulsar_1e8T_1e4m": (1e8, 1e4),
             "magnetar_1e11T_1e4m": (1e11, 1e4)}
    gc = {k: gertsenshtein(B, L) for k, (B, L) in cases.items()}
    # erratum E-CP41-1 check: C7 text had ~1e-29 for the lab case
    lab = gc["lab_10T_10m"]
    # gravitational mass of EM field energy
    em = {}
    for name, E in {"magnet_10T_1m3": 10.0 ** 2 / (2 * mu0) * 1.0, "laser_1PW_1ps": 1e15 * 1e-12,
                    "magnet_45T_1m3": 45.0 ** 2 / (2 * mu0)}.items():
        m = E / c ** 2
        em[name] = dict(E_J=E, mass_kg=m, g_at_1m=G * m)
    # lensing: solar focal distance, point-lens magnification, diffraction-limited gain (recalled 4π²r_g/λ)
    Rs = 6.957e8
    rg = 2 * G * Msun / c ** 2
    F = Rs ** 2 / (2 * rg)                         # = R²c²/(4GM)
    mag = {f"u={u:g}": magnification(u) for u in (1.0, 0.1, 1e-3, 1e-6)}
    gain = {f"lambda={lam:g}m": 4 * math.pi ** 2 * rg / lam for lam in (1e-6, 1e-2, 1.0)}
    out = dict(experiment="E312", gertsenshtein=gc, lab_conversion=lab, H41_7=bool(lab < 1e-20),
               erratum_E_CP41_1=dict(C7_stated="~1e-29", computed=lab, factor=1e-29 / lab),
               em_field_mass=em,
               lensing=dict(solar_focal_distance_AU=F / AU, r_g_m=rg, point_lens_magnification=mag,
                            diffraction_limited_gain_recalled=gain,
                            note="unbounded geometric magnification needs M_sun-class lens and ≥548 AU baseline; reported, not a verdict"))
    json.dump(out, open("../../DATA/E312_gw_em.json", "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
