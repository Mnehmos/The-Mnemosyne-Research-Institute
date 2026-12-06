"""
CLAUDE-DNUM E29 — Directive 12 items 4, 5, 7: environmental radiative contrast (OQ-35 / H35), H31 revised as rates,
and the H36 asymmetry between power transmission and waste-heat transport.

A  Static radiator in Schwarzschild with an isotropic background T_inf at infinity (exact GR optics):
   shadow half-angle alpha (sin alpha = sqrt27 sqrt(f)/r; obtuse for r < 3), sky outside the shadow blueshifted to
   T_inf/sqrt(f); net local cooling of a plate facing the hole vs facing away.  Radius at which the shadow covers a
   given fraction of the sky.
B  Frequency-dependent environment catalogue.  Each component = diluted blackbody (dilution W, temperature T_src) with
   a sky covering fraction CF.  Radiators at 300 K and 1000 K, either black or spectrally selective (emissivity 1 only
   in the band holding the central 90 % of their own blackbody emission).  Reported: absorbed/emitted for an
   isotropic exposure, and whether any in-band-dark direction exists (if yes, a baffle/concentrator beats the shadow).
   Environment parameters are ORDER-OF-MAGNITUDE ASSUMPTIONS (flagged per row), not measurements.
C  H31 as rates: maximum steady extraction whose waste heat the hole's own captured channels can absorb,
   P_ext,max = P_sh/(1-eta), with P_sh = 95.83 pi sigma T^4 r_g^2 (Kerr 0.998 restricted Class I); stock lifetime at
   that rate; open-sky radiator area for the same waste at background T_bg.
D  H36 transport asymmetry: shadow share of a remote radiator's emission ~ 27 (r_g/D)^2 (cos-weighted, D >> r_g);
   thermal-carrier heat per unit rest energy; diffraction-limited power beaming aperture.
Output: DATA/E29_environmental_contrast.json, FIGURES/CLAUDE-DNUM-CP07_environment.png
"""
import json, os, platform
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
h, kB, c, sig, G = 6.62607015e-34, 1.380649e-23, 2.99792458e8, 5.670374419e-8, 6.67430e-11
Msun, Lsun, AU, pc, yr, a_rad = 1.98892e30, 3.828e26, 1.495978707e11, 3.0857e16, 3.15576e7, 7.5657e-16
out = dict(experiment="E29", python=platform.python_version(), numpy=np.__version__)

# ---------------- A. static GR sky ----------------


def shadow(r):
    s = np.sqrt(27) * np.sqrt(1 - 2 / r) / r
    al = np.arcsin(min(s, 1.0))
    return np.pi - al if r < 3 else al


def plate(r, x):
    """net cooling / sigma T^4 for a plate (T) at static radius r, background T_inf = x T at infinity.
    facing hole: cos-weighted shadow fraction sin^2(alpha) if alpha <= 90deg else 1 ; facing away: cos-weighted shadow
    fraction 0 if alpha <= 90 deg else sin^2(alpha - 90deg)."""
    al = shadow(r); f = 1 - 2 / r; sky = (x ** 4) / f ** 2
    sh_in = np.sin(al) ** 2 if al <= np.pi / 2 else 1.0
    sh_out = 0.0 if al <= np.pi / 2 else np.sin(al - np.pi / 2) ** 2
    return 1 - (1 - sh_in) * sky, 1 - (1 - sh_out) * sky, sh_in, (1 - np.cos(al)) / 2


A = {}
for r in [2.2, 2.5, 3.0, 4.0, 6.0, 10.0, 30.0, 100.0, 1000.0]:
    for x in [0.0, 0.5, 0.8, 0.9]:
        qi, qo, shi, Fsh = plate(r, x)
        A[f"r{r:g}|x{x:g}"] = dict(r=r, Tinf_over_T=x, sky_T_local_over_T=x / np.sqrt(1 - 2 / r), shadow_halfangle_deg=np.degrees(shadow(r)),
                                    shadow_sky_fraction=Fsh, q_facing_hole=qi, q_facing_away=qo)
A["radius_for_shadow_fraction"] = {str(fd): brentq(lambda r: (1 - np.cos(shadow(r))) / 2 - fd, 3.0, 1e7) for fd in [0.01, 0.1, 0.25, 0.4]}
A["no_cooling_radius_away_x0.5"] = brentq(lambda r: plate(r, 0.5)[1], 2.0001, 100)
A["no_cooling_radius_hole_x0.5"] = brentq(lambda r: plate(r, 0.5)[0], 2.0001, 100) if plate(2.0001, 0.5)[0] < 0 else None
out["A"] = A

# ---------------- B. spectral environments ----------------


def Bnu(nu, T):
    x = h * nu / (kB * T)
    return 0.0 if x > 700 else 2 * h * nu ** 3 / c ** 2 / np.expm1(x)


def band(T, lo=0.05, hi=0.95):
    """frequencies holding the central 90 % of a T blackbody (bolometric)"""
    tot = sig * T ** 4 / np.pi
    F = lambda nu: quad(lambda v: Bnu(v, T), 0, nu, limit=200)[0] / tot
    nlo = brentq(lambda n: F(n) - lo, 1e8, 1e16); nhi = brentq(lambda n: F(n) - hi, 1e8, 1e17)
    return nlo, nhi


def inband(Ts, W, lo, hi):
    return W * np.pi * quad(lambda v: Bnu(v, Ts), lo, hi, limit=400, points=[2.82 * kB * Ts / h])[0]


def W_from_u(u, Ts): return u / (a_rad * Ts ** 4)


def W_beam(F, Ts, CF):
    """dilution of a source of flux F spread uniformly over a fraction CF of the sky: F = W sigma T^4 * 4 CF"""
    return F / (4 * CF * sig * Ts ** 4)


L_SgrA = 1e29; rgS = G * 4.3e6 * Msun / c ** 2           # Sgr A* bolometric ~1e36 erg/s (assumption, order of magnitude)
M_agn = 1e8; L_agn = 0.1 * 1.26e31 * M_agn; rgA = G * M_agn * Msun / c ** 2
R_sub = 0.5 * pc * (L_agn * 1e7 / 1e46) ** 0.5            # Barvainis-type sublimation radius scaling (assumption)


def ss_T(r, M, L, eta=0.1):
    Mdot = L / (eta * c ** 2); rg = G * M * Msun / c ** 2; R = r * rg
    return (3 * G * M * Msun * Mdot / (8 * np.pi * sig * R ** 3) * (1 - np.sqrt(6 / r))) ** 0.25


ENV = {
    "interstellar": dict(note="CMB 2.725 K; ISRF starlight ~0.5 eV/cm^3 at 5000 K; dust IR ~0.3 eV/cm^3 at 20 K (assumptions)",
                         comp=[(2.725, 1.0, 1.0), (5000, W_from_u(0.5 * 1.602e-13, 5000), 1.0), (20, W_from_u(0.3 * 1.602e-13, 20), 1.0)]),
    "stellar_1AU": dict(note="Sun 5772 K filling 6.8e-5 sr (directional, CF = Omega/4pi)",
                        comp=[(2.725, 1.0, 1.0), (5772, 1.0, 6.8e-5 / (4 * np.pi))]),
    "nuclear_cluster_core": dict(note="4e7 Lsun within 4 pc at ~4000 K, energy density L/(4 pi R^2 c) x 3 (assumption)",
                                 comp=[(2.725, 1.0, 1.0), (4000, W_from_u(3 * 4e7 * Lsun / (4 * np.pi * (4 * pc) ** 2 * c), 4000), 1.0)]),
    "SgrA_RIAF_100rg": dict(note="L ~1e29 W; 99 % submm (spectral-shape proxy: diluted 8.5 K blackbody, peak 5e11 Hz), 1 % IR proxy 3000 K; compact source CF 0.05 (assumptions)",
                            comp=[(2.725, 1.0, 1.0),
                                  (8.5, W_beam(0.99 * L_SgrA / (4 * np.pi * (100 * rgS) ** 2), 8.5, 0.05), 0.05),
                                  (3000, W_beam(0.01 * L_SgrA / (4 * np.pi * (100 * rgS) ** 2), 3000, 0.05), 0.05)]),
    "AGN_torus_cavity": dict(note=f"1e8 Msun at 0.1 L_Edd; inside dust cavity at R_sub = {R_sub / pc:.2f} pc: walls 1500 K, CF 0.5; disk UV 3e4 K diluted (assumptions)",
                             comp=[(2.725, 1.0, 1.0), (1500, 1.0, 0.5), (3e4, W_beam(L_agn / (4 * np.pi * R_sub ** 2), 3e4, 1e-3), 1e-3)]),
    "AGN_above_disk_30rg": dict(note="radiator just above an optically thick Shakura-Sunyaev disk at 30 r_g (CF 0.5)",
                                comp=[(2.725, 1.0, 1.0), (ss_T(30, M_agn, L_agn), 1.0, 0.5)]),
    "dusty_enclosed_nucleus": dict(note="hypothetical buried nucleus: 400 K dust filling 99 % of the sky (assumption; the H35 best case)",
                                   comp=[(2.725, 1.0, 1.0), (400, 1.0, 0.99)]),
}
Bres = {}
for T in [300.0, 1000.0]:
    lo, hi = band(T); emit_black = sig * T ** 4; emit_sel = 0.9 * sig * T ** 4
    for name, e in ENV.items():
        # isotropic-equivalent absorbed power (each component weighted by its covering fraction); CMB fills the rest
        ab_black = 0.0; ab_sel = 0.0; dark_inband = True; inband_b = []
        for Ts, W, CF in e["comp"]:
            if Ts == 2.725:
                continue
            Pb = W * sig * Ts ** 4 * CF; Ps = inband(Ts, W, lo, hi) * CF
            ab_black += Pb; ab_sel += Ps
            # brightness of this component in band, per unit solid angle, relative to the radiator's in-band radiance
            rel = inband(Ts, W, lo, hi) / emit_sel
            inband_b.append(dict(T_src=Ts, CF=CF, inband_radiance_ratio=rel))
        cmb_sel = inband(2.725, 1.0, lo, hi)
        dark_fraction = 1 - sum(d["CF"] for d in inband_b if d["inband_radiance_ratio"] > 0.1)
        Bres[f"T{T:g}|{name}"] = dict(band_um=[c / hi * 1e6, c / lo * 1e6], absorbed_over_emitted_black=ab_black / emit_black,
                                      absorbed_over_emitted_selective=(ab_sel + cmb_sel) / emit_sel, components=inband_b,
                                      inband_dark_sky_fraction=dark_fraction, note=e["note"])
out["B"] = Bres
out["B_meta"] = dict(R_sub_pc=R_sub / pc, T_disk_30rg_K=ss_T(30, M_agn, L_agn), SgrA_flux_100rg_Wm2=L_SgrA / (4 * np.pi * (100 * rgS) ** 2))

# ---------------- C. H31 as rates ----------------
C = {}
frot = lambda a: 1 - np.sqrt((1 + np.sqrt(1 - a * a)) / 2)
for name, M in [("10Msun", 10.0), ("SgrA*", 4.3e6), ("M87*", 6.5e9)]:
    rg = G * M * Msun / c ** 2; E = frot(0.998) * M * Msun * c ** 2
    for T in [300.0, 1000.0, 3000.0]:
        Psh = 95.83041 * np.pi * sig * T ** 4 * rg ** 2
        for eta in [0.3, 0.6]:
            Pext = Psh / (1 - eta)
            C[f"{name}|T{T:g}|eta{eta:g}"] = dict(P_shadow_W=Psh, P_ext_max_W=Pext, useful_W=eta * Pext, useful_over_Lsun=eta * Pext / Lsun,
                                                  stock_lifetime_yr=E / Pext / yr,
                                                  open_sky_area_same_waste_m2=(1 - eta) * Pext / (sig * T ** 4),
                                                  open_sky_area_over_shadow_ring_area=(1 - eta) * Pext / (sig * T ** 4) / (4 * np.pi * (10 * rg) ** 2))
out["C"] = C

# ---------------- D. H36 transport asymmetry ----------------
D = dict(shadow_share_remote={f"{x:g}": 27 / x ** 2 for x in [10, 100, 1e3, 1e4, 1e6]},
         heat_per_rest_energy_storage={"sensible_1MJ_per_kg": 1e6 / c ** 2, "latent_3MJ_per_kg": 3e6 / c ** 2},
         beaming_aperture_m={f"{d:g}pc": np.sqrt(1e-6 * d * pc) for d in [1e-3, 1, 1e3]},
         note="Low-entropy power crosses distance with apertures ~sqrt(lambda d); waste heat cannot: by etendue conservation a remote "
              "radiator's share into a hole is its cos-weighted shadow fraction ~27 (r_g/D)^2, and carrying heat in matter moves "
              "~1e-11 of the carrier's rest energy.")
out["D"] = D
json.dump(out, open(os.path.join(ROOT, "DATA", "E29_environmental_contrast.json"), "w"), indent=1)

# ---------------- figure ----------------
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
fig, ax = plt.subplots(1, 3, figsize=(12, 3.7))
rr = np.logspace(np.log10(2.05), 3, 300)
a0 = ax[0]
a0.semilogx(rr, [(1 - np.cos(shadow(r))) / 2 for r in rr], color="#0b7285", label="shadow fraction of the local sky")
a0.semilogx(rr, [1 / np.sqrt(1 - 2 / r) - 1 for r in rr], color="#c05621", ls="--", label="sky blueshift T_loc/T_inf − 1")
a0.set_xlabel("static radius r / r_g"); a0.set_ylim(0, 1.05); a0.legend(fontsize=7, frameon=False)
a0.set_title("(a) A static observer's sky", fontsize=9, loc="left")
a1 = ax[1]
for x, col in [(0.5, "#0b7285"), (0.8, "#6741d9"), (0.9, "#c05621")]:
    a1.semilogx(rr, [plate(r, x)[0] for r in rr], color=col, label=f"facing hole, T_inf/T = {x}")
    a1.semilogx(rr, [plate(r, x)[1] for r in rr], color=col, ls=":", label=f"facing away, {x}")
a1.axhline(0, color="k", lw=0.6); a1.set_ylim(-1.5, 1.05); a1.set_xlabel("static radius r / r_g"); a1.set_ylabel("net cooling / σT⁴")
a1.set_title("(b) Bright sky: deep plates must face the hole", fontsize=9, loc="left"); a1.legend(fontsize=6, frameon=False, loc="lower right")
a2 = ax[2]
names = list(ENV.keys()); y = np.arange(len(names))
for k, (T, col) in enumerate([(300.0, "#0b7285"), (1000.0, "#c05621")]):
    vb = [Bres[f"T{T:g}|{n}"]["absorbed_over_emitted_black"] for n in names]
    vs = [Bres[f"T{T:g}|{n}"]["absorbed_over_emitted_selective"] for n in names]
    a2.scatter(np.maximum(vb, 1e-8), y + 0.12 * (2 * k - 1), marker="o", color=col, s=14, label=f"{T:g} K black")
    a2.scatter(np.maximum(vs, 1e-8), y + 0.12 * (2 * k - 1), marker="x", color=col, s=18, label=f"{T:g} K selective")
a2.set_xscale("log"); a2.axvline(1, color="k", lw=0.6); a2.set_yticks(y); a2.set_yticklabels([n.replace("_", " ") for n in names], fontsize=6.5)
a2.set_xlabel("absorbed / emitted, isotropic exposure (floor 1e-8)"); a2.legend(fontsize=6, frameon=False, loc="lower right")
a2.set_title("(c) Environments (order-of-magnitude inputs)", fontsize=9, loc="left")
fig.tight_layout(); fig.savefig(os.path.join(ROOT, "FIGURES", "CLAUDE-DNUM-CP07_environment.png"), dpi=180)
print(json.dumps({k: out[k] for k in ["B_meta"]}, indent=1))
for k, v in Bres.items():
    print(k, f"band {v['band_um'][0]:.1f}-{v['band_um'][1]:.1f} um  black {v['absorbed_over_emitted_black']:.3g}  sel {v['absorbed_over_emitted_selective']:.3g}  dark {v['inband_dark_sky_fraction']:.3g}")
for k in ["radius_for_shadow_fraction", "no_cooling_radius_away_x0.5", "no_cooling_radius_hole_x0.5"]:
    print(k, A[k])
for k in ["r3|x0.5", "r6|x0.8", "r10|x0.9", "r100|x0.9"]:
    print(k, {a: round(b, 4) for a, b in A[k].items()})
for k, v in C.items():
    if "eta0.6" in k: print(k, {a: f"{b:.3g}" for a, b in v.items()})
