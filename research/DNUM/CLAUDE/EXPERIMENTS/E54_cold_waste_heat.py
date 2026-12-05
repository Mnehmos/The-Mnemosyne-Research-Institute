"""
CLAUDE-DNUM E54 — Directive 17 item 4: cold technological waste heat with engineering AND observational constraints.

A  Radiation floor. A grey radiator in an isotropic field of energy density u absorbs (c u / 4) per unit area, so its net
   emission is sigma (T^4 - T_eff^4) with T_eff^4 = T_CMB^4 + c u / (4 sigma). Fields (search-verified, L46):
   local ISRF 0.6–1.3 eV cm^-3; Central Molecular Zone 53–82 eV cm^-3; central parsec UV ~5.5e4 + IR 3.5e3 eV cm^-3.
   A spectrally selective radiator (reflective at starlight wavelengths) sees only the CMB plus the far-IR part of the field.
B  Engineering: radiator area and mass for P = 1e26–1e30 W at T = 3–3000 K (mu = 1e-3–1 kg m^-2) vs material stocks.
   Optimal waste-heat temperature under a joint energy (P) and material (M) budget for irreversible computing
   (bits/s = P / (phi k T ln 2), area = P / (sigma (T^4 - T_eff^4)) <= M / mu):  T* solves P mu = M sigma (T^4 - T_eff^4)
   — below T* the civilisation is material-limited, above it energy-limited. Refrigeration: hardware at T_c < T_r needs
   work Q (T_r/T_c - 1) (Carnot); computing at T_c = T_r is optimal when cold radiators are affordable.
C  Observability with real all-sky point-source limits (search-verified, L47): IRAS PSC 0.4/0.5/0.6/1.0 Jy (12/25/60/100 um,
   high latitude); AllWISE W4 5.5 mJy (22 um, 12"); AKARI FIS 0.55 Jy (90 um); Planck PCCS2 90 % completeness 304/555/791
   mJy (353/545/857 GHz, extragalactic zone). Beams for IRAS (~1-5') and Planck (~5') are recalled, not verified.
   Detection distance d_max per survey; fraction of a Milky-Way disc (E50 geometry) inside d_max; angular radius vs beam.
D  Attribution: blackbody radiators (beta = 0) vs dust (beta = 1.5–2): sub-mm spectral index between Planck 353 and 857 GHz
   and required precision; gas-tracer test noted.
Output: DATA/E54_cold_waste_heat.json
"""
import json, os, platform
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
h, c, kB, sig = 6.62607015e-34, 2.99792458e8, 1.380649e-23, 5.670374e-8
eV, pc, AU = 1.602176634e-19, 3.0857e16, 1.496e11
Tcmb = 2.7255
out = dict(experiment="E54", python=platform.python_version())

# ---------------- A
fields = {"local ISRF (1 eV/cm3)": 1.0, "CMZ (65 eV/cm3)": 65.0, "central parsec (5.8e4 eV/cm3)": 5.85e4}
A = {}
for k, uev in fields.items():
    u = uev * eV * 1e6
    A[k] = dict(T_eff_grey_K=(Tcmb**4 + c * u / (4 * sig))**0.25,
                T_eff_selective_K_assuming_10pct_far_IR=(Tcmb**4 + 0.1 * c * u / (4 * sig))**0.25)
out["A_radiation_floor"] = A

# ---------------- B
def area(P, T, Teff): return np.where(T > Teff, P / (sig * (T**4 - Teff**4)), np.inf)
stocks = {"asteroid belt": 3e21, "Earth": 5.97e24, "Jupiter": 1.9e27, "Sun": 1.989e30}
Bt = {}
for P in [1e26, 1e28, 1e30]:
    for T in [3.0, 5.0, 10.0, 30.0, 100.0, 300.0, 3000.0]:
        a_loc = float(area(P, T, A["local ISRF (1 eV/cm3)"]["T_eff_grey_K"]))
        a_sel = float(area(P, T, Tcmb))
        Bt[f"P={P:g}|T={T:g}"] = dict(area_m2_grey_local=a_loc, area_m2_selective=a_sel,
                                     mass_kg_mu_cg=0.01 * a_sel,
                                     radius_AU_if_sphere=np.sqrt(a_sel / (4 * np.pi)) / AU if np.isfinite(a_sel) else None)
out["B_area_mass"] = Bt
Ts = {}
for P in [1e26, 1e28, 1e30]:
    for mu in [1e-3, 0.1]:
        for name, M in stocks.items():
            Tstar = (P * mu / (sig * M) + Tcmb**4)**0.25          # selective radiator, CMB floor
            Ts[f"P={P:g}|mu={mu:g}|M={name}"] = Tstar
out["B_optimal_T_star"] = Ts
out["B_note"] = ("For T < T* the material budget binds (radiators too large); for T > T* energy binds. Since bits/J ∝ 1/T, "
                 "an energy-limited civilisation computes at T* — so the waste-heat temperature is set by the ratio P mu / M.")

# ---------------- C
surveys = {"IRAS 12um": (12e-6, 0.4), "IRAS 25um": (25e-6, 0.5), "IRAS 60um": (60e-6, 0.6), "IRAS 100um": (100e-6, 1.0),
           "WISE W4 22um": (22e-6, 5.5e-3), "AKARI 90um": (90e-6, 0.55),
           "Planck 857GHz": (c / 857e9, 0.791), "Planck 545GHz": (c / 545e9, 0.555), "Planck 353GHz": (c / 353e9, 0.304)}
def Bnu(nu, T): return 2 * h * nu**3 / c**2 / np.expm1(min(h * nu / (kB * T), 700))
rng = np.random.default_rng(2)
Rg = rng.gamma(2, 2.6, 400000); ph = rng.uniform(0, 2 * np.pi, Rg.size); z = rng.laplace(0, 0.3, Rg.size)
dist = np.sort(np.sqrt((Rg * np.cos(ph) - 8.2)**2 + (Rg * np.sin(ph))**2 + z**2) * 1e3 * pc)
Ct = {}
for P in [1e26, 1e28, 1e30]:
    for T in [3.5, 5.0, 10.0, 30.0, 100.0, 300.0, 3000.0]:
        Teff = Tcmb
        Anet = P / (sig * (T**4 - Teff**4))
        best = (0, None)
        row = {}
        for sname, (lam, Slim) in surveys.items():
            nu = c / lam
            # net specific luminosity above the CMB (emission minus absorbed CMB for a grey body): Lnu = A pi (B(T) - B(Tcmb))
            Lnu = Anet * np.pi * max(Bnu(nu, T) - Bnu(nu, Teff), 0)
            dmax = np.sqrt(Lnu / (4 * np.pi * Slim * 1e-26)) if Lnu > 0 else 0.0
            row[sname] = dmax / pc
            if dmax > best[0]: best = (dmax, sname)
        R_sph = np.sqrt(Anet / (4 * np.pi))
        frac = np.searchsorted(dist, best[0]) / dist.size
        Ct[f"P={P:g}|T={T:g}"] = dict(d_max_pc=row, best_survey=best[1], best_dmax_pc=best[0] / pc,
                                     fraction_of_MW_disc_within=frac, sphere_radius_AU=R_sph / AU,
                                     angular_radius_arcsec_at_dmax=(R_sph / best[0]) * 206265 if best[0] > 0 else None)
out["C_observability"] = Ct

# ---------------- D attribution: sub-mm spectral index 353-857 GHz
Dd = {}
for T in [5.0, 10.0, 20.0, 30.0]:
    nu1, nu2 = 353e9, 857e9
    for beta in [0.0, 1.5, 2.0]:
        s1 = nu1**beta * (Bnu(nu1, T) - Bnu(nu1, Tcmb)); s2 = nu2**beta * (Bnu(nu2, T) - Bnu(nu2, Tcmb))
        Dd[f"T={T:g}|beta={beta}"] = np.log(s2 / s1) / np.log(nu2 / nu1)
out["D_spectral_index_353_857"] = Dd
out["D_note"] = ("Index difference between beta = 0 and beta = 1.5 at the same T is exactly 1.5 (emissivity law), but T and "
                 "beta are degenerate in two bands: a 3-band (or more) fit with ~5 % fluxes is needed; gas tracers (CO, [CII]) "
                 "and morphology (resolved radiator vs diffuse cloud) are independent handles.")
json.dump(out, open(os.path.join(ROOT, "DATA", "E54_cold_waste_heat.json"), "w"), indent=1, default=float)
print(A)
for k, v in Ts.items(): print(k, round(v, 2))
for k, v in Ct.items(): print(k, v["best_survey"], f'{v["best_dmax_pc"]:.3g} pc', f'frac {v["fraction_of_MW_disc_within"]:.3f}', f'R {v["sphere_radius_AU"]:.3g} AU', f'ang {v["angular_radius_arcsec_at_dmax"]}')
print({k: round(v, 2) for k, v in Dd.items()})
for k in ["P=1e+26|T=3", "P=1e+26|T=10", "P=1e+26|T=300"]: print(k, Bt[k])
